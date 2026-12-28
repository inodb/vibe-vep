package ensemblpred

import (
	"bytes"
	"compress/gzip"
	"encoding/binary"
	"math/rand"
	"os"
	"path/filepath"
	"testing"
)

// buildVariedMatrix is buildTestMatrix with every other cell filled in too.
// A matrix of 0xFFFF padding compresses to a stream of a few dozen bytes that
// happens to hold no newline; a real one carries a prediction for every
// residue and every substitution, and compresses to something byte-diverse
// enough to contain the delimiters this test is about.
func buildVariedMatrix(t *testing.T, position, aaIdx int, predBits, scoreRaw uint16) []byte {
	t.Helper()
	raw := make([]byte, headerSize+(position+1)*20*2)
	rng := rand.New(rand.NewSource(int64(position*31 + aaIdx)))
	for i := headerSize; i+1 < len(raw); i += 2 {
		binary.LittleEndian.PutUint16(raw[i:], uint16(rng.Intn(0x4000))|uint16(rng.Intn(4))<<14)
	}
	binary.LittleEndian.PutUint16(raw[headerSize+(position*20+aaIdx)*2:], (predBits<<14)|scoreRaw)

	var buf bytes.Buffer
	w := gzip.NewWriter(&buf)
	if _, err := w.Write(raw); err != nil {
		t.Fatal(err)
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	return buf.Bytes()
}

// escapeMySQL writes a binary value the way Ensembl's dump does: a backslash
// in front of the byte itself for a tab or a newline, a backslash and the
// character '0' for NUL, and a doubled backslash for a backslash.
func escapeMySQL(b []byte) []byte {
	out := make([]byte, 0, len(b)*2)
	for _, c := range b {
		switch c {
		case 0:
			out = append(out, '\\', '0')
		case '\\':
			out = append(out, '\\', '\\')
		case '\t', '\n':
			out = append(out, '\\', c)
		default:
			out = append(out, c)
		}
	}
	return out
}

func writeGzipped(t *testing.T, path string, content []byte) {
	t.Helper()
	f, err := os.Create(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	w := gzip.NewWriter(f)
	if _, err := w.Write(content); err != nil {
		t.Fatal(err)
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
}

// TestAMatrixContainingANewlineSurvivesTheDump is the regression test for the
// defect that left SIFT and PolyPhen blank on 97% of proteins: a prediction
// matrix whose compressed form contains a 0x0A was stored truncated at that
// byte, because the reader ended the record there.
func TestAMatrixContainingANewlineSurvivesTheDump(t *testing.T) {
	const md5hex = "74c9b69323bd112084c1b5b385e7e6c5"

	// Position 600 with alt AA E, the shape of BRAF V600E: a matrix this size
	// compresses to something that reliably carries newlines and tabs.
	sift := buildVariedMatrix(t, 599, aaIndex('E'), 1, 0)
	pp2 := buildVariedMatrix(t, 599, aaIndex('E'), 0, 963)

	// The fixture is only a regression test if it actually exercises the bug.
	if !bytes.ContainsRune(sift, '\n') {
		t.Fatalf("fixture does not exercise the defect: compressed matrix has no newline")
	}

	dir := t.TempDir()
	md5Path := filepath.Join(dir, "translation_md5.txt.gz")
	predPath := filepath.Join(dir, "protein_function_predictions.txt.gz")
	writeGzipped(t, md5Path, []byte("1\t"+md5hex+"\n"))

	var dump bytes.Buffer
	dump.WriteString("1\t267\t")
	dump.Write(escapeMySQL(sift))
	dump.WriteString("\n1\t268\t")
	dump.Write(escapeMySQL(pp2))
	dump.WriteString("\n")
	writeGzipped(t, predPath, dump.Bytes())

	dbPath := filepath.Join(dir, "pred.sqlite")
	if err := Build(dbPath, BuildSources{
		TranslationMD5TSV: md5Path,
		PredictionsTSV:    predPath,
	}, func(string, ...any) {}); err != nil {
		t.Fatalf("Build: %v", err)
	}

	store, err := Open(dbPath)
	if err != nil {
		t.Fatalf("Open: %v", err)
	}
	defer store.Close()

	cases := []struct {
		analysis string
		want     float64
		wantPred string
	}{
		{"sift", 0.0, "deleterious"},
		{"polyphen_humvar", 0.963, "probably_damaging"},
	}
	for _, c := range cases {
		got, ok := store.Lookup(md5hex, c.analysis, 600, 'E')
		if !ok {
			t.Errorf("%s: no prediction for position 600 E; the record was truncated", c.analysis)
			continue
		}
		if got.Score != c.want || got.Pred != c.wantPred {
			t.Errorf("%s = %v/%q, want %v/%q", c.analysis, got.Score, got.Pred, c.want, c.wantPred)
		}
	}
}

// TestOnlyAnUnescapedNewlineEndsARecord pins the rule the splitter follows,
// including the case that makes it subtle: a backslash that is itself escaped
// leaves the newline after it a real delimiter.
func TestOnlyAnUnescapedNewlineEndsARecord(t *testing.T) {
	in := []byte("a\\\nb\nc\\\\\nd")
	var got []string
	data := in
	for len(data) > 0 {
		adv, tok, err := splitEscapedLines(data, true)
		if err != nil || adv == 0 {
			break
		}
		got = append(got, string(tok))
		data = data[adv:]
	}
	want := []string{"a\\\nb", "c\\\\", "d"}
	if len(got) != len(want) {
		t.Fatalf("got %d records %q, want %d %q", len(got), got, len(want), want)
	}
	for i := range want {
		if got[i] != want[i] {
			t.Errorf("record %d = %q, want %q", i, got[i], want[i])
		}
	}
}
