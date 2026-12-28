// Package ensemblmirna reads where the mature products of a microRNA sit
// along their precursor, which an Ensembl release records as a transcript
// attribute.
//
// A microRNA transcript is a hairpin of some eighty bases from which one or
// two mature products of about twenty-two are cut. VEP reports
// mature_miRNA_variant only for a variant that touches one of those products
// and non_coding_transcript_exon_variant for the rest of the hairpin, so
// without the coordinates the two cannot be told apart and every exonic base
// of every microRNA looks mature. The release stores them under the
// attribute Ensembl calls miRNA, as a pair of offsets along the spliced
// transcript: "38-57".
package ensemblmirna

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"os"
	"strconv"
	"strings"
)

// Store answers by transcript identifier. A mature product is a pair of
// offsets along the spliced transcript, 1-based and inclusive, exactly as the
// release writes it.
type Store struct {
	mature map[string][][2]int64
}

// Len reports how many transcripts carry a mature product.
func (s *Store) Len() int {
	if s == nil {
		return 0
	}
	return len(s.mature)
}

// MatureProducts returns the mature products of a transcript, in the order
// the release records them, or nil for a transcript that has none. A version
// suffix is ignored.
func (s *Store) MatureProducts(transcriptID string) [][2]int64 {
	if s == nil || transcriptID == "" {
		return nil
	}
	if i := strings.IndexByte(transcriptID, '.'); i >= 0 {
		transcriptID = transcriptID[:i]
	}
	return s.mature[transcriptID]
}

// Load reads the reduced table Reduce writes.
func Load(path string) (*Store, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, fmt.Errorf("open mature miRNA table: %w", err)
	}
	defer f.Close()

	mature := make(map[string][][2]int64, 4096)
	scanner := bufio.NewScanner(f)
	scanner.Buffer(make([]byte, 0, 64*1024), 1024*1024)
	for line := 1; scanner.Scan(); line++ {
		text := scanner.Text()
		if text == "" || strings.HasPrefix(text, "#") {
			continue
		}
		c := strings.Split(text, "\t")
		if len(c) < 2 {
			return nil, fmt.Errorf("mature miRNA table line %d: want 2 columns, got %d", line, len(c))
		}
		ranges, err := parseRanges(c[1])
		if err != nil {
			return nil, fmt.Errorf("mature miRNA table line %d: %w", line, err)
		}
		mature[c[0]] = ranges
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("read mature miRNA table: %w", err)
	}
	return &Store{mature: mature}, nil
}

// parseRanges reads the comma separated "38-57,60-80" of one transcript.
func parseRanges(s string) ([][2]int64, error) {
	var out [][2]int64
	for _, part := range strings.Split(s, ",") {
		r, ok := parseRange(part)
		if !ok {
			return nil, fmt.Errorf("malformed range %q", part)
		}
		out = append(out, r)
	}
	return out, nil
}

// parseRange reads one "38-57". VEP matches the first pair of numbers the
// attribute value contains and ignores whatever else is written there, so a
// value it would accept is accepted here too.
func parseRange(s string) ([2]int64, bool) {
	digits := func(i int) (int64, int, bool) {
		j := i
		for j < len(s) && s[j] >= '0' && s[j] <= '9' {
			j++
		}
		if j == i {
			return 0, i, false
		}
		n, err := strconv.ParseInt(s[i:j], 10, 64)
		return n, j, err == nil
	}
	for i := 0; i < len(s); i++ {
		start, j, ok := digits(i)
		if !ok {
			continue
		}
		if j >= len(s) || s[j] != '-' {
			i = j
			continue
		}
		end, _, ok := digits(j + 1)
		if !ok {
			i = j
			continue
		}
		return [2]int64{start, end}, true
	}
	return [2]int64{}, false
}

// Reduce turns three of a release's core tables into the one small table the
// server reads: transcript identifier, then its mature products.
//
// attrib_type names the attribute Ensembl calls miRNA, transcript_attrib
// carries its value against an internal transcript identifier, and transcript
// turns that identifier into the stable one everything else speaks. Only
// transcripts that carry the attribute are written, some three thousand of
// them.
func Reduce(transcriptPath, attribPath, attribTypePath, outPath string) (int, error) {
	typeIDs, err := matureAttributeIDs(attribTypePath)
	if err != nil {
		return 0, err
	}
	if len(typeIDs) == 0 {
		return 0, fmt.Errorf("no miRNA attribute in %s", attribTypePath)
	}

	// transcript_attrib: transcript_id, attrib_type_id, value
	values := make(map[string][]string, 4096)
	if err := eachRow(attribPath, func(c []string) {
		if len(c) < 3 || !typeIDs[c[1]] {
			return
		}
		if _, ok := parseRange(c[2]); !ok {
			return
		}
		values[c[0]] = append(values[c[0]], c[2])
	}); err != nil {
		return 0, err
	}

	out, err := os.Create(outPath)
	if err != nil {
		return 0, fmt.Errorf("create mature miRNA table: %w", err)
	}
	defer out.Close()
	w := bufio.NewWriter(out)
	defer w.Flush()

	// transcript: transcript_id, gene_id, analysis_id, seq_region_id,
	// seq_region_start, seq_region_end, seq_region_strand, display_xref_id,
	// source, biotype, description, is_current, canonical_translation_id,
	// stable_id, version
	written := 0
	if err := eachRow(transcriptPath, func(c []string) {
		if len(c) < 14 {
			return
		}
		got := values[c[0]]
		stable := c[13]
		if len(got) == 0 || stable == "" || stable == `\N` {
			return
		}
		fmt.Fprintf(w, "%s\t%s\n", stable, strings.Join(got, ","))
		written++
	}); err != nil {
		return 0, err
	}
	return written, nil
}

// matureAttributeIDs finds which attribute type holds the mature coordinates.
func matureAttributeIDs(path string) (map[string]bool, error) {
	ids := map[string]bool{}
	err := eachRow(path, func(c []string) {
		if len(c) > 1 && c[1] == "miRNA" {
			ids[c[0]] = true
		}
	})
	return ids, err
}

// eachRow reads a gzipped MySQL dump, tab separated, one row at a time.
func eachRow(path string, fn func([]string)) error {
	f, err := os.Open(path)
	if err != nil {
		return fmt.Errorf("open %s: %w", path, err)
	}
	defer f.Close()
	gz, err := gzip.NewReader(f)
	if err != nil {
		return fmt.Errorf("read %s: %w", path, err)
	}
	defer gz.Close()

	scanner := bufio.NewScanner(gz)
	scanner.Buffer(make([]byte, 0, 64*1024), 8*1024*1024)
	for scanner.Scan() {
		fn(strings.Split(scanner.Text(), "\t"))
	}
	if err := scanner.Err(); err != nil {
		return fmt.Errorf("read %s: %w", path, err)
	}
	return nil
}
