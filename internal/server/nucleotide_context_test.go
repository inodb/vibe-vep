package server

import (
	"fmt"
	"reflect"
	"testing"

	"github.com/inodb/vibe-vep/internal/vcf"
)

// fakeGenome answers from one chromosome held in memory, 1-based inclusive,
// so a test can say what the reference spells without a 774 MB file.
type fakeGenome struct {
	chrom string
	seq   string // seq[0] is position 1
}

func (g fakeGenome) Range(chrom string, start, end int64) ([]byte, error) {
	if chrom != g.chrom || start < 1 || end > int64(len(g.seq)) {
		return nil, fmt.Errorf("out of range")
	}
	return []byte(g.seq[start-1 : end]), nil
}

func TestTheContextIsTheBaseAndItsTwoNeighbours(t *testing.T) {
	// positions:  1234567
	genome := fakeGenome{chrom: "7", seq: "GGCACTT"}
	v := &vcf.Variant{Chrom: "7", Pos: 4, Ref: "A", Alt: "T"}

	got, ok := nucleotideContextFor(genome, "GRCh37", v, "7:g.4A>T")
	if !ok {
		t.Fatal("a single-base substitution should have a context")
	}
	want := gnNucleotideContext{
		Query:    "7:3..5:1",
		Molecule: "dna",
		ID:       "chromosome:GRCh37:7:3:5:1",
		Seq:      "CAC",
		HGVS:     "7:g.4A>T",
	}
	if !reflect.DeepEqual(got, want) {
		t.Errorf("got %+v\nwant %+v", got, want)
	}
}

// Only a substitution has a context. genome-nexus refuses an indel rather than
// reporting three bases around one end of it, and so must this -- a context of
// the wrong width is worse than none, because nothing downstream can tell.
func TestOnlyASubstitutionHasAContext(t *testing.T) {
	genome := fakeGenome{chrom: "7", seq: "GGCACTT"}
	for _, tc := range []struct {
		name string
		v    *vcf.Variant
	}{
		{"deletion", &vcf.Variant{Chrom: "7", Pos: 4, Ref: "AC", Alt: "A"}},
		{"insertion", &vcf.Variant{Chrom: "7", Pos: 4, Ref: "A", Alt: "AT"}},
		{"maf-style deletion", &vcf.Variant{Chrom: "7", Pos: 4, Ref: "A", Alt: "-"}},
		{"at the very first base", &vcf.Variant{Chrom: "7", Pos: 1, Ref: "G", Alt: "A"}},
		{"off the end", &vcf.Variant{Chrom: "7", Pos: 7, Ref: "T", Alt: "A"}},
		{"unknown chromosome", &vcf.Variant{Chrom: "8", Pos: 4, Ref: "A", Alt: "T"}},
	} {
		if _, ok := nucleotideContextFor(genome, "GRCh37", tc.v, ""); ok {
			t.Errorf("%s: expected no context", tc.name)
		}
	}
}

// Without a reference genome there is nothing to read, and answering with an
// empty seq would look like a real answer to a client.
func TestNoGenomeMeansNoContext(t *testing.T) {
	v := &vcf.Variant{Chrom: "7", Pos: 4, Ref: "A", Alt: "T"}
	if _, ok := nucleotideContextFor(nil, "GRCh37", v, ""); ok {
		t.Error("expected no context without a genome")
	}
}

func TestACommaSeparatedPathSplitsIntoVariants(t *testing.T) {
	got := splitNotations("7:g.140453136A>T, 12:g.25398284C>T ,")
	want := []string{"7:g.140453136A>T", "12:g.25398284C>T"}
	if !reflect.DeepEqual(got, want) {
		t.Errorf("got %q want %q", got, want)
	}
	if n := len(splitNotations(" , ")); n != 0 {
		t.Errorf("a path of separators is no variants, got %d", n)
	}
}
