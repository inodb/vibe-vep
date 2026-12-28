package annotate

import (
	"testing"

	"github.com/inodb/vibe-vep/internal/vcf"
)

// VEP reports an insertion against the two codons it falls between, and
// those are neighbours in coding coordinates even where an intron separates
// them on the chromosome.
func TestInsertionProteinSpanCrossesAnIntron(t *testing.T) {
	tr := insertionBoundaryTranscript()
	tr.BuildCDSIndex()

	for _, tc := range []struct {
		name      string
		pos       int64
		wantStart int64
		wantEnd   int64
	}{
		{
			// Between c.15, the last base of exon 1, and c.16, the first of
			// exon 2: codons 5 and 6, though the next base on the
			// chromosome is intronic.
			name: "at the end of an exon", pos: 1014, wantStart: 5, wantEnd: 6,
		},
		{
			// Inside a codon: both ends are that codon.
			name: "inside a codon", pos: 1012, wantStart: 5, wantEnd: 5,
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			start, end := vepProteinSpan(&vcf.Variant{Chrom: "3", Pos: tc.pos, Ref: "", Alt: "TTT"}, tr)
			if start != tc.wantStart || end != tc.wantEnd {
				t.Errorf("span = %d..%d, want %d..%d", start, end, tc.wantStart, tc.wantEnd)
			}
		})
	}
}
