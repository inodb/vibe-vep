package annotate

import (
	"strings"
	"testing"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// A transcript with two exons, so an insertion can be placed at the far edge
// of the last one.
func insertionBoundaryTranscript() *cache.Transcript {
	codons := []string{"ATG"}
	for i := 2; i <= 9; i++ {
		codons = append(codons, "GCT")
	}
	codons = append(codons, "TAA")
	return &cache.Transcript{
		ID:       "ENST_EDGE",
		Chrom:    "3",
		Strand:   1,
		Biotype:  "protein_coding",
		Start:    1000,
		End:      1114,
		CDSStart: 1000,
		CDSEnd:   1114,
		Exons: []cache.Exon{
			{Number: 1, Start: 1000, End: 1014, CDSStart: 1000, CDSEnd: 1014, Frame: 0},
			{Number: 2, Start: 1100, End: 1114, CDSStart: 1100, CDSEnd: 1114, Frame: 0},
		},
		CDSSequence: strings.Join(codons, ""),
	}
}

// An insertion sits between two bases, and VEP counts it as touching a
// transcript only while both of them are inside it.
func TestInsertionAtTheFarEdgeIsOutsideTheTranscript(t *testing.T) {
	tr := insertionBoundaryTranscript()
	tr.BuildCDSIndex()

	for _, tc := range []struct {
		name string
		pos  int64
		want string
	}{
		{
			// The last base of the transcript: the inserted bases land past
			// its end, so VEP reports the gene downstream and nothing else.
			name: "after the last base",
			pos:  1114,
			want: ConsequenceDownstreamGene,
		},
		{
			// One base in: both flanks are inside and the insertion is the
			// transcript's own business.
			name: "inside the last exon",
			pos:  1113,
			want: "",
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			v := &vcf.Variant{Chrom: "3", Pos: tc.pos, Ref: "", Alt: "TTT"}
			got := PredictConsequence(v, tr)
			if tc.want == "" {
				if hasTerm(got.Consequence, ConsequenceDownstreamGene) {
					t.Errorf("consequence = %q, want something inside the transcript", got.Consequence)
				}
				return
			}
			if got.Consequence != tc.want {
				t.Errorf("consequence = %q, want %q", got.Consequence, tc.want)
			}
		})
	}
}
