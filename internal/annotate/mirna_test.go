package annotate

import (
	"testing"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// fakeMature answers for one transcript, the way the release's table does.
type fakeMature map[string][][2]int64

func (f fakeMature) MatureProducts(transcriptID string) [][2]int64 {
	return f[transcriptID]
}

// MIR21's precursor, on the reverse strand of chromosome 16, with its one
// mature product at transcript offsets 38-57 -- which is 16:72821616-72821635
// on the genome.
func mirnaTranscript() *cache.Transcript {
	return &cache.Transcript{
		ID:           "ENST00000584072",
		Chrom:        "16",
		Strand:       -1,
		Biotype:      "miRNA",
		Start:        72821592,
		End:          72821672,
		Exons:        []cache.Exon{{Number: 1, Start: 72821592, End: 72821672}},
		ExonCumBases: []int64{0},
	}
}

// Only a variant that touches a mature product is mature. The rest of the
// hairpin is an exon of a transcript that codes for nothing, like any other.
func TestMatureMiRNANeedsAMatureProduct(t *testing.T) {
	tr := mirnaTranscript()
	mature := fakeMature{tr.ID: {{38, 57}}}

	for _, tc := range []struct {
		name string
		v    *vcf.Variant
		want string
	}{
		{
			name: "inside the mature product",
			v:    &vcf.Variant{Chrom: "16", Pos: 72821620, Ref: "C", Alt: "T"},
			want: ConsequenceMatureMiRNA,
		},
		{
			name: "reaching into it from outside",
			v:    &vcf.Variant{Chrom: "16", Pos: 72821610, Ref: "CCGCCGCCA", Alt: ""},
			want: ConsequenceMatureMiRNA,
		},
		{
			name: "stopping one base short of it",
			v:    &vcf.Variant{Chrom: "16", Pos: 72821613, Ref: "CCG", Alt: ""},
			want: ConsequenceNonCodingExon,
		},
		{
			name: "elsewhere in the hairpin",
			v:    &vcf.Variant{Chrom: "16", Pos: 72821594, Ref: "GCC", Alt: ""},
			want: ConsequenceNonCodingExon,
		},
		{
			name: "an insertion between the two bases at its edge",
			v:    &vcf.Variant{Chrom: "16", Pos: 72821616, Ref: "", Alt: "T"},
			want: ConsequenceMatureMiRNA,
		},
		{
			name: "an insertion flush against its edge",
			v:    &vcf.Variant{Chrom: "16", Pos: 72821615, Ref: "", Alt: "T"},
			want: ConsequenceNonCodingExon,
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{Consequence: ConsequenceMatureMiRNA}
			nameMatureMiRNATheWayVEPDoes(tc.v, tr, result, mature)
			if result.Consequence != tc.want {
				t.Errorf("consequence = %q, want %q", result.Consequence, tc.want)
			}
		})
	}
}

// Every mature product counts, not only the first one recorded.
func TestMatureMiRNAReadsBothArms(t *testing.T) {
	tr := mirnaTranscript()
	// The second arm, at offsets 10-20, is 16:72821653-72821663.
	mature := fakeMature{tr.ID: {{38, 57}, {10, 20}}}

	result := &ConsequenceResult{Consequence: ConsequenceMatureMiRNA}
	nameMatureMiRNATheWayVEPDoes(&vcf.Variant{Chrom: "16", Pos: 72821660, Ref: "C", Alt: "T"}, tr, result, mature)
	if result.Consequence != ConsequenceMatureMiRNA {
		t.Errorf("consequence = %q, want %q", result.Consequence, ConsequenceMatureMiRNA)
	}
}

// Without the table nothing is withdrawn: a deployment that has not
// downloaded it keeps the answers it gave before the table existed.
func TestMatureMiRNAWithoutTheTable(t *testing.T) {
	tr := mirnaTranscript()
	v := &vcf.Variant{Chrom: "16", Pos: 72821594, Ref: "GCC", Alt: ""}

	for _, tc := range []struct {
		name   string
		mature MatureMiRNALookup
	}{
		{name: "no lookup at all", mature: nil},
		{name: "a lookup that has no row for the transcript", mature: fakeMature{}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{Consequence: ConsequenceMatureMiRNA}
			nameMatureMiRNATheWayVEPDoes(v, tr, result, tc.mature)
			want := ConsequenceMatureMiRNA
			if tc.mature != nil {
				// A transcript the release does not record a product for
				// touches none, so the term goes.
				want = ConsequenceNonCodingExon
			}
			if result.Consequence != want {
				t.Errorf("consequence = %q, want %q", result.Consequence, want)
			}
		})
	}
}

// The term is replaced where it sits in the list, and nothing else moves.
func TestMatureMiRNAKeepsTheOtherTerms(t *testing.T) {
	tr := mirnaTranscript()
	mature := fakeMature{tr.ID: {{38, 57}}}
	result := &ConsequenceResult{
		Consequence: ConsequenceSpliceRegion + "," + ConsequenceMatureMiRNA,
	}
	nameMatureMiRNATheWayVEPDoes(&vcf.Variant{Chrom: "16", Pos: 72821594, Ref: "GCC", Alt: ""}, tr, result, mature)
	want := ConsequenceSpliceRegion + "," + ConsequenceNonCodingExon
	if result.Consequence != want {
		t.Errorf("consequence = %q, want %q", result.Consequence, want)
	}
}
