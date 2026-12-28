package annotate

import (
	"testing"

	"github.com/inodb/vibe-vep/internal/vcf"
)

// An in-frame deletion is a plain deletion only while nothing survives of the
// codons at its ends.
func TestInframeDeletionIsNamedTheWayVEPNamesIt(t *testing.T) {
	for _, tc := range []struct {
		name        string
		consequence string
		hgvsc       string
		ref         string
		want        string
	}{
		{
			// Codons 27 and 28 whole: nothing is left to fuse.
			name:        "a deletion of whole codons",
			consequence: ConsequenceInframeDeletion,
			hgvsc:       "ENST_STOPSPAN:c.79_84del",
			ref:         "GCTGCT",
			want:        "p.Gln27_Ala28del",
		},
		{
			// Shifted one base along, the halves of codons 27 and 29 meet
			// and spell a proline, which is what VEP names.
			name:        "a deletion whose ends fuse into a new residue",
			consequence: ConsequenceInframeDeletion,
			hgvsc:       "ENST_STOPSPAN:c.80_85del",
			ref:         "GCTGCT",
			want:        "p.Gln27_Ala29delinsPro",
		},
		{
			// The same deletion with an intron inside it: how far apart its
			// ends sit on the genome says nothing about how much coding
			// sequence went, and the c. name already says. ERBB2
			// 17:37866070_37866399del loses 330 genomic bases and 126 coding
			// ones, and is p.Pro194_Cys235del.
			name:        "a deletion that swallows an intron",
			consequence: ConsequenceInframeDeletion,
			hgvsc:       "ENST_STOPSPAN:c.79_84del",
			ref:         "GCTGCTGGGGGGGGGGGCT",
			want:        "p.Gln27_Ala28del",
		},
		{
			// Taking the stop codon with it, cleanly: the extTer form.
			name:        "a deletion of whole codons through the stop",
			consequence: ConsequenceInframeDeletion + "," + ConsequenceStopLost,
			hgvsc:       "ENST_STOPSPAN:c.145_150del",
			ref:         "GCTTAA",
			want:        "p.Ala49_Ter50delextTer?",
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{
				Consequence: tc.consequence,
				HGVSc:       tc.hgvsc,
				HGVSp:       "p.SENTINEL",
			}
			nameInframeDeletionTheWayVEPDoes(&vcf.Variant{Chrom: "3", Pos: 1000, Ref: tc.ref, Alt: "-"}, stopLostSpanTranscript(), result)
			if result.HGVSp != tc.want {
				t.Errorf("HGVSp = %q, want %q", result.HGVSp, tc.want)
			}
		})
	}
}

// Anything this route does not describe keeps the name it already had.
func TestInframeDeletionNamingLeavesEverythingElseAlone(t *testing.T) {
	for _, tc := range []struct {
		name        string
		consequence string
		hgvsc       string
		ref         string
		hgvsp       string
		suppress    bool
	}{
		{
			name:        "an out-of-frame deletion",
			consequence: ConsequenceFrameshiftVariant,
			hgvsc:       "ENST_STOPSPAN:c.79_82del",
			ref:         "GCTG",
			hgvsp:       "p.SENTINEL",
		},
		{
			name:        "a deletion reaching into an intron",
			consequence: ConsequenceInframeDeletion,
			hgvsc:       "ENST_STOPSPAN:c.79_81+3del",
			ref:         "GCTGCT",
			hgvsp:       "p.SENTINEL",
		},
		{
			name:        "an insertion",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_STOPSPAN:c.79_80insGCT",
			ref:         "",
			hgvsp:       "p.SENTINEL",
		},
		{
			// An intron went with it and the stop codon too, so VEP names the
			// residues out of a translation of the whole genomic span, which
			// the coding sequence cannot reproduce.
			name:        "a deletion that swallows an intron and the stop",
			consequence: ConsequenceInframeDeletion + "," + ConsequenceStopLost,
			hgvsc:       "ENST_STOPSPAN:c.145_150del",
			ref:         "GCTTAAGGGGGGGGGGGGG",
			hgvsp:       "p.SENTINEL",
		},
		{
			name:        "a change VEP declines to describe",
			consequence: ConsequenceInframeDeletion,
			hgvsc:       "ENST_STOPSPAN:c.79_84del",
			ref:         "GCTGCT",
			hgvsp:       "",
			suppress:    true,
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{
				Consequence:   tc.consequence,
				HGVSc:         tc.hgvsc,
				HGVSp:         tc.hgvsp,
				SuppressHGVSp: tc.suppress,
			}
			nameInframeDeletionTheWayVEPDoes(&vcf.Variant{Chrom: "3", Pos: 1000, Ref: tc.ref, Alt: "-"}, stopLostSpanTranscript(), result)
			if result.HGVSp != tc.hgvsp {
				t.Errorf("HGVSp = %q, want it left at %q", result.HGVSp, tc.hgvsp)
			}
		})
	}
}
