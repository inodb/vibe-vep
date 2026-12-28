package annotate

import (
	"strings"
	"testing"

	"github.com/inodb/vibe-vep/internal/cache"
)

// stopLostSpanTranscript carries a CDS long enough to name a range in, ending
// in a terminator the way the cache keeps it.
//
// 50 codons: Met, 48 residues, Ter. Codon 27 is CAG (Gln) and codon 36 is CAT
// (His), which are the two the real CTNNB1 cases name their start at.
func stopLostSpanTranscript() *cache.Transcript {
	codons := make([]string, 0, 50)
	codons = append(codons, "ATG")
	for i := 2; i <= 49; i++ {
		switch i {
		case 27:
			codons = append(codons, "CAG") // Gln
		case 36:
			codons = append(codons, "CAT") // His
		case 40:
			codons = append(codons, "CCT") // Pro
		default:
			codons = append(codons, "GCT") // Ala
		}
	}
	codons = append(codons, "TAA") // the terminator, codon 50
	return &cache.Transcript{
		ID:          "ENST_STOPSPAN",
		Chrom:       "3",
		Strand:      1,
		Biotype:     "protein_coding",
		CDSStart:    1000,
		CDSEnd:      1149,
		Exons:       []cache.Exon{{Number: 1, Start: 1000, End: 1149, CDSStart: 1000, CDSEnd: 1149, Frame: 0}},
		CDSSequence: strings.Join(codons, ""),
	}
}

// A deletion that takes the stop codon with it is named by the residues it
// removes, and says nothing about where translation now ends.
func TestDeletionThroughTheStopIsNamedAsARange(t *testing.T) {
	tr := stopLostSpanTranscript()

	tests := []struct {
		name        string
		consequence string
		hgvsc       string
		before      string
		want        string
	}{
		{
			// CTNNB1 c.78_428del, scaled onto this CDS: c.78 is codon 26's
			// last base, so the name starts at 27, and the splice terms put
			// Ter at the end. The frameshift name it replaces is what we
			// used to write.
			name:        "a span that destroys a splice site ends at Ter",
			consequence: "splice_acceptor_variant,splice_donor_variant,stop_lost,inframe_deletion",
			hgvsc:       "ENST_STOPSPAN.1:c.78_128del",
			before:      "p.Gln26AsnfsTer11",
			want:        "p.Gln27_Ter43delextTer?",
		},
		{
			// Inside one exon there is no splice site, so the end residue is
			// the one the reference peptide has -- here the real terminator
			// at codon 50.
			name:        "a span inside the exon reads its end off the peptide",
			consequence: "inframe_deletion,stop_lost",
			hgvsc:       "ENST_STOPSPAN.1:c.118_150del",
			before:      "p.Ala40_Ter50del",
			want:        "p.Pro40_Ter50delextTer?",
		},
		{
			// c.106 is a codon's first base, so no residue survives at the
			// opening codon and the start is not advanced.
			name:        "a codon's first base does not advance the start",
			consequence: "splice_donor_variant,stop_lost,inframe_deletion",
			hgvsc:       "ENST_STOPSPAN.1:c.106_141del",
			before:      "p.Ala36fs",
			want:        "p.His36_Ter47delextTer?",
		},
	}
	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{Consequence: tc.consequence, HGVSc: tc.hgvsc, HGVSp: tc.before}
			nameDeletionThroughTheStop(tr, result)
			if result.HGVSp != tc.want {
				t.Errorf("HGVSp = %q, want %q", result.HGVSp, tc.want)
			}
		})
	}
}

// The range form is only for a deletion that removes a run of codons. Every
// other shape keeps the name it already had, because those names are right.
func TestDeletionThroughTheStopLeavesEverythingElseAlone(t *testing.T) {
	tr := stopLostSpanTranscript()

	tests := []struct {
		name        string
		consequence string
		hgvsc       string
		before      string
	}{
		{
			// The ordinary stop-lost extension: one codon, already correct.
			name:        "a change confined to the stop codon",
			consequence: "stop_lost",
			hgvsc:       "ENST_STOPSPAN.1:c.148_149del",
			before:      "p.Ter50XaaextTer?",
		},
		{
			name:        "a deletion with no stop_lost",
			consequence: "inframe_deletion",
			hgvsc:       "ENST_STOPSPAN.1:c.78_128del",
			before:      "p.Gln27_Ala43del",
		},
		{
			name:        "an insertion",
			consequence: "stop_lost,inframe_insertion",
			hgvsc:       "ENST_STOPSPAN.1:c.78_79insAAA",
			before:      "p.Ter50XaaextTer?",
		},
		{
			// A frameshift keeps the fs form even when it carries the stop
			// codon away: 3:49721463 AACCC, five coding bases, stays
			// p.Ter726ProfsTer?. The coding length the name reports is what
			// separates the two.
			name:        "a deletion out of frame",
			consequence: "stop_lost,frameshift_variant",
			hgvsc:       "ENST_STOPSPAN.1:c.106_140del",
			before:      "p.Ala36fs",
		},
		{
			// An intronic end gives VEP no second codon, and it names no
			// range for one.
			name:        "a deletion ending in an intron",
			consequence: "splice_donor_variant,stop_lost,frameshift_variant",
			hgvsc:       "ENST_STOPSPAN.1:c.78_128+5del",
			before:      "p.Gln26fs",
		},
		{
			name:        "a protein call already withdrawn",
			consequence: "splice_donor_variant,stop_lost,inframe_deletion",
			hgvsc:       "ENST_STOPSPAN.1:c.78_128del",
			before:      "",
		},
	}
	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{Consequence: tc.consequence, HGVSc: tc.hgvsc, HGVSp: tc.before}
			if tc.before == "" {
				result.SuppressHGVSp = true
			}
			nameDeletionThroughTheStop(tr, result)
			if result.HGVSp != tc.before {
				t.Errorf("HGVSp = %q, want it left at %q", result.HGVSp, tc.before)
			}
		})
	}
}
