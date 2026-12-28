package annotate

import (
	"strings"
	"testing"

	"github.com/inodb/vibe-vep/internal/cache"
)

// A CDS with a run of glutamines spelled by two different codons, which is
// what makes VEP's route visible: the amino-acid run reaches further 3' than
// the nucleotide repeat does.
//
//	codon  1      ATG  Met
//	codons 2..9   CAG  Gln   (the run starts)
//	codon  10     CAA  Gln   (same residue, different codon)
//	codons 11,12  CAG  Gln   (the run ends at 12)
//	codon  13     CCG  Pro
//	codons 14..19 GCT  Ala
//	codon  20     TAA  Ter
func glutamineRunTranscript() *cache.Transcript {
	codons := make([]string, 0, 20)
	codons = append(codons, "ATG")
	for i := 2; i <= 19; i++ {
		switch {
		case i == 10:
			codons = append(codons, "CAA")
		case i <= 12:
			codons = append(codons, "CAG")
		case i == 13:
			codons = append(codons, "CCG")
		default:
			codons = append(codons, "GCT")
		}
	}
	codons = append(codons, "TAA")
	return &cache.Transcript{
		ID:          "ENST_QRUN",
		Chrom:       "9",
		Strand:      1,
		Biotype:     "protein_coding",
		CDSStart:    1000,
		CDSEnd:      1059,
		Exons:       []cache.Exon{{Number: 1, Start: 1000, End: 1059, CDSStart: 1000, CDSEnd: 1059, Frame: 0}},
		CDSSequence: strings.Join(codons, ""),
	}
}

// VEP names a duplication inside a repeat one residue short of the 3'-most
// position, and that is the name genome-nexus serves.
func TestInframeInsertionIsNamedTheWayVEPNamesIt(t *testing.T) {
	tests := []struct {
		name        string
		consequence string
		hgvsc       string
		want        string
	}{
		{
			// The insertion point c.35 sits inside codon 12, so VEP's clip
			// takes the first residue off and its read-back lands one short
			// of the run's end at codon 12.
			name:        "a duplication inside a run stops one residue short",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.33_35dup",
			want:        "p.Gln11dup",
		},
		{
			// The same addition placed at a codon boundary: nothing is
			// clipped, so the walk and the read-back cancel and the name is
			// the 3'-most position after all.
			name:        "a duplication on a codon boundary reaches the end of the run",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.28_30dup",
			want:        "p.Gln12dup",
		},
		{
			// VEP writes an insertion rather than a duplication when the
			// added residue does not repeat what precedes it, and brackets
			// it with the two residues it falls between.
			name:        "an addition that repeats nothing is bracketed",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.39_40insGGG",
			want:        "p.Pro13_Ala14insGly",
		},
		{
			// The duplication of two residues keeps the range form, with
			// both ends read off the duplicated peptide.
			name:        "a two-residue duplication is written as a range",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.37_42dup",
			want:        "p.Pro13_Ala14dup",
		},
	}

	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{Consequence: tc.consequence, HGVSc: tc.hgvsc, HGVSp: "p.SENTINEL"}
			nameInframeInsertionTheWayVEPDoes(glutamineRunTranscript(), result)
			if result.HGVSp != tc.want {
				t.Errorf("HGVSp = %q, want %q", result.HGVSp, tc.want)
			}
		})
	}
}

// Everything that is not a plain in-frame insertion keeps the name it already
// had.
func TestInframeInsertionNamingLeavesEverythingElseAlone(t *testing.T) {
	tests := []struct {
		name        string
		consequence string
		hgvsc       string
		transcript  func() *cache.Transcript
		suppress    bool
	}{
		{
			name:        "a deletion",
			consequence: ConsequenceInframeDeletion,
			hgvsc:       "ENST_QRUN:c.33_35del",
			transcript:  glutamineRunTranscript,
		},
		{
			name:        "an insertion that also gains a stop",
			consequence: ConsequenceStopGained + "," + ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.33_35dup",
			transcript:  glutamineRunTranscript,
		},
		{
			name:        "an insertion in an intron",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.33+2_33+3insGGG",
			transcript:  glutamineRunTranscript,
		},
		{
			name:        "an insertion whose protein call is withdrawn",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.33_35dup",
			transcript:  glutamineRunTranscript,
			suppress:    true,
		},
		{
			name:        "a 5'-incomplete CDS, which VEP numbers differently",
			consequence: ConsequenceInframeInsertion,
			hgvsc:       "ENST_QRUN:c.33_35dup",
			transcript: func() *cache.Transcript {
				tr := glutamineRunTranscript()
				tr.CDSStartOffset = 2
				return tr
			},
		},
	}

	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			result := &ConsequenceResult{
				Consequence:   tc.consequence,
				HGVSc:         tc.hgvsc,
				HGVSp:         "p.SENTINEL",
				SuppressHGVSp: tc.suppress,
			}
			nameInframeInsertionTheWayVEPDoes(tc.transcript(), result)
			if result.HGVSp != "p.SENTINEL" {
				t.Errorf("HGVSp = %q, want it left at p.SENTINEL", result.HGVSp)
			}
		})
	}
}
