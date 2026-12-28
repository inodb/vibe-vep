package annotate

import "testing"

// TestANonAUGStartStillTranslatesToM pins the rule Ensembl follows when it
// stores a peptide: residue 1 of a complete CDS is M whatever the initiator
// codon spells. MYC and WT1 both start at CUG, and getting this wrong does
// not merely miss their SIFT and PolyPhen scores -- it finds another
// peptide's matrix and reports those numbers instead.
func TestANonAUGStartStillTranslatesToM(t *testing.T) {
	// CTG GAA AAA TAA -> L E K stop, with CTG as the initiator.
	const cds = "CTGGAAAAATAA"

	withInitiator := peptideMD5(cds, true)
	literal := peptideMD5(cds, false)

	if withInitiator == literal {
		t.Fatal("a CUG initiator must not translate the same as a mid-protein CUG")
	}
	// M E K, the peptide Ensembl would have stored.
	if want := peptideMD5("ATGGAAAAATAA", true); withInitiator != want {
		t.Errorf("CUG-initiated peptide md5 = %s, want the same as an AUG-initiated one, %s",
			withInitiator, want)
	}
	// A 5'-incomplete CDS has no initiator, so its first residue stands.
	if want := peptideMD5("CTGGAAAAATAA", false); literal != want {
		t.Errorf("5'-incomplete CDS must keep its first residue")
	}
}
