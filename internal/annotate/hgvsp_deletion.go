package annotate

import (
	"strconv"
	"strings"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// nameInframeDeletionTheWayVEPDoes writes the protein name of an in-frame
// deletion by the route Ensembl VEP takes.
//
// A deletion whose ends do not fall on codon boundaries fuses the surviving
// halves of the first and last codons into a new residue, and VEP names that:
// CTNNB1 ENST00000396183 c.26_403del leaves an Ala where codons 9 and 135
// met, and VEP writes p.Glu9_Ter135delinsAla. Only when the clipped mutant
// peptide is empty is the change a plain deletion, and only then does a lost
// stop earn the extTer form we were writing for all of them.
//
// A model of this function reproduced VEP's name on 7,627 of the cohort's
// 7,644 namable in-frame deletions; the exceptions are 5'-incomplete CDSs,
// which are excluded below because VEP numbers them differently.
func nameInframeDeletionTheWayVEPDoes(v *vcf.Variant, t *cache.Transcript, result *ConsequenceResult) {
	if result.SuppressHGVSp || result.HGVSp == "" || !t.IsProteinCoding() || t.CDSStartOffset != 0 {
		return
	}
	if hasTerm(result.Consequence, ConsequenceFrameshiftVariant) ||
		hasTerm(result.Consequence, ConsequenceStartLost) {
		return
	}
	first, last, ok := cdsDeletionOfHGVSc(result.HGVSc, t)
	if !ok || (last-first+1)%3 != 0 {
		return
	}
	// A deletion that swallows an intron is still described from the coding
	// sequence, and must be: ERBB2 ENST00000269571 17:37866070_37866399del
	// takes out 330 genomic bases but only 126 coding ones, c.580_705del, and
	// VEP names the 42 residues that removes -- p.Pro194_Cys235del, ending at
	// 235 and not at the 303 that dividing the genomic span by three gives.
	//
	// Once it takes the stop codon too, though, the coding sequence stops
	// being enough. VEP then names the residues out of a translation of the
	// genomic span, intron and all, which is a peptide no transcript makes
	// and may hold a stop anywhere: CTNNB1 ENST00000431914 c.102_416del ends
	// at 139 either way, but the coding sequence has a leucine there and VEP
	// writes p.Ile35_Ter139delextTer?. Reproducing that needs the deleted
	// bases in the frame the c. name was shifted into, which we do not have,
	// so those keep whatever name they already had. Measured: naming them
	// from the coding sequence costs 47 cells and saves none.
	if int64(len(v.Ref)) != last-first+1 && hasTerm(result.Consequence, ConsequenceStopLost) {
		return
	}
	name, start, end, ok := vepDeletionProteinName(t, first, last,
		hasTerm(result.Consequence, ConsequenceStopLost))
	if !ok {
		return
	}
	result.HGVSp = name
	result.ProteinPosition = start
	if end > start {
		result.ProteinEndPosition = end
	} else {
		result.ProteinEndPosition = 0
	}
}

// cdsDeletionOfHGVSc reads the CDS span a deletion removes out of the name
// already written for it, in the padded numbering CDSSequence is indexed by.
func cdsDeletionOfHGVSc(hgvsc string, t *cache.Transcript) (first, last int64, ok bool) {
	if i := strings.Index(hgvsc, ":c."); i >= 0 {
		hgvsc = hgvsc[i+3:]
	} else if strings.HasPrefix(hgvsc, "c.") {
		hgvsc = hgvsc[2:]
	} else {
		return 0, 0, false
	}
	k := strings.IndexFunc(hgvsc, func(r rune) bool { return r >= 'a' && r <= 'z' })
	if k < 0 || hgvsc[k:] != "del" {
		return 0, 0, false
	}
	first, last, ok = plainCDSRange(hgvsc[:k])
	if !ok {
		return 0, 0, false
	}
	first += int64(t.CDSStartOffset)
	last += int64(t.CDSStartOffset)
	if first < 1 || last > int64(len(t.CDSSequence)) {
		return 0, 0, false
	}
	return first, last, true
}

// vepDeletionProteinName walks VEP's steps for a deletion of CDS positions
// first..last and returns the name and the residues it spans.
func vepDeletionProteinName(t *cache.Transcript, first, last int64, stopLost bool) (name string, start, end int64, ok bool) {
	full := int64(len(t.CDSSequence) / 3)
	peptide := full
	if cdsEndsInStop(t) {
		peptide--
	}
	residue := func(codon int64) (byte, bool) {
		if codon < 1 || codon > full {
			return 0, false
		}
		i := (codon - 1) * 3
		return TranslateCodon(t.CDSSequence[i : i+3]), true
	}

	firstCodon, lastCodon := (first+2)/3, (last+2)/3
	if lastCodon > full || firstCodon < 1 {
		return "", 0, 0, false
	}
	var ref strings.Builder
	for c := firstCodon; c <= lastCodon; c++ {
		aa, found := residue(c)
		if !found {
			return "", 0, 0, false
		}
		ref.WriteByte(aa)
	}
	// What survives of the codons at either end is read in frame together.
	alt := translatePeptide(t.CDSSequence[(firstCodon-1)*3:first-1] + t.CDSSequence[last:lastCodon*3])

	start, end = firstCodon, lastCodon
	cr, ca := ref.String(), alt
	for i, n := 0, len(cr); i < n; i++ {
		if cr == "" || ca == "" {
			break
		}
		if cr[0] == '*' && ca[0] == '*' {
			return "", 0, 0, false // the stop is remade; no protein change
		}
		if cr[0] != ca[0] {
			break
		}
		start++
		cr, ca = cr[1:], ca[1:]
	}
	for i, n := 0, len(cr); i < n; i++ {
		if cr == "" || ca == "" {
			break
		}
		if cr[len(cr)-1] != ca[len(ca)-1] {
			break
		}
		cr, ca = cr[:len(cr)-1], ca[:len(ca)-1]
		end--
	}
	if cr == "" {
		return "", 0, 0, false // nothing left to delete; not this shape
	}

	if ca == "" {
		// A plain deletion. VEP walks it 3' past residues that repeat it.
		if post := end + 1; peptide > post {
			rotating := []byte(cr)
			for n := int64(0); n <= (peptide-post+1)-int64(len(rotating)); n++ {
				aa, found := residue(post + n)
				if !found || aa != rotating[0] {
					break
				}
				start++
				end++
				rotating = append(rotating[1:], rotating[0])
			}
			cr = string(rotating)
		}
		tail := "del"
		if stopLost {
			// VEP counts the residues to the next stop where it can and
			// writes "?" where it cannot; we have only ever written "?".
			tail = "delextTer?"
		}
		return "p." + spanOfPeptide(cr, start, end) + tail, start, end, true
	}

	// Something is left in the mutant peptide, so the change replaces rather
	// than removes. A stop in what replaces it ends the name there.
	replacement := threeLetterPeptide(ca)
	if i := strings.Index(replacement, "Ter"); i >= 0 {
		replacement = replacement[:i+len("Ter")]
	}
	lo, hi := start, end
	if lo > hi {
		lo, hi = hi, lo
	}
	if lo == hi {
		return "p." + aaThree(cr[0]) + strconv.FormatInt(lo, 10) + "delins" + replacement, lo, hi, true
	}
	return "p." + aaThree(cr[0]) + strconv.FormatInt(lo, 10) + "_" +
		aaThree(cr[len(cr)-1]) + strconv.FormatInt(hi, 10) + "delins" + replacement, lo, hi, true
}

// spanOfPeptide writes one residue and its position, or the first and last of
// a longer stretch.
func spanOfPeptide(peptide string, start, end int64) string {
	if start >= end {
		return threeLetterPeptide(peptide) + strconv.FormatInt(start, 10)
	}
	return aaThree(peptide[0]) + strconv.FormatInt(start, 10) + "_" +
		aaThree(peptide[len(peptide)-1]) + strconv.FormatInt(end, 10)
}
