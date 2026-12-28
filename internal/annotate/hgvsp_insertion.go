package annotate

import (
	"strconv"
	"strings"

	"github.com/inodb/vibe-vep/internal/cache"
)

// nameInframeInsertionTheWayVEPDoes writes the protein name of an in-frame
// insertion by the route Ensembl VEP takes, which is not the route HGVS
// describes.
//
// VEP works on the peptides of the codons the insertion touches, not on the
// whole protein. It clips the residues the reference and the mutant share,
// walks the remainder 3' past identical residues, and then asks whether the
// residues immediately before where it stopped spell the insertion -- that
// last test reading from start-len(alt)-1, one residue further back than the
// walk left it. In a run of identical residues the two steps do not cancel,
// so VEP names the duplication one residue short of the 3'-most position
// HGVS asks for: SMARCA2 9:2039776 inserts a CAG into a glutamine run that
// ends at 238 and VEP writes p.Gln237dup.
//
// The run is where this shows: 1,163 of the cohort's 1,312 duplications are
// named identically by both, and the 149 that are not all sit in a repeat.
// Reproducing the route rather than subtracting one covers the insertions
// VEP writes as p.Xaa1_Xaa2insYaa as well -- a model of this function
// matched VEP on 1,552 of the cohort's 1,553 namable in-frame insertions,
// the one exception being a 5'-incomplete CDS, which is excluded below.
func nameInframeInsertionTheWayVEPDoes(t *cache.Transcript, result *ConsequenceResult) {
	if result.SuppressHGVSp || !t.IsProteinCoding() || len(t.CDSSequence) < 3 {
		return
	}
	if t.CDSStartOffset != 0 {
		// A 5'-incomplete CDS is padded to a codon boundary here but not in
		// VEP, so the two do not index the same peptide. RYBP
		// ENST00000477973 c.365_366insGAA is the cohort's only case.
		return
	}
	if !inframeInsertionAlone(result.Consequence) {
		return
	}
	point, inserted, ok := cdsInsertionOfHGVSc(result.HGVSc, t)
	if !ok || len(inserted)%3 != 0 || len(inserted) == 0 {
		return
	}
	name, start, end, ok := vepInsertionProteinName(t, point, inserted)
	if !ok {
		return
	}
	result.HGVSp = name
	result.ProteinPosition = start
	result.ProteinEndPosition = end
}

// inframeInsertionAlone reports whether the consequence is an in-frame
// insertion and nothing that sends VEP down another protein route. A stop
// gained or lost, a frameshift, a lost start and a splice-site call each
// have their own naming, already written elsewhere.
func inframeInsertionAlone(consequence string) bool {
	if !hasTerm(consequence, ConsequenceInframeInsertion) {
		return false
	}
	for _, term := range []string{
		ConsequenceFrameshiftVariant,
		ConsequenceStopGained,
		ConsequenceStopLost,
		ConsequenceStopRetained,
		ConsequenceStartLost,
		ConsequenceStartRetained,
		ConsequenceSpliceDonor,
		ConsequenceSpliceAcceptor,
		ConsequenceProteinAltering,
		ConsequenceIncompleteTerminalCodon,
	} {
		if hasTerm(consequence, term) {
			return false
		}
	}
	return true
}

// cdsInsertionOfHGVSc reads the CDS position an insertion sits after, and the
// bases it adds, out of the name already written for it. Both forms are
// accepted: "c.351_353dup" adds a copy of c.351_353 after c.353, and
// "c.353_354insCAG" adds CAG after c.353. The position returned indexes
// CDSSequence, so it is the padded one.
func cdsInsertionOfHGVSc(hgvsc string, t *cache.Transcript) (point int64, inserted string, ok bool) {
	if i := strings.Index(hgvsc, ":c."); i >= 0 {
		hgvsc = hgvsc[i+3:]
	} else if strings.HasPrefix(hgvsc, "c.") {
		hgvsc = hgvsc[2:]
	} else {
		return 0, "", false
	}
	k := strings.IndexFunc(hgvsc, func(r rune) bool { return r >= 'a' && r <= 'z' })
	if k < 0 {
		return 0, "", false
	}
	rangeStr, rest := hgvsc[:k], hgvsc[k:]
	first, last, ok := plainCDSRange(rangeStr)
	if !ok {
		return 0, "", false
	}
	first += int64(t.CDSStartOffset)
	last += int64(t.CDSStartOffset)
	switch {
	case rest == "dup":
		if first < 1 || last > int64(len(t.CDSSequence)) {
			return 0, "", false
		}
		return last, t.CDSSequence[first-1 : last], true
	case strings.HasPrefix(rest, "ins"):
		seq := rest[len("ins"):]
		if seq == "" || last != first+1 {
			return 0, "", false
		}
		for i := 0; i < len(seq); i++ {
			if strings.IndexByte("ACGT", seq[i]) < 0 {
				return 0, "", false
			}
		}
		return first, seq, true
	}
	return 0, "", false
}

// plainCDSRange parses "351_353" or "353". A name carrying an intron offset
// or a UTR position is not one of these and is refused.
func plainCDSRange(s string) (first, last int64, ok bool) {
	a, b := s, s
	if i := strings.IndexByte(s, '_'); i >= 0 {
		a, b = s[:i], s[i+1:]
	}
	first, err1 := strconv.ParseInt(a, 10, 64)
	last, err2 := strconv.ParseInt(b, 10, 64)
	if err1 != nil || err2 != nil || first < 1 || last < first {
		return 0, 0, false
	}
	return first, last, true
}

// vepInsertionProteinName walks VEP's own steps for an in-frame insertion of
// `inserted` after CDS position `point`, and returns the name and the
// residues it spans.
func vepInsertionProteinName(t *cache.Transcript, point int64, inserted string) (name string, start, end int64, ok bool) {
	// The peptide VEP reads for context stops before the stop codon; the one
	// it re-translates for the duplication test keeps it.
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

	var ref, alt string
	if point%3 == 0 {
		// The insertion falls between two codons, so no reference residue is
		// touched and the added peptide stands alone.
		start, end = point/3+1, point/3
		alt = translatePeptide(inserted)
	} else {
		codon := (point + 2) / 3
		aa, found := residue(codon)
		if !found {
			return "", 0, 0, false
		}
		if codon*3 > int64(len(t.CDSSequence)) {
			return "", 0, 0, false
		}
		ref = string(aa)
		alt = translatePeptide(t.CDSSequence[(codon-1)*3:point] + inserted + t.CDSSequence[point:codon*3])
		start, end = codon, codon
	}
	if strings.ContainsRune(alt, '*') || strings.ContainsRune(ref, '*') {
		return "", 0, 0, false
	}

	// Clip what the two share, from the front and then from the back,
	// remembering the front so the duplication test can look at it.
	shared := ""
	for i, n := 0, len(ref); i < n; i++ {
		if ref == "" || alt == "" || ref[0] != alt[0] {
			break
		}
		start++
		shared += string(ref[0])
		ref, alt = ref[1:], alt[1:]
	}
	for n := len(ref); n > 0; n-- {
		if ref == "" || alt == "" || ref[len(ref)-1] != alt[len(alt)-1] {
			break
		}
		ref, alt = ref[:len(ref)-1], alt[:len(alt)-1]
		end--
	}
	if ref != "" || alt == "" {
		// Not an insertion once clipped -- a substitution or a delins, each
		// named elsewhere.
		return "", 0, 0, false
	}
	// Clipping that leaves the addition spelling the end of what it clipped
	// moves the start back, and VEP keeps that move even though it decides
	// the kind of change again straight afterwards and calls it an insertion.
	if off := len(shared) - len(alt); off >= 0 && shared[off:] == alt {
		start -= int64(len(alt))
	}

	// Walk the addition 3' past residues it matches, rotating it as VEP does.
	if post := end + 1; peptide > post {
		rotating := []byte(alt)
		for n := int64(0); n <= (peptide-post+1)-int64(len(rotating)); n++ {
			aa, found := residue(post + n)
			if !found || aa != rotating[0] {
				break
			}
			start++
			end++
			rotating = append(rotating[1:], rotating[0])
		}
		alt = string(rotating)
	}

	// Read back the residues before where the walk stopped. VEP starts that
	// read one residue further back than the walk left it, which is what
	// shifts a duplication inside a repeat.
	if from := start - int64(len(alt)); from >= 1 && from+int64(len(alt))-1 <= peptide {
		match := true
		for i := int64(0); i < int64(len(alt)); i++ {
			aa, found := residue(from + i)
			if !found || aa != alt[i] {
				match = false
				break
			}
		}
		if match {
			end = start - 1
			start = from
			return "p." + duplicatedPeptideName(alt, start, end) + "dup", start, end, true
		}
	}

	// Not a duplication: VEP brackets the addition with the two residues it
	// sits between.
	anchor := min64(start, end)
	left, okLeft := residue(anchor)
	right, okRight := residue(anchor + 1)
	if !okLeft || !okRight || anchor+1 > peptide {
		return "", 0, 0, false
	}
	lo, hi := start, end
	if lo > hi {
		lo, hi = hi, lo
	}
	return "p." + aaThree(left) + strconv.FormatInt(lo, 10) + "_" +
		aaThree(right) + strconv.FormatInt(hi, 10) + "ins" + threeLetterPeptide(alt), lo, hi, true
}

// duplicatedPeptideName writes the one residue of a single duplication, or
// the first and last of a longer one. VEP spells both ends out of the
// duplicated peptide itself rather than out of the reference.
func duplicatedPeptideName(alt string, start, end int64) string {
	if start >= end {
		return threeLetterPeptide(alt) + strconv.FormatInt(start, 10)
	}
	return aaThree(alt[0]) + strconv.FormatInt(start, 10) + "_" +
		aaThree(alt[len(alt)-1]) + strconv.FormatInt(end, 10)
}

// translatePeptide reads a run of whole codons.
func translatePeptide(cds string) string {
	var b strings.Builder
	for i := 0; i+3 <= len(cds); i += 3 {
		b.WriteByte(TranslateCodon(cds[i : i+3]))
	}
	return b.String()
}

// threeLetterPeptide spells a peptide the way HGVS does.
func threeLetterPeptide(peptide string) string {
	var b strings.Builder
	for i := 0; i < len(peptide); i++ {
		b.WriteString(aaThree(peptide[i]))
	}
	return b.String()
}
