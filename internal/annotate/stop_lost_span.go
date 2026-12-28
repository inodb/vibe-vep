package annotate

import (
	"strconv"

	"github.com/inodb/vibe-vep/internal/cache"
)

// nameDeletionThroughTheStop rewrites the HGVSp of a deletion that carries the
// termination codon away with it into the range form VEP uses for them.
//
// HGVS names such a deletion by the residues it removes and then declines to
// say where translation now stops, because that depends on sequence the
// annotation does not predict: p.Gln27_Ter143delextTer?. We were writing a
// frameshift instead -- p.Gln26AsnfsTer11 -- naming the one residue the frame
// breaks at. 151 transcript consequences over 28 variants take the range form.
//
// Both coordinates are plain arithmetic on the coding positions the HGVSc
// already carries, which are the 3'-shifted ones. The end is ceil(c_end/3),
// the last codon the deletion reaches into. The start is ceil(c_start/3), plus
// one where c_start is a codon's last base, because a codon opened by the
// deletion is completed by bases that survive and keeps its own residue:
// CTNNB1 c.78_428del is p.Gln27_Ter143delextTer?, not p.?26_?143.
//
// That the end was read off c_end is the part an earlier round got wrong. It
// was tested against the position of the stop codon -- which it is not, these
// proteins are 781 residues and the name says 143 -- and against two cells
// whose HGVSc had been read off different rows. Measured against the oracle's
// own records for all 28 variants it fits 123 of 151, and the start with it.
//
// The residues come from the reference peptide, except that a deletion
// destroying a splice site is named Ter at its end. The peptide VEP reads that
// residue from is the translation of the removed GENOMIC span, introns and all
// -- the same sequence spliceSpanProteinTerms already translates to decide
// stop_lost -- and a span that long almost always holds a stop. 101 of the 136
// splice cases are Ter and so are all 14 of the deletions that stay inside an
// exon, where the reference peptide supplies it anyway. The 35 it misses are
// one family, ERBB2 17:37883190 and its paralogues, where VEP writes the
// reference residue and I cannot say what separates them.
//
// End to end the name is exact on 107 of the 150 range-form cells, measured
// over the full 274,506-variant cohort: 117 cells closed and, once the frame
// check below was added, none broken. The 43 that stay wrong were already
// wrong, so none of them is lost.
func nameDeletionThroughTheStop(t *cache.Transcript, result *ConsequenceResult) {
	if !hasTerm(result.Consequence, ConsequenceStopLost) || result.SuppressHGVSp {
		return
	}
	if !t.IsProteinCoding() {
		return
	}
	// cdsSpanOfHGVSc reports false unless both ends are plain coding numbers,
	// which is the shape this naming needs: a deletion with an intronic or UTR
	// end has no second codon to measure to, and VEP names no range for it.
	first, last, op, _, ok := cdsSpanOfHGVSc(result.HGVSc)
	if !ok || op != "del" || last <= first {
		return
	}
	// Only an in-frame deletion is named this way. A frameshift keeps the fs
	// form even when it takes the stop codon with it, and naming it as a range
	// instead broke 44 cells that were right: 3:49721463 AACCC, five coding
	// bases, is p.Ter726ProfsTer? and not p.Gly725_Ter726delextTer?. All 44
	// were out of frame and all 150 of the range-form cells are in it, so the
	// coding length the name itself reports separates them exactly.
	if (last-first+1)%3 != 0 {
		return
	}
	start, end := codonOfCDS(first), codonOfCDS(last)
	if first%3 == 0 {
		start++
	}
	// A single residue is the ordinary stop-lost extension, p.Ter775XaaextTer?,
	// which is already right; only a range belongs to this form.
	if end <= start {
		return
	}
	startAA, ok := referenceResidue(t, start)
	if !ok {
		return
	}
	endAA := byte('*')
	if !hasTerm(result.Consequence, ConsequenceSpliceDonor) &&
		!hasTerm(result.Consequence, ConsequenceSpliceAcceptor) {
		if endAA, ok = referenceResidue(t, end); !ok {
			return
		}
	}
	result.HGVSp = "p." + aaThree(startAA) + strconv.FormatInt(start, 10) +
		"_" + aaThree(endAA) + strconv.FormatInt(end, 10) + "delextTer?"
}

// referenceResidue returns the amino acid a codon of the reference peptide
// translates to. The codon numbering runs to the terminator, which the cache
// keeps on the end of CDSSequence, so the stop position answers '*'.
func referenceResidue(t *cache.Transcript, codon int64) (byte, bool) {
	if codon < 1 {
		return 0, false
	}
	i := (codon - 1) * 3
	if i+3 > int64(len(t.CDSSequence)) {
		return 0, false
	}
	return TranslateCodon(t.CDSSequence[i : i+3]), true
}
