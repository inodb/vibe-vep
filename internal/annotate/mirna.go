package annotate

import (
	"strings"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// MatureMiRNALookup reports where the mature products of a microRNA sit along
// their precursor: pairs of offsets along the spliced transcript, 1-based and
// inclusive, in the order the Ensembl release records them.
type MatureMiRNALookup interface {
	MatureProducts(transcriptID string) [][2]int64
}

// nameMatureMiRNATheWayVEPDoes withdraws mature_miRNA_variant from a variant
// that misses every mature product of the microRNA it sits in.
//
// A microRNA transcript is a hairpin from which one or two mature products of
// about twenty-two bases are cut, and VEP reports mature_miRNA_variant only
// for a variant that touches one of them. Everything else in the hairpin is
// non_coding_transcript_exon_variant, the same term any other non-coding exon
// gets. Where the coordinates are not loaded nothing is withdrawn, which
// leaves the whole hairpin mature -- wrong, but no more wrong than before the
// table existed.
//
// The test is VEP's own, in VariationEffect.pm's within_mature_miRNA: every
// attribute is tried, not just the first, and each is projected into genomic
// coordinates and asked whether it *overlaps* the variant rather than
// contains it. MIR21 ENST00000584072 carries one product at transcript
// offsets 38-57, which on its reverse strand is 16:72821616-72821635;
// 16:72821610_72821618del reaches three bases into it and VEP calls it
// mature, while 16:72821594_72821596del stops short and is only an exon
// variant.
func nameMatureMiRNATheWayVEPDoes(v *vcf.Variant, t *cache.Transcript, result *ConsequenceResult, mature MatureMiRNALookup) {
	if mature == nil || result == nil || t.Biotype != "miRNA" {
		return
	}
	if !strings.Contains(result.Consequence, ConsequenceMatureMiRNA) {
		return
	}
	if touchesAMatureProduct(v, t, mature) {
		return
	}
	result.Consequence = replaceTerm(result.Consequence, ConsequenceMatureMiRNA, ConsequenceNonCodingExon)
	result.Impact = GetImpact(result.Consequence)
}

// touchesAMatureProduct reports whether the variant overlaps any mature
// product of the transcript, in genomic coordinates.
func touchesAMatureProduct(v *vcf.Variant, t *cache.Transcript, mature MatureMiRNALookup) bool {
	products := mature.MatureProducts(t.ID)
	if len(products) == 0 {
		return false
	}
	start, end := ensemblSpan(v)
	for _, p := range products {
		for _, block := range matureProductBlocks(t, p[0], p[1]) {
			if start <= block[1] && end >= block[0] {
				return true
			}
		}
	}
	return false
}

// ensemblSpan gives a variant's span the way Ensembl writes it, where an
// insertion is the empty interval between two bases and so has its start one
// past its end. VEP's overlap test is written for that convention and an
// insertion flush against the edge of a mature product must not count as
// touching it.
func ensemblSpan(v *vcf.Variant) (start, end int64) {
	if len(v.Ref) == 0 {
		return v.Pos + 1, v.Pos
	}
	return v.Pos, v.Pos + int64(len(v.Ref)) - 1
}

// matureProductBlocks projects a span of the spliced transcript back onto the
// genome, one block per exon it crosses. A microRNA precursor is a single
// exon in practice, but the projection is per exon because VEP's is: its
// cdna2genomic returns one coordinate per exonic piece and each is tested on
// its own.
func matureProductBlocks(t *cache.Transcript, from, to int64) [][2]int64 {
	if from > to || len(t.Exons) == 0 || len(t.ExonCumBases) != len(t.Exons) {
		return nil
	}
	var blocks [][2]int64
	for i := range t.Exons {
		before := t.ExonCumBases[i]
		length := t.Exons[i].End - t.Exons[i].Start + 1
		lo, hi := max64(from, before+1), min64(to, before+length)
		if lo > hi {
			continue
		}
		a, b := transcriptPosToGenomic(lo, t), transcriptPosToGenomic(hi, t)
		if a == 0 || b == 0 {
			continue
		}
		blocks = append(blocks, [2]int64{min64(a, b), max64(a, b)})
	}
	return blocks
}

// replaceTerm swaps one consequence term for another, leaving the rest of the
// list and its order alone.
func replaceTerm(consequence, old, replacement string) string {
	terms := strings.Split(consequence, ",")
	for i, term := range terms {
		if term == old {
			terms[i] = replacement
		}
	}
	return strings.Join(terms, ",")
}
