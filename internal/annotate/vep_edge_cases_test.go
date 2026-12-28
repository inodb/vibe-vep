package annotate

import (
	"testing"

	"github.com/stretchr/testify/assert"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// Edge case transcripts used across tests in this file.

// createMultiExonForwardTranscript creates a forward-strand transcript with
// 3 coding exons plus UTRs, suitable for testing exon/intron boundaries,
// splice sites, and split codons.
//
// Layout (genomic):
//
//	5'UTR     Exon1(CDS)      Intron1     Exon2(CDS)    Intron2     Exon3(CDS)     3'UTR
//	[990-999] [1000-1010]  [1011-1999]  [2000-2008]  [2009-2999]  [3000-3011]  [3012-3020]
//
// CDS = 11 + 9 + 12 = 32 bases (not divisible by 3 for incomplete terminal codon testing)
// CDS: ATG GCT AAA | GAA GGG CCC | GGG TAA CCC T (last codon incomplete)
// Protein: M A K E G P G * ...
func createMultiExonForwardTranscript() *cache.Transcript {
	return &cache.Transcript{
		ID:       "ENST_EDGE_FWD",
		GeneID:   "ENSG_EDGE_FWD",
		GeneName: "EDGEFWD",
		Chrom:    "1",
		Start:    990,
		End:      3020,
		Strand:   1,
		Biotype:  "protein_coding",
		CDSStart: 1000,
		CDSEnd:   3011,
		Exons: []cache.Exon{
			{Number: 1, Start: 990, End: 1010, CDSStart: 1000, CDSEnd: 1010, Frame: 0},
			{Number: 2, Start: 2000, End: 2008, CDSStart: 2000, CDSEnd: 2008, Frame: 1},
			{Number: 3, Start: 3000, End: 3020, CDSStart: 3000, CDSEnd: 3011, Frame: 1},
		},
		// CDS (11 + 9 + 12 = 32bp):
		// Exon1 CDS: ATGGCTAAAGA (11bp, codons: ATG GCT AAA GA|)
		// Exon2 CDS: AGGGCCCGG  (9bp, split codon: |A from exon1 + AG from exon2 = GAA, then GGC CCG G|)
		// Exon3 CDS: GGTAACCCTTTT (12bp, split codon: |G from exon2 + GG from exon3 = GGG, then TAA CCC TTT T)
		CDSSequence:  "ATGGCTAAAGAAGGGCCCGGGGTAACCCTTTT",
		UTR3Sequence: "GCATAA",
	}
}

// createNonCodingTranscript creates a lincRNA transcript for testing
// non_coding_transcript_exon_variant.
func createNonCodingTranscript() *cache.Transcript {
	return &cache.Transcript{
		ID:       "ENST_LINCRNA",
		GeneID:   "ENSG_LINCRNA",
		GeneName: "TESTLINC",
		Chrom:    "1",
		Start:    5000,
		End:      6000,
		Strand:   1,
		Biotype:  "lincRNA",
		CDSStart: 0, // No CDS
		CDSEnd:   0,
		Exons: []cache.Exon{
			{Number: 1, Start: 5000, End: 5200},
			{Number: 2, Start: 5500, End: 5700},
		},
	}
}

// createMiRNATranscript creates a miRNA transcript.
func createMiRNATranscript() *cache.Transcript {
	return &cache.Transcript{
		ID:       "ENST_MIRNA",
		GeneID:   "ENSG_MIRNA",
		GeneName: "MIR21",
		Chrom:    "17",
		Start:    59841266,
		End:      59841337,
		Strand:   1,
		Biotype:  "miRNA",
		CDSStart: 0,
		CDSEnd:   0,
		Exons: []cache.Exon{
			{Number: 1, Start: 59841266, End: 59841337},
		},
	}
}

// --- Test 1: Exon/intron boundary variants ---

func TestEdge_ExonBoundaryLastBase(t *testing.T) {
	tr := createMultiExonForwardTranscript()

	// Variant at the very last base of exon 1 (pos 1010)
	v := &vcf.Variant{Chrom: "1", Pos: 1010, Ref: "A", Alt: "G"}
	result := PredictConsequence(v, tr)

	// Should be a coding consequence (in exon) AND splice_region_variant
	// since it's within 3bp of the exon boundary
	assert.Contains(t, result.Consequence, "splice_region_variant",
		"last base of exon should be splice region")
	assert.NotEqual(t, ConsequenceIntronVariant, result.Consequence,
		"should not be intronic — it's in the exon")
}

func TestEdge_ExonBoundaryFirstBase(t *testing.T) {
	tr := createMultiExonForwardTranscript()

	// Variant at the first base of exon 2 (pos 2000)
	v := &vcf.Variant{Chrom: "1", Pos: 2000, Ref: "A", Alt: "T"}
	result := PredictConsequence(v, tr)

	assert.Contains(t, result.Consequence, "splice_region_variant",
		"first base of exon should be splice region")
	assert.NotEqual(t, ConsequenceIntronVariant, result.Consequence)
}

func TestEdge_IntronFirstBase(t *testing.T) {
	tr := createMultiExonForwardTranscript()

	// First base of intron 1 (exon1 End + 1 = 1011)
	v := &vcf.Variant{Chrom: "1", Pos: 1011, Ref: "A", Alt: "G"}
	result := PredictConsequence(v, tr)

	// Forward strand: after exon end = splice donor
	assert.Equal(t, ConsequenceSpliceDonor, result.Consequence)
	assert.Equal(t, ImpactHigh, result.Impact)
}

func TestEdge_IntronLastBase(t *testing.T) {
	tr := createMultiExonForwardTranscript()

	// Last base before exon 2 (exon2 Start - 1 = 1999)
	v := &vcf.Variant{Chrom: "1", Pos: 1999, Ref: "A", Alt: "G"}
	result := PredictConsequence(v, tr)

	// Forward strand: before exon start = splice acceptor
	assert.Equal(t, ConsequenceSpliceAcceptor, result.Consequence)
	assert.Equal(t, ImpactHigh, result.Impact)
}

// --- Test 2: Non-coding transcript exon variant ---

func TestEdge_NonCodingExonVariant(t *testing.T) {
	tr := createNonCodingTranscript()

	v := &vcf.Variant{Chrom: "1", Pos: 5100, Ref: "A", Alt: "G"}
	result := PredictConsequence(v, tr)

	assert.Equal(t, ConsequenceNonCodingExon, result.Consequence)
	assert.Equal(t, ImpactModifier, result.Impact)
}

func TestEdge_MiRNAVariant(t *testing.T) {
	tr := createMiRNATranscript()

	v := &vcf.Variant{Chrom: "17", Pos: 59841300, Ref: "C", Alt: "T"}
	result := PredictConsequence(v, tr)

	assert.Equal(t, ConsequenceMatureMiRNA, result.Consequence)
}

// --- Test 3: Compound consequences ---

func TestEdge_StopGainedPlusSpliceRegion(t *testing.T) {
	// Create a transcript where a stop_gained can occur at a splice region position.
	// Forward strand, single exon CDS for simplicity but with 2 exons to have boundary.
	// Exon 1: 1000-1010 (CDS), Exon 2: 2000-2010 (CDS)
	// Place a variant at the 3rd-to-last base of exon 1 (splice region = within 3bp of boundary)
	// that creates a stop codon.

	tr := &cache.Transcript{
		ID: "ENST_COMPOUND", GeneName: "COMPOUND", Chrom: "1",
		Start: 990, End: 2020, Strand: 1, Biotype: "protein_coding",
		CDSStart: 1000, CDSEnd: 2010,
		Exons: []cache.Exon{
			{Number: 1, Start: 990, End: 1010, CDSStart: 1000, CDSEnd: 1010, Frame: 0},
			{Number: 2, Start: 2000, End: 2020, CDSStart: 2000, CDSEnd: 2010, Frame: 2},
		},
		// CDS: 11bp (exon1) + 11bp (exon2) = 22bp
		// ATG GCT AAA | TAG GCT AAA CC
		// But we want stop at a splice region. Exon 1 ends at 1010.
		// Position 1008 (3rd from end of exon) is splice region.
		// CDS pos at 1008 = 1008-1000+1 = 9, codon 3, pos 2
		// If codon 3 = AAA and we change pos 9 (3rd base) to G → AAG (Lys, not stop)
		// We need TAG/TAA/TGA at a splice region position.
		// Let's adjust: put a TAA-able codon at the boundary.
		// Codon at CDS pos 7-9 (genomic 1006-1008): make it TAC (Tyr)
		// Mutate CDS pos 8 (genomic 1007, 2nd from boundary = splice region) A→A stays same...
		// Let's just make CDS pos 9 (genomic 1008) create a stop.
		// CDS: ATG GCT TAC → mutate C at pos 9 to G → TAG = stop
		CDSSequence: "ATGGCTTACGCTAGGCTAAACC",
	}

	// pos 1008 = CDS pos 9 = 3rd base of codon 3 (TAC)
	// Mutate C→G: TAC → TAG = stop
	v := &vcf.Variant{Chrom: "1", Pos: 1008, Ref: "C", Alt: "G"}
	result := PredictConsequence(v, tr)

	assert.Contains(t, result.Consequence, ConsequenceStopGained,
		"should detect stop_gained")
	assert.Contains(t, result.Consequence, ConsequenceSpliceRegion,
		"should also have splice_region_variant (within 3bp of exon boundary)")
}

// --- Test 4: Start codon edge cases ---

func TestEdge_DeletionFrom5UTRIntoStartCodon(t *testing.T) {
	// Forward strand. 5'UTR at 990-999, CDS starts at 1000 (ATG).
	tr := &cache.Transcript{
		ID: "ENST_START_DEL", GeneName: "STARTDEL", Chrom: "1",
		Start: 985, End: 1020, Strand: 1, Biotype: "protein_coding",
		CDSStart: 1000, CDSEnd: 1011,
		Exons:       []cache.Exon{{Number: 1, Start: 985, End: 1020, CDSStart: 1000, CDSEnd: 1011, Frame: 0}},
		CDSSequence: "ATGGCTAAATAA",
	}

	// Delete from UTR pos 998 into start codon: ref=GGATG (5 bases), alt=G
	// Spans 998-1002, which includes start codon at 1000-1002
	v := &vcf.Variant{Chrom: "1", Pos: 998, Ref: "GGATG", Alt: "G"}
	result := PredictConsequence(v, tr)

	// Begins upstream of the CDS, so VEP pairs the term with
	// 5_prime_UTR_variant; see TestDatahub_LargeDeletion5UTRSpanningStartCodon.
	assert.Equal(t, ConsequenceStartLost5PrimeUTR, result.Consequence,
		"deletion spanning from 5'UTR into start codon should be start_lost")
}

func TestEdge_MNVSpanningStartCodon(t *testing.T) {
	// Forward strand, MNV that changes the start codon.
	tr := &cache.Transcript{
		ID: "ENST_START_MNV", GeneName: "STARTMNV", Chrom: "1",
		Start: 995, End: 1020, Strand: 1, Biotype: "protein_coding",
		CDSStart: 1000, CDSEnd: 1011,
		Exons:       []cache.Exon{{Number: 1, Start: 995, End: 1020, CDSStart: 1000, CDSEnd: 1011, Frame: 0}},
		CDSSequence: "ATGGCTAAATAA",
	}

	// Change ATG → CTG at start codon (CDS pos 1-3)
	v := &vcf.Variant{Chrom: "1", Pos: 1000, Ref: "ATG", Alt: "CTG"}
	result := PredictConsequence(v, tr)

	assert.Equal(t, ConsequenceStartLost, result.Consequence,
		"MNV changing start codon should be start_lost")
}

// --- Test 5: Stop codon edge cases ---

func TestEdge_MNVSpanningStopCodon(t *testing.T) {
	// Forward strand: CDS = ATG GCT AAA TAA (12bp: M A K *)
	// MNV changing stop codon TAA → TCA
	tr := &cache.Transcript{
		ID: "ENST_STOP_MNV", GeneName: "STOPMNV", Chrom: "1",
		Start: 995, End: 1020, Strand: 1, Biotype: "protein_coding",
		CDSStart: 1000, CDSEnd: 1011,
		Exons:        []cache.Exon{{Number: 1, Start: 995, End: 1020, CDSStart: 1000, CDSEnd: 1011, Frame: 0}},
		CDSSequence:  "ATGGCTAAATAA",
		UTR3Sequence: "GCATAA",
	}

	// Change TAA → TCA at stop codon (genomic 1009-1011)
	v := &vcf.Variant{Chrom: "1", Pos: 1009, Ref: "TAA", Alt: "TCA"}
	result := PredictConsequence(v, tr)

	assert.Equal(t, ConsequenceStopLost, result.Consequence,
		"MNV changing stop codon should be stop_lost")
}

// --- Test 6: Split codon at exon boundary ---

func TestEdge_SplitCodonSNV(t *testing.T) {
	// Multi-exon transcript where a codon spans an exon boundary.
	// The createMultiExonForwardTranscript has split codons at exon junctions.
	tr := createMultiExonForwardTranscript()

	// Exon 1 CDS: pos 1000-1010 (11bp: ATGGCTAAAGA)
	// Last 2 bases of exon 1: GA (CDS pos 10-11, part of split codon)
	// First base of exon 2: A (CDS pos 12, completes the split codon GAA = Glu)
	// So codon 4 spans the exon1/exon2 boundary: GA|A

	// SNV at the last base of exon 1 (pos 1010, CDS pos 11)
	// This is the 2nd base of codon 4 (pos-in-codon = 1)
	// Codon 4 = GAA (Glu). Changing 2nd base: GAA → GXA
	v := &vcf.Variant{Chrom: "1", Pos: 1010, Ref: "A", Alt: "C"}
	result := PredictConsequence(v, tr)

	// Should get a coding consequence (not intron), even though the codon
	// is split across exons
	assert.NotEqual(t, ConsequenceIntronVariant, result.Consequence)
	assert.Greater(t, result.ProteinPosition, int64(0),
		"should have a protein position for split codon variant")

	// The variant is also at a splice region (last base of exon)
	assert.Contains(t, result.Consequence, "splice_region_variant")
}

func TestEdge_SplitCodonFirstBaseNextExon(t *testing.T) {
	tr := createMultiExonForwardTranscript()

	// First base of exon 2 (pos 2000, CDS pos 12)
	// This completes codon 4 (GAA → Glu)
	// Changing it: GA_ where _ is the mutant
	v := &vcf.Variant{Chrom: "1", Pos: 2000, Ref: "A", Alt: "T"}
	result := PredictConsequence(v, tr)

	assert.NotEqual(t, ConsequenceIntronVariant, result.Consequence)
	assert.Greater(t, result.ProteinPosition, int64(0))
	assert.Contains(t, result.Consequence, "splice_region_variant")
}

// --- Test 7: Incomplete terminal codon ---

func TestEdge_IncompleteTerminalCodon(t *testing.T) {
	// CDS length 32bp is not divisible by 3 (32/3 = 10 remainder 2)
	// The last 2 bases form an incomplete codon.
	tr := createMultiExonForwardTranscript()

	// Variant at the very last base of CDS (pos 3011, CDS pos 32)
	// This is in the incomplete terminal codon (bases 31-32, no 33rd base)
	v := &vcf.Variant{Chrom: "1", Pos: 3011, Ref: "T", Alt: "A"}
	result := PredictConsequence(v, tr)

	// Should still get some consequence (coding_sequence_variant or similar),
	// not a crash or empty result
	assert.NotEmpty(t, result.Consequence,
		"variant in incomplete terminal codon should still get a consequence")
}

// --- Test 8: Reverse strand boundary tests ---

func TestEdge_ReverseStrandSpliceConsistency(t *testing.T) {
	// Verify that splice donor/acceptor assignment is correct for reverse strand.
	// For reverse strand:
	//   - Before exon.Start (lower genomic coord side) = DONOR
	//   - After exon.End (higher genomic coord side) = ACCEPTOR
	tr := createKRASTranscript()

	// Exon 2: Start=25245274, End=25245395

	// Donor: Start-1 = 25245273
	vDonor := &vcf.Variant{Chrom: "12", Pos: 25245273, Ref: "A", Alt: "G"}
	rDonor := PredictConsequence(vDonor, tr)
	assert.Equal(t, ConsequenceSpliceDonor, rDonor.Consequence)

	// Acceptor: End+1 = 25245396
	vAcceptor := &vcf.Variant{Chrom: "12", Pos: 25245396, Ref: "A", Alt: "G"}
	rAcceptor := PredictConsequence(vAcceptor, tr)
	assert.Equal(t, ConsequenceSpliceAcceptor, rAcceptor.Consequence)
}

// --- Test 9: Deletion spanning entire CDS ---

func TestEdge_DeletionSpanningEntireCDS(t *testing.T) {
	tr := &cache.Transcript{
		ID: "ENST_WHOLECDS", GeneName: "WHOLECDS", Chrom: "1",
		Start: 990, End: 1020, Strand: 1, Biotype: "protein_coding",
		CDSStart: 1000, CDSEnd: 1011,
		Exons:       []cache.Exon{{Number: 1, Start: 990, End: 1020, CDSStart: 1000, CDSEnd: 1011, Frame: 0}},
		CDSSequence: "ATGGCTAAATAA",
	}

	// Delete from UTR through entire CDS and beyond
	v := &vcf.Variant{Chrom: "1", Pos: 995, Ref: "AAAAAAAAAAAAAAAAAAAAA", Alt: "A"}
	result := PredictConsequence(v, tr)

	// Should detect start_lost (deletion spans start codon). The deletion
	// starts upstream of the CDS, so VEP pairs the term with
	// 5_prime_UTR_variant; see TestDatahub_LargeDeletion5UTRSpanningStartCodon.
	//
	// It also runs past the stop codon, and a span that reaches both UTRs is
	// named for both. This test used to assert only the 5' one, on the
	// grounds that the two never appear together -- true of the VEP111
	// MSK-IMPACT MAF, where 0 of 341 UTR-carrying rows have both, but the MAF
	// shows one transcript per variant and a span that crosses a whole CDS is
	// hardly ever the canonical one. Over every transcript of the cohort the
	// oracle pairs them 54 times.
	assert.Equal(t, "start_lost,5_prime_UTR_variant,3_prime_UTR_variant",
		result.Consequence)
}

// --- Test 10: Adjacent exon boundaries (very short intron) ---

func TestEdge_VeryShortIntron(t *testing.T) {
	// Intron of only 4bp between exons — splice sites overlap with splice region.
	tr := &cache.Transcript{
		ID: "ENST_SHORTINTRON", GeneName: "SHORTINT", Chrom: "1",
		Start: 990, End: 1030, Strand: 1, Biotype: "protein_coding",
		CDSStart: 1000, CDSEnd: 1020,
		Exons: []cache.Exon{
			{Number: 1, Start: 990, End: 1005, CDSStart: 1000, CDSEnd: 1005, Frame: 0},
			{Number: 2, Start: 1010, End: 1030, CDSStart: 1010, CDSEnd: 1020, Frame: 0},
		},
		CDSSequence: "ATGGCTAAAGAATAA",
	}

	// Intron is 1006-1009 (4bp). Donor at 1006,1007. Acceptor at 1008,1009.
	vDonor := &vcf.Variant{Chrom: "1", Pos: 1006, Ref: "A", Alt: "G"}
	rDonor := PredictConsequence(vDonor, tr)
	assert.Equal(t, ConsequenceSpliceDonor, rDonor.Consequence)

	vAcceptor := &vcf.Variant{Chrom: "1", Pos: 1009, Ref: "A", Alt: "G"}
	rAcceptor := PredictConsequence(vAcceptor, tr)
	assert.Equal(t, ConsequenceSpliceAcceptor, rAcceptor.Consequence)
}

// A non-coding transcript's exon edge is still an exon edge. VEP reports
// splice_region_variant,non_coding_transcript_exon_variant within three bases
// of a junction, where vibe-vep used to return the exonic term alone.
func TestNonCodingExonEdgeIsASpliceRegion(t *testing.T) {
	tr := createNonCodingTranscript()

	for _, tc := range []struct {
		name  string
		pos   int64
		want  bool
		terms string
	}{
		{"last base of exon 1", 5200, true, "splice_region_variant,non_coding_transcript_exon_variant"},
		{"third base into exon 2", 5502, true, "splice_region_variant,non_coding_transcript_exon_variant"},
		{"well inside exon 2", 5600, false, "non_coding_transcript_exon_variant"},
		// Exon 1 starts the transcript, so its 5' edge borders no intron.
		{"first base of exon 1", 5000, false, "non_coding_transcript_exon_variant"},
		// Exon 2 ends the transcript, so its 3' edge borders no intron.
		{"last base of exon 2", 5700, false, "non_coding_transcript_exon_variant"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			v := &vcf.Variant{Chrom: "1", Pos: tc.pos, Ref: "A", Alt: "G"}
			result := PredictConsequence(v, tr)
			assert.Equal(t, tc.terms, result.Consequence)
			// The impact stays the exonic term's, as it does on the coding
			// path when the same term is appended there.
			assert.Equal(t, GetImpact(ConsequenceNonCodingExon), result.Impact)
		})
	}
}

// A deletion that runs out of a non-coding exon and over the donor site
// breaks that site, and VEP names every region the span crosses. This path
// used to see only the exon edge and report splice_region_variant.
func TestNonCodingDeletionReachesTheSpliceSite(t *testing.T) {
	tr := createNonCodingTranscript() // exons 5000-5200 and 5500-5700

	for _, tc := range []struct {
		name  string
		ref   string // from 5198, so the span is 5198..5198+len(ref)-1
		terms string
	}{
		// 5201 and 5202 are the donor dinucleotide; 5205 is the 5th base,
		// which VEP names instead of splice_donor_region_variant, and which
		// brings intron_variant with it.
		{"over the donor and the 5th base", "AAAAAAAA",
			"splice_donor_variant,splice_donor_5th_base_variant," +
				"non_coding_transcript_exon_variant,intron_variant"},
		{"over the donor only", "AAAAA",
			"splice_donor_variant,non_coding_transcript_exon_variant"},
		// Stopping at the exon edge still only touches the splice region.
		{"up to the exon edge", "AAA",
			"splice_region_variant,non_coding_transcript_exon_variant"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			v := &vcf.Variant{Chrom: "1", Pos: 5198, Ref: tc.ref, Alt: tc.ref[:1]}
			assert.Equal(t, tc.terms, PredictConsequence(v, tr).Consequence)
		})
	}

	// An insertion covers no base, so it takes nothing out: inserting
	// between the last exonic base and the first intronic one leaves the
	// donor dinucleotide whole and VEP says only splice_region_variant.
	//
	// It is not an exon variant either. Only one of the two bases it sits
	// between is exonic, and on a transcript that codes for nothing VEP
	// names no exon: ENST00000465826 n.234_234+1insT is
	// splice_region_variant,non_coding_transcript_variant, the modifier
	// coming from the annotator for want of any other term. Measured over
	// the 35 such insertions in the cohort, every one agrees.
	t.Run("insertion at the junction", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 5200, Ref: "", Alt: "A"}
		assert.Equal(t, "splice_region_variant",
			PredictConsequence(v, tr).Consequence)
	})

	// Well inside the exon both flanking bases are exonic, and the exon is
	// named as usual.
	t.Run("insertion inside the exon", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 5100, Ref: "", Alt: "A"}
		assert.Equal(t, "non_coding_transcript_exon_variant",
			PredictConsequence(v, tr).Consequence)
	})

	// Coming the other way, from inside the intron over the acceptor and
	// into exon 2, the exon is named too. This span starts outside any exon,
	// so it is the intronic path that has to say so.
	t.Run("in from the intron over the acceptor", func(t *testing.T) {
		// 5498 and 5499 are the acceptor dinucleotide; 5500 starts exon 2.
		v := &vcf.Variant{Chrom: "1", Pos: 5497, Ref: "AAAAA", Alt: "A"}
		assert.Equal(t,
			"splice_acceptor_variant,non_coding_transcript_exon_variant,intron_variant",
			PredictConsequence(v, tr).Consequence)
	})
}

// A CDS whose length is not a multiple of three ends in a part-codon. No
// amino acid can be read from it, so VEP names the change for what it is and
// reports the bases it has: MSH6 ENST00000455383 c.346G>A is
// incomplete_terminal_codon_variant,coding_sequence_variant with codons
// Gt/At and p.Ter116=.
func TestIncompleteTerminalCodon(t *testing.T) {
	tr := createMultiExonForwardTranscript() // 32 CDS bases, so codon 11 is "TT"

	// Genomic 3010 and 3011 are CDS 31 and 32, the two bases of that codon.
	for _, tc := range []struct {
		name          string
		pos           int64
		alt           string
		codons, hgvsp string
	}{
		{"first base of the part-codon", 3010, "A", "Tt/At", "p.Ter11="},
		{"second base of the part-codon", 3011, "G", "tT/tG", "p.Ter11="},
	} {
		t.Run(tc.name, func(t *testing.T) {
			v := &vcf.Variant{Chrom: "1", Pos: tc.pos, Ref: "T", Alt: tc.alt}
			result := PredictConsequence(v, tr)
			assert.Equal(t,
				"incomplete_terminal_codon_variant,coding_sequence_variant",
				result.Consequence)
			assert.Equal(t, tc.codons, result.CodonChange)
			assert.Equal(t, tc.hgvsp, result.HGVSp)
			assert.Equal(t, int64(11), result.ProteinPosition)
		})
	}

	// A complete codon in the same transcript is unaffected.
	v := &vcf.Variant{Chrom: "1", Pos: 3000, Ref: "G", Alt: "T"}
	assert.NotContains(t, PredictConsequence(v, tr).Consequence,
		ConsequenceIncompleteTerminalCodon)
}

// createTruncatedCDSTranscript is a transcript whose annotation stops at the
// coding sequence: no 5'UTR before the start codon, no 3'UTR after the last
// coding base. GENCODE tags the second kind cds_end_NF, and a transcript
// whose start codon sits on its first base needs no tag to have the first.
func createTruncatedCDSTranscript() *cache.Transcript {
	return &cache.Transcript{
		ID:       "ENST_EDGE_NF",
		GeneID:   "ENSG_EDGE_NF",
		GeneName: "EDGENF",
		Chrom:    "1",
		Start:    1000,
		End:      2008,
		Strand:   1,
		Biotype:  "protein_coding",
		CDSStart: 1000,
		CDSEnd:   2008,
		Exons: []cache.Exon{
			{Number: 1, Start: 1000, End: 1010, CDSStart: 1000, CDSEnd: 1010, Frame: 0},
			{Number: 2, Start: 2000, End: 2008, CDSStart: 2000, CDSEnd: 2008, Frame: 1},
		},
		// 20 bases, matching the two CDS blocks: 11 + 9. The last two are a
		// part-codon.
		CDSSequence: "ATGGCTAAAGAAGGGCCCGA",
	}
}

// A deletion that runs off the end of a transcript is still in the UTR at
// that end, and VEP says so. Where the annotation stops at the coding
// sequence there is no UTR inside the transcript to carry the term, so the
// bases past the edge are the only ones that can.
func TestDeletionPastTheTranscriptEdgeNamesTheUTR(t *testing.T) {
	tr := createTruncatedCDSTranscript()

	// Off the 3' end: 2008 is the last coding base, 2009 onwards is nothing
	// the annotation describes. TP53 ENST00000604348 is the real case.
	//
	// Starting at c.18, the last base of the last whole codon, the span runs
	// over the part-codon but is not named for it.
	t.Run("past the 3' end", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 2006, Ref: "AAAAA", Alt: "A"}
		assert.Equal(t, "coding_sequence_variant,3_prime_UTR_variant",
			PredictConsequence(v, tr).Consequence)
	})

	// Starting inside the part-codon itself -- c.19, genomic 2007 -- VEP
	// names it. TP53 ENST00000514944 17:7577534-7577535del is the real case,
	// at protein position 156 of 156.
	t.Run("starting in the part-codon", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 2007, Ref: "AAAA", Alt: "A"}
		assert.Equal(t,
			"incomplete_terminal_codon_variant,coding_sequence_variant,3_prime_UTR_variant",
			PredictConsequence(v, tr).Consequence)
	})

	// A CDS that ends on a whole codon has no part-codon to start in.
	t.Run("past the 3' end of a whole CDS", func(t *testing.T) {
		whole := createTruncatedCDSTranscript()
		whole.CDSSequence = "ATGGCTAAAGAAGGGCCCGAA" // 21 bases
		v := &vcf.Variant{Chrom: "1", Pos: 2007, Ref: "AAAA", Alt: "A"}
		assert.Equal(t, "coding_sequence_variant,3_prime_UTR_variant",
			PredictConsequence(v, whole).Consequence)
	})

	// And off the 5' end, where the start codon is the transcript's first
	// base.
	t.Run("past the 5' end", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 997, Ref: "AAAAAA", Alt: "A"}
		assert.Equal(t, "coding_sequence_variant,5_prime_UTR_variant",
			PredictConsequence(v, tr).Consequence)
	})

	// A span that stays inside earns neither term.
	t.Run("inside the coding sequence", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 2002, Ref: "AAA", Alt: "A"}
		assert.NotContains(t, PredictConsequence(v, tr).Consequence, "UTR")
	})

	// On a reverse-strand transcript the ends swap: past the low end is the
	// 3' side.
	t.Run("reverse strand, past the low end", func(t *testing.T) {
		rev := createTruncatedCDSTranscript()
		rev.Strand = -1
		v := &vcf.Variant{Chrom: "1", Pos: 998, Ref: "AAAA", Alt: "A"}
		assert.Contains(t, PredictConsequence(v, rev).Consequence, "3_prime_UTR_variant")
	})
}

// createIncompleteStartTranscript is a 5'-incomplete transcript: GENCODE tags
// it cds_start_NF, the annotation picks the gene up part-way through a codon,
// and the loader pads that first codon out with the base nobody recorded.
func createIncompleteStartTranscript() *cache.Transcript {
	return &cache.Transcript{
		ID:       "ENST_EDGE_NF5",
		GeneID:   "ENSG_EDGE_NF5",
		GeneName: "EDGENF5",
		Chrom:    "1",
		Start:    1000,
		End:      1020,
		Strand:   1,
		Biotype:  "protein_coding",
		CDSStart: 1000,
		CDSEnd:   1020,
		Exons: []cache.Exon{
			{Number: 1, Start: 1000, End: 1020, CDSStart: 1000, CDSEnd: 1020, Frame: 2},
		},
		// Codon 1 is "NGG": one base of it was never annotated.
		CDSSequence:    "NGGCTAAAGAAGGGCCCTAA",
		CDSStartOffset: 1,
	}
}

// A codon that does not translate names no residue, so a change in it is
// neither synonymous nor missense. VEP reports what the change touched and
// stops: PLP1 ENST00000400866 c.2G>T is coding_sequence_variant.
func TestChangeInAnUntranslatableCodon(t *testing.T) {
	tr := createIncompleteStartTranscript()

	// c.2 is the first base the annotation actually has, inside the padded
	// first codon. Both sides translate to nothing.
	v := &vcf.Variant{Chrom: "1", Pos: 1001, Ref: "G", Alt: "T"}
	assert.Equal(t, ConsequenceCodingSequenceVariant, PredictConsequence(v, tr).Consequence)

	// A change in a codon that does translate is classified as usual. Codon 2
	// is CTA at c.4_6; the offset puts c.6 at genomic 1004, and CTA to CTG is
	// still Leu.
	v = &vcf.Variant{Chrom: "1", Pos: 1004, Ref: "A", Alt: "G"}
	assert.Equal(t, ConsequenceSynonymousVariant, PredictConsequence(v, tr).Consequence)
}

// A 5'-incomplete transcript has no start codon, so nothing can be start_lost.
// All 24 such differences in the cohort are cds_start_NF transcripts where VEP
// reports a plain frameshift_variant.
func TestNoStartLostWithoutAStartCodon(t *testing.T) {
	tr := createIncompleteStartTranscript()
	v := &vcf.Variant{Chrom: "1", Pos: 1000, Ref: "NG", Alt: "N"}
	assert.NotContains(t, PredictConsequence(v, tr).Consequence, ConsequenceStartLost)

	// The same deletion on a transcript that does begin at a Met keeps it.
	withMet := createIncompleteStartTranscript()
	withMet.CDSSequence = "ATGCTAAAGAAGGGCCCTAA"
	withMet.CDSStartOffset = 0
	withMet.Exons[0].Frame = 0
	v = &vcf.Variant{Chrom: "1", Pos: 1000, Ref: "AT", Alt: "A"}
	assert.Contains(t, PredictConsequence(v, withMet).Consequence, ConsequenceStartLost)
}

// A span crossing the edge of the coding sequence gets its protein range from
// where it crosses, not from the HGVS name. The name is 3'-shifted and can
// read as wholly coding for a span that begins on a splice site --
// ENST00000294261 11:64137759-64137817del writes c.1119_1177del -- so the
// genomic span is the only thing that knows which end is inside.
//
// createTruncatedCDSTranscript is coding from 1000 to 1010 and again from
// 2000 to 2008, so CDS 1-11 sit in the first exon and CDS 12-20 in the
// second, with an intron between.
func TestProteinSpanIsNamedWhereTheChangeEntersTheCoding(t *testing.T) {
	tr := createTruncatedCDSTranscript()

	// Reaching in from the intron: only where it lands can be named, and VEP
	// reports that as the end alone -- the "?-392" form.
	t.Run("enters from the intron", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 1997, Ref: "NNNNNN", Alt: "N"}
		r := &ConsequenceResult{}
		nameProteinSpanWhereTheChangeEntersTheCoding(v, tr, r)
		// 2002 is CDS 14, which is codon 5.
		assert.Equal(t, int64(0), r.ProteinStart, "no start: the span began outside the CDS")
		assert.Equal(t, int64(5), r.ProteinEnd)
		assert.True(t, r.SpanCrossesCDSEdge)
	})

	// Leaving 3'-ward: the range stops where the change left the coding
	// sequence, so both ends name the residue it entered at.
	t.Run("leaves into the intron", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 1008, Ref: "NNNNNN", Alt: "N"}
		r := &ConsequenceResult{}
		nameProteinSpanWhereTheChangeEntersTheCoding(v, tr, r)
		// 1008 is CDS 9, which is codon 3.
		assert.Equal(t, int64(3), r.ProteinStart)
		assert.Equal(t, int64(3), r.ProteinEnd)
	})

	// Touching no coding base names no residue, and nothing is marked, so
	// the HGVS-derived rules downstream keep their say.
	t.Run("stays in the intron", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 1500, Ref: "NNNNN", Alt: "N"}
		r := &ConsequenceResult{ProteinStart: 7, ProteinEnd: 7}
		nameProteinSpanWhereTheChangeEntersTheCoding(v, tr, r)
		assert.Equal(t, int64(7), r.ProteinStart, "left alone")
		assert.False(t, r.SpanCrossesCDSEdge)
	})

	// An ordinary coding change crosses no edge and keeps whatever the
	// prediction gave it. Without this the rule would overwrite every
	// missense call in the cohort.
	t.Run("stays in the coding sequence", func(t *testing.T) {
		v := &vcf.Variant{Chrom: "1", Pos: 1002, Ref: "NNN", Alt: "N"}
		r := &ConsequenceResult{ProteinStart: 2, ProteinEnd: 2}
		nameProteinSpanWhereTheChangeEntersTheCoding(v, tr, r)
		assert.Equal(t, int64(2), r.ProteinStart)
		assert.Equal(t, int64(2), r.ProteinEnd)
		assert.False(t, r.SpanCrossesCDSEdge)
	})
}
