// Package annotate provides variant effect prediction functionality.
package annotate

import (
	"crypto/md5"
	"encoding/hex"
	"fmt"
	"runtime"

	"go.uber.org/zap"

	"strings"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// DefaultDistance is the upstream/downstream padding (bp) applied to transcript
// lookups when no explicit distance is configured. Matches Ensembl VEP's
// --distance default so variants within 5 kb of a transcript body are emitted
// as upstream_gene_variant / downstream_gene_variant instead of intergenic.
const DefaultDistance int64 = 5000

// TranscriptLookup defines the interface for finding transcripts near a variant.
// Implementations must honour `distance` as an upstream/downstream padding.
type TranscriptLookup interface {
	FindTranscriptsInRange(chrom string, start, end, distance int64) []*cache.Transcript
}

// Annotator annotates variants with consequence predictions.
type Annotator struct {
	cache         TranscriptLookup
	canonicalOnly bool
	distance      int64
	logger        *zap.Logger
	reference     Reference
	matureMiRNA   MatureMiRNALookup
}

// NewAnnotator creates a new annotator with the given cache.
func NewAnnotator(c TranscriptLookup) *Annotator {
	return &Annotator{
		cache:    c,
		distance: DefaultDistance,
		logger:   zap.NewNop(),
	}
}

// SetCanonicalOnly configures whether to only report canonical transcript annotations.
func (a *Annotator) SetCanonicalOnly(canonical bool) {
	a.canonicalOnly = canonical
}

// SetDistance sets the upstream/downstream padding (bp) applied to transcript
// lookups. Variants within this distance of a transcript body are annotated as
// upstream_gene_variant or downstream_gene_variant instead of intergenic.
// Negative values are clamped to 0.
func (a *Annotator) SetDistance(distance int64) {
	if distance < 0 {
		distance = 0
	}
	a.distance = distance
}

// SetReference supplies the reference genome the HGVS shifts fall back to
// where the transcript cache holds no sequence. Without one they stop at the
// edge of what the cache holds, which is how they have always behaved.
func (a *Annotator) SetReference(ref Reference) {
	a.reference = ref
}

// SetMatureMiRNA supplies where the mature products of a microRNA sit along
// their precursor. Without them every exonic base of a microRNA looks mature,
// which is what VEP reports only for the twenty-odd that are.
func (a *Annotator) SetMatureMiRNA(m MatureMiRNALookup) {
	a.matureMiRNA = m
}

// SetLogger sets the logger for warning and info messages.
func (a *Annotator) SetLogger(l *zap.Logger) {
	a.logger = l
}

// Annotate annotates a single variant and returns all annotations.
func (a *Annotator) Annotate(v *vcf.Variant) ([]*Annotation, error) {
	// Normalize chromosome
	chrom := v.NormalizeChrom()

	// For multi-position variants (deletions, MNPs), query the full genomic range
	// [v.Pos, varEnd] so transcripts within --distance of either endpoint are found.
	varEnd := v.Pos + int64(len(v.Ref)) - 1
	transcripts := a.cache.FindTranscriptsInRange(chrom, v.Pos, varEnd, a.distance)

	if len(transcripts) == 0 {
		// Intergenic variant
		ann := &Annotation{
			VariantID:   FormatVariantID(v.Chrom, v.Pos, v.Ref, v.Alt),
			Consequence: ConsequenceIntergenicVariant,
			Impact:      GetImpact(ConsequenceIntergenicVariant),
			Allele:      v.Alt,
		}
		return []*Annotation{ann}, nil
	}

	var annotations []*Annotation

	for _, t := range transcripts {
		// Skip non-canonical if canonicalOnly is set
		if a.canonicalOnly && !t.IsCanonicalMSK {
			continue
		}

		result := PredictConsequence(v, t)
		result.HGVSc = FormatHGVSc(v, t, result, a.reference)
		// FormatHGVSc can discover that the variant shifts out of the exon,
		// which is only knowable once the shift is done; the protein call is
		// withdrawn here rather than re-derived.
		if ProteinUndescribableHGVSc(result.HGVSc) {
			result.SuppressHGVSp = true
		}
		if result.SuppressHGVSp {
			result.HGVSp = ""
		}
		// Need the Codons string, which FormatHGVSc fills in.
		addStopGainedFromCodons(result)
		relabelInsertionSplittingACodon(result)
		clearCodonsForSpliceSite(result)
		relabelStopLostWhenItShiftsClear(v, t, result)
		addStartRetainedWhenTheStartReforms(v, t, result)
		nameStartLostSpan(t, result)
		nameProteinSpanWhereTheChangeEntersTheCoding(v, t, result)
		nameDeletionThroughTheStop(t, result)
		nameInframeInsertionTheWayVEPDoes(t, result)
		nameInframeDeletionTheWayVEPDoes(v, t, result)
		nameMatureMiRNATheWayVEPDoes(v, t, result, a.matureMiRNA)

		consequence := withTranscriptModifier(result.Consequence, t)

		ann := &Annotation{
			VariantID:          FormatVariantID(v.Chrom, v.Pos, v.Ref, v.Alt),
			TranscriptID:       t.ID,
			GeneName:           t.GeneName,
			GeneID:             t.GeneID,
			ProteinID:          t.ProteinID,
			ProteinIDVersion:   t.ProteinIDVersion,
			HGNCId:             t.HGNCId,
			EntrezGeneID:       t.EntrezGeneID,
			RefSeqIDs:          t.RefSeqIDs,
			Consequence:        consequence,
			Impact:             result.Impact,
			CDSPosition:        result.CDSPosition,
			ProteinPosition:    result.ProteinPosition,
			AminoAcidChange:    result.AminoAcidChange,
			AminoAcidsVEP:      result.AminoAcidsVEP,
			CodonChange:        result.CodonChange,
			IsCanonicalMSK:     t.IsCanonicalMSK,
			IsCanonicalEnsembl: t.IsCanonicalEnsembl,
			IsMANESelect:       t.IsMANESelect,
			Allele:             v.Alt,
			Biotype:            t.Biotype,
			ExonNumber:         result.ExonNumber,
			IntronNumber:       result.IntronNumber,
			CDNAPosition:       result.CDNAPosition,
			HGVSp:              result.HGVSp,
			HGVSc:              result.HGVSc,
			HGVSOffset:         signedHGVSOffset(result.HGVSOffset, t),
			ProteinStart:       result.ProteinStart,
			ProteinEnd:         result.ProteinEnd,
			SpanCrossesCDSEdge: result.SpanCrossesCDSEdge,
			ProteinLength:      t.ProteinLength,
			PeptideMD5:         peptideMD5(t.CDSSequence, t.CDSStartOffset == 0),
		}

		annotations = append(annotations, ann)
	}

	// If no annotations after filtering, add intergenic
	if len(annotations) == 0 {
		ann := &Annotation{
			VariantID:   FormatVariantID(v.Chrom, v.Pos, v.Ref, v.Alt),
			Consequence: ConsequenceIntergenicVariant,
			Impact:      GetImpact(ConsequenceIntergenicVariant),
			Allele:      v.Alt,
		}
		return []*Annotation{ann}, nil
	}

	return annotations, nil
}

// AnnotateAll annotates all variants from a parser.
// The parser can be any type that implements vcf.VariantParser (VCF, MAF, etc.).
func (a *Annotator) AnnotateAll(parser vcf.VariantParser, writer AnnotationWriter) error {
	items := make(chan WorkItem, 2*runtime.NumCPU())
	var parseErr error
	variantCount := 0

	go func() {
		defer close(items)
		seq := 0
		for {
			v, err := parser.Next()
			if err != nil {
				parseErr = fmt.Errorf("read variant: %w", err)
				return
			}
			if v == nil {
				return
			}
			variantCount++

			// Split multi-allelic variants, each gets its own sequence number.
			variants := vcf.SplitMultiAllelic(v)
			for _, variant := range variants {
				items <- WorkItem{Seq: seq, Variant: variant}
				seq++
			}
		}
	}()

	results := a.ParallelAnnotate(items, 0)

	if err := OrderedCollect(results, func(r WorkResult) error {
		if r.Err != nil {
			a.logger.Warn("failed to annotate variant",
				zap.String("chrom", r.Variant.Chrom),
				zap.Int64("pos", r.Variant.Pos),
				zap.Error(r.Err))
			return nil
		}
		for _, ann := range r.Anns {
			if err := writer.Write(r.Variant, ann); err != nil {
				return fmt.Errorf("write annotation: %w", err)
			}
		}
		return nil
	}); err != nil {
		return err
	}

	if parseErr != nil {
		return parseErr
	}

	if variantCount == 0 {
		a.logger.Info("0 variants processed")
	}

	return writer.Flush()
}

// AnnotationWriter defines the interface for writing annotations.
type AnnotationWriter interface {
	WriteHeader() error
	Write(v *vcf.Variant, ann *Annotation) error
	Flush() error
}

// peptideMD5 returns the lowercase hex MD5 of the protein sequence
// translated from the given CDS DNA sequence. Returns "" if the CDS
// is too short to translate.
// peptideMD5 returns the MD5 of the transcript's protein, which is the key
// Ensembl stores its SIFT and PolyPhen matrices under.
//
// hasInitiator says the CDS starts at a real initiator codon rather than
// part-way through the protein. When it does, residue 1 is M whatever the
// codon spells: MYC and WT1 both initiate at CUG, and Ensembl still writes M.
// Translating that L gives a peptide one residue different, whose MD5 is a
// different key -- and, because Ensembl has stored such peptides too, one that
// finds a matrix and answers with the wrong protein's scores rather than
// nothing at all.
func peptideMD5(cds string, hasInitiator bool) string {
	if len(cds) < 3 {
		return ""
	}
	// Translate CDS → protein, stopping at first stop codon.
	var buf [4096]byte // stack-allocated for typical proteins (< 4096 AA)
	n := 0
	for i := 0; i+2 < len(cds); i += 3 {
		aa := TranslateCodon(cds[i : i+3])
		if aa == '*' {
			break
		}
		if n == 0 && hasInitiator {
			aa = 'M'
		}
		if n < len(buf) {
			buf[n] = aa
		} else {
			// Rare: protein > 4096 AA, fall back to heap.
			protein := make([]byte, n, n+1000)
			copy(protein, buf[:])
			for ; i+2 < len(cds); i += 3 {
				aa = TranslateCodon(cds[i : i+3])
				if aa == '*' {
					break
				}
				protein = append(protein, aa)
			}
			h := md5.Sum(protein)
			return hex.EncodeToString(h[:])
		}
		n++
	}
	if n == 0 {
		return ""
	}
	h := md5.Sum(buf[:n])
	return hex.EncodeToString(h[:])
}

// withTranscriptModifier appends the modifier term VEP adds to say what kind
// of transcript a consequence was called against.
//
// There are two, and they are exclusive: a transcript marked for
// nonsense-mediated decay gets NMD_transcript_variant, and one with no coding
// sequence at all gets non_coding_transcript_variant.
//
// Neither is added when the variant falls outside the transcript, because
// upstream_gene_variant and downstream_gene_variant describe a position
// relative to a gene rather than anything happening inside a transcript.
// Nor is non_coding_transcript_variant added alongside
// non_coding_transcript_exon_variant or mature_miRNA_variant, each of which
// already says the variant is in a transcript that codes for nothing. In a
// VEP111 MSK-IMPACT MAF the pair mature_miRNA_variant,
// non_coding_transcript_variant does not occur once, in any column.
func withTranscriptModifier(consequence string, t *cache.Transcript) string {
	terms := strings.Split(consequence, ",")
	for _, term := range terms {
		switch term {
		case ConsequenceUpstreamGene,
			ConsequenceDownstreamGene,
			ConsequenceIntergenicVariant:
			return consequence
		}
	}

	if t.Biotype == "nonsense_mediated_decay" {
		return consequence + ",NMD_transcript_variant"
	}
	if t.IsProteinCoding() {
		return consequence
	}
	for _, term := range terms {
		if term == ConsequenceNonCodingExon || term == ConsequenceMatureMiRNA {
			return consequence
		}
	}
	if consequence == "" {
		// Nothing else to say about the variant, so the modifier stands
		// alone. Concatenating would leave a leading comma.
		return "non_coding_transcript_variant"
	}
	return consequence + ",non_coding_transcript_variant"
}
