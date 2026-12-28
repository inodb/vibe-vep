package output

import (
	"encoding/json"
	"sort"
	"strconv"
	"strings"

	"github.com/inodb/vibe-vep/internal/annotate"
	"github.com/inodb/vibe-vep/internal/datasource/revue"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// GNMarshalOptions controls which fields to include in the GN response.
type GNMarshalOptions struct {
	IncludeAnnotationSummary bool
	IncludeClinVar           bool
	IncludeHotspots          bool
	IncludeSignal            bool
	IncludeMyVariantInfo     bool

	// OverrideTranscripts is the set of transcript ids the isoform override
	// source names canonical, across all genes. Empty leaves the annotations'
	// own canonical flags alone.
	OverrideTranscripts map[string]bool

	// CuratedGenes and CancerGenes are the OncoKB curated genes and the whole
	// cancer gene list. They decide which gene a variant falling in two of
	// them is reported against.
	CuratedGenes map[string]bool
	CancerGenes  map[string]bool

	// OfficialGeneSymbols maps a retired gene symbol to the approved one.
	// The MAF names the gene by its approved symbol even where the GENCODE
	// release the annotation came from still uses the old one.
	OfficialGeneSymbols map[string]string

	// UniprotIDs maps a transcript to the protein entry it translates to.
	UniprotIDs func(transcriptID string) string

	// GeneSymbols names a transcript's gene, given what the GENCODE release
	// called it. Most of the time that name stands; where GENCODE predates an
	// HGNC assignment and carries a clone-based name instead, the Ensembl
	// transcript records know the approved symbol.
	GeneSymbols func(transcriptID, gencodeName string) string

	// HGNCIDs gives a gene's HGNC identifier by symbol, which VEP reports on
	// every transcript consequence. The GENCODE GTF has no such attribute,
	// so it comes from the biomart HGNC table instead.
	HGNCIDs func(symbol string) string

	// HGNCIDForGene gives a gene's HGNC identifier by symbol, but only where
	// HGNC records that symbol against this very gene. It is the fallback
	// for a gene the Ensembl release has no HGNC cross-reference for.
	HGNCIDForGene func(symbol, geneID string) string

	// EnsemblGene gives the symbol and HGNC identifier the Ensembl release
	// records for a gene, and whether it has the gene at all. VEP reports
	// those two from the release its cache was built from rather than from
	// HGNC, and the two drift: HGNC renamed ENSG00000255920 from CCND2-AS2
	// to CCND2-AS1 after release 111 was cut, and has no entry at all for
	// the GRCh37 copy of SNORA4 that a symbol lookup finds under another
	// gene. Where the release knows a gene it decides both fields, empty
	// HGNC identifier included.
	EnsemblGene func(geneID string) (symbol, hgncID string, known bool)

	// EntrezGeneIDs gives a gene's NCBI identifier by approved symbol, for
	// the genes whose symbol the annotation's own copy was joined on before
	// it was retired.
	EntrezGeneIDs func(symbol string) string

	// IncludePtms adds the post-translational modification sites on each
	// transcript, and PtmLookup supplies them.
	IncludePtms bool
	PtmLookup   func(transcriptID string) []GNPtmEntry

	// HotspotLookup reports the hotspots one transcript's view of a variant
	// could be. The hotspots table is the server's, and deciding which rows a
	// variant matches needs its consequence terms, so the server supplies the
	// whole answer rather than the table.
	HotspotLookup func(ann *annotate.Annotation, variantType string, inframe bool) []GNHotspotEntry

	// Revue is the catalogue of variants whose published protein effect is
	// not the one the sequence predicts. Nil leaves every prediction alone.
	Revue *revue.Store

	// RevueConfirmedOnly restricts those replacements to the entries
	// published evidence supports, leaving the ones still under review out.
	RevueConfirmedOnly bool

	// MyVariantInfoData holds pre-fetched myvariant.info data to include in the response.
	// The handler populates this before calling MarshalGNAnnotation.
	MyVariantInfoData *GNMyVariantInfoAnnotation

	// Genome supplies the reference bases hgvsg is renormalised against.
	// Nil leaves hgvsg naming the change where the query put it, which is
	// right only when the query already put it 3'-most.
	Genome GenomeSequence

	// IncludeMutationAssessor and IncludeNucleotideContext say whether fields=
	// asked for them. The handler looks each one up, because both need the
	// annotated variant rather than the response being built.
	IncludeMutationAssessor  bool
	MutationAssessorData     *GNMutationAssessor
	IncludeNucleotideContext bool
	NucleotideContextData    *GNNucleotideContext
}

// MarshalGNAnnotation builds a GNAnnotation from a variant and its annotations,
// then marshals it to JSON. This produces a genome-nexus compatible response.
func MarshalGNAnnotation(input string, v *vcf.Variant, anns []*annotate.Annotation, assembly string, opts ...GNMarshalOptions) ([]byte, error) {
	result, err := BuildGNAnnotation(input, v, anns, assembly, opts...)
	if err != nil {
		return nil, err
	}
	return json.Marshal(result)
}

// BuildGNAnnotation assembles the response genome-nexus would send, without
// writing it out. The /annotation/summary endpoints report one member of it
// on its own, and building the whole thing to take a part is what keeps the
// summary they return identical to the one embedded in a full annotation.
func BuildGNAnnotation(input string, v *vcf.Variant, anns []*annotate.Annotation, assembly string, opts ...GNMarshalOptions) (*GNAnnotation, error) {
	// Order the annotations the way VEP orders transcript consequences,
	// because the choice of canonical transcript reads back to it: where two
	// candidates are equally severe, the first one listed wins. CDKN2A
	// 9:21971036 reaches both ENST00000304494 and ENST00000579755 as
	// missense, both are MSKCC canonical, and the order alone decides which
	// protein change the MAF reports.
	anns = sortedByTranscriptID(anns)

	var opt GNMarshalOptions
	if len(opts) > 0 {
		opt = opts[0]
	}

	ref, alt := alleleStrings(v)

	start, end := mafCoordinates(v)

	variant := formatHGVSg(v.Chrom, start, end, ref, alt)
	// "variant" and "hgvsg" differ only in that hgvsg is renormalised: it is
	// the change written where HGVS requires, 3'-most along the reference
	// and as a duplication where the inserted bases repeat what precedes
	// them. Neither restates the bases a change removes: VEP writes
	// g.100_102del, not g.100_102delACG.
	hgvsg := variant
	if renamed := normalizeHGVSg(v.Chrom, start, end, ref, alt, opt.Genome); renamed != "" {
		hgvsg = renamed
	}

	// Ensembl names an insertion by the two bases it falls between, the later
	// one first, so start is end+1 there and the span reads as empty. The
	// summary's genomicLocation keeps the query's own coordinates instead,
	// which is what the annotation pipeline reads.
	reportedStart, reportedEnd := start, end
	if isEmptyAllele(ref) {
		reportedStart, reportedEnd = end, start
	}

	result := GNAnnotation{
		Variant:              variant,
		OriginalVariantQuery: input,
		HGVSg:                hgvsg,
		// genome-nexus reports as "id" whatever it asked VEP about, which is
		// the variant in genomic HGVS -- not the renormalised "hgvsg", which
		// may shift an insertion to a duplication.
		ID:                    variant,
		AssemblyName:          assembly,
		SeqRegionName:         v.Chrom,
		Start:                 reportedStart,
		End:                   reportedEnd,
		AlleleString:          ref + "/" + alt,
		Strand:                1,
		SuccessfullyAnnotated: true,
	}

	// Every annotation column below is read off one transcript, chosen the way
	// genome-nexus chooses it: the isoform override table names the candidates,
	// and the variant's most severe consequence breaks a tie between them.
	result.MostSevereConsequence = mostSevereConsequence(anns)
	canonicalAnn, canonicalIDs := resolveCanonical(anns, opt, result.MostSevereConsequence)

	for _, ann := range anns {
		canonical := ""
		if canonicalIDs[ann.TranscriptID] {
			canonical = "1"
		}

		pStart, pEnd := proteinRange(ann)
		tc := GNTranscriptConsequence{
			TranscriptID:        stripVersion(ann.TranscriptID),
			GeneSymbol:          geneSymbol(opt, ann),
			GeneID:              ann.GeneID,
			HGNCId:              hgncID(opt, ann),
			ProteinID:           ann.ProteinID,
			ConsequenceTerms:    splitConsequence(ann.Consequence),
			Impact:              ann.Impact,
			VariantAllele:       dashIfEmpty(ann.Allele),
			AminoAcids:          vepAminoAcids(ann),
			Codons:              ann.CodonChange,
			ProteinStart:        pStart,
			ProteinEnd:          pEnd,
			SpanCrossesCDSEdge:  ann.SpanCrossesCDSEdge,
			HGVSp:               prefixProtein(ann.ProteinID, ann.ProteinIDVersion, ann.HGVSp),
			HGVSc:               prefixTranscript(ann.TranscriptID, ann.HGVSc),
			HGVSg:               hgvsg,
			Exon:                ann.ExonNumber,
			Biotype:             ann.Biotype,
			Canonical:           canonical,
			RefseqTranscriptIds: ann.RefSeqIDs,
			HGVSOffset:          ann.HGVSOffset,
		}

		// SIFT/PolyPhen from annotation source extras.
		if s := ann.GetExtraKey("sift.score"); s != "" {
			if f, err := strconv.ParseFloat(s, 64); err == nil {
				tc.SIFTScore = &f
			}
		}
		tc.SIFTPrediction = ann.GetExtraKey("sift.prediction")
		if s := ann.GetExtraKey("polyphen.score"); s != "" {
			if f, err := strconv.ParseFloat(s, 64); err == nil {
				tc.PolyPhenScore = &f
			}
		}
		tc.PolyPhenPrediction = ann.GetExtraKey("polyphen.prediction")
		tc.AlphaMissense = alphaMissenseFrom(ann)

		result.TranscriptConsequences = append(result.TranscriptConsequences, tc)
	}

	if opt.IncludeAnnotationSummary {
		result.AnnotationSummary = buildAnnotationSummary(&result, start, end, anns, canonicalAnn, assembly, opt)
	}

	// PTM sites, one list per transcript consequence in the same order.
	if opt.IncludePtms && opt.PtmLookup != nil {
		sites := make([][]GNPtmEntry, 0, len(result.TranscriptConsequences))
		for _, tc := range result.TranscriptConsequences {
			found := opt.PtmLookup(tc.TranscriptID)
			if found == nil {
				found = []GNPtmEntry{}
			}
			sites = append(sites, found)
		}
		result.Ptms = &GNPtms{
			// dbPTM, the source genome-nexus-importer builds ptm.json.gz from.
			License:    "https://www.ncbi.nlm.nih.gov/pubmed/26578568",
			Annotation: sites,
		}
	}

	// Sort transcript consequences: canonical first (genome-nexus convention).
	sortCanonicalFirst(result.TranscriptConsequences)

	// Source fields are populated from annotation extras (same for all transcripts).
	src := firstAnnotationWithExtras(anns)

	// dbSNP → colocatedVariants (from local index or myvariant.info).
	if src != nil {
		if rsID := src.GetExtraKey("dbsnp.id"); rsID != "" {
			result.ColocatedVariants = []GNColocatedVariant{{DbSnpID: rsID}}
		}
	}
	// Fall back to myvariant.info dbSNP rsid for colocatedVariants.
	if len(result.ColocatedVariants) == 0 && opt.MyVariantInfoData != nil &&
		opt.MyVariantInfoData.Annotation != nil && opt.MyVariantInfoData.Annotation.Dbsnp != nil {
		rsid := opt.MyVariantInfoData.Annotation.Dbsnp.Rsid
		if rsid != "" {
			result.ColocatedVariants = []GNColocatedVariant{{DbSnpID: rsid}}
		}
	}

	// ClinVar
	if opt.IncludeClinVar && src != nil {
		if clnsig := src.GetExtraKey("clinvar.clnsig"); clnsig != "" {
			result.ClinVar = &GNClinVar{
				Annotation: &GNClinVarAnnotation{
					Chromosome:           v.Chrom,
					StartPosition:        v.Pos,
					EndPosition:          end,
					ReferenceAllele:      ref,
					AlternateAllele:      alt,
					ClinicalSignificance: clnsig,
					ReviewStatus:         src.GetExtraKey("clinvar.clnrevstat"),
					DiseaseName:          src.GetExtraKey("clinvar.clndn"),
				},
			}
		}
	}

	// Hotspots -- one array per transcript consequence, in the same order.
	//
	// A residue can be a hotspot more than once: BRAF V600 is both a single
	// residue hotspot and a 3d one, and genome-nexus reports both. Asking the
	// table directly is what gives all of them, with their counts; the
	// annotation's own extras record only that the residue was a hotspot.
	if opt.IncludeHotspots {
		hotspotAnnotation := make([][]GNHotspotEntry, 0, len(anns))
		for _, ann := range anns {
			var found []GNHotspotEntry
			if opt.HotspotLookup != nil {
				found = opt.HotspotLookup(ann, GNVariantType(ref, alt), GNIsInframe(ref, alt))
			} else if ann.GetExtraKey("hotspots.hotspot") == "Y" {
				found = []GNHotspotEntry{{
					HugoSymbol:   ann.GeneName,
					TranscriptID: stripVersion(ann.TranscriptID),
					Residue:      formatResidue(ann.AminoAcidChange, ann.ProteinPosition),
					Type:         ann.GetExtraKey("hotspots.type"),
				}}
			}
			if found == nil {
				found = []GNHotspotEntry{}
			}
			hotspotAnnotation = append(hotspotAnnotation, found)
		}
		result.Hotspots = &GNHotspots{
			License:    "https://opendatacommons.org/licenses/odbl/1.0/",
			Annotation: hotspotAnnotation,
		}
	}

	// SIGNAL
	if opt.IncludeSignal && src != nil {
		if mutStatus := src.GetExtraKey("signal.mutation_status"); mutStatus != "" {
			// Find gene name from canonical annotation.
			geneName := ""
			if canonicalAnn != nil {
				geneName = canonicalAnn.GeneName
			}
			result.SignalAnnotation = &GNSignalAnnotation{
				License: "https://www.signaldb.org/about",
				Annotation: []GNSignalMutation{{
					HugoGeneSymbol:  geneName,
					Chromosome:      v.Chrom,
					StartPosition:   v.Pos,
					EndPosition:     end,
					ReferenceAllele: ref,
					VariantAllele:   alt,
					MutationStatus:  mutStatus,
				}},
			}
		} else {
			// Return empty annotation array (not null) so frontend doesn't show N/A.
			result.SignalAnnotation = &GNSignalAnnotation{
				License:    "https://www.signaldb.org/about",
				Annotation: []GNSignalMutation{},
			}
		}
	}

	// MyVariantInfo (pre-fetched by handler).
	if opt.IncludeMyVariantInfo && opt.MyVariantInfoData != nil {
		result.MyVariantInfo = opt.MyVariantInfoData
	}

	// Mutation Assessor and nucleotide context, both pre-fetched by the
	// handler for the same reason MyVariantInfo is.
	if opt.IncludeMutationAssessor && opt.MutationAssessorData != nil {
		result.MutationAssessor = opt.MutationAssessorData
	}
	if opt.IncludeNucleotideContext && opt.NucleotideContextData != nil {
		// The handler reads the bases but cannot name the variant the way the
		// response does: a genomic query arrives as coordinates and genome-nexus
		// reports the HGVS it converted them to, so take it from the response.
		nc := *opt.NucleotideContextData
		if nc.HGVS == "" {
			nc.HGVS = result.Variant
		}
		result.NucleotideContext = &GNNucleotideContextAnnotation{Annotation: &nc}
	}

	return &result, nil
}

// buildAnnotationSummary takes the variant's own coordinates separately from
// the response, because the response carries Ensembl's reversed span for an
// insertion and the summary reports the query's coordinates instead.
func buildAnnotationSummary(result *GNAnnotation, genomicStart, genomicEnd int64, anns []*annotate.Annotation, canonical *annotate.Annotation, assembly string, opt GNMarshalOptions) *GNAnnotationSummary {
	ref, alt := splitAlleleString(result.AlleleString)
	variantType := gnVariantType(ref, alt)
	inframe := gnIsInframe(ref, alt)

	summary := &GNAnnotationSummary{
		Variant: result.Variant,
		GenomicLocation: GNGenomicLocation{
			Chromosome: result.SeqRegionName,
			// The query's own coordinates, not the top-level start and end,
			// which carry Ensembl's reversed span for an insertion. The
			// annotation pipeline reads these and writes them to the MAF's
			// Start_Position and End_Position.
			Start:           genomicStart,
			End:             genomicEnd,
			ReferenceAllele: ref,
			VariantAllele:   alt,
		},
		StrandSign:   "+",
		VariantType:  variantType,
		AssemblyName: assembly,
	}

	if canonical != nil {
		summary.CanonicalTranscriptID = stripVersion(canonical.TranscriptID)
	}

	// result.TranscriptConsequences and anns are still index-aligned here: the
	// list is only reordered for display after the summary is built. The
	// pairing is what lets the Entrez gene id, which VEP does not report and
	// genome-nexus looks up for itself, reach the summary.
	// The reVUE catalogue is keyed by this, and it is the same for every
	// transcript the variant reaches.
	revueKey := ""
	if opt.Revue != nil {
		revueKey = genomicLocationKey(summary.GenomicLocation)
	}

	summaries := make([]GNTranscriptConsequenceSummary, 0, len(result.TranscriptConsequences))
	var canonicalSummary *GNTranscriptConsequenceSummary
	for i := range result.TranscriptConsequences {
		tc := &result.TranscriptConsequences[i]
		var ann *annotate.Annotation
		if i < len(anns) {
			ann = anns[i]
		}
		tcs := buildTranscriptConsequenceSummary(tc, ann, variantType, inframe, opt)
		if revueKey != "" {
			applyRevisedEffect(&tcs, revueKey, opt)
		}
		summaries = append(summaries, tcs)
		if canonical != nil && ann != nil && ann.TranscriptID == canonical.TranscriptID && canonicalSummary == nil {
			cp := tcs
			canonicalSummary = &cp
		}
	}

	// Sort by transcript ID to match genome-nexus convention.
	sort.Slice(summaries, func(i, j int) bool {
		return summaries[i].TranscriptID < summaries[j].TranscriptID
	})
	summary.TranscriptConsequenceSummaries = summaries
	summary.TranscriptConsequenceSummary = canonicalSummary
	if canonicalSummary != nil {
		summary.AlphaMissense = canonicalSummary.AlphaMissense
	}
	// Deprecated field: only canonical transcript.
	if canonicalSummary != nil {
		summary.TranscriptConsequences = []GNTranscriptConsequenceSummary{*canonicalSummary}
	}

	return summary
}

// splitAlleleString splits the "ref/alt" form genome-nexus reads the variant's
// alleles back out of.
func splitAlleleString(alleleString string) (ref, alt string) {
	parts := strings.SplitN(alleleString, "/", 2)
	if len(parts) != 2 {
		return "", ""
	}
	return parts[0], parts[1]
}

func buildTranscriptConsequenceSummary(tc *GNTranscriptConsequence, ann *annotate.Annotation, variantType string, inframe bool, opt GNMarshalOptions) GNTranscriptConsequenceSummary {
	aaRef, aaAlt := splitAminoAcids(tc.AminoAcids)

	// A splice site past the stop codon is named for the last residue of the
	// protein it sits beyond, so the length has to come from the transcript.
	proteinLength := 0
	if ann != nil {
		proteinLength = ann.ProteinLength
	}
	hgvspShort := gnResolveHgvspShort(tc, proteinLength, variantType, inframe)

	tcs := GNTranscriptConsequenceSummary{
		TranscriptID:   tc.TranscriptID,
		CodonChange:    tc.Codons,
		AminoAcids:     tc.AminoAcids,
		AminoAcidRef:   aaRef,
		AminoAcidAlt:   aaAlt,
		HugoGeneSymbol: OfficialGeneSymbol(tc.GeneSymbol, opt.OfficialGeneSymbols),
		HGVSpShort:     hgvspShort,
		HGVSp:          gnResolveHgvsp(tc),
		HGVSc:          tc.HGVSc,
		// Every term, comma-joined: this is the MAF Consequence column, which
		// names all of them and not just the most severe.
		ConsequenceTerms:      strings.Join(tc.ConsequenceTerms, ","),
		VariantClassification: gnVariantClassification(pickHighestPriorityConsequence(tc.ConsequenceTerms), variantType, inframe),
		Exon:                  tc.Exon,
		ProteinPosition:       gnResolveProteinPosition(tc, hgvspShort),
		SIFTScore:             tc.SIFTScore,
		SIFTPrediction:        tc.SIFTPrediction,
		PolyphenScore:         tc.PolyPhenScore,
		PolyphenPrediction:    tc.PolyPhenPrediction,
		AlphaMissense:         tc.AlphaMissense,
	}

	// genome-nexus's RefSeqResolver reports the first RefSeq accession only.
	if len(tc.RefseqTranscriptIds) > 0 {
		tcs.RefSeq = tc.RefseqTranscriptIds[0]
	}

	// The Entrez gene id has no VEP-level field to come from; genome-nexus
	// looks it up by gene, and vibe-vep carries it on the annotation.
	if ann != nil {
		tcs.EntrezGeneID = ann.EntrezGeneID
		if tcs.EntrezGeneID == "" && opt.EntrezGeneIDs != nil {
			tcs.EntrezGeneID = opt.EntrezGeneIDs(
				OfficialGeneSymbol(ann.GeneName, opt.OfficialGeneSymbols))
		}
	}

	if opt.UniprotIDs != nil {
		tcs.UniprotID = opt.UniprotIDs(tc.TranscriptID)
	}

	return tcs
}

func resolveVariantType(ref, alt string) string {
	refLen := len(ref)
	altLen := len(alt)
	if ref == "-" {
		refLen = 0
	}
	if alt == "-" {
		altLen = 0
	}

	if refLen == 0 || altLen > refLen {
		return "INS"
	}
	if altLen == 0 || refLen > altLen {
		return "DEL"
	}
	switch refLen {
	case 1:
		return "SNP"
	case 2:
		return "DNP"
	case 3:
		return "TNP"
	default:
		return "ONP"
	}
}

// hgvspToShort converts a long-form HGVSp (e.g. "ENSP00000288602.7:p.Val640Glu")
// to short form (e.g. "p.V640E") using single-letter amino acid codes.
func hgvspToShort(hgvsp string) string {
	if hgvsp == "" {
		return ""
	}
	// Strip transcript prefix if present.
	if idx := strings.Index(hgvsp, ":p."); idx >= 0 {
		hgvsp = hgvsp[idx+1:]
	} else if !strings.HasPrefix(hgvsp, "p.") {
		return hgvsp
	}

	// Replace three-letter amino acid codes with single-letter.
	result := hgvsp
	for three, single := range annotate.AminoAcidThreeToSingle {
		result = strings.ReplaceAll(result, three, string(single))
	}
	// Handle Ter→*
	result = strings.ReplaceAll(result, "Ter", "*")
	return result
}

// formatResidue builds a residue string like "T790" from amino acid change and position.
func formatResidue(aaChange string, proteinPos int64) string {
	if aaChange == "" || proteinPos == 0 {
		return ""
	}
	// aaChange is like "T790M" — take the first character (ref AA) + position.
	if len(aaChange) > 0 {
		return string(aaChange[0]) + strconv.FormatInt(proteinPos, 10)
	}
	return ""
}

// prefixTranscript prepends the transcript ID to an HGVSc/HGVSp notation
// (e.g. "c.2369C>T" → "ENST00000275493.7:c.2369C>T").
// prefixProtein names the protein an HGVS p. notation describes, as VEP does:
// the versioned Ensembl protein id, then the change. The summary reports the
// bare change instead, so this applies only to transcript consequences.
func prefixProtein(proteinID, version, notation string) string {
	if notation == "" || proteinID == "" {
		return notation
	}
	if strings.Contains(notation, ":") {
		return notation
	}
	if version != "" {
		proteinID += "." + version
	}
	return proteinID + ":" + notation
}

func prefixTranscript(txID, notation string) string {
	if notation == "" || txID == "" {
		return notation
	}
	// Don't double-prefix if already has a transcript prefix.
	if strings.Contains(notation, ":") {
		return notation
	}
	return txID + ":" + notation
}

// hgvspStripTranscript strips the transcript prefix from HGVSp,
// returning just the protein-level notation (e.g. "p.Val640Glu").
func hgvspStripTranscript(hgvsp string) string {
	if idx := strings.Index(hgvsp, ":p."); idx >= 0 {
		return hgvsp[idx+1:]
	}
	return hgvsp
}

// firstAnnotationWithExtras returns the first annotation that has extras populated.
func firstAnnotationWithExtras(anns []*annotate.Annotation) *annotate.Annotation {
	for _, ann := range anns {
		if len(ann.Extra) > 0 {
			return ann
		}
	}
	if len(anns) > 0 {
		return anns[0]
	}
	return nil
}

// sortCanonicalFirst sorts transcript consequences so the highest-impact
// canonical transcript comes first, matching genome-nexus convention.
// The frontend reads [0] for SIFT/PolyPhen scores and gene symbol.
func sortCanonicalFirst(tcs []GNTranscriptConsequence) {
	sort.SliceStable(tcs, func(i, j int) bool {
		ci := tcs[i].Canonical == "1"
		cj := tcs[j].Canonical == "1"
		if ci != cj {
			return ci
		}
		// Among canonicals, prefer higher impact (protein-coding > non-coding).
		if ci && cj {
			return annotate.ImpactRank(tcs[i].Impact) > annotate.ImpactRank(tcs[j].Impact)
		}
		return false
	})
}

// splitAminoAcids splits "V/E" into ref "V" and alt "E". A synonymous change
// is written once -- "T" -- and means the amino acid is unchanged, so both
// sides are that one.
func splitAminoAcids(aa string) (ref, alt string) {
	ref, alt, ok := strings.Cut(aa, "/")
	if !ok {
		return ref, ref
	}
	return ref, alt
}

// geneSymbol names an annotation's gene the way Ensembl does, preferring the
// HGNC symbol the transcript is recorded under over whatever the GENCODE
// release called it.
func geneSymbol(opt GNMarshalOptions, ann *annotate.Annotation) string {
	if opt.EnsemblGene != nil {
		if symbol, _, known := opt.EnsemblGene(ann.GeneID); known && symbol != "" {
			return symbol
		}
	}
	if opt.GeneSymbols != nil {
		if symbol := opt.GeneSymbols(ann.TranscriptID, ann.GeneName); symbol != "" {
			return symbol
		}
	}
	return ann.GeneName
}

// hgncID reports the HGNC identifier for an annotation's gene. GENCODE
// supplies it on some assemblies; where it does not, the biomart HGNC table
// does, looked up by the gene's approved symbol.
func hgncID(opt GNMarshalOptions, ann *annotate.Annotation) string {
	if opt.EnsemblGene != nil {
		if _, id, known := opt.EnsemblGene(ann.GeneID); known {
			if id != "" {
				return id
			}
			// The release has the gene but no HGNC cross-reference for it,
			// which is where genome-nexus falls back to the HGNC table.
			// Only a row HGNC itself points at this gene counts: KMT2B is
			// recorded against ENSG00000272333 and is reported, while
			// SNORA4 is recorded against ENSG00000263776 and so says
			// nothing about the GRCh37 copy at ENSG00000202434.
			if opt.HGNCIDForGene != nil {
				return opt.HGNCIDForGene(geneSymbol(opt, ann), ann.GeneID)
			}
			return ""
		}
	}
	if ann.HGNCId != "" {
		return strings.TrimPrefix(ann.HGNCId, "HGNC:")
	}
	if opt.HGNCIDs == nil {
		return ""
	}
	return opt.HGNCIDs(OfficialGeneSymbol(geneSymbol(opt, ann), opt.OfficialGeneSymbols))
}

// OfficialGeneSymbol reports a gene by its approved symbol. A symbol with no
// known replacement, which is nearly all of them, is returned unchanged.
func OfficialGeneSymbol(symbol string, officialGeneSymbols map[string]string) string {
	if official, ok := officialGeneSymbols[symbol]; ok {
		return official
	}
	return symbol
}

// sortedByTranscriptID returns the annotations in ascending transcript ID
// order, which is the order Ensembl VEP emits them in. The input is left
// alone.
func sortedByTranscriptID(anns []*annotate.Annotation) []*annotate.Annotation {
	sorted := make([]*annotate.Annotation, len(anns))
	copy(sorted, anns)
	sort.SliceStable(sorted, func(i, j int) bool {
		return sorted[i].TranscriptID < sorted[j].TranscriptID
	})
	return sorted
}

// genomicLocationKey spells a variant the way the reVUE catalogue spells it.
func genomicLocationKey(loc GNGenomicLocation) string {
	return strings.Join([]string{
		loc.Chromosome,
		strconv.FormatInt(loc.Start, 10),
		strconv.FormatInt(loc.End, 10),
		loc.ReferenceAllele,
		loc.VariantAllele,
	}, ",")
}

// applyRevisedEffect replaces a predicted protein change with the published
// one where reVUE has an entry for this variant on this transcript. The
// position is read back out of the revised name, since that is now the only
// place it is recorded.
func applyRevisedEffect(tcs *GNTranscriptConsequenceSummary, genomicLocation string, opt GNMarshalOptions) {
	entry, ok := opt.Revue.Lookup(tcs.TranscriptID, genomicLocation)
	if !ok || (opt.RevueConfirmedOnly && !entry.Confirmed) {
		return
	}
	tcs.VariantClassification = entry.VariantClassification
	tcs.HGVSpShort = entry.ProteinEffect
	tcs.ProteinPosition = extractProteinPos(entry.ProteinEffect)
	tcs.IsVue = true
}

// FormatGenomicHGVS names a variant in genomic HGVS, the way an annotation's
// "variant" field reports it.
func FormatGenomicHGVS(v *vcf.Variant) string {
	ref, alt := alleleStrings(v)
	start, end := mafCoordinates(v)
	return formatHGVSg(v.Chrom, start, end, ref, alt)
}

// vepAminoAcids reports the amino_acids field the way VEP does: the
// translation of the codons on either side of the change.
//
// The codons are the authority, not the protein change. They cover every
// codon the variant touches, so a two-base change straddling a boundary
// reports both -- VR/VC, not R/C -- and a change that leaves a part-codon
// behind reports what VEP reports there, K/X. The named protein change knows
// only the one residue it renames, so it serves only where there are codons
// that cannot be read as a pair.
//
// Where there are no codons at all there are no residues either. VEP reports
// the two fields together or reports neither: over 22,293 transcript
// consequences drawn from the cohort the oracle never writes one without the
// other. So a span that destroys a splice site, which withdraws the codons
// because the reading frame is no longer something the annotation predicts,
// takes the residues with it.
func vepAminoAcids(ann *annotate.Annotation) string {
	if ann.CodonChange == "" {
		return ""
	}
	if aa := aminoAcidsFromCodons(ann.CodonChange); aa != "" {
		return collapseUnchangedAminoAcid(aa)
	}
	return collapseUnchangedAminoAcid(aminoAcidsField(ann))
}

// collapseUnchangedAminoAcid writes a synonymous change the way VEP does.
// Where the codon changes but the amino acid does not, VEP names it once --
// "T", not "T/T".
func collapseUnchangedAminoAcid(aa string) string {
	ref, alt, ok := strings.Cut(aa, "/")
	if ok && ref == alt {
		return ref
	}
	return aa
}

// aminoAcidsFromCodons translates both sides of a codons field.
func aminoAcidsFromCodons(codons string) string {
	ref, alt, ok := strings.Cut(codons, "/")
	if !ok {
		return ""
	}
	refAA, altAA := translateCodonSide(ref), translateCodonSide(alt)
	if refAA == "-" && altAA == "-" {
		return ""
	}
	return refAA + "/" + altAA
}

// translateCodonSide translates one side of a codons field. The codons are
// written with the changed bases in upper case and their context in lower,
// so they are folded before translation. A trailing part-codon, which is what
// a frameshift leaves behind, becomes X.
//
// The one exception is a change that translates to a stop and nothing else:
// VEP writes Y/* there, never Y/*X. It really is only that case -- "*L" with
// a part-codon after it is still "*LX", and so is every single residue that
// is not a stop. Measured against 4,334 part-codon sides from
// vep111.genomenexus.org, this rule and the oracle disagree nowhere.
func translateCodonSide(seq string) string {
	if seq == "" || seq == "-" {
		return "-"
	}
	upper := strings.ToUpper(seq)
	aa := annotate.TranslateSequence(upper)
	if len(upper)%3 != 0 && aa != "*" {
		aa += "X"
	}
	if aa == "" {
		return "-"
	}
	return aa
}

// dashIfEmpty writes an absent allele the way VEP does. A deletion removes
// bases and puts none back, and that is reported as "-" rather than as an
// empty string.
func dashIfEmpty(allele string) string {
	if isEmptyAllele(allele) {
		return "-"
	}
	return allele
}

// formatHGVSg names a variant in genomic HGVS. This is the "variant" field,
// which names the change without restating the bases it removes: a deletion
// is g.100_102del rather than g.100_102delACG.
func formatHGVSg(chrom string, start, end int64, ref, alt string) string {
	prefix := chrom + ":g."
	switch {
	case start < 1:
		// Ensembl counts from one, so there is nothing to name here.
		return ""
	case isEmptyAllele(ref):
		return prefix + strconv.FormatInt(start, 10) + "_" + strconv.FormatInt(start+1, 10) + "ins" + alt
	case isEmptyAllele(alt):
		if len(ref) == 1 {
			return prefix + strconv.FormatInt(start, 10) + "del"
		}
		return prefix + strconv.FormatInt(start, 10) + "_" + strconv.FormatInt(end, 10) + "del"
	case len(ref) > 1:
		return prefix + strconv.FormatInt(start, 10) + "_" + strconv.FormatInt(end, 10) + "delins" + alt
	case len(alt) > 1:
		return prefix + strconv.FormatInt(start, 10) + "delins" + alt
	default:
		return prefix + strconv.FormatInt(start, 10) + ref + ">" + alt
	}
}

// isEmptyAllele reports whether a MAF allele stands for no sequence at all.
func isEmptyAllele(allele string) bool {
	switch allele {
	case "", "-", "NA":
		return true
	}
	return strings.Contains(allele, "--")
}

// alphaMissenseFrom reads AlphaMissense's call off an annotation, or nothing
// where the variant is not a missense substitution it scores.
func alphaMissenseFrom(ann *annotate.Annotation) *GNAlphaMissense {
	class := ann.GetExtraKey("alphamissense.class")
	raw := ann.GetExtraKey("alphamissense.score")
	if class == "" && raw == "" {
		return nil
	}

	am := &GNAlphaMissense{Pathogenicity: class}
	if score, err := strconv.ParseFloat(raw, 64); err == nil {
		am.Score = &score
	}
	return am
}
