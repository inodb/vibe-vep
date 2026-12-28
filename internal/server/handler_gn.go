package server

import (
	"encoding/json"
	"fmt"
	"net/http"
	"strconv"
	"strings"

	"go.uber.org/zap"

	"github.com/inodb/vibe-vep/internal/annotate"
	"github.com/inodb/vibe-vep/internal/datasource/myvariantinfo"
	"github.com/inodb/vibe-vep/internal/input"
	"github.com/inodb/vibe-vep/internal/output"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// handleGNGenomicGet handles GET /genome-nexus/{assembly}/annotation/genomic/{genomicLocation}
// genomicLocation format: "7,140753336,140753336,A,T" (comma-separated)
func (s *Server) handleGNGenomicGet(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}

	locStr := r.PathValue("genomicLocation")
	gl, err := parseCommaGenomicLocation(locStr)
	if err != nil {
		writeError(w, http.StatusBadRequest, err.Error())
		return
	}

	v := gl.ToVariant()
	inputLabel := gl.FormatInput()

	anns, err := s.annotateVariant(ctx, v)
	if err != nil {
		s.logger.Error("annotation error", zap.Error(err), zap.String("input", inputLabel))
		writeError(w, http.StatusInternalServerError, "annotation failed: "+err.Error())
		return
	}

	opts := s.parseGNMarshalOptions(r)
	s.enrichFields(&opts, ctx, v, anns)
	data, err := output.MarshalGNAnnotation(inputLabel, v, anns, ctx.assembly, opts)
	if err != nil {
		writeError(w, http.StatusInternalServerError, "marshal error: "+err.Error())
		return
	}

	w.Header().Set("Content-Type", "application/json")
	w.Write(data)
	w.Write([]byte("\n"))
}

// handleGNGenomicPost handles POST /genome-nexus/{assembly}/annotation/genomic
// Body: JSON array of GenomicLocation objects.
func (s *Server) handleGNGenomicPost(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}

	var locations []input.GenomicLocation
	if err := json.NewDecoder(r.Body).Decode(&locations); err != nil {
		writeDecodeError(w, err)
		return
	}
	if len(locations) == 0 {
		writeError(w, http.StatusBadRequest, "empty array")
		return
	}

	baseOpts := s.parseGNMarshalOptions(r)
	results := make([]json.RawMessage, 0, len(locations))
	for _, gl := range locations {
		v := gl.ToVariant()
		inputLabel := gl.FormatInput()

		anns, err := s.annotateVariant(ctx, v)
		if err != nil {
			s.logger.Error("annotation error", zap.Error(err), zap.String("input", inputLabel))
			results = append(results, gnErrorEntry(inputLabel, ctx.assembly, "annotation failed: "+err.Error()))
			continue
		}

		opts := baseOpts
		s.enrichFields(&opts, ctx, v, anns)
		data, err := output.MarshalGNAnnotation(inputLabel, v, anns, ctx.assembly, opts)
		if err != nil {
			results = append(results, gnErrorEntry(inputLabel, ctx.assembly, "marshal error: "+err.Error()))
			continue
		}
		results = append(results, data)
	}

	w.Header().Set("Content-Type", "application/json")
	writeJSONArray(w, results)
}

// handleGNHGVSGet handles GET /genome-nexus/{assembly}/annotation/{variant}
// variant is an HGVS notation.
func (s *Server) handleGNHGVSGet(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}

	notation := r.PathValue("variant")
	variants, err := s.resolveHGVS(ctx, notation)
	if err != nil {
		// Return a partial response with assembly_name (like genome-nexus does)
		// so that clients can still detect the genome build.
		writeGNError(w, notation, ctx.assembly, err.Error())
		return
	}

	// GN returns a single annotation object for single-variant GET.
	if len(variants) == 0 {
		writeGNError(w, notation, ctx.assembly, "could not resolve variant: "+notation)
		return
	}

	v := variants[0]
	anns, err := s.annotateVariant(ctx, v)
	if err != nil {
		s.logger.Error("annotation error", zap.Error(err), zap.String("input", notation))
		writeGNError(w, notation, ctx.assembly, "annotation failed: "+err.Error())
		return
	}

	opts := s.parseGNMarshalOptions(r)
	s.enrichFields(&opts, ctx, v, anns)
	data, err := output.MarshalGNAnnotation(notation, v, anns, ctx.assembly, opts)
	if err != nil {
		writeError(w, http.StatusInternalServerError, "marshal error: "+err.Error())
		return
	}

	w.Header().Set("Content-Type", "application/json")
	w.Write(data)
	w.Write([]byte("\n"))
}

// handleGNHGVSPost handles POST /genome-nexus/{assembly}/annotation
// Body: JSON array of HGVS notation strings.
func (s *Server) handleGNHGVSPost(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}

	var notations []string
	if err := json.NewDecoder(r.Body).Decode(&notations); err != nil {
		writeDecodeError(w, err)
		return
	}
	if len(notations) == 0 {
		writeError(w, http.StatusBadRequest, "empty array")
		return
	}

	baseOpts := s.parseGNMarshalOptions(r)
	results := make([]json.RawMessage, 0, len(notations))
	for _, notation := range notations {
		variants, err := s.resolveHGVS(ctx, notation)
		if err != nil {
			results = append(results, gnErrorEntry(notation, ctx.assembly, err.Error()))
			continue
		}

		for _, v := range variants {
			anns, err := s.annotateVariant(ctx, v)
			if err != nil {
				s.logger.Error("annotation error", zap.Error(err), zap.String("input", notation))
				results = append(results, gnErrorEntry(notation, ctx.assembly, "annotation failed: "+err.Error()))
				continue
			}

			opts := baseOpts
			s.enrichFields(&opts, ctx, v, anns)
			data, err := output.MarshalGNAnnotation(notation, v, anns, ctx.assembly, opts)
			if err != nil {
				results = append(results, gnErrorEntry(notation, ctx.assembly, "marshal error: "+err.Error()))
				continue
			}
			results = append(results, data)
		}
	}

	w.Header().Set("Content-Type", "application/json")
	writeJSONArray(w, results)
}

// enrichFields fills in everything fields= asked for that has to be looked
// up per variant rather than derived from the annotations already in hand.
func (s *Server) enrichFields(opts *output.GNMarshalOptions, ctx *assemblyContext, v *vcf.Variant, anns []*annotate.Annotation) {
	s.enrichMyVariantInfo(opts, v, ctx.assembly, anns)
	if opts.IncludeMutationAssessor {
		if ma, ok := s.mutationAssessorFor(ctx, v); ok {
			opts.MutationAssessorData = &ma
		}
	}
	if opts.IncludeNucleotideContext {
		if nc, ok := nucleotideContextFor(ctx.genomeRef, ctx.assembly, v, ""); ok {
			opts.NucleotideContextData = &nc
		}
	}
}

// enrichMyVariantInfo populates opts.MyVariantInfoData from local annotation extras
// (gnomAD, dbSNP) when available, falling back to myvariant.info API when local data
// is not available.
func (s *Server) enrichMyVariantInfo(opts *output.GNMarshalOptions, v *vcf.Variant, assembly string, anns []*annotate.Annotation) {
	if !opts.IncludeMyVariantInfo {
		return
	}

	ref := v.Ref
	if ref == "" {
		ref = "-"
	}
	alt := v.Alt
	if alt == "" {
		alt = "-"
	}

	// Try local data first (from genomic index extras).
	src := firstAnnotationWithExtras(anns)
	if src != nil {
		gnomadAF := src.GetExtraKey("gnomad.af")
		dbsnpID := src.GetExtraKey("dbsnp.id")
		if gnomadAF != "" || dbsnpID != "" {
			mvi := &output.GNMyVariantInfo{
				Variant: fmt.Sprintf("chr%s:g.%d%s>%s", v.Chrom, v.Pos, ref, alt),
				Query:   fmt.Sprintf("chr%s:g.%d%s>%s", v.Chrom, v.Pos, ref, alt),
				Hgvs:    fmt.Sprintf("chr%s:g.%d%s>%s", v.Chrom, v.Pos, ref, alt),
				Vcf: &output.GNVcf{
					Ref:      ref,
					Alt:      alt,
					Position: fmt.Sprintf("%d", v.Pos),
				},
			}
			if dbsnpID != "" {
				mvi.Dbsnp = &output.GNDbsnp{Rsid: dbsnpID}
			}
			if gnomadAF != "" {
				gnomadAC := src.GetExtraKey("gnomad.ac")
				gnomadAN := src.GetExtraKey("gnomad.an")
				gnomadNhomalt := src.GetExtraKey("gnomad.nhomalt")
				mvi.GnomadExome = buildLocalGnomad(gnomadAF, gnomadAC, gnomadAN, gnomadNhomalt)
			}
			opts.MyVariantInfoData = &output.GNMyVariantInfoAnnotation{Annotation: mvi}
			return
		}
	}

	// Fall back to myvariant.info API.
	if s.myVariantClient == nil {
		return
	}
	hgvsg := fmt.Sprintf("%s:g.%d%s>%s", v.Chrom, v.Pos, ref, alt)
	resp, err := s.myVariantClient.Fetch(hgvsg, assembly)
	if err != nil {
		s.logger.Warn("myvariant.info fetch failed", zap.Error(err), zap.String("hgvsg", hgvsg))
		return
	}
	if resp == nil {
		return
	}
	opts.MyVariantInfoData = &output.GNMyVariantInfoAnnotation{
		Annotation: convertMyVariantInfo(resp.Annotation),
	}
}

// buildLocalGnomad constructs a GNGnomad from local genomic index values.
// Only overall frequency is available locally (not per-population).
func buildLocalGnomad(af, ac, an, nhomalt string) *output.GNGnomad {
	g := &output.GNGnomad{
		AlleleFrequency: map[string]interface{}{},
		AlleleCount:     map[string]interface{}{},
		AlleleNumber:    map[string]interface{}{},
		Homozygotes:     map[string]interface{}{},
	}
	if v, err := strconv.ParseFloat(af, 64); err == nil {
		g.AlleleFrequency["af"] = v
	}
	if v, err := strconv.Atoi(ac); err == nil {
		g.AlleleCount["ac"] = v
	}
	if v, err := strconv.Atoi(an); err == nil {
		g.AlleleNumber["an"] = v
	}
	if v, err := strconv.Atoi(nhomalt); err == nil {
		g.Homozygotes["hom"] = v
	}
	return g
}

// firstAnnotationWithExtras returns the first annotation with extras populated.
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

// convertMyVariantInfo converts from the myvariantinfo package types to the output package types.
func convertMyVariantInfo(src *myvariantinfo.MyVariantInfo) *output.GNMyVariantInfo {
	if src == nil {
		return nil
	}
	dst := &output.GNMyVariantInfo{
		Variant: src.Variant,
		Query:   src.Query,
		Hgvs:    src.Hgvs,
	}
	if src.Dbsnp != nil {
		dst.Dbsnp = &output.GNDbsnp{Rsid: src.Dbsnp.Rsid}
	}
	if src.GnomadExome != nil {
		dst.GnomadExome = &output.GNGnomad{
			AlleleCount:     src.GnomadExome.AlleleCount,
			AlleleFrequency: src.GnomadExome.AlleleFrequency,
			AlleleNumber:    src.GnomadExome.AlleleNumber,
			Homozygotes:     src.GnomadExome.Homozygotes,
		}
	}
	if src.GnomadGenome != nil {
		dst.GnomadGenome = &output.GNGnomad{
			AlleleCount:     src.GnomadGenome.AlleleCount,
			AlleleFrequency: src.GnomadGenome.AlleleFrequency,
			AlleleNumber:    src.GnomadGenome.AlleleNumber,
			Homozygotes:     src.GnomadGenome.Homozygotes,
		}
	}
	if src.Vcf != nil {
		dst.Vcf = &output.GNVcf{
			Ref:      src.Vcf.Ref,
			Alt:      src.Vcf.Alt,
			Position: src.Vcf.Position,
		}
	}
	return dst
}

// parseGNMarshalOptions extracts GN marshal options from query parameters.
// Supports both comma-separated (?fields=a,b) and repeated (?fields=a&fields=b).
func (s *Server) parseGNMarshalOptions(r *http.Request) output.GNMarshalOptions {
	fields := strings.Join(r.URL.Query()["fields"], ",")
	source := r.URL.Query().Get("isoformOverrideSource")
	cancer, curated := s.CancerGenes()
	return output.GNMarshalOptions{
		IncludeAnnotationSummary: strings.Contains(fields, "annotation_summary"),
		IncludeClinVar:           strings.Contains(fields, "clinvar"),
		IncludeHotspots:          strings.Contains(fields, "hotspots"),
		IncludeSignal:            strings.Contains(fields, "signal"),
		IncludeMyVariantInfo:     strings.Contains(fields, "my_variant_info"),
		IncludeMutationAssessor:  strings.Contains(fields, "mutation_assessor"),
		IncludeNucleotideContext: strings.Contains(fields, "nucleotide_context"),
		OverrideTranscripts:      s.OverrideTranscripts(source),
		CancerGenes:              cancer,
		CuratedGenes:             curated,
		OfficialGeneSymbols:      s.OfficialGeneSymbols(),
		GeneSymbols:              s.geneSymbolLookup(r),
		HGNCIDs: func(symbol string) string {
			meta, _ := s.GeneMetadata(symbol)
			return meta.HGNCID
		},
		EnsemblGene: s.EnsemblGene,
		HGNCIDForGene: func(symbol, geneID string) string {
			meta, ok := s.GeneMetadata(symbol)
			if !ok || meta.HGNCID == "" {
				return ""
			}
			if !sameEnsemblGene(meta.EnsemblGeneID, geneID) {
				return ""
			}
			return meta.HGNCID
		},
		EntrezGeneIDs: func(symbol string) string {
			meta, _ := s.GeneMetadata(symbol)
			return meta.EntrezGeneID
		},
		Revue:         s.Revue(),
		Genome:        s.genomeReference(r),
		UniprotIDs:    s.uniprotLookup(r),
		IncludePtms:   strings.Contains(fields, "ptms"),
		PtmLookup:     s.ptmLookup(r),
		HotspotLookup: s.hotspotLookup(r),
		// genome-nexus is deployed with overwrite_by_confirmed_revue_only on,
		// so an entry still under review does not displace a prediction.
		RevueConfirmedOnly: true,
	}
}

// parseCommaGenomicLocation parses "7,140753336,140753336,A,T" into a GenomicLocation.
func parseCommaGenomicLocation(s string) (input.GenomicLocation, error) {
	parts := strings.Split(s, ",")
	if len(parts) != 5 {
		return input.GenomicLocation{}, fmt.Errorf("invalid genomic location %q (expected chrom,start,end,ref,alt)", s)
	}

	start, err := strconv.ParseInt(parts[1], 10, 64)
	if err != nil {
		return input.GenomicLocation{}, fmt.Errorf("invalid start in genomic location %q", s)
	}
	end, err := strconv.ParseInt(parts[2], 10, 64)
	if err != nil {
		return input.GenomicLocation{}, fmt.Errorf("invalid end in genomic location %q", s)
	}

	return input.GenomicLocation{
		Chromosome:      parts[0],
		Start:           start,
		End:             end,
		ReferenceAllele: parts[3],
		VariantAllele:   parts[4],
	}, nil
}

// genomeReference returns the reference genome for the assembly a request
// names, or nil where none was built. Without it hgvsg is not renormalised.
func (s *Server) genomeReference(r *http.Request) output.GenomeSequence {
	ctx := s.getAssembly(r.PathValue("assembly"))
	if ctx == nil {
		ctx = s.soleAssembly()
	}
	if ctx == nil || ctx.genomeRef == nil {
		return nil
	}
	return ctx.genomeRef
}

// uniprotLookup returns the transcript-to-UniProt lookup for the assembly a
// request names, or nil where no mapping is loaded.
func (s *Server) uniprotLookup(r *http.Request) func(string) string {
	ctx := s.getAssembly(r.PathValue("assembly"))
	if ctx == nil {
		ctx = s.soleAssembly()
	}
	if ctx == nil || ctx.uniprot == nil {
		return nil
	}
	return ctx.uniprot.LookupByTranscript
}

// ptmLookup returns the post-translational modification lookup for the
// assembly a request names, or nil where no PTM data is loaded.
// geneSymbolLookup names a transcript's gene.
//
// Whatever the GENCODE release calls it stands, so long as HGNC knows that
// name. Where it does not -- a clone-based name like AC005152.2, from a
// release predating the HGNC assignment -- the Ensembl transcript records
// have the approved symbol, which here is SOX9-AS1.
//
// The test is "does HGNC know this name", not "does it look like a clone
// name", and it has to be that way round: Ensembl 92 and GENCODE v19 assign
// some transcripts to different genes outright, and preferring the transcript
// records everywhere renamed TCF3 to TCF7L1, ERF to ETF1 and TRAF2 to TANK
// across 1,684 MAF rows.
func (s *Server) geneSymbolLookup(r *http.Request) func(string, string) string {
	ctx := s.getAssembly(r.PathValue("assembly"))
	if ctx == nil {
		ctx = s.soleAssembly()
	}
	if ctx == nil || ctx.ensemblTx == nil {
		return nil
	}
	return func(transcriptID, gencodeName string) string {
		if _, known := s.GeneMetadata(gencodeName); known {
			return gencodeName
		}
		return ctx.ensemblTx.HugoSymbol(transcriptID)
	}
}

// hotspotLookup answers the "hotspots" field of an annotation from the
// hotspots table, so that a residue which is a hotspot more than once -- BRAF
// V600 is both a single residue hotspot and a 3d one -- reports every record
// with its counts, as genome-nexus does.
func (s *Server) hotspotLookup(r *http.Request) func(*annotate.Annotation, string, bool) []output.GNHotspotEntry {
	ctx := s.getAssembly(r.PathValue("assembly"))
	if ctx == nil {
		ctx = s.soleAssembly()
	}
	if ctx == nil || ctx.hotspots == nil {
		return nil
	}
	// An annotation names no hotspots release, and v3 accepts every row.
	const version = "v3"
	return func(ann *annotate.Annotation, variantType string, inframe bool) []output.GNHotspotEntry {
		return hotspotsForAnnotation(ctx, ann, variantType, inframe, version)
	}
}

func (s *Server) ptmLookup(r *http.Request) func(string) []output.GNPtmEntry {
	ctx := s.getAssembly(r.PathValue("assembly"))
	if ctx == nil {
		ctx = s.soleAssembly()
	}
	if ctx == nil || ctx.ptm == nil {
		return nil
	}
	return func(transcriptID string) []output.GNPtmEntry {
		sites := ctx.ptm.LookupByTranscript(transcriptID)
		entries := make([]output.GNPtmEntry, 0, len(sites))
		for _, p := range sites {
			entries = append(entries, output.GNPtmEntry{
				UniprotEntry:         p.UniprotEntry,
				UniprotAccession:     p.UniprotAccession,
				EnsemblTranscriptIds: p.EnsemblTranscriptIds,
				Position:             p.Position,
				Type:                 p.Type,
				PubmedIds:            p.PubmedIds,
				Sequence:             p.Sequence,
			})
		}
		return entries
	}
}

// sameEnsemblGene compares two Ensembl gene identifiers, ignoring the
// version suffix one of them may carry.
func sameEnsemblGene(a, b string) bool {
	if a == "" || b == "" {
		return false
	}
	if i := strings.IndexByte(a, '.'); i >= 0 {
		a = a[:i]
	}
	if i := strings.IndexByte(b, '.'); i >= 0 {
		b = b[:i]
	}
	return a == b
}
