package server

import (
	"encoding/json"
	"net/http"
	"strings"

	"github.com/inodb/vibe-vep/internal/output"
	"go.uber.org/zap"
)

// Two genome-nexus routes answer out of the annotation it already builds.
//
// /hgvs is the older spelling of /annotation: genome-nexus marks it deprecated
// and hides it from the docs, but it is still served, and it differs in one
// way that matters -- the GET takes a comma-separated list and answers with an
// array, where /annotation/{variant} answers with one object.
//
// /annotation/summary returns the annotation_summary member alone. It is built
// here by building the whole annotation and taking that member, so the summary
// a client gets from this route is the same one embedded in a full response
// rather than a second implementation that can drift from it.

// gnAnnotateNotations annotates each notation and returns the marshalled
// genome-nexus responses, one per variant a notation resolved to, with a
// genome-nexus-shaped error entry wherever one failed.
func (s *Server) gnAnnotateNotations(ctx *assemblyContext, notations []string, baseOpts output.GNMarshalOptions) []json.RawMessage {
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
	return results
}

// handleGNHGVSListGet handles GET {prefix}/hgvs/{variants}, where variants is
// a comma-separated list and the answer is always an array.
func (s *Server) handleGNHGVSListGet(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	notations := splitNotations(r.PathValue("variants"))
	if len(notations) == 0 {
		writeError(w, http.StatusBadRequest, "no variants given")
		return
	}
	w.Header().Set("Content-Type", "application/json")
	writeJSONArray(w, s.gnAnnotateNotations(ctx, notations, s.parseGNMarshalOptions(r)))
}

// splitNotations splits a comma-separated path segment, dropping empties so a
// trailing comma does not become a variant that fails to resolve.
func splitNotations(raw string) []string {
	parts := strings.Split(raw, ",")
	out := make([]string, 0, len(parts))
	for _, p := range parts {
		if p = strings.TrimSpace(p); p != "" {
			out = append(out, p)
		}
	}
	return out
}

// summaryOptions returns the marshal options with the summary switched on
// whatever fields= said, because this route's whole answer is that member.
func (s *Server) summaryOptions(r *http.Request) output.GNMarshalOptions {
	opts := s.parseGNMarshalOptions(r)
	opts.IncludeAnnotationSummary = true
	return opts
}

// summaryFor builds one variant's annotation and returns its summary member,
// or nil where the variant could not be annotated.
func (s *Server) summaryFor(ctx *assemblyContext, notation string, opts output.GNMarshalOptions) *output.GNAnnotationSummary {
	variants, err := s.resolveHGVS(ctx, notation)
	if err != nil || len(variants) == 0 {
		return nil
	}
	v := variants[0]
	anns, err := s.annotateVariant(ctx, v)
	if err != nil {
		s.logger.Error("annotation error", zap.Error(err), zap.String("input", notation))
		return nil
	}
	o := opts
	s.enrichFields(&o, ctx, v, anns)
	built, err := output.BuildGNAnnotation(notation, v, anns, ctx.assembly, o)
	if err != nil {
		return nil
	}
	return built.AnnotationSummary
}

// handleGNSummaryGet handles GET {prefix}/annotation/summary/{variant}.
func (s *Server) handleGNSummaryGet(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	summary := s.summaryFor(ctx, r.PathValue("variant"), s.summaryOptions(r))
	if summary == nil {
		writeJSON(w, http.StatusOK, output.GNAnnotationSummary{})
		return
	}
	writeJSON(w, http.StatusOK, summary)
}

// handleGNSummaryPost handles POST {prefix}/annotation/summary.
//
// A variant that cannot be annotated is left out rather than returned empty,
// which is what genome-nexus does: its service collects the summaries it could
// build and drops the rest.
func (s *Server) handleGNSummaryPost(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	notations, ok := decodeStringList(w, r)
	if !ok {
		return
	}
	opts := s.summaryOptions(r)
	out := make([]*output.GNAnnotationSummary, 0, len(notations))
	for _, notation := range notations {
		if summary := s.summaryFor(ctx, notation, opts); summary != nil {
			out = append(out, summary)
		}
	}
	writeJSON(w, http.StatusOK, out)
}
