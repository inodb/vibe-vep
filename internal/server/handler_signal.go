package server

import (
	"encoding/json"
	"net/http"

	"github.com/inodb/vibe-vep/internal/vcf"
)

// The /signal endpoints report the SIGNAL mutation catalogue: per-tumour-type
// counts, the germline pathogenicity call, the penetrance and the population
// statistics. They read the catalogue index, which is a different file from
// the SIGNAL frequencies the annotation path reads -- a frequency alone
// cannot answer any of these.
//
// The catalogue is optional. Without it these answer with an empty list
// rather than failing, which is what genome-nexus does when its own
// collection was never imported.

// signalMutationFilter is the POST body: a list of gene symbols.
type signalMutationFilter struct {
	HugoSymbols []string `json:"hugoSymbols"`
}

// handleSignalMutationGet handles GET {prefix}/signal/mutation?hugoGeneSymbol=X.
//
// A request naming no gene answers empty, because genome-nexus asks its
// repository for the documents whose symbol is null and finds none.
func (s *Server) handleSignalMutationGet(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	docs := ctx.signalMut.ByHugoSymbol(r.URL.Query().Get("hugoGeneSymbol"))
	writeSignalDocs(w, docs)
}

// handleSignalMutationPost handles POST {prefix}/signal/mutation, whose body
// names the genes to report.
func (s *Server) handleSignalMutationPost(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	var filter signalMutationFilter
	if err := json.NewDecoder(r.Body).Decode(&filter); err != nil {
		writeDecodeError(w, err)
		return
	}
	var docs []json.RawMessage
	for _, symbol := range filter.HugoSymbols {
		docs = append(docs, ctx.signalMut.ByHugoSymbol(symbol)...)
	}
	writeSignalDocs(w, docs)
}

// handleSignalMutationByHgvs handles GET {prefix}/signal/mutation/hgvs/{variant}.
func (s *Server) handleSignalMutationByHgvs(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	variants, err := s.resolveHGVS(ctx, r.PathValue("variant"))
	if err != nil || len(variants) == 0 {
		writeSignalDocs(w, nil)
		return
	}
	v := variants[0]
	start, end, ref, alt := mafStyle(v)
	writeSignalDocs(w, ctx.signalMut.ByLocation(v.Chrom, start, end, ref, alt))
}

// mafStyle gives a variant's coordinates the way the SIGNAL catalogue records
// them, which is the MAF convention rather than VCF's: an insertion between
// N and N+1 spans those two positions and names no reference base, and a
// missing allele is written "-" rather than left empty.
func mafStyle(v *vcf.Variant) (start, end int64, ref, alt string) {
	start, end = v.Pos, v.Pos+int64(len(v.Ref))-1
	if len(v.Ref) == 0 {
		end = v.Pos + 1
	}
	ref, alt = v.Ref, v.Alt
	if ref == "" {
		ref = "-"
	}
	if alt == "" {
		alt = "-"
	}
	return start, end, ref, alt
}

// writeSignalDocs writes the stored documents as a JSON array. They are
// already encoded, so this writes them through rather than decoding a counts
// array of sixty tumour types per mutation only to encode it again.
func writeSignalDocs(w http.ResponseWriter, docs []json.RawMessage) {
	w.Header().Set("Content-Type", "application/json")
	writeJSONArray(w, docs)
}
