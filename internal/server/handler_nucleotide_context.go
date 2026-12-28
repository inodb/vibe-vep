package server

import (
	"fmt"
	"net/http"
	"strings"

	"github.com/inodb/vibe-vep/internal/output"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// Nucleotide context is the three bases centred on a substituted one: the base
// before it, the base itself, and the base after, read off the forward strand
// whichever way the gene points.
//
// genome-nexus asks Ensembl's sequence service for them and passes its answer
// through untouched, adding only hgvs. This server reads its own reference
// genome instead, which holds the same sequence and costs no round trip, and
// writes Ensembl's field names so a client cannot tell the difference.

// gnNucleotideContext is the wire shape, which lives in output because the
// annotation response embeds it under fields=nucleotide_context as well as
// serving it from its own endpoint.
type gnNucleotideContext = output.GNNucleotideContext

// nucleotideContextFor reads the three bases around v, or reports false where
// the variant is not the kind that has them.
//
// Only a single-base substitution qualifies. genome-nexus refuses anything
// whose start and end differ or whose allele string is not one base over one
// (NucleotideContextServiceImpl), so an indel gets no context rather than a
// context of the wrong width, and this refuses the same set.
func nucleotideContextFor(genome output.GenomeSequence, assembly string, v *vcf.Variant, notation string) (gnNucleotideContext, bool) {
	if genome == nil || v == nil || len(v.Ref) != 1 || len(v.Alt) != 1 {
		return gnNucleotideContext{}, false
	}
	if !isBase(v.Ref) || !isBase(v.Alt) {
		return gnNucleotideContext{}, false
	}
	start, end := v.Pos-1, v.Pos+1
	if start < 1 {
		return gnNucleotideContext{}, false
	}
	seq, err := genome.Range(v.Chrom, start, end)
	if err != nil || len(seq) != 3 {
		return gnNucleotideContext{}, false
	}
	return gnNucleotideContext{
		Query:    fmt.Sprintf("%s:%d..%d:1", v.Chrom, start, end),
		Molecule: "dna",
		ID:       fmt.Sprintf("chromosome:%s:%s:%d:%d:1", assembly, v.Chrom, start, end),
		Seq:      strings.ToUpper(string(seq)),
		HGVS:     notation,
	}, true
}

// isBase reports whether s is a single unambiguous DNA base, which is what
// genome-nexus's [A-Z]/[A-Z] allele test comes down to for a substitution.
func isBase(s string) bool {
	switch strings.ToUpper(s) {
	case "A", "C", "G", "T":
		return true
	}
	return false
}

// handleNucleotideContextGet handles GET {prefix}/nucleotide_context/{variant}.
func (s *Server) handleNucleotideContextGet(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	notation := r.PathValue("variant")
	variants, err := s.resolveHGVS(ctx, notation)
	if err != nil || len(variants) == 0 {
		writeJSON(w, http.StatusOK, gnNucleotideContext{})
		return
	}
	nc, _ := nucleotideContextFor(ctx.genomeRef, ctx.assembly, variants[0], notation)
	writeJSON(w, http.StatusOK, nc)
}

// handleNucleotideContextPost handles POST {prefix}/nucleotide_context.
//
// A variant with no context is left out of the answer rather than returned
// empty: genome-nexus drops the ones its service throws NotFound for, so the
// list is shorter than the query where any variant was an indel.
func (s *Server) handleNucleotideContextPost(w http.ResponseWriter, r *http.Request) {
	ctx := s.requireAssembly(w, r)
	if ctx == nil {
		return
	}
	notations, ok := decodeStringList(w, r)
	if !ok {
		return
	}
	out := make([]gnNucleotideContext, 0, len(notations))
	for _, notation := range notations {
		variants, err := s.resolveHGVS(ctx, notation)
		if err != nil || len(variants) == 0 {
			continue
		}
		if nc, ok := nucleotideContextFor(ctx.genomeRef, ctx.assembly, variants[0], notation); ok {
			out = append(out, nc)
		}
	}
	writeJSON(w, http.StatusOK, out)
}
