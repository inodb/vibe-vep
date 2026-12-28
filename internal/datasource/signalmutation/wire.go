package signalmutation

import (
	"encoding/json"
	"strings"
)

// The types here are genome-nexus's SignalMutation model and the four it
// nests, field for field. The export carries more than the model declares --
// a per-signature map, a germline_homozygous count inside the population
// counts, a biallelic frequency -- and genome-nexus drops each of them,
// because a field its model does not declare never reaches the wire.
//
// Projecting onto the model rather than passing the export through is what
// makes the answers agree. It also makes the index a third of the size: the
// signatures map alone is 25 entries per tumour type per mutation.

// mutation is one SIGNAL record as genome-nexus sends it.
type mutation struct {
	HugoGeneSymbol                    string             `json:"hugoGeneSymbol,omitempty"`
	Chromosome                        string             `json:"chromosome,omitempty"`
	StartPosition                     *int64             `json:"startPosition,omitempty"`
	EndPosition                       *int64             `json:"endPosition,omitempty"`
	ReferenceAllele                   string             `json:"referenceAllele,omitempty"`
	VariantAllele                     string             `json:"variantAllele,omitempty"`
	MutationStatus                    string             `json:"mutationStatus,omitempty"`
	Pathogenic                        string             `json:"pathogenic,omitempty"`
	Penetrance                        string             `json:"penetrance,omitempty"`
	OverallNumberOfGermlineHomozygous *int64             `json:"overallNumberOfGermlineHomozygous,omitempty"`
	CountsByTumorType                 []countByTumorType `json:"countsByTumorType,omitempty"`
	BiallelicCountsByTumorType        []countByTumorType `json:"biallelicCountsByTumorType,omitempty"`
	QcPassCountsByTumorType           []countByTumorType `json:"qcPassCountsByTumorType,omitempty"`
	GeneralPopulationStats            *generalPopStats   `json:"generalPopulationStats,omitempty"`
	MskExperReview                    *bool              `json:"mskExperReview,omitempty"`
	StatsByTumorType                  []statsByTumorType `json:"statsByTumorType,omitempty"`
}

type countByTumorType struct {
	TumorType      string `json:"tumorType,omitempty"`
	TumorTypeCount *int64 `json:"tumorTypeCount,omitempty"`
	VariantCount   *int64 `json:"variantCount,omitempty"`
}

type generalPopStats struct {
	Counts      *popStats `json:"counts,omitempty"`
	Frequencies *popStats `json:"frequencies,omitempty"`
}

type popStats struct {
	Impact *float64 `json:"impact,omitempty"`
	Eur    *float64 `json:"eur,omitempty"`
	Afr    *float64 `json:"afr,omitempty"`
	Asn    *float64 `json:"asn,omitempty"`
	Asj    *float64 `json:"asj,omitempty"`
	Oth    *float64 `json:"oth,omitempty"`
}

type hrdScore struct {
	Lst          *float64 `json:"lst,omitempty"`
	NtelomericAi *float64 `json:"ntelomericAi,omitempty"`
	FractionLoh  *float64 `json:"fractionLoh,omitempty"`
}

type statsByTumorType struct {
	TumorType                  string    `json:"tumorType,omitempty"`
	NCancerTypeCount           *int64    `json:"nCancerTypeCount,omitempty"`
	FCancerTypeCount           *float64  `json:"fCancerTypeCount,omitempty"`
	FBiallelic                 *float64  `json:"fBiallelic,omitempty"`
	AgeAtDx                    *int64    `json:"ageAtDx,omitempty"`
	Tmb                        *float64  `json:"tmb,omitempty"`
	MsiScore                   *float64  `json:"msiScore,omitempty"`
	NumberWithSig              *int64    `json:"numberWithSig,omitempty"`
	HrdScore                   *hrdScore `json:"hrdScore,omitempty"`
	NumberOfGermlineHomozygous *int64    `json:"numberOfGermlineHomozygous,omitempty"`
}

// obj reads a nested object out of a decoded record.
func obj(m map[string]any, key string) map[string]any {
	v, _ := m[key].(map[string]any)
	return v
}

// arr reads a nested array out of a decoded record.
func arr(m map[string]any, key string) []any {
	v, _ := m[key].([]any)
	return v
}

// text reads a string, answering "" where the export recorded null.
func text(m map[string]any, key string) string {
	s, _ := m[key].(string)
	return s
}

// flt reads a number as a float, or nil where the export recorded null. The
// export writes some counts as floats and some as integers for the same field,
// so every number is read the same way and typed on the way out.
func flt(m map[string]any, key string) *float64 {
	n, ok := m[key].(json.Number)
	if !ok {
		return nil
	}
	f, err := n.Float64()
	if err != nil {
		return nil
	}
	return &f
}

// whole reads a number as a whole number, which is what genome-nexus's model
// declares for the counts even where the export writes 149.0.
func whole(m map[string]any, key string) *int64 {
	f := flt(m, key)
	if f == nil {
		return nil
	}
	n := int64(*f)
	return &n
}

// boolean reads a flag, or nil where the export recorded null.
func boolean(m map[string]any, key string) *bool {
	b, ok := m[key].(bool)
	if !ok {
		return nil
	}
	return &b
}

// call reads the pathogenicity call, which the export writes as a number and
// genome-nexus reports as a string.
func call(m map[string]any, key string) string {
	switch v := m[key].(type) {
	case string:
		return v
	case json.Number:
		return strings.TrimSuffix(v.String(), ".0")
	}
	return ""
}

func counts(raw []any) []countByTumorType {
	if len(raw) == 0 {
		return nil
	}
	out := make([]countByTumorType, 0, len(raw))
	for _, item := range raw {
		m, ok := item.(map[string]any)
		if !ok {
			continue
		}
		out = append(out, countByTumorType{
			TumorType:      text(m, "tumor_type"),
			TumorTypeCount: whole(m, "tumor_type_count"),
			VariantCount:   whole(m, "variant_count"),
		})
	}
	return out
}

func population(m map[string]any) *popStats {
	if m == nil {
		return nil
	}
	return &popStats{
		Impact: flt(m, "impact"),
		Eur:    flt(m, "eur"),
		Afr:    flt(m, "afr"),
		Asn:    flt(m, "asn"),
		Asj:    flt(m, "asj"),
		Oth:    flt(m, "oth"),
	}
}

func stats(raw []any) []statsByTumorType {
	if len(raw) == 0 {
		return nil
	}
	out := make([]statsByTumorType, 0, len(raw))
	for _, item := range raw {
		m, ok := item.(map[string]any)
		if !ok {
			continue
		}
		s := statsByTumorType{
			TumorType:        text(m, "tumor_type"),
			NCancerTypeCount: whole(m, "n_cancer_type_count"),
			FCancerTypeCount: flt(m, "f_cancer_type_count"),
			FBiallelic:       flt(m, "f_biallelic"),
			AgeAtDx:          whole(m, "age_at_dx"),
			Tmb:              flt(m, "tmb"),
			MsiScore:         flt(m, "msi_score"),
			// n_with_sig is numberWithSig, and the n_germline_homozygous
			// beside it is numberOfGermlineHomozygous -- not the
			// overallNumberOfGermlineHomozygous the same export key means at
			// the top level. The two are different fields of different models
			// that the export happens to spell alike.
			NumberWithSig:              whole(m, "n_with_sig"),
			NumberOfGermlineHomozygous: whole(m, "n_germline_homozygous"),
		}
		if h := obj(m, "hrd_score"); h != nil {
			s.HrdScore = &hrdScore{
				Lst:          flt(h, "lst"),
				NtelomericAi: flt(h, "ntelomeric_ai"),
				FractionLoh:  flt(h, "fraction_loh"),
			}
		}
		out = append(out, s)
	}
	return out
}

// project turns one decoded export record into the model genome-nexus sends.
func project(m map[string]any) mutation {
	out := mutation{
		HugoGeneSymbol:                    text(m, "hugo_gene_symbol"),
		Chromosome:                        text(m, "chromosome"),
		StartPosition:                     whole(m, "start_position"),
		EndPosition:                       whole(m, "end_position"),
		ReferenceAllele:                   text(m, "reference_allele"),
		VariantAllele:                     text(m, "variant_allele"),
		MutationStatus:                    text(m, "mutation_status"),
		Pathogenic:                        call(m, "pathogenic"),
		Penetrance:                        text(m, "penetrance"),
		OverallNumberOfGermlineHomozygous: whole(m, "n_germline_homozygous"),
		CountsByTumorType:                 counts(arr(m, "counts_by_tumor_type")),
		BiallelicCountsByTumorType:        counts(arr(m, "biallelic_counts_by_tumor_type")),
		QcPassCountsByTumorType:           counts(arr(m, "qc_pass_counts_by_tumor_type")),
		MskExperReview:                    boolean(m, "msk_expert_review"),
		StatsByTumorType:                  stats(arr(m, "stats_by_tumor_type")),
	}
	if g := obj(m, "general_population_stats"); g != nil {
		out.GeneralPopulationStats = &generalPopStats{
			Counts:      population(obj(g, "counts")),
			Frequencies: population(obj(g, "frequencies")),
		}
	}
	return out
}
