package signalmutation

import (
	"bytes"
	"encoding/json"
	"testing"
)

// decodeOne runs the export's own JSON through the decoder the builder uses,
// numbers and all, so a test exercises the same path a build does.
func decodeOne(t *testing.T, src string) map[string]any {
	t.Helper()
	dec := json.NewDecoder(bytes.NewReader([]byte(src)))
	dec.UseNumber()
	var raw map[string]any
	if err := dec.Decode(&raw); err != nil {
		t.Fatalf("decode fixture: %v", err)
	}
	return raw
}

// n_germline_homozygous means two different fields depending on where it
// appears: the overall count on the mutation, and the per-tumour-type count
// inside stats_by_tumor_type. A rename applied by key name alone writes the
// top-level name into both, which is wrong in a way nothing downstream can
// see -- the value is a plausible number under a plausible name.
func TestTheSameExportKeyMeansTwoFields(t *testing.T) {
	raw := decodeOne(t, `{
		"hugo_gene_symbol": "BRCA1",
		"mutation_status": "germline",
		"n_germline_homozygous": 7,
		"stats_by_tumor_type": [
			{"tumor_type": "Breast Cancer", "n_germline_homozygous": 3, "n_with_sig": 2}
		]
	}`)
	got := project(raw)

	if got.OverallNumberOfGermlineHomozygous == nil || *got.OverallNumberOfGermlineHomozygous != 7 {
		t.Errorf("overall count: got %v want 7", got.OverallNumberOfGermlineHomozygous)
	}
	if len(got.StatsByTumorType) != 1 {
		t.Fatalf("got %d tumour types, want 1", len(got.StatsByTumorType))
	}
	s := got.StatsByTumorType[0]
	if s.NumberOfGermlineHomozygous == nil || *s.NumberOfGermlineHomozygous != 3 {
		t.Errorf("per-tumour-type count: got %v want 3", s.NumberOfGermlineHomozygous)
	}
	if s.NumberWithSig == nil || *s.NumberWithSig != 2 {
		t.Errorf("n_with_sig is numberWithSig: got %v want 2", s.NumberWithSig)
	}
}

// genome-nexus's model declares a fixed set of fields, and a field it does
// not declare never reaches the wire however faithfully the export carries
// it. The signatures map is the biggest of those: passing it through would
// answer with data genome-nexus does not send, and make the index three
// times the size.
func TestAFieldTheModelDoesNotDeclareIsDropped(t *testing.T) {
	raw := decodeOne(t, `{
		"hugo_gene_symbol": "TP53",
		"general_population_stats": {
			"counts": {"impact": 1, "eur": 1, "germline_homozygous": 4},
			"frequencies": {"impact": 0.5, "biallelic": 1.0}
		},
		"stats_by_tumor_type": [
			{"tumor_type": "Breast Cancer", "signatures": {"apobec": "1/1"}}
		]
	}`)
	encoded, err := json.Marshal(project(raw))
	if err != nil {
		t.Fatal(err)
	}
	for _, gone := range []string{"germlineHomozygous", "biallelic", "signatures", "apobec"} {
		if bytes.Contains(encoded, []byte(gone)) {
			t.Errorf("%q reached the wire; genome-nexus's model does not declare it", gone)
		}
	}
	for _, kept := range []string{"impact", "eur", "tumorType"} {
		if !bytes.Contains(encoded, []byte(kept)) {
			t.Errorf("%q should have been kept", kept)
		}
	}
}

// The export writes the pathogenicity call as a number and genome-nexus
// reports it as a string, and writes counts as floats where the model types
// them as whole numbers.
func TestTheCallIsAStringAndTheCountsAreWhole(t *testing.T) {
	raw := decodeOne(t, `{
		"pathogenic": 1,
		"counts_by_tumor_type": [
			{"tumor_type": "Breast Cancer", "tumor_type_count": 149.0, "variant_count": 0.0}
		]
	}`)
	got := project(raw)
	if got.Pathogenic != "1" {
		t.Errorf("pathogenic: got %q want \"1\"", got.Pathogenic)
	}
	encoded, err := json.Marshal(got)
	if err != nil {
		t.Fatal(err)
	}
	if !bytes.Contains(encoded, []byte(`"tumorTypeCount":149`)) {
		t.Errorf("a count should be whole, got %s", encoded)
	}
}

// A record survives the round trip through the compressed blob the index
// stores, which is what every read goes through.
func TestARecordSurvivesStorage(t *testing.T) {
	raw := decodeOne(t, `{"hugo_gene_symbol":"BRAF","chromosome":"7","start_position":140453136,
		"end_position":140453136,"reference_allele":"A","variant_allele":"T","mutation_status":"somatic"}`)
	want, err := json.Marshal(project(raw))
	if err != nil {
		t.Fatal(err)
	}
	blob, err := encode(project(raw))
	if err != nil {
		t.Fatal(err)
	}
	got, err := decode(blob)
	if err != nil {
		t.Fatal(err)
	}
	if !bytes.Equal(got, want) {
		t.Errorf("round trip changed the record:\n got %s\nwant %s", got, want)
	}
}

func TestAMissingAlleleIsSpelledTheSameBothWays(t *testing.T) {
	if locationKey("7", 1, 2, "", "TT") != locationKey("7", 1, 2, "-", "tt") {
		t.Error("an empty allele and a dash should find the same row, and case should not matter")
	}
}
