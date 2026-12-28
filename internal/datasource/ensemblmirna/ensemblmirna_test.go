package ensemblmirna

import (
	"path/filepath"
	"reflect"
	"testing"
)

// The three core tables reduce to the mature miRNA table, and reading it back
// gives the offsets the release records, in its order, for every transcript
// that carries them and none that does not.
func TestReduceAndLoad(t *testing.T) {
	out := filepath.Join(t.TempDir(), "ensembl_mature_mirna.txt")
	n, err := Reduce(
		filepath.Join("testdata", "transcript.txt.gz"),
		filepath.Join("testdata", "transcript_attrib.txt.gz"),
		filepath.Join("testdata", "attrib_type.txt.gz"),
		out,
	)
	if err != nil {
		t.Fatalf("Reduce: %v", err)
	}
	if n != 2 {
		t.Fatalf("wrote %d transcripts, want 2", n)
	}

	store, err := Load(out)
	if err != nil {
		t.Fatalf("Load: %v", err)
	}
	if store.Len() != 2 {
		t.Fatalf("read %d transcripts, want 2", store.Len())
	}

	for _, tc := range []struct {
		name         string
		transcriptID string
		want         [][2]int64
	}{
		{
			name:         "one mature product",
			transcriptID: "ENST00000584072",
			want:         [][2]int64{{38, 57}},
		},
		{
			name:         "both arms, in the order the release records them",
			transcriptID: "ENST00000390768",
			want:         [][2]int64{{54, 75}, {56, 77}},
		},
		{
			name:         "a version suffix is ignored",
			transcriptID: "ENST00000584072.1",
			want:         [][2]int64{{38, 57}},
		},
		{
			name:         "a transcript with other attributes but no mature one",
			transcriptID: "ENST00000111111",
			want:         nil,
		},
		{
			name:         "a mature attribute that names no range at all",
			transcriptID: "ENST00000222222",
			want:         nil,
		},
		{
			name:         "a transcript the table does not have",
			transcriptID: "ENST00000333333",
			want:         nil,
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			got := store.MatureProducts(tc.transcriptID)
			if !reflect.DeepEqual(got, tc.want) {
				t.Errorf("MatureProducts(%q) = %v, want %v", tc.transcriptID, got, tc.want)
			}
		})
	}
}

// A nil store answers rather than panics, which is what a deployment without
// the table relies on.
func TestNilStore(t *testing.T) {
	var s *Store
	if s.Len() != 0 {
		t.Errorf("Len() = %d, want 0", s.Len())
	}
	if got := s.MatureProducts("ENST00000584072"); got != nil {
		t.Errorf("MatureProducts() = %v, want nil", got)
	}
}

// VEP reads the first pair of numbers an attribute value contains and ignores
// the rest of it, so a value it accepts is accepted here too.
func TestParseRange(t *testing.T) {
	for _, tc := range []struct {
		in    string
		want  [2]int64
		valid bool
	}{
		{in: "38-57", want: [2]int64{38, 57}, valid: true},
		{in: " 38-57 ", want: [2]int64{38, 57}, valid: true},
		{in: "38-57 (5p)", want: [2]int64{38, 57}, valid: true},
		{in: "5p 38-57", want: [2]int64{38, 57}, valid: true},
		{in: "38", valid: false},
		{in: "", valid: false},
		{in: "5p", valid: false},
	} {
		got, ok := parseRange(tc.in)
		if ok != tc.valid {
			t.Errorf("parseRange(%q) valid = %v, want %v", tc.in, ok, tc.valid)
			continue
		}
		if ok && got != tc.want {
			t.Errorf("parseRange(%q) = %v, want %v", tc.in, got, tc.want)
		}
	}
}
