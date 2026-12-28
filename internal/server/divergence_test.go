package server

import "testing"

func TestDivergenceRegisterLoads(t *testing.T) {
	d, err := LoadDivergences("testdata/divergences.tsv")
	if err != nil {
		t.Fatalf("LoadDivergences: %v", err)
	}
	if len(d) != 1 {
		t.Fatalf("got %d entries, want 1 -- adding one is a decision that needs review", len(d))
	}
	e := d[0]
	if e.ID != "ensembl-1609" || e.Field != "hgvsc" || e.OracleOp != "ins" || e.OursOp != "dup" {
		t.Errorf("entry = %+v", e)
	}
	if e.Issue == "" || e.Reason == "" {
		t.Error("a sanctioned divergence must carry its issue and its reason")
	}
}

// A missing register means nothing has been sanctioned, which is a valid
// state and not an error.
func TestDivergenceRegisterMayBeAbsent(t *testing.T) {
	d, err := LoadDivergences("testdata/no-such-file.tsv")
	if err != nil || d != nil {
		t.Errorf("got %v, %v; want nil, nil", d, err)
	}
}

func TestDivergenceMatchesOnlyTheSanctionedShape(t *testing.T) {
	d, err := LoadDivergences("testdata/divergences.tsv")
	if err != nil {
		t.Fatalf("LoadDivergences: %v", err)
	}
	for _, tc := range []struct {
		name   string
		field  string
		oracle string
		ours   string
		want   bool
	}{
		{
			name:   "the reverse-strand dup reported as ins",
			field:  "transcript_consequences[].hgvsc",
			oracle: "ENST00000277541.3:c.1868_1869insGCC",
			ours:   "ENST00000277541.3:c.1866_1868dup",
			want:   true,
		},
		{
			name:   "the same class in the annotation summary",
			field:  "annotation_summary.transcriptConsequenceSummary.hgvsc",
			oracle: "ENST00000277541.3:c.1868_1869insGCC",
			ours:   "ENST00000277541.3:c.1866_1868dup",
			want:   true,
		},
		{
			// The numbering class: same operator both sides, so it is not
			// sanctioned and must keep being counted as a gap.
			name:   "a coding position that simply differs",
			field:  "transcript_consequences[].hgvsc",
			oracle: "ENST00000430799.2:c.2237del",
			ours:   "ENST00000430799.2:c.2239del",
			want:   false,
		},
		{
			name:   "a delins is not an ins",
			field:  "transcript_consequences[].hgvsc",
			oracle: "ENST00000269305.4:c.1_2delinsAG",
			ours:   "ENST00000269305.4:c.1_2dup",
			want:   false,
		},
		{
			name:   "another field entirely",
			field:  "transcript_consequences[].hgvsp",
			oracle: "ENSP00000277541.3:p.Ala623_Ala624insAla",
			ours:   "ENSP00000277541.3:p.Ala622_Ala623dup",
			want:   false,
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			got, ok := d.Match(tc.field, tc.oracle, tc.ours)
			if ok != tc.want {
				t.Errorf("Match = %v (%s), want %v", ok, got.ID, tc.want)
			}
		})
	}
}

func TestHGVSOperator(t *testing.T) {
	for name, want := range map[string]string{
		"c.1868_1869insGCC": "ins",
		"c.1866_1868dup":    "dup",
		"c.2237del":         "del",
		"c.1_2delinsAG":     "delins",
		"c.1284_1285inv":    "inv",
		"c.1441C>T":         "sub",
		"c.152-6636T>C":     "sub",
		"":                  "sub",
	} {
		if got := hgvsOperator(name); got != want {
			t.Errorf("hgvsOperator(%q) = %q, want %q", name, got, want)
		}
	}
}
