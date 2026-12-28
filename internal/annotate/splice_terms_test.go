package annotate

import "testing"

// The stretches VEP measures a replacement's intron effects over.
func TestVEPDifferingRegions(t *testing.T) {
	for _, tc := range []struct {
		name string
		ref  string
		alt  string
		want [][2]int64
	}{
		{
			name: "a single base on either side is measured whole",
			ref:  "A",
			alt:  "GGGG",
			want: nil,
		},
		{
			name: "a deletion is measured whole",
			ref:  "ACGT",
			alt:  "-",
			want: nil,
		},
		{
			name: "shared bases in the middle are left out",
			ref:  "AGGGT",
			alt:  "CGGGA",
			want: [][2]int64{{0, 0}, {4, 4}},
		},
		{
			name: "a replacement shorter than what it replaces differs to the end",
			ref:  "ACGTT",
			alt:  "ACG",
			want: [][2]int64{{3, 4}},
		},
		{
			name: "a replacement longer than what it replaces reaches past it",
			ref:  "AC",
			alt:  "ACGTT",
			want: [][2]int64{{2, 4}},
		},
		{
			// X:53253908, the cohort's own case: ten of the twenty-one
			// replaced bases are shared, and the fifth base of the intron
			// is one of them.
			name: "the cohort's twenty-one base replacement",
			ref:  "GCCCCGGGGCTTACCGCGGGT",
			alt:  "CCCCGGCCCCG",
			want: [][2]int64{{0, 0}, {4, 4}, {6, 8}, {10, 20}},
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			got := vepDifferingRegions(tc.ref, tc.alt)
			if len(got) != len(tc.want) {
				t.Fatalf("regions = %v, want %v", got, tc.want)
			}
			for i := range got {
				if got[i] != tc.want[i] {
					t.Fatalf("regions = %v, want %v", got, tc.want)
				}
			}
		})
	}
}
