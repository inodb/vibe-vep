package maf

import (
	"os"
	"path/filepath"
	"testing"
)

// A file says where its variants are under whichever names its pipeline
// chose, and all of them mean the same five columns.
func TestColumnsAreFoundUnderTheirUsualNames(t *testing.T) {
	for _, tc := range []struct {
		name   string
		header string
		want   ColumnIndices
	}{
		{
			name:   "a MAF",
			header: "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumor_Seq_Allele1\tTumor_Seq_Allele2",
			want:   ColumnIndices{Chromosome: 1, StartPosition: 2, EndPosition: 3, ReferenceAllele: 4, TumorSeqAllele2: 6},
		},
		{
			name:   "lower case and bare",
			header: "chrom\tstart\tend\tref\talt",
			want:   ColumnIndices{Chromosome: 0, StartPosition: 1, EndPosition: 2, ReferenceAllele: 3, TumorSeqAllele2: 4},
		},
		{
			name:   "a VCF-ish header",
			header: "#CHROM\tPOS\tID\tREF\tALT",
			want:   ColumnIndices{Chromosome: 0, StartPosition: 1, EndPosition: -1, ReferenceAllele: 3, TumorSeqAllele2: 4},
		},
		{
			name:   "spaces and mixed case",
			header: "Chr\tStart Position\tEnd Position\tReference\tVariant Allele",
			want:   ColumnIndices{Chromosome: 0, StartPosition: 1, EndPosition: 2, ReferenceAllele: 3, TumorSeqAllele2: 4},
		},
		{
			name:   "comma separated",
			header: "chromosome,position,reference_allele,alternate_allele",
			want:   ColumnIndices{Chromosome: 0, StartPosition: 1, EndPosition: -1, ReferenceAllele: 2, TumorSeqAllele2: 3},
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			p := &Parser{delimiter: sniffDelimiter(tc.header)}
			if err := p.parseColumnIndices(tc.header); err != nil {
				t.Fatalf("parseColumnIndices: %v", err)
			}
			got := p.columns
			if got.Chromosome != tc.want.Chromosome ||
				got.StartPosition != tc.want.StartPosition ||
				got.EndPosition != tc.want.EndPosition ||
				got.ReferenceAllele != tc.want.ReferenceAllele ||
				got.TumorSeqAllele2 != tc.want.TumorSeqAllele2 {
				t.Errorf("columns = chrom %d start %d end %d ref %d alt %d, want chrom %d start %d end %d ref %d alt %d",
					got.Chromosome, got.StartPosition, got.EndPosition, got.ReferenceAllele, got.TumorSeqAllele2,
					tc.want.Chromosome, tc.want.StartPosition, tc.want.EndPosition, tc.want.ReferenceAllele, tc.want.TumorSeqAllele2)
			}
		})
	}
}

// A MAF's own names win over an alias that happens to sit further left, so a
// real MAF is read exactly as it was before aliases existed.
func TestMAFNamesWinOverAliases(t *testing.T) {
	header := "ref\talt\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2"
	p := &Parser{delimiter: '\t'}
	if err := p.parseColumnIndices(header); err != nil {
		t.Fatalf("parseColumnIndices: %v", err)
	}
	if p.columns.ReferenceAllele != 4 {
		t.Errorf("ReferenceAllele = %d, want 4 (Reference_Allele, not the ref column at 0)", p.columns.ReferenceAllele)
	}
	if p.columns.TumorSeqAllele2 != 5 {
		t.Errorf("TumorSeqAllele2 = %d, want 5 (Tumor_Seq_Allele2, not the alt column at 1)", p.columns.TumorSeqAllele2)
	}
}

// A file that names nothing is read by the shape of its rows, and the first
// row is data rather than a header.
func TestHeaderlessFileIsReadPositionally(t *testing.T) {
	for _, tc := range []struct {
		name    string
		content string
		rows    int
		first   string
	}{
		{
			name:    "five columns",
			content: "7\t140453136\t140453136\tA\tT\n12\t25398284\t25398284\tC\tT\n",
			rows:    2, first: "7",
		},
		{
			name:    "four columns",
			content: "7\t140453136\tA\tT\n",
			rows:    1, first: "7",
		},
		{
			name:    "a deletion written with a dash",
			content: "17\t7577120\t7577121\tCA\t-\n",
			rows:    1, first: "17",
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			path := filepath.Join(t.TempDir(), "in.tsv")
			if err := os.WriteFile(path, []byte(tc.content), 0o600); err != nil {
				t.Fatal(err)
			}
			p, err := NewParser(path)
			if err != nil {
				t.Fatalf("NewParser: %v", err)
			}
			defer p.Close()

			var got []string
			for {
				v, err := p.Next()
				if err != nil {
					t.Fatalf("Next: %v", err)
				}
				if v == nil {
					break
				}
				got = append(got, v.Chrom)
			}
			if len(got) != tc.rows {
				t.Fatalf("read %d rows, want %d", len(got), tc.rows)
			}
			if got[0] != tc.first {
				t.Errorf("first row chromosome = %q, want %q", got[0], tc.first)
			}
		})
	}
}

// A header that names none of the five is an error that says what was looked
// for, rather than naming one MAF column the user may never have heard of.
func TestAFileThatSaysNothingIsRejected(t *testing.T) {
	path := filepath.Join(t.TempDir(), "in.tsv")
	if err := os.WriteFile(path, []byte("gene\teffect\tscore\nTP53\tbad\t1\n"), 0o600); err != nil {
		t.Fatal(err)
	}
	if _, err := NewParser(path); err == nil {
		t.Fatal("NewParser accepted a file with no location columns")
	}
}
