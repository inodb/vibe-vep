package ensemblgenes

import (
	"path/filepath"
	"testing"
)

// The three core tables reduce to the gene table, and reading it back gives
// what the release records.
func TestReduceAndLoad(t *testing.T) {
	out := filepath.Join(t.TempDir(), "ensembl_gene_xref.txt")
	n, err := Reduce(
		filepath.Join("testdata", "gene.txt.gz"),
		filepath.Join("testdata", "xref.txt.gz"),
		filepath.Join("testdata", "external_db.txt.gz"),
		out,
	)
	if err != nil {
		t.Fatalf("Reduce: %v", err)
	}
	if n != 4 {
		t.Fatalf("wrote %d genes, want 4", n)
	}

	store, err := Load(out)
	if err != nil {
		t.Fatalf("Load: %v", err)
	}
	if store.Len() != 4 {
		t.Fatalf("read %d genes, want 4", store.Len())
	}

	for _, tc := range []struct {
		name   string
		geneID string
		symbol string
		hgnc   string
		known  bool
	}{
		{
			// The symbol and the HGNC identifier both come from the gene's
			// display cross-reference.
			name: "a gene with an HGNC cross-reference", geneID: "ENSG00000255920",
			symbol: "CCND2-AS2", hgnc: "49399", known: true,
		},
		{
			// A version suffix is not part of the identifier.
			name: "the same gene with its version", geneID: "ENSG00000255920.1",
			symbol: "CCND2-AS2", hgnc: "49399", known: true,
		},
		{
			// Displayed under a cross-reference from another database: the
			// symbol stands and the HGNC identifier is empty, which is
			// exactly what VEP reports.
			name: "a gene HGNC does not have", geneID: "ENSG00000202434",
			symbol: "SNORA4", hgnc: "", known: true,
		},
		{
			name: "a gene with no display cross-reference at all", geneID: "ENSG00000999999",
			symbol: "", hgnc: "", known: true,
		},
		{
			name: "a gene the release does not have", geneID: "ENSG00000000001",
			symbol: "", hgnc: "", known: false,
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			gene, known := store.Lookup(tc.geneID)
			if known != tc.known {
				t.Fatalf("known = %v, want %v", known, tc.known)
			}
			if gene.Symbol != tc.symbol || gene.HGNCID != tc.hgnc {
				t.Errorf("gene = %+v, want symbol %q hgnc %q", gene, tc.symbol, tc.hgnc)
			}
		})
	}
}

// A store that was never loaded answers "not known" rather than panicking,
// so a deployment without the table keeps the HGNC route.
func TestNilStoreIsEmpty(t *testing.T) {
	var store *Store
	if gene, known := store.Lookup("ENSG00000255920"); known || gene.Symbol != "" {
		t.Errorf("Lookup on a nil store = %+v, %v", gene, known)
	}
	if store.Len() != 0 {
		t.Errorf("Len on a nil store = %d", store.Len())
	}
}
