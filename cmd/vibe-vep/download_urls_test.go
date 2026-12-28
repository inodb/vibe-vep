package main

import "testing"

// TestGRCh37ReadsPredictionsFromTheFrozenTree pins the two things that were
// wrong about this URL: GRCh37's variation dumps live under grch37/, not
// beside GRCh38's, and the release to read is the current one rather than the
// 2014 release GENCODE v19 shipped with.
func TestGRCh37ReadsPredictionsFromTheFrozenTree(t *testing.T) {
	got := getEnsemblVariationBaseURL("GRCh37")
	want := "https://ftp.ensembl.org/pub/grch37/release-115/mysql/homo_sapiens_variation_115_37"
	if got != want {
		t.Errorf("GRCh37 variation base\n got %s\nwant %s", got, want)
	}
	if g := getEnsemblVariationBaseURL("GRCh38"); g == want {
		t.Errorf("GRCh38 must not read the GRCh37 tree, got %s", g)
	}
}
