// Package ensemblgenes reads the gene table an Ensembl release carries: the
// symbol and HGNC identifier each gene is recorded under.
//
// VEP reports those two on every transcript consequence, and it takes them
// from the release its cache was built from -- not from HGNC directly. The
// two drift apart: HGNC renamed ENSG00000255920 from CCND2-AS2 to CCND2-AS1
// after Ensembl 111 was cut, so a service reading current HGNC data reports
// a symbol VEP does not, on every variant that touches the gene. Reading the
// release's own table instead removes the drift.
package ensemblgenes

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"os"
	"strings"
)

// Gene is what a release records for one gene.
type Gene struct {
	Symbol string
	HGNCID string // without the "HGNC:" prefix, as VEP reports it
}

// Store answers by Ensembl gene identifier.
type Store struct {
	genes map[string]Gene
}

// Len reports how many genes were read.
func (s *Store) Len() int {
	if s == nil {
		return 0
	}
	return len(s.genes)
}

// Lookup returns what the release records for a gene. The second result
// distinguishes a gene the release does not have from one it has without an
// HGNC identifier -- VEP reports nothing for the second, and reporting
// something there is as wrong as reporting nothing for the first.
//
// A version suffix is ignored, so both ENSG00000255920 and
// ENSG00000255920.1 find the gene.
func (s *Store) Lookup(geneID string) (Gene, bool) {
	if s == nil || geneID == "" {
		return Gene{}, false
	}
	if i := strings.IndexByte(geneID, '.'); i >= 0 {
		geneID = geneID[:i]
	}
	g, ok := s.genes[geneID]
	return g, ok
}

// Load reads the reduced table Reduce writes.
func Load(path string) (*Store, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, fmt.Errorf("open gene table: %w", err)
	}
	defer f.Close()

	genes := make(map[string]Gene, 64000)
	scanner := bufio.NewScanner(f)
	scanner.Buffer(make([]byte, 0, 64*1024), 1024*1024)
	for line := 1; scanner.Scan(); line++ {
		text := scanner.Text()
		if text == "" || strings.HasPrefix(text, "#") {
			continue
		}
		c := strings.Split(text, "\t")
		if len(c) < 3 {
			return nil, fmt.Errorf("gene table line %d: want 3 columns, got %d", line, len(c))
		}
		genes[c[0]] = Gene{Symbol: c[1], HGNCID: c[2]}
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("read gene table: %w", err)
	}
	return &Store{genes: genes}, nil
}

// Reduce turns three of a release's core tables into the one small table the
// server reads: gene identifier, symbol, HGNC identifier.
//
// The join is the one Ensembl itself makes. gene.display_xref_id names the
// cross-reference a gene is displayed under, and its display_label is the
// symbol. The HGNC identifier is the accession of whichever of the gene's
// cross-references comes from the HGNC database, which external_db names.
//
// Of the three, only xref is large (30 MB packed, 2.8 million rows), and it
// is read as a stream and never unpacked.
func Reduce(genePath, xrefPath, externalDBPath, outPath string) (int, error) {
	hgncDBs, err := hgncDatabaseIDs(externalDBPath)
	if err != nil {
		return 0, err
	}
	if len(hgncDBs) == 0 {
		return 0, fmt.Errorf("no HGNC row in %s", externalDBPath)
	}

	// xref: xref_id, external_db_id, dbprimary_acc, display_label, ...
	labels := make(map[string]string, 3_000_000)
	accessions := make(map[string]string, 40_000)
	if err := eachRow(xrefPath, func(c []string) {
		if len(c) < 4 {
			return
		}
		labels[c[0]] = c[3]
		if hgncDBs[c[1]] {
			accessions[c[0]] = strings.TrimPrefix(c[2], "HGNC:")
		}
	}); err != nil {
		return 0, err
	}

	out, err := os.Create(outPath)
	if err != nil {
		return 0, fmt.Errorf("create gene table: %w", err)
	}
	defer out.Close()
	w := bufio.NewWriter(out)
	defer w.Flush()

	// gene: gene_id, biotype, analysis_id, seq_region_id, seq_region_start,
	// seq_region_end, seq_region_strand, display_xref_id, source,
	// description, is_current, canonical_transcript_id, stable_id, version
	written := 0
	if err := eachRow(genePath, func(c []string) {
		if len(c) < 13 {
			return
		}
		stable, display := c[12], c[7]
		if stable == "" || stable == `\N` {
			return
		}
		fmt.Fprintf(w, "%s\t%s\t%s\n", stable, labels[display], accessions[display])
		written++
	}); err != nil {
		return 0, err
	}
	return written, nil
}

// hgncDatabaseIDs finds which external database identifier means HGNC.
func hgncDatabaseIDs(path string) (map[string]bool, error) {
	ids := map[string]bool{}
	err := eachRow(path, func(c []string) {
		if len(c) > 1 && c[1] == "HGNC" {
			ids[c[0]] = true
		}
	})
	return ids, err
}

// eachRow reads a gzipped MySQL dump, tab separated, one row at a time.
func eachRow(path string, fn func([]string)) error {
	f, err := os.Open(path)
	if err != nil {
		return fmt.Errorf("open %s: %w", path, err)
	}
	defer f.Close()
	gz, err := gzip.NewReader(f)
	if err != nil {
		return fmt.Errorf("read %s: %w", path, err)
	}
	defer gz.Close()

	scanner := bufio.NewScanner(gz)
	scanner.Buffer(make([]byte, 0, 64*1024), 8*1024*1024)
	for scanner.Scan() {
		fn(strings.Split(scanner.Text(), "\t"))
	}
	if err := scanner.Err(); err != nil {
		return fmt.Errorf("read %s: %w", path, err)
	}
	return nil
}
