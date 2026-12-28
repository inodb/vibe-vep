// Package signalmutation indexes the SIGNAL mutation catalogue that
// genome-nexus serves from its signal.mutation collection.
//
// This is a different file from the SIGNAL frequencies the annotation path
// reads. The frequencies table answers "how often is this variant seen"; this
// one carries the per-tumour-type counts, the germline pathogenicity call,
// the penetrance and the population statistics, which is what /signal/mutation
// and fields=signal report and what a frequency alone cannot supply.
//
// Source: genome-nexus-importer, data/signal/export/mutations.json.gz.
package signalmutation

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"compress/zlib"
	"database/sql"
	"encoding/json"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	_ "modernc.org/sqlite"
)

// schemaVersion rises when the stored shape changes, so an index built by an
// older binary is rejected rather than half-read.
const schemaVersion = "3"

// locationKey is how a mutation is found by where it sits. The export spells a
// missing allele as null and a MAF spells it "-", so both arrive here as "-"
// and a query written either way finds the same row.
func locationKey(chrom string, start, end int64, ref, alt string) string {
	return fmt.Sprintf("%s|%d|%d|%s|%s", chrom, start, end, allele(ref), allele(alt))
}

func allele(s string) string {
	if s == "" {
		return "-"
	}
	return strings.ToUpper(s)
}

// encode writes one record for storage, deflated.
//
// The three counts arrays repeat the same sixty tumour-type names and the
// same per-type totals in every germline record, which is most of the file:
// stored as they are the index is a gigabyte, and deflating each record
// brings it under a tenth of that at the cost of one inflate per record
// read. Disk is the scarcer resource here, and a response is at most a few
// thousand records.
func encode(m mutation) ([]byte, error) {
	raw, err := json.Marshal(m)
	if err != nil {
		return nil, err
	}
	var buf bytes.Buffer
	zw, err := zlib.NewWriterLevel(&buf, zlib.BestCompression)
	if err != nil {
		return nil, err
	}
	if _, err := zw.Write(raw); err != nil {
		return nil, err
	}
	if err := zw.Close(); err != nil {
		return nil, err
	}
	return buf.Bytes(), nil
}

// decode reads one back.
func decode(blob []byte) (json.RawMessage, error) {
	zr, err := zlib.NewReader(bytes.NewReader(blob))
	if err != nil {
		return nil, err
	}
	defer zr.Close()
	out, err := io.ReadAll(zr)
	if err != nil {
		return nil, err
	}
	return json.RawMessage(out), nil
}

// Build reads the export and writes the index.
func Build(mutationsPath, dbPath string, logf func(string, ...any)) error {
	f, err := os.Open(mutationsPath)
	if err != nil {
		return fmt.Errorf("open signal mutations: %w", err)
	}
	defer f.Close()
	gz, err := gzip.NewReader(f)
	if err != nil {
		return fmt.Errorf("gunzip signal mutations: %w", err)
	}
	defer gz.Close()

	for _, suffix := range []string{"", "-wal", "-shm"} {
		os.Remove(dbPath + suffix)
	}
	db, err := sql.Open("sqlite", dbPath)
	if err != nil {
		return fmt.Errorf("create sqlite: %w", err)
	}
	defer db.Close()

	for _, pragma := range []string{
		"PRAGMA journal_mode = OFF",
		"PRAGMA synchronous = OFF",
		"PRAGMA temp_store = MEMORY",
		"PRAGMA cache_size = -64000",
		"PRAGMA page_size = 8192",
	} {
		if _, err := db.Exec(pragma); err != nil {
			return fmt.Errorf("set pragma %q: %w", pragma, err)
		}
	}
	if _, err := db.Exec(`
		CREATE TABLE mutation (
			rowid_key INTEGER PRIMARY KEY,
			symbol    TEXT,
			location  TEXT,
			doc       BLOB
		);
		CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT) WITHOUT ROWID;
	`); err != nil {
		return fmt.Errorf("create schema: %w", err)
	}

	tx, err := db.Begin()
	if err != nil {
		return err
	}
	insert, err := tx.Prepare(`INSERT INTO mutation (symbol, location, doc) VALUES (?, ?, ?)`)
	if err != nil {
		return err
	}

	// The export is a stream of JSON objects run together rather than one per
	// line: the counts arrays are long enough that the writer wrapped them, so
	// splitting on newlines cuts a record in half.
	dec := json.NewDecoder(bufio.NewReaderSize(gz, 1<<20))
	dec.UseNumber()

	var n, located int
	for {
		var raw map[string]any
		if err := dec.Decode(&raw); err == io.EOF {
			break
		} else if err != nil {
			insert.Close()
			tx.Rollback()
			return fmt.Errorf("decode signal mutation: %w", err)
		}

		rec := project(raw)
		doc, err := encode(rec)
		if err != nil {
			insert.Close()
			tx.Rollback()
			return err
		}

		loc := ""
		if rec.Chromosome != "" && rec.StartPosition != nil && *rec.StartPosition >= 0 {
			end := *rec.StartPosition
			if rec.EndPosition != nil {
				end = *rec.EndPosition
			}
			loc = locationKey(rec.Chromosome, *rec.StartPosition, end, rec.ReferenceAllele, rec.VariantAllele)
			located++
		}
		if _, err := insert.Exec(rec.HugoGeneSymbol, loc, doc); err != nil {
			insert.Close()
			tx.Rollback()
			return err
		}
		n++
		if logf != nil && n%25000 == 0 {
			logf("signal mutations: %d", n)
		}
	}
	insert.Close()

	for key, value := range map[string]string{
		"schema_version": schemaVersion,
		"mutations":      strconv.Itoa(n),
		"located":        strconv.Itoa(located),
	} {
		if _, err := tx.Exec(`INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)`, key, value); err != nil {
			return err
		}
	}
	if err := tx.Commit(); err != nil {
		return err
	}
	if _, err := db.Exec(`
		CREATE INDEX idx_mutation_symbol ON mutation(symbol);
		CREATE INDEX idx_mutation_location ON mutation(location) WHERE location <> '';
	`); err != nil {
		return fmt.Errorf("create indexes: %w", err)
	}
	if logf != nil {
		logf("signal mutations: %d rows (%d with a location)", n, located)
	}
	return nil
}
