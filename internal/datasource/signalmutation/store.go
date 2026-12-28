package signalmutation

import (
	"database/sql"
	"encoding/json"
	"fmt"
	"os"
)

// Store answers the /signal endpoints from the built index. Records come back
// already encoded, so a handler writes one straight out rather than decoding
// and re-encoding a counts array of 60-odd tumour types per mutation.
type Store struct {
	db *sql.DB
}

// Open attaches to an index built by Build. It reports a missing file rather
// than failing, so an install without this source still serves everything
// else -- the SIGNAL catalogue is optional, as it is in genome-nexus.
func Open(dbPath string) (*Store, error) {
	if _, err := os.Stat(dbPath); err != nil {
		return nil, err
	}
	db, err := sql.Open("sqlite", dbPath+"?_pragma=mmap_size%3D268435456&mode=ro")
	if err != nil {
		return nil, fmt.Errorf("open signal mutation index: %w", err)
	}
	var version string
	if err := db.QueryRow(`SELECT value FROM meta WHERE key = 'schema_version'`).Scan(&version); err != nil {
		db.Close()
		return nil, fmt.Errorf("read signal mutation index metadata: %w", err)
	}
	if version != schemaVersion {
		db.Close()
		return nil, fmt.Errorf("signal mutation index is schema %s, this binary reads %s", version, schemaVersion)
	}
	return &Store{db: db}, nil
}

// Close releases the index.
func (s *Store) Close() error {
	if s == nil || s.db == nil {
		return nil
	}
	return s.db.Close()
}

// Count reports how many mutations the index holds.
func (s *Store) Count() int {
	if s == nil {
		return 0
	}
	var n int
	if err := s.db.QueryRow(`SELECT value FROM meta WHERE key = 'mutations'`).Scan(&n); err != nil {
		return 0
	}
	return n
}

// query returns the documents a statement selects, in insertion order, which
// is the order the export lists them and therefore the order genome-nexus
// answers in.
func (s *Store) query(sqlText string, args ...any) []json.RawMessage {
	if s == nil || s.db == nil {
		return nil
	}
	rows, err := s.db.Query(sqlText, args...)
	if err != nil {
		return nil
	}
	defer rows.Close()

	out := []json.RawMessage{}
	for rows.Next() {
		var blob []byte
		if err := rows.Scan(&blob); err != nil {
			return out
		}
		doc, err := decode(blob)
		if err != nil {
			return out
		}
		out = append(out, doc)
	}
	return out
}

// ByHugoSymbol returns every mutation recorded for a gene.
func (s *Store) ByHugoSymbol(symbol string) []json.RawMessage {
	if symbol == "" {
		return []json.RawMessage{}
	}
	return s.query(`SELECT doc FROM mutation WHERE symbol = ? ORDER BY rowid_key`, symbol)
}

// ByLocation returns the mutations at one place, which is at most one per
// mutation status: SIGNAL records a variant separately as somatic and as
// germline, and genome-nexus returns both.
func (s *Store) ByLocation(chrom string, start, end int64, ref, alt string) []json.RawMessage {
	if chrom == "" {
		return []json.RawMessage{}
	}
	return s.query(`SELECT doc FROM mutation WHERE location = ? ORDER BY rowid_key`,
		locationKey(chrom, start, end, ref, alt))
}
