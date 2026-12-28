package server

import (
	"bufio"
	"fmt"
	"os"
	"strconv"
	"strings"
)

// Divergence is one sanctioned departure from the deployed genome-nexus.
//
// The parity harness counts these apart from the differences nobody has
// explained yet, because a headline that mixes the two hides the number that
// should be going down. See testdata/divergences.tsv for the register itself
// and for what it costs to add a row.
type Divergence struct {
	ID       string
	Field    string
	OracleOp string
	OursOp   string
	Expected int
	Issue    string
	Reason   string
}

// Divergences is the register, in file order.
type Divergences []Divergence

// LoadDivergences reads the register. A missing file is not an error: it means
// nothing has been sanctioned, which is the right starting point.
func LoadDivergences(path string) (Divergences, error) {
	f, err := os.Open(path)
	if os.IsNotExist(err) {
		return nil, nil
	}
	if err != nil {
		return nil, fmt.Errorf("open divergence register: %w", err)
	}
	defer f.Close()

	var out Divergences
	scanner := bufio.NewScanner(f)
	for line := 1; scanner.Scan(); line++ {
		text := strings.TrimSpace(scanner.Text())
		if text == "" || strings.HasPrefix(text, "#") {
			continue
		}
		c := strings.Split(text, "\t")
		if len(c) < 7 {
			return nil, fmt.Errorf("divergence register line %d: want 7 columns, got %d", line, len(c))
		}
		expected, err := strconv.Atoi(strings.TrimSpace(c[4]))
		if err != nil {
			return nil, fmt.Errorf("divergence register line %d: expected count: %w", line, err)
		}
		out = append(out, Divergence{
			ID: c[0], Field: c[1], OracleOp: c[2], OursOp: c[3],
			Expected: expected, Issue: c[5], Reason: c[6],
		})
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("read divergence register: %w", err)
	}
	return out, nil
}

// Match reports the sanctioned divergence a differing field belongs to, if
// any. The field path is matched by suffix so that one row covers both the
// per-transcript field and the annotation summary's copy of it.
func (d Divergences) Match(field, oracle, ours string) (Divergence, bool) {
	oracleOp, oursOp := hgvsOperator(oracle), hgvsOperator(ours)
	for _, entry := range d {
		if !strings.HasSuffix(strings.TrimSuffix(field, " (extra in ours)"), entry.Field) {
			continue
		}
		if entry.OracleOp == oracleOp && entry.OursOp == oursOp {
			return entry, true
		}
	}
	return Divergence{}, false
}

// hgvsOperator names the edit an HGVS description applies, or "sub" where it
// applies none. delins is tested before del and ins, which are its prefixes.
func hgvsOperator(name string) string {
	for _, op := range []string{"delins", "del", "dup", "ins", "inv"} {
		if strings.Contains(name, op) {
			return op
		}
	}
	return "sub"
}
