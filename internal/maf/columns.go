package maf

import (
	"strconv"
	"strings"
)

// A file of variants does not have to be a MAF to say where its variants are.
// Callers hand us whatever their pipeline produced -- a MAF, a BED-ish TSV, a
// spreadsheet exported as CSV, the output of a caller nobody documents -- and
// all of them name the same five things somewhere in the header. These are the
// spellings seen in the wild, matched after folding case and dropping the
// punctuation people disagree about, so Start_Position, "start position",
// startPos and START all land on the same column.
//
// The canonical MAF names are tried first and on their own, so a real MAF is
// read exactly as it was before this existed: no alias can displace a column
// the MAF specification already names.
var (
	chromosomeAliases = []string{"chromosome", "chrom", "chr", "contig", "seqname", "seqnames", "refname"}
	startAliases      = []string{"startposition", "start", "pos", "position", "begin", "startpos", "beginposition"}
	endAliases        = []string{"endposition", "end", "stop", "endpos", "stopposition"}
	refAliases        = []string{"referenceallele", "ref", "reference", "refallele", "referencebase", "referencebases", "allele1"}
	altAliases        = []string{"tumorseqallele2", "alt", "variantallele", "altallele", "alternate", "alternateallele", "alternatebase", "alternatebases", "observedallele", "mutantallele", "allele2"}
)

// normalizeColumnName folds a header cell to the form the alias tables are
// written in: lower case, with spaces, underscores, dots, dashes and a
// leading "#" removed. VCF's "#CHROM" and a MAF's "Start_Position" both
// survive this intact enough to match.
func normalizeColumnName(s string) string {
	s = strings.TrimPrefix(strings.TrimSpace(s), "#")
	var b strings.Builder
	b.Grow(len(s))
	for i := 0; i < len(s); i++ {
		c := s[i]
		switch c {
		case ' ', '_', '.', '-', '\t':
			continue
		}
		if c >= 'A' && c <= 'Z' {
			c = c - 'A' + 'a'
		}
		b.WriteByte(c)
	}
	return b.String()
}

// findColumn returns the index of the first header cell matching any alias,
// in alias order, so that the preferred spelling wins over a later one even
// when it appears further right. Returns -1 for no match.
func findColumn(header []string, aliases []string) int {
	normalized := make([]string, len(header))
	for i, h := range header {
		normalized[i] = normalizeColumnName(h)
	}
	for _, alias := range aliases {
		for i, h := range normalized {
			if h == alias {
				return i
			}
		}
	}
	return -1
}

// sniffDelimiter picks the separator a header line uses. A tab wins wherever
// there is one, because a MAF cell may legitimately contain a comma -- a
// ClinVar disease name does -- while no cell contains a tab.
func sniffDelimiter(line string) rune {
	if strings.Contains(line, "\t") {
		return '\t'
	}
	if strings.Count(line, ",") >= 1 {
		return ','
	}
	return '\t'
}

// looksLikeHeader reports whether a line names its columns rather than
// holding data. A header has no cell that is a bare number where a position
// would be, and names at least a chromosome and a start.
//
// Getting this wrong in the cautious direction costs a user one row; getting
// it wrong the other way silently annotates a header as a variant, so the
// test is for recognisable names rather than against numbers alone.
func looksLikeHeader(fields []string) bool {
	return findColumn(fields, chromosomeAliases) >= 0 &&
		findColumn(fields, startAliases) >= 0
}

// looksLikePositionalRow reports whether a line is a headerless row of
// chromosome, start, end, reference and variant -- or chromosome, position,
// reference and variant, which is the four-column form.
//
// The shape is checked, not guessed at: the position columns must parse as
// numbers and the allele columns must spell bases, a dash, or nothing.
func looksLikePositionalRow(fields []string) (c positionalColumns, ok bool) {
	numeric := func(i int) bool {
		if i >= len(fields) {
			return false
		}
		_, err := strconv.ParseInt(strings.TrimSpace(fields[i]), 10, 64)
		return err == nil
	}
	alleleish := func(i int) bool {
		if i >= len(fields) {
			return false
		}
		s := strings.TrimSpace(fields[i])
		if s == "" || s == "-" {
			return true
		}
		for j := 0; j < len(s); j++ {
			switch s[j] {
			case 'A', 'C', 'G', 'T', 'N', 'a', 'c', 'g', 't', 'n':
			default:
				return false
			}
		}
		return true
	}
	switch {
	case len(fields) >= 5 && numeric(1) && numeric(2) && alleleish(3) && alleleish(4):
		return positionalColumns{Chromosome: 0, Start: 1, End: 2, Ref: 3, Alt: 4}, true
	case len(fields) >= 4 && numeric(1) && alleleish(2) && alleleish(3):
		return positionalColumns{Chromosome: 0, Start: 1, End: -1, Ref: 2, Alt: 3}, true
	}
	return positionalColumns{}, false
}

// positionalColumns is where the five things sit in a file that never named
// them.
type positionalColumns struct {
	Chromosome int
	Start      int
	End        int
	Ref        int
	Alt        int
}
