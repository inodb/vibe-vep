package cache

import (
	"strings"
	"testing"
)

// Transcripts reach the cache in genomic order whatever order the GTF lists
// them in, and whatever order the parser's map happens to iterate in. That
// order decides the order of all_effects and the tie-break between equally
// ranked transcripts, so leaving it to Go's map randomisation made two
// installs built from the same GTF disagree.
func TestTranscriptsAreLoadedInGenomicOrder(t *testing.T) {
	// Listed back to front on purpose.
	const gtf = `##description: out of order on purpose
chr7	HAVANA	transcript	300	400	.	+	.	gene_id "G3"; transcript_id "ENSTC"; gene_name "C"; transcript_type "protein_coding";
chr7	HAVANA	exon	300	400	.	+	.	gene_id "G3"; transcript_id "ENSTC"; gene_name "C"; exon_number "1";
chr7	HAVANA	transcript	100	500	.	+	.	gene_id "G2"; transcript_id "ENSTB"; gene_name "B"; transcript_type "protein_coding";
chr7	HAVANA	exon	100	500	.	+	.	gene_id "G2"; transcript_id "ENSTB"; gene_name "B"; exon_number "1";
chr7	HAVANA	transcript	100	200	.	+	.	gene_id "G1"; transcript_id "ENSTA"; gene_name "A"; transcript_type "protein_coding";
chr7	HAVANA	exon	100	200	.	+	.	gene_id "G1"; transcript_id "ENSTA"; gene_name "A"; exon_number "1";
chr7	HAVANA	transcript	100	200	.	+	.	gene_id "G0"; transcript_id "ENSTAA"; gene_name "AA"; transcript_type "protein_coding";
chr7	HAVANA	exon	100	200	.	+	.	gene_id "G0"; transcript_id "ENSTAA"; gene_name "AA"; exon_number "1";
`

	// Repeated, because a map's iteration order varies from one range to the
	// next within a single process: one pass could agree by luck.
	want := []string{"ENSTA", "ENSTAA", "ENSTB", "ENSTC"}
	for attempt := 0; attempt < 20; attempt++ {
		c := New()
		loader := &GTFLoader{}
		transcripts, err := loader.parseGTF(strings.NewReader(gtf), "")
		if err != nil {
			t.Fatal(err)
		}
		if len(transcripts) != len(want) {
			t.Fatalf("parsed %d transcripts, want %d", len(transcripts), len(want))
		}
		addInGenomicOrder(c, transcripts)

		got := make([]string, 0, len(want))
		for _, tr := range c.FindTranscriptsByChrom("7") {
			got = append(got, tr.ID)
		}
		if strings.Join(got, ",") != strings.Join(want, ",") {
			t.Fatalf("attempt %d: order = %v, want %v", attempt, got, want)
		}
	}
}
