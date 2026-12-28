package annotate

import (
	"reflect"
	"strings"
	"testing"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/vcf"
)

// Two coding exons with an intron of the given length between them, so a
// deletion can take coding bases from both and intron bases in the middle.
// The intron's own length decides whether the coding span and the genomic
// span can be in frame together, which is the whole point here.
func splicedSpanTranscript(intron int64) *cache.Transcript {
	codons := []string{"ATG"}
	for i := 2; i <= 19; i++ {
		codons = append(codons, "GCT")
	}
	codons = append(codons, "TAA")
	secondStart := 1030 + intron
	return &cache.Transcript{
		ID:       "ENST_SPLICESPAN",
		Chrom:    "3",
		Strand:   1,
		Biotype:  "protein_coding",
		Start:    1000,
		End:      secondStart + 29,
		CDSStart: 1000,
		CDSEnd:   secondStart + 29,
		Exons: []cache.Exon{
			{Number: 1, Start: 1000, End: 1029, CDSStart: 1000, CDSEnd: 1029, Frame: 0},
			{Number: 2, Start: secondStart, End: secondStart + 29,
				CDSStart: secondStart, CDSEnd: secondStart + 29, Frame: 0},
		},
		CDSSequence: strings.Join(codons, ""),
	}
}

func deletionOf(start, end int64) *vcf.Variant {
	return &vcf.Variant{Chrom: "3", Pos: start,
		Ref: strings.Repeat("A", int(end-start+1)), Alt: ""}
}

// Whether a deletion across a splice site is in frame is asked of the bases it
// takes off the genome, not of the coding ones, because those are the bases
// VEP reads its codons from. A deletion whose coding span is in frame but
// whose genomic span is not is protein_altering_variant -- not
// inframe_deletion, and not frameshift_variant either, since what follows the
// deletion still reads in frame.
func TestSpliceSpanInFrameIsAskedOfTheGenomicBases(t *testing.T) {
	for _, tc := range []struct {
		name   string
		intron int64
		start  int64
		end    int64
		want   []string
	}{
		{
			// 6 coding bases, 76 genomic, and the ends fall mid-codon: in
			// frame spliced, not on the genome, and nothing short-circuits.
			name: "coding span in frame, genomic span not", intron: 70,
			start: 1028, end: 1103,
			want: []string{ConsequenceProteinAltering},
		},
		{
			// The same genomic span off frame, but the deletion falls on
			// codon boundaries. Nothing survives of either end codon, so
			// VEP's prefix match answers yes before frame is ever asked.
			name: "codon aligned, genomic span off frame", intron: 70,
			start: 1027, end: 1102,
			want: []string{ConsequenceInframeDeletion},
		},
		{
			// 5 coding bases: off frame either way, and a plain frameshift.
			name: "coding span off frame", intron: 70,
			start: 1028, end: 1102,
			want: []string{ConsequenceFrameshiftVariant},
		},
		{
			// An intron of 72 bases keeps the two spans in step: 6 coding
			// bases and 78 genomic ones are both in frame.
			name: "both spans in frame", intron: 72,
			start: 1027, end: 1104,
			want: []string{ConsequenceInframeDeletion},
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			tr := splicedSpanTranscript(tc.intron)
			tr.BuildCDSIndex()
			got := spliceSpanProteinTerms(deletionOf(tc.start, tc.end), tr)
			if !reflect.DeepEqual(got, tc.want) {
				t.Errorf("spliceSpanProteinTerms = %v, want %v", got, tc.want)
			}
		})
	}
}
