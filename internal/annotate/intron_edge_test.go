package annotate

import "testing"

// An intron has an exon on both sides. A position past the last exon is off
// the end of the transcript, and counting an offset into the intron that is
// not there spells a c. name VEP never writes.
func TestIntronicPositionNeedsAnExonOnBothSides(t *testing.T) {
	tr := insertionBoundaryTranscript()
	tr.BuildCDSIndex()

	for _, tc := range []struct {
		name string
		pos  int64
		want string
	}{
		{name: "in the intron", pos: 1050, want: "15+36"},
		{name: "past the last exon", pos: 1120, want: ""},
		{name: "before the first exon", pos: 990, want: ""},
	} {
		t.Run(tc.name, func(t *testing.T) {
			if got := intronicHGVScPos(tc.pos, tr); got != tc.want {
				t.Errorf("intronicHGVScPos(%d) = %q, want %q", tc.pos, got, tc.want)
			}
		})
	}
}

// A name is only as good as its positions: where one could not be written the
// whole name goes, rather than being served with a gap in it.
func TestPositionsAreComplete(t *testing.T) {
	for _, tc := range []struct {
		name string
		want bool
	}{
		{name: "c.76dup", want: true},
		{name: "c.76_77insC", want: true},
		{name: "c.-29+2T>C", want: true},
		{name: "c.*8+2_*8+3del", want: true},
		{name: "n.458_475+1del", want: true},
		{name: "c.2540_2541inv", want: true},
		{name: "c.187_188delinsTA", want: true},
		{name: "n.458_del", want: false},
		{name: "n._475del", want: false},
		{name: "c.del", want: false},
		{name: "c.", want: false},
		{name: "76dup", want: false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			if got := positionsAreComplete(tc.name); got != tc.want {
				t.Errorf("positionsAreComplete(%q) = %v, want %v", tc.name, got, tc.want)
			}
		})
	}
}
