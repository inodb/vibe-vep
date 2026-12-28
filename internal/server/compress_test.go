package server

import (
	"bytes"
	"compress/gzip"
	"io"
	"net/http"
	"net/http/httptest"
	"strings"
	"testing"
)

func writeN(n int) http.Handler {
	return http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		w.Header().Set("Content-Type", "application/json")
		w.Write(bytes.Repeat([]byte("a"), n))
	})
}

func do(h http.Handler, acceptEncoding string) *http.Response {
	req := httptest.NewRequest("GET", "/x", nil)
	if acceptEncoding != "" {
		req.Header.Set("Accept-Encoding", acceptEncoding)
	}
	rec := httptest.NewRecorder()
	gzipMiddleware(h).ServeHTTP(rec, req)
	return rec.Result()
}

// A big response is what the bandwidth bill is made of, so that is the one
// that has to compress.
func TestABigResponseIsCompressed(t *testing.T) {
	resp := do(writeN(100*1024), "gzip")
	if got := resp.Header.Get("Content-Encoding"); got != "gzip" {
		t.Fatalf("Content-Encoding = %q, want gzip", got)
	}
	body, _ := io.ReadAll(resp.Body)
	if len(body) >= 100*1024 {
		t.Errorf("body is %d bytes, no smaller than the %d written", len(body), 100*1024)
	}
	zr, err := gzip.NewReader(bytes.NewReader(body))
	if err != nil {
		t.Fatalf("body is not gzip: %v", err)
	}
	out, err := io.ReadAll(zr)
	if err != nil {
		t.Fatalf("inflate: %v", err)
	}
	if len(out) != 100*1024 || bytes.Contains(out, []byte("b")) {
		t.Errorf("inflated to %d bytes, want the original %d", len(out), 100*1024)
	}
}

// Compressing a two-hundred-byte answer costs a header and some CPU to save
// almost nothing, and most annotation responses are small.
func TestASmallResponseIsLeftAlone(t *testing.T) {
	resp := do(writeN(200), "gzip")
	if got := resp.Header.Get("Content-Encoding"); got != "" {
		t.Errorf("Content-Encoding = %q, want none", got)
	}
	body, _ := io.ReadAll(resp.Body)
	if len(body) != 200 {
		t.Errorf("got %d bytes, want the 200 written", len(body))
	}
}

// A client that did not ask for gzip must never be sent it, however big the
// answer -- that is a broken response, not a slow one.
func TestAClientThatDidNotAskGetsPlainBytes(t *testing.T) {
	for _, accept := range []string{"", "deflate", "br", "gzip;q=0"} {
		resp := do(writeN(100*1024), accept)
		if got := resp.Header.Get("Content-Encoding"); got != "" {
			t.Errorf("Accept-Encoding %q: got Content-Encoding %q, want none", accept, got)
		}
		body, _ := io.ReadAll(resp.Body)
		if len(body) != 100*1024 {
			t.Errorf("Accept-Encoding %q: got %d bytes, want 102400", accept, len(body))
		}
	}
}

// "x-gzip-ish" contains "gzip" but is not it. Searching the raw header rather
// than reading the token list is the usual way this goes wrong.
func TestAnEncodingThatMerelyContainsGzipDoesNotCount(t *testing.T) {
	if acceptsGzip(&http.Request{Header: http.Header{"Accept-Encoding": []string{"x-gzip-ish"}}}) {
		t.Error("x-gzip-ish should not be read as gzip")
	}
	if !acceptsGzip(&http.Request{Header: http.Header{"Accept-Encoding": []string{"deflate, gzip;q=1.0"}}}) {
		t.Error("gzip in a token list should count")
	}
}

// A shared cache that does not know the body varies by Accept-Encoding will
// hand a gzipped response to a client that cannot read one.
func TestACompressedResponseVariesOnAcceptEncoding(t *testing.T) {
	resp := do(writeN(100*1024), "gzip")
	if !strings.Contains(resp.Header.Get("Vary"), "Accept-Encoding") {
		t.Errorf("Vary = %q, want it to include Accept-Encoding", resp.Header.Get("Vary"))
	}
}

// The held bytes are the uncompressed count, so leaving Content-Length set
// describes the body wrongly and the client waits for bytes never sent.
func TestContentLengthIsNotLeftDescribingTheUncompressedBody(t *testing.T) {
	h := http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		w.Header().Set("Content-Length", "102400")
		w.Write(bytes.Repeat([]byte("a"), 100*1024))
	})
	resp := do(h, "gzip")
	if got := resp.Header.Get("Content-Length"); got == "102400" {
		t.Errorf("Content-Length still says %q, the uncompressed size", got)
	}
}

// An error status must survive compression; a 404 that arrives as 200 with a
// gzipped error body is worse than no compression at all.
func TestTheStatusCodeSurvives(t *testing.T) {
	h := http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		w.WriteHeader(http.StatusNotFound)
		w.Write(bytes.Repeat([]byte("a"), 100*1024))
	})
	resp := do(h, "gzip")
	if resp.StatusCode != http.StatusNotFound {
		t.Errorf("status = %d, want 404", resp.StatusCode)
	}
}

// A handler that writes nothing must still produce a valid empty response
// rather than a truncated gzip stream.
func TestAnEmptyResponseIsStillValid(t *testing.T) {
	h := http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {})
	resp := do(h, "gzip")
	if resp.StatusCode != http.StatusOK {
		t.Errorf("status = %d, want 200", resp.StatusCode)
	}
	body, _ := io.ReadAll(resp.Body)
	if len(body) != 0 {
		t.Errorf("got %d bytes, want none", len(body))
	}
}
