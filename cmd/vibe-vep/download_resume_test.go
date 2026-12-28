package main

import (
	"errors"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
)

// A connection that drops part way through is the normal failure for the
// large sources, so the bytes already on disk have to survive it.
func TestADroppedDownloadResumesWhereItStopped(t *testing.T) {
	const body = "0123456789abcdefghijABCDEFGHIJ"

	var served int
	srv := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		served++
		from := 0
		if h := r.Header.Get("Range"); h != "" {
			n, err := strconv.Atoi(strings.TrimSuffix(strings.TrimPrefix(h, "bytes="), "-"))
			if err != nil {
				t.Errorf("unparsable range header %q", h)
			}
			from = n
			w.Header().Set("Content-Range", "bytes "+h+"/"+strconv.Itoa(len(body)))
			w.WriteHeader(http.StatusPartialContent)
		}
		rest := body[from:]
		if served == 1 {
			// Promise the whole thing, then hang up half way.
			w.Header().Set("Content-Length", strconv.Itoa(len(rest)))
			w.Write([]byte(rest[:len(rest)/2]))
			if f, ok := w.(http.Flusher); ok {
				f.Flush()
			}
			srvHijackClose(t, w)
			return
		}
		w.Write([]byte(rest))
	}))
	defer srv.Close()

	dest := filepath.Join(t.TempDir(), "big.txt")
	if _, err := downloadFile(srv.URL, dest); err != nil {
		t.Fatalf("downloadFile: %v", err)
	}
	got, err := os.ReadFile(dest)
	if err != nil {
		t.Fatal(err)
	}
	if string(got) != body {
		t.Errorf("file = %q, want %q", got, body)
	}
	if served < 2 {
		t.Errorf("served %d requests, want the download to have been resumed", served)
	}
}

// A 404 is the server's answer, not a broken pipe: retrying it only wastes
// time, and nothing is left behind to resume from.
func TestARefusedDownloadIsNotRetried(t *testing.T) {
	var served int
	srv := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		served++
		http.NotFound(w, r)
	}))
	defer srv.Close()

	dir := t.TempDir()
	dest := filepath.Join(dir, "missing.txt")
	_, err := downloadFile(srv.URL, dest)
	if err == nil {
		t.Fatal("downloadFile succeeded on a 404")
	}
	var statusErr *httpStatusError
	if !errors.As(err, &statusErr) {
		t.Errorf("error = %v, want an httpStatusError", err)
	}
	if served != 1 {
		t.Errorf("served %d requests, want exactly 1", served)
	}
	if entries, err := os.ReadDir(dir); err == nil && len(entries) != 0 {
		t.Errorf("left %d files behind, want none", len(entries))
	}
}

// A file already in place is never fetched again.
func TestAnExistingFileIsNotDownloadedAgain(t *testing.T) {
	srv := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		t.Error("the server was asked for a file that is already on disk")
	}))
	defer srv.Close()

	dest := filepath.Join(t.TempDir(), "there.txt")
	if err := os.WriteFile(dest, []byte("already here"), 0644); err != nil {
		t.Fatal(err)
	}
	sum, err := downloadFile(srv.URL, dest)
	if err != nil {
		t.Fatalf("downloadFile: %v", err)
	}
	want, err := checksumFile(dest)
	if err != nil {
		t.Fatal(err)
	}
	if sum != want {
		t.Errorf("checksum = %s, want %s", sum, want)
	}
}

// srvHijackClose cuts the connection without finishing the response, which is
// what a mid-transfer drop looks like to the client.
func srvHijackClose(t *testing.T, w http.ResponseWriter) {
	t.Helper()
	hj, ok := w.(http.Hijacker)
	if !ok {
		t.Fatal("the test server cannot hijack connections")
	}
	conn, _, err := hj.Hijack()
	if err != nil {
		t.Fatal(err)
	}
	conn.Close()
}
