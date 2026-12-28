package server

import (
	"encoding/json"
	"net/http"
	"net/http/httptest"
	"strings"
	"testing"
)

// A body over the cap must be refused as too large, not read into memory.
// Without the middleware the decoder reads whatever arrives.
func TestABodyOverTheCapIsRefused(t *testing.T) {
	var got int
	h := limitRequestBody(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		var v []string
		err := json.NewDecoder(r.Body).Decode(&v)
		if err == nil {
			t.Error("decode should have failed on an oversized body")
			return
		}
		if !bodyTooLarge(err) {
			t.Errorf("error should be recognised as a size limit, got %v", err)
		}
		writeDecodeError(w, err)
		got = 1
	}))

	body := `["` + strings.Repeat("A", maxRequestBodyBytes+1024) + `"]`
	req := httptest.NewRequest("POST", "/annotation", strings.NewReader(body))
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, req)

	if got == 0 {
		t.Fatal("handler never ran")
	}
	if rec.Code != http.StatusRequestEntityTooLarge {
		t.Errorf("status = %d, want 413", rec.Code)
	}
}

// A normal body must pass through untouched -- the cap is there to stop
// abuse, not to change what a client can ask for.
func TestANormalBodyPassesThrough(t *testing.T) {
	h := limitRequestBody(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		var v []string
		if err := json.NewDecoder(r.Body).Decode(&v); err != nil {
			t.Errorf("decode failed on a normal body: %v", err)
			return
		}
		if len(v) != 2 {
			t.Errorf("got %d items, want 2", len(v))
		}
	}))
	req := httptest.NewRequest("POST", "/annotation",
		strings.NewReader(`["7:g.140453136A>T","12:g.25398285C>A"]`))
	h.ServeHTTP(httptest.NewRecorder(), req)
}

// Malformed JSON is a different failure from too much JSON, and a client that
// sent too much should be told that rather than told its syntax is wrong.
func TestMalformedJsonIsStillABadRequest(t *testing.T) {
	rec := httptest.NewRecorder()
	writeDecodeError(rec, &json.SyntaxError{})
	if rec.Code != http.StatusBadRequest {
		t.Errorf("status = %d, want 400", rec.Code)
	}
}
