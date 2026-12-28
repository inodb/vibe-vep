package server

import (
	"errors"
	"net/http"
)

// maxRequestBodyBytes caps a POST body. Without a cap, json.Decode reads
// whatever arrives and the handlers then allocate on the decoded length, so
// one request can take the process to its memory limit -- and on a public
// server nobody has to log in to send it.
//
// 32 MB is far above real traffic: the annotation pipeline posts 600 variants
// a chunk, which is tens of kilobytes. It is low enough that a body reaching
// it is a mistake or an attack rather than a client doing its job.
const maxRequestBodyBytes = 32 << 20

// limitRequestBody caps every request body. Doing it here rather than in each
// handler is what keeps it true of handlers added later: there are eleven
// decode sites today and the next one would have been unprotected.
func limitRequestBody(next http.Handler) http.Handler {
	return http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		if r.Body != nil {
			r.Body = http.MaxBytesReader(w, r.Body, maxRequestBodyBytes)
		}
		next.ServeHTTP(w, r)
	})
}

// bodyTooLarge reports whether a decode failed because the body hit the cap,
// so the handler can answer 413 instead of calling it malformed JSON. A
// client that sent too much should be told that, not told its syntax is
// wrong.
func bodyTooLarge(err error) bool {
	var maxErr *http.MaxBytesError
	return errors.As(err, &maxErr)
}

// writeDecodeError turns a body-decode failure into the right status.
func writeDecodeError(w http.ResponseWriter, err error) {
	if bodyTooLarge(err) {
		writeError(w, http.StatusRequestEntityTooLarge,
			"request body too large")
		return
	}
	writeError(w, http.StatusBadRequest, "invalid JSON body: "+err.Error())
}
