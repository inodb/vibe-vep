package server

import (
	"compress/gzip"
	"io"
	"net/http"
	"strings"
	"sync"
)

// gzipMinSize is the response size below which compressing costs more than it
// saves. A small annotation is a couple of kilobytes and already fits in one
// or two packets; the header and the CPU are pure loss there.
const gzipMinSize = 1 << 10

// gzipPool keeps writers rather than building one per response. A writer
// carries a 32 KB window, and allocating that for every request is what makes
// naive gzip middleware cost more than it returns.
var gzipPool = sync.Pool{
	New: func() any {
		w, _ := gzip.NewWriterLevel(io.Discard, gzip.DefaultCompression)
		return w
	},
}

// gzipResponseWriter compresses what a handler writes, but only once enough
// has been written to be worth it. Until then the bytes are held, so a small
// response is sent uncompressed and a large one never reaches the socket
// uncompressed.
//
// Deciding on the first Write rather than on Content-Length is what makes this
// work here: the annotation handlers stream JSON and never set a length, so a
// Content-Length rule would compress nothing.
type gzipResponseWriter struct {
	http.ResponseWriter

	gz       *gzip.Writer
	buf      []byte
	status   int
	wroteHdr bool
	decided  bool
}

func (w *gzipResponseWriter) WriteHeader(status int) {
	if w.wroteHdr {
		return
	}
	w.status = status
	w.wroteHdr = true
}

func (w *gzipResponseWriter) Write(p []byte) (int, error) {
	if w.decided {
		if w.gz != nil {
			return w.gz.Write(p)
		}
		return w.ResponseWriter.Write(p)
	}

	w.buf = append(w.buf, p...)
	if len(w.buf) < gzipMinSize {
		return len(p), nil
	}
	return len(p), w.decide(true)
}

// decide commits to compressed or plain and flushes what was held. Content-
// Length is dropped when compressing, because the held bytes are the
// uncompressed count and sending it would describe the body wrongly.
func (w *gzipResponseWriter) decide(compress bool) error {
	w.decided = true
	h := w.ResponseWriter.Header()

	if compress {
		h.Set("Content-Encoding", "gzip")
		h.Del("Content-Length")
		// Caches must not hand a gzipped body to a client that cannot read
		// one. Without this a shared cache in front of the server will do
		// exactly that.
		h.Add("Vary", "Accept-Encoding")
	}

	status := w.status
	if status == 0 {
		status = http.StatusOK
	}
	w.ResponseWriter.WriteHeader(status)

	if !compress {
		_, err := w.ResponseWriter.Write(w.buf)
		w.buf = nil
		return err
	}

	gz := gzipPool.Get().(*gzip.Writer)
	gz.Reset(w.ResponseWriter)
	w.gz = gz
	_, err := w.gz.Write(w.buf)
	w.buf = nil
	return err
}

// Close flushes a response that never reached the threshold, and returns the
// writer to the pool.
func (w *gzipResponseWriter) Close() error {
	if !w.decided {
		return w.decide(false)
	}
	if w.gz == nil {
		return nil
	}
	err := w.gz.Close()
	gzipPool.Put(w.gz)
	w.gz = nil
	return err
}

// Flush lets a handler push bytes through without ending the response. Once
// something is flushed the size is no longer knowable in advance, so this
// commits to compressing rather than holding on.
func (w *gzipResponseWriter) Flush() {
	if !w.decided {
		_ = w.decide(len(w.buf) >= gzipMinSize)
	}
	if w.gz != nil {
		_ = w.gz.Flush()
	}
	if f, ok := w.ResponseWriter.(http.Flusher); ok {
		f.Flush()
	}
}

// gzipMiddleware compresses responses for clients that accept it.
//
// The payloads here compress extremely well -- a SIGNAL response repeats the
// same sixty tumour-type names in three arrays of every record, so a 43 MB
// answer becomes about 1.1 MB. For a public server that difference is the
// bandwidth bill, and for a client on a slow link it is the difference
// between usable and not.
func gzipMiddleware(next http.Handler) http.Handler {
	return http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		if !acceptsGzip(r) {
			next.ServeHTTP(w, r)
			return
		}
		gw := &gzipResponseWriter{ResponseWriter: w}
		defer gw.Close()
		next.ServeHTTP(gw, r)
	})
}

// acceptsGzip reports whether the client asked for gzip. It reads the token
// list rather than searching the raw header, so an encoding that merely
// contains "gzip" -- or one the client explicitly refused with q=0 -- does
// not count.
func acceptsGzip(r *http.Request) bool {
	for _, part := range strings.Split(r.Header.Get("Accept-Encoding"), ",") {
		token, params, _ := strings.Cut(strings.TrimSpace(part), ";")
		if !strings.EqualFold(strings.TrimSpace(token), "gzip") {
			continue
		}
		for _, p := range strings.Split(params, ";") {
			k, v, ok := strings.Cut(p, "=")
			if ok && strings.EqualFold(strings.TrimSpace(k), "q") && strings.TrimSpace(v) == "0" {
				return false
			}
		}
		return true
	}
	return false
}
