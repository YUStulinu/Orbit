package main

import (
	"context"
	"encoding/json"
	"errors"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"runtime"
	"testing"
	"time"
)

const issTLE = `ISS (ZARYA)
1 25544U 98067A   26314.17503267  .00009346  00000+0  17575-3 0  9996
2 25544  51.6322 297.6644 0007292   8.9462 351.1656 15.49289712594382
`

func orbitPath(t *testing.T) string {
	exe := ""
	if runtime.GOOS == "windows" {
		exe = ".exe"
	}
	for _, p := range []string{filepath.Join("..", "build", "Release", "orbit"+exe), filepath.Join("..", "build", "orbit"+exe)} {
		if _, err := os.Stat(p); err == nil {
			abs, _ := filepath.Abs(p)
			return abs
		}
	}
	t.Skip("build the C++ core first")
	return ""
}

func newServer(t *testing.T, fetch Fetcher) (*Server, *httptest.Server) {
	dir := t.TempDir()
	s := &Server{Orbit: orbitPath(t), DataDir: dir, MaxAge: 2 * time.Hour, Fetch: fetch}
	ts := httptest.NewServer(s.Routes(""))
	t.Cleanup(ts.Close)
	return s, ts
}

func fakeFetch(calls *int) Fetcher {
	return func(ctx context.Context, group string) ([]byte, error) {
		*calls++
		return []byte(issTLE), nil
	}
}

func getJSON(t *testing.T, url string, v any) int {
	resp, err := http.Get(url)
	if err != nil {
		t.Fatal(err)
	}
	defer resp.Body.Close()
	json.NewDecoder(resp.Body).Decode(v)
	return resp.StatusCode
}

func TestCacheRefreshesAtMostEveryTwoHours(t *testing.T) {
	calls := 0
	s, _ := newServer(t, fakeFetch(&calls))
	for i := 0; i < 3; i++ {
		if _, err := s.TLEFile(context.Background(), "stations"); err != nil {
			t.Fatal(err)
		}
	}
	if calls != 1 {
		t.Fatalf("fetched %d times", calls)
	}
	old := time.Now().Add(-3 * time.Hour)
	os.Chtimes(filepath.Join(s.DataDir, "stations.txt"), old, old)
	s.TLEFile(context.Background(), "stations")
	if calls != 2 {
		t.Fatalf("stale file not refreshed: %d fetches", calls)
	}
	// A failed download keeps the old file.
	s.Fetch = func(ctx context.Context, g string) ([]byte, error) { return nil, errors.New("offline") }
	os.Chtimes(filepath.Join(s.DataDir, "stations.txt"), old, old)
	if _, err := s.TLEFile(context.Background(), "stations"); err != nil {
		t.Fatalf("old file not used: %v", err)
	}
	if _, err := s.TLEFile(context.Background(), "nope"); err == nil {
		t.Fatal("unknown group accepted")
	}
}

func TestEndpoints(t *testing.T) {
	calls := 0
	_, ts := newServer(t, fakeFetch(&calls))
	var sats []Satellite
	if getJSON(t, ts.URL+"/api/satellites?group=stations", &sats); len(sats) != 1 || sats[0].Catnr != 25544 || sats[0].Name != "ISS (ZARYA)" {
		t.Fatalf("satellites: %v", sats)
	}
	var pos []map[string]any
	getJSON(t, ts.URL+"/api/positions?group=stations&time=2026-11-10T18:00:00Z", &pos)
	if len(pos) != 1 || pos[0]["alt"].(float64) < 350 || pos[0]["alt"].(float64) > 450 {
		t.Fatalf("positions: %v", pos)
	}
	var track []map[string]any
	getJSON(t, ts.URL+"/api/track?group=stations&catnr=25544&minutes=92&time=2026-11-10T18:00:00Z", &track)
	if len(track) != 1 || len(track[0]["points"].([]any)) != 93 {
		t.Fatalf("track: %v", track)
	}
	// Bucharest, the day checked against NASA's ephemeris: six passes above 10 degrees.
	var passes []map[string]any
	code := getJSON(t, ts.URL+"/api/passes?lat=44.43&lon=26.10&group=stations&time=2026-11-10T00:00:00Z&hours=24", &passes)
	if code != 200 || len(passes) != 6 {
		t.Fatalf("passes: %d %d", code, len(passes))
	}
	for _, p := range passes {
		if p["max_el"].(float64) < 10 || len(p["path"].([]any)) < 3 {
			t.Fatalf("bad pass %v", p)
		}
	}
}

func TestRejectsBadParameters(t *testing.T) {
	calls := 0
	_, ts := newServer(t, fakeFetch(&calls))
	var e map[string]string
	for _, q := range []string{
		"/api/passes?lat=95&lon=0", "/api/passes?lat=1", "/api/passes?lat=1&lon=2&hours=1000",
		"/api/track?group=stations", "/api/track?group=stations&catnr=1;rm", "/api/positions?group=nope",
		"/api/positions?group=stations&time=yesterday", "/api/passes?lat=1&lon=2&group=starlink",
	} {
		if code := getJSON(t, ts.URL+q, &e); code != http.StatusBadRequest || e["error"] == "" {
			t.Fatalf("%s: %d %v", q, code, e)
		}
	}
}
