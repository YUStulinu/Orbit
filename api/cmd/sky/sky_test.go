package main

import (
	"context"
	"errors"
	"net/url"
	"os"
	"path/filepath"
	"testing"
	"time"
)

const issTLE = `ISS (ZARYA)
1 25544U 98067A   26314.17503267  .00009346  00000+0  17575-3 0  9996
2 25544  51.6322 297.6644 0007292   8.9462 351.1656 15.49289712594382
`

func TestCompass(t *testing.T) {
	for az, want := range map[float64]string{0: "N", 359: "N", 11.2: "N", 11.3: "NNE", 90: "E", 202.5: "SSW", 315: "NW", -10: "N"} {
		if got := compass(az); got != want {
			t.Errorf("compass(%v) = %s, want %s", az, got, want)
		}
	}
}

func TestEpoch(t *testing.T) {
	got := epoch("1 25544U 98067A   26314.17503267  .00009346  00000+0  17575-3 0  9996")
	want := time.Date(2026, 11, 10, 4, 12, 2, 823e6, time.UTC) // day 314 = 10 November
	if d := got.Sub(want); d > time.Second || d < -time.Second {
		t.Fatalf("epoch %v, want %v", got, want)
	}
	if y := epoch("1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753").Year(); y != 2000 {
		t.Fatalf("year 00 is 2000, got %d", y)
	}
}

// A pass lit only near the horizon is "visible" but not worth looking; one lit high up is.
func TestWorthLooking(t *testing.T) {
	loc, _ := time.LoadLocation("Europe/Bucharest")
	in := []raw{
		{Name: "LOW", Rise: "2026-11-10T18:19:57.3Z", Culminate: "2026-11-10T18:25:00Z", Set: "2026-11-10T18:30:00Z", MaxEl: 56, Visible: true,
			VisibleFrom: "2026-11-10T18:20:07.3Z", VisibleTo: "2026-11-10T18:20:07.3Z", VisibleMaxEl: 0.63, Path: [][2]float64{{300, 0}, {200, 56}, {100, 0}}},
		{Name: "HIGH", Rise: "2026-11-10T16:43:44.8Z", Culminate: "2026-11-10T16:47:00Z", Set: "2026-11-10T16:50:00Z", MaxEl: 23, Visible: true,
			VisibleFrom: "2026-11-10T16:43:44.8Z", VisibleTo: "2026-11-10T16:47:06.7Z", VisibleToEl: 16, VisibleMaxEl: 16, Path: [][2]float64{{290, 0}, {225, 23}, {150, 0}}},
		{Name: "DARK", Rise: "2026-11-10T23:11:41.9Z", Culminate: "2026-11-10T23:16:00Z", Set: "2026-11-10T23:20:00Z", MaxEl: 77},
	}
	out := enrich(in, loc, 10)
	if len(out) != 3 || out[0].Name != "HIGH" {
		t.Fatalf("sorted by rise: %+v", out)
	}
	byName := map[string]pass{}
	for _, p := range out {
		byName[p.Name] = p
	}
	if !byName["HIGH"].WorthLooking || byName["LOW"].WorthLooking || byName["DARK"].WorthLooking {
		t.Fatalf("worth looking: %+v", byName)
	}
	h := byName["HIGH"]
	if h.Rise.Local != "2026-11-10 18:43:44 EET" || h.Highest.Direction != "SW" || h.SeenTo.Elevation != 16 || h.DurationS != 375 {
		t.Fatalf("local times, direction, visible part: %+v %+v", h.Rise, h.SeenTo)
	}
}

// The cache: a fresh copy is reused, a failed refresh keeps the old copy with a warning, and
// CelesTrak's "No GP data found" (status 200) is an error.
func TestElementsCache(t *testing.T) {
	dir := t.TempDir()
	calls := 0
	fetch = func(ctx context.Context, q url.Values) ([]byte, error) {
		calls++
		if q.Get("CATNR") == "99999" {
			return []byte("No GP data found"), nil
		}
		return []byte(issTLE), nil
	}
	q := url.Values{"CATNR": {"25544"}}
	p, w, err := elements(dir, "catnr-25544.txt", q)
	if err != nil || w != "" || calls != 1 {
		t.Fatal(err, w, calls)
	}
	elements(dir, "catnr-25544.txt", q)
	if calls != 1 {
		t.Fatal("a copy under two hours old is reused")
	}
	old := time.Now().Add(-3 * time.Hour)
	os.Chtimes(p, old, old)
	fetch = func(ctx context.Context, q url.Values) ([]byte, error) { return nil, errors.New("offline") }
	if _, w, err := elements(dir, "catnr-25544.txt", q); err != nil || w == "" {
		t.Fatalf("an old copy is used with a warning: %v %q", err, w)
	}
	fetch = func(ctx context.Context, q url.Values) ([]byte, error) { return []byte("No GP data found"), nil }
	if _, _, err := elements(dir, "catnr-99999.txt", url.Values{"CATNR": {"99999"}}); err == nil {
		t.Fatal("no data is an error")
	}
	if _, err := os.Stat(filepath.Join(dir, "catnr-99999.txt")); err == nil {
		t.Fatal("no file is kept for a query without data")
	}
	sets, _ := readSets(p)
	if len(sets) != 1 || sets[0].Catnr != 25544 || sets[0].Name != "ISS (ZARYA)" {
		t.Fatalf("read: %+v", sets)
	}
}
