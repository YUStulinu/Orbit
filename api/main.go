// Command api serves satellite positions, ground tracks and visible passes, computed by the C++
// `orbit` program from CelesTrak element sets, and the 3D globe (web/).
//
//	api -addr 127.0.0.1:8095 -orbit ../build/Release/orbit -data ../data/tle -static ../web/dist
//
// Endpoints:
//
//	GET /api/groups                                  groups and how many satellites each has
//	GET /api/satellites?group=stations               catalog numbers and names
//	GET /api/positions?group=weather[&time=ISO]      earth-fixed position, velocity and lat/lon/alt of every satellite
//	GET /api/track?group=..&catnr=N[&minutes=100]    ground track (lat, lon, alt every minute)
//	GET /api/passes?lat=..&lon=..[&alt=m][&hours=24][&min_el=10]&group=..[&catnr=N,M]
//	                                                 passes over a place, with sky paths and optical visibility
//
// Element sets are downloaded from CelesTrak's GP service at most once every two hours per group
// (CelesTrak's own guidance) and kept on disk.
package main

import (
	"bufio"
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"log"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"sync"
	"time"
)

var Groups = []string{"stations", "weather", "starlink"}

const celestrak = "https://celestrak.org/NORAD/elements/gp.php?GROUP=%s&FORMAT=tle"

// Fetcher downloads one group's element sets (replaced in tests).
type Fetcher func(ctx context.Context, group string) ([]byte, error)

func httpFetch(ctx context.Context, group string) ([]byte, error) {
	req, _ := http.NewRequestWithContext(ctx, "GET", fmt.Sprintf(celestrak, group), nil)
	req.Header.Set("User-Agent", "orbit-api")
	resp, err := http.DefaultClient.Do(req)
	if err != nil {
		return nil, err
	}
	defer resp.Body.Close()
	if resp.StatusCode != 200 {
		return nil, fmt.Errorf("celestrak: %s", resp.Status)
	}
	return io.ReadAll(io.LimitReader(resp.Body, 32<<20))
}

type Server struct {
	Orbit   string
	DataDir string
	MaxAge  time.Duration
	Fetch   Fetcher
	mu      sync.Mutex
}

// TLEFile returns the path of a group's element sets, refreshing them when older than MaxAge.
// A failed refresh keeps the old file.
func (s *Server) TLEFile(ctx context.Context, group string) (string, error) {
	ok := false
	for _, g := range Groups {
		ok = ok || g == group
	}
	if !ok {
		return "", fmt.Errorf("unknown group %q", group)
	}
	s.mu.Lock()
	defer s.mu.Unlock()
	path := filepath.Join(s.DataDir, group+".txt")
	st, err := os.Stat(path)
	if err == nil && time.Since(st.ModTime()) < s.MaxAge {
		return path, nil
	}
	if s.Fetch != nil {
		data, ferr := s.Fetch(ctx, group)
		if ferr == nil && strings.Contains(string(data), "\n1 ") {
			os.MkdirAll(s.DataDir, 0o755)
			if werr := os.WriteFile(path, data, 0o644); werr == nil {
				return path, nil
			}
		} else if err != nil {
			return "", fmt.Errorf("no element sets for %s: %v", group, ferr)
		}
	}
	if err != nil {
		return "", err
	}
	return path, nil
}

type Satellite struct {
	Catnr int    `json:"catnr"`
	Name  string `json:"name"`
}

// ReadSatellites lists the satellites in a three-line TLE file.
func ReadSatellites(path string) ([]Satellite, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []Satellite
	name := ""
	sc := bufio.NewScanner(f)
	for sc.Scan() {
		line := strings.TrimRight(sc.Text(), " \r")
		switch {
		case strings.HasPrefix(line, "1 ") && len(line) >= 64:
			n, _ := strconv.Atoi(strings.TrimSpace(line[2:7]))
			out = append(out, Satellite{Catnr: n, Name: name})
		case strings.HasPrefix(line, "2 "):
		default:
			name = strings.TrimSpace(line)
		}
	}
	return out, sc.Err()
}

func writeJSON(w http.ResponseWriter, code int, v any) {
	w.Header().Set("Content-Type", "application/json")
	w.WriteHeader(code)
	json.NewEncoder(w).Encode(v)
}

func fail(w http.ResponseWriter, code int, err error) {
	writeJSON(w, code, map[string]string{"error": err.Error()})
}

// run executes the orbit program and passes its JSON output through.
func (s *Server) run(w http.ResponseWriter, r *http.Request, args ...string) {
	ctx, cancel := context.WithTimeout(r.Context(), 60*time.Second)
	defer cancel()
	out, err := exec.CommandContext(ctx, s.Orbit, args...).Output()
	if err != nil {
		var ee *exec.ExitError
		if errors.As(err, &ee) {
			err = fmt.Errorf("orbit: %s", strings.TrimSpace(string(ee.Stderr)))
		}
		fail(w, http.StatusInternalServerError, err)
		return
	}
	w.Header().Set("Content-Type", "application/json")
	w.Write(out)
}

// number reads a float query parameter within [lo, hi].
func number(r *http.Request, key string, def, lo, hi float64) (float64, error) {
	v := r.URL.Query().Get(key)
	if v == "" {
		return def, nil
	}
	f, err := strconv.ParseFloat(v, 64)
	if err != nil || f < lo || f > hi {
		return 0, fmt.Errorf("%s must be a number in [%g, %g]", key, lo, hi)
	}
	return f, nil
}

func timeParam(r *http.Request) (string, error) {
	v := r.URL.Query().Get("time")
	if v == "" {
		return time.Now().UTC().Format("2006-01-02T15:04:05"), nil
	}
	t, err := time.Parse(time.RFC3339, v)
	if err != nil {
		return "", errors.New("time must be RFC 3339, e.g. 2026-11-10T18:00:00Z")
	}
	return t.UTC().Format("2006-01-02T15:04:05"), nil
}

func catnrParam(r *http.Request) (string, error) {
	v := r.URL.Query().Get("catnr")
	for _, p := range strings.Split(v, ",") {
		if p == "" {
			continue
		}
		if _, err := strconv.Atoi(p); err != nil {
			return "", errors.New("catnr must be a comma-separated list of catalog numbers")
		}
	}
	return v, nil
}

func (s *Server) handleGroups(w http.ResponseWriter, r *http.Request) {
	out := map[string]int{}
	for _, g := range Groups {
		if path, err := s.TLEFile(r.Context(), g); err == nil {
			sats, _ := ReadSatellites(path)
			out[g] = len(sats)
		}
	}
	writeJSON(w, http.StatusOK, out)
}

func (s *Server) handleSatellites(w http.ResponseWriter, r *http.Request) {
	path, err := s.TLEFile(r.Context(), r.URL.Query().Get("group"))
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	sats, err := ReadSatellites(path)
	if err != nil {
		fail(w, http.StatusInternalServerError, err)
		return
	}
	writeJSON(w, http.StatusOK, sats)
}

func (s *Server) handlePositions(w http.ResponseWriter, r *http.Request) {
	path, err := s.TLEFile(r.Context(), r.URL.Query().Get("group"))
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	t, err := timeParam(r)
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	s.run(w, r, "positions", path, "--start", t)
}

func (s *Server) handleTrack(w http.ResponseWriter, r *http.Request) {
	path, err := s.TLEFile(r.Context(), r.URL.Query().Get("group"))
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	cat, err := catnrParam(r)
	if err != nil || cat == "" {
		fail(w, http.StatusBadRequest, errors.New("catnr is required"))
		return
	}
	minutes, err := number(r, "minutes", 100, 1, 1440)
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	t, err := timeParam(r)
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	s.run(w, r, "track", path, "--catnr", cat, "--start", t, "--minutes", fmt.Sprint(minutes), "--step", "1")
}

func (s *Server) handlePasses(w http.ResponseWriter, r *http.Request) {
	group := r.URL.Query().Get("group")
	if group == "" {
		group = "stations"
	}
	path, err := s.TLEFile(r.Context(), group)
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	lat, err1 := number(r, "lat", 0, -90, 90)
	lon, err2 := number(r, "lon", 0, -180, 180)
	alt, err3 := number(r, "alt", 0, -500, 9000)
	hours, err4 := number(r, "hours", 24, 1, 240)
	minEl, err5 := number(r, "min_el", 10, 0, 90)
	if err := errors.Join(err1, err2, err3, err4, err5); err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	if r.URL.Query().Get("lat") == "" || r.URL.Query().Get("lon") == "" {
		fail(w, http.StatusBadRequest, errors.New("lat and lon are required"))
		return
	}
	cat, err := catnrParam(r)
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	if cat == "" && group == "starlink" {
		fail(w, http.StatusBadRequest, errors.New("choose satellites with catnr for the starlink group"))
		return
	}
	t, err := timeParam(r)
	if err != nil {
		fail(w, http.StatusBadRequest, err)
		return
	}
	args := []string{"passes", path, "--lat", fmt.Sprint(lat), "--lon", fmt.Sprint(lon), "--alt-m", fmt.Sprint(alt), "--start", t,
		"--hours", fmt.Sprint(hours), "--min-el", fmt.Sprint(minEl)}
	if cat != "" {
		args = append(args, "--catnr", cat)
	}
	s.run(w, r, args...)
}

func (s *Server) Routes(static string) http.Handler {
	mux := http.NewServeMux()
	mux.HandleFunc("GET /api/groups", s.handleGroups)
	mux.HandleFunc("GET /api/satellites", s.handleSatellites)
	mux.HandleFunc("GET /api/positions", s.handlePositions)
	mux.HandleFunc("GET /api/track", s.handleTrack)
	mux.HandleFunc("GET /api/passes", s.handlePasses)
	if static != "" {
		mux.Handle("/", http.FileServer(http.Dir(static)))
	}
	return mux
}

func main() {
	exe := ""
	if runtime.GOOS == "windows" {
		exe = ".exe"
	}
	def := filepath.Join("..", "build", "Release", "orbit"+exe)
	if _, err := os.Stat(def); err != nil {
		def = filepath.Join("..", "build", "orbit"+exe)
	}
	addr := flag.String("addr", "127.0.0.1:8095", "listen address")
	orbitBin := flag.String("orbit", def, "orbit binary")
	data := flag.String("data", filepath.Join("..", "data", "tle"), "element set cache")
	static := flag.String("static", filepath.Join("..", "web", "dist"), "globe files ('' to disable)")
	offline := flag.Bool("offline", false, "never download element sets")
	flag.Parse()
	abs, _ := filepath.Abs(*orbitBin)
	s := &Server{Orbit: abs, DataDir: *data, MaxAge: 2 * time.Hour, Fetch: httpFetch}
	if *offline {
		s.Fetch = nil
	}
	log.Printf("listening on http://%s", *addr)
	log.Fatal(http.ListenAndServe(*addr, s.Routes(*static)))
}
