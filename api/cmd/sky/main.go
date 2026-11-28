// sky: when and where to look for a satellite, on the command line, for an AI agent (or anyone).
// It downloads current element sets from CelesTrak (cached for two hours, CelesTrak's own
// guidance), runs the `orbit` propagator, and answers in JSON with local times, compass
// directions, how old the element sets are, and which passes are worth going outside for.
//
//	sky find NAME                                    satellites whose name contains NAME
//	sky passes --lat D --lon D [--alt-m M] (--catnr N,M | --sat NAME | --group visual|stations|weather)
//	           [--hours 24] [--min-el 10] [--tz Europe/Bucharest] [--start 2026-12-01T18:00:00Z] [--visible-only]
//	sky where --catnr N [--time 2026-12-01T18:00:00Z]
//
// A pass is "worth looking" when the satellite is in sunlight against a dark sky (the sun at least
// 6 degrees below the horizon) while it is at least --min-el degrees up. A pass can be "visible"
// for a few seconds near the horizon and still not be worth looking.
//
// The cache is ORBIT_DATA, or ../data/tle next to this program; the propagator is ORBIT_BIN, or
// orbit next to this program.
package main

import (
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"math"
	"net/http"
	"net/url"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"sort"
	"strconv"
	"strings"
	"time"
	_ "time/tzdata" // time zones without the system's database (Windows)
)

const maxAge = 2 * time.Hour

var groups = []string{"visual", "stations", "weather", "starlink", "gnss", "science", "amateur"}

func fail(format string, a ...any) {
	fmt.Fprintf(os.Stderr, "error: "+format+"\n", a...)
	os.Exit(1)
}

func emit(v any) {
	b, _ := json.MarshalIndent(v, "", " ")
	os.Stdout.Write(append(b, '\n'))
}

func exists(p string) bool { _, err := os.Stat(p); return err == nil }

// paths finds the element-set cache and the propagator: from the environment, next to this
// program (a release), or in the source tree.
func paths() (data, bin string) {
	exe := ""
	if runtime.GOOS == "windows" {
		exe = ".exe"
	}
	self, _ := os.Executable()
	dir := filepath.Dir(self)
	if data = os.Getenv("ORBIT_DATA"); data == "" {
		data = filepath.Join(dir, "..", "data", "tle")
	}
	if bin = os.Getenv("ORBIT_BIN"); bin == "" {
		for _, p := range []string{filepath.Join(dir, "orbit"+exe), filepath.Join(dir, "..", "build", "Release", "orbit"+exe),
			filepath.Join(dir, "..", "..", "..", "build", "Release", "orbit"+exe), filepath.Join(dir, "..", "build", "orbit"+exe)} {
			if exists(p) {
				bin = p
				break
			}
		}
	}
	return filepath.Clean(data), bin
}

// fetch is CelesTrak's GP service (replaced in tests).
var fetch = func(ctx context.Context, query url.Values) ([]byte, error) {
	query.Set("FORMAT", "tle")
	req, _ := http.NewRequestWithContext(ctx, "GET", "https://celestrak.org/NORAD/elements/gp.php?"+query.Encode(), nil)
	req.Header.Set("User-Agent", "orbit-sky")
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

// elements returns the cached element sets for a query, refreshed when older than two hours. A
// failed refresh keeps the old file and says so in the returned warning.
func elements(dir, file string, query url.Values) (path, warning string, err error) {
	path = filepath.Join(dir, file)
	st, statErr := os.Stat(path)
	if statErr == nil && time.Since(st.ModTime()) < maxAge {
		return path, "", nil
	}
	ctx, cancel := context.WithTimeout(context.Background(), 30*time.Second)
	defer cancel()
	data, ferr := fetch(ctx, query)
	switch {
	case ferr == nil && strings.Contains(string(data), "\n1 "):
		os.MkdirAll(dir, 0o755)
		if err := os.WriteFile(path, data, 0o644); err != nil {
			return "", "", err
		}
		return path, "", nil
	case ferr == nil:
		// CelesTrak answers "No GP data found" with status 200.
		os.Remove(path)
		return "", "", fmt.Errorf("CelesTrak has no element sets for %s", query.Encode())
	case statErr == nil:
		return path, fmt.Sprintf("could not refresh %s (%v): using the copy from %s", file, ferr, st.ModTime().UTC().Format(time.RFC3339)), nil
	default:
		return "", "", fmt.Errorf("could not download element sets: %v", ferr)
	}
}

type set struct {
	Catnr int       `json:"catnr"`
	Name  string    `json:"name"`
	Epoch time.Time `json:"epoch"`
	Lines [3]string `json:"-"`
}

// readSets parses a three-line TLE file.
func readSets(path string) ([]set, error) {
	b, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	var out []set
	name := ""
	var l1 string
	for _, line := range strings.Split(string(b), "\n") {
		line = strings.TrimRight(line, " \r")
		switch {
		case strings.HasPrefix(line, "1 ") && len(line) >= 64:
			l1 = line
		case strings.HasPrefix(line, "2 ") && l1 != "":
			n, _ := strconv.Atoi(strings.TrimSpace(l1[2:7]))
			out = append(out, set{Catnr: n, Name: name, Epoch: epoch(l1), Lines: [3]string{name, l1, line}})
			l1 = ""
		case line != "":
			name = strings.TrimSpace(line)
		}
	}
	return out, nil
}

// epoch decodes a TLE epoch (YYDDD.DDDDDDDD, columns 19-32).
func epoch(l1 string) time.Time {
	yy, _ := strconv.Atoi(l1[18:20])
	day, _ := strconv.ParseFloat(strings.TrimSpace(l1[20:32]), 64)
	year := 2000 + yy
	if yy >= 57 {
		year = 1900 + yy
	}
	return time.Date(year, 1, 1, 0, 0, 0, 0, time.UTC).Add(time.Duration((day - 1) * float64(24*time.Hour)))
}

// accuracy: how far off a pass time can be, from the element set's age. From Orbit's comparison of
// passes from CelesTrak's ISS element set with NASA's own ISS ephemeris (README, section 2): under
// 0.3 s for the first week, up to 8 s at two weeks.
func accuracy(ageDays float64) string {
	switch {
	case ageDays <= 7:
		return "pass times good to about a second"
	case ageDays <= 14:
		return "pass times may be off by several seconds"
	default:
		return "stale: pass times may be off by a minute or more; the satellite may have manoeuvred or decayed"
	}
}

// compass turns an azimuth (degrees from north) into one of 16 directions.
func compass(az float64) string {
	dirs := []string{"N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"}
	return dirs[int(math.Floor(math.Mod(az+11.25+360, 360)/22.5))%16]
}

// raw is one pass as `orbit passes` prints it.
type raw struct {
	Catnr         int          `json:"catnr"`
	Name          string       `json:"name"`
	Rise          string       `json:"rise"`
	Culminate     string       `json:"culminate"`
	Set           string       `json:"set"`
	MaxEl         float64      `json:"max_el"`
	RiseAz        float64      `json:"rise_az"`
	SetAz         float64      `json:"set_az"`
	Visible       bool         `json:"visible"`
	Path          [][2]float64 `json:"path"`
	VisibleFrom   string       `json:"visible_from"`
	VisibleFromAz float64      `json:"visible_from_az"`
	VisibleFromEl float64      `json:"visible_from_el"`
	VisibleTo     string       `json:"visible_to"`
	VisibleToAz   float64      `json:"visible_to_az"`
	VisibleToEl   float64      `json:"visible_to_el"`
	VisibleMaxEl  float64      `json:"visible_max_el"`
}

type point struct {
	UTC       string  `json:"utc"`
	Local     string  `json:"local"`
	Elevation float64 `json:"elevation_deg"`
	Azimuth   float64 `json:"azimuth_deg"`
	Direction string  `json:"direction"`
}

type pass struct {
	Catnr        int     `json:"catnr"`
	Name         string  `json:"name"`
	Rise         point   `json:"rise"`
	Highest      point   `json:"highest"`
	Set          point   `json:"set"`
	DurationS    int     `json:"duration_s"`
	WorthLooking bool    `json:"worth_looking"`
	Why          string  `json:"why"`
	SeenFrom     *point  `json:"seen_from,omitempty"` // the visible part, when there is one
	SeenTo       *point  `json:"seen_to,omitempty"`
	SeenMaxEl    float64 `json:"seen_max_elevation_deg,omitempty"`
}

func at(iso string, loc *time.Location, el, az float64) point {
	t, _ := time.Parse(time.RFC3339Nano, iso)
	return point{UTC: t.UTC().Format("2006-01-02T15:04:05Z"), Local: t.In(loc).Format("2006-01-02 15:04:05 MST"),
		Elevation: math.Round(el*10) / 10, Azimuth: math.Round(az), Direction: compass(az)}
}

// enrich turns the propagator's passes into what a person needs: local times, directions, and
// whether it is worth going outside.
func enrich(in []raw, loc *time.Location, minEl float64) []pass {
	out := []pass{}
	for _, r := range in {
		rise, _ := time.Parse(time.RFC3339Nano, r.Rise)
		set, _ := time.Parse(time.RFC3339Nano, r.Set)
		highAz := 0.0 // the highest path sample (about 10 s from the top) gives its direction
		best := -91.0
		for _, p := range r.Path {
			if p[1] > best {
				best, highAz = p[1], p[0]
			}
		}
		p := pass{Catnr: r.Catnr, Name: r.Name, Rise: at(r.Rise, loc, 0, r.RiseAz), Highest: at(r.Culminate, loc, r.MaxEl, highAz),
			Set: at(r.Set, loc, 0, r.SetAz), DurationS: int(set.Sub(rise).Seconds() + 0.5)}
		switch {
		case !r.Visible:
			p.Why = "not visible: the sky is not dark, or the satellite is in the earth's shadow"
		case r.VisibleMaxEl < minEl:
			p.Why = fmt.Sprintf("lit against a dark sky only below %.0f degrees, too low to see well", minEl)
		default:
			p.WorthLooking = true
			p.Why = "in sunlight against a dark sky"
		}
		if r.Visible {
			f, t := at(r.VisibleFrom, loc, r.VisibleFromEl, r.VisibleFromAz), at(r.VisibleTo, loc, r.VisibleToEl, r.VisibleToAz)
			p.SeenFrom, p.SeenTo, p.SeenMaxEl = &f, &t, math.Round(r.VisibleMaxEl*10)/10
		}
		out = append(out, p)
	}
	sort.SliceStable(out, func(i, j int) bool { return out[i].Rise.UTC < out[j].Rise.UTC })
	return out
}

func runOrbit(bin string, args ...string) []byte {
	if bin == "" {
		fail("the orbit program was not found (set ORBIT_BIN)")
	}
	out, err := exec.Command(bin, args...).Output()
	if err != nil {
		var ee *exec.ExitError
		if errors.As(err, &ee) {
			fail("orbit: %s", strings.TrimSpace(string(ee.Stderr)))
		}
		fail("orbit: %v", err)
	}
	return out
}

func parseTime(s string) time.Time {
	if s == "" {
		return time.Now().UTC()
	}
	t, err := time.Parse(time.RFC3339, s)
	if err != nil {
		fail("time must be RFC 3339, e.g. 2026-12-01T18:00:00Z")
	}
	return t.UTC()
}

// selection gathers the element sets the user asked for into one file for the propagator.
func selection(dir, catnrs, sat, group string) (string, []set, []string) {
	var warnings []string
	var sets []set
	add := func(file string, q url.Values) {
		p, w, err := elements(dir, file, q)
		if err != nil {
			fail("%v", err)
		}
		if w != "" {
			warnings = append(warnings, w)
		}
		s, err := readSets(p)
		if err != nil {
			fail("%v", err)
		}
		sets = append(sets, s...)
	}
	switch {
	case catnrs != "":
		for _, c := range strings.Split(catnrs, ",") {
			n, err := strconv.Atoi(strings.TrimSpace(c))
			if err != nil || n <= 0 {
				fail("--catnr is a comma-separated list of catalog numbers")
			}
			add(fmt.Sprintf("catnr-%d.txt", n), url.Values{"CATNR": {strconv.Itoa(n)}})
		}
	case sat != "":
		add("name-"+safe(sat)+".txt", url.Values{"NAME": {sat}})
		if len(sets) > 5 {
			var names []string
			for _, s := range sets[:min(20, len(sets))] {
				names = append(names, fmt.Sprintf("%d %s", s.Catnr, s.Name))
			}
			fail("%d satellites match %q; choose with --catnr: %s", len(sets), sat, strings.Join(names, "; "))
		}
	case group != "":
		ok := false
		for _, g := range groups {
			ok = ok || g == group
		}
		if !ok {
			fail("--group is one of %s", strings.Join(groups, ", "))
		}
		if group == "starlink" {
			fail("starlink has thousands of satellites: choose some with --catnr")
		}
		add("group-"+group+".txt", url.Values{"GROUP": {group}})
	default:
		fail("choose satellites with --catnr, --sat or --group")
	}
	var b strings.Builder
	for _, s := range sets {
		b.WriteString(strings.Join(s.Lines[:], "\n") + "\n")
	}
	f, err := os.CreateTemp("", "sky-*.txt")
	if err != nil {
		fail("%v", err)
	}
	f.WriteString(b.String())
	f.Close()
	return f.Name(), sets, warnings
}

// round1 rounds to one decimal, without a "-0".
func round1(x float64) float64 { return math.Round(x*10)/10 + 0 }

func safe(s string) string {
	var b strings.Builder
	for _, r := range strings.ToLower(s) {
		if r >= 'a' && r <= 'z' || r >= '0' && r <= '9' {
			b.WriteRune(r)
		} else {
			b.WriteRune('_')
		}
	}
	return b.String()
}

func main() {
	if len(os.Args) < 2 {
		fail("usage: sky find|passes|where ... (see the comment at the top of api/cmd/sky/main.go)")
	}
	cmd, args := os.Args[1], os.Args[2:]
	fs := flag.NewFlagSet(cmd, flag.ExitOnError)
	lat := fs.Float64("lat", math.NaN(), "observer latitude, degrees north")
	lon := fs.Float64("lon", math.NaN(), "observer longitude, degrees east")
	altM := fs.Float64("alt-m", 0, "observer height above sea level, metres")
	catnr := fs.String("catnr", "", "catalog numbers, comma-separated")
	sat := fs.String("sat", "", "a name to look up on CelesTrak")
	group := fs.String("group", "", "a CelesTrak group: "+strings.Join(groups, ", "))
	hours := fs.Float64("hours", 24, "how far ahead, 1 to 240 hours")
	minEl := fs.Float64("min-el", 10, "lowest maximum elevation worth reporting, degrees")
	tz := fs.String("tz", "UTC", "IANA time zone for local times, e.g. Europe/Bucharest")
	start := fs.String("start", "", "start time, RFC 3339 (default: now)")
	tm := fs.String("time", "", "time for where, RFC 3339 (default: now)")
	visibleOnly := fs.Bool("visible-only", false, "only passes worth looking")
	var pos []string
	for len(args) > 0 {
		fs.Parse(args)
		args = fs.Args()
		if len(args) > 0 {
			pos = append(pos, args[0])
			args = args[1:]
		}
	}
	data, bin := paths()
	now := time.Now().UTC()

	switch cmd {
	case "find":
		if len(pos) != 1 || len(strings.TrimSpace(pos[0])) < 2 {
			fail("usage: sky find NAME (at least 2 characters)")
		}
		p, w, err := elements(data, "name-"+safe(pos[0])+".txt", url.Values{"NAME": {pos[0]}})
		if err != nil {
			emit(map[string]any{"query": pos[0], "satellites": []any{}, "note": err.Error()})
			return
		}
		sets, _ := readSets(p)
		var out []map[string]any
		for _, s := range sets {
			out = append(out, map[string]any{"catnr": s.Catnr, "name": s.Name, "element_set_age_days": round1(now.Sub(s.Epoch).Hours() / 24)})
		}
		res := map[string]any{"query": pos[0], "satellites": out}
		if w != "" {
			res["warning"] = w
		}
		emit(res)

	case "passes":
		if math.IsNaN(*lat) || math.IsNaN(*lon) || *lat < -90 || *lat > 90 || *lon < -180 || *lon > 180 {
			fail("--lat (-90..90) and --lon (-180..180) are required")
		}
		if *hours < 1 || *hours > 240 || *minEl < 0 || *minEl > 90 || *altM < -500 || *altM > 9000 {
			fail("--hours 1..240, --min-el 0..90, --alt-m -500..9000")
		}
		loc, err := time.LoadLocation(*tz)
		if err != nil {
			fail("--tz %q: %v", *tz, err)
		}
		t0 := parseTime(*start)
		file, sets, warnings := selection(data, *catnr, *sat, *group)
		defer os.Remove(file)
		out := runOrbit(bin, "passes", file, "--lat", fmt.Sprint(*lat), "--lon", fmt.Sprint(*lon), "--alt-m", fmt.Sprint(*altM),
			"--start", t0.Format("2006-01-02T15:04:05"), "--hours", fmt.Sprint(*hours), "--min-el", fmt.Sprint(*minEl))
		var rs []raw
		if err := json.Unmarshal(out, &rs); err != nil {
			fail("orbit output: %v", err)
		}
		ps := enrich(rs, loc, *minEl)
		worth := 0
		for _, p := range ps {
			if p.WorthLooking {
				worth++
			}
		}
		if *visibleOnly {
			kept := []pass{}
			for _, p := range ps {
				if p.WorthLooking {
					kept = append(kept, p)
				}
			}
			ps = kept
		}
		var els []map[string]any
		for _, s := range sets {
			age := t0.Sub(s.Epoch).Hours() / 24
			els = append(els, map[string]any{"catnr": s.Catnr, "name": s.Name, "epoch": s.Epoch.Format(time.RFC3339),
				"age_days_at_start": round1(age), "accuracy": accuracy(math.Abs(age))})
		}
		if warnings == nil {
			warnings = []string{}
		}
		emit(map[string]any{
			"observer": map[string]any{"lat": *lat, "lon": *lon, "alt_m": *altM, "timezone": loc.String()},
			"window": map[string]string{"from": t0.In(loc).Format("2006-01-02 15:04 MST"),
				"to": t0.Add(time.Duration(*hours * float64(time.Hour))).In(loc).Format("2006-01-02 15:04 MST")},
			"min_elevation_deg": *minEl, "element_sets": els, "passes": ps,
			"summary":  map[string]int{"passes": len(rs), "worth_looking": worth},
			"warnings": warnings,
		})

	case "where":
		if *catnr == "" || strings.Contains(*catnr, ",") {
			fail("usage: sky where --catnr N [--time RFC3339]")
		}
		file, sets, warnings := selection(data, *catnr, "", "")
		defer os.Remove(file)
		t := parseTime(*tm)
		var ps []map[string]any
		if err := json.Unmarshal(runOrbit(bin, "positions", file, "--start", t.Format("2006-01-02T15:04:05")), &ps); err != nil || len(ps) == 0 {
			fail("no position: the element set may be decayed")
		}
		p := ps[0]
		if warnings == nil {
			warnings = []string{}
		}
		emit(map[string]any{"catnr": p["catnr"], "name": p["name"], "time": t.Format(time.RFC3339), "lat": p["lat"], "lon": p["lon"],
			"alt_km": p["alt"], "element_set_age_days": round1(t.Sub(sets[0].Epoch).Hours() / 24), "warnings": warnings})

	default:
		fail("unknown command %q", cmd)
	}
}
