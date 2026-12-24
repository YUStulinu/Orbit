# Orbit

> **Use it from your AI agent.** The [Satellite Pass Predictor: See the ISS Tonight](https://agensi.io/skills/satellite-pass-predictor-see-the-iss-tonight) skill on Agensi teaches Claude Code, Codex, Cursor and other agents to run it for you. It lists the passes you can really see, writes a calendar file with a reminder before each one, draws a printable sky chart, and needs only Python. It is free, and also in [skill/](skill) here: copy that folder into your agent's skills folder (for Claude Code, `~/.claude/skills/satellite-pass-predictor-see-the-iss-tonight`). Also on [Payhip](https://payhip.com/b/LowJd), [Gumroad](https://iustinprodan.gumroad.com/l/dypbo) and [AgentAlley](https://agentalley.io/item/?slug=orbit-see-when-the-iss-passes-over-you).

Satellite tracking and pass prediction, built around an SGP4/SDP4 propagator written from scratch.

- **C++ (`core/`)**: SGP4/SDP4 (near-earth and deep-space, including the 12- and 24-hour resonances and the Lyddane fix), the TEME → ECEF → geodetic → azimuth/elevation chain, the sun and the earth's shadow, a pass finder, and a reader for NASA's CCSDS OEM ephemerides. One CLI, `orbit`, exposes all of it.
- **Go (`api/`)**: an HTTP API for positions, ground tracks and visible passes from any place, for space stations, weather satellites and Starlink. Element sets come from CelesTrak and are refreshed at most once every two hours. The API also serves the web app.
- **Python (`eval/`)**: validation against the published test vectors of *Revisiting Spacetrack Report #3* (Vallado, Crawford, Hujsak, Kelso, AIAA 2006-6753), a comparison with NASA's own ISS ephemeris, and a study of how prediction error grows as element sets age.
- **TypeScript (`web/`)**: a Three.js globe with every satellite of a group moving in real time, the selected satellite's orbit, the sunlit hemisphere, a sky map for your location and the list of upcoming passes.

![TLE vs NASA ephemeris](docs/nasa.png)

## Results

### 1. Reference vectors: largest error 0.08 mm

`python -m orbit_eval.vallado` runs `orbit verify` on the 33 test cases of `SGP4-VER.TLE` (in AFSPC-compatible mode `a`, the one the references were made in). It compares every state with the paper's reference output.

| Reference | Points matched | Missing | Median position difference | Largest position difference |
|---|---|---|---|---|
| C++ reference ephemerides (32 `.e` files) | 640 | 0 | 0 mm | **0.036 mm** |
| FORTRAN reference output (`tforverf.out`, 33 cases) | 666 | 0 | 0 mm | **0.081 mm** |

The references print positions with 8 decimals of a kilometre (0.01 mm), so "0" means the same digits. The test set includes cases that are designed to fail, and Orbit stops at the same point with the same error code:
- 20413, 28872 and 29141 decay (error 6);
- the eccentricity of 22312 and 28350 leaves the valid range (error 1);
- 33333's semi-latus rectum becomes negative (error 4);
- 33334's perturbed eccentricity is invalid at its epoch (error 3).

One reference point is excluded, and the reason is documented. The single state in `33334.e` is a copy of the last state of case 33333. The reference driver prints its buffer without checking the propagator's error, and this element set fails at its epoch.

Improved mode `i` agrees everywhere except 23599, where it differs by up to 0.96 km. This is expected: 23599 is the case where the AFSPC sidereal-time polynomial matters, and the references were generated in mode `a`.

### 2. Passes compared with an independent source: NASA's ISS ephemeris

NASA's trajectory operations office publishes the ISS trajectory as EME2000 state vectors every 4 minutes for about 15 days, including planned manoeuvres. It does not depend on SGP4 or on TLEs. `python -m orbit_eval.nasa` does two things:
- it propagates CelesTrak's ISS element set (epoch 2026-11-10 04:12 UTC) over the whole ephemeris span;
- it computes passes over eight cities on six continents (Bucharest, London, New York, Tokyo, Sydney, Cape Town, São Paulo, Singapore) at elevation ≥ 10°, both from the TLE and from NASA's ephemeris (8-point Lagrange interpolation, J2000 → ECEF with IAU-76/80 precession and nutation).

The time difference below is the largest of the rise, culmination and set differences of each pass. The elevation difference is the difference in maximum elevation.

| Days from the TLE epoch | Passes | Median time difference | Largest time difference | Median elevation difference | Largest elevation difference |
|---|---|---|---|---|---|
| −1 to 1 | 59 | 0.09 s | 0.24 s | 0.005° | 0.05° |
| 1 to 3 | 68 | 0.09 s | 0.17 s | 0.011° | 0.08° |
| 3 to 7 | 138 | 0.11 s | 0.31 s | 0.021° | 0.20° |
| 7 to 14 | 241 | 2.8 s | 7.5 s | 0.063° | 0.77° |
| 14 to 15 | 5 | 7.5 s | 7.7 s | 0.18° | 0.33° |

511 passes were matched. One pass, at a grazing 10° elevation, appears in only one of the two lists.

Over the first six days the position difference stays between 0.4 and 1.5 km. On day 7 it begins to grow: 3 km, then 20 km by day 10, then 54 km by day 14. Almost all of the growth is along-track.

The bend in the curve (left panel) is consistent with a planned trajectory change in NASA's prediction that the older TLE cannot know about. The OEM header does not list the manoeuvres, though, so this is an inference, not a confirmed fact.

For seeing the ISS, a week-old element set is still good to a fraction of a second. Two weeks out, it is off by several seconds.

### 3. Error growth with TLE age

`python -m orbit_eval.aging` uses the full element set history from Jonathan McDowell's archive. It looks at three satellites at different altitudes, in years where the archive has at least one element set per day.

For every element set F it takes the one published N days earlier (N = 1, 3, 7, 14, ±0.5 day), propagates that one to F's epoch, and compares it with F. The fresh element set stands in for the truth.

Median position error:

| Satellite (years) | Element sets | 1 day | 3 days | 7 days | 14 days |
|---|---|---|---|---|---|
| ISS, ~380 km (2003–04) | 2769 | 2.8 km | 15.9 km | 80 km | 369 km |
| Hubble, ~590 km (1996–97) | 826 | 0.23 km | 0.69 km | 2.0 km | 5.4 km |
| NOAA 15, ~810 km (1999) | 540 | 0.23 km | 0.72 km | 2.3 km | 7.3 km |

![Error vs TLE age](docs/aging.png)

The radial, along-track and cross-track components are all in `results/aging.json`. Nearly all of the error is along-track: an error in the drag estimate shows up as the satellite arriving early or late, and that timing error grows faster than the age itself. From 1 to 14 days the error grows 23-fold for Hubble, 31-fold for NOAA 15 and 130-fold for the ISS.

The ISS in 2003–04 is the worst case:
- it was low and heavily affected by drag;
- it was reboosted often, and an old element set knows nothing of a reboost (the 90th percentile at 14 days is 3700 km);
- at the time, element sets were published several times a day around manoeuvres.

Hubble and NOAA 15 fly higher and are not manoeuvred, so a two-week-old element set is still within about 5–7 km. These figures come from those years. Drag depends on the solar cycle, and the current ISS orbits higher.

### Speed

Measured with `orbit` on one core, including process start-up (about 0.1 s on Windows):
- positions of all 10,621 Starlink satellites: 0.26 s (1.6 MB of JSON);
- 24 hours of passes over one place for the 73 weather satellites (197 passes): 0.22 s.

## From an AI agent: when to see a satellite

An AI agent (Claude Code, Codex, Cursor and others) can tell you what the ISS is, but not when it
crosses your sky tonight: that takes current element sets and an SGP4 propagator. `sky` gives it
both and answers in JSON.

```bash
bin/sky find hubble                                   # catalog numbers by name, with element-set ages
bin/sky passes --lat 44.43 --lon 26.10 --catnr 25544 --tz Europe/Bucharest --visible-only
bin/sky passes --lat 51.5 --lon -0.13 --group visual --hours 12 --tz Europe/London --visible-only
bin/sky where --catnr 25544                           # where it is now
```

What `sky passes` adds to `orbit passes`:
- **Current element sets.** It downloads them from CelesTrak by catalog number, name or group,
  and keeps them for two hours, as CelesTrak asks.
- **Local times and directions.** Rise, highest point and set come with local times and compass
  directions (NW, SSE).
- **When you can actually see it.** `seen_from` and `seen_to` are when the satellite enters and
  leaves view, where, and how high it gets in between.
- **Whether it is worth going outside.** `worth_looking` is true only when the satellite is in
  sunlight against a dark sky while it is at least 10° up (or `--min-el`).
- **Accuracy.** Each element set's age comes with what it means for the times, from section 2:
  about a second for a week-old set, several seconds at two weeks.

The pass finder records the visible part from its path samples, about 10 s apart. The ISS over
Bucharest on 10 November 2026 shows why this matters: the 20:19 pass climbs to 56°, and it is
"visible" too, but only for a few seconds at 0.6° above the horizon, before the satellite enters
the earth's shadow. `sky` reports it as not worth looking.

The [releases](https://github.com/YUStulinu/Orbit/releases) hold `orbit` and `sky` for Linux,
Windows and macOS: nothing to build or install. The skill that teaches an agent to use them is on
[Agensi](https://agensi.io/skills/satellite-pass-predictor-see-the-iss-tonight).

## Running it

Requirements: CMake and a C++17 compiler, Go 1.22+, Python 3.11+ (numpy, matplotlib, pytest), and Node 20+.

```bash
cmake -S . -B build && cmake --build build --config Release
```

```bash
python -m venv .venv && .venv/Scripts/pip install -r eval/requirements.txt
```

```bash
cd eval && ../.venv/Scripts/python -m orbit_eval.fetch
```

```bash
cd eval && ../.venv/Scripts/python -m orbit_eval.vallado && ../.venv/Scripts/python -m orbit_eval.nasa && ../.venv/Scripts/python -m orbit_eval.aging
```

```bash
cd web && npm install && npm run build
```

```bash
cd api && go run .
```

Then open http://127.0.0.1:8095. `go run . -offline` uses the element sets already in `data/tle` without downloading anything. For development, run `npm run dev` in `web/`; it proxies `/api` to the Go server.

On Linux the paths are `.venv/bin/...`, and the binary is `build/orbit` instead of `build/Release/orbit.exe`. Both the API and the scripts look in both places.

### CLI

```
orbit verify SGP4-VER.TLE [--mode a|i]          reference test format (minutes, TEME km, km/s)
orbit propagate FILE --catnr N --start ISO --minutes M --step S [--frame teme|ecef]
orbit positions FILE --start ISO                JSON: earth-fixed state and lat/lon/alt of every satellite
orbit track FILE --catnr N --start ISO --minutes M --step S
orbit passes FILE --lat D --lon D [--alt-m M] --start ISO --hours H --min-el D [--catnr N,M]
                                                (visible passes also give visible_from/visible_to and visible_max_el)
orbit oem-passes OEMFILE ... / orbit oem-ecef OEMFILE ...   the same from a CCSDS OEM ephemeris
orbit pairs FILE PAIRS                          TEME states of two element sets at one time (for aging)
```

### API

| Endpoint | Returns |
|---|---|
| `GET /api/groups` | satellites per group (`stations`, `weather`, `starlink`) |
| `GET /api/satellites?group=` | catalog numbers and names |
| `GET /api/positions?group=[&time=RFC3339]` | earth-fixed position and velocity, latitude, longitude and altitude of every satellite |
| `GET /api/track?group=&catnr=[&minutes=100]` | ground track, one point a minute |
| `GET /api/passes?lat=&lon=[&alt=m][&hours=24][&min_el=10]&group=[&catnr=N,M]` | passes with rise, culmination and set times, azimuths, maximum elevation, sky path and optical visibility |

Parameters are range-checked. For `starlink`, passes require `catnr`. A pass counts as **visible** when, at some point of it, the satellite is in sunlight and the sun is more than 6° below the observer's horizon.

## How it works

- **SGP4/SDP4** follows the 2006 revision by Vallado et al.:
  - WGS-72 constants;
  - recovery of the Brouwer mean motion;
  - secular drag and gravity terms;
  - for periods ≥ 225 minutes, the deep-space lunar–solar terms (`dscom`, `dpper` with the Lyddane modification, `dsinit`, and `dspace` integrating the resonance terms in 720-minute steps);
  - Kepler's equation and the short-period terms;
  - the same error codes as the reference.
- **Frames**:
  - TEME → ECEF uses GMST (IAU-82);
  - J2000 → ECEF, for NASA's ephemeris, uses IAU-76 precession, the 20 largest IAU-80 nutation terms and GAST;
  - geodetic coordinates are iterative on WGS-84;
  - look angles use the topocentric SEZ frame.
- **Passes**:
  - the elevation is sampled at a step of 1/200 of the orbital period (10–60 s);
  - every crossing of the minimum elevation is refined by bisection to 0.05 s, and culmination by golden-section search to 0.1 s;
  - the sky path is sampled about every 10 s;
  - sun: low-precision solar coordinates and a cylindrical earth shadow.
- **Globe**:
  - positions are fetched every 20 s and moved along their earth-fixed velocity between fetches (for a low orbit, the straight-line error after 20 s is under 2 km, a fraction of a pixel at globe scale);
  - the sun's direction lights the earth, so the terminator is where it really is;
  - the selected satellite's track is drawn earth-fixed, so for a low orbit it drifts west as the earth turns;
  - coastlines are Natural Earth's 1:110m (public domain).

## Limitations

- UT1 is taken as UTC (|UT1 − UTC| < 0.9 s, about 0.4 km at the equator), and polar motion is ignored. This is standard for TLE work, because SGP4's own error is far larger.
- Nutation for NASA's ephemeris uses 20 terms (about 0.1″, a few metres at the ISS). The earth's shadow is a cylinder with no penumbra, so visibility at the shadow's edge can be off by a few seconds.
- The aging study uses the next element set as the truth, so it includes that set's own error (hundreds of metres for these satellites). It uses older years, chosen because the archive is dense there, so the numbers describe those orbits and that point in the solar cycle.
- NASA's ephemeris is itself a prediction. Far from its start it can differ from where the ISS really goes.
- The API runs the C++ CLI as a subprocess for each request. That is simple and fast enough here (about 0.1–0.3 s), but it is not built for heavy traffic.

## Tests

```bash
ctest --test-dir build -C Release
```

```bash
cd api && go test ./...
```

```bash
cd eval && ../.venv/Scripts/python -m pytest -q tests
```

```bash
cd web && npm test
```

What each suite covers:
- **C++**: TLE parsing, the reference states of case 5 at 0 and 4320 minutes, a deep-space case, the geodetic round trip, look angles, the sun at the equinox, the shadow, pass ordering, and the visible part of the ISS's passes over Bucharest (inside the pass; some passes lit only near the horizon).
- **Go (`sky`)**: compass directions, TLE epochs, the cache (reuse, an old copy kept when CelesTrak is unreachable, "No GP data found"), and which passes are worth looking at.
- **Go**: the two-hour cache, keeping the old file when a download fails, every endpoint against the real binary, and parameter validation. There is no network access; the fetcher is faked.
- **Python**: epoch decoding, the radial/along/cross split, the reference reader, and the full millimetre check when the data is present.
- **Web**: GMST against Vallado's example, look angles, the sun's position at the equinox, the solstice and noon, the sky projection, and extrapolation.

CI builds and tests everything on Ubuntu and Windows. The release
([.github/workflows/release.yml](.github/workflows/release.yml)) builds `orbit` and `sky` for
Linux, Windows and macOS. It then asks each unpacked archive, outside the repository, when the ISS
passes over Bucharest, using the element set in [samples/](samples/), and checks the answer. It downloads the reference vectors from CelesTrak and fails if any point differs by 1 mm or more.

## Data

| Source | Use |
|---|---|
| [AIAA 2006-6753 companion files](https://celestrak.org/publications/AIAA/2006-6753/) | test cases and reference output (data files only) |
| [CelesTrak GP](https://celestrak.org/NORAD/elements/) | current element sets |
| [Jonathan McDowell's TLE archive](https://planet4589.org/space/elements/) | historical element sets |
| [NASA ISS trajectory data](https://nasa-public-data.s3.amazonaws.com/iss-coords/current/ISS_OEM/ISS.OEM_J2K_EPH.txt) | ISS ephemeris (CCSDS OEM) |
| [Natural Earth](https://www.naturalearthdata.com/) | coastlines |

## License

MIT

---

[Commit history](https://github.com/YUStulinu/Orbit/commits/main/) · [Contributors](https://github.com/YUStulinu/Orbit/graphs/contributors)
