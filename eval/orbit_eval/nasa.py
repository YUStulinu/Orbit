"""The ISS from a CelesTrak element set compared with NASA's own ephemeris.

    python -m orbit_eval.nasa

NASA's trajectory operations office publishes the ISS ephemeris (EME2000 state vectors every 4
minutes for about 15 days, including planned manoeuvres). It is independent of SGP4 and of the
TLE. Two comparisons over its whole span:

1. Position: the TLE propagated with Orbit's SGP4 vs the NASA ephemeris, both earth-fixed,
   every 10 minutes; the difference split into radial, along-track and cross-track.
2. Passes over eight cities on six continents (elevation >= 10 deg): passes from the TLE matched
   with passes computed from the NASA ephemeris; differences in rise, culmination and set
   times and in maximum elevation, by days since the TLE epoch.

Writes results/nasa.json and docs/nasa.png.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
EXE = ".exe" if sys.platform == "win32" else ""
ORBIT = next((p for p in [ROOT / "build" / "Release" / f"orbit{EXE}", ROOT / "build" / f"orbit{EXE}"] if p.exists()), None)
OEM = ROOT / "data" / "nasa" / "ISS.OEM_J2K_EPH.txt"
TLE = ROOT / "data" / "tle" / "stations.txt"
CITIES = {
    "Bucharest": (44.43, 26.10), "London": (51.51, -0.13), "New York": (40.71, -74.01), "Tokyo": (35.68, 139.69),
    "Sydney": (-33.87, 151.21), "Cape Town": (-33.92, 18.42), "Sao Paulo": (-23.55, -46.63), "Singapore": (1.35, 103.82),
}


def run(*args) -> str:
    return subprocess.run([str(ORBIT), *map(str, args)], capture_output=True, text=True, check=True).stdout


def oem_span() -> tuple[str, float]:
    start = stop = None
    for line in OEM.read_text().splitlines():
        if line.startswith("START_TIME"):
            start = line.split("=")[1].strip()
        if line.startswith("STOP_TIME"):
            stop = line.split("=")[1].strip()
    from datetime import datetime

    a, b = datetime.fromisoformat(start), datetime.fromisoformat(stop)
    return start, (b - a).total_seconds() / 3600.0


def tle_epoch_jd() -> float:
    lines = TLE.read_text().splitlines()
    l1 = next(x for x in lines if x.startswith("1 25544"))
    yy, days = int(l1[18:20]), float(l1[20:32])
    year = 2000 + yy if yy < 57 else 1900 + yy
    jd_jan0 = 367 * year - int(7 * (year + int(10 / 12)) / 4) + int(275 / 9) + 1 + 1721013.5 - 1  # 0h January 1, minus a day
    return jd_jan0 + days


def ric(r_ref: np.ndarray, v_ref: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Components of d in the radial / in-track / cross-track frame of (r_ref, v_ref)."""
    rh = r_ref / np.linalg.norm(r_ref, axis=1, keepdims=True)
    ch = np.cross(r_ref, v_ref)
    ch /= np.linalg.norm(ch, axis=1, keepdims=True)
    ih = np.cross(ch, rh)
    return np.stack([(d * rh).sum(1), (d * ih).sum(1), (d * ch).sum(1)], axis=1)


def main():
    start, hours = oem_span()
    epoch = tle_epoch_jd()
    minutes = int(hours * 60) - 10
    # 1. Positions, earth-fixed, every 10 minutes.
    tle_rows = np.array([[float(x) for x in l.split()[1:8]] for l in run("propagate", TLE, "--catnr", 25544, "--start", start, "--minutes", minutes, "--step", 10, "--frame", "ecef").splitlines()])
    oem_rows = np.array([[float(x) for x in l.split()] for l in run("oem-ecef", OEM, "--start", start, "--minutes", minutes, "--step", 10).splitlines()])
    n = min(len(tle_rows), len(oem_rows))
    jd = tle_rows[:n, 0]
    d = tle_rows[:n, 1:4] - oem_rows[:n, 1:4]
    # Velocity of the NASA trajectory by finite differences, for the RIC frame (earth-fixed is fine for the split).
    v_ref = np.gradient(oem_rows[:n, 1:4], axis=0)
    comp = ric(oem_rows[:n, 1:4], v_ref, d)
    days = jd - epoch
    total = np.linalg.norm(d, axis=1)
    by_day = {}
    for k in range(int(np.floor(days.min())), int(np.ceil(days.max()))):
        m = (days >= k) & (days < k + 1)
        if m.any():
            by_day[k] = {"median_km": round(float(np.median(total[m])), 3), "max_km": round(float(total[m].max()), 3)}

    # 2. Passes over the cities.
    passes = []
    for city, (lat, lon) in CITIES.items():
        a = json.loads(run("passes", TLE, "--catnr", 25544, "--lat", lat, "--lon", lon, "--start", start, "--hours", hours - 0.5, "--min-el", 10))
        b = json.loads(run("oem-passes", OEM, "--lat", lat, "--lon", lon, "--start", start, "--hours", hours - 0.5, "--min-el", 10))
        used = set()
        for p in b:
            best = min(range(len(a)), key=lambda i: abs(a[i]["culminate_jd"] - p["culminate_jd"]), default=None)
            if best is None or best in used or abs(a[best]["culminate_jd"] - p["culminate_jd"]) * 86400 > 600:
                passes.append({"city": city, "matched": False, "days": p["culminate_jd"] - epoch, "max_el": p["max_el"]})
                continue
            used.add(best)
            q = a[best]
            passes.append({"city": city, "matched": True, "days": p["culminate_jd"] - epoch,
                           "rise_s": (q["rise_jd"] - p["rise_jd"]) * 86400, "culminate_s": (q["culminate_jd"] - p["culminate_jd"]) * 86400,
                           "set_s": (q["set_jd"] - p["set_jd"]) * 86400, "max_el_diff": q["max_el"] - p["max_el"], "max_el": p["max_el"]})
        for i, q in enumerate(a):
            if i not in used:
                passes.append({"city": city, "matched": False, "extra_in_tle": True, "days": q["culminate_jd"] - epoch, "max_el": q["max_el"]})
    matched = [p for p in passes if p["matched"]]
    windows = [(-1, 1), (1, 3), (3, 7), (7, 14), (14, 16)]
    by_window = {}
    for lo, hi in windows:
        sel = [p for p in matched if lo <= p["days"] < hi]
        if not sel:
            continue
        err = np.array([max(abs(p["rise_s"]), abs(p["set_s"]), abs(p["culminate_s"])) for p in sel])
        el = np.array([abs(p["max_el_diff"]) for p in sel])
        unmatched = [p for p in passes if not p["matched"] and lo <= p["days"] < hi]
        by_window[f"{lo}..{hi} days"] = {"passes": len(sel), "unmatched": len(unmatched), "time_error_median_s": round(float(np.median(err)), 2),
                                        "time_error_max_s": round(float(err.max()), 2), "max_el_error_median_deg": round(float(np.median(el)), 3),
                                        "max_el_error_max_deg": round(float(el.max()), 3)}
    out = {"tle_epoch_jd": epoch, "oem_start": start, "oem_hours": hours, "position_by_day": by_day,
           "passes_by_age": by_window, "passes_total": len(matched), "passes_unmatched": sum(not p["matched"] for p in passes)}
    print(json.dumps({k: v for k, v in out.items() if k != "position_by_day"}, indent=1))
    print("position difference by day since the TLE epoch:", by_day)
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "nasa.json").write_text(json.dumps(out, indent=1))
    plot(days, total, comp, matched)


def plot(days, total, comp, matched):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    ax[0].plot(days, total, color="#2a78d6", lw=1.8, label="total")
    ax[0].plot(days, np.abs(comp[:, 1]), color="#eb6834", lw=1, label="along-track")
    ax[0].plot(days, np.abs(comp[:, 0]), color="#1baf7a", lw=1, label="radial")
    ax[0].set(yscale="log", xlabel="days since the TLE epoch", ylabel="km")
    ax[0].set_title("ISS: TLE + SGP4 vs NASA's ephemeris", loc="left", fontsize=11)
    ax[0].legend(frameon=False, fontsize=9)
    d = np.array([p["days"] for p in matched])
    e = np.array([max(abs(p["rise_s"]), abs(p["set_s"]), abs(p["culminate_s"])) for p in matched])
    ax[1].scatter(d, e, s=12, color="#2a78d6")
    ax[1].set(yscale="log", xlabel="days since the TLE epoch", ylabel="largest of rise / culmination / set difference (s)")
    ax[1].set_title("Passes over 8 cities: TLE prediction vs NASA ephemeris", loc="left", fontsize=11)
    for a in ax:
        a.grid(alpha=0.25, which="both")
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    fig.tight_layout()
    (ROOT / "docs").mkdir(exist_ok=True)
    fig.savefig(ROOT / "docs" / "nasa.png", dpi=130)


if __name__ == "__main__":
    main()
