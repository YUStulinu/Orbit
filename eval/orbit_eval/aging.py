"""How the error grows as a TLE gets older.

    python -m orbit_eval.aging

For each satellite in data/history/ and each element set F (the "fresh" one) in a window where
the archive is dense, the element set published closest to N days before F (N = 1, 3, 7, 14,
within half a day) is propagated to F's epoch and compared with F at its own epoch. The fresh
element set stands in for the truth: at its epoch it is the best estimate available, so the
difference measures what an N-day-old element set gets wrong. Differences are split into
radial, along-track and cross-track components (in F's frame).

Writes results/aging.json and docs/aging.png.
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
EXE = ".exe" if sys.platform == "win32" else ""
ORBIT = next((p for p in [ROOT / "build" / "Release" / f"orbit{EXE}", ROOT / "build" / f"orbit{EXE}"] if p.exists()), None)
AGES = [1, 3, 7, 14]
# (catalog number, name, first year, last year): windows where the archive has element sets
# at least daily.
SATS = [(25544, "ISS (~380 km)", 2003, 2004), (20580, "Hubble (~590 km)", 1996, 1997), (25338, "NOAA 15 (~810 km)", 1999, 1999)]


def epoch_jd(l1: str) -> float:
    yy, days = int(l1[18:20]), float(l1[20:32])
    year = 2000 + yy if yy < 57 else 1900 + yy
    a = (14 - 1) // 12
    y, m = year + 4800 - a, 1 + 12 * a - 3
    jdn = 1 + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400 - 32045  # January 1
    return jdn - 0.5 + days - 1.0


def read_history(path: Path, y0: int, y1: int) -> list[tuple[float, str, str]]:
    lines = path.read_text().splitlines()
    out = {}
    for i in range(len(lines) - 1):
        l1, l2 = lines[i], lines[i + 1]
        if l1.startswith("1 ") and l2.startswith("2 ") and len(l1) >= 64 and len(l2) >= 63:
            jd = epoch_jd(l1)
            year = 2000 + int(l1[18:20]) if int(l1[18:20]) < 57 else 1900 + int(l1[18:20])
            if y0 <= year <= y1:
                out[round(jd, 6)] = (jd, l1[:69], l2[:69])
    return [out[k] for k in sorted(out)]


def ric(r: np.ndarray, v: np.ndarray, d: np.ndarray) -> np.ndarray:
    rh = r / np.linalg.norm(r, axis=1, keepdims=True)
    ch = np.cross(r, v)
    ch /= np.linalg.norm(ch, axis=1, keepdims=True)
    ih = np.cross(ch, rh)
    return np.stack([(d * rh).sum(1), (d * ih).sum(1), (d * ch).sum(1)], axis=1)


def analyse(cat: int, y0: int, y1: int) -> dict:
    tles = read_history(ROOT / "data" / "history" / f"{cat}.txt", y0, y1)
    jds = np.array([t[0] for t in tles])
    with tempfile.TemporaryDirectory() as tmp:
        tle_path, pairs_path = Path(tmp) / "t.tle", Path(tmp) / "p.txt"
        tle_path.write_text("".join(f"{a}\n{b}\n" for _, a, b in tles))
        pairs = []
        for j, jd in enumerate(jds):
            for age in AGES:
                k = int(np.argmin(np.abs(jds - (jd - age))))
                if abs(jds[k] - (jd - age)) <= 0.5 and k != j:
                    pairs.append((k, j, jd, age))
        pairs_path.write_text("".join(f"{k} {j} {jd:.9f}\n" for k, j, jd, _ in pairs))
        out = subprocess.run([str(ORBIT), "pairs", str(tle_path), str(pairs_path)], capture_output=True, text=True, check=True).stdout
    rows = [l.split() for l in out.splitlines()]
    res = {"element_sets": len(tles), "median_gap_days": round(float(np.median(np.diff(jds))), 2), "ages": {}}
    for age in AGES:
        sel = [(p, r) for p, r in zip(pairs, rows) if p[3] == age and r[2] != "error"]
        if not sel:
            continue
        a = np.array([[float(x) for x in r[2:8]] for _, r in sel])
        b = np.array([[float(x) for x in r[8:14]] for _, r in sel])
        d = a[:, :3] - b[:, :3]
        c = np.abs(ric(b[:, :3], b[:, 3:], d))
        tot = np.linalg.norm(d, axis=1)
        res["ages"][age] = {
            "pairs": len(sel),
            "total_km": {"median": round(float(np.median(tot)), 3), "p10": round(float(np.percentile(tot, 10)), 3), "p90": round(float(np.percentile(tot, 90)), 3)},
            "radial_km_median": round(float(np.median(c[:, 0])), 3),
            "along_km_median": round(float(np.median(c[:, 1])), 3),
            "cross_km_median": round(float(np.median(c[:, 2])), 3),
        }
    return res


def main():
    out = {}
    for cat, name, y0, y1 in SATS:
        r = analyse(cat, y0, y1)
        r["name"], r["years"] = name, f"{y0}-{y1}" if y0 != y1 else str(y0)
        out[cat] = r
        print(f"{name}: {r['element_sets']} element sets {y0}-{y1}, median gap {r['median_gap_days']} d")
        for age, a in r["ages"].items():
            print(f"   {age:2d} d: {a['pairs']:5d} pairs, total median {a['total_km']['median']} km (p10 {a['total_km']['p10']}, p90 {a['total_km']['p90']}); "
                  f"along {a['along_km_median']}, radial {a['radial_km_median']}, cross {a['cross_km_median']}")
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "aging.json").write_text(json.dumps(out, indent=1))
    plot(out)


def plot(out: dict):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = ["#2a78d6", "#eb6834", "#1baf7a"]
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    for (cat, r), c in zip(out.items(), colors):
        ages = [a for a in AGES if a in r["ages"]]
        med = [r["ages"][a]["total_km"]["median"] for a in ages]
        lo = [r["ages"][a]["total_km"]["p10"] for a in ages]
        hi = [r["ages"][a]["total_km"]["p90"] for a in ages]
        ax.plot(ages, med, marker="o", color=c, lw=2, label=f"{r['name']}, {r['years']}")
        ax.fill_between(ages, lo, hi, color=c, alpha=0.12)
    ax.set(xscale="log", yscale="log", xlabel="age of the element set (days)", ylabel="position error vs a fresh TLE (km)")
    ax.set_xticks(AGES, [str(a) for a in AGES])
    ax.set_title("Error of an old TLE propagated to the epoch of a new one (median, 10-90%)", loc="left", fontsize=10.5)
    ax.grid(alpha=0.25, which="both")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    (ROOT / "docs").mkdir(exist_ok=True)
    fig.savefig(ROOT / "docs" / "aging.png", dpi=130)


if __name__ == "__main__":
    main()
