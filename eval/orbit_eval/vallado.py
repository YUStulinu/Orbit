"""Compares `orbit verify` with the reference ephemerides published with "Revisiting Spacetrack
Report #3" (one .e file per test case, produced by the reference C++ implementation).

    python -m orbit_eval.vallado [--check]

Matches every reference point (time in seconds since epoch) with the computed one and reports
position and velocity differences; also checks that the computed run stops where the reference
stops (the test set includes element sets that decay or become invalid on purpose).

One reference point is excluded: the single state in 33334.e is a copy of the last state of the
previous case (33333). The reference test driver prints its output buffer without checking the
propagator's error, and this element set fails at the epoch (error 3, as it does here).

A second check uses tforverf.out, the output of the published FORTRAN version, case by case in
file order; it also covers the second run of case 20413, which has no .e file.
Writes results/vallado.json.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
VAL = ROOT / "data" / "vallado"
EXE = ".exe" if sys.platform == "win32" else ""
ORBIT = next((p for p in [ROOT / "build" / "Release" / f"orbit{EXE}", ROOT / "build" / f"orbit{EXE}"] if p.exists()), None)


def read_reference(path: Path) -> np.ndarray:
    rows = []
    inside = False
    for line in path.read_text().splitlines():
        if line.strip() == "EphemerisTimePosVel":
            inside = True
            continue
        if line.strip().startswith("END"):
            break
        if inside and line.strip():
            rows.append([float(x) for x in line.split()])
    return np.array(rows)


def run(mode: str = "a") -> dict[int, dict]:
    out = subprocess.run([str(ORBIT), "verify", str(VAL / "SGP4-VER.TLE"), "--mode", mode], capture_output=True, text=True, check=True).stdout
    got: dict[int, dict] = {}
    for line in out.splitlines():
        f = line.split()
        sat = int(f[0])
        d = got.setdefault(sat, {"points": {}, "error": None})
        if f[2] == "error":
            d["error"] = (float(f[1]), int(f[3]))
        else:
            d["points"][round(float(f[1]) * 60.0, 3)] = [float(x) for x in f[2:8]]
    return got


STALE = {(33334, 0.0)}  # (case, seconds): see the module docstring


def blocks_from_verify(mode: str) -> list[tuple[int, list[list[float]]]]:
    out = subprocess.run([str(ORBIT), "verify", str(VAL / "SGP4-VER.TLE"), "--mode", mode], capture_output=True, text=True, check=True).stdout
    blocks: list[tuple[int, list[list[float]]]] = []
    for line in out.splitlines():
        f = line.split()
        sat = int(f[0])
        if not blocks or blocks[-1][0] != sat:
            blocks.append((sat, []))
        if f[2] != "error":
            blocks[-1][1].append([float(x) for x in f[1:8]])
    return blocks


def compare_fortran(mode: str = "a") -> dict:
    """Against tforverf.out (FORTRAN version), case by case in order."""
    ref: list[tuple[int, list[list[float]]]] = []
    for line in (VAL / "tforverf.out").read_text().splitlines():
        f = line.split()
        if len(f) == 2 and f[1] == "xx":
            ref.append((int(f[0]), []))
        elif len(f) >= 7 and ref:
            ref[-1][1].append([float(x) for x in f[:7]])
    got = blocks_from_verify(mode)
    diffs, missing = [], 0
    for (sat, rows), (sat2, mine) in zip(ref, got):
        assert sat == sat2, (sat, sat2)
        mt = {round(r[0], 6): r for r in mine}
        for r in rows:
            m = mt.get(round(r[0], 6))
            if m is None:
                missing += 0 if (sat, r[0] * 60) in STALE else 1
                continue
            diffs.append(np.linalg.norm(np.array(m[1:4]) - np.array(r[1:4])) * 1e6)
    d = np.array(diffs)
    return {"cases": len(ref), "points": int(len(d)), "missing": missing, "position_mm_max": round(float(d.max()), 4),
            "position_mm_median": round(float(np.median(d)), 4)}


def compare(mode: str = "a") -> dict:
    got = run(mode)
    per_sat = {}
    all_dr, all_dv = [], []
    missing = 0
    for ref_path in sorted(VAL.glob("*.e")):
        sat = int(ref_path.stem)
        ref = read_reference(ref_path)
        g = got.get(sat, {"points": {}, "error": None})
        drs, dvs = [], []
        for row in ref:
            key = round(row[0], 3)
            if key not in g["points"]:
                if (sat, row[0]) not in STALE:
                    missing += 1
                continue
            p = np.array(g["points"][key])
            drs.append(np.linalg.norm(p[:3] - row[1:4]) * 1e6)  # mm
            dvs.append(np.linalg.norm(p[3:] - row[4:7]) * 1e6)  # mm/s
        extra = len(g["points"]) - len(drs)
        per_sat[sat] = {"points": len(ref), "matched": len(drs), "extra": extra, "max_mm": round(max(drs), 3) if drs else None,
                        "max_mm_per_s": round(max(dvs), 4) if dvs else None, "error": g["error"]}
        all_dr += drs
        all_dv += dvs
    a = np.array(all_dr)
    return {"mode": mode, "cases": len(per_sat), "points": int(len(a)), "missing": missing,
            "position_mm": {"median": round(float(np.median(a)), 4), "p99": round(float(np.percentile(a, 99)), 4), "max": round(float(a.max()), 4)},
            "velocity_mm_per_s": {"median": round(float(np.median(all_dv)), 5), "max": round(float(np.max(all_dv)), 5)},
            "per_satellite": per_sat}


def main():
    res = {m: compare(m) for m in ["a", "i"]}
    res["fortran_a"] = compare_fortran("a")
    print("against the FORTRAN output:", res["fortran_a"])
    for m, r in ((k, v) for k, v in res.items() if k in ("a", "i")):
        print(f"mode {m}: {r['points']} points in {r['cases']} cases, {r['missing']} missing; position error median {r['position_mm']['median']} mm, "
              f"max {r['position_mm']['max']} mm; velocity max {r['velocity_mm_per_s']['max']} mm/s")
        worst = sorted(r["per_satellite"].items(), key=lambda kv: -(kv[1]["max_mm"] or 0))[:5]
        for sat, d in worst:
            print(f"   {sat:5d}: max {d['max_mm']} mm over {d['matched']}/{d['points']} points, extra {d['extra']}, error {d['error']}")
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "vallado.json").write_text(json.dumps(res, indent=1))
    if "--check" in sys.argv:  # CI: every reference point reproduced to within a millimetre
        ok = res["a"]["missing"] == 0 and res["a"]["position_mm"]["max"] < 1.0
        ok = ok and res["fortran_a"]["missing"] == 0 and res["fortran_a"]["position_mm_max"] < 1.0
        print("check:", "passed" if ok else "FAILED")
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
