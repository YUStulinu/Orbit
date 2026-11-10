"""Downloads the data (all public, no account needed).

    python -m orbit_eval.fetch [--vallado-only]

- data/vallado/: the test cases and reference ephemerides of "Revisiting Spacetrack Report #3"
  (SGP4-VER.TLE, the reference C++ .e files, the FORTRAN tforverf.out), taken from the paper's
  companion archive on CelesTrak. Only these data files are kept; the archive's source code is
  not extracted.
- data/tle/: current element sets from CelesTrak's GP service (space stations, weather
  satellites, Starlink).
- data/history/: every element set of the ISS (25544), NOAA 15 (25338) and the Hubble Space
  Telescope (20580) from Jonathan McDowell's historical TLE archive (planet4589.org).
- data/nasa/: the ISS ephemeris NASA's trajectory operations office publishes (EME2000 state
  vectors every 4 minutes over about 15 days, including planned manoeuvres).
"""
from __future__ import annotations

import io
import os
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
UA = {"User-Agent": "orbit-project-fetch"}
# Natural Earth 1:110m coastlines (public domain), simplified into web/public/coastline.json for the globe.
COAST = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_coastline.geojson"

VALLADO_ZIP = "https://celestrak.org/publications/AIAA/2006-6753/AIAA-2006-6753.zip"
CELESTRAK = "https://celestrak.org/NORAD/elements/gp.php?GROUP={}&FORMAT=tle"
GROUPS = ["stations", "weather", "starlink"]
HISTORY = "https://planet4589.org/space/elements/{}/S{:05d}"
HISTORY_SATS = {25544: "ISS", 25338: "NOAA 15", 20580: "HST"}
NASA_OEM = "https://nasa-public-data.s3.amazonaws.com/iss-coords/current/ISS_OEM/ISS.OEM_J2K_EPH.txt"


def get(url: str) -> bytes:
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                return r.read()
        except OSError:
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"could not download {url}")


def fresh(path: Path, hours: float) -> bool:
    return path.exists() and time.time() - path.stat().st_mtime < hours * 3600


def main():
    (DATA / "vallado").mkdir(parents=True, exist_ok=True)
    if not (DATA / "vallado" / "SGP4-VER.TLE").exists():
        z = zipfile.ZipFile(io.BytesIO(get(VALLADO_ZIP)))
        for n in z.namelist():
            keep = n == "sgp4/cpp/testsgp4/TestSGP4/SGP4-VER.TLE" or (n.startswith("sgp4/cpp/testsgp4/TestSGP4/") and n.endswith(".e")) or n.endswith("tforverf.out")
            if keep:
                (DATA / "vallado" / os.path.basename(n)).write_bytes(z.read(n))
        print("vallado: test cases and reference ephemerides")
    if "--vallado-only" in sys.argv:  # what CI needs
        return
    (DATA / "tle").mkdir(exist_ok=True)
    for g in GROUPS:
        p = DATA / "tle" / f"{g}.txt"
        if not fresh(p, 2):  # CelesTrak asks clients not to download more often than every 2 hours
            p.write_bytes(get(CELESTRAK.format(g)))
        print(f"tle/{g}: {p.read_text().count(chr(10)) // 3} satellites")
    (DATA / "history").mkdir(exist_ok=True)
    for cat, name in HISTORY_SATS.items():
        p = DATA / "history" / f"{cat}.txt"
        if not p.exists():
            p.write_bytes(get(HISTORY.format(cat // 100 * 100, cat)))
        print(f"history/{cat} ({name}): {p.read_text().count(chr(10) + '1 ')} element sets")
    (DATA / "nasa").mkdir(exist_ok=True)
    p = DATA / "nasa" / "ISS.OEM_J2K_EPH.txt"
    if not p.exists():
        p.write_bytes(get(NASA_OEM))
    print("nasa: ISS ephemeris", p.stat().st_size // 1024, "KB")
    coast = ROOT / "web" / "public" / "coastline.json"
    if not coast.exists():
        import json

        lines = []
        for f in json.loads(get(COAST))["features"]:
            g = f["geometry"]
            for part in g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]:
                lines.append([[round(x, 2), round(y, 2)] for x, y in part])
        coast.parent.mkdir(parents=True, exist_ok=True)
        coast.write_text(json.dumps(lines, separators=(",", ":")))
    print("coastline:", coast.stat().st_size // 1024, "KB")


if __name__ == "__main__":
    main()
