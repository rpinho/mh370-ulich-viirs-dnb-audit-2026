#!/usr/bin/env python3
"""Fetch raw NASA LAADS Suomi-NPP VIIRS DNB (VNP02DNB + VNP03DNB) granules
for 2014-03-07 18:54 UTC (target) and >=12 comparison nights covering
(5.3686 N, 94.1292 E). Logs SHA-256 checksums to data/metadata/manifest.json.
Does NOT inspect or print any radiance/pixel values (blinding preserved).
"""

import hashlib
import json
import os
import pathlib
import subprocess
import sys
import urllib.request
from datetime import datetime, timezone

ROOT = pathlib.Path(__file__).resolve().parent.parent
LAADS_DIR = ROOT / "data" / "laads"
META_DIR = ROOT / "data" / "metadata"
TOKEN_PATH = pathlib.Path.home() / ".config" / "earthdata" / "token"

TARGET_LAT = 5.3686
TARGET_LON = 94.1292

# 1 target night (2014-03-07, DOY 066) + 14 comparison nights around New Moon (Mar 1)
# covering 2014-02-24 to 2014-03-13
TEMPORAL_START = "2014-02-24T00:00:00Z"
TEMPORAL_END = "2014-03-13T23:59:59Z"


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cmr_query(short_name: str):
    url = (
        f"https://cmr.earthdata.nasa.gov/search/granules.json"
        f"?short_name={short_name}&version=2"
        f"&temporal={TEMPORAL_START},{TEMPORAL_END}"
        f"&point={TARGET_LON},{TARGET_LAT}&page_size=100"
    )
    req = urllib.request.Request(url, headers={"User-Agent": "mh370-viirs-audit/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    out = {}
    for e in data.get("feed", {}).get("entry", []):
        if e.get("day_night_flag") != "NIGHT":
            continue
        links = [l["href"] for l in e.get("links", []) if l.get("rel", "").endswith("/data#")]
        if not links:
            continue
        href = links[0]
        fname = href.split("/")[-1]
        # Key by AYYYYDDD.HHMM
        parts = fname.split(".")
        key = f"{parts[1]}.{parts[2]}"
        out[key] = {
            "granule_id": key,
            "filename": fname,
            "url": href,
            "time_start": e.get("time_start"),
            "time_end": e.get("time_end"),
        }
    return out


def download_file(url: str, dest: pathlib.Path, token: str):
    if dest.exists() and dest.stat().st_size > 100_000:
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl",
        "-sSL",
        "--fail",
        "--retry",
        "3",
        "-H",
        f"Authorization: Bearer {token}",
        "-o",
        str(tmp),
        url,
    ]
    subprocess.run(cmd, check=True)
    if tmp.stat().st_size < 100_000:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"Downloaded file too small: {dest.name}")
    tmp.rename(dest)


def main():
    LAADS_DIR.mkdir(parents=True, exist_ok=True)
    META_DIR.mkdir(parents=True, exist_ok=True)
    token = TOKEN_PATH.read_text().strip()
    if not token:
        sys.exit("Missing Earthdata token")

    dnb = cmr_query("VNP02DNB")
    geo = cmr_query("VNP03DNB")
    common_keys = sorted(set(dnb.keys()) & set(geo.keys()))

    # Keep at most 1 pass per date (the one closest to 18:54 UTC), ensuring 2014066.1854 is included
    by_day = {}
    for k in common_keys:
        day, hhmm = k.split(".")
        hh, mm = int(hhmm[:2]), int(hhmm[2:])
        mins = hh * 60 + mm
        dist = abs(mins - (18 * 60 + 54))
        if day not in by_day or dist < by_day[day][0]:
            by_day[day] = (dist, k)
    selected = sorted([v[1] for v in by_day.values()])
    print(f"Selected {len(selected)} nights (1 target + {len(selected)-1} comparison nights):")
    for k in selected:
        print(f"  {k}  ({dnb[k]['time_start']})")

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_granule": "A2014066.1854",
        "target_claim": {
            "lat": TARGET_LAT,
            "lon": TARGET_LON,
            "utc": "2014-03-07T18:55:37Z",
            "source": "https://changingtimes.substack.com/p/mystery-point-of-light-found-in-weather",
        },
        "files": [],
    }

    for k in selected:
        for prod, rec in [("VNP02DNB", dnb[k]), ("VNP03DNB", geo[k])]:
            dest = LAADS_DIR / rec["filename"]
            print(f"Fetching {rec['filename']}...", flush=True)
            download_file(rec["url"], dest, token)
            manifest["files"].append(
                {
                    "product": prod,
                    "granule_id": k,
                    "is_target": (k == "A2014066.1854"),
                    "filename": rec["filename"],
                    "url": rec["url"],
                    "time_start": rec["time_start"],
                    "size_bytes": dest.stat().st_size,
                    "sha256": sha256_file(dest),
                }
            )

    # Also log existing VNP02MOD/VNP03MOD and aux files
    for extra in sorted(LAADS_DIR.glob("VNP0*MOD*.nc")):
        manifest["files"].append(
            {
                "product": extra.name.split(".")[0],
                "granule_id": "A2014066.1854",
                "is_target": True,
                "filename": extra.name,
                "size_bytes": extra.stat().st_size,
                "sha256": sha256_file(extra),
            }
        )
    for aux in sorted((ROOT / "data" / "aux").glob("*")):
        manifest["files"].append(
            {
                "product": "AUX",
                "granule_id": "AUX",
                "is_target": False,
                "filename": aux.name,
                "size_bytes": aux.stat().st_size,
                "sha256": sha256_file(aux),
            }
        )

    out_path = META_DIR / "manifest.json"
    out_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote {out_path} with {len(manifest['files'])} files.")


if __name__ == "__main__":
    main()
