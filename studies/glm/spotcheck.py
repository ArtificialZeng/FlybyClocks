"""Read two public NASA event records, check NOAA files with netCDF4 only.
Default: offline, pulling sample coordinates from data/samples.json.gz.
Use --live to re-fetch detections and the alternative NOAA mirror. No writes.
"""

import gzip, hashlib, json, math, sys, urllib.request, csv
from pathlib import Path
from datetime import datetime
import netCDF4
import numpy as np

if not __debug__:
    raise SystemExit("Run without -O to keep validation enabled.")

root = Path(__file__).resolve().parent
cases = [
    ("62dc8452afd812387ec62aca", "G17", "20221880149"),
    ("64dbf527c417dd067aaa23ab", "G16", "20232171954"),
]


def get(url):
    with urllib.request.urlopen(url, timeout=45) as r:
        return r.read()


def check(key, sat, prefix, live):
    (row,) = [
        r
        for r in csv.DictReader(open(root / "data/files.csv"))
        if (sat + "_s" + prefix) in r["file"]
    ]
    if live:
        raw = get("https://neo-bolide.ndc.nasa.gov/service/event/" + key)
        (a,) = [
            a
            for a in json.loads(raw)["data"][0]["attachments"]
            if a["platformId"] == sat
        ]
        assert any(row["file"] in s for s in a["netCdfFilename"])
        pts = [
            (x["time"], *x["location"]["coordinates"], x["energy"])
            for x in a["geoData"]
        ]
        data = get(row["alternate"])
    else:
        saved = json.loads(
            gzip.decompress((root / "data/samples.json.gz").read_bytes())
        )
        (pts,) = [a["samples"] for a in saved[key] if a["platformId"] == sat]
        data = (root / "source" / row["file"]).read_bytes()
    assert hashlib.sha256(data).hexdigest() == row["sha256"]
    with netCDF4.Dataset("sample.nc", memory=data) as ds:
        assert ds.platform_ID == sat and ds.dataset_name == row["file"]
        lon, lat = ds["group_lon"][:], ds["group_lat"][:]
        clock = ds["group_time_offset"]
        assert clock.units.startswith("seconds since ")
        ms = 1000 * (
            datetime.fromisoformat(
                clock.units.split("since ")[1] + "+00:00"
            ).timestamp()
            + clock[:].astype(float)
        )
        energy = ds["group_energy"]
        assert energy._Unsigned == "true"
        standard = energy[:]
        energy.set_auto_maskandscale(False)
        storage = energy[:]
        ref = []
        public = []
        hit = set()
        for t, x, y, value in pts:
            (i,) = np.flatnonzero((lon == x) & (lat == y) & (np.abs(ms - t) < 1))
            assert i not in hit and not np.ma.is_masked(standard[i])
            hit.add(i)
            assert (
                float(energy.scale_factor) * int(storage[i]) + float(energy.add_offset)
                == value
            )
            public.append(value)
            ref.append(float(standard[i]))
        print(
            sat,
            key,
            len(hit),
            "unique rows,",
            sum(e < 0 for e in public),
            "negatives, source / API =",
            round(math.fsum(ref) / math.fsum(public), 5),
            flush=True,
        )


if __name__ == "__main__":
    for k, s, p in cases:
        check(k, s, p, "--live" in sys.argv)
