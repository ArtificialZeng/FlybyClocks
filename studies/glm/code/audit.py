"""Cross-check a GLM public event against the L2 group table, with no spatial binning."""

import numpy as np
from datetime import datetime
from collections import defaultdict
import h5py, hashlib


def read_field(b, k):
    x = b[k]
    u = x[()]
    if x.attrs.get("_Unsigned", b"false") == b"true":
        u = u.astype("uint" + str(8 * u.dtype.itemsize))
    return u * x.attrs.get("scale_factor", 1.0) + x.attrs.get("add_offset", 0.0)


def load_file(file, platform):
    with h5py.File(file) as b:
        assert b.attrs["platform_ID"].decode() == platform
        assert b.attrs["dataset_name"].decode() == file.name
        start = b.attrs["time_coverage_start"].decode()
        unit, base = b["group_time_offset"].attrs["units"].decode().split(" since ")
        time = (
            datetime.fromisoformat(base + "+00:00").timestamp() * 1000
            + read_field(b, "group_time_offset").astype("float64")
            * dict(seconds=1000, milliseconds=1)[unit]
        )
        lon = read_field(b, "group_lon")
        lat = read_field(b, "group_lat")
        energy = read_field(b, "group_energy")
        header = dict(
            file=file.name,
            platform=platform,
            sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
            start=start,
            end=b.attrs["time_coverage_end"].decode(),
            raw_lon=float(b["nominal_satellite_subpoint_lon"][()]),
            raw_lat=float(b["nominal_satellite_subpoint_lat"][()]),
            raw_height=float(b["nominal_satellite_height"][()]),
            rows=len(lon),
        )
        return header, zip(lon.tolist(), lat.tolist(), time.tolist(), energy.tolist())


def validate(files, platform, points):
    source = defaultdict(list)
    headers = []
    for f in files:
        if not f.exists():
            continue
        hdr, vals = load_file(f, platform)
        headers.append(hdr)
        for lon, lat, t, e in vals:
            source[lon, lat].append((t, e))
    used = set()
    ok = timed = energ = 0
    worst = 0
    for st, x, y, e in points:
        vals = source.get((x, y), [])
        if vals:
            ok += 1
        possible = [
            (abs(st - t), abs(e - raw) / max(abs(e), 1e-40), j)
            for j, (t, raw) in enumerate(vals)
            if (x, y, j) not in used and abs(st - t) <= 2
        ]
        if not possible:
            continue
        timed += 1
        a, b, j = min(possible)
        used.add((x, y, j))
        worst = max(worst, a)
        if b < 1e-5:
            energ += 1
    return headers, dict(
        rows=len(points),
        exact_xy=ok,
        xy_time=timed,
        xy_time_energy=energ,
        max_dt_ms=worst if timed else None,
    )
