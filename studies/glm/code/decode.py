"""Match light samples to individual LCFA groups. Check the standard netCDF4 decoder separately."""

from collections import defaultdict, Counter
import h5py, netCDF4
from audit import load_file
from pathlib import Path
import numpy as np
import pandas as pd


def unpack(file, sat, pts):
    header, raw = load_file(file, sat)
    source = defaultdict(list)
    for j, (lon, lat, t, e) in enumerate(raw):
        source[lon, lat].append((t, e, j))
    with h5py.File(file) as f:
        q = f["group_energy"]
        packed = q[()]
        assert q.attrs["_Unsigned"] == b"true"
        fill = int(q.attrs["_FillValue"][0])
        hi = int(q.attrs["valid_range"].view("uint16")[1])
        scale = float(q.attrs["scale_factor"][0])
        offset = float(q.attrs["add_offset"][0])
        quality = f["group_quality_flag"][()]
        signed = packed * q.attrs["scale_factor"] + q.attrs["add_offset"]
    with netCDF4.Dataset(file) as nc:
        standard = nc["group_energy"][:]
        ids = nc["group_id"][:]
        assert len(set(ids.tolist())) == len(ids)
        parent = nc["event_parent_group_id"][:]
        missing_children = np.ma.getmaskarray(nc["event_energy"][:])
        counts = Counter(parent.tolist())
        masked = Counter(parent[missing_children].tolist())
    rows = []
    used = set()
    for i, (st, x, y, api) in enumerate(pts):
        choices = sorted(
            (abs(st - t), t, e, j)
            for t, e, j in source[x, y]
            if j not in used and abs(st - t) <= 2
        )
        assert choices, (i, st, x, y)
        gap, t, e, j = choices[0]
        assert len(choices) == 1 or choices[0][0] < choices[1][0]
        used.add(j)
        native = int(packed[j])
        code = native % 65536
        missing = native == fill
        assert missing or code <= hi
        assert missing == bool(np.ma.is_masked(standard[j]))
        if not missing:
            assert abs(e - float(standard[j])) < abs(e) * 1e-6
        assert np.isclose(float(signed[j]), api, atol=1e-26, rtol=1e-6)
        rows.append(
            dict(
                satellite=sat,
                children=counts[int(ids[j])],
                child_missing=masked[int(ids[j])],
                api_index=i,
                netcdf_index=j,
                time_ms=int(st),
                lon=x,
                lat=y,
                dt_ms=gap,
                api_J=api,
                code_signed=native,
                code_unsigned=code,
                quality=int(quality[j]),
                valid_max=hi,
                at_max=code == hi,
                missing=missing,
                netcdf_J=None if missing else float(standard[j]),
                signed_J=float(signed[j]),
                choices=len(choices),
            )
        )
    return pd.DataFrame(rows)
