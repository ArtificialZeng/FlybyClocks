import numpy as np, pandas as pd, re
from datetime import datetime as dt, timezone as tz


def timing(year, path):
    f = "light22.txt" if year == 2022 else "light.txt"
    mat = np.array(
        re.findall(r"\(\s*(\S+?),\s*(\S+?)\)", (path / f).read_text(encoding="latin1")),
        float,
    )
    t0 = (
        dt.fromisoformat(
            "2022-07-07T01:49:25" if year == 2022 else "2023-08-05T19:54:49"
        )
        .replace(tzinfo=tz.utc)
        .timestamp()
        * 1000
    )
    return t0, mat


def series(year, path, frames, width=40, phase=0):
    start, u = timing(year, path)
    edges = np.arange(-1000 + phase, 2400 + width + phase, width)
    d = frames[year, "G17" if year == 2022 else "G16"]

    def bins(d, col):
        return np.histogram(d.time_ms - start, edges, weights=d[col])[0]

    tab = dict(
        t_ms=edges[:-1] + width / 2,
        public=bins(d, "api_J") * 1e12,
        lcfa=bins(d, "netcdf_J") * 1e12,
        usg=np.histogram(u[:, 0] * 1000, edges, weights=u[:, 1])[0],
    )
    if year == 2023:
        tab["g18"] = bins(frames[2023, "G18"], "netcdf_J") * 1e12
    return pd.DataFrame(tab)


def compare(s, col):
    a = s[col].values
    out = {}

    def cos(x, y):
        return np.dot(x, y) / np.linalg.norm(x) / np.linalg.norm(y)

    for label in ["public", "lcfa"]:
        b = s[label].values
        out[label] = cos(a, b)
        out[label + "_peak"] = s.t_ms[b.argmax()]
        out[label + "_at_ref"] = b[a.argmax()]
    out["ref_peak"] = s.t_ms[a.argmax()]
    return out
