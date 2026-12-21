"""Regression checks for the included snapshot, after running analyze.py."""

from pathlib import Path
import pandas as pd
import numpy as np

if not __debug__:
    raise SystemExit("Run without -O to keep validation enabled.")

R = Path(__file__).resolve().parents[1] / "results"


def table(name):
    return pd.read_csv(R / (name + ".csv"))


a = table("attachments")
assert len(a) == 719 and a.id.nunique() == 425 and a.rows.sum() == 149112
assert sum(a.category == "Very Bright") == 38
assert sum((a.category == "Very Bright") & (a.negative > 0)) == 2
assert (a.need == a.got).sum() == 702 and (a.rows == a.xy_time_energy).sum() == 697
d = table("dual_catalog")
assert len(d) == 2826 and sum(d.same_location) == 204
assert len(d[d.utc <= d[d.same_location].utc.max()]) == 209
b = table("geometry")
u = b[b.group.str.contains("same")]
assert len(u) == 204 and u.large_error.all()
assert (
    u.raw_files_complete.sum() == 195
    and u.loc[u.raw_files_complete, "checked"].sum() == 36126
)
assert (u.status == "model").sum() == 192
v = b[b.group.str.contains("check")]
assert len(v) == 46 and not v.large_error.any() and v.raw_files_complete.sum() == 45
e = table("energy")
m = e[(e.part == "all") & (e.negative > 0) & (e.invalid == 0)]
assert m.negative.sum() == m.negative_with_missing.sum() == 708
assert m.at_max.sum() == 318 and m.n.sum() == 1853
np.testing.assert_allclose(m.ratio, [11.76424331, 28.02666312], rtol=1e-7)
p = table("profiles")
assert len(p) == 60 and (p.lcfa > p.public).all()
print("Snapshot checks passed.")
