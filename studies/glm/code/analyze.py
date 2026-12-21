"""Rebuild the tables from the frozen NASA subset and archived NOAA files."""

import hashlib, csv, re, gzip, math, json, tarfile
from pathlib import Path
from tempfile import TemporaryDirectory
from datetime import datetime, timezone
import numpy as np, pandas as pd
from audit import validate
from decode import unpack
from stereo import stats
from signals import series, compare

root = Path(__file__).resolve().parents[1]
D = root / "data"
R = root / "results"
S = root / "source"


def read(n):
    return json.loads(gzip.decompress((D / n).read_bytes()))


g = read("catalog.json.gz")
points = read("samples.json.gz")
us = json.loads((D / "usg.json").read_bytes())
us = [dict(zip(us["fields"], x)) for x in us["data"]]


def stamp(r):
    return datetime.fromtimestamp(r["datetime"] / 1000, timezone.utc)


def dist(a, b):
    a1, b1, a2, b2 = map(
        math.radians, (a["latitude"], a["longitude"], b["latitude"], b["longitude"])
    )
    return 12742 * math.asin(
        math.sqrt(
            math.sin((a1 - a2) / 2) ** 2
            + math.cos(a1) * math.cos(a2) * math.sin((b1 - b2) / 2) ** 2
        )
    )


for t in us:
    t["datetime"] = (
        datetime.fromisoformat(t["date"]).replace(tzinfo=timezone.utc).timestamp()
        * 1000
    )
    if t["lat"]:
        t.update(
            latitude=float(t["lat"]) * (-1 if t["lat-dir"] == "S" else 1),
            longitude=float(t["lon"]) * (-1 if t["lon-dir"] == "W" else 1),
        )
times = np.array([q["datetime"] for q in us])


def matches(r):
    return [us[i] for i in np.flatnonzero(abs(times - r["datetime"]) < 90000)]


def dual(r):
    return len(r["attachments"]) == 2


def deg(a):
    return a["satellite"]["longitude"]


def same(r):
    return dual(r) and deg(r["attachments"][0]) == deg(r["attachments"][1])


def bright(r):
    return min([v.get("value") or 0 for v in r["brightness"].values()] or [0]) >= 4e-12


def top(r):
    return any(v["category"] == "Very Bright" for v in r["brightness"].values())


def closepairs():
    for i, a in enumerate(g):
        for j in range(i + 1, len(g)):
            b = g[j]
            if b["datetime"] - a["datetime"] > 2000:
                break
            if (
                not dual(a)
                and not dual(b)
                and a["attachments"][0]["platformId"]
                != b["attachments"][0]["platformId"]
            ):
                yield a, b


def order(r):
    return hashlib.sha256(("checks:" + r["_id"]).encode()).hexdigest()


near = list(closepairs())
ng = {a["_id"] for p in near for a in p}
ctl = {
    r["_id"]
    for y in range(2018, 2027)
    for r in sorted(
        (r for r in g if dual(r) and not same(r) and stamp(r).year == y), key=order
    )[:6]
}


def groups(r):
    ref = bool(matches(r))
    flags = dict(
        same=same(r),
        check=r["_id"] in ctl,
        ref=ref and dual(r),
        single_ref=ref and not dual(r),
        bright=dual(r) and not ref and bright(r),
        split=r["_id"] in ng,
        very_bright=top(r),
    )
    return "+".join(k for k, v in flags.items() if v)


def files(a, source):
    names = [
        re.search(r"OR_GLM-L2-LCFA_G\d\d_s\d+_e\d+_c\d+\.nc", txt)[0]
        for txt in a["netCdfFilename"]
    ]
    return [source / n for n in names]


def frame(rows, name):
    x = pd.DataFrame(rows)
    x.to_csv(R / (name + ".csv"), index=False, float_format="%.13g")
    return x


def prepare_sources(dest):
    """Restore only the exact file names and bytes in the NOAA snapshot."""
    with (D / "files.csv").open(encoding="utf-8") as f:
        pending = {
            row["file"]: row["sha256"] for row in csv.DictReader(f) if row["sha256"]
        }
    if len(pending) != 719:
        raise ValueError("Incomplete NOAA manifest")

    def save(name, data):
        if not re.fullmatch(
            r"OR_GLM-L2-LCFA_G[0-9]{2}_s[0-9]+_e[0-9]+_c[0-9]+[.]nc", name
        ):
            raise ValueError(f"Unexpected filename {name!r}")
        if pending.pop(name, None) != hashlib.sha256(data).hexdigest():
            raise ValueError(f"Duplicate or incorrect NOAA file {name}")
        (dest / name).write_bytes(data)

    for f in S.glob("*.nc"):
        save(f.name, f.read_bytes())
    for bundle in sorted(S.glob("*.tar.xz")):
        with tarfile.open(bundle, "r|xz") as tar:
            for item in tar:
                if not item.isfile() or item.name not in pending:
                    raise ValueError(f"Unexpected member {item.name!r}")
                with tar.extractfile(item) as fp:
                    save(item.name, fp.read())
    if pending:
        raise FileNotFoundError(f"Missing {len(pending)} expected NOAA inputs")


def indexing(source):
    index = []
    batches = []
    sats = []
    audit = {}
    cs = {}
    for r in g:
        id = r["_id"]
        a = r["attachments"]
        group = groups(r)
        date = stamp(r).isoformat()
        if dual(r):
            index.append(
                dict(
                    id=id,
                    utc=date,
                    p1=a[0]["platformId"],
                    p2=a[1]["platformId"],
                    lon1=deg(a[0]),
                    lon2=deg(a[1]),
                    same_location=a[0]["satellite"] == a[1]["satellite"],
                    control=id in ctl,
                    confidence=r["confidenceRating"],
                )
            )
        if not group:
            continue
        batches.append((r, group))
        for part, detail in zip(a, points[id], strict=True):
            sat = part["platformId"]
            assert (
                detail["satellite"] == part["satellite"] and detail["platformId"] == sat
            )
            pts = np.array(detail["samples"], float)
            fs = files(part, source)
            hdr, checks = validate(fs, sat, pts)
            assert len(set(h["raw_lon"] for h in hdr)) <= 1
            raw = hdr[0]["raw_lon"] if hdr else None
            for h in hdr:
                cs[h["file"]] = h
            row = dict(
                id=id,
                utc=date,
                group=group,
                satellite=sat,
                category=r["brightness"].get("GLM-" + sat[1:], {}).get("category"),
                catalog_lon=deg(part),
                source_lon=raw,
                delta=abs(raw - deg(part)) if hdr else None,
                need=len(fs),
                got=len(hdr),
                negative=int(sum(pts[:, 3] < 0)),
                duplicates=len(pts) - len(set(map(tuple, pts))),
                files="|".join(f.name for f in fs),
                **checks,
            )
            sats.append(row)
            audit[id, sat] = row
    assert set(points) == {r["_id"] for r, t in batches}
    frame(index, "dual_catalog")
    frame(sats, "attachments")
    frame(list(cs.values()), "file_headers")
    return batches, audit


def radiometry(batches, audit, source):
    frames = {}
    energy = []
    results = {}
    light = []
    for r, group in batches:
        id = r["_id"]
        if not any(audit[id, a["platformId"]]["negative"] for a in r["attachments"]):
            continue
        for a, samples in zip(r["attachments"], points[id]):
            sat = a["platformId"]
            (f,) = files(a, source)
            pts = np.array(samples["samples"], float)
            d = unpack(f, sat, pts)
            y = stamp(r).year
            frame(d, f"samples_{y}_{sat}")
            frames[y, sat] = d
            fixed = pts.copy()
            fixed[:, 3] = d.netcdf_J
            results[id, sat] = fixed
            for label, sub in [
                ("all", d),
                ("quality_zero", d[d.quality == 0]),
                ("below_max", d[~d.at_max]),
                ("quality_zero_below_max", d[(d.quality == 0) & (~d.at_max)]),
            ]:
                total = sub.netcdf_J.sum(min_count=1)
                naive = sub.api_J.sum()
                energy.append(
                    dict(
                        id=id,
                        year=y,
                        sat=sat,
                        part=label,
                        n=len(sub),
                        child_n=sum(sub.children),
                        child_missing=sum(sub.child_missing),
                        affected_groups=sum(sub.child_missing > 0),
                        negative_with_missing=sum(
                            (sub.api_J < 0) & (sub.child_missing > 0)
                        ),
                        negative=sum(sub.api_J < 0),
                        invalid=sum(sub.missing),
                        at_max=sum(sub.at_max),
                        max_choices=sub.choices.max(),
                        signed_J=naive,
                        decoded_J=total,
                        ratio=total / naive,
                        ratio_if_cut=(
                            total / sub.api_J.clip(lower=0).sum()
                            if (sub.api_J > 0).any()
                            else None
                        ),
                    )
                )
    frame(energy, "energy")
    for y in (2022, 2023):
        for w in (10, 20, 40, 80, 160):
            for phase in (0, w / 4, w / 2, 3 * w / 4):
                tab = series(y, D, frames, w, phase)
                if w == 40 and not phase:
                    frame(tab, f"bins_{y}")
                for col in ["usg", "g18"] if y == 2023 else ["usg"]:
                    light.append(
                        dict(
                            year=y,
                            width_ms=w,
                            phase_ms=phase,
                            reference=col,
                            **compare(tab, col),
                        )
                    )
    frame(light, "profiles")
    return results


def geometry(batches, audit, fixed):
    out = []
    pairs = [(r, r, group) for r, group in batches if dual(r)] + [
        (a, b, "split") for a, b in near
    ]
    for a, b, group in pairs:
        i, j = a["_id"], b["_id"]
        p = points[i][0]
        q = points[j][-1]
        u = p["platformId"]
        v = q["platformId"]
        left, right = audit[i, u], audit[j, v]
        x, y = left["source_lon"], right["source_lon"]
        row = dict(
            id=i,
            id2=j,
            date=stamp(a).isoformat(),
            group=group,
            sat1=u,
            sat2=v,
            catalog1=deg(p),
            catalog2=deg(q),
            source1=x,
            source2=y,
            large_error=any(
                t["delta"] is not None and t["delta"] > 1 for t in (left, right)
            ),
            raw_files_complete=all(t["need"] == t["got"] for t in (left, right)),
            group_count=left["rows"] + right["rows"],
            checked=left["xy_time"] + right["xy_time"],
        )
        if i != j:
            row.update(
                dt_ms=b["datetime"] - a["datetime"],
                surface_km=dist(a, b),
                begin1=a["beginningAltitude"],
                begin2=b["beginningAltitude"],
            )
        if matches(a):
            (t,) = matches(a)
            row.update(
                utc_usg=t["date"],
                usg_km=t["alt"],
                usg_offset_s=(a["datetime"] - t["datetime"]) / 1000,
            )
            if "latitude" in t:
                row.update(usg_distance_km=dist(a, t))
        if not row["raw_files_complete"]:
            row.update(status="source_missing")
        elif row["checked"] != row["group_count"]:
            row.update(status="sample_mismatch")
        else:
            m = fixed.get((i, u), np.array(p["samples"], float))
            n = fixed.get((j, v), np.array(q["samples"], float))
            if any(not np.isfinite(k).all() or np.any(k[:, 3] <= 0) for k in (m, n)):
                row.update(status="invalid_energy")
            else:
                z = stats(m, n, x, y)
                row.update(status="model" if z else "no_joint_peak", **z)
                if z and row.get("usg_km"):
                    row.update(diff=z["height"] - float(row["usg_km"]))
        out.append(row)
    frame(out, "geometry")


def main():
    if not __debug__:
        raise SystemExit("Run without -O to keep validation enabled.")
    with TemporaryDirectory(prefix="flyby-glm-") as tmp:
        source = Path(tmp)
        prepare_sources(source)
        R.mkdir(exist_ok=True)
        jobs, a = indexing(source)
        corr = radiometry(jobs, a, source)
        geometry(jobs, a, corr)


if __name__ == "__main__":
    main()
