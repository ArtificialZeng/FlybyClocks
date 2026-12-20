"""Offline check. Python 3.10+, standard library only. Does not call ERFA or pandas."""

from datetime import datetime as Dt, timedelta as Td, timezone
from math import sin, asin, cos, sqrt
from collections import defaultdict, Counter
from pathlib import Path
from statistics import median
import csv
import json

if not __debug__:
    raise RuntimeError("Run without -O to enable verification.")
root = Path(__file__).resolve().parent / "data"


def read(n):
    with (root / (n + ".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def sep(a, b):
    la, fa = sites[a]
    lb, fb = sites[b]
    return 12742 * asin(
        sqrt(sin((fa - fb) / 2) ** 2 + cos(fa) * cos(fb) * sin((la - lb) / 2) ** 2)
    )


def hrs(x):
    return x.total_seconds() / 3600


parse = Dt.fromisoformat
sites = {
    r["site"]: (float(r["longitude_rad"]), float(r["geocentric_lat_rad"]))
    for r in read("stations")
}
obs = defaultdict(list)
ann = defaultdict(list)
for r in read("observations"):
    obs[r["des"]].append((parse(r["time"]), r["site"], r["mode"], int(r["discovery"])))
for r in read("circulars"):
    ann[r["des"]].append((parse(r["issued"]), r["id"]))
counts = defaultdict(Counter)
leads = defaultdict(list)
posts = defaultdict(list)
ev = read("events")
assert len(obs) == 1286 and sum(map(len, obs.values())) == 56925
catalog = []
for filename in ["cad-2016-25.json", "cad-2026.json"]:
    with open(root / filename, encoding="utf-8") as f:
        cad = json.load(f)
    catalog.extend(dict(zip(cad["fields"], row)) for row in cad["data"])
assert len(catalog) == len(ev) == 1303
for raw, loaded in zip(catalog, ev):
    for original, key in [
        ("des", "des"),
        ("jd", "jd_tdb"),
        ("dist", "dist_au"),
        ("dist_max", "upper_au"),
        ("t_sigma_f", "sigma_text"),
    ]:
        assert loaded[key] == raw[original], (key, loaded["des"])
pairs = {(p["des"], parse(p["approach"])): p for p in read("pairs")}
assert len(pairs) == 120
proof = defaultdict(list)
for t in read("circular_observations"):
    proof[t["mpec"]].append((t["site"], parse(t["time"])))
checks = Counter()
seen_objects = set()
for r in ev:
    g = r["cohort"]
    k = r["des"]
    a = parse(r["ca_utc"])
    n = counts[g]
    n["N"] += 1
    # Julian TDB check from the Unix epoch. Ignore the sub-2 ms periodic TDB-TT term.
    origin = Dt(1970, 1, 1, tzinfo=timezone.utc)
    alt = origin + Td(
        seconds=(float(r["jd_tdb"]) - 2440587.5) * 86400
        - (68.184 if a.year == 2016 else 69.184)
    )
    assert abs((alt - a).total_seconds()) < 0.005
    minute = parse(r["flag_minute"])
    stamp = minute
    if k in obs:
        stars = sorted(t for t in obs[k] if t[3])
        if stars:
            stamp, s, mode, flag = stars[0]
            assert s == r["site"] and abs((minute - stamp).total_seconds()) < 60, (
                k,
                s,
                stamp,
                minute,
            )
            assert (stamp < a) == (minute < a)
            n["raw"] += 1
            n["multi_star"] += len(stars) > 1
        else:
            raise ValueError(k)
    else:
        raise ValueError(k)
    p = None
    if ann[k]:
        p, pid = min(ann[k])
        assert pid == r["mpec"] and p == parse(r["issued"])
        n["matched"] += 1
        assert abs(float(r["index_delta_min"])) <= 1
    else:
        assert not r["mpec"] and not r["issued"]
    for h in [0, 6, 24]:
        when = a - Td(hours=h)
        n["early" + str(h)] += int(stamp < when)
        n["issued" + str(h)] += int(bool(p and p < when))
        n["straddle" + str(h)] += int(bool(p and stamp < when < p))
        n["unmatchedEarly" + str(h)] += int(stamp < when and p is None)
    # Time uncertainty as displayed in the JPL API, plus an extra three minutes.
    z = r["sigma_text"].replace("< ", "").replace("_", ":").split(":")
    margin = sum(int(x) * y for x, y in zip(z[::-1], [1, 60, 1440]))
    assert margin == int(r["pad_minutes"])
    buffer = Td(minutes=margin + 3)
    cap = a - buffer
    if stamp >= a and k in obs:
        n["earlier"] += int(any(t < a for t, _, _, _ in obs[k]))
        for which, low in [("all", a - Td(days=36500)), ("week", a - Td(days=7))]:
            by = defaultdict(list)
            for t, site, mode, _ in obs[k]:
                if low < t < cap and site in sites and mode in ("C", "B"):
                    by[site].append(t)
            n["archive_" + which] += any(
                max(v) - min(v) >= Td(seconds=60) for v in by.values()
            )
    cross = bool(p and stamp < a < p)
    assert cross == bool(int(r["cross"])), k
    first_seen = (g, k) not in seen_objects
    seen_objects.add((g, k))
    if first_seen and cross:
        n["first_pass_cross"] += 1
    if not cross:
        continue
    assert (
        stamp < cap and p > a + buffer and float(r["upper_au"]) * 149597870.7 <= 384400
    )
    n["overYear"] += p - stamp > Td(days=365)
    main = r["site"]
    listed = r["listed"].split()
    seen = {}
    ends = {}
    other = False
    for t, code, typ, star in sorted(obs[k]):
        if typ not in ("C", "B") or t < stamp or (t == stamp and code != main):
            continue
        if code in sites and main in sites and t < a and code != main:
            other = True
        if t >= cap:
            continue
        seen.setdefault(code, t)
        if (t - seen[code]).total_seconds() >= 60:
            ends.setdefault(code, t)
    n["second"] += other
    options = sorted(
        (t, b, sep(main, b))
        for b, t in ends.items()
        if b in sites and main in sites and main in ends and main != b
    )
    n["pairRaw"] += any(d >= 1000 for t, b, d in options)
    viable = [
        (t, b, d) for t, b, d in options if d >= 1000 and main in listed and b in listed
    ]
    assert bool(viable) == bool(int(r["pair"])), k
    if viable:
        t, b, d = viable[0]
        lead = hrs(a - max(t, ends[main]))
        n["pair"] += 1
        leads[g].append(lead)
        posts[g].append(hrs(p - a))
        item = pairs[k, a]
        assert item["station"] == main and item["station2"] == b and item["mpec"] == pid
        assert (
            abs(float(item["paired_lead"]) - lead) < 0.00051
            and abs(float(item["distance_km"]) - d) < 0.00051
        )
        for name, site, utc in [
            ("min2a", main, seen[main]),
            ("max2a", main, ends[main]),
            ("min2b", b, seen[b]),
            ("max2b", b, ends[b]),
        ]:
            assert parse(item[name]) == utc
            if pid in proof:
                assert any(
                    site == c and abs((u - utc).total_seconds()) <= 1
                    for c, u in proof[pid]
                )
        if pid in proof:
            checks[g] += 1
        if g == "2016-25" and (
            float(r["dist_au"]) * 149597870.7 <= 38440 or hrs(p - a) > 24
        ):
            assert pid in proof
            checks["priority"] += 1
        n["sixHours"] += lead >= 6
        n["nextDay"] += p - a > Td(hours=24)
        n["oneWeek"] += p - stamp <= Td(days=7)
        n["pair3000"] += any(v >= 3000 for _, _, v in viable)
for g, n in counts.items():
    print(
        g,
        dict(n),
        "lead and publication medians",
        round(median(leads[g]), 2),
        round(median(posts[g]), 2),
    )
assert [
    tuple(
        counts[g][k] for k in ["N", "early0", "issued0", "straddle0", "pairRaw", "pair"]
    )
    for g in ["2016-25", "2026Q1-Q3", "2026OctNov"]
] == [(1144, 554, 375, 169, 106, 94), (120, 66, 34, 32, 29, 22), (39, 22, 16, 6, 5, 4)]
n = counts["2016-25"]
assert checks["2016-25"] == 52 and checks["priority"] == 49 and len(proof) == 55
assert (
    n["first_pass_cross"],
    n["second"],
    n["sixHours"],
    n["nextDay"],
    n["oneWeek"],
    n["pair3000"],
) == (168, 120, 63, 39, 82, 84)
assert (
    n["matched"],
    n["earlier"],
    n["archive_all"],
    n["archive_week"],
    n["overYear"],
) == (1117, 17, 14, 5, 26)
assert (
    round(median(leads["2016-25"]), 2) == 9.33
    and round(median(posts["2016-25"]), 2) == 11.74
)
print("Circular checks:", dict(checks))
print("PASS")
