#!/usr/bin/env python3
"""Offline deterministic verification for Research UT02 / 01.

Reads external utc.tsv (single-space delimited, # header, trailing LF),
verifies SHA-256 and telescoping de-leaped UT1-TAI identities at 0.1 us
(10^-7 s) integer precision, cross-checks an embedded 27-row spot-check
table covering all optimal donors and their next-month boundaries, computes
exact monthly-spliced upper bounds from 2026-11-01 00:00 UTC through
2030-01-01 00:00 UTC, required extra constant daily drift (+0.9 s and +0.5 s),
four counterfactual controls, deterministic +-3 sigma single-point error
bounds, and monthly IERS envelope invalidation triggers.

Dependencies: Python 3.8+ standard library only.
"""

import calendar
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import pathlib
import sys

SCALE = 10_000_000
EXPECTED_TSV_SHA256 = (
    "c888a91a81cf970501f69605aa91787fd4c2a7a1303594ed52530e97335587f7"
)
LIMIT_09_INT = 9_000_000
LIMIT_05_INT = 5_000_000

# Embedded 27-row key-donor, boundary, and anchor spot-check table:
# (yyyymm, u_first_s, err_first_s, tai_minus_utc_s, max_day, u_max_s, max_err_s)
SPOT_CHECK_ROWS = [
    ("197201", "-0.0454859", "0.0019000", 10, 1, "-0.0454859", "0.0019000"),
    ("197212", "-0.0897383", "0.0019000", 11, 1, "-0.0897383", "0.0019000"),
    ("200402", "-0.4051913", "0.0000116", 32, 6, "-0.4041091", "0.0000420"),
    ("201906", "-0.1700624", "0.0000209", 37, 1, "-0.1700624", "0.0040747"),
    ("202007", "-0.2401466", "0.0000146", 37, 31, "-0.2091794", "0.0000298"),
    ("202008", "-0.2080989", "0.0000190", 37, 31, "-0.1864510", "0.0000343"),
    ("202010", "-0.1734391", "0.0000143", 37, 13, "-0.1692936", "0.0000291"),
    ("202012", "-0.1790352", "0.0000220", 37, 31, "-0.1759878", "0.0002403"),
    ("202101", "-0.1753654", "0.0000178", 37, 30, "-0.1666909", "0.0000214"),
    ("202102", "-0.1670245", "0.0000180", 37, 1, "-0.1670245", "0.0000325"),
    ("202109", "-0.1193152", "0.0000075", 37, 30, "-0.1059719", "0.0000100"),
    ("202110", "-0.1052637", "0.0000032", 37, 30, "-0.1036092", "0.0000071"),
    ("202111", "-0.1040655", "0.0000068", 37, 1, "-0.1040655", "0.0000182"),
    ("202202", "-0.1073883", "0.0000062", 37, 17, "-0.1022588", "0.0000102"),
    ("202203", "-0.1021369", "0.0000087", 37, 29, "-0.0989839", "0.0000097"),
    ("202204", "-0.0995121", "0.0000037", 37, 13, "-0.0964409", "0.0000087"),
    ("202205", "-0.0975847", "0.0000083", 37, 10, "-0.0948159", "0.0000171"),
    ("202206", "-0.0959150", "0.0000131", 37, 30, "-0.0702045", "0.0000180"),
    ("202207", "-0.0686678", "0.0000036", 37, 31, "-0.0381778", "0.0000120"),
    ("202311", "0.0113342", "0.0000100", 37, 6, "0.0131375", "0.0000335"),
    ("202312", "0.0115719", "0.0000226", 37, 16, "0.0126576", "0.0000508"),
    ("202402", "0.0042832", "0.0000145", 37, 1, "0.0042832", "0.0000261"),
    ("202403", "-0.0033416", "0.0000133", 37, 7, "-0.0025078", "0.0000252"),
    ("202408", "0.0252828", "0.0000301", 37, 31, "0.0510170", "0.0000481"),
    ("202409", "0.0518497", "0.0000260", 37, 16, "0.0594069", "0.0000447"),
    ("202411", "0.0536207", "0.0001558", 37, 9, "0.0553478", "0.0001558"),
    ("202611", "-0.0546810", "0.0000130", 37, 1, "-0.0546810", "0.0000130"),
]


def to_scaled_int(text: str) -> int:
    val = Decimal(text) * SCALE
    if val != int(val):
        raise ValueError(f"Non-integer 1e-7 s value: {text}")
    return int(val)


def fmt_s(val_int: int, signed: bool = True) -> str:
    sign = "+" if (signed and val_int >= 0) else ("-" if val_int < 0 else "")
    abs_v = abs(val_int)
    sec = abs_v // SCALE
    rem = abs_v % SCALE
    return f"{sign}{sec}.{rem:07d}"


def load_and_verify_tsv(path: pathlib.Path):
    raw_bytes = path.read_bytes()
    sha256_hex = hashlib.sha256(raw_bytes).hexdigest()
    if sha256_hex != EXPECTED_TSV_SHA256:
        raise ValueError(f"SHA256 mismatch: {sha256_hex} != {EXPECTED_TSV_SHA256}")
    if not raw_bytes.endswith(b"\n") or raw_bytes.endswith(b"\n\n"):
        raise ValueError("utc.tsv must end with a single LF newline.")
    lines = raw_bytes.decode("utf-8").split("\n")[:-1]
    if not lines or not lines[0].startswith("# "):
        raise ValueError("Missing # header line in utc.tsv.")

    rows = []
    exp_y, exp_m = 1972, 1
    for line in lines[1:]:
        parts = line.split(" ")
        if len(parts) != 7:
            raise ValueError(f"Expected 7 single-space fields, got: {line}")
        ym = parts[0]
        yr, mo = int(ym[:4]), int(ym[4:6])
        if (yr, mo) != (exp_y, exp_m):
            raise ValueError(f"Broken month continuity at {ym}")
        days = calendar.monthrange(yr, mo)[1]
        u_first = to_scaled_int(parts[1])
        e_first = to_scaled_int(parts[2])
        tai_utc = int(parts[3])
        max_day = int(parts[4])
        u_max = to_scaled_int(parts[5])
        e_max = to_scaled_int(parts[6])
        if not (1 <= max_day <= days):
            raise ValueError(f"Invalid max_day in {ym}")
        if u_max < u_first or (max_day == 1 and u_max != u_first):
            raise ValueError(f"Inconsistent monthly peak in {ym}")
        if e_first < 0 or e_max < e_first:
            raise ValueError(f"Inconsistent monthly errors in {ym}")
        rows.append(
            {
                "ym": ym,
                "yr": yr,
                "mo": mo,
                "days": days,
                "u_first": u_first,
                "e_first": e_first,
                "tai_utc": tai_utc,
                "max_day": max_day,
                "u_max": u_max,
                "e_max": e_max,
                "raw_tuple": (
                    ym,
                    parts[1],
                    parts[2],
                    tai_utc,
                    max_day,
                    parts[5],
                    parts[6],
                ),
            }
        )
        exp_m += 1
        if exp_m == 13:
            exp_m = 1
            exp_y += 1

    if len(rows) != 659 or rows[0]["ym"] != "197201" or rows[-1]["ym"] != "202611":
        raise ValueError("Unexpected row count or span in utc.tsv.")

    by_ym = {r["ym"]: r["raw_tuple"] for r in rows}
    for tup in SPOT_CHECK_ROWS:
        if by_ym.get(tup[0]) != tup:
            raise ValueError(f"Spot-check mismatch for {tup[0]}")

    return sha256_hex, rows


def build_donors(rows):
    donors = []
    leap_jumps = []
    for idx in range(len(rows) - 1):
        cur = rows[idx]
        nxt = rows[idx + 1]
        dtai = nxt["tai_utc"] - cur["tai_utc"]
        if dtai != 0:
            leap_jumps.append((cur["ym"], nxt["ym"], dtai))
        ut1_tai_0 = cur["u_first"] - cur["tai_utc"] * SCALE
        ut1_tai_1 = nxt["u_first"] - nxt["tai_utc"] * SCALE
        net_delta = ut1_tai_1 - ut1_tai_0
        peak_gain = cur["u_max"] - cur["u_first"]
        d = dict(cur)
        d["idx"] = idx
        d["next_ym"] = nxt["ym"]
        d["next_e_first"] = nxt["e_first"]
        d["net_delta"] = net_delta
        d["peak_gain"] = peak_gain
        d["net_delta_3s"] = net_delta + 3 * cur["e_first"] + 3 * nxt["e_first"]
        d["peak_gain_3s_any"] = peak_gain + 3 * cur["e_first"] + 3 * cur["e_max"]
        if cur["max_day"] == 1:
            d["peak_gain_3s_nom"] = 0
        else:
            d["peak_gain_3s_nom"] = d["peak_gain_3s_any"]
        donors.append(d)
    return donors, leap_jumps


def build_targets():
    targets = []
    yr, mo = 2026, 11
    while (yr, mo) < (2030, 1):
        targets.append(
            {
                "ym": f"{yr:04d}{mo:02d}",
                "yr": yr,
                "mo": mo,
                "days": calendar.monthrange(yr, mo)[1],
            }
        )
        mo += 1
        if mo == 13:
            mo = 1
            yr += 1
    return targets


def eval_contiguous_blocks(donors, targets, anchor_val, block_lengths):
    pos = 0
    cur = anchor_val
    best_daily = anchor_val
    best_desc = "2026-11-01"
    segments = []
    for blk_len in block_lengths:
        tslice = targets[pos : pos + blk_len]
        cands = []
        for i in range(len(donors) - blk_len + 1):
            sub = donors[i : i + blk_len]
            ok = True
            for d_item, t_item in zip(sub, tslice):
                if d_item["mo"] != t_item["mo"] or d_item["days"] != t_item["days"]:
                    ok = False
                    break
            if not ok:
                continue
            net = sum(x["net_delta"] for x in sub)
            run = 0
            bg = 0
            boff = (0, 1, sub[0]["ym"])
            for off, x in enumerate(sub):
                if run + x["peak_gain"] > bg:
                    bg = run + x["peak_gain"]
                    boff = (off, x["max_day"], x["ym"])
                run += x["net_delta"]
                if run > bg:
                    bg = run
                    boff = (off + 1, 1, x["ym"])
            cands.append(
                {
                    "start_ym": sub[0]["ym"],
                    "end_ym": sub[-1]["ym"],
                    "net": net,
                    "bg": bg,
                    "boff": boff,
                }
            )
        b_net = max(cands, key=lambda c: (c["net"], -int(c["start_ym"])))
        b_pk = max(cands, key=lambda c: (c["bg"], -int(c["start_ym"])))
        if cur + b_pk["bg"] > best_daily:
            best_daily = cur + b_pk["bg"]
            off, mday, dym = b_pk["boff"]
            if off < blk_len:
                tp = tslice[off]
                best_desc = (
                    f"{tp['yr']:04d}-{tp['mo']:02d}-{mday:02d} "
                    f"(donor {dym} in {b_pk['start_ym']}..{b_pk['end_ym']})"
                )
            else:
                best_desc = (
                    f"end of {tslice[-1]['ym']} "
                    f"({b_pk['start_ym']}..{b_pk['end_ym']})"
                )
        cur += b_net["net"]
        segments.append(
            (
                f"{tslice[0]['ym']}..{tslice[-1]['ym']}",
                f"{b_net['start_ym']}..{b_net['end_ym']}",
                b_net["net"],
                len(cands),
            )
        )
        pos += blk_len
    return cur, best_daily, best_desc, segments


def main():
    tsv_path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("utc.tsv")
    sha256_hex, rows = load_and_verify_tsv(tsv_path)
    donors, leap_jumps = build_donors(rows)
    targets = build_targets()
    anchor = rows[-1]

    ut1_tai_start = rows[0]["u_first"] - rows[0]["tai_utc"] * SCALE
    ut1_tai_anchor = anchor["u_first"] - anchor["tai_utc"] * SCALE
    telescoping_sum = sum(d["net_delta"] for d in donors)
    if telescoping_sum != ut1_tai_anchor - ut1_tai_start:
        raise ValueError("Telescoping sum check failed!")

    print("=== 1. DATA INTEGRITY & TELESCOPING VERIFICATION ===")
    print(f"utc.tsv SHA256       : {sha256_hex}")
    print(f"Expected SHA256      : {EXPECTED_TSV_SHA256}")
    print(f"SHA256 Match         : {sha256_hex == EXPECTED_TSV_SHA256}")
    print(f"Month-start rows     : {len(rows)} ({rows[0]['ym']}..{rows[-1]['ym']})")
    print(f"Complete donor months: {len(donors)} ({donors[0]['ym']}..{donors[-1]['ym']})")
    print(f"Anchor row (excluded): {anchor['ym']} UT1-UTC={fmt_s(anchor['u_first'])} s, TAI-UTC={anchor['tai_utc']} s")
    print(f"Spot-check rows      : {len(SPOT_CHECK_ROWS)}/{len(SPOT_CHECK_ROWS)} verified")
    print(f"Leap-second jumps    : {len(leap_jumps)} events, net +{sum(x[2] for x in leap_jumps)} s (10 s -> 37 s)")
    print(f"Telescoping UT1-TAI  : {fmt_s(telescoping_sum)} s ({telescoping_sum} x 10^-7 s) EXACT")

    categories = sorted(set((d["mo"], d["days"]) for d in donors))
    best_net = {}
    best_pk = {}
    print("\n=== 2. PER-CATEGORY OPTIMALITY CERTIFICATE (1972-01..2026-10) ===")
    for cat in categories:
        pool = [d for d in donors if (d["mo"], d["days"]) == cat]
        p_net = sorted(pool, key=lambda x: (-x["net_delta"], int(x["ym"])))
        p_pk = sorted(pool, key=lambda x: (-x["peak_gain"], int(x["ym"])))
        best_net[cat] = p_net[0]
        best_pk[cat] = p_pk[0]
        n_ties = sum(1 for x in pool if x["net_delta"] == p_net[0]["net_delta"])
        k_ties = sum(1 for x in pool if x["peak_gain"] == p_pk[0]["peak_gain"])
        print(
            f"Mo={cat[0]:02d} Days={cat[1]} (N={len(pool):2d}) | "
            f"Net#1={p_net[0]['ym']} {fmt_s(p_net[0]['net_delta'])}s "
            f"(Net#2={p_net[1]['ym']} {fmt_s(p_net[1]['net_delta'])}s, ties={n_ties}) | "
            f"Pk#1={p_pk[0]['ym']}@d{p_pk[0]['max_day']:02d} {fmt_s(p_pk[0]['peak_gain'])}s "
            f"(Pk#2={p_pk[1]['ym']}@d{p_pk[1]['max_day']:02d} {fmt_s(p_pk[1]['peak_gain'])}s, ties={k_ties})"
        )

    print("\n=== 3. BASELINE 38-MONTH OPTIMAL TRAJECTORY (2026-11..2030-01) ===")
    cur = anchor["u_first"]
    best_pre2030_val = cur
    best_pre2030_date = "2026-11-01"
    best_pre2030_donor = "ANCHOR"
    best_interior_val = cur
    best_interior_date = "2026-11-01"
    best_interior_donor = "ANCHOR"
    donor_seq = []

    for t in targets:
        cat = (t["mo"], t["days"])
        dn = best_net[cat]
        dp = best_pk[cat]
        donor_seq.append(f"{t['ym']}:{dn['ym']}")
        pk_val = cur + dp["peak_gain"]
        pk_date = f"{t['yr']:04d}-{t['mo']:02d}-{dp['max_day']:02d}"
        if pk_val > best_pre2030_val:
            best_pre2030_val = pk_val
            best_pre2030_date = pk_date
            best_pre2030_donor = dp["ym"]
        if dp["max_day"] < t["days"] and pk_val > best_interior_val:
            best_interior_val = pk_val
            best_interior_date = pk_date
            best_interior_donor = dp["ym"]
        nxt_val = cur + dn["net_delta"]
        print(
            f"{t['ym']} ({t['days']}d): start={fmt_s(cur)}s | "
            f"pk_donor={dp['ym']}@{pk_date} -> {fmt_s(pk_val)}s | "
            f"net_donor={dn['ym']} ({fmt_s(dn['net_delta'])}s) -> end={fmt_s(nxt_val)}s"
        )
        cur = nxt_val
        if t["ym"] != "202912" and cur > best_pre2030_val:
            best_pre2030_val = cur
            best_pre2030_date = f"end_of_{t['ym']}"
            best_pre2030_donor = dn["ym"]

    terminal_max = cur
    global_daily_max = max(terminal_max, best_pre2030_val)
    global_daily_date = "2030-01-01" if terminal_max >= best_pre2030_val else best_pre2030_date

    print("\n--- BASELINE SUMMARY ---")
    print(f"Terminal Max (2030-01-01 00:00 UTC) : {fmt_s(terminal_max)} s (margin to +0.9 s: {fmt_s(LIMIT_09_INT - terminal_max)} s)")
    print(f"Global Daily 00:00 Max (<=2030-01-01): {fmt_s(global_daily_max)} s on {global_daily_date}")
    print(f"Highest 2029 Calendar-Day 00:00 Val : {fmt_s(best_pre2030_val)} s on {best_pre2030_date} (donor {best_pre2030_donor})")
    print(f"Highest Non-Final-Day Intra-Mo Peak : {fmt_s(best_interior_val)} s on {best_interior_date} (donor {best_interior_donor})")
    print(f"Optimal 38-Month Donor Sequence     : {', '.join(donor_seq)}")
    print(f"Hypothesis (< +0.9 s) Verdict       : {'SUPPORTED' if global_daily_max < LIMIT_09_INT else 'REFUTED'}")

    total_days = sum(t["days"] for t in targets)
    gap_09 = LIMIT_09_INT - terminal_max
    gap_05 = LIMIT_05_INT - terminal_max
    c09_scaled = Decimal(gap_09) / Decimal(total_days)
    c05_scaled = Decimal(gap_05) / Decimal(total_days)
    drift_09_ms = (Decimal(gap_09) / Decimal(10_000)) / Decimal(total_days)
    drift_05_ms = (Decimal(gap_05) / Decimal(10_000)) / Decimal(total_days)

    run_v = anchor["u_first"]
    run_d = 0
    max_pre_09 = Decimal("-999999999")
    max_pre_05 = Decimal("-999999999")
    for t in targets:
        cat = (t["mo"], t["days"])
        dp = best_pk[cat]
        dn = best_net[cat]
        ub_09 = Decimal(run_v + dp["peak_gain"]) + c09_scaled * Decimal(run_d + t["days"] - 1)
        ub_05 = Decimal(run_v + dp["peak_gain"]) + c05_scaled * Decimal(run_d + t["days"] - 1)
        max_pre_09 = max(max_pre_09, ub_09)
        max_pre_05 = max(max_pre_05, ub_05)
        run_v += dn["net_delta"]
        run_d += t["days"]
        if run_d < total_days:
            max_pre_09 = max(max_pre_09, Decimal(run_v) + c09_scaled * Decimal(run_d))
            max_pre_05 = max(max_pre_05, Decimal(run_v) + c05_scaled * Decimal(run_d))

    q10 = Decimal("0.0000000001")
    q7 = Decimal("0.0000001")
    print("\n=== 4. MINIMUM ADDITIONAL CONSTANT DAILY DRIFT ===")
    print(f"Elapsed days (2026-11-01..2030-01-01): {total_days} days")
    print(f"To reach +0.9 s at 2030-01-01 00:00 : +{Decimal(gap_09)/Decimal(10_000):.4f} ms / {total_days} d = {drift_09_ms.quantize(q10, rounding=ROUND_HALF_UP)} ms/day")
    print(f"Max pre-2030-01-01 UB under c(+0.9) : +{(max_pre_09/Decimal(SCALE)).quantize(q7, rounding=ROUND_HALF_UP)} s (< +0.9000000 s)")
    print(f"To reach +0.5 s (sensitivity only)  : +{Decimal(gap_05)/Decimal(10_000):.4f} ms / {total_days} d = {drift_05_ms.quantize(q10, rounding=ROUND_HALF_UP)} ms/day")
    print(f"Max pre-2030-01-01 UB under c(+0.5) : +{(max_pre_05/Decimal(SCALE)).quantize(q7, rounding=ROUND_HALF_UP)} s (< +0.5000000 s)")

    print("\n=== 5. COUNTERFACTUAL CONTROLS & STRONGEST COUNTEREXAMPLES ===")
    c1_cur = anchor["u_first"]
    c1_pk = c1_cur
    for t in targets:
        pool = [d for d in donors if d["mo"] == t["mo"]]
        dn = max(pool, key=lambda x: (x["net_delta"], -int(x["ym"])))
        dp = max(pool, key=lambda x: (x["peak_gain"], -int(x["ym"])))
        c1_pk = max(c1_pk, c1_cur + dp["peak_gain"])
        c1_cur += dn["net_delta"]
        c1_pk = max(c1_pk, c1_cur)
    print(f"C1 Relaxed Feb (28d/29d mixed)      : terminal={fmt_s(c1_cur)} s, daily_max={fmt_s(c1_pk)} s, margin={fmt_s(LIMIT_09_INT - c1_pk)} s")

    c2_cur = anchor["u_first"]
    c2_pk = c2_cur
    c2_cross = None
    for t in targets:
        pool = [d for d in donors if d["days"] == t["days"]]
        dn = max(pool, key=lambda x: (x["net_delta"], -int(x["ym"])))
        dp = max(pool, key=lambda x: (x["peak_gain"], -int(x["ym"])))
        if c2_cross is None and (c2_cur + dp["peak_gain"] >= LIMIT_09_INT or c2_cur + dn["net_delta"] >= LIMIT_09_INT):
            c2_cross = t["ym"]
        c2_pk = max(c2_pk, c2_cur + dp["peak_gain"])
        c2_cur += dn["net_delta"]
        c2_pk = max(c2_pk, c2_cur)
    print(f"C2 Deseasonalized (length-only)     : terminal={fmt_s(c2_cur)} s, daily_max={fmt_s(c2_pk)} s, margin={fmt_s(LIMIT_09_INT - c2_pk)} s (crosses +0.9 s in {c2_cross})")

    for label, blks in [
        ("C3a 12m blocks + tail [12,12,12,2]", [12, 12, 12, 2]),
        ("C3b head + cal years  [2,12,12,12]", [2, 12, 12, 12]),
        ("C3c general block pos [12,12,2,12]", [12, 12, 2, 12]),
    ]:
        t_v, d_v, d_desc, segs = eval_contiguous_blocks(donors, targets, anchor["u_first"], blks)
        seg_str = ", ".join(f"{s[0]}<-{s[1]}({fmt_s(s[2])}s)" for s in segs)
        print(f"{label}  : terminal={fmt_s(t_v)} s, daily_max={fmt_s(d_v)} s at {d_desc}, margin={fmt_s(LIMIT_09_INT - d_v)} s")
        print(f"    Blocks: {seg_str}")

    t4, d4, desc4, segs4 = eval_contiguous_blocks(donors, targets, anchor["u_first"], [38])
    print(f"C4a Contiguous 38m (strict Feb len) : terminal={fmt_s(t4)} s, daily_max={fmt_s(d4)} s at {desc4}, margin={fmt_s(LIMIT_09_INT - d4)} s")
    print(f"    Window: {segs4[0][1]} (N_candidates={segs4[0][3]})")

    c4b_cands = []
    for i in range(len(donors) - 38 + 1):
        sub = donors[i : i + 38]
        if all(d_item["mo"] == t_item["mo"] for d_item, t_item in zip(sub, targets)):
            net = sum(x["net_delta"] for x in sub)
            run = 0
            bg = 0
            for x in sub:
                bg = max(bg, run + x["peak_gain"])
                run += x["net_delta"]
                bg = max(bg, run)
            c4b_cands.append((sub[0]["ym"], sub[-1]["ym"], net, bg))
    b4b_n = max(c4b_cands, key=lambda x: x[2])
    b4b_p = max(c4b_cands, key=lambda x: x[3])
    t4b = anchor["u_first"] + b4b_n[2]
    d4b = anchor["u_first"] + b4b_p[3]
    print(f"C4b Contiguous 38m (Feb len relaxed): terminal={fmt_s(t4b)} s, daily_max={fmt_s(d4b)} s ({b4b_p[0]}..{b4b_p[1]}), margin={fmt_s(LIMIT_09_INT - d4b)} s")

    print("\n=== 6. DETERMINISTIC +-3 SIGMA OBSERVATIONAL ERROR STRESS TEST ===")
    best_net_3s = {
        cat: max([d for d in donors if (d["mo"], d["days"]) == cat], key=lambda x: (x["net_delta_3s"], -int(x["ym"])))
        for cat in categories
    }
    best_pk_3s_any = {
        cat: max([d for d in donors if (d["mo"], d["days"]) == cat], key=lambda x: (x["peak_gain_3s_any"], -int(x["ym"])))
        for cat in categories
    }
    best_pk_3s_nom = {
        cat: max([d for d in donors if (d["mo"], d["days"]) == cat], key=lambda x: (x["peak_gain_3s_nom"], -int(x["ym"])))
        for cat in categories
    }

    e1_cur = anchor["u_first"] + 3 * anchor["e_first"]
    e1_pk_any = e1_cur
    e1_pk_any_desc = "2026-11-01"
    e1_pk_nom = e1_cur
    e1_pk_nom_desc = "2026-11-01"
    for t in targets:
        cat = (t["mo"], t["days"])
        dn3 = best_net_3s[cat]
        dpa = best_pk_3s_any[cat]
        dpn = best_pk_3s_nom[cat]
        if e1_cur + dpa["peak_gain_3s_any"] > e1_pk_any:
            e1_pk_any = e1_cur + dpa["peak_gain_3s_any"]
            e1_pk_any_desc = f"{t['ym']} (donor {dpa['ym']})"
        if e1_cur + dpn["peak_gain_3s_nom"] > e1_pk_nom:
            e1_pk_nom = e1_cur + dpn["peak_gain_3s_nom"]
            e1_pk_nom_desc = f"{t['yr']:04d}-{t['mo']:02d}-{dpn['max_day']:02d} (donor {dpn['ym']})"
        e1_cur += dn3["net_delta_3s"]
        if e1_cur > e1_pk_any:
            e1_pk_any = e1_cur
            e1_pk_any_desc = f"end_of_{t['ym']}"
        if e1_cur > e1_pk_nom:
            e1_pk_nom = e1_cur
            e1_pk_nom_desc = f"end_of_{t['ym']}"

    coeffs = [0] * len(rows)
    coeffs[-1] += 1
    e2_pk_any = anchor["u_first"] + 3 * anchor["e_first"]
    e2_pk_any_desc = "2026-11-01"
    run_nom = anchor["u_first"]
    for t in targets:
        cat = (t["mo"], t["days"])
        err_d1 = sum(3 * abs(coeffs[j]) * rows[j]["e_first"] for j in range(len(rows)))
        if run_nom + err_d1 > e2_pk_any:
            e2_pk_any = run_nom + err_d1
            e2_pk_any_desc = f"{t['ym']}-01"
        for d_p in [d for d in donors if (d["mo"], d["days"]) == cat]:
            c_idx_old = coeffs[d_p["idx"]]
            err_r = (
                err_d1
                - 3 * abs(c_idx_old) * rows[d_p["idx"]]["e_first"]
                + 3 * abs(c_idx_old - 1) * rows[d_p["idx"]]["e_first"]
                + 3 * d_p["e_max"]
            )
            cand_r = run_nom + d_p["peak_gain"] + err_r
            if cand_r > e2_pk_any:
                e2_pk_any = cand_r
                e2_pk_any_desc = f"{t['ym']} (donor {d_p['ym']})"
        dn3 = best_net_3s[cat]
        run_nom += dn3["net_delta"]
        coeffs[dn3["idx"]] -= 1
        coeffs[dn3["idx"] + 1] += 1
    e2_term = run_nom + sum(3 * abs(coeffs[j]) * rows[j]["e_first"] for j in range(len(rows)))
    if e2_term > e2_pk_any:
        e2_pk_any = e2_term
        e2_pk_any_desc = "2030-01-01"

    net_changed = [cat for cat in categories if best_net_3s[cat]["ym"] != best_net[cat]["ym"]]
    pk_changed_any = [cat for cat in categories if best_pk_3s_any[cat]["ym"] != best_pk[cat]["ym"]]
    pk_changed_nom = [cat for cat in categories if best_pk_3s_nom[cat]["ym"] != best_pk[cat]["ym"]]

    print(f"Uncoupled +-3s Terminal UB (E1)     : {fmt_s(e1_cur)} s (margin: {fmt_s(LIMIT_09_INT - e1_cur)} s)")
    print(f"Coupled   +-3s Terminal UB (E2)     : {fmt_s(e2_term)} s (margin: {fmt_s(LIMIT_09_INT - e2_term)} s)")
    print(f"Uncoupled +-3s Daily UB (any day)   : {fmt_s(e1_pk_any)} s in {e1_pk_any_desc} (margin: {fmt_s(LIMIT_09_INT - e1_pk_any)} s)")
    print(f"Coupled   +-3s Daily UB (any day)   : {fmt_s(e2_pk_any)} s in {e2_pk_any_desc} (margin: {fmt_s(LIMIT_09_INT - e2_pk_any)} s)")
    print(f"Uncoupled +-3s Daily UB (nom max_d) : {fmt_s(e1_pk_nom)} s at {e1_pk_nom_desc}")
    print(f"Net-increment donors changed (+-3s) : {len(net_changed)}/13 ({net_changed})")
    print(f"Peak donors changed (any-day +-3s)  : {len(pk_changed_any)}/13 (months {[c[0] for c in pk_changed_any]})")
    print(f"Peak donors changed (nom-day +-3s)  : {len(pk_changed_nom)}/13 (months {[c[0] for c in pk_changed_nom]})")

    print("\n=== 7. POST-2026-11 MONTHLY IERS ENVELOPE INVALIDATION TRIGGERS ===")
    for cat in categories:
        dn = best_net[cat]
        dp = best_pk[cat]
        print(
            f"Mo={cat[0]:02d} ({cat[1]}d): "
            f"Net_record_broken if d(UT1-TAI) > {fmt_s(dn['net_delta'])} s ({dn['ym']}) | "
            f"Peak_record_broken if max_gain > {fmt_s(dp['peak_gain'])} s ({dp['ym']}@d{dp['max_day']:02d})"
        )


if __name__ == "__main__":
    main()
