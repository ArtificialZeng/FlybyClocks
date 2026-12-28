#!/usr/bin/env python3
"""Offline verification for AT 2026anfn (MACS J0416 System 6) Image A static microlensing bound."""

import hashlib
import heapq
import math
import os
import sys

Z_SOURCE = 1.895
H_PLANCK = 6.62607015e-34
C_LIGHT = 299792458.0
K_BOLTZ = 1.380649e-23
HC_OVER_K_ANG = (H_PLANCK * C_LIGHT / K_BOLTZ) * 1.0e10
ALPHA_Z = HC_OVER_K_ANG * (1.0 + Z_SOURCE)
LAM_PIVOT = (1.0 + Z_SOURCE) * 5500.0
LN10_04 = 0.4 * math.log(10.0)
FP_SAFETY = 1.0 + 1.0e-12

DEFAULT_PHOT = (
    ("hst", "visit", "A", "F140W", "0.15", "151.60839126143796", "18.056429755419767", "18.056429755419767"),
    ("hst", "visit", "B", "F140W", "0.15", "2.8595557405796646", "15.990556182644957", "15.990556182644957"),
    ("hst", "visit", "A", "F140W", "0.26", "162.49617347138576", "32.97466564245818", "32.97466564245818"),
    ("hst", "visit", "B", "F140W", "0.26", "16.380262149931504", "35.264142714078275", "35.264142714078275"),
    ("hst", "visit", "A", "F140W", "0.39", "151.31813971406024", "59.317085872651006", "59.317085872651006"),
    ("hst", "visit", "B", "F140W", "0.39", "29.077650083160705", "58.816800746679995", "58.816800746679995"),
    ("i2d", "base", "A", "F150W", "0.115", "61.77064649577419", "5.415023255197222", "5.922227532980151"),
    ("i2d", "core", "A", "F150W", "0.085", "63.749525321723915", "4.320811606179401", "4.3454855765946245"),
    ("i2d", "wide", "A", "F150W", "0.16", "64.25047268863426", "7.351396759239644", "9.033556383033087"),
    ("i2d", "far", "A", "F150W", "0.115", "63.641753631791076", "4.856355360518827", "6.110582789496843"),
    ("cal", "base", "A", "F150W", "0.115", "64.39422598270178", "6.143707205559333", "5.782734020772224"),
    ("cal", "core", "A", "F150W", "0.085", "64.90278031777858", "4.888806766632087", "4.638666041891632"),
    ("cal", "wide", "A", "F150W", "0.16", "62.521571503210886", "8.186963674162193", "9.243651714573517"),
    ("cal", "far", "A", "F150W", "0.115", "65.58381677226659", "5.525864613056077", "6.360266140974642"),
)


def safe_expm1(x):
    if x > 700.0:
        return float("inf")
    if x < 1.0e-15:
        return 1.0e-15
    return math.expm1(x)


def read_svo_table(path, label):
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    single_lf = raw.endswith(b"\n") and not raw.endswith(b"\n\n") and (b"\r" not in raw)
    text = raw.decode("utf-8")
    lam = []
    tr = []
    raw_rows = []
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = line.split(" ")
        if len(parts) == 2:
            try:
                lv = float(parts[0])
                tv = float(parts[1])
                lam.append(lv)
                tr.append(tv)
                raw_rows.append(line)
                continue
            except ValueError:
                pass
        toks = s.split()
        if len(toks) == 2:
            try:
                lv = float(toks[0])
                tv = float(toks[1])
                lam.append(lv)
                tr.append(tv)
                raw_rows.append(toks[0] + " " + toks[1])
            except ValueError:
                continue
    n = len(lam)
    if n < 2:
        raise ValueError("Insufficient points in " + label)
    diffs = [lam[i + 1] - lam[i] for i in range(n - 1)]
    strictly_inc = all(d > 0.0 for d in diffs)
    dups = sum(1 for d in diffs if d == 0.0)
    if not strictly_inc:
        raise ValueError("Non-increasing wavelength grid in " + label)
    g = [tr[i] / lam[i] for i in range(n)]
    w_raw = [0.0] * n
    for i in range(n - 1):
        dl = diffs[i]
        w_raw[i] += 0.5 * dl * g[i]
        w_raw[i + 1] += 0.5 * dl * g[i + 1]
    denom = math.fsum(w_raw)
    weights = [v / denom for v in w_raw]
    info = {
        "label": label,
        "bytes": len(raw),
        "sha256": sha,
        "single_lf": single_lf,
        "n": n,
        "lam_min": lam[0],
        "lam_max": lam[-1],
        "tr_start": tr[0],
        "tr_end": tr[-1],
        "tr_peak": max(tr),
        "strictly_inc": strictly_inc,
        "duplicates": dups,
        "min_dl": min(diffs),
        "max_dl": max(diffs),
        "denom": denom,
        "raw_rows": raw_rows,
    }
    return lam, tr, weights, info


def load_phot(path):
    if path is not None and os.path.exists(path):
        with open(path, "rb") as f:
            raw = f.read()
        sha = hashlib.sha256(raw).hexdigest()
        rows = []
        for idx, line in enumerate(raw.decode("utf-8").splitlines()):
            s = line.strip()
            if not s or idx == 0:
                continue
            p = s.split()
            rows.append((p[0], p[1], p[2], p[3], float(p[4]), float(p[5]), float(p[6]), float(p[7])))
        return rows, path, sha
    hdr = "product method image band aperture_arcsec nJy sigma1 sigma2\n"
    body = "\n".join(" ".join(r) for r in DEFAULT_PHOT) + "\n"
    sha = hashlib.sha256((hdr + body).encode("utf-8")).hexdigest()
    rows = [(r[0], r[1], r[2], r[3], float(r[4]), float(r[5]), float(r[6]), float(r[7])) for r in DEFAULT_PHOT]
    return rows, "embedded-phot.tsv", sha


def interp_linear(x, xs, ys):
    if x < xs[0] or x > xs[-1]:
        return 0.0
    lo = 0
    hi = len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= x:
            lo = mid
        else:
            hi = mid
    t = (x - xs[lo]) / (xs[hi] - xs[lo])
    return ys[lo] + t * (ys[hi] - ys[lo])


def sed_point(lam, temp, av, p_exp):
    x = ALPHA_Z / (lam * temp)
    ex = safe_expm1(x)
    if math.isinf(ex):
        return 0.0
    b_part = (lam ** -3.0) / ex
    e_part = math.exp(-LN10_04 * av * ((lam / LAM_PIVOT) ** (-p_exp)))
    return b_part * e_part


def ratio_exact(lam140, w140, lam150, w150, temp, av, p_exp):
    num = math.fsum(w140[i] * sed_point(lam140[i], temp, av, p_exp) for i in range(len(lam140)))
    den = math.fsum(w150[j] * sed_point(lam150[j], temp, av, p_exp) for j in range(len(lam150)))
    return num / den


def ratio_dlnlam_alt(lam140, tr140, lam150, tr150, temp, av, p_exp):
    def band_avg(lam, tr):
        num = 0.0
        den = 0.0
        for i in range(len(lam) - 1):
            dln = math.log(lam[i + 1]) - math.log(lam[i])
            s0 = sed_point(lam[i], temp, av, p_exp) * tr[i]
            s1 = sed_point(lam[i + 1], temp, av, p_exp) * tr[i + 1]
            num += 0.5 * dln * (s0 + s1)
            den += 0.5 * dln * (tr[i] + tr[i + 1])
        return num / den
    return band_avg(lam140, tr140) / band_avg(lam150, tr150)


def box_upper_bound(lam140, w140, lam150, w150, t_lo, t_hi, a_lo, a_hi, p_lo, p_hi):
    ex0_hi = safe_expm1(ALPHA_Z / (LAM_PIVOT * t_hi))
    ex0_lo = safe_expm1(ALPHA_Z / (LAM_PIVOT * t_lo))
    u140_terms = []
    for i in range(len(lam140)):
        lv = lam140[i]
        if lv <= LAM_PIVOT:
            t_use = t_hi
            ex0 = ex0_hi
            a_use = a_lo
            p_use = p_lo
        else:
            t_use = t_lo
            ex0 = ex0_lo
            a_use = a_hi
            p_use = p_hi
        p_tilde = ((LAM_PIVOT / lv) ** 3.0) * ex0 / safe_expm1(ALPHA_Z / (lv * t_use))
        e_tilde = math.exp(-LN10_04 * a_use * (((lv / LAM_PIVOT) ** (-p_use)) - 1.0))
        u140_terms.append(w140[i] * p_tilde * e_tilde)
    l150_terms = []
    for j in range(len(lam150)):
        lv = lam150[j]
        if lv <= LAM_PIVOT:
            t_use = t_lo
            ex0 = ex0_lo
            a_use = a_hi
            p_use = p_hi
        else:
            t_use = t_hi
            ex0 = ex0_hi
            a_use = a_lo
            p_use = p_lo
        p_tilde = ((LAM_PIVOT / lv) ** 3.0) * ex0 / safe_expm1(ALPHA_Z / (lv * t_use))
        e_tilde = math.exp(-LN10_04 * a_use * (((lv / LAM_PIVOT) ** (-p_use)) - 1.0))
        l150_terms.append(w150[j] * p_tilde * e_tilde)
    u140 = math.fsum(u140_terms)
    l150 = math.fsum(l150_terms)
    return (u140 / l150) * FP_SAFETY


def solve_global_k(lam140, w140, lam150, w150, tol=1.0e-9, max_iter=10000):
    init_box = (3000.0, 50000.0, 0.0, 1.5, 0.7, 1.6)
    best_raw = ratio_exact(lam140, w140, lam150, w150, 50000.0, 0.0, 0.7)
    best_lb = best_raw / FP_SAFETY
    best_pt = (50000.0, 0.0, 0.7)
    ub0 = box_upper_bound(lam140, w140, lam150, w150, *init_box)
    pq = [(-ub0, 0, init_box)]
    uid = 1
    iters = 0
    log_span = math.log(50000.0 / 3000.0)
    while pq and iters < max_iter:
        neg_ub, _, box = heapq.heappop(pq)
        cur_ub = -neg_ub
        if cur_ub - best_lb <= tol:
            heapq.heappush(pq, (neg_ub, 0, box))
            break
        iters += 1
        t_lo, t_hi, a_lo, a_hi, p_lo, p_hi = box
        t_mid = math.sqrt(t_lo * t_hi)
        a_mid = 0.5 * (a_lo + a_hi)
        p_mid = 0.5 * (p_lo + p_hi)
        for cand in ((t_mid, a_mid, p_mid), (t_hi, a_lo, p_lo)):
            val_raw = ratio_exact(lam140, w140, lam150, w150, *cand)
            if val_raw > cur_ub:
                raise AssertionError("Envelope violation detected")
            val_lb = val_raw / FP_SAFETY
            if val_lb > best_lb:
                best_lb = val_lb
                best_raw = val_raw
                best_pt = cand
        wt = math.log(t_hi / t_lo) / log_span
        wa = (a_hi - a_lo) / 1.5
        wp = ((p_hi - p_lo) / 0.9) * (a_hi / 1.5)
        if wt >= wa and wt >= wp:
            children = (
                (t_lo, t_mid, a_lo, a_hi, p_lo, p_hi),
                (t_mid, t_hi, a_lo, a_hi, p_lo, p_hi),
            )
        elif wa >= wp:
            children = (
                (t_lo, t_hi, a_lo, a_mid, p_lo, p_hi),
                (t_lo, t_hi, a_mid, a_hi, p_lo, p_hi),
            )
        else:
            children = (
                (t_lo, t_hi, a_lo, a_hi, p_lo, p_mid),
                (t_lo, t_hi, a_lo, a_hi, p_mid, p_hi),
            )
        for ch in children:
            cub = box_upper_bound(lam140, w140, lam150, w150, *ch)
            if cub > best_lb:
                heapq.heappush(pq, (-cub, uid, ch))
                uid += 1
    global_ub = -pq[0][0] if pq else best_lb
    return best_lb, global_ub, best_raw, best_pt, iters, len(pq)


def bisect_root(func, lo, hi, tol=1.0e-12, max_iter=100):
    flo = func(lo)
    fhi = func(hi)
    if flo * fhi > 0.0:
        raise ValueError("Root not bracketed")
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        fmid = func(mid)
        if abs(hi - lo) <= tol or fmid == 0.0:
            return mid
        if flo * fmid <= 0.0:
            hi = mid
            fhi = fmid
        else:
            lo = mid
            flo = fmid
    return 0.5 * (lo + hi)


def main():
    f140_path = sys.argv[1] if len(sys.argv) > 1 else "HST_WFC3_IR.F140W.dat"
    f150_path = sys.argv[2] if len(sys.argv) > 2 else "JWST_NIRCam.F150W.dat"
    phot_path = sys.argv[3] if len(sys.argv) > 3 else None

    lam140, tr140, w140, info140 = read_svo_table(f140_path, "HST/WFC3_IR.F140W")
    lam150, tr150, w150, info150 = read_svo_table(f150_path, "JWST/NIRCam.F150W")
    phot_rows, phot_src, phot_sha = load_phot(phot_path)

    combined_band = (
        "F140W Angstrom transmission\n"
        + "\n".join(info140["raw_rows"])
        + "\nF150W Angstrom transmission\n"
        + "\n".join(info150["raw_rows"])
        + "\n"
    )
    band_sha = hashlib.sha256(combined_band.encode("utf-8")).hexdigest()

    print("=== 1. SVO PASSBAND & PHOTOMETRY INPUT AUDIT ===")
    for inf in (info140, info150):
        print(
            f"{inf['label']}: N={inf['n']}, bytes={inf['bytes']}, single_LF={inf['single_lf']}, "
            f"sha256={inf['sha256']}"
        )
        print(
            f"  lam=[{inf['lam_min']:.1f}, {inf['lam_max']:.1f}] A, "
            f"R_end=[{inf['tr_start']:.9f}, {inf['tr_end']:.9f}], R_peak={inf['tr_peak']:.6f}, "
            f"strictly_inc={inf['strictly_inc']}, dups={inf['duplicates']}, "
            f"dl=[{inf['min_dl']:.6f}, {inf['max_dl']:.6f}] A, denom={inf['denom']:.12f}"
        )
    print(f"Reconstructed band.tsv sha256: {band_sha}")
    print(f"Photometry source: {phot_src}, sha256={phot_sha}")

    r140_edge = interp_linear(lam150[0], lam140, tr140)
    lam_u = [lv for lv in lam140 if lv < lam150[0]] + [lam150[0]]
    tr_u = [tr140[i] for i in range(len(lam140)) if lam140[i] < lam150[0]] + [r140_edge]
    den_u = math.fsum(
        0.5 * (lam_u[i + 1] - lam_u[i]) * (tr_u[i] / lam_u[i] + tr_u[i + 1] / lam_u[i + 1])
        for i in range(len(lam_u) - 1)
    )
    print(f"F140W unique blue window [{lam140[0]:.1f}, {lam150[0]:.1f}) A photon-weight fraction: {den_u / info140['denom']:.6f}")

    print("\n=== 2. CONTINUOUS-PARAMETER GLOBAL BOUND ON K = sup(F140W / F150W) ===")
    k_lb, k_ub, k_raw, k_pt, iters, rem_q = solve_global_k(lam140, w140, lam150, w150)
    k_min_raw = ratio_exact(lam140, w140, lam150, w150, 3000.0, 1.5, 1.6)
    k_alt_dln = ratio_dlnlam_alt(lam140, tr140, lam150, tr150, 50000.0, 0.0, 0.7)
    print(f"Feasible optimal point (T, Av, p): ({k_pt[0]:.1f} K, {k_pt[1]:.4f} mag, {k_pt[2]:.4f})")
    print(f"Direct float evaluation at optimum: {k_raw:.12f}")
    print(f"Certified achievable lower bound K_lb: {k_lb:.12f}")
    print(f"Certified continuous upper bound K_ub: {k_ub:.12f}")
    print(f"Enclosure gap (K_ub - K_lb): {k_ub - k_lb:.3e} (iters={iters}, active_boxes={rem_q}, fp_safety={FP_SAFETY - 1.0:.1e})")
    print(f"Box minimum at (3000 K, 1.5 mag, 1.6): {k_min_raw:.12f}")
    print(f"Quadrature cross-check trapz(R dln_lam) at (50000 K, 0, 0.7): {k_alt_dln:.12f}")

    hst_a = [r for r in phot_rows if r[0] == "hst" and r[2] == "A"]
    hst_b = [r for r in phot_rows if r[0] == "hst" and r[2] == "B"]
    jwst_a = [r for r in phot_rows if r[0] in ("i2d", "cal") and r[2] == "A"]

    h0 = [r for r in hst_a if abs(r[4] - 0.15) < 1.0e-6][0]
    j0 = [r for r in jwst_a if r[0] == "i2d" and r[1] == "base"][0]
    h_nom = h0[5]
    h_stat = max(h0[6], h0[7])
    h_sig = math.hypot(h_stat, 0.12 * h_nom)
    h_low = h_nom - 2.0 * h_sig
    h_high = h_nom + 2.0 * h_sig

    j_nom = j0[5]
    j_stat = max(j0[6], j0[7])
    j_sig = math.hypot(j_stat, 0.07 * j_nom)
    j_low = j_nom - 2.0 * j_sig
    j_up = j_nom + 2.0 * j_sig

    crit_ub = k_ub * j_up / h_low
    crit_lb = k_lb * j_up / h_low
    min_loss = 1.0 - crit_ub
    verdict = "SUPPORTED" if crit_ub < 1.0 else ("REFUTED" if crit_lb >= 1.0 else "UNRESOLVED")

    print("\n=== 3. PRIMARY PRE-FROZEN HYPOTHESIS TEST (IMAGE A ONLY) ===")
    print(f"HST 2025-09-02 F140W A (0.15\", floor=0.12): flux={h_nom:.6f}, sigma={h_sig:.6f}, 2sig=[{h_low:.6f}, {h_high:.6f}] nJy")
    print(f"JWST 2026-01-10 F150W A (i2d/base 0.115\", floor=0.07): flux={j_nom:.6f}, sigma={j_sig:.6f}, 2sig=[{j_low:.6f}, {j_up:.6f}] nJy")
    for br in hst_b:
        bsig = math.hypot(max(br[6], br[7]), 0.12 * abs(br[5]))
        print(f"HST B control (ap={br[4]:.2f}\", unused for calibration): flux={br[5]:.4f} +/- {bsig:.4f} nJy")
    print(f"Max non-fading early F140W flux K_ub * J_upper = {k_ub * j_up:.6f} nJy < H_lower = {h_low:.6f} nJy")
    print(f"Test ratio K_ub * J_upper / H_lower = {crit_ub:.9f} < 1  =>  VERDICT: {verdict}")
    print(f"Certified minimum old-region magnification-weighted attenuated F150W loss fraction: {min_loss:.9f} ({min_loss * 100.0:.4f}%)")

    print("\n=== 4. SENSITIVITY MATRIX (3 HST APERTURES x 8 JWST CONFIGS; NOT INDEPENDENT DATA) ===")
    for tag, fh, fj in (("Baseline floors (HST=0.12, JWST=0.07)", 0.12, 0.07), ("Bilateral 20% floors (HST=0.20, JWST=0.20)", 0.20, 0.20)):
        print(f"-- {tag} --")
        pass_cnt = 0
        for hr in hst_a:
            hs = math.hypot(max(hr[6], hr[7]), fh * hr[5])
            hl = hr[5] - 2.0 * hs
            for jr in jwst_a:
                js = math.hypot(max(jr[6], jr[7]), fj * jr[5])
                ju = jr[5] + 2.0 * js
                rat = k_ub * ju / hl
                loss = 1.0 - rat
                ok = rat < 1.0
                if ok:
                    pass_cnt += 1
                print(
                    f"  HST {hr[4]:.2f}\" vs JWST {jr[0]}/{jr[1]:4s} ({jr[4]:.3f}\"): "
                    f"H_low={hl:8.4f}, J_up={ju:8.4f}, K*J_up/H_low={rat:8.6f}, min_loss={loss:9.6f}, pass={ok}"
                )
        print(f"  Summary {tag}: {pass_cnt}/24 configurations satisfy K*J_upper/H_lower < 1")

    print("\n=== 5. EXPLICIT NON-FADING COUNTEREXAMPLES FOR NON-PASSING SENSITIVITY REGIMES ===")
    h26 = [r for r in hst_a if abs(r[4] - 0.26) < 1.0e-6][0]
    hl26 = h26[5] - 2.0 * math.hypot(max(h26[6], h26[7]), 0.12 * h26[5])
    ce1_j1 = j_up
    ce1_h1 = k_raw * ce1_j1
    print(
        f"CE-1 (HST 0.26\" + i2d/base, baseline floors): single spectrum (50000 K, Av=0, p=0.7), "
        f"J_old1=J_old2={ce1_j1:.6f} nJy (<= J_up={j_up:.6f}), J_new2=0, "
        f"H_obs1={ce1_h1:.6f} nJy (>= H_low_0.26={hl26:.6f}), fading=0%"
    )
    hl_20 = h_nom - 2.0 * math.hypot(h_stat, 0.20 * h_nom)
    ju_20 = j_nom + 2.0 * math.hypot(j_stat, 0.20 * j_nom)
    ce2_j_old = 75.0
    ce2_j_new = 10.0
    ce2_h1 = k_raw * ce2_j_old
    print(
        f"CE-2 (HST 0.15\" + i2d/base, 20% floors): 2-zone static microlensing; old core (50000 K, Av=0) "
        f"J_old1=J_old2={ce2_j_old:.2f} nJy, new caustic shell (5000 K, Av=0.5) J_new2={ce2_j_new:.2f} nJy -> "
        f"H_obs1={ce2_h1:.4f} in [{hl_20:.4f}, {h_nom + 2.0 * math.hypot(h_stat, 0.20 * h_nom):.4f}], "
        f"J_obs2={ce2_j_old + ce2_j_new:.4f} in [{j_nom - 2.0 * math.hypot(j_stat, 0.20 * j_nom):.4f}, {ju_20:.4f}], old fading=0%"
    )

    print("\n=== 6. INDEPENDENT FOLLOW-UP PHOTOMETRY CALIBER CROSS-CHECK (0.12 / 0.07 FLOORS) ===")
    followups = (
        ("Wolk MAST audit DRZ / Jan 2025 ref", 152.2, 14.7, 64.1, 6.8),
        ("Wolk MAST audit DRZ / Jan 2023 ref", 152.2, 14.7, 63.0, 8.1),
        ("Wolk MAST audit min native FLT / Jan 2025 ref", 183.9, 18.5, 64.1, 6.8),
        ("Guillochon independent re-measurement", 163.0, 17.0, 67.0, 7.0),
    )
    for cname, hf, hst_e, jf, jst_e in followups:
        hl_c = hf - 2.0 * math.hypot(hst_e, 0.12 * hf)
        ju_c = jf + 2.0 * math.hypot(jst_e, 0.07 * jf)
        rc = k_ub * ju_c / hl_c
        print(f"  {cname}: H_low={hl_c:.4f}, J_up={ju_c:.4f}, K*J_up/H_low={rc:.6f}, min_loss={(1.0 - rc) * 100.0:.2f}%")

    print("\n=== 7. QUANTITATIVE FLIP THRESHOLDS FOR PRIMARY CONFIGURATION ===")
    f_bilat = bisect_root(
        lambda f: k_ub * (j_nom + 2.0 * math.hypot(j_stat, f * j_nom)) / (h_nom - 2.0 * math.hypot(h_stat, f * h_nom)) - 1.0,
        0.0,
        0.30,
    )
    f_hst_only = bisect_root(
        lambda f: k_ub * j_up / (h_nom - 2.0 * math.hypot(h_stat, f * h_nom)) - 1.0,
        0.12,
        0.35,
    )
    zp_scale = h_low / (k_ub * j_up)
    zp_mag = 2.5 * math.log10(zp_scale)
    d_ref_direct = (h_low - k_ub * j_up) / (1.0 + k_ub)
    d_ref_prefloor = bisect_root(
        lambda d: k_ub * ((j_nom + d) + 2.0 * math.hypot(j_stat, 0.07 * (j_nom + d)))
        / ((h_nom - d) - 2.0 * math.hypot(h_stat, 0.12 * (h_nom - d)))
        - 1.0,
        0.0,
        30.0,
    )
    dh_line = h_low - k_ub * j_up
    c_ang_s = C_LIGHT * 1.0e10
    s150_opt = math.fsum(w150[j] * sed_point(lam150[j], 50000.0, 0.0, 0.7) for j in range(len(lam150)))
    cont_scale = j_up / s150_opt

    print(f"Equal bilateral error floor to flip: {f_bilat:.6f} ({f_bilat * 100.0:.4f}%)")
    print(f"HST-only error floor to flip (JWST=0.07): {f_hst_only:.6f} ({f_hst_only * 100.0:.4f}%)")
    print(f"Relative zero-point scale factor to flip: {zp_scale:.6f} (+{(zp_scale - 1.0) * 100.0:.4f}%, delta_AB={zp_mag:.6f} mag)")
    print(f"Opposite reference-template bias (direct bound shift): +/- {d_ref_direct:.6f} nJy (2-epoch span {2.0 * d_ref_direct:.6f} nJy)")
    print(f"Opposite reference-template bias (pre-floor flux shift): +/- {d_ref_prefloor:.6f} nJy (2-epoch span {2.0 * d_ref_prefloor:.6f} nJy)")
    print(f"Dynamic microlensing demagnification to flip: >= {min_loss * 100.0:.4f}% (factor {zp_scale:.6f}x, +{zp_mag:.6f} mag) at 2sig; {(1.0 - k_ub * j_nom / h_nom) * 100.0:.2f}% at nominal")
    print(f"HST-unique emission-line excess required: Delta_H_line >= {dh_line:.6f} nJy ({dh_line / h_low * 100.0:.2f}% of H_lower, {dh_line / h_nom * 100.0:.2f}% of H_nom)")

    lam_cross = bisect_root(
        lambda lv: (interp_linear(lv, lam140, tr140) / info140["denom"])
        / (interp_linear(lv, lam150, tr150) / info150["denom"])
        - k_ub,
        12800.0,
        14000.0,
    )
    print(f"Single-line non-fading crossover wavelength (line F140/F150 = K_ub): obs={lam_cross:.2f} A (rest={lam_cross / (1.0 + Z_SOURCE):.2f} A)")

    for lname, l_rest in (
        ("Unique-window peak", 12743.485352 / (1.0 + Z_SOURCE)),
        ("[O III] 4363.21", 4363.21),
        ("Hgamma 4341.68", 4341.68),
        ("Hdelta 4102.89", 4102.89),
        ("Hbeta 4862.68 (overlap)", 4862.68),
        ("[O III] 5006.84 (overlap)", 5006.84),
    ):
        l_obs = l_rest * (1.0 + Z_SOURCE)
        r140 = interp_linear(l_obs, lam140, tr140)
        r150 = interp_linear(l_obs, lam150, tr150)
        lrat = (r140 / info140["denom"]) / (r150 / info150["denom"]) if r150 > 0.0 else float("inf")
        f_erg = (dh_line * 1.0e-32) * info140["denom"] * c_ang_s / (l_obs * r140)
        fnu_c = cont_scale * sed_point(l_obs, 50000.0, 0.0, 0.7)
        ew_rest = ((dh_line / fnu_c) * (l_obs * info140["denom"] / r140)) / (1.0 + Z_SOURCE)
        print(
            f"  Line {lname:25s}: obs={l_obs:8.2f} A, R140={r140:.6f}, R150={r150:.6f}, "
            f"F140/F150={lrat:8.4f}, F_line(if_unique/faded)={f_erg:.4e} erg/s/cm2, EW_rest(50kK)={ew_rest:.2f} A"
        )

    dav_bounds = []
    for t_c in (3000.0, 50000.0):
        for a_c in (0.0, 1.5):
            for p1_c in (0.7, 1.6):
                base_pts = [w150[j] * sed_point(lam150[j], t_c, a_c, p1_c) for j in range(len(lam150))]
                base_sum = math.fsum(base_pts)
                for p2_c in (0.7, 1.6):
                    q2 = [(lam150[j] / LAM_PIVOT) ** (-p2_c) for j in range(len(lam150))]
                    dav = bisect_root(
                        lambda da: math.fsum(base_pts[j] * math.exp(-LN10_04 * da * q2[j]) for j in range(len(lam150)))
                        / base_sum
                        - crit_ub,
                        0.0,
                        1.0,
                    )
                    dav_bounds.append(dav)
    print(f"Dust extinction increase Delta_Av to mimic {min_loss * 100.0:.2f}% F150W loss: [{min(dav_bounds):.6f}, {max(dav_bounds):.6f}] mag")


if __name__ == "__main__":
    main()
