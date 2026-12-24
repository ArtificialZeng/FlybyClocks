import hashlib
import math
import random
from decimal import Decimal
# ----------------------------------------------------------------------
# Physical constants (IAU nominal values, SI) and frozen input dataset
# Source: Chae et al., arXiv:2601.21728v5 (2026-12-09), Tables 3 and 5
# ----------------------------------------------------------------------
GM_SUN_SI = 1.3271244e20
AU_M = 149597870700.0
KAU_M = 1000.0 * AU_M
EXPECTED_TABLE_SHA256 = "bc9a7f7231dba1a9aa25c53d23fcebee8c14b1af18658991a570bf939adf4c84"
RAW_TABLE = (
    "3 0.374 0.019 0.656 0.103 19.322 0.046 74.0 94.4 1.301 0.922\n"
    "59 0.389 0.009 -0.861 0.043 5.786 0.010 46.1 52.0 1.100 1.080\n"
    "25 0.577 0.009 -0.345 0.184 6.524 0.007 13.3 31.4 1.140 0.840\n"
    "32 0.351 0.008 -0.331 0.092 13.101 0.021 5.0 52.0 1.040 0.970\n"
    "33 0.216 0.010 -0.355 0.189 30.340 0.060 41.1 37.1 1.260 0.840\n"
    "36 0.346 0.006 -0.565 0.162 6.695 0.007 22.7 23.6 1.040 0.840\n"
    "39 0.474 0.006 -0.055 0.099 11.055 0.014 42.9 20.2 1.050 0.970\n"
    "42 0.205 0.005 -0.592 0.146 7.870 0.007 -7.3 7.3 0.820 0.700\n"
    "53 0.339 0.013 -0.458 0.043 4.839 0.008 98.8 56.1 1.150 1.030\n"
    "54 0.662 0.009 0.452 0.040 4.933 0.007 -18.5 50.6 1.120 1.100\n"
)
# ----------------------------------------------------------------------
def decimal_ulp(token_str):
    d = Decimal(token_str)
    return float(Decimal(10) ** d.as_tuple().exponent)
# ----------------------------------------------------------------------
def parse_frozen_table(text):
    records = []
    for line in text.strip().splitlines():
        tokens = line.split()
        oid = int(tokens[0])
        vals = [float(t) for t in tokens[1:]]
        ulps = [decimal_ulp(t) for t in tokens[1:]]
        records.append((oid, vals, ulps))
    return records
# ----------------------------------------------------------------------
def argmin_abs_in_interval(center, half_width):
    if abs(center) <= half_width:
        return 0.0
    return math.copysign(abs(center) - half_width, center)
# ----------------------------------------------------------------------
def evaluate_system(vals, g=1.5, k_err=1.0, mass_factor=1.10):
    vp, svp, vr, svr, s, ss, z, sz, ma, mb = vals
    s_star = argmin_abs_in_interval(s, k_err * ss)
    z_star = argmin_abs_in_interval(z, k_err * sz)
    vp_star = argmin_abs_in_interval(vp, k_err * svp)
    vr_star = argmin_abs_in_interval(vr, k_err * svr)
    s_min = abs(s_star)
    z_min = abs(z_star)
    vp_min = abs(vp_star)
    vr_min = abs(vr_star)
    r_min_kau = math.hypot(s_min, z_min)
    r_min_m = r_min_kau * KAU_M
    m_nom = ma + mb
    m_max = mass_factor * m_nom
    vesc_max_kms = math.sqrt(2.0 * g * GM_SUN_SI * m_max / r_min_m) / 1000.0
    if vp_min > vesc_max_kms:
        vr_cap_kms = float("nan")
        dvr_min_kms = float("inf")
        signed_dvr_kms = float("inf")
    else:
        vr_cap_kms = math.sqrt(max(0.0, vesc_max_kms * vesc_max_kms - vp_min * vp_min))
        dvr_min_kms = max(0.0, vr_min - vr_cap_kms)
        if vr_star >= 0.0:
            signed_dvr_kms = -dvr_min_kms
        else:
            signed_dvr_kms = dvr_min_kms
    return {
        "s_star": s_star,
        "z_star": z_star,
        "vp_star": vp_star,
        "vr_star": vr_star,
        "r_min_kau": r_min_kau,
        "m_nom": m_nom,
        "m_max": m_max,
        "vesc_max_kms": vesc_max_kms,
        "vr_cap_kms": vr_cap_kms,
        "dvr_min_kms": dvr_min_kms,
        "signed_dvr_kms": signed_dvr_kms,
    }
# ----------------------------------------------------------------------
def half_ulp_envelope(vals, ulps, g=1.5, k_err=1.0, mass_factor=1.10):
    vp, svp, vr, svr, s, ss, z, sz, ma, mb = vals
    h = [0.5 * u for u in ulps]
    fav_vals = [
        math.copysign(max(0.0, abs(vp) - h[0]), vp),
        svp + h[1],
        math.copysign(max(0.0, abs(vr) - h[2]), vr),
        svr + h[3],
        math.copysign(max(0.0, abs(s) - h[4]), s),
        ss + h[5],
        math.copysign(max(0.0, abs(z) - h[6]), z),
        sz + h[7],
        ma + h[8],
        mb + h[9],
    ]
    unf_vals = [
        math.copysign(abs(vp) + h[0], vp),
        max(0.0, svp - h[1]),
        math.copysign(abs(vr) + h[2], vr),
        max(0.0, svr - h[3]),
        math.copysign(abs(s) + h[4], s),
        max(0.0, ss - h[5]),
        math.copysign(abs(z) + h[6], z),
        max(0.0, sz - h[7]),
        max(0.0, ma - h[8]),
        max(0.0, mb - h[9]),
    ]
    res_fav = evaluate_system(fav_vals, g=g, k_err=k_err, mass_factor=mass_factor)
    res_unf = evaluate_system(unf_vals, g=g, k_err=k_err, mass_factor=mass_factor)
    return res_fav["dvr_min_kms"], res_unf["dvr_min_kms"]
# ----------------------------------------------------------------------
def inverse_thresholds(vals, tau_kms=0.050, g_ref=1.5, k_err=1.0, mass_factor=1.10):
    base = evaluate_system(vals, g=g_ref, k_err=k_err, mass_factor=mass_factor)
    s_min = abs(base["s_star"])
    r_min_m = base["r_min_kau"] * KAU_M
    vp_min = abs(base["vp_star"])
    vr_min = abs(base["vr_star"])
    vr_req = max(0.0, vr_min - tau_kms)
    vmin2_50_si = (vp_min * vp_min + vr_req * vr_req) * 1.0e6
    vmin2_0_si = (vp_min * vp_min + vr_min * vr_min) * 1.0e6
    g_min_50 = (r_min_m * vmin2_50_si) / (2.0 * GM_SUN_SI * base["m_max"])
    g_min_0 = (r_min_m * vmin2_0_si) / (2.0 * GM_SUN_SI * base["m_max"])
    m_min_50 = (r_min_m * vmin2_50_si) / (2.0 * g_ref * GM_SUN_SI)
    m_ratio_50 = m_min_50 / base["m_nom"]
    r_max_50_kau = (2.0 * g_ref * GM_SUN_SI * base["m_max"] / vmin2_50_si) / KAU_M
    if r_max_50_kau < s_min:
        z_max_50_kau = float("nan")
    else:
        z_max_50_kau = math.sqrt(max(0.0, r_max_50_kau * r_max_50_kau - s_min * s_min))
    r_max_0_kau = (2.0 * g_ref * GM_SUN_SI * base["m_max"] / vmin2_0_si) / KAU_M
    if r_max_0_kau < s_min:
        z_max_0_kau = float("nan")
    else:
        z_max_0_kau = math.sqrt(max(0.0, r_max_0_kau * r_max_0_kau - s_min * s_min))
    lo, hi = 0.0, 5.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if evaluate_system(vals, g=g_ref, k_err=mid, mass_factor=mass_factor)["dvr_min_kms"] <= tau_kms:
            hi = mid
        else:
            lo = mid
    return {
        "g_min_50": g_min_50,
        "g_min_0": g_min_0,
        "m_min_50": m_min_50,
        "m_ratio_50": m_ratio_50,
        "r_max_50_kau": r_max_50_kau,
        "z_max_50_kau": z_max_50_kau,
        "z_max_0_kau": z_max_0_kau,
        "k_crit_50": hi,
    }
# ----------------------------------------------------------------------
def fmt_num(val, digits=6):
    if math.isinf(val):
        return "INF"
    if math.isnan(val):
        return "EMPTY"
    return f"{val:.{digits}f}"
# ----------------------------------------------------------------------
def run_numerical_self_check(records):
    rng = random.Random(20261224)
    max_gap = 0.0
    for oid, vals, _ in records:
        vp, svp, vr, svr, s, ss, z, sz, ma, mb = vals
        analytic = evaluate_system(vals, g=1.5, k_err=1.0, mass_factor=1.10)["dvr_min_kms"]
        best = float("inf")
        s_pts = [s - ss, s, s + ss] + ([0.0] if s - ss <= 0.0 <= s + ss else [])
        z_pts = [z - sz, z, z + sz] + ([0.0] if z - sz <= 0.0 <= z + sz else [])
        vp_pts = [vp - svp, vp, vp + svp] + ([0.0] if vp - svp <= 0.0 <= vp + svp else [])
        vr_pts = [vr - svr, vr, vr + svr] + ([0.0] if vr - svr <= 0.0 <= vr + svr else [])
        m_pts = [ma + mb, 1.10 * (ma + mb)]
        for sp in s_pts:
            for zp in z_pts:
                for vpp in vp_pts:
                    for vrp in vr_pts:
                        for mp in m_pts:
                            vesc = math.sqrt(2.0 * 1.5 * GM_SUN_SI * mp / (math.hypot(sp, zp) * KAU_M)) / 1000.0
                            if abs(vpp) <= vesc:
                                cap = math.sqrt(max(0.0, vesc * vesc - vpp * vpp))
                                best = min(best, max(0.0, abs(vrp) - cap))
        for _ in range(5000):
            sp = rng.uniform(s - ss, s + ss)
            zp = rng.uniform(z - sz, z + sz)
            vpp = rng.uniform(vp - svp, vp + svp)
            vrp = rng.uniform(vr - svr, vr + svr)
            mp = rng.uniform(ma + mb, 1.10 * (ma + mb))
            vesc = math.sqrt(2.0 * 1.5 * GM_SUN_SI * mp / (math.hypot(sp, zp) * KAU_M)) / 1000.0
            if abs(vpp) <= vesc:
                cap = math.sqrt(max(0.0, vesc * vesc - vpp * vpp))
                best = min(best, max(0.0, abs(vrp) - cap))
        if best + 1.0e-15 < analytic:
            raise RuntimeError(f"Monotonicity check failed on ID {oid}")
        max_gap = max(max_gap, abs(best - analytic))
    return max_gap
# ----------------------------------------------------------------------
def main():
    actual_sha = hashlib.sha256(RAW_TABLE.encode("utf-8")).hexdigest()
    print(f"INPUT_BYTES: {len(RAW_TABLE.encode('utf-8'))}")
    print(f"INPUT_SHA256: {actual_sha}")
    print(f"SHA256_MATCH: {actual_sha == EXPECTED_TABLE_SHA256}")
    if actual_sha != EXPECTED_TABLE_SHA256:
        raise RuntimeError("Frozen input table SHA256 mismatch")
    records = parse_frozen_table(RAW_TABLE)
    max_gap = run_numerical_self_check(records)
    print(f"SELF_CHECK_MAX_GAP_KMS: {max_gap:.12e}")
    print("PRIMARY_TEST_G1.5_1SIGMA_1.10M (threshold = 0.050000 km/s):")
    print("ID | s_star | z_star | r_min | M_max | vesc_max | vp_star | vr_star | vr_cap | dvr_min | half_ulp_fav | half_ulp_unf | >0.050")
    violators = []
    for oid, vals, ulps in records:
        res = evaluate_system(vals, g=1.5, k_err=1.0, mass_factor=1.10)
        fav, unf = half_ulp_envelope(vals, ulps, g=1.5, k_err=1.0, mass_factor=1.10)
        exceeds = (res["dvr_min_kms"] > 0.050) and (fav > 0.050) and (unf > 0.050)
        if exceeds:
            violators.append((res["dvr_min_kms"], oid))
        print(
            f"{oid:2d} | {res['s_star']:6.3f} | {res['z_star']:6.1f} | {res['r_min_kau']:7.4f} | "
            f"{res['m_max']:6.4f} | {res['vesc_max_kms']:8.5f} | {res['vp_star']:7.3f} | {res['vr_star']:7.3f} | "
            f"{fmt_num(res['vr_cap_kms'], 5):>7s} | {fmt_num(res['dvr_min_kms'], 6):>8s} | "
            f"{fmt_num(fav, 6):>12s} | {fmt_num(unf, 6):>12s} | {exceeds}"
        )
    violators.sort(reverse=True)
    print(f"HYPOTHESIS_SUPPORTED: {len(violators) >= 1} (count={len(violators)}, ranked_IDs={[x[1] for x in violators]})")
    print("SENSITIVITY_GRID_DVR_MIN_KMS:")
    print("ID | g1.0_0s_1.0M | g1.0_1s_1.1M | g1.0_2s_1.1M | g1.4_0s_1.1M | g1.4_1s_1.1M | g1.4_2s_1.1M | g1.5_0s_1.0M | g1.5_0s_1.1M | g1.5_1s_1.1M | g1.5_2s_1.1M")
    for oid, vals, _ in records:
        g10_0 = evaluate_system(vals, g=1.0, k_err=0.0, mass_factor=1.00)["dvr_min_kms"]
        g10_1 = evaluate_system(vals, g=1.0, k_err=1.0, mass_factor=1.10)["dvr_min_kms"]
        g10_2 = evaluate_system(vals, g=1.0, k_err=2.0, mass_factor=1.10)["dvr_min_kms"]
        g14_0 = evaluate_system(vals, g=1.4, k_err=0.0, mass_factor=1.10)["dvr_min_kms"]
        g14_1 = evaluate_system(vals, g=1.4, k_err=1.0, mass_factor=1.10)["dvr_min_kms"]
        g14_2 = evaluate_system(vals, g=1.4, k_err=2.0, mass_factor=1.10)["dvr_min_kms"]
        g15_0n = evaluate_system(vals, g=1.5, k_err=0.0, mass_factor=1.00)["dvr_min_kms"]
        g15_0b = evaluate_system(vals, g=1.5, k_err=0.0, mass_factor=1.10)["dvr_min_kms"]
        g15_1 = evaluate_system(vals, g=1.5, k_err=1.0, mass_factor=1.10)["dvr_min_kms"]
        g15_2 = evaluate_system(vals, g=1.5, k_err=2.0, mass_factor=1.10)["dvr_min_kms"]
        print(
            f"{oid:2d} | {fmt_num(g10_0, 5):>12s} | {fmt_num(g10_1, 5):>12s} | {fmt_num(g10_2, 5):>12s} | "
            f"{fmt_num(g14_0, 5):>12s} | {fmt_num(g14_1, 5):>12s} | {fmt_num(g14_2, 5):>12s} | "
            f"{fmt_num(g15_0n, 5):>12s} | {fmt_num(g15_0b, 5):>12s} | {fmt_num(g15_1, 5):>12s} | {fmt_num(g15_2, 5):>12s}"
        )
    print("INVERSE_THRESHOLDS_FOR_50MS_AND_Z_LIMITS:")
    print("ID | g_min_50ms | g_min_0ms | M_min_50ms | M_min/M_nom | z_max_50ms_kau | z_max_0ms_kau | z_obs_1sigma_kau | k_crit_50ms")
    for oid, vals, _ in records:
        inv = inverse_thresholds(vals, tau_kms=0.050, g_ref=1.5, k_err=1.0, mass_factor=1.10)
        z0, sz0 = vals[6], vals[7]
        print(
            f"{oid:2d} | {inv['g_min_50']:10.5f} | {inv['g_min_0']:9.5f} | {inv['m_min_50']:10.4f} | {inv['m_ratio_50']:11.4f} | "
            f"{fmt_num(inv['z_max_50_kau'], 3):>14s} | {fmt_num(inv['z_max_0_kau'], 3):>13s} | "
            f"[{z0 - sz0:6.1f}, {z0 + sz0:6.1f}] | {inv['k_crit_50']:11.5f}"
        )
# ----------------------------------------------------------------------
if __name__ == "__main__":
    main()
