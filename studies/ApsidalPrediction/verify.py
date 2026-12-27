import math
# --- Standalone Verification for PX01: Frozen-Direction Hold-Out Test on Four Added TNOs ---
Y0 = 196.261719
Y360 = 68.808594
OFFSET_DEG = 242.0
SVG_ROWS = [
    (1, 354.28125, "SC", 110.882812, 114.828125),
    (2, 355.039062, "SC", 101.300781, 105.246094),
    (3, 355.550781, "SC", 119.125, 123.070312),
    (4, 358.652344, "SC", 152.226562, 156.175781),
    (5, 359.960938, "SC", 153.273438, 157.222656),
    (6, 362.191406, "BB", 122.746094, 126.691406),
    (7, 367.304688, "BB", 122.425781, 126.375),
    (8, 373.039062, "new", 84.101562, 88.046875),
    (9, 374.328125, "new", 184.078125, 188.023438),
    (10, 376.742188, "BB", 143.765625, 147.714844),
    (11, 380.933594, "SC", 155.96875, 159.917969),
    (12, 383.058594, "SC", 104.351562, 108.296875),
    (13, 383.609375, "BB", 188.492188, 192.4375),
    (14, 386.542969, "BB", 146.726562, 150.675781),
    (15, 392.109375, "BB", 140.824219, 144.769531),
    (16, 396.90625, "BB", 110.742188, 114.6875),
    (17, 397.308594, "SC", 144.601562, 148.550781),
    (18, 414.421875, "BB", 126.410156, 130.355469),
    (19, 420.296875, "SC", 108.867188, 112.816406),
    (20, 423.609375, "BB", 149.777344, 153.726562),
    (21, 433.792969, "BB", 118.636719, 122.582031),
    (22, 488.671875, "BB", 130.664062, 134.613281),
    (23, 498.632812, "SC", 82.746094, 86.691406),
    (24, 509.074219, "new", 171.515625, 175.460938),
    (25, 547.046875, "new", 167.765625, 171.710938),
]
CATALOG_SETS = [
    ("Barycentric (Discovery/Horizons)", [192.9200, 270.8140, 306.3204, 316.9190]),
    ("Heliocentric 2025 (MPEC/JPL)", [192.9200, 270.99194, 306.82446, 317.08572]),
    ("MPEC Initial Discovery Osculating", [192.8890, 270.99194, 306.82446, 320.79177]),
]
def bessel_i0(x):
    half_sq = 0.25 * x * x
    term = 1.0
    total = 1.0
    m = 1
    while term > 1e-16 * total:
        term *= half_sq / (m * m)
        total += term
        m += 1
    return total
def bessel_i1(x):
    half = 0.5 * x
    half_sq = half * half
    term = half
    total = term
    m = 1
    while abs(term) > 1e-16 * abs(total):
        term *= half_sq / (m * (m + 1))
        total += term
        m += 1
    return total
def sup_delta_l(c_sum, n):
    if c_sum <= 0.0:
        return 0.0, 0.0
    target = c_sum / n
    if target >= 1.0:
        return float("inf"), float("inf")
    lo, hi = 0.0, 1.0
    while bessel_i1(hi) / bessel_i0(hi) < target:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if bessel_i1(mid) / bessel_i0(mid) < target:
            lo = mid
        else:
            hi = mid
    k_star = 0.5 * (lo + hi)
    val = k_star * c_sum - n * math.log(bessel_i0(k_star))
    return val, k_star
def circ_mean_std(angles_deg):
    n = len(angles_deg)
    s = sum(math.sin(math.radians(a)) for a in angles_deg) / n
    c = sum(math.cos(math.radians(a)) for a in angles_deg) / n
    mean_deg = math.degrees(math.atan2(s, c)) % 360.0
    r_bar = math.hypot(s, c)
    std_deg = math.degrees(math.sqrt(-2.0 * math.log(r_bar)))
    return mean_deg, r_bar, std_deg
def max_cos_1deg(theta_deg, mu_deg, eps_deg=1.0):
    diff = (theta_deg - mu_deg + 180.0) % 360.0 - 180.0
    if abs(diff) <= eps_deg:
        return 1.0
    c1 = math.cos(math.radians(diff - eps_deg))
    c2 = math.cos(math.radians(diff + eps_deg))
    return c1 if c1 >= c2 else c2
def main():
    dy = Y0 - Y360
    reconstructed = []
    for idx, x_val, grp, y_top, y_bot in SVG_ROWS:
        y_mid = 0.5 * (y_top + y_bot)
        shifted = (Y0 - y_mid) / dy * 360.0
        varpi = (shifted + OFFSET_DEG) % 360.0
        reconstructed.append((idx, x_val, grp, y_mid, shifted, varpi))
    print("=== 1. SVG ANGLE RECONSTRUCTION (25 OBJECTS) ===")
    for idx, x_val, grp, y_mid, shifted, varpi in reconstructed:
        print(f"Row {idx:2d} | x={x_val:10.6f} | {grp:3s} | y_mid={y_mid:10.6f} | varpi-242={shifted:8.4f} | varpi={varpi:8.4f}")
    bb_angs = [r[5] for r in reconstructed if r[2] == "BB"]
    old_angs = [r[5] for r in reconstructed if r[2] in ("BB", "SC")]
    all_angs = [r[5] for r in reconstructed]
    new_angs = [r[5] for r in reconstructed if r[2] == "new"]
    print("=== 2. TABLE 1 BENCHMARK CIRCULAR MEAN CHECK ===")
    benchmarks = [("BB21 (n=11)", bb_angs, 58, 52), ("SCT25 (n=21)", old_angs, 67, 66), ("SCT26 (n=25)", all_angs, 58, 84)]
    for name, arr, exp_m, exp_s in benchmarks:
        m_deg, r_bar, s_deg = circ_mean_std(arr)
        assert round(m_deg) == exp_m and round(s_deg) == exp_s, "Table 1 benchmark mismatch"
        print(f"{name}: mean={m_deg:.4f} deg (round {round(m_deg)}), std={s_deg:.4f} deg (round {round(s_deg)}), R={r_bar:.6f}")
    ln_i0_1 = math.log(bessel_i0(1.0))
    subsets = [
        ("All 4", [0, 1, 2, 3]),
        ("Drop Row 8", [1, 2, 3]),
        ("Drop Row 9", [0, 2, 3]),
        ("Drop Row 24", [0, 1, 3]),
        ("Drop Row 25", [0, 1, 2]),
    ]
    print("=== 3. FROZEN CENTERS (67 DEG, 126 DEG) & +-1 DEG WORST CASE ===")
    for mu in (67.0, 126.0):
        print(f"--- Frozen mu = {mu:.1f} deg ---")
        for s_name, idxs in subsets:
            n = len(idxs)
            c0 = sum(math.cos(math.radians(new_angs[i] - mu)) for i in idxs)
            cw = sum(max_cos_1deg(new_angs[i], mu, 1.0) for i in idxs)
            dl1 = c0 - n * ln_i0_1
            dl1_w = cw - n * ln_i0_1
            sup0, _ = sup_delta_l(c0, n)
            supw, _ = sup_delta_l(cw, n)
            assert c0 < 0.0 and cw < 0.0 and sup0 == 0.0 and supw == 0.0
            print(f"{s_name:11s} (n={n}): C={c0:+.6f}, dL(1)={dl1:+.6f}, LR(1)={math.exp(dl1):.6f}, sign(k>0)=NEG, sup=0.0 | +-1deg: Cw={cw:+.6f}, dLw(1)={dl1_w:+.6f}, LRw(1)={math.exp(dl1_w):.6f}, sign(k>0)=NEG")
    print("=== 4. DIRECTIONAL UNCERTAINTY & 3D PROJECTION SENSITIVITY ===")
    for s_name, idxs in subsets:
        n = len(idxs)
        c125 = sum(math.cos(math.radians(new_angs[i] - 125.0)) for i in idxs)
        dl125 = c125 - n * ln_i0_1
        cx = sum(math.cos(math.radians(new_angs[i])) for i in idxs)
        cy = sum(math.sin(math.radians(new_angs[i])) for i in idxs)
        mu_s = math.degrees(math.atan2(cy, cx)) % 360.0
        c_67_band = max(cx * math.cos(math.radians(g * 0.01)) + cy * math.sin(math.radians(g * 0.01)) for g in range(100, 13301))
        c_126_band = max(cx * math.cos(math.radians(g * 0.01)) + cy * math.sin(math.radians(g * 0.01)) for g in range(9100, 15401))
        sup_67, k_67 = sup_delta_l(c_67_band, n)
        sup_126, _ = sup_delta_l(c_126_band, n)
        print(f"{s_name:11s}: mu=125 dL(1)={dl125:+.6f} (C={c125:+.6f}) | [91,154] maxC={c_126_band:+.6f}, sup={sup_126:.6f} | [1,133] maxC={c_67_band:+.6f}, max_dL(1)={c_67_band-n*ln_i0_1:+.6f}, sup={sup_67:+.6f} (k={k_67:.4f}) | C>=0 win=[{(mu_s-90)%360:.2f},{(mu_s+90)%360:.2f}]")
    print("=== 5. DUAL-CONVENTION CATALOG CROSS-CHECK ===")
    for c_name, c_angs in CATALOG_SETS:
        for mu in (67.0, 126.0):
            c_all = sum(math.cos(math.radians(a - mu)) for a in c_angs)
            dl_all = c_all - 4 * ln_i0_1
            c_loo = max(sum(math.cos(math.radians(c_angs[j] - mu)) for j in range(4) if j != d) for d in range(4))
            dl_loo = c_loo - 3 * ln_i0_1
            assert c_all < 0.0 and c_loo < 0.0
            print(f"{c_name:33s} | mu={mu:5.1f} | All4 C={c_all:+.6f}, dL(1)={dl_all:+.6f}, LR(1)={math.exp(dl_all):.6f} | maxLOO C={c_loo:+.6f}, dL(1)={dl_loo:+.6f}, LR(1)={math.exp(dl_loo):.6f}")
    print("=== 6. FUTURE PERFECTLY ALIGNED OBJECTS AT KAPPA=1 ===")
    gain = 1.0 - ln_i0_1
    dl_best4_nom = sum(math.cos(math.radians(a - 67.0)) for a in new_angs) - 4 * ln_i0_1
    dl_best4_1deg = sum(max_cos_1deg(a, 67.0, 1.0) for a in new_angs) - 4 * ln_i0_1
    dl_best3_nom = sum(math.cos(math.radians(new_angs[i] - 126.0)) for i in (0, 1, 3)) - 3 * ln_i0_1
    dl_best3_1deg = sum(max_cos_1deg(new_angs[i], 126.0, 1.0) for i in (0, 1, 3)) - 3 * ln_i0_1
    cases = [
        ("Best 4-obj nominal (mu=67)", dl_best4_nom),
        ("Best 4-obj +-1deg (mu=67)", dl_best4_1deg),
        ("Best 3-obj LOO nominal (mu=126, drop R24)", dl_best3_nom),
        ("Best 3-obj LOO +-1deg (mu=126, drop R24)", dl_best3_1deg),
    ]
    for b_name, dl0 in cases:
        m2 = math.ceil((math.log(2.0) - dl0) / gain)
        m10 = math.ceil((math.log(10.0) - dl0) / gain)
        print(f"{b_name:41s}: dL0={dl0:+.6f} | LR>=2 needs m={m2} (exact {(math.log(2.0)-dl0)/gain:.4f}, LR={math.exp(dl0+m2*gain):.4f}) | LR>=10 needs m={m10} (exact {(math.log(10.0)-dl0)/gain:.4f}, LR={math.exp(dl0+m10*gain):.4f})")
    print("SELF-CHECK PASSED: ALL ASSERTIONS VERIFIED.")
if __name__ == "__main__":
    main()
