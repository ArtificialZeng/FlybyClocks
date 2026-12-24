import hashlib
import itertools
import math
import sys
import numpy as np
import scipy
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.stats import chi2

TR02_RAW = """BEGIN TR02
center_um delta_um h_ppm err_h b_ppm err_b
0.75 0.2 3689 84 7663 121
0.99 0.042 3503 71 7415 110
1.07 0.039 3578 62 7365 94
1.15 0.034 3607 70 7259 105
1.21 0.027 3426 92 7519 126
1.26 0.028 3552 83 7456 125
1.32 0.029 3571 85 7216 126
1.39 0.039 3453 67 7415 98
1.47 0.040 3658 62 7315 88
1.55 0.040 3544 62 7393 97
1.62 0.030 3174 73 6919 107
1.68 0.030 3560 69 7322 104
1.75 0.039 3581 62 7650 91
1.84 0.048 3548 64 7429 96
1.94 0.056 3583 61 7376 83
2.05 0.054 3593 63 7388 87
2.15 0.044 3594 62 7423 93
2.24 0.043 3590 60 7384 92
2.33 0.050 3488 58 7598 85
2.43 0.056 3572 65 7391 97
2.57 0.076 3491 66 7545 93
2.73 0.087 3534 66 7492 94
2.92 0.102 3435 65 7600 94
3.12 0.102 3496 64 7600 90
3.32 0.096 3557 64 7371 91
3.51 0.096 3558 66 7465 94
3.71 0.097 3555 67 7298 96
3.91 0.102 3547 64 7553 94
4.14 0.130 3523 65 7385 97
4.46 0.195 3493 73 7405 104
5.16 0.497 3567 70 7357 99
END TR02
"""

EXPECTED_TR02_BYTES = 907
EXPECTED_TR02_SHA256 = (
    "b31df19eec82507473c8b41da38d6827299ba90f5dae69d3e4a6c0a6bd9c6b94"
)


def parse_and_verify_input():
    raw_bytes = TR02_RAW.encode("utf-8")
    n_bytes = len(raw_bytes)
    digest = hashlib.sha256(raw_bytes).hexdigest()
    assert n_bytes == EXPECTED_TR02_BYTES, f"Byte mismatch: {n_bytes}"
    assert digest == EXPECTED_TR02_SHA256, f"SHA256 mismatch: {digest}"
    lines = TR02_RAW.strip().splitlines()
    rows = []
    for line in lines[2:-1]:
        rows.append([float(tok) for tok in line.split()])
    arr = np.array(rows, dtype=np.float64)
    assert arr.shape == (31, 6), f"Shape mismatch: {arr.shape}"
    return n_bytes, digest, arr


def fit_weighted_constant(y, s):
    w = 1.0 / (s ** 2)
    c_hat = float(np.sum(w * y) / np.sum(w))
    resid = y - c_hat
    chi2_min = float(np.sum(w * (resid ** 2)))
    n = int(len(y))
    dof = n - 1
    red_chi2 = chi2_min / dof
    p_right = float(chi2.sf(chi2_min, dof))
    rms_n = float(np.sqrt(np.mean(resid ** 2)))
    return c_hat, chi2_min, dof, red_chi2, p_right, rms_n


def exact_chi2_bounds(y0, s0, eps=0.5):
    s_plus = s0 + eps
    w_plus = 1.0 / (s_plus ** 2)
    bps = np.unique(np.concatenate([y0 - eps, y0 + eps]))
    bps.sort()
    cands = list(bps)
    for k in range(len(bps) - 1):
        mid = 0.5 * (bps[k] + bps[k + 1])
        hi = (y0 - eps) > mid
        lo = (y0 + eps) < mid
        w_act = float(np.sum(w_plus[hi]) + np.sum(w_plus[lo]))
        if w_act > 0.0:
            num = float(
                np.sum(w_plus[hi] * (y0[hi] - eps))
                + np.sum(w_plus[lo] * (y0[lo] + eps))
            )
            c_star = num / w_act
            if bps[k] <= c_star <= bps[k + 1]:
                cands.append(c_star)
    chi2_lo = math.inf
    y_lo_wit = None
    for c_val in cands:
        y_try = np.clip(c_val, y0 - eps, y0 + eps)
        _, val, _, _, _, _ = fit_weighted_constant(y_try, s_plus)
        if val < chi2_lo:
            chi2_lo = val
            y_lo_wit = y_try.copy()

    s_minus = s0 - eps
    w_minus = 1.0 / (s_minus ** 2)
    c0 = float(np.sum(w_minus * y0) / np.sum(w_minus))
    ambig_idx = np.where(np.abs(y0 - c0) <= 2.0 * eps + 1e-12)[0]
    y_base = np.where(y0 > c0, y0 + eps, y0 - eps)
    chi2_hi = -1.0
    y_hi_wit = None
    for signs in itertools.product([-1.0, 1.0], repeat=len(ambig_idx)):
        y_try = y_base.copy()
        for idx, sgn in zip(ambig_idx, signs):
            y_try[idx] = y0[idx] + sgn * eps
        _, val, _, _, _, _ = fit_weighted_constant(y_try, s_minus)
        if val > chi2_hi:
            chi2_hi = val
            y_hi_wit = y_try.copy()

    assert np.all(np.abs(y_lo_wit - y0) <= eps + 1e-12)
    assert np.all(np.abs(y_hi_wit - y0) <= eps + 1e-12)
    _, chk_lo, _, _, _, _ = fit_weighted_constant(y_lo_wit, s_plus)
    _, chk_hi, _, _, _, _ = fit_weighted_constant(y_hi_wit, s_minus)
    assert abs(chk_lo - chi2_lo) < 1e-12
    assert abs(chk_hi - chi2_hi) < 1e-12

    c_nom, _, _, _, _, _ = fit_weighted_constant(y0, s0)
    tri_hi_fixed_c = float(np.sum(((np.abs(y0 - c_nom) + eps) / s_minus) ** 2))
    assert chi2_hi <= tri_hi_fixed_c + 1e-9

    return chi2_lo, chi2_hi, int(len(ambig_idx))


def main():
    print("=== TR02 VERIFICATION LOG ===")
    print(
        f"Python: {sys.version.split()[0]} | NumPy: {np.__version__}"
        f" | SciPy: {scipy.__version__}"
    )
    n_bytes, digest, arr = parse_and_verify_input()
    print(f"Input block bytes: {n_bytes} (expected {EXPECTED_TR02_BYTES})")
    print(f"Input block SHA256: {digest}")

    lam, dlam, h, eh, b, eb = arr.T
    r_full = lam / (2.0 * dlam)
    max_edge_gap = float(np.max(np.abs((lam[1:] - dlam[1:]) - (lam[:-1] + dlam[:-1]))))
    print(
        f"Channels: {len(lam)} | Span: [{lam[0]-dlam[0]:.3f}, {lam[-1]+dlam[-1]:.3f}] um"
        f" | Max adjacent bin-edge gap: {max_edge_gap:.3f} um"
        f" | Mean R=lam/(2*dlam): {np.mean(r_full):.2f} (median {np.median(r_full):.2f})"
    )

    print("")
    print("--- 1. PRIMARY TEST: PLANET b (INDEPENDENT GAUSSIAN, +/-0.5 PPM BOUNDS) ---")
    cb_all, c2b_all, dofb_all, rc2b_all, pb_all, rmsb_all = fit_weighted_constant(b, eb)
    lo_all, hi_all, _ = exact_chi2_bounds(b, eb, 0.5)
    plo_all = float(chi2.sf(hi_all, dofb_all))
    phi_all = float(chi2.sf(lo_all, dofb_all))

    rng = np.random.default_rng(20261224)
    mc_y = b[None, :] + rng.uniform(-0.5, 0.5, size=(20000, 31))
    mc_s = eb[None, :] + rng.uniform(-0.5, 0.5, size=(20000, 31))
    mc_w = 1.0 / (mc_s ** 2)
    mc_c = np.sum(mc_w * mc_y, axis=1) / np.sum(mc_w, axis=1)
    mc_chi2 = np.sum(mc_w * ((mc_y - mc_c[:, None]) ** 2), axis=1)
    assert float(np.min(mc_chi2)) >= lo_all - 1e-12
    assert float(np.max(mc_chi2)) <= hi_all + 1e-12

    print(
        f"ALL (n=31, dof={dofb_all}): mean={cb_all:.4f} ppm, chi2={c2b_all:.4f}"
        f" [{lo_all:.4f}, {hi_all:.4f}], red_chi2={rc2b_all:.4f}, p={pb_all:.6f}"
        f" [{plo_all:.6f}, {phi_all:.6f}], rms={rmsb_all:.4f} ppm"
        f" | MC [{np.min(mc_chi2):.4f}, {np.max(mc_chi2):.4f}]"
    )
    print(
        "Row | idx | lam_um | mean_ppm | chi2_nom | [chi2_min, chi2_max] |"
        " red_chi2 | p_nom | [p_min,    p_max] | rms_ppm | status"
    )

    flipped_nominal = []
    flipped_robust = []
    any_possible_flip = []
    closest_other = (None, -1.0, -1.0)

    for i in range(31):
        mask = np.arange(31) != i
        yb, sb = b[mask], eb[mask]
        c_i, c2_i, dof_i, rc2_i, p_i, rms_i = fit_weighted_constant(yb, sb)
        lo_i, hi_i, _ = exact_chi2_bounds(yb, sb, 0.5)
        plo_i = float(chi2.sf(hi_i, dof_i))
        phi_i = float(chi2.sf(lo_i, dof_i))
        if p_i >= 0.05:
            flipped_nominal.append(i)
        if plo_i >= 0.05:
            flipped_robust.append(i)
            status = "FLIP_ROBUST"
        elif phi_i >= 0.05:
            any_possible_flip.append(i)
            status = "UNDECIDED_ROUNDING"
        else:
            status = "REJECT_ROBUST"
            if phi_i > closest_other[2]:
                closest_other = (i, p_i, phi_i)
        print(
            f"{i+1:3d} | {i:3d} | {lam[i]:6.2f} | {c_i:8.3f} | {c2_i:8.4f} |"
            f" [{lo_i:8.4f}, {hi_i:8.4f}] | {rc2_i:8.4f} | {p_i:8.6f} |"
            f" [{plo_i:8.6f}, {phi_i:8.6f}] | {rms_i:7.3f} | {status}"
        )

    primary_pass = (
        (pb_all < 0.05)
        and (phi_all < 0.05)
        and (len(flipped_nominal) == 1)
        and (flipped_nominal == flipped_robust)
        and (len(any_possible_flip) == 0)
    )
    ci = closest_other[0]
    print(f"Full-table p_max < 0.05: {phi_all < 0.05} (p_max={phi_all:.6f})")
    print(
        f"Nominal LOO flips (p>=0.05): indices {flipped_nominal}"
        f" (wavelength {[float(lam[k]) for k in flipped_nominal]} um)"
    )
    print(f"Rounding-robust LOO flips (p_min>=0.05): indices {flipped_robust}")
    print(f"Boundary-crossing undecided LOO cases: {any_possible_flip}")
    print(
        f"Closest non-flipped LOO case: row {ci+1} (idx={ci}, {lam[ci]:.2f} um)"
        f" with p_nom={closest_other[1]:.6f}, p_max={closest_other[2]:.6f} < 0.05"
    )
    print(f"PRIMARY HYPOTHESIS VERDICT: {'PASS (SUPPORTED)' if primary_pass else 'FAIL'}")


if __name__ == "__main__":
    main()
