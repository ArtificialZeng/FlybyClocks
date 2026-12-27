import hashlib
from itertools import combinations
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import chi2

DESI_TXT = """# [z] [value at z] [quantity]
0.29500000 7.94167639 DV_over_rs
0.51000000 13.58758434 DM_over_rs
0.51000000 21.86294686 DH_over_rs
0.70600000 17.35069094 DM_over_rs
0.70600000 19.45534918 DH_over_rs
0.93400000 21.57563956 DM_over_rs
0.93400000 17.64149464 DH_over_rs
1.32100000 27.60085612 DM_over_rs
1.32100000 14.17602155 DH_over_rs
1.48400000 30.51190063 DM_over_rs
1.48400000 12.81699964 DH_over_rs
2.33 8.631545674846294 DH_over_rs
2.33 38.988973961958784 DM_over_rs
"""

DESI_COV = """5.78998687e-03 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 2.83473742e-02 -3.26062007e-02 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 -3.26062007e-02 1.83928040e-01 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 3.23752442e-02 -2.37445646e-02 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 -2.37445646e-02 1.11469198e-01 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 2.61732816e-02 -1.12938006e-02 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 -1.12938006e-02 4.04183878e-02 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 1.05336516e-01 -2.90308418e-02 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 -2.90308418e-02 5.04233092e-02 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 5.83020277e-01 -1.95215562e-01 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 -1.95215562e-01 2.68336193e-01 0.00000000e+00 0.00000000e+00
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 1.02136194e-02 -2.31395216e-02
0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00 -2.31395216e-02 2.82685779e-01
"""

EXPECTED_TXT_SHA256 = "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585"
EXPECTED_COV_SHA256 = "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509"
TRACERS = ["LRG1", "LRG2", "LRG3+ELG1", "ELG2", "QSO", "Lya"]


def load_and_verify_data():
    txt_sha = hashlib.sha256(DESI_TXT.encode("utf-8")).hexdigest()
    cov_sha = hashlib.sha256(DESI_COV.encode("utf-8")).hexdigest()
    assert txt_sha == EXPECTED_TXT_SHA256, f"DESI_TXT SHA256 mismatch: {txt_sha}"
    assert cov_sha == EXPECTED_COV_SHA256, f"DESI_COV SHA256 mismatch: {cov_sha}"

    rows = []
    for line in DESI_TXT.strip().splitlines():
        if line.startswith("#"):
            continue
        parts = line.split()
        rows.append((float(parts[0]), float(parts[1]), parts[2]))

    cov13 = np.loadtxt(DESI_COV.splitlines())
    assert len(rows) == 13 and cov13.shape == (13, 13)
    assert rows[0][2] == "DV_over_rs" and abs(rows[0][0] - 0.295) < 1e-12
    assert rows[11][2] == "DH_over_rs" and rows[12][2] == "DM_over_rs"

    # Drop index 0 (DV_over_rs at z=0.295) and reorder z=2.33 pair to (DM, DH)
    perm = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 11]
    z_bins = np.zeros(6)
    y_obs_a = np.zeros(12)
    for k in range(6):
        i_dm = perm[2 * k]
        i_dh = perm[2 * k + 1]
        assert rows[i_dm][2] == "DM_over_rs"
        assert rows[i_dh][2] == "DH_over_rs"
        assert abs(rows[i_dm][0] - rows[i_dh][0]) < 1e-12
        z_bins[k] = rows[i_dm][0]
        y_obs_a[2 * k] = rows[i_dm][1]
        y_obs_a[2 * k + 1] = rows[i_dh][1]

    # Marginal 12x12 covariance submatrix (not precision subblock)
    cov12_a = cov13[np.ix_(perm, perm)]

    # Secondary convention: arXiv:2503.14738 Table IV (PRD Table III) rounded summary
    tab_b = [
        (0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
        (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
        (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
        (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
        (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
        (2.330, 38.988, 0.531, 8.632, 0.101, -0.431),
    ]
    y_obs_b = np.zeros(12)
    cov12_b = np.zeros((12, 12))
    for k, (zv, dm, sdm, dh, sdh, rmh) in enumerate(tab_b):
        assert abs(zv - z_bins[k]) < 1e-12
        y_obs_b[2 * k] = dm
        y_obs_b[2 * k + 1] = dh
        cov12_b[2 * k, 2 * k] = sdm * sdm
        cov12_b[2 * k + 1, 2 * k + 1] = sdh * sdh
        cov12_b[2 * k, 2 * k + 1] = rmh * sdm * sdh
        cov12_b[2 * k + 1, 2 * k] = rmh * sdm * sdh

    return txt_sha, cov_sha, rows, cov13, z_bins, np.log(1.0 + z_bins), y_obs_a, cov12_a, y_obs_b, cov12_b


def build_constraint_matrix(z_sub, x_sub):
    n = len(z_sub)
    a_rows = []
    labels = []

    r0 = np.zeros(2 * n)
    r0[0] = 1.0 / x_sub[0]
    r0[1] = -(1.0 + z_sub[0])
    a_rows.append(r0)
    labels.append(f"c0: s_1 - u_1 >= 0 [0 -> {z_sub[0]:.3f}]")

    for k in range(1, n):
        dx = x_sub[k] - x_sub[k - 1]
        r1 = np.zeros(2 * n)
        r1[2 * (k - 1) + 1] = 1.0 + z_sub[k - 1]
        r1[2 * k] = -1.0 / dx
        r1[2 * (k - 1)] = 1.0 / dx
        a_rows.append(r1)
        labels.append(f"c{2 * k - 1}: u_{k} - s_{k + 1} >= 0 [{z_sub[k - 1]:.3f} -> {z_sub[k]:.3f}]")

        r2 = np.zeros(2 * n)
        r2[2 * k] = 1.0 / dx
        r2[2 * (k - 1)] = -1.0 / dx
        r2[2 * k + 1] = -(1.0 + z_sub[k])
        a_rows.append(r2)
        labels.append(f"c{2 * k}: s_{k + 1} - u_{k + 1} >= 0 [{z_sub[k - 1]:.3f} -> {z_sub[k]:.3f}]")

    rlast = np.zeros(2 * n)
    rlast[2 * (n - 1) + 1] = 1.0 + z_sub[n - 1]
    a_rows.append(rlast)
    labels.append(f"c{2 * n - 1}: u_{n} >= 0 [z={z_sub[n - 1]:.3f}]")

    return np.array(a_rows), labels


def solve_exact_active_set_qp(y_sub, cov_sub, a_mat, rhs=None):
    m = a_mat.shape[0]
    if rhs is None:
        rhs = np.zeros(m)
    inv_cov = np.linalg.inv(cov_sub)
    q_mat = a_mat @ cov_sub @ a_mat.T
    b_vec = a_mat @ y_sub - rhs

    best_primal = math.inf
    best_y = None
    best_lam = None
    best_dual = -math.inf

    for r in range(m + 1):
        for active in combinations(range(m), r):
            act = list(active)
            if r == 0:
                lam = np.zeros(m)
            else:
                q_act = q_mat[np.ix_(act, act)]
                if np.linalg.cond(q_act) > 1e12:
                    continue
                lam_act = np.linalg.solve(q_act, -b_vec[act])
                if np.any(lam_act < -1e-13):
                    continue
                lam = np.zeros(m)
                lam[act] = np.maximum(lam_act, 0.0)
            y_cand = y_sub + cov_sub @ a_mat.T @ lam
            if np.all(a_mat @ y_cand - rhs >= -1e-12):
                diff = y_cand - y_sub
                p_val = float(diff @ inv_cov @ diff)
                d_val = float(-lam @ q_mat @ lam - 2.0 * (lam @ b_vec))
                if p_val < best_primal:
                    best_primal = p_val
                    best_y = y_cand
                    best_lam = lam
                    best_dual = d_val

    assert best_y is not None
    assert abs(best_primal - best_dual) < 1e-11
    return best_y, best_lam, best_primal, best_dual


def build_continuous_pwl_history(z_sub, x_sub, y_wit):
    n = len(z_sub)
    m_nodes = y_wit[0::2]
    u_nodes = (1.0 + z_sub) * y_wit[1::2]
    segments = []

    s1 = m_nodes[0] / x_sub[0]
    assert s1 > u_nodes[0] > 0.0
    u_origin = 2.0 * s1 - u_nodes[0]
    segments.append((0.0, float(x_sub[0]), float(u_origin), float(u_nodes[0]), 0.0))

    for k in range(1, n):
        xl = float(x_sub[k - 1])
        xr = float(x_sub[k])
        dx = xr - xl
        ul = float(u_nodes[k - 1])
        ur = float(u_nodes[k])
        sk = float((m_nodes[k] - m_nodes[k - 1]) / dx)
        assert ul > sk > ur > 0.0
        theta = (sk - ur) / (ul - ur)
        x_mid = xl + theta * dx
        u_mid = ur + theta * (ul - ur)
        m_mid = float(m_nodes[k - 1]) + 0.5 * (ul + u_mid) * (x_mid - xl)
        segments.append((xl, x_mid, ul, u_mid, float(m_nodes[k - 1])))
        segments.append((x_mid, xr, u_mid, ur, m_mid))

    knots = sorted(list({seg[0] for seg in segments} | {seg[1] for seg in segments}))

    def u_func(x_val):
        if x_val <= 0.0:
            return segments[0][2]
        for xl, xr, ul, ur, _ in segments:
            if x_val <= xr + 1e-15:
                t = min(max((x_val - xl) / (xr - xl), 0.0), 1.0)
                return ul + t * (ur - ul)
        return segments[-1][3]

    def m_func(x_val):
        if x_val <= 0.0:
            return 0.0
        for xl, xr, ul, ur, ml in segments:
            if x_val <= xr + 1e-15:
                h = min(max(x_val - xl, 0.0), xr - xl)
                slope = (ur - ul) / (xr - xl)
                return ml + ul * h + 0.5 * slope * h * h
        xl, xr, ul, ur, ml = segments[-1]
        return ml + 0.5 * (ul + ur) * (xr - xl)

    return segments, knots, u_func, m_func


def s_kappa_transform(chi_arr, kappa):
    if abs(kappa) < 1e-12:
        return chi_arr.copy()
    if kappa > 0.0:
        sk = math.sqrt(kappa)
        return np.sinh(sk * chi_arr) / sk
    sk = math.sqrt(-kappa)
    return np.sin(sk * chi_arr) / sk


def solve_curved_d2(keep_bins, z_bins, x_bins, y_obs, cov12, kappa):
    idx = [i for b in keep_bins for i in (2 * b, 2 * b + 1)]
    z_s = z_bins[keep_bins]
    x_s = x_bins[keep_bins]
    y_s = y_obs[idx]
    cov_s = cov12[np.ix_(idx, idx)]
    inv_c = np.linalg.inv(cov_s)
    a_chi, _ = build_constraint_matrix(z_s, x_s)
    n = len(keep_bins)

    def obj(w_vec):
        y_mod = w_vec.copy()
        y_mod[0::2] = s_kappa_transform(w_vec[0::2], kappa)
        diff = y_mod - y_s
        return float(diff @ inv_c @ diff)

    w0 = y_s.copy()
    if kappa > 0.0:
        sk = math.sqrt(kappa)
        w0[0::2] = np.arcsinh(sk * y_s[0::2]) / sk
    elif kappa < 0.0:
        sk = math.sqrt(-kappa)
        w0[0::2] = np.arcsin(np.clip(sk * y_s[0::2], -0.999, 0.999)) / sk

    cons = [{"type": "ineq", "fun": lambda w_vec: a_chi @ w_vec}]
    if kappa < 0.0:
        sk = math.sqrt(-kappa)
        cons.append({"type": "ineq", "fun": lambda w_vec: (math.pi - 1e-4) / sk - w_vec[2 * (n - 1)]})

    res = minimize(obj, w0, constraints=cons, method="SLSQP", options={"ftol": 1e-14, "maxiter": 2000})
    return float(res.fun), res.x


def main():
    (
        txt_sha,
        cov_sha,
        rows,
        cov13,
        z_bins,
        x_bins,
        y_obs_a,
        cov12_a,
        y_obs_b,
        cov12_b,
    ) = load_and_verify_data()

    print("=== 1. INPUT SHA256 & PREPROCESSING VERIFICATION ===")
    print(f"desi.txt SHA256 : {txt_sha} (VERIFIED)")
    print(f"desi.cov SHA256 : {cov_sha} (VERIFIED)")
    print(f"Redshift bins   : {[round(float(z), 3) for z in z_bins]}")
    print(f"chi2_0.95(df=12): {chi2.ppf(0.95, 12):.8f}")
    print(f"chi2_0.95(df=10): {chi2.ppf(0.95, 10):.8f}")

    print("\n=== 2. PRIMARY CONVENTION A (COBAYA GAUSSIAN BAO FILES) ===")
    all_inside_a = []
    for drop in [None, 0, 1, 2, 3, 4, 5]:
        keep = [0, 1, 2, 3, 4, 5] if drop is None else [b for b in range(6) if b != drop]
        idx = [i for b in keep for i in (2 * b, 2 * b + 1)]
        z_s = z_bins[keep]
        x_s = x_bins[keep]
        y_s = y_obs_a[idx]
        cov_s = cov12_a[np.ix_(idx, idx)]
        a_s, _ = build_constraint_matrix(z_s, x_s)

        _, lam_inf, d2_inf, _ = solve_exact_active_set_qp(y_s, cov_s, a_s)
        q_mat = a_s @ cov_s @ a_s.T
        dual_cert_check = float(-lam_inf @ q_mat @ lam_inf - 2.0 * (lam_inf @ (a_s @ y_s)))
        assert abs(d2_inf - dual_cert_check) < 1e-11

        rhs_wit = np.full(a_s.shape[0], 1e-4)
        y_wit, _, d2_wit, _ = solve_exact_active_set_qp(y_s, cov_s, a_s, rhs=rhs_wit)
        segs, knots, u_fn, m_fn = build_continuous_pwl_history(z_s, x_s, y_wit)

        max_m_err = max(abs(m_fn(float(xk)) - y_wit[2 * k]) for k, xk in enumerate(x_s))
        max_u_err = max(abs(u_fn(float(xk)) - (1.0 + z_s[k]) * y_wit[2 * k + 1]) for k, xk in enumerate(x_s))
        max_q_err = max(
            abs(quad(u_fn, 0.0, float(xk), points=[p for p in knots if p < xk])[0] - y_wit[2 * k])
            for k, xk in enumerate(x_s)
        )
        max_slope = max((ur - ul) / (xr - xl) for xl, xr, ul, ur, _ in segs)
        assert max_m_err < 1e-13 and max_u_err < 1e-13 and max_q_err < 1e-12 and max_slope < 0.0

        df = 2 * len(keep)
        c95 = float(chi2.ppf(0.95, df))
        inside = d2_wit <= c95
        if drop is not None:
            all_inside_a.append(inside)
        label = "FULL 12D" if drop is None else f"Drop {drop} ({TRACERS[drop]:9s} z={z_bins[drop]:.3f})"
        print(
            f"{label:33s} | D2_inf={d2_inf:13.10f} | Dual_LB={dual_cert_check:13.10f} "
            f"| D2_wit={d2_wit:13.10f} | chi2_95={c95:9.6f} | in_95={inside} | quad_err={max_q_err:.2e}"
        )

    print("\n=== 3. SECONDARY CONVENTION B (ARXIV:2503.14738 TABLE IV ROUNDED) ===")
    for drop in [None, 0, 1, 2, 3, 4, 5]:
        keep = [0, 1, 2, 3, 4, 5] if drop is None else [b for b in range(6) if b != drop]
        idx = [i for b in keep for i in (2 * b, 2 * b + 1)]
        z_s = z_bins[keep]
        x_s = x_bins[keep]
        y_s = y_obs_b[idx]
        cov_s = cov12_b[np.ix_(idx, idx)]
        a_s, _ = build_constraint_matrix(z_s, x_s)
        _, _, d2_inf_b, d2_dual_b = solve_exact_active_set_qp(y_s, cov_s, a_s)
        _, _, d2_wit_b, _ = solve_exact_active_set_qp(y_s, cov_s, a_s, rhs=np.full(a_s.shape[0], 1e-4))
        df = 2 * len(keep)
        c95 = float(chi2.ppf(0.95, df))
        label = "FULL 12D" if drop is None else f"Drop {drop} ({TRACERS[drop]:9s} z={z_bins[drop]:.3f})"
        print(
            f"{label:33s} | D2_inf={d2_inf_b:13.10f} | Dual_LB={d2_dual_b:13.10f} "
            f"| D2_wit={d2_wit_b:13.10f} | chi2_95={c95:9.6f} | in_95={d2_wit_b <= c95}"
        )

    print("\n=== 4. STRONGEST COUNTEREXAMPLE WITNESS (DROP BIN 2: LRG3+ELG1 z=0.934) ===")
    keep2 = [0, 1, 3, 4, 5]
    idx2 = [i for b in keep2 for i in (2 * b, 2 * b + 1)]
    z2 = z_bins[keep2]
    x2 = x_bins[keep2]
    y2 = y_obs_a[idx2]
    cov2 = cov12_a[np.ix_(idx2, idx2)]
    a2, _ = build_constraint_matrix(z2, x2)
    _, lam2_inf, d2_2_inf, _ = solve_exact_active_set_qp(y2, cov2, a2)
    y2_wit, _, d2_2_wit, _ = solve_exact_active_set_qp(y2, cov2, a2, rhs=np.full(a2.shape[0], 1e-4))
    segs2, _, _, _ = build_continuous_pwl_history(z2, x2, y2_wit)
    print(f"Drop z=0.934 closure D2_inf = {d2_2_inf:.10f}, witness D2_wit = {d2_2_wit:.10f}")
    print(f"Dual certificate lambda*    = {[round(float(v), 6) for v in lam2_inf]}")
    for k, b in enumerate(keep2):
        sdm = math.sqrt(cov2[2 * k, 2 * k])
        sdh = math.sqrt(cov2[2 * k + 1, 2 * k + 1])
        print(
            f"  z={z2[k]:.3f} ({TRACERS[b]:9s}): DM_wit={y2_wit[2 * k]:11.7f} "
            f"(pull={(y2_wit[2 * k] - y2[2 * k]) / sdm:+.4f}s), "
            f"DH_wit={y2_wit[2 * k + 1]:11.7f} "
            f"(pull={(y2_wit[2 * k + 1] - y2[2 * k + 1]) / sdh:+.4f}s), "
            f"u_wit={(1.0 + z2[k]) * y2_wit[2 * k + 1]:11.7f}"
        )
    print("Explicit continuous piecewise-linear u(x) segments (x_L, x_R) -> (u_L, u_R):")
    for xl, xr, ul, ur, _ in segs2:
        print(f"  ({xl:.8f}, {xr:.8f}) : u(x) {ul:.8f} -> {ur:.8f} (slope={(ur - ul) / (xr - xl):+.6f})")

    print("\n=== 5. BENCHMARKS & SPATIAL CURVATURE 95% BOUNDARIES (CONVENTION A) ===")
    inv12 = np.linalg.inv(cov12_a)
    g_coast = np.array([x_bins[k // 2] if k % 2 == 0 else 1.0 / (1.0 + z_bins[k // 2]) for k in range(12)])
    u0_coast = float((g_coast @ inv12 @ y_obs_a) / (g_coast @ inv12 @ g_coast))
    d2_coast = float((u0_coast * g_coast - y_obs_a) @ inv12 @ (u0_coast * g_coast - y_obs_a))
    g_eds = np.array(
        [
            2.0 * (1.0 - math.exp(-0.5 * x_bins[k // 2]))
            if k % 2 == 0
            else math.exp(-0.5 * x_bins[k // 2]) / (1.0 + z_bins[k // 2])
            for k in range(12)
        ]
    )
    u0_eds = float((g_eds @ inv12 @ y_obs_a) / (g_eds @ inv12 @ g_eds))
    d2_eds = float((u0_eds * g_eds - y_obs_a) @ inv12 @ (u0_eds * g_eds - y_obs_a))
    print(f"Pure coasting (q=0, 12D)         : u0={u0_coast:.6f}, D2={d2_coast:.6f}")
    print(f"Einstein-de Sitter (q=1/2, 12D)  : u0={u0_eds:.6f}, D2={d2_eds:.6f}")

    for drop in [None, 0, 1, 2, 3, 4, 5]:
        keep = [0, 1, 2, 3, 4, 5] if drop is None else [b for b in range(6) if b != drop]
        df = 2 * len(keep)
        c95 = float(chi2.ppf(0.95, df))
        res_min = minimize_scalar(
            lambda kv: solve_curved_d2(keep, z_bins, x_bins, y_obs_a, cov12_a, kv)[0],
            bounds=(-1e-3, 5e-4),
            method="bounded",
        )
        k_best = float(res_min.x)
        d2_best = float(res_min.fun)
        k_low = float(
            brentq(lambda kv: solve_curved_d2(keep, z_bins, x_bins, y_obs_a, cov12_a, kv)[0] - c95, -2e-3, k_best)
        )
        k_high = float(
            brentq(lambda kv: solve_curved_d2(keep, z_bins, x_bins, y_obs_a, cov12_a, kv)[0] - c95, 0.0, 5e-3)
        )
        tag = "FULL 12D" if drop is None else f"Drop {drop} (z={z_bins[drop]:.3f})"
        print(
            f"Curvature {tag:16s}: min_D2={d2_best:7.4f} at kappa={k_best:+.6e}, "
            f"95% kappa interval=({k_low:+.6e}, {k_high:+.6e})"
        )

    verdict = "REFUTED" if any(all_inside_a) else "SUPPORTED"
    print(f"\nFINAL VERDICT: {verdict}")


if __name__ == "__main__":
    main()
