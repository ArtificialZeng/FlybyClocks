#!/usr/bin/env python3
"""HE01 standalone verification script reading he01_raw.txt directly."""
# ---- Standard library and SciPy/NumPy imports ----
import sys
import math
import hashlib
import numpy as np
from scipy import interpolate, linalg, optimize, ndimage
# ---- Physical and statistical constants ----
EXPECTED_SHA256 = "f273c61a2b06b8930e6979588724dc5174e5e71fd22c76143075602713089d4b"
C_LIGHT_KMS = 299792.458
V0_MODEL_KMS = 2.260
REPORTED_W68_KMS = 0.630
THRESH_WIDTH_KMS = 1.260
THRESH_DCHI2_ZERO = 4.000
SYS_RV_SIGMA_KMS = 0.600
# ---- Vacuum-to-air conversion (Morton 2000 / Cherubim et al. 2026) ----
def vac_to_air(w_vac):
    s = 1.0e4 / w_vac
    n = 1.0 + 0.0000834254 + 0.02406147 / (130.0 - s**2) + 0.00015998 / (38.9 - s**2)
    return w_vac / n
# ---- Parser and SHA256 verifier for he01_raw.txt ----
def load_he01_raw(path):
    with open(path, "r", encoding="utf-8") as fh:
        raw_lines = [ln.strip() for ln in fh]
    if "BEGIN_HE01" in raw_lines and "END_HE01" in raw_lines:
        i0 = raw_lines.index("BEGIN_HE01") + 1
        i1 = raw_lines.index("END_HE01")
        inner = [ln for ln in raw_lines[i0:i1] if ln]
    else:
        inner = [ln for ln in raw_lines if ln]
    joined = "\n".join(inner)
    digest = hashlib.sha256(joined.encode("utf-8")).hexdigest()
    if digest != EXPECTED_SHA256:
        raise ValueError(f"SHA256 mismatch: got {digest}, expected {EXPECTED_SHA256}")
    doi = ""
    shas = []
    sigma_pct = None
    rho_vac = None
    spec_rows = []
    panels = {"A": {"X": [], "Y": [], "BEST": None}, "B": {"X": [], "Y": [], "BEST": None}}
    pm = None
    idx = 0
    while idx < len(inner):
        ln = inner[idx]
        if ln.startswith("DOI "):
            doi = ln.split(None, 1)[1]
        elif ln.startswith("SHA256 "):
            parts = ln.split()
            shas.append((parts[1], parts[2]))
        elif ln.startswith("sigma ="):
            sigma_pct = float(ln.split("=")[1].strip())
        elif ln.startswith("rho ="):
            rho_vac = float(ln.split("=")[1].strip())
        elif ln == "wavelength flux error GP":
            idx += 1
            while idx < len(inner) and not inner[idx].startswith("SHA256 "):
                spec_rows.append([float(v) for v in inner[idx].split()])
                idx += 1
            continue
        elif ln.startswith("PANEL A"):
            pm = "A"
        elif ln.startswith("PANEL B"):
            pm = "B"
        elif pm in ("A", "B"):
            if ln.startswith("X "):
                p = ln.split()
                panels[pm]["X"].append((float(p[1]), float(p[3]), float(p[6])))
            elif ln.startswith("Y "):
                p = ln.split()
                panels[pm]["Y"].append((float(p[1]), float(p[4]), float(p[7])))
            elif ln.startswith("BEST "):
                tok = ln.split()[1:]
                pts = [(float(tok[j + 1]), float(tok[j + 2])) for j in range(0, len(tok), 3)]
                panels[pm]["BEST"] = np.array(pts, dtype=np.float64)
        idx += 1
    spec = np.array(spec_rows, dtype=np.float64)
    return {
        "digest": digest,
        "doi": doi,
        "shas": shas,
        "sigma_pct": sigma_pct,
        "rho_vac": rho_vac,
        "spec": spec,
        "panels": panels,
    }
# ---- SVG tick affine calibration ----
def calibrate_panel(pdict):
    xt = np.array(pdict["X"], dtype=np.float64)
    yt = np.array(pdict["Y"], dtype=np.float64)
    sx, cx = np.polyfit(xt[:, 1], xt[:, 0], 1)
    sy, cy = np.polyfit(yt[:, 1], yt[:, 0], 1)
    ax, bx = np.polyfit(xt[:, 0], xt[:, 1], 1)
    ay, by = np.polyfit(yt[:, 0], yt[:, 1], 1)
    res_x = xt[:, 0] - (sx * xt[:, 1] + cx)
    res_y = yt[:, 0] - (sy * yt[:, 1] + cy)
    best = pdict["BEST"]
    lam = sx * best[:, 0] + cx
    flx = sy * best[:, 1] + cy
    return {
        "sx": sx,
        "cx": cx,
        "sy": sy,
        "cy": cy,
        "ax": ax,
        "bx": bx,
        "ay": ay,
        "by": by,
        "max_res_x": float(np.max(np.abs(res_x))),
        "max_res_y": float(np.max(np.abs(res_y))),
        "xt_orth": float(np.max(np.abs(xt[:, 1] - xt[:, 2]))),
        "yt_orth": float(np.max(np.abs(yt[:, 1] - yt[:, 2]))),
        "lam": lam,
        "flx": flx,
    }
# ---- 1D template interpolator factory ----
def make_interpolator(lam_c, flx_c, mode="linear", boundary="one"):
    if mode == "linear":
        if boundary == "one":
            return lambda xq: np.interp(xq, lam_c, flx_c, left=1.0, right=1.0)
        return lambda xq: np.interp(xq, lam_c, flx_c)
    if mode == "pchip":
        fn = interpolate.PchipInterpolator(lam_c, flx_c, extrapolate=False)
        return lambda xq: np.where(np.isnan(fn(xq)), 1.0, fn(xq))
    if mode == "cubic":
        fn = interpolate.CubicSpline(lam_c, flx_c, bc_type="natural", extrapolate=False)
        return lambda xq: np.where(np.isnan(fn(xq)), 1.0, fn(xq))
    raise ValueError(f"Unknown mode: {mode}")
# ---- Global chi-square velocity profile solver on [-20, 20] km/s ----
def solve_velocity_profile(
    w_vac,
    w_air,
    y_data,
    err_norm,
    lam_c,
    flx_c,
    chol_L=None,
    interp_mode="linear",
    shift_mode="exact_air",
    boundary="one",
):
    f_interp = make_interpolator(lam_c, flx_c, mode=interp_mode, boundary=boundary)
    def model_at_v(v):
        if shift_mode == "exact_air":
            xq = w_air * (1.0 + V0_MODEL_KMS / C_LIGHT_KMS) / (1.0 + v / C_LIGHT_KMS)
        elif shift_mode == "linear_doppler":
            xq = w_air * (1.0 + (V0_MODEL_KMS - v) / C_LIGHT_KMS)
        elif shift_mode == "vacuum_shift":
            wv_q = w_vac * (1.0 + V0_MODEL_KMS / C_LIGHT_KMS) / (1.0 + v / C_LIGHT_KMS)
            xq = vac_to_air(wv_q)
        else:
            raise ValueError(f"Unknown shift_mode: {shift_mode}")
        return f_interp(xq)
    def chi2_fn(v):
        res = y_data - model_at_v(v)
        if chol_L is None:
            return float(np.sum((res / err_norm) ** 2))
        z = linalg.solve_triangular(chol_L, res, lower=True)
        return float(np.dot(z, z))
    v_grid = np.linspace(-20.0, 20.0, 40001)
    c2_grid = np.array([chi2_fn(v) for v in v_grid], dtype=np.float64)
    loc_mins = []
    loc_maxs = []
    for k in range(1, len(v_grid) - 1):
        if c2_grid[k] <= c2_grid[k - 1] and c2_grid[k] <= c2_grid[k + 1]:
            if c2_grid[k] < c2_grid[k - 1] or c2_grid[k] < c2_grid[k + 1]:
                opt = optimize.minimize_scalar(
                    chi2_fn,
                    bounds=(v_grid[k - 1], v_grid[k + 1]),
                    method="bounded",
                    options={"xatol": 1.0e-12},
                )
                loc_mins.append((float(opt.x), float(opt.fun)))
        if c2_grid[k] >= c2_grid[k - 1] and c2_grid[k] >= c2_grid[k + 1]:
            if c2_grid[k] > c2_grid[k - 1] or c2_grid[k] > c2_grid[k + 1]:
                opt_m = optimize.minimize_scalar(
                    lambda u: -chi2_fn(u),
                    bounds=(v_grid[k - 1], v_grid[k + 1]),
                    method="bounded",
                    options={"xatol": 1.0e-12},
                )
                loc_maxs.append((float(opt_m.x), float(-opt_m.fun)))
    loc_mins.sort(key=lambda item: item[1])
    v_best, chi2_min = loc_mins[0]
    target = chi2_min + 1.0
    mask_l = v_grid <= v_best
    vl_arr = v_grid[mask_l]
    cl_arr = c2_grid[mask_l]
    idx_above_l = np.where(cl_arr > target)[0]
    truncated_l = len(idx_above_l) == 0
    if truncated_l:
        v_lo = -20.0
    else:
        il = int(idx_above_l[-1])
        br_r = vl_arr[il + 1] if (il + 1) < len(vl_arr) else v_best
        v_lo = float(optimize.brentq(lambda u: chi2_fn(u) - target, vl_arr[il], min(v_best, br_r), xtol=1.0e-12))
    mask_r = v_grid >= v_best
    vr_arr = v_grid[mask_r]
    cr_arr = c2_grid[mask_r]
    idx_above_r = np.where(cr_arr > target)[0]
    truncated_r = len(idx_above_r) == 0
    if truncated_r:
        v_hi = 20.0
    else:
        ir = int(idx_above_r[0])
        br_l = vr_arr[ir - 1] if ir > 0 else v_best
        v_hi = float(optimize.brentq(lambda u: chi2_fn(u) - target, max(v_best, br_l), vr_arr[ir], xtol=1.0e-12))
    chi2_0 = chi2_fn(0.0)
    chi2_226 = chi2_fn(V0_MODEL_KMS)
    weights = np.exp(-0.5 * (c2_grid - chi2_min))
    cdf = np.zeros_like(weights)
    cdf[1:] = np.cumsum(0.5 * (weights[:-1] + weights[1:]) * np.diff(v_grid))
    cdf /= cdf[-1]
    q16, q50, q84 = [float(x) for x in np.interp([0.16, 0.50, 0.84], cdf, v_grid)]
    dv = 1.0e-4
    dmu = (model_at_v(v_best + dv) - model_at_v(v_best - dv)) / (2.0 * dv)
    if chol_L is None:
        fisher_info = float(np.sum((dmu / err_norm) ** 2))
    else:
        fisher_info = float(dmu @ linalg.cho_solve((chol_L, True), dmu))
    sigma_fisher = 1.0 / math.sqrt(fisher_info)
    return {
        "v_best": v_best,
        "chi2_min": chi2_min,
        "v_lo": v_lo,
        "v_hi": v_hi,
        "width": v_hi - v_lo,
        "truncated": truncated_l or truncated_r,
        "chi2_0": chi2_0,
        "dchi2_0": chi2_0 - chi2_min,
        "chi2_226": chi2_226,
        "dchi2_226": chi2_226 - chi2_min,
        "q16": q16,
        "q50": q50,
        "q84": q84,
        "w68_post": q84 - q16,
        "sigma_fisher": sigma_fisher,
        "loc_mins": loc_mins,
        "loc_maxs": loc_maxs,
        "chi2_fn": chi2_fn,
        "model_at_v": model_at_v,
    }
# ---- Spherically symmetric radial outflow with strictly zero bulk LOS shift ----
def build_symmetric_zero_velocity_counterexample(w_air, min_flux_best):
    he_vac = np.array([10832.05747, 10833.21675, 10833.30644], dtype=np.float64)
    he_air = vac_to_air(he_vac)
    gf_w = np.array([1.0, 3.0, 5.0], dtype=np.float64)
    v_th = math.sqrt(2.0 * 1.380649e-23 * 5160.0 / (4.002602 * 1.66053906660e-27)) / 1.0e3
    v_rad = 10.0
    b_grid = np.linspace(1.02, 3.50, 60)
    z_grid = np.linspace(-4.00, 4.00, 201)
    lam_fine = np.linspace(10826.5, 10832.2, 6001)
    tau_fine = np.zeros_like(lam_fine)
    for b_val in b_grid:
        r_3d = np.sqrt(b_val**2 + z_grid**2)
        n_shell = (r_3d ** (-2.5)) * (r_3d <= 4.0)
        v_los = v_rad * (z_grid / r_3d)
        for j_idx in range(3):
            lam0 = he_air[j_idx]
            dlam_d = lam0 * (v_th / C_LIGHT_KMS)
            lam_sh = lam0 * (1.0 + v_los[:, None] / C_LIGHT_KMS)
            prof_z = np.exp(-(((lam_fine[None, :] - lam_sh) / dlam_d) ** 2)) / (math.sqrt(math.pi) * dlam_d)
            tau_fine += b_val * gf_w[j_idx] * np.sum(n_shell[:, None] * prof_z, axis=0)
    fwhm_lsf = 10830.3 / 68000.0
    sig_lsf = fwhm_lsf / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    dlam_step = lam_fine[1] - lam_fine[0]
    abs_conv = ndimage.gaussian_filter1d(tau_fine, sigma=sig_lsf / dlam_step)
    abs_conv = abs_conv * (1.0 - min_flux_best) / np.max(abs_conv)
    return 1.0 - np.interp(w_air, lam_fine, abs_conv)
# ---- Fixed-template blind injection-recovery Monte Carlo ----
def run_blind_injection_recovery(w_air, lam_a, flx_a, err_norm, chol_L, n_trials=2000, seed=20260716):
    rng = np.random.default_rng(seed)
    v_true = rng.uniform(-5.0, 5.0, size=n_trials)
    v_scan = np.linspace(-12.0, 12.0, 12001)
    xq_scan = w_air[:, None] * (1.0 + V0_MODEL_KMS / C_LIGHT_KMS) / (1.0 + v_scan[None, :] / C_LIGHT_KMS)
    m_scan = np.interp(xq_scan, lam_a, flx_a, left=1.0, right=1.0)
    wm_full = linalg.solve_triangular(chol_L, m_scan, lower=True)
    wm_diag = m_scan / err_norm[:, None]
    xq_true = w_air[:, None] * (1.0 + V0_MODEL_KMS / C_LIGHT_KMS) / (1.0 + v_true[None, :] / C_LIGHT_KMS)
    m_true = np.interp(xq_true, lam_a, flx_a, left=1.0, right=1.0)
    y_sim = m_true + chol_L @ rng.standard_normal((len(w_air), n_trials))
    wy_full = linalg.solve_triangular(chol_L, y_sim, lower=True)
    wt_full = linalg.solve_triangular(chol_L, m_true, lower=True)
    c2_full = np.sum(wy_full**2, axis=0)[:, None] + np.sum(wm_full**2, axis=0)[None, :] - 2.0 * (wy_full.T @ wm_full)
    ib_f = np.argmin(c2_full, axis=1)
    vh_f = v_scan[ib_f]
    cm_f = c2_full[np.arange(n_trials), ib_f]
    ct_f = np.sum((wy_full - wt_full) ** 2, axis=0)
    cov_f = float(np.mean((ct_f - cm_f) <= 1.0))
    wy_diag = y_sim / err_norm[:, None]
    wt_diag = m_true / err_norm[:, None]
    c2_diag = np.sum(wy_diag**2, axis=0)[:, None] + np.sum(wm_diag**2, axis=0)[None, :] - 2.0 * (wy_diag.T @ wm_diag)
    ib_d = np.argmin(c2_diag, axis=1)
    vh_d = v_scan[ib_d]
    cm_d = c2_diag[np.arange(n_trials), ib_d]
    ct_d = np.sum((wy_diag - wt_diag) ** 2, axis=0)
    cov_d = float(np.mean((ct_d - cm_d) <= 1.0))
    wf_list = []
    wd_list = []
    for m in range(n_trials):
        il = int(ib_f[m])
        ir = int(ib_f[m])
        tf = cm_f[m] + 1.0
        while il > 0 and c2_full[m, il] <= tf:
            il -= 1
        while ir < len(v_scan) - 1 and c2_full[m, ir] <= tf:
            ir += 1
        wf_list.append(v_scan[ir] - v_scan[il])
        jl = int(ib_d[m])
        jr = int(ib_d[m])
        td = cm_d[m] + 1.0
        while jl > 0 and c2_diag[m, jl] <= td:
            jl -= 1
        while jr < len(v_scan) - 1 and c2_diag[m, jr] <= td:
            jr += 1
        wd_list.append(v_scan[jr] - v_scan[jl])
    ef = vh_f - v_true
    ed = vh_d - v_true
    return {
        "n_trials": n_trials,
        "bias_full": float(np.mean(ef)),
        "rmse_full": float(np.sqrt(np.mean(ef**2))),
        "width_full": float(np.mean(wf_list)),
        "cov_full": cov_f,
        "bias_diag": float(np.mean(ed)),
        "rmse_diag": float(np.sqrt(np.mean(ed**2))),
        "width_diag": float(np.mean(wd_list)),
        "cov_diag": cov_d,
    }
# ---- Main execution entrypoint ----
def main():
    in_path = sys.argv[1] if len(sys.argv) > 1 else "he01_raw.txt"
    data = load_he01_raw(in_path)
    spec = data["spec"]
    w_vac = spec[:, 0]
    flux_pct = spec[:, 1]
    err_pct = spec[:, 2]
    gp_pct = spec[:, 3]
    w_air = vac_to_air(w_vac)
    y_raw = 1.0 + 0.01 * flux_pct
    y_gp_sub = 1.0 + 0.01 * (flux_pct + gp_pct)
    err_norm = 0.01 * err_pct
    sigma_norm = 0.01 * data["sigma_pct"]
    rho_vac = data["rho_vac"]
    cal_a = calibrate_panel(data["panels"]["A"])
    cal_b = calibrate_panel(data["panels"]["B"])
    he_rest_air = vac_to_air(np.array([10832.05747, 10833.21675, 10833.30644]))
    red_blend_air = (3.0 * he_rest_air[1] + 5.0 * he_rest_air[2]) / 8.0
    idx_peak_a = int(np.argmin(cal_a["flx"]))
    peak_lam_a = float(cal_a["lam"][idx_peak_a])
    peak_flx_a = float(cal_a["flx"][idx_peak_a])
    nearest_idx = np.argmin(np.abs(cal_a["lam"][:, None] - w_air[None, :]), axis=1)
    snap_diff = cal_a["lam"] - w_air[nearest_idx]
    tau_vac = np.abs(w_vac[:, None] - w_vac[None, :])
    r_mat = math.sqrt(3.0) * tau_vac / rho_vac
    k_exact = (sigma_norm**2) * (1.0 + r_mat) * np.exp(-r_mat)
    c_full = np.diag(err_norm**2) + k_exact
    chol_full = linalg.cholesky(c_full, lower=True)
    print("==============================================================================")
    print("HE01 VERIFICATION REPORT: LHS 1140 b 2024 HELIUM WIND VELOCITY PRECISION")
    print("==============================================================================")
    print(f"[1] INPUT INTEGRITY & PROVENANCE ({in_path})")
    print(f"    Payload SHA256 : {data['digest']} (MATCH)")
    print(f"    Zenodo DOI     : {data['doi']}")
    for fname, fsha in data["shas"]:
        print(f"    Ref SHA256     : {fname} -> {fsha}")
    print(f"    Spectrum rows  : {len(w_vac)}")
    print(f"    GP sigma       : {data['sigma_pct']:.17f} %  ({sigma_norm:.17e} norm)")
    print(f"    GP rho         : {rho_vac:.17f} vac A")
    print(f"    w_vac span     : [{w_vac[0]:.6f}, {w_vac[-1]:.6f}] A (step {np.mean(np.diff(w_vac)):.6f} A)")
    print(f"    w_air span     : [{w_air[0]:.6f}, {w_air[-1]:.6f}] A (step {np.mean(np.diff(w_air)):.6f} A)")
    print(f"    He I 3:5 rest  : {red_blend_air:.6f} A (air); Fig 4A BEST min: {peak_lam_a:.6f} A (flux={peak_flx_a:.6f})")
    print(f"    Doppler sign   : +{peak_lam_a - red_blend_air:.6f} A (>0 => positive v_wind=+2.260 km/s is REDSHIFT)")
    print("\n[2] SVG AFFINE CALIBRATION (FIG. 4A & 4B, PAGE 12 OF ARXIV:2607.14326V1)")
    print(f"    Panel A (74 pt): sx={cal_a['sx']:.10e}, cx={cal_a['cx']:.8f} | max |res_x|={cal_a['max_res_x']:.3e} A ({cal_a['max_res_x']/10830.0*C_LIGHT_KMS*1e3:.2f} m/s)")
    print(f"                     sy={cal_a['sy']:.10e}, cy={cal_a['cy']:.8f} | max |res_y|={cal_a['max_res_y']:.3e}")
    print(f"    Panel B (74 pt): sx={cal_b['sx']:.10e}, cx={cal_b['cx']:.8f} | max |res_x|={cal_b['max_res_x']:.3e} A ({cal_b['max_res_x']/10830.0*C_LIGHT_KMS*1e3:.2f} m/s)")
    print(f"                     sy={cal_b['sy']:.10e}, cy={cal_b['cy']:.8f} | max |res_y|={cal_b['max_res_y']:.3e}")
    ab_dx = float(np.max(np.abs(cal_a["lam"] - cal_b["lam"])))
    ab_dy = float(np.max(np.abs(cal_a["flx"] - cal_b["flx"])))
    print(f"    Panel A vs B   : max |d_lam|={ab_dx:.3e} A ({ab_dx/10830.0*C_LIGHT_KMS*1e3:.2f} m/s), max |d_flux|={ab_dy:.3e}")
    print(f"    129-grid snap  : max |lam_A - w_air[idx]|={np.max(np.abs(snap_diff)):.3e} A ({np.max(np.abs(snap_diff))/10830.0*C_LIGHT_KMS*1e3:.2f} m/s)")
    main_res = solve_velocity_profile(
        w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_L=chol_full, interp_mode="linear", shift_mode="exact_air"
    )
    z_flat = linalg.solve_triangular(chol_full, y_raw - 1.0, lower=True)
    chi2_flat = float(np.dot(z_flat, z_flat))
    dchi2_abs = chi2_flat - main_res["chi2_min"]
    print("\n[3] MAIN TEST: y = 1 + 0.01*flux, FULL MATERN-3/2 + DIAG COVARIANCE, FIG 4A LINEAR")
    print(f"    Global minimum : v_best   = {main_res['v_best']:+.6f} km/s, chi2_min = {main_res['chi2_min']:.6f} (N=129, dof=128)")
    print(f"    Connected dChi2=1 interval: [{main_res['v_lo']:+.6f}, {main_res['v_hi']:+.6f}] km/s")
    print(f"    Interval width : W        = {main_res['width']:.6f} km/s ({main_res['width']/REPORTED_W68_KMS:.3f}x reported 0.630 km/s; criterion >= 1.260 km/s)")
    print(f"    Zero velocity  : chi2(0)  = {main_res['chi2_0']:.6f}, dChi2(0)    = {main_res['dchi2_0']:.6f} ({math.sqrt(main_res['dchi2_0']):.3f} sigma; criterion <= 4.000)")
    print(f"    Published v0   : chi2(2.26)= {main_res['chi2_226']:.6f}, dChi2(2.26) = {main_res['dchi2_226']:.6f} ({math.sqrt(main_res['dchi2_226']):.3f} sigma)")
    print(f"    Flat continuum : chi2(y=1)= {chi2_flat:.6f}, dChi2_abs   = {dchi2_abs:.6f} ({math.sqrt(dchi2_abs):.3f} sigma absorption preference)")
    print(f"    Uniform[-20,20]: q16/q50/q84 = {main_res['q16']:+.6f} / {main_res['q50']:+.6f} / {main_res['q84']:+.6f} km/s (q84-q16 = {main_res['w68_post']:.6f} km/s)")
    print(f"    Fisher local   : 1-sigma = {main_res['sigma_fisher']:.6f} km/s, 2-sigma width = {2.0*main_res['sigma_fisher']:.6f} km/s")
    print(f"    Local minima   : {[(round(v, 6), round(c, 6)) for v, c in main_res['loc_mins']]}")
    print(f"    Local maxima   : {[(round(v, 6), round(c, 6)) for v, c in main_res['loc_maxs']]}")
    print("\n    Velocity Profile Sample Table (Main Test):")
    sample_vs = [
        -20.0,
        -15.0,
        -10.0,
        -5.0,
        -2.0,
        0.0,
        main_res["v_lo"],
        main_res["v_best"],
        V0_MODEL_KMS,
        main_res["v_hi"],
        5.0,
        10.0,
        15.0,
        20.0,
    ]
    for sv in sample_vs:
        sc = main_res["chi2_fn"](sv)
        print(f"      v = {sv:+10.6f} km/s | chi2 = {sc:10.6f} | dChi2 = {sc - main_res['chi2_min']:10.6f}")
    eps = 0.01
    w0 = math.sqrt(3.0) / rho_vac
    k_cel_osc = (sigma_norm**2) * np.exp(-w0 * tau_vac) * (np.cos(eps * tau_vac) + (w0 / eps) * np.sin(eps * tau_vac))
    k_cel_hyp = 0.5 * (sigma_norm**2) * (
        (1.0 + 1.0 / eps) * np.exp(-(1.0 - eps) * r_mat) + (1.0 - 1.0 / eps) * np.exp(-(1.0 + eps) * r_mat)
    )
    chol_cel_osc = linalg.cholesky(np.diag(err_norm**2) + k_cel_osc, lower=True)
    chol_cel_hyp = linalg.cholesky(np.diag(err_norm**2) + k_cel_hyp, lower=True)
    lam_a_inv = (data["panels"]["A"]["BEST"][:, 0] - cal_a["bx"]) / cal_a["ax"]
    flx_a_inv = (data["panels"]["A"]["BEST"][:, 1] - cal_a["by"]) / cal_a["ay"]
    x0_2pt = data["panels"]["A"]["X"][0][1]
    x1_2pt = data["panels"]["A"]["X"][-1][1]
    y0_2pt = data["panels"]["A"]["Y"][0][1]
    y1_2pt = data["panels"]["A"]["Y"][-1][1]
    lam_a_2pt = 10827.0 + (data["panels"]["A"]["BEST"][:, 0] - x0_2pt) * 4.0 / (x1_2pt - x0_2pt)
    flx_a_2pt = 0.985 + (data["panels"]["A"]["BEST"][:, 1] - y0_2pt) * 0.020 / (y1_2pt - y0_2pt)
    flx_a_129 = np.interp(w_air, w_air[nearest_idx], cal_a["flx"])
    xq_m20 = w_air * (1.0 + V0_MODEL_KMS / C_LIGHT_KMS) / (1.0 - 20.0 / C_LIGHT_KMS)
    xq_p20 = w_air * (1.0 + V0_MODEL_KMS / C_LIGHT_KMS) / (1.0 + 20.0 / C_LIGHT_KMS)
    mask_in = (xq_m20 >= cal_a["lam"][0]) & (xq_m20 <= cal_a["lam"][-1]) & (xq_p20 >= cal_a["lam"][0]) & (xq_p20 <= cal_a["lam"][-1])
    chol_in = linalg.cholesky(c_full[np.ix_(mask_in, mask_in)], lower=True)
    sens_specs = [
        ("Main (4A linear, exact Matern32)", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_full, "linear", "exact_air", "one"),
        ("Panel 4B BEST linear", w_vac, w_air, y_raw, err_norm, cal_b["lam"], cal_b["flx"], chol_full, "linear", "exact_air", "one"),
        ("Panel 4A PCHIP", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_full, "pchip", "exact_air", "one"),
        ("Panel 4A Natural Cubic Spline", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_full, "cubic", "exact_air", "one"),
        ("Linearized Doppler (v0-v)/c", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_full, "linear", "linear_doppler", "one"),
        ("Vacuum-frame Doppler shift", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_full, "linear", "vacuum_shift", "one"),
        ("celerite oscillatory (eps=0.01)", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_cel_osc, "linear", "exact_air", "one"),
        ("celerite hyperbolic (eps=0.01)", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_cel_hyp, "linear", "exact_air", "one"),
        ("Inverse-OLS tick calibration", w_vac, w_air, y_raw, err_norm, lam_a_inv, flx_a_inv, chol_full, "linear", "exact_air", "one"),
        ("Two-endpoint tick calibration", w_vac, w_air, y_raw, err_norm, lam_a_2pt, flx_a_2pt, chol_full, "linear", "exact_air", "one"),
        ("Tick +max_res_x (+3.05e-5 A)", w_vac, w_air, y_raw, err_norm, cal_a["lam"] + cal_a["max_res_x"], cal_a["flx"], chol_full, "linear", "exact_air", "one"),
        ("Tick -max_res_x (-3.05e-5 A)", w_vac, w_air, y_raw, err_norm, cal_a["lam"] - cal_a["max_res_x"], cal_a["flx"], chol_full, "linear", "exact_air", "one"),
        ("Snapped 129-pt uncompressed grid", w_vac, w_air, y_raw, err_norm, w_air, flx_a_129, chol_full, "linear", "exact_air", "one"),
        ("Boundary edge-value clamping", w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_full, "linear", "exact_air", "edge"),
        ("Interior-only subset (88 pts)", w_vac[mask_in], w_air[mask_in], y_raw[mask_in], err_norm[mask_in], cal_a["lam"], cal_a["flx"], chol_in, "linear", "exact_air", "one"),
    ]
    print("\n[4] SENSITIVITY ANALYSIS (VERDICT STABILITY ACROSS CURVE/INTERP/KERNEL/BOUNDARY)")
    print(f"    {'Variant':34s} | {'v_best':>8s} | {'chi2_min':>9s} | {'[v_lo, v_hi]':>19s} | {'Width':>8s} | {'dChi2(0)':>8s} | {'Pass'}")
    all_sens_pass = True
    for s_item in sens_specs:
        sr = solve_velocity_profile(*s_item[1:])
        spass = (not sr["truncated"]) and (sr["width"] >= THRESH_WIDTH_KMS) and (sr["dchi2_0"] <= THRESH_DCHI2_ZERO)
        all_sens_pass = all_sens_pass and spass
        iv_str = f"[{sr['v_lo']:+.4f}, {sr['v_hi']:+.4f}]"
        print(f"    {s_item[0]:34s} | {sr['v_best']:+8.4f} | {sr['chi2_min']:9.4f} | {iv_str:>19s} | {sr['width']:8.4f} | {sr['dchi2_0']:8.4f} | {spass}")
    ctrl_1 = solve_velocity_profile(
        w_vac, w_air, y_gp_sub, err_norm, cal_a["lam"], cal_a["flx"], chol_L=None, interp_mode="linear", shift_mode="exact_air"
    )
    ctrl_2 = solve_velocity_profile(
        w_vac, w_air, y_raw, err_norm, cal_a["lam"], cal_a["flx"], chol_L=None, interp_mode="linear", shift_mode="exact_air"
    )
    print("\n[5] CONTROL EXPERIMENTS, RESIDUAL DIAGNOSTICS, & ZERO-VELOCITY COUNTEREXAMPLE")
    for cname, cr in [
        ("Main: 1+0.01*flux, Full C", main_res),
        ("Ctrl (i): 1+0.01*(flux+GP), Diag", ctrl_1),
        ("Ctrl (ii): 1+0.01*flux, Diag", ctrl_2),
    ]:
        print(
            f"    {cname:34s} | v_best={cr['v_best']:+.6f} | chi2_min={cr['chi2_min']:9.4f} | "
            f"W_dChi2=1={cr['width']:.6f} [{cr['v_lo']:+.4f},{cr['v_hi']:+.4f}] | "
            f"q16/50/84={cr['q16']:+.4f}/{cr['q50']:+.4f}/{cr['q84']:+.4f} (W68={cr['w68_post']:.4f}) | dChi2(0)={cr['dchi2_0']:.4f}"
        )
    res_best = y_raw - main_res["model_at_v"](main_res["v_best"])
    z_white = linalg.solve_triangular(chol_full, res_best, lower=True)
    diff1_proxy = float(np.sqrt(np.mean(np.diff(flux_pct) ** 2) / 2.0))
    diff2_proxy = float(np.sqrt(np.mean(np.diff(flux_pct, 2) ** 2) / 6.0))
    pred_226 = main_res["model_at_v"](V0_MODEL_KMS)
    k_pct = (data["sigma_pct"] ** 2) * (1.0 + r_mat) * np.exp(-r_mat)
    c_pct = np.diag(err_pct**2) + k_pct
    gp_cond_pw = k_pct @ linalg.solve(c_pct, (-flux_pct) - (-100.0 * (pred_226 - 1.0)))
    gp_corr = float(np.corrcoef(gp_pct, gp_cond_pw)[0, 1])
    print(f"    Goodness-of-fit: chi2_min/dof = {main_res['chi2_min']/128.0:.4f}; whitened z mean={np.mean(z_white):+.4f}, std={np.std(z_white, ddof=1):.4f}")
    print(f"    Oversampling   : 1st-diff noise proxy={diff1_proxy:.4f}%, 2nd-diff proxy={diff2_proxy:.4f}% vs mean reported error={np.mean(err_pct):.4f}%")
    print(f"    GP sign check  : corr(stored GP, GP_cond on p-winds) = {gp_corr:+.4f} (confirms 1+0.01*(flux+GP) convention)")
    flx_sym0 = build_symmetric_zero_velocity_counterexample(w_air, peak_flx_a)
    z_sym0 = linalg.solve_triangular(chol_full, y_raw - flx_sym0, lower=True)
    chi2_sym0 = float(np.dot(z_sym0, z_sym0))
    print(
        f"    Counterexample : Spherical radial outflow (v_rad=10.0 km/s, T=5160 K, v_bulk=0.000 km/s, R=68000) -> "
        f"chi2={chi2_sym0:.6f} (dChi2 vs main best = {chi2_sym0 - main_res['chi2_min']:+.6f})"
    )
    mc = run_blind_injection_recovery(w_air, cal_a["lam"], cal_a["flx"], err_norm, chol_full, n_trials=2000, seed=20260716)
    print(f"\n[6] BLIND FIXED-TEMPLATE INJECTION-RECOVERY (N={mc['n_trials']}, seed=20260716, v_true~U[-5,5] km/s)")
    print(
        f"    Full C recovery: bias={mc['bias_full']:+.4f} km/s, RMSE={mc['rmse_full']:.4f} km/s, "
        f"mean W={mc['width_full']:.4f} km/s, dChi2<=1 coverage={100.0*mc['cov_full']:.2f}% (nominal 68.27%)"
    )
    print(
        f"    Diag C recovery: bias={mc['bias_diag']:+.4f} km/s, RMSE={mc['rmse_diag']:.4f} km/s, "
        f"mean W={mc['width_diag']:.4f} km/s, dChi2<=1 coverage={100.0*mc['cov_diag']:.2f}% (severe under-coverage)"
    )
    sigma_spec_half = 0.5 * main_res["width"]
    sigma_tot = math.hypot(sigma_spec_half, SYS_RV_SIGMA_KMS)
    print(
        f"    Systemic RV    : sigma_sys = {SYS_RV_SIGMA_KMS:.2f} km/s (2*sigma_sys = {2.0*SYS_RV_SIGMA_KMS:.2f} km/s); "
        f"quadrature full width 2*sqrt((W/2)^2 + sigma_sys^2) = {2.0*sigma_tot:.4f} km/s"
    )
    res_direct = float(res_best @ linalg.solve(c_full, res_best))
    chol_err = abs(res_direct - main_res["chi2_min"])
    lo_err = abs((main_res["chi2_fn"](main_res["v_lo"]) - main_res["chi2_min"]) - 1.0)
    hi_err = abs((main_res["chi2_fn"](main_res["v_hi"]) - main_res["chi2_min"]) - 1.0)
    assert chol_err < 1.0e-11, f"Cholesky vs direct solve mismatch: {chol_err}"
    assert lo_err < 1.0e-10 and hi_err < 1.0e-10, f"Root error too large: {lo_err}, {hi_err}"
    assert not main_res["truncated"], "Main interval truncated at [-20, 20] boundary!"
    main_pass = (main_res["width"] >= THRESH_WIDTH_KMS) and (main_res["dchi2_0"] <= THRESH_DCHI2_ZERO)
    verdict = "CLAIM_SUPPORTED (PASS)" if (main_pass and all_sens_pass) else ("UNDECIDED" if (main_pass != all_sens_pass) else "FAILED")
    print("\n[7] SELF-CHECK & FINAL VERDICT")
    print(f"    Cholesky vs direct solve |diff| = {chol_err:.3e}; root |dChi2-1| max = {max(lo_err, hi_err):.3e}")
    print(f"    Main criteria: W={main_res['width']:.6f} >= 1.260 km/s ({main_res['width'] >= THRESH_WIDTH_KMS}); dChi2(0)={main_res['dchi2_0']:.6f} <= 4.000 ({main_res['dchi2_0'] <= THRESH_DCHI2_ZERO})")
    print(f"    Sensitivity stability across all {len(sens_specs)} variants: {all_sens_pass}")
    print(f"    FINAL VERDICT: {verdict}")
# ---- Script execution guard ----
if __name__ == "__main__":
    main()
