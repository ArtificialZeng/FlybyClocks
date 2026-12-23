import sys
import math
import hashlib
import numpy as np
#
EXPECTED_PAYLOAD_SHA256 = "c1ced5ff2737caab034af7121910da925ef78b1e9941f52c7263cc71b750e58b"
BAND_C = (3.7, 4.1)
BAND_I = (4.2, 4.4)
BAND_CR = (4.5, 4.7)
ANCHOR_E = 4800.0
ANCHOR_B = 7100.0
FP_PAD = 1e-10
#
def load_and_verify_payload(filepath):
    with open(filepath, "r", encoding="utf-8") as fh:
        raw_all = fh.read().splitlines()
    in_block = False
    has_begin = False
    has_end = False
    inner = []
    for ln in raw_all:
        s = ln.strip()
        if not s:
            continue
        if s == "BEGIN_TR01":
            in_block = True
            has_begin = True
            continue
        if s == "END_TR01":
            has_end = True
            break
        if in_block:
            inner.append(s)
    if not has_begin:
        inner = [ln.strip() for ln in raw_all if ln.strip() and ln.strip() != "END_TR01"]
        has_end = any(ln.strip() == "END_TR01" for ln in raw_all)
    canonical = "\n".join(inner)
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    if digest != EXPECTED_PAYLOAD_SHA256:
        raise ValueError(f"Payload SHA256 mismatch: {digest} != {EXPECTED_PAYLOAD_SHA256}")
    return inner, digest, has_end
#
def parse_e_svg(lines):
    mat = None
    x_ticks = []
    y_ticks = []
    raw_pts = None
    for ln in lines:
        if ln.startswith("E SVG") and "matrix(" in ln:
            m_str = ln.split("matrix(", 1)[1].split(")", 1)[0]
            mat = [float(v.strip()) for v in m_str.split(",")]
        elif ln.startswith("x "):
            p = ln.split()
            val = float(p[1])
            xr, yr = float(p[3]), float(p[4])
            xt = mat[0] * xr + mat[2] * yr + mat[4]
            x_ticks.append((val, xt))
        elif ln.startswith("y "):
            p = ln.split()
            val = float(p[1])
            xr, yr = float(p[3]), float(p[4])
            yt = mat[1] * xr + mat[3] * yr + mat[5]
            y_ticks.append((val, yt))
        elif ln.startswith("M "):
            toks = ln.replace("M", " ").replace("L", " ").split()
            vals = [float(v) for v in toks]
            raw_pts = [(vals[i], vals[i + 1]) for i in range(0, len(vals), 2)]
    xp = np.array([t[1] for t in x_ticks], dtype=float)
    xv = np.array([t[0] for t in x_ticks], dtype=float)
    mx, bx = np.polyfit(xp, xv, 1)
    x_res = np.max(np.abs(xv - (mx * xp + bx)))
    yp = np.array([t[1] for t in y_ticks], dtype=float)
    yv = np.array([t[0] for t in y_ticks], dtype=float)
    my, by = np.polyfit(yp, yv, 1)
    y_res = np.max(np.abs(yv - (my * yp + by)))
    pts = []
    for xr, yr in raw_pts:
        xt = mat[0] * xr + mat[2] * yr + mat[4]
        yt = mat[1] * xr + mat[3] * yr + mat[5]
        pts.append((mx * xt + bx, my * yt + by))
    e_poly = np.array(pts, dtype=float)
    if not np.all(np.diff(e_poly[:, 0]) > 0.0):
        raise ValueError("E polyline wavelengths not strictly increasing")
    dx_svg_bound = 0.5e-6 * abs(mat[0] * mx) + x_res
    return e_poly, (mx, bx, x_res, dx_svg_bound), (my, by, y_res)
#
def parse_b_regions(lines):
    regions = {}
    curr = None
    for ln in lines:
        if ln.startswith("REGION "):
            curr = tuple(int(v) for v in ln.split()[1:])
            regions[curr] = {}
        elif curr is not None and ln[0].isdigit():
            parts = ln.split()
            y = int(parts[0])
            row = {}
            for item in parts[1:]:
                rng, hx = item.split(":")
                rgb = (int(hx[0:2], 16), int(hx[2:4], 16), int(hx[4:6], 16))
                if "-" in rng:
                    x0, x1 = [int(v) for v in rng.split("-")]
                    for x in range(x0, x1 + 1):
                        row[x] = rgb
                else:
                    row[int(rng)] = rgb
            regions[curr][y] = row
    return regions
#
def calibrate_b_axes(regions):
    row269 = regions[(210, 969, 269, 269)][269]
    x_grid_3_6 = [x for x in sorted(row269.keys()) if x >= 500 and row269[x] == (176, 176, 176)]
    if len(x_grid_3_6) != 4:
        raise ValueError(f"Expected 4 horizontal grid centers in 3..6 um, got {x_grid_3_6}")
    x_vals = np.array([3.0, 4.0, 5.0, 6.0], dtype=float)
    x_pix = np.array(x_grid_3_6, dtype=float)
    m_bx, c_bx = np.polyfit(x_pix, x_vals, 1)
    x_res = np.max(np.abs(x_vals - (m_bx * x_pix + c_bx)))
    col969 = regions[(969, 969, 54, 460)]
    y_grid = [y for y in sorted(col969.keys()) if col969[y][969] == (176, 176, 176)]
    if len(y_grid) != 7:
        raise ValueError(f"Expected 7 vertical grid centers, got {y_grid}")
    y_vals = np.array([800.0, 600.0, 400.0, 200.0, 0.0, -200.0, -400.0], dtype=float)
    y_pix = np.array(y_grid, dtype=float)
    m_by, c_by = np.polyfit(y_pix, y_vals, 1)
    y_res = np.max(np.abs(y_vals - (m_by * y_pix + c_by)))
    neg_ay_lo = 0.0
    neg_ay_hi = float("inf")
    for j in range(len(y_vals)):
        for k in range(j + 1, len(y_vals)):
            dv = y_vals[j] - y_vals[k]
            dy = y_pix[k] - y_pix[j]
            neg_ay_lo = max(neg_ay_lo, (dy - 1.0) / dv)
            neg_ay_hi = min(neg_ay_hi, (dy + 1.0) / dv)
    m_by_snap_lo = -1.0 / neg_ay_lo
    m_by_snap_hi = -1.0 / neg_ay_hi
    return (m_bx, c_bx, x_res, x_pix), (m_by, c_by, y_res, y_pix, m_by_snap_lo, m_by_snap_hi)
#
def exact_centroid_box_bounds(ys, w_lo, w_hi):
    n = len(ys)
    c_min = float("inf")
    c_max = float("-inf")
    idx = np.arange(n)
    for split in range(n + 1):
        w_a = np.where(idx < split, w_hi, w_lo)
        s_a = np.sum(w_a)
        if s_a > 0.0:
            c_min = min(c_min, float(np.sum(ys * w_a) / s_a))
        w_b = np.where(idx < split, w_lo, w_hi)
        s_b = np.sum(w_b)
        if s_b > 0.0:
            c_max = max(c_max, float(np.sum(ys * w_b) / s_b))
    return c_min, c_max
#
def srgb_to_linear(ch):
    s = ch / 255.0
    return s / 12.92 if s <= 0.04045 else ((s + 0.055) / 1.055) ** 2.4
#
def extract_b_curves(reg_main):
    xs = np.arange(600, 773, dtype=float)
    ys_all = np.arange(278, 327, dtype=float)
    ym_nom, yy_nom = [], []
    ym_qlo, ym_qhi = [], []
    yy_qlo, yy_qhi = [], []
    ym_srgb, yy_srgb = [], []
    distinct_rgb_count = 0
    min_row_gap = 999
    for x in range(600, 773):
        wm = np.zeros(len(ys_all), dtype=float)
        wy = np.zeros(len(ys_all), dtype=float)
        wm_s = np.zeros(len(ys_all), dtype=float)
        wy_s = np.zeros(len(ys_all), dtype=float)
        for idx, y in enumerate(range(278, 327)):
            r_c, g_c, b_c = reg_main.get(y, {}).get(x, (255, 255, 255))
            if r_c != g_c and r_c != b_c and g_c != b_c:
                distinct_rgb_count += 1
            wm[idx] = max(0.0, 0.5 * (r_c + b_c) - g_c)
            wy[idx] = max(0.0, 0.5 * (r_c + g_c) - b_c)
            rl, gl, bl = srgb_to_linear(r_c), srgb_to_linear(g_c), srgb_to_linear(b_c)
            wm_s[idx] = max(0.0, 0.5 * (rl + bl) - gl)
            wy_s[idx] = max(0.0, 0.5 * (rl + gl) - bl)
        act_m = np.where(wm > 0.0)[0]
        act_y = np.where(wy > 0.0)[0]
        min_row_gap = min(min_row_gap, int(act_y[0] - act_m[-1]))
        ym_nom.append(float(np.sum(ys_all * wm) / np.sum(wm)))
        yy_nom.append(float(np.sum(ys_all * wy) / np.sum(wy)))
        ym_srgb.append(float(np.sum(ys_all * wm_s) / np.sum(wm_s)))
        yy_srgb.append(float(np.sum(ys_all * wy_s) / np.sum(wy_s)))
        i0, i1 = max(0, int(act_m[0]) - 1), min(len(ys_all) - 1, int(act_m[-1]) + 1)
        q0, q1 = exact_centroid_box_bounds(
            ys_all[i0:i1 + 1],
            np.maximum(0.0, wm[i0:i1 + 1] - 1.0),
            np.minimum(191.0, wm[i0:i1 + 1] + 1.0),
        )
        ym_qlo.append(q0)
        ym_qhi.append(q1)
        j0, j1 = max(0, int(act_y[0]) - 1), min(len(ys_all) - 1, int(act_y[-1]) + 1)
        p0, p1 = exact_centroid_box_bounds(
            ys_all[j0:j1 + 1],
            np.maximum(0.0, wy[j0:j1 + 1] - 1.0),
            np.minimum(191.0, wy[j0:j1 + 1] + 1.0),
        )
        yy_qlo.append(p0)
        yy_qhi.append(p1)
    return {
        "xs": xs,
        "ym_nom": np.array(ym_nom),
        "yy_nom": np.array(yy_nom),
        "ym_qlo": np.array(ym_qlo),
        "ym_qhi": np.array(ym_qhi),
        "yy_qlo": np.array(yy_qlo),
        "yy_qhi": np.array(yy_qhi),
        "ym_srgb": np.array(ym_srgb),
        "yy_srgb": np.array(yy_srgb),
        "distinct_rgb_count": distinct_rgb_count,
        "min_row_gap": min_row_gap,
    }
#
def exact_ratio_segment_mean(e0, e1, b0, b1):
    em = 0.5 * (e0 + e1)
    bm = 0.5 * (b0 + b1)
    de = e1 - e0
    db = b1 - b0
    eta = db / (2.0 * bm)
    if abs(eta) < 1e-4:
        e2 = eta * eta
        phi0 = 1.0 + e2 * (1.0 / 3.0 + e2 * (1.0 / 5.0 + e2 * (1.0 / 7.0 + e2 * (1.0 / 9.0 + e2 / 11.0))))
        phi1 = 1.0 / 3.0 + e2 * (1.0 / 5.0 + e2 * (1.0 / 7.0 + e2 * (1.0 / 9.0 + e2 * (1.0 / 11.0 + e2 / 13.0))))
    else:
        phi0 = 0.5 * math.log((1.0 + eta) / (1.0 - eta)) / eta
        phi1 = (phi0 - 1.0) / (eta * eta)
    return (em / bm) * phi0 - (de / (2.0 * bm)) * eta * phi1
#
def band_mean_polyline(poly, w0, w1):
    xs, ys = poly[:, 0], poly[:, 1]
    grid = np.concatenate(([w0], xs[(xs > w0) & (xs < w1)], [w1]))
    gv = np.interp(grid, xs, ys)
    return float(np.sum(0.5 * (gv[:-1] + gv[1:]) * np.diff(grid)) / (w1 - w0))
#
def band_mean_ratio(e_poly, b_poly, w0, w1, scale=ANCHOR_B):
    ex, ey = e_poly[:, 0], e_poly[:, 1]
    bx_p, by_p = b_poly[:, 0], b_poly[:, 1]
    grid = np.unique(np.concatenate(([w0], ex[(ex > w0) & (ex < w1)], bx_p[(bx_p > w0) & (bx_p < w1)], [w1])))
    ev = np.interp(grid, ex, ey)
    bv = np.interp(grid, bx_p, by_p)
    if np.any(bv <= 0.0):
        raise ValueError("Non-positive reference transit depth encountered")
    acc = 0.0
    for i in range(len(grid) - 1):
        acc += (grid[i + 1] - grid[i]) * exact_ratio_segment_mean(ev[i], ev[i + 1], bv[i], bv[i + 1])
    return float(scale * acc / (w1 - w0))
#
def band_mean_product(poly_f, poly_g, w0, w1):
    fx, fy = poly_f[:, 0], poly_f[:, 1]
    gx, gy = poly_g[:, 0], poly_g[:, 1]
    grid = np.unique(np.concatenate(([w0], fx[(fx > w0) & (fx < w1)], gx[(gx > w0) & (gx < w1)], [w1])))
    mid = 0.5 * (grid[:-1] + grid[1:])
    f_l, f_m, f_r = np.interp(grid[:-1], fx, fy), np.interp(mid, fx, fy), np.interp(grid[1:], fx, fy)
    g_l, g_m, g_r = np.interp(grid[:-1], gx, gy), np.interp(mid, gx, gy), np.interp(grid[1:], gx, gy)
    return float(np.sum((np.diff(grid) / 6.0) * (f_l * g_l + 4.0 * f_m * g_m + f_r * g_r)) / (w1 - w0))
#
def band_mean_abs_product(poly_f, poly_g, w0, w1):
    fx, fy = poly_f[:, 0], poly_f[:, 1]
    gx, gy = poly_g[:, 0], poly_g[:, 1]
    base = np.unique(np.concatenate(([w0], fx[(fx > w0) & (fx < w1)], gx[(gx > w0) & (gx < w1)], [w1])))
    fb = np.interp(base, fx, fy)
    zeros = [
        base[i] - fb[i] * (base[i + 1] - base[i]) / (fb[i + 1] - fb[i])
        for i in range(len(base) - 1)
        if fb[i] * fb[i + 1] < 0.0
    ]
    grid = np.unique(np.concatenate((base, zeros)))
    abs_f = np.column_stack([grid, np.abs(np.interp(grid, fx, fy))])
    return band_mean_product(abs_f, poly_g, w0, w1)
#
def build_exact_envelope(wl_min, wl_max, u_min, u_max, w0, w1):
    if not (np.all(np.diff(wl_min) > 0.0) and np.all(np.diff(wl_max) > 0.0)):
        raise ValueError("Envelope vertex lower/upper bounds must be strictly increasing")
    n = len(wl_min)
    up_pieces = []
    lo_pieces = []
    for i in range(n - 1):
        if wl_max[i + 1] > w0 and wl_min[i] < w1:
            if u_max[i + 1] >= u_max[i]:
                s = (u_max[i + 1] - u_max[i]) / (wl_min[i + 1] - wl_min[i])
                up_pieces.append((wl_min[i], wl_min[i + 1], s, u_max[i] - s * wl_min[i]))
                if wl_max[i + 1] > wl_min[i + 1]:
                    up_pieces.append((wl_min[i + 1], wl_max[i + 1], 0.0, u_max[i + 1]))
            else:
                if wl_max[i] > wl_min[i]:
                    up_pieces.append((wl_min[i], wl_max[i], 0.0, u_max[i]))
                s = (u_max[i + 1] - u_max[i]) / (wl_max[i + 1] - wl_max[i])
                up_pieces.append((wl_max[i], wl_max[i + 1], s, u_max[i] - s * wl_max[i]))
            if u_min[i + 1] <= u_min[i]:
                s = (u_min[i + 1] - u_min[i]) / (wl_min[i + 1] - wl_min[i])
                lo_pieces.append((wl_min[i], wl_min[i + 1], s, u_min[i] - s * wl_min[i]))
                if wl_max[i + 1] > wl_min[i + 1]:
                    lo_pieces.append((wl_min[i + 1], wl_max[i + 1], 0.0, u_min[i + 1]))
            else:
                if wl_max[i] > wl_min[i]:
                    lo_pieces.append((wl_min[i], wl_max[i], 0.0, u_min[i]))
                s = (u_min[i + 1] - u_min[i]) / (wl_max[i + 1] - wl_max[i])
                lo_pieces.append((wl_max[i], wl_max[i + 1], s, u_min[i] - s * wl_max[i]))
    def resolve(pieces, is_max):
        bps = [w0, w1]
        for a_p, b_p, _, _ in pieces:
            if w0 < a_p < w1:
                bps.append(float(a_p))
            if w0 < b_p < w1:
                bps.append(float(b_p))
        bps = sorted(set(bps))
        all_bps = [w0, w1]
        for k in range(len(bps) - 1):
            left, right = bps[k], bps[k + 1]
            if right - left <= 1e-15:
                continue
            mid = 0.5 * (left + right)
            act = [(s, c_i) for (a_p, b_p, s, c_i) in pieces if a_p <= mid <= b_p]
            all_bps.extend([left, right])
            for p1 in range(len(act)):
                for p2 in range(p1 + 1, len(act)):
                    ds = act[p1][0] - act[p2][0]
                    if abs(ds) > 1e-15:
                        xi = (act[p2][1] - act[p1][1]) / ds
                        if left < xi < right:
                            all_bps.append(float(xi))
        grid = np.array(sorted(set(all_bps)), dtype=float)
        px = [grid[0]]
        py = []
        max_jump = 0.0
        for k in range(len(grid) - 1):
            left, right = grid[k], grid[k + 1]
            if right - left <= 1e-15:
                continue
            act = [(s, c_i) for (a_p, b_p, s, c_i) in pieces if a_p - 1e-12 <= left and right <= b_p + 1e-12]
            vl = max(s * left + c_i for s, c_i in act) if is_max else min(s * left + c_i for s, c_i in act)
            vr = max(s * right + c_i for s, c_i in act) if is_max else min(s * right + c_i for s, c_i in act)
            if not py:
                py.append(vl)
            else:
                max_jump = max(max_jump, abs(vl - py[-1]))
            px.append(right)
            py.append(vr)
        return np.column_stack([px, py]), max_jump
    lo_poly, jmp_lo = resolve(lo_pieces, False)
    up_poly, jmp_up = resolve(up_pieces, True)
    return lo_poly, up_poly, max(jmp_lo, jmp_up)
#
def compute_guaranteed_bounds(e_poly, wl_min_b, wl_max_b, u_min_b, u_max_b, delta_e, q_part=48):
    c0, c1 = BAND_C
    i0, i1 = BAND_I
    lo_c, up_c, jmp_c = build_exact_envelope(wl_min_b, wl_max_b, u_min_b - FP_PAD, u_max_b + FP_PAD, c0, c1)
    lo_i, up_i, jmp_i = build_exact_envelope(wl_min_b, wl_max_b, u_min_b - FP_PAD, u_max_b + FP_PAD, i0, i1)
    mu_c_min = band_mean_polyline(lo_c, c0, c1)
    mu_c_max = band_mean_polyline(up_c, c0, c1)
    ex, ey = e_poly[:, 0], e_poly[:, 1]
    m_cnt = len(ex)
    act_k = [
        k for k in range(m_cnt)
        if ((ex[k + 1] if k < m_cnt - 1 else ex[-1]) > c0 and (ex[k - 1] if k > 0 else ex[0]) < c1)
        or ((ex[k + 1] if k < m_cnt - 1 else ex[-1]) > i0 and (ex[k - 1] if k > 0 else ex[0]) < i1)
    ]
    ec_nom = band_mean_polyline(e_poly, c0, c1)
    ei_nom = band_mean_polyline(e_poly, i0, i1)
    a_flat_nom = ei_nom - ec_nom
    de_nom = np.column_stack([ex, ey - ec_nom + ANCHOR_E])
    delta_e_nom = np.column_stack([ex, ey - ec_nom])
    grid_c = np.unique(np.concatenate((lo_c[:, 0], up_c[:, 0])))
    lo_cv = np.interp(grid_c, lo_c[:, 0], lo_c[:, 1])
    up_cv = np.interp(grid_c, up_c[:, 0], up_c[:, 1])
    ub_mid_c = np.column_stack([grid_c, 0.5 * (lo_cv + up_cv)])
    rb_c = np.column_stack([grid_c, 0.5 * (up_cv - lo_cv)])
    eta_c1 = (1.0 / ANCHOR_B) * band_mean_abs_product(delta_e_nom, rb_c, c0, c1) + (2.0 * delta_e / ANCHOR_B) * band_mean_polyline(rb_c, c0, c1)
    cross_nom = -(1.0 / ANCHOR_B) * band_mean_product(delta_e_nom, ub_mid_c, c0, c1)
    hats, beta_v, cross_kv, ec_kv = [], [], [], []
    for k in act_k:
        hy = np.zeros(m_cnt, dtype=float)
        hy[k] = 1.0
        s0, s1 = max(0, k - 2), min(m_cnt, k + 3)
        h_poly = np.column_stack([ex[s0:s1], hy[s0:s1]])
        mc_k = band_mean_polyline(h_poly, c0, c1)
        mi_k = band_mean_polyline(h_poly, i0, i1)
        dphi_c = np.column_stack([ex, hy - mc_k])
        hats.append(h_poly)
        ec_kv.append(mc_k)
        beta_v.append(mi_k - mc_k)
        cross_kv.append(-(1.0 / ANCHOR_B) * band_mean_product(dphi_c, ub_mid_c, c0, c1))
    beta_v = np.array(beta_v)
    cross_kv = np.array(cross_kv)
    ec_kv = np.array(ec_kv)
    union_c = np.unique(np.concatenate(([c0], ex[(ex > c0) & (ex < c1)], grid_c, [c1])))
    de_uc = np.interp(union_c, de_nom[:, 0], de_nom[:, 1])
    lo_uc = np.interp(union_c, lo_c[:, 0], lo_c[:, 1])
    up_uc = np.interp(union_c, up_c[:, 0], up_c[:, 1])
    dw_uc = np.diff(union_c)
    de_smin = np.minimum(de_uc[:-1], de_uc[1:]) - 2.0 * delta_e
    de_smax = np.maximum(de_uc[:-1], de_uc[1:]) + 2.0 * delta_e
    if np.any(de_smin <= 0.0):
        raise ValueError("Non-positive target transit depth lower bound")
    mu_edges = np.linspace(mu_c_min, mu_c_max, q_part + 1)
    rho_lo, rho_up = float("inf"), float("-inf")
    ab_lo, ab_up = float("inf"), float("-inf")
    unit_i = np.array([[i0 - 0.1, 1.0], [i1 + 0.1, 1.0]])
    for q in range(q_part):
        mq0, mq1 = mu_edges[q], mu_edges[q + 1]
        db_i_lo = np.column_stack([up_i[:, 0], ANCHOR_B + up_i[:, 1] - mq0])
        db_i_up = np.column_stack([lo_i[:, 0], ANCHOR_B + lo_i[:, 1] - mq1])
        mi_lo_nom = band_mean_ratio(de_nom, db_i_lo, i0, i1)
        mi_up_nom = band_mean_ratio(de_nom, db_i_up, i0, i1)
        wi_lo_m = band_mean_ratio(unit_i, db_i_lo, i0, i1)
        wi_up_m = band_mean_ratio(unit_i, db_i_up, i0, i1)
        g_lo = np.zeros(len(act_k), dtype=float)
        g_up = np.zeros(len(act_k), dtype=float)
        for idx, h_poly in enumerate(hats):
            has_i = (beta_v[idx] + ec_kv[idx]) > 0.0
            wp_lo = band_mean_ratio(h_poly, db_i_lo, i0, i1) if has_i else 0.0
            wp_up = band_mean_ratio(h_poly, db_i_up, i0, i1) if has_i else 0.0
            g_lo[idx] = (wp_lo - ec_kv[idx] * wi_lo_m) - cross_kv[idx]
            g_up[idx] = (wp_up - ec_kv[idx] * wi_up_m) - cross_kv[idx]
        d_smin = np.minimum(lo_uc[:-1], lo_uc[1:]) - mq1
        d_smax = np.maximum(up_uc[:-1], up_uc[1:]) - mq0
        p_min = (d_smin * d_smin) / (ANCHOR_B * (ANCHOR_B + d_smin))
        p_max = (d_smax * d_smax) / (ANCHOR_B * (ANCHOR_B + d_smax))
        phi_up = np.maximum(p_min, p_max)
        phi_lo = np.where((d_smin <= 0.0) & (d_smax >= 0.0), 0.0, np.minimum(p_min, p_max))
        conv_up = float(np.sum(dw_uc * de_smax * phi_up) / (c1 - c0))
        conv_lo = float(np.sum(dw_uc * de_smin * phi_lo) / (c1 - c0))
        c_lo_val = mi_lo_nom - ANCHOR_E - cross_nom - eta_c1 - conv_up - FP_PAD
        c_up_val = mi_up_nom - ANCHOR_E - cross_nom + eta_c1 - conv_lo + FP_PAD
        ab_lo = min(ab_lo, float(c_lo_val - delta_e * np.sum(np.abs(g_lo))))
        ab_up = max(ab_up, float(c_up_val + delta_e * np.sum(np.abs(g_up))))
        lam = c_lo_val / a_flat_nom
        for _ in range(8):
            eps_s = -delta_e * np.sign(g_lo - lam * beta_v)
            lam = float((c_lo_val + np.dot(g_lo, eps_s)) / (a_flat_nom + np.dot(beta_v, eps_s)))
        lam_cert = lam - 1e-13
        if (c_lo_val - lam_cert * a_flat_nom) - delta_e * float(np.sum(np.abs(g_lo - lam_cert * beta_v))) < 0.0:
            raise RuntimeError("Dinkelbach lower certificate check failed")
        rho_lo = min(rho_lo, lam_cert)
        cap_l = c_up_val / a_flat_nom
        for _ in range(8):
            eps_s = delta_e * np.sign(g_up - cap_l * beta_v)
            cap_l = float((c_up_val + np.dot(g_up, eps_s)) / (a_flat_nom + np.dot(beta_v, eps_s)))
        cap_cert = cap_l + 1e-13
        if (c_up_val - cap_cert * a_flat_nom) + delta_e * float(np.sum(np.abs(g_up - cap_cert * beta_v))) > 0.0:
            raise RuntimeError("Dinkelbach upper certificate check failed")
        rho_up = max(rho_up, cap_cert)
    af_lo = float(a_flat_nom - delta_e * np.sum(np.abs(beta_v)) - FP_PAD)
    af_up = float(a_flat_nom + delta_e * np.sum(np.abs(beta_v)) + FP_PAD)
    if af_lo <= 0.0 or ab_lo <= 0.0 or rho_lo <= 0.0:
        raise RuntimeError("Non-positive amplitude encountered inside envelope")
    return {
        "a_flat_bounds": (af_lo, af_up),
        "a_b_bounds": (ab_lo, ab_up),
        "cost_bounds": (1.0 / (rho_up * rho_up), 1.0 / (rho_lo * rho_lo)),
        "max_jump": max(jmp_c, jmp_i),
        "lo_c": lo_c,
        "up_c": up_c,
        "lo_i": lo_i,
        "up_i": up_i,
    }
#
def constructive_witness_bounds(e_poly, xs_p, y_nom, m_bx, c_bx, m_by, c_by, dx_p, dy_p, de_ppm):
    c0, c1 = BAND_C
    i0, i1 = BAND_I
    u_nom = m_by * y_nom + c_by
    du = abs(m_by) * dy_p
    ex, ey = e_poly[:, 0], e_poly[:, 1]
    w_nom = m_bx * xs_p + c_bx
    in_cb = (w_nom >= c0 - 0.03) & (w_nom <= c1 + 0.03)
    in_ib = (w_nom >= i0 - 0.03) & (w_nom <= i1 + 0.03)
    slope = np.gradient(u_nom)
    du_hi = np.where(in_ib, du, np.where(in_cb, -du, 0.0))
    dx_hi = np.zeros(len(xs_p), dtype=float)
    for idx in range(len(xs_p)):
        if in_ib[idx]:
            dx_hi[idx] = -dx_p if slope[idx] >= 0.0 else dx_p
        elif in_cb[idx]:
            dx_hi[idx] = dx_p if slope[idx] >= 0.0 else -dx_p
    for idx in range(1, len(xs_p)):
        if (xs_p[idx] + dx_hi[idx]) < (xs_p[idx - 1] + dx_hi[idx - 1]):
            mid = 0.5 * (xs_p[idx] + dx_hi[idx] + xs_p[idx - 1] + dx_hi[idx - 1])
            dx_hi[idx - 1] = float(np.clip(mid - xs_p[idx - 1], -dx_p, dx_p))
            dx_hi[idx] = float(np.clip(xs_p[idx - 1] + dx_hi[idx - 1] - xs_p[idx], -dx_p, dx_p))
    in_ce = (ex >= c0 - 0.05) & (ex <= c1 + 0.05)
    in_ie = (ex >= i0 - 0.05) & (ex <= i1 + 0.05)
    costs = []
    for sb in (1.0, -1.0):
        for se in (1.0, -1.0):
            xb = xs_p + sb * dx_hi
            ub = u_nom + sb * du_hi
            ye = ey + np.where(in_ie, se * de_ppm, np.where(in_ce, -se * de_ppm, 0.0))
            ep = np.column_stack([ex, ye])
            bp = np.column_stack([m_bx * xb + c_bx, ub])
            ec_v = band_mean_polyline(ep, c0, c1)
            ei_v = band_mean_polyline(ep, i0, i1)
            af_v = ei_v - ec_v
            de_v = np.column_stack([ex, ye - ec_v + ANCHOR_E])
            bc_v = band_mean_polyline(bp, c0, c1)
            db_v = np.column_stack([bp[:, 0], bp[:, 1] - bc_v + ANCHOR_B])
            ab_v = band_mean_ratio(de_v, db_v, i0, i1) - band_mean_ratio(de_v, db_v, c0, c1)
            costs.append((af_v / ab_v) ** 2)
    return min(costs), max(costs)
#
def y_interval_to_u_interval(y_lo, y_hi, m_lo, m_hi, y_piv=308.0):
    v1 = m_lo * (y_lo - y_piv)
    v2 = m_lo * (y_hi - y_piv)
    v3 = m_hi * (y_lo - y_piv)
    v4 = m_hi * (y_hi - y_piv)
    return np.minimum(np.minimum(v1, v2), np.minimum(v3, v4)), np.maximum(np.maximum(v1, v2), np.maximum(v3, v4))
#
def compute_px_polytope_expanded_bounds(e_poly, xs_p, u_haze_box, u_thin_box, delta_e_exp, na=16, nb=16):
    da_edges = np.linspace(-1.0 / 3.0, 1.0 / 3.0, na + 1)
    h_lo, h_up = float("inf"), float("-inf")
    t_lo, t_up = float("inf"), float("-inf")
    cells = 0
    for ia in range(na):
        da0, da1 = da_edges[ia], da_edges[ia + 1]
        lo_0 = -0.5 - min(3.0 * da0, 6.0 * da0)
        lo_1 = -0.5 - min(3.0 * da1, 6.0 * da1)
        hi_0 = 0.5 - max(3.0 * da0, 6.0 * da0)
        hi_1 = 0.5 - max(3.0 * da1, 6.0 * da1)
        db_edges = np.linspace(min(lo_0, lo_1), max(hi_0, hi_1), nb + 1)
        a0, a1 = 142.0 + da0, 142.0 + da1
        for ib in range(nb):
            db0, db1 = db_edges[ib], db_edges[ib + 1]
            c_lo_da = max(da0, (-0.5 - db1) / 3.0 if (-0.5 - db1) >= 0.0 else (-0.5 - db1) / 6.0)
            c_hi_da = min(da1, (0.5 - db0) / 6.0 if (0.5 - db0) >= 0.0 else (0.5 - db0) / 3.0)
            if c_lo_da > c_hi_da + 1e-14:
                continue
            cells += 1
            b0, b1 = 103.0 + db0, 103.0 + db1
            wl_lo = (xs_p - 0.5 - b1) / a1
            wl_hi = (xs_p + 0.5 - b0) / a0
            rh = compute_guaranteed_bounds(e_poly, wl_lo, wl_hi, u_haze_box[0], u_haze_box[1], delta_e_exp, q_part=16)
            rt = compute_guaranteed_bounds(e_poly, wl_lo, wl_hi, u_thin_box[0], u_thin_box[1], delta_e_exp, q_part=16)
            h_lo = min(h_lo, rh["cost_bounds"][0])
            h_up = max(h_up, rh["cost_bounds"][1])
            t_lo = min(t_lo, rt["cost_bounds"][0])
            t_up = max(t_up, rt["cost_bounds"][1])
    return (h_lo, h_up), (t_lo, t_up), cells
#
def independent_self_check(lines, e_poly, b_data, m_bx, c_bx, m_by, c_by, a_flat, a_haze, a_thin, lock_haze, lock_thin):
    raw_grid = {}
    in_main = False
    for ln in lines:
        if ln.startswith("REGION "):
            in_main = (ln.strip() == "REGION 600 772 278 326")
            continue
        if in_main and ln[0].isdigit():
            toks = ln.split()
            yv = int(toks[0])
            for tk in toks[1:]:
                xp_s, hx = tk.split(":")
                rgb = (int(hx[0:2], 16), int(hx[2:4], 16), int(hx[4:6], 16))
                if "-" in xp_s:
                    u0, u1 = [int(z) for z in xp_s.split("-")]
                    for xv in range(u0, u1 + 1):
                        raw_grid[(xv, yv)] = rgb
                else:
                    raw_grid[(int(xp_s), yv)] = rgb
    max_m_diff = 0.0
    max_y_diff = 0.0
    for idx, xv in enumerate(range(600, 773)):
        nm, dm, ny, dy = 0.0, 0.0, 0.0, 0.0
        for yv in range(278, 327):
            rc, gc, bc = raw_grid.get((xv, yv), (255, 255, 255))
            wm = max(0.0, 0.5 * (rc + bc) - gc)
            wy = max(0.0, 0.5 * (rc + gc) - bc)
            nm += yv * wm
            dm += wm
            ny += yv * wy
            dy += wy
        max_m_diff = max(max_m_diff, abs((nm / dm) - b_data["ym_nom"][idx]))
        max_y_diff = max(max_y_diff, abs((ny / dy) - b_data["yy_nom"][idx]))
    n_quad = 200000
    wc = (np.arange(n_quad) + 0.5) * ((BAND_C[1] - BAND_C[0]) / n_quad) + BAND_C[0]
    wi = (np.arange(n_quad) + 0.5) * ((BAND_I[1] - BAND_I[0]) / n_quad) + BAND_I[0]
    wb_nom = m_bx * b_data["xs"] + c_bx
    uh_nom = m_by * b_data["ym_nom"] + c_by
    ut_nom = m_by * b_data["yy_nom"] + c_by
    ec_q = float(np.mean(np.interp(wc, e_poly[:, 0], e_poly[:, 1])))
    de_c = np.interp(wc, e_poly[:, 0], e_poly[:, 1]) - ec_q + ANCHOR_E
    de_i = np.interp(wi, e_poly[:, 0], e_poly[:, 1]) - ec_q + ANCHOR_E
    hc_q = float(np.mean(np.interp(wc, wb_nom, uh_nom)))
    dh_c = np.interp(wc, wb_nom, uh_nom) - hc_q + ANCHOR_B
    dh_i = np.interp(wi, wb_nom, uh_nom) - hc_q + ANCHOR_B
    tc_q = float(np.mean(np.interp(wc, wb_nom, ut_nom)))
    dt_c = np.interp(wc, wb_nom, ut_nom) - tc_q + ANCHOR_B
    dt_i = np.interp(wi, wb_nom, ut_nom) - tc_q + ANCHOR_B
    af_q = float(np.mean(de_i) - np.mean(de_c))
    ah_q = float(np.mean(ANCHOR_B * de_i / dh_i) - np.mean(ANCHOR_B * de_c / dh_c))
    at_q = float(np.mean(ANCHOR_B * de_i / dt_i) - np.mean(ANCHOR_B * de_c / dt_c))
    quad_err = max(abs(af_q - a_flat), abs(ah_q - a_haze), abs(at_q - a_thin))
    rng = np.random.default_rng(20261223)
    env_viol = 0
    cost_viol = 0
    du_lock = abs(m_by) * 0.5
    tc_grid = np.linspace(BAND_C[0], BAND_C[1], 200)
    ti_grid = np.linspace(BAND_I[0], BAND_I[1], 200)
    loc_v = np.interp(tc_grid, lock_haze["lo_c"][:, 0], lock_haze["lo_c"][:, 1])
    upc_v = np.interp(tc_grid, lock_haze["up_c"][:, 0], lock_haze["up_c"][:, 1])
    loi_v = np.interp(ti_grid, lock_haze["lo_i"][:, 0], lock_haze["lo_i"][:, 1])
    upi_v = np.interp(ti_grid, lock_haze["up_i"][:, 0], lock_haze["up_i"][:, 1])
    for _ in range(2000):
        rx = b_data["xs"] + rng.uniform(-0.5, 0.5, size=len(b_data["xs"]))
        rwl = m_bx * rx + c_bx
        ruh = uh_nom + rng.uniform(-du_lock, du_lock, size=len(uh_nom))
        rut = ut_nom + rng.uniform(-du_lock, du_lock, size=len(ut_nom))
        rye = e_poly[:, 1] + rng.uniform(-0.5, 0.5, size=len(e_poly))
        if np.any(np.interp(tc_grid, rwl, ruh) < loc_v) or np.any(np.interp(tc_grid, rwl, ruh) > upc_v):
            env_viol += 1
        if np.any(np.interp(ti_grid, rwl, ruh) < loi_v) or np.any(np.interp(ti_grid, rwl, ruh) > upi_v):
            env_viol += 1
        ep_r = np.column_stack([e_poly[:, 0], rye])
        ec_r = band_mean_polyline(ep_r, BAND_C[0], BAND_C[1])
        af_r = band_mean_polyline(ep_r, BAND_I[0], BAND_I[1]) - ec_r
        de_r = np.column_stack([e_poly[:, 0], rye - ec_r + ANCHOR_E])
        bph_r = np.column_stack([rwl, ruh])
        hc_r = band_mean_polyline(bph_r, BAND_C[0], BAND_C[1])
        dbh_r = np.column_stack([rwl, ruh - hc_r + ANCHOR_B])
        ah_r = band_mean_ratio(de_r, dbh_r, BAND_I[0], BAND_I[1]) - band_mean_ratio(de_r, dbh_r, BAND_C[0], BAND_C[1])
        ch_r = (af_r / ah_r) ** 2
        bpt_r = np.column_stack([rwl, rut])
        tc_r = band_mean_polyline(bpt_r, BAND_C[0], BAND_C[1])
        dbt_r = np.column_stack([rwl, rut - tc_r + ANCHOR_B])
        at_r = band_mean_ratio(de_r, dbt_r, BAND_I[0], BAND_I[1]) - band_mean_ratio(de_r, dbt_r, BAND_C[0], BAND_C[1])
        ct_r = (af_r / at_r) ** 2
        if not (lock_haze["cost_bounds"][0] <= ch_r <= lock_haze["cost_bounds"][1]):
            cost_viol += 1
        if not (lock_thin["cost_bounds"][0] <= ct_r <= lock_thin["cost_bounds"][1]):
            cost_viol += 1
    return {
        "max_reparse_diff_px": max(max_m_diff, max_y_diff),
        "quad_max_err_ppm": quad_err,
        "mc_env_violations": env_viol,
        "mc_cost_violations": cost_viol,
    }
#
def main():
    filepath = sys.argv[1] if len(sys.argv) > 1 else "tr01_raw.txt"
    lines, sha, has_end = load_and_verify_payload(filepath)
    print("=== [1] PAYLOAD & TRANSCRIPTION INTEGRITY ===")
    print(f"Input file: {filepath} | Non-empty payload lines: {len(lines)} | END_TR01 present: {has_end}")
    print(f"Canonical SHA256: {sha} (VERIFIED)")
    print(f"Header PDF hashes: {lines[0]} | {lines[1]}")
    e_poly, e_xcal, e_ycal = parse_e_svg(lines)
    regions = parse_b_regions(lines)
    b_xcal, b_ycal = calibrate_b_axes(regions)
    b_data = extract_b_curves(regions[(600, 772, 278, 326)])
    m_bx, c_bx, bx_res, bx_pix = b_xcal
    m_by, c_by, by_res, by_pix, m_by_lo, m_by_hi = b_ycal
    print("=== [2] COORDINATE CALIBRATION & RASTER EXTRACTION ===")
    print(f"E SVG x-fit: wl = {e_xcal[0]:.12f}*xp + ({e_xcal[1]:.12f}), max tick res = {e_xcal[2]:.3e} um")
    print(f"E SVG y-fit: ppm = {e_ycal[0]:.12f}*yp + ({e_ycal[1]:.12f}), max tick res = {e_ycal[2]:.6f} ppm")
    print(f"E polyline vertices: {len(e_poly)}, range = [{e_poly[0, 0]:.6f}, {e_poly[-1, 0]:.6f}] um")
    print(f"B PNG x-fit (3..6 um at {bx_pix.tolist()}): wl = {m_bx:.12f}*x + ({c_bx:.12f}), max res = {bx_res:.3e} um")
    print(f"B PNG y-fit (800..-400 ppm at {by_pix.tolist()}): ppm = {m_by:.12f}*y + ({c_by:.12f}), max res = {by_res:.6f} ppm")
    print(f"B +-0.5px grid-snap slope polytope m_by: [{m_by_lo:.8f}, {m_by_hi:.8f}] ppm/px")
    print(f"B two-curve overlap pixels (R,G,B all distinct): {b_data['distinct_rgb_count']} | min vertical row gap: {b_data['min_row_gap']} px")
    max_qm = float(np.max(np.maximum(b_data["ym_nom"] - b_data["ym_qlo"], b_data["ym_qhi"] - b_data["ym_nom"])))
    max_qy = float(np.max(np.maximum(b_data["yy_nom"] - b_data["yy_qlo"], b_data["yy_qhi"] - b_data["yy_nom"])))
    max_sm = float(np.max(np.abs(b_data["ym_srgb"] - b_data["ym_nom"])))
    max_sy = float(np.max(np.abs(b_data["yy_srgb"] - b_data["yy_nom"])))
    print(f"B 8-bit RGB rounding + 1-row omitted fringe max shift: magenta={max_qm:.5f} px, yellow-green={max_qy:.5f} px")
    print(f"B sRGB gamma=2.2 vs linear RGB max shift: magenta={max_sm:.5f} px, yellow-green={max_sy:.5f} px")
    wb_nom = m_bx * b_data["xs"] + c_bx
    haze_poly = np.column_stack([wb_nom, m_by * b_data["ym_nom"] + c_by])
    thin_poly = np.column_stack([wb_nom, m_by * b_data["yy_nom"] + c_by])
    print("Sample extracted coordinates at band landmarks:")
    for w_mark in (3.7, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4):
        xp_m = (w_mark - c_bx) / m_bx
        ev_m = float(np.interp(w_mark, e_poly[:, 0], e_poly[:, 1]))
        hv_m = float(np.interp(w_mark, haze_poly[:, 0], haze_poly[:, 1]))
        tv_m = float(np.interp(w_mark, thin_poly[:, 0], thin_poly[:, 1]))
        print(f"  wl={w_mark:.2f} um (B x={xp_m:.2f} px): E_raw={ev_m:.4f} ppm, B_haze_raw={hv_m:.4f} ppm, B_thin_raw={tv_m:.4f} ppm")
    ec_mean = band_mean_polyline(e_poly, BAND_C[0], BAND_C[1])
    ei_mean = band_mean_polyline(e_poly, BAND_I[0], BAND_I[1])
    hc_mean = band_mean_polyline(haze_poly, BAND_C[0], BAND_C[1])
    hi_mean = band_mean_polyline(haze_poly, BAND_I[0], BAND_I[1])
    tc_mean = band_mean_polyline(thin_poly, BAND_C[0], BAND_C[1])
    ti_mean = band_mean_polyline(thin_poly, BAND_I[0], BAND_I[1])
    de_nom = np.column_stack([e_poly[:, 0], e_poly[:, 1] - ec_mean + ANCHOR_E])
    db_haze = np.column_stack([wb_nom, haze_poly[:, 1] - hc_mean + ANCHOR_B])
    db_thin = np.column_stack([wb_nom, thin_poly[:, 1] - tc_mean + ANCHOR_B])
    db_flat = np.array([[3.0, ANCHOR_B], [5.0, ANCHOR_B]])
    a_flat = band_mean_ratio(de_nom, db_flat, BAND_I[0], BAND_I[1]) - band_mean_ratio(de_nom, db_flat, BAND_C[0], BAND_C[1])
    a_haze = band_mean_ratio(de_nom, db_haze, BAND_I[0], BAND_I[1]) - band_mean_ratio(de_nom, db_haze, BAND_C[0], BAND_C[1])
    a_thin = band_mean_ratio(de_nom, db_thin, BAND_I[0], BAND_I[1]) - band_mean_ratio(de_nom, db_thin, BAND_C[0], BAND_C[1])
    cost_haze = (a_flat / a_haze) ** 2
    cost_thin = (a_flat / a_thin) ** 2
    print("=== [3] PRIMARY LOCKED TWO-BAND TEST (NOMINAL) ===")
    print(f"Band means (C=[3.7,4.1], I=[4.2,4.4]): E=({ec_mean:.6f}, {ei_mean:.6f}, diff={ei_mean - ec_mean:.6f} ppm)")
    print(f"Band means: B_haze=({hc_mean:.6f}, {hi_mean:.6f}, diff={hi_mean - hc_mean:.6f} ppm)")
    print(f"Band means: B_thin=({tc_mean:.6f}, {ti_mean:.6f}, diff={ti_mean - tc_mean:.6f} ppm)")
    print(f"A_flat = {a_flat:.6f} ppm (cost = 1.000000)")
    print(f"A_haze = {a_haze:.6f} ppm (cost = {cost_haze:.6f})")
    print(f"A_thin = {a_thin:.6f} ppm (cost = {cost_thin:.6f})")
    wl_min_lock = m_bx * (b_data["xs"] - 0.5) + c_bx
    wl_max_lock = m_bx * (b_data["xs"] + 0.5) + c_bx
    du_lock = abs(m_by) * 0.5
    lock_haze = compute_guaranteed_bounds(e_poly, wl_min_lock, wl_max_lock, haze_poly[:, 1] - du_lock, haze_poly[:, 1] + du_lock, 0.5, q_part=64)
    lock_thin = compute_guaranteed_bounds(e_poly, wl_min_lock, wl_max_lock, thin_poly[:, 1] - du_lock, thin_poly[:, 1] + du_lock, 0.5, q_part=64)
    wit_haze = constructive_witness_bounds(e_poly, b_data["xs"], b_data["ym_nom"], m_bx, c_bx, m_by, c_by, 0.5, 0.5, 0.5)
    wit_thin = constructive_witness_bounds(e_poly, b_data["xs"], b_data["yy_nom"], m_bx, c_bx, m_by, c_by, 0.5, 0.5, 0.5)
    e_local_mask = (e_poly[:-1, 0] >= 3.65) & (e_poly[1:, 0] <= 4.45)
    e_max_slope = float(np.max(np.abs(np.diff(e_poly[:, 1])[e_local_mask] / np.diff(e_poly[:, 0])[e_local_mask])))
    de_exp = 0.5 + float(e_ycal[2]) + float(e_xcal[3]) * e_max_slope
    uh_exp_box = y_interval_to_u_interval(b_data["ym_qlo"] - 0.5, b_data["ym_qhi"] + 0.5, m_by_lo, m_by_hi)
    ut_exp_box = y_interval_to_u_interval(b_data["yy_qlo"] - 0.5, b_data["yy_qhi"] + 0.5, m_by_lo, m_by_hi)
    t2a_haze, t2a_thin, n_cells = compute_px_polytope_expanded_bounds(e_poly, b_data["xs"], uh_exp_box, ut_exp_box, de_exp, na=16, nb=16)
    wl_min_dx1 = m_bx * (b_data["xs"] - 1.0) + c_bx
    wl_max_dx1 = m_bx * (b_data["xs"] + 1.0) + c_bx
    t2b_haze = compute_guaranteed_bounds(e_poly, wl_min_dx1, wl_max_dx1, uh_exp_box[0], uh_exp_box[1], de_exp, q_part=32)["cost_bounds"]
    t2b_thin = compute_guaranteed_bounds(e_poly, wl_min_dx1, wl_max_dx1, ut_exp_box[0], ut_exp_box[1], de_exp, q_part=32)["cost_bounds"]
    uh_srgb_box = y_interval_to_u_interval(
        np.minimum(b_data["ym_qlo"], b_data["ym_srgb"]) - 0.5,
        np.maximum(b_data["ym_qhi"], b_data["ym_srgb"]) + 0.5,
        m_by_lo,
        m_by_hi,
    )
    ut_srgb_box = y_interval_to_u_interval(
        np.minimum(b_data["yy_qlo"], b_data["yy_srgb"]) - 0.5,
        np.maximum(b_data["yy_qhi"], b_data["yy_srgb"]) + 0.5,
        m_by_lo,
        m_by_hi,
    )
    t3a_haze, t3a_thin, _ = compute_px_polytope_expanded_bounds(e_poly, b_data["xs"], uh_srgb_box, ut_srgb_box, de_exp, na=12, nb=12)
    lo_dy, hi_dy = 0.5, 1.5
    for _ in range(28):
        mid_dy = 0.5 * (lo_dy + hi_dy)
        du_m = abs(m_by) * mid_dy
        cb_m = compute_guaranteed_bounds(e_poly, wl_min_lock, wl_max_lock, haze_poly[:, 1] - du_m, haze_poly[:, 1] + du_m, 0.5, q_part=24)["cost_bounds"][0]
        if cb_m >= 2.0:
            lo_dy = mid_dy
        else:
            hi_dy = mid_dy
    print("=== [4] GUARANTEED DETERMINISTIC ENVELOPES & SENSITIVITY SCANS ===")
    print("Tier 1 Locked Primary Guaranteed Outer Envelope (dx_b=+-0.5px, dy_b=+-0.5px, dy_e=+-0.5ppm):")
    print(f"  A_flat in [{lock_haze['a_flat_bounds'][0]:.6f}, {lock_haze['a_flat_bounds'][1]:.6f}] ppm")
    print(f"  Haze high: A_haze in [{lock_haze['a_b_bounds'][0]:.6f}, {lock_haze['a_b_bounds'][1]:.6f}] ppm | Cost Outer=[{lock_haze['cost_bounds'][0]:.6f}, {lock_haze['cost_bounds'][1]:.6f}] | Feasible Witness=[{wit_haze[0]:.6f}, {wit_haze[1]:.6f}]")
    print(f"  Thin N2  : A_thin in [{lock_thin['a_b_bounds'][0]:.6f}, {lock_thin['a_b_bounds'][1]:.6f}] ppm | Cost Outer=[{lock_thin['cost_bounds'][0]:.6f}, {lock_thin['cost_bounds'][1]:.6f}] | Feasible Witness=[{wit_thin[0]:.6f}, {wit_thin[1]:.6f}]")
    print(f"Tier 2A Expanded Guaranteed Deterministic Outer Envelope (Tier 1 + 8-bit RGB & omitted fringe + B P_x*P_y grid-snap [{n_cells} cells] + E tick/SVG bounds, de={de_exp:.6f} ppm):")
    print(f"  Haze high Cost Outer=[{t2a_haze[0]:.6f}, {t2a_haze[1]:.6f}] | Thin N2 Cost Outer=[{t2a_thin[0]:.6f}, {t2a_thin[1]:.6f}]")
    print("Tier 2B Conservative Uncoupled Per-Vertex dx_b=+-1.0px under Admissible Domain F_b + y-grid + 8-bit color + E-tick:")
    print(f"  Haze high Cost Outer=[{t2b_haze[0]:.6f}, {t2b_haze[1]:.6f}] | Thin N2 Cost Outer=[{t2b_thin[0]:.6f}, {t2b_thin[1]:.6f}]")
    print("Tier 3a Sensitivity Scan (Tier 2A + sRGB gamma=2.2 vs linear RGB anti-aliasing difference):")
    print(f"  Haze high Cost Scan=[{t3a_haze[0]:.6f}, {t3a_haze[1]:.6f}] | Thin N2 Cost Scan=[{t3a_thin[0]:.6f}, {t3a_thin[1]:.6f}]")
    print(f"Tier 3b Breakdown Margin (critical dy_b at dx_b=+-0.5px, dy_e=+-0.5ppm where Cost_haze lower bound hits 2.0): dy_b_crit = {lo_dy:.5f} px ({abs(m_by)*lo_dy:.4f} ppm)")
    passed_primary = (
        a_flat > 0.0
        and lock_haze["a_b_bounds"][0] > 0.0
        and lock_thin["a_b_bounds"][0] > 0.0
        and lock_haze["cost_bounds"][0] >= 2.0
        and lock_thin["cost_bounds"][1] < 2.0
        and t2a_haze[0] >= 2.0
        and t2a_thin[1] < 2.0
    )
    verdict = "PASS" if passed_primary else "UNDECIDED"
    print(f"PRIMARY LOCKED DECISION VERDICT: {verdict}")
    print("=== [5] INDEPENDENT ADDITIONAL CHECKS & FALSIFIABLE THRESHOLDS ===")
    ah_band = ANCHOR_B * (ANCHOR_E + a_flat) / (ANCHOR_B + (hi_mean - hc_mean)) - ANCHOR_E
    at_band = ANCHOR_B * (ANCHOR_E + a_flat) / (ANCHOR_B + (ti_mean - tc_mean)) - ANCHOR_E
    print(f"Check 5.1 Band-average-then-divide: A_haze={ah_band:.6f} (cost={(a_flat / ah_band) ** 2:.6f}), A_thin={at_band:.6f} (cost={(a_flat / at_band) ** 2:.6f})")
    anc_h_costs, anc_t_costs = [], []
    for e0_a in np.linspace(4500.0, 5200.0, 15):
        for b0_a in np.linspace(6900.0, 7300.0, 9):
            de_a = np.column_stack([e_poly[:, 0], e_poly[:, 1] - ec_mean + float(e0_a)])
            dh_a = np.column_stack([wb_nom, haze_poly[:, 1] - hc_mean + float(b0_a)])
            dt_a = np.column_stack([wb_nom, thin_poly[:, 1] - tc_mean + float(b0_a)])
            ah_a = band_mean_ratio(de_a, dh_a, BAND_I[0], BAND_I[1], scale=float(b0_a)) - band_mean_ratio(de_a, dh_a, BAND_C[0], BAND_C[1], scale=float(b0_a))
            at_a = band_mean_ratio(de_a, dt_a, BAND_I[0], BAND_I[1], scale=float(b0_a)) - band_mean_ratio(de_a, dt_a, BAND_C[0], BAND_C[1], scale=float(b0_a))
            anc_h_costs.append((a_flat / ah_a) ** 2)
            anc_t_costs.append((a_flat / at_a) ** 2)
    print(f"Check 5.2 Continuum anchor scan (e0 in [4500,5200], b0 in [6900,7300] ppm): Haze cost range=[{min(anc_h_costs):.5f}, {max(anc_h_costs):.5f}], Thin cost range=[{min(anc_t_costs):.5f}, {max(anc_t_costs):.5f}]")
    for dw in (0.01, 0.02, 0.05, 0.10):
        nc_b, ni_b = int(round(0.4 / dw)), int(round(0.2 / dw))
        ec_ed, ei_ed = np.linspace(3.7, 4.1, nc_b + 1), np.linspace(4.2, 4.4, ni_b + 1)
        de_bc = np.array([band_mean_polyline(de_nom, ec_ed[j], ec_ed[j + 1]) for j in range(nc_b)])
        de_bi = np.array([band_mean_polyline(de_nom, ei_ed[j], ei_ed[j + 1]) for j in range(ni_b)])
        dh_bc = np.array([band_mean_polyline(db_haze, ec_ed[j], ec_ed[j + 1]) for j in range(nc_b)])
        dh_bi = np.array([band_mean_polyline(db_haze, ei_ed[j], ei_ed[j + 1]) for j in range(ni_b)])
        dt_bc = np.array([band_mean_polyline(db_thin, ec_ed[j], ec_ed[j + 1]) for j in range(nc_b)])
        dt_bi = np.array([band_mean_polyline(db_thin, ei_ed[j], ei_ed[j + 1]) for j in range(ni_b)])
        af_bn = float(np.mean(de_bi) - np.mean(de_bc))
        ah_bn = float(np.mean(ANCHOR_B * de_bi / dh_bi) - np.mean(ANCHOR_B * de_bc / dh_bc))
        at_bn = float(np.mean(ANCHOR_B * de_bi / dt_bi) - np.mean(ANCHOR_B * de_bc / dt_bc))
        print(f"Check 5.3 Coarse binning dw={dw:.2f} um (R~{4.3 / dw:.0f}): Haze cost={(af_bn / ah_bn) ** 2:.5f}, Thin cost={(af_bn / at_bn) ** 2:.5f}")
    g_i = np.linspace(BAND_I[0], BAND_I[1], 2001)
    g_c = np.linspace(BAND_C[0], BAND_C[1], 2001)
    for k_be, lbl in ((1.0, "sigma_b=sigma_e"), (57.21 / 36.06, "duration-scaled sigma_b^2/sigma_e^2=1.5865")):
        def v_band(dep, dbp, grd, w_len):
            ev_g, bv_g = np.interp(grd, dep[:, 0], dep[:, 1]), np.interp(grd, dbp[:, 0], dbp[:, 1])
            ig = ((ANCHOR_B / bv_g) ** 2) * (1.0 + k_be * ((ev_g / bv_g) ** 2))
            return float(np.trapezoid(ig, grd) / (w_len * w_len))
        vf = v_band(de_nom, db_flat, g_i, 0.2) + v_band(de_nom, db_flat, g_c, 0.4)
        vh = v_band(de_nom, db_haze, g_i, 0.2) + v_band(de_nom, db_haze, g_c, 0.4)
        vt = v_band(de_nom, db_thin, g_i, 0.2) + v_band(de_nom, db_thin, g_c, 0.4)
        ve_only = (1.0 / 0.2) + (1.0 / 0.4)
        print(f"Check 5.4 Noise propagation ({lbl}): Var(A_flat)/Var(e_only)={vf / ve_only:.5f}, Cost_haze_NP={cost_haze * (vh / vf):.5f}, Cost_thin_NP={cost_thin * (vt / vf):.5f}")
    ddb_tophat = ANCHOR_B * (1.0 - 1.0 / math.sqrt(2.0)) * a_flat / (ANCHOR_E + a_flat / math.sqrt(2.0))
    s_lo, s_hi = 0.1, 2.0
    for _ in range(45):
        s_mid = 0.5 * (s_lo + s_hi)
        db_s = np.column_stack([wb_nom, ANCHOR_B + s_mid * (haze_poly[:, 1] - hc_mean)])
        ab_s = band_mean_ratio(de_nom, db_s, BAND_I[0], BAND_I[1]) - band_mean_ratio(de_nom, db_s, BAND_C[0], BAND_C[1])
        if ((a_flat / ab_s) ** 2) >= 2.0:
            s_hi = s_mid
        else:
            s_lo = s_mid
    ddb_haze_crit = 0.5 * (s_lo + s_hi) * (hi_mean - hc_mean)
    mask_ib = (db_haze[:, 0] >= BAND_I[0]) & (db_haze[:, 0] <= BAND_I[1])
    peak_ib = float(np.max(db_haze[mask_ib, 1]) - ANCHOR_B)
    et_i = np.column_stack([de_nom[:, 0], de_nom[:, 1] - (ANCHOR_E + a_flat)])
    et_c = np.column_stack([de_nom[:, 0], de_nom[:, 1] - ANCHOR_E])
    sig_ei = math.sqrt(band_mean_product(et_i, et_i, BAND_I[0], BAND_I[1]))
    sig_ec = math.sqrt(band_mean_product(et_c, et_c, BAND_C[0], BAND_C[1]))
    w_r = (0.5 * (BAND_I[0] + BAND_I[1]) - 0.5 * (BAND_C[0] + BAND_C[1])) / (0.5 * (BAND_CR[0] + BAND_CR[1]) - 0.5 * (BAND_C[0] + BAND_C[1]))
    hcr_mean = band_mean_polyline(haze_poly, BAND_CR[0], BAND_CR[1])
    tcr_mean = band_mean_polyline(thin_poly, BAND_CR[0], BAND_CR[1])
    gamma_haze = hi_mean - ((1.0 - w_r) * hc_mean + w_r * hcr_mean)
    gamma_thin = ti_mean - ((1.0 - w_r) * tc_mean + w_r * tcr_mean)
    print(f"Falsifiable b threshold: top-hat dDb_crit={ddb_tophat:.5f} ppm | Haze-shape dDb_crit={ddb_haze_crit:.5f} ppm | Haze actual mean={hi_mean - hc_mean:.5f} ppm vs peak={peak_ib:.5f} ppm (peak/mean={peak_ib / (hi_mean - hc_mean):.4f})")
    print(f"Target e shape constants for Cauchy-Schwarz bound: sigma_e_I={sig_ei:.5f} ppm, sigma_e_C={sig_ec:.5f} ppm, De_I_max={float(np.max(de_nom[(de_nom[:,0]>=4.2)&(de_nom[:,0]<=4.4),1])):.5f} ppm, De_C_max={float(np.max(de_nom[(de_nom[:,0]>=3.7)&(de_nom[:,0]<=4.1),1])):.5f} ppm")
    print(f"Pre-fixed 3-band slope-free diagnostic Gamma_b (w_R=4/7, C_R=[4.5,4.7] um): Haze={gamma_haze:.5f} ppm, Thin N2={gamma_thin:.5f} ppm")
    sc = independent_self_check(lines, e_poly, b_data, m_bx, c_bx, m_by, c_by, a_flat, a_haze, a_thin, lock_haze, lock_thin)
    print("=== [6] INDEPENDENT SELF-CHECK ===")
    print(f"Independent raw pixel re-parser max diff: {sc['max_reparse_diff_px']:.3e} px")
    print(f"Independent 200k midpoint Riemann quadrature max diff: {sc['quad_max_err_ppm']:.3e} ppm")
    print(f"Envelope continuity max breakpoint jump: {max(lock_haze['max_jump'], lock_thin['max_jump']):.3e} ppm")
    print(f"Monte Carlo 2000-trial coverage violations: envelope={sc['mc_env_violations']}, cost_outer_bounds={sc['mc_cost_violations']}")
#
if __name__ == "__main__":
    main()
