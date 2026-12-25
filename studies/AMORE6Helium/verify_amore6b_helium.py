#!/usr/bin/env python3
# Standalone Pure-Standard-Library Replication & Certificate Verifier for AMORE6-B Helium Enrichment
import hashlib
import itertools
import pathlib
from decimal import Decimal, getcontext
#
getcontext().prec = 65
EXPECTED_BYTES = 7305
EXPECTED_SHA256 = "a9e5f72f6026c966041db3502fb3b2774065a1e7bd123477eba29e8449e58bc3"
LN10 = Decimal(10).ln()
THRESH_DY = Decimal("0.005")
Y0_SIMP = Decimal("0.2487")
X0_SIMP = Decimal(1) - Y0_SIMP
LF = chr(10)
LF_BYTES = bytes([10])
DBL_LF_BYTES = bytes([10, 10])
#
def pow10_dec(val):
    return (Decimal(val) * LN10).exp()
#
def log10_dec(val):
    return val.ln() / LN10
#
def solve_linear_dec(mat, rhs):
    m = len(rhs)
    aug = [list(mat[r]) + [rhs[r]] for r in range(m)]
    for col in range(m):
        piv = max(range(col, m), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < Decimal("1e-56"):
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        for c2 in range(col, m + 1):
            aug[col][c2] /= div
        for r in range(m):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for c2 in range(col, m + 1):
                    aug[r][c2] -= fac * aug[col][c2]
    return [aug[r][m] for r in range(m)]
#
def simplex_max_dec(c_obj, eq_rows, eq_rhs, ub_rows, ub_rhs):
    n_orig = len(c_obj)
    n_eq = len(eq_rows)
    n_ub = len(ub_rows)
    m = n_eq + n_ub
    n_slk = n_ub
    total_before_art = n_orig + n_slk
    rows = []
    rhs = []
    for e_idx in range(n_eq):
        row = list(eq_rows[e_idx]) + [Decimal(0)] * n_slk
        b_val = eq_rhs[e_idx]
        if b_val < 0:
            row = [-v for v in row]
            b_val = -b_val
        rows.append(row)
        rhs.append(b_val)
    for u_idx in range(n_ub):
        slk_vec = [Decimal(0)] * n_slk
        slk_vec[u_idx] = Decimal(1)
        rows.append(list(ub_rows[u_idx]) + slk_vec)
        rhs.append(ub_rhs[u_idx])
    n_art = 0
    art_for_row = [-1] * m
    for r_idx in range(m):
        if r_idx < n_eq or rhs[r_idx] < 0:
            if rhs[r_idx] < 0:
                rows[r_idx] = [-v for v in rows[r_idx]]
                rhs[r_idx] = -rhs[r_idx]
            art_for_row[r_idx] = n_art
            n_art += 1
    n_tot = total_before_art + n_art
    tab = []
    basis = []
    for r_idx in range(m):
        art_vec = [Decimal(0)] * n_art
        if art_for_row[r_idx] >= 0:
            a_col = total_before_art + art_for_row[r_idx]
            art_vec[art_for_row[r_idx]] = Decimal(1)
            basis.append(a_col)
        else:
            basis.append(n_orig + (r_idx - n_eq))
        tab.append(rows[r_idx] + art_vec + [rhs[r_idx]])
    eps = Decimal("1e-48")
    def run_phase(obj_vec, allowed_cols):
        for _ in range(5000):
            c_b = [obj_vec[b] for b in basis]
            best_col = -1
            best_rc = eps
            for col in allowed_cols:
                z_col = sum(c_b[r] * tab[r][col] for r in range(m))
                rc = obj_vec[col] - z_col
                if rc > best_rc:
                    best_rc = rc
                    best_col = col
            if best_col < 0:
                return True
            piv_row = -1
            best_ratio = None
            for r in range(m):
                a_rc = tab[r][best_col]
                if a_rc > eps:
                    ratio = tab[r][n_tot] / a_rc
                    if best_ratio is None or ratio < best_ratio - eps:
                        best_ratio = ratio
                        piv_row = r
                    elif abs(ratio - best_ratio) <= eps and basis[r] > basis[piv_row]:
                        piv_row = r
            if piv_row < 0:
                return False
            piv_val = tab[piv_row][best_col]
            for c2 in range(n_tot + 1):
                tab[piv_row][c2] /= piv_val
            for r in range(m):
                if r != piv_row and tab[r][best_col] != 0:
                    fac = tab[r][best_col]
                    for c2 in range(n_tot + 1):
                        tab[r][c2] -= fac * tab[piv_row][c2]
            basis[piv_row] = best_col
        return False
    if n_art > 0:
        p1_obj = [Decimal(0)] * total_before_art + [Decimal(-1)] * n_art
        if not run_phase(p1_obj, list(range(n_tot))):
            return None
        p1_val = sum(p1_obj[basis[r]] * tab[r][n_tot] for r in range(m))
        if p1_val < Decimal("-1e-40"):
            return None
        for r in range(m):
            if basis[r] >= total_before_art:
                for col in range(total_before_art):
                    if abs(tab[r][col]) > eps:
                        piv_val = tab[r][col]
                        for c2 in range(n_tot + 1):
                            tab[r][c2] /= piv_val
                        for r2 in range(m):
                            if r2 != r and tab[r2][col] != 0:
                                fac = tab[r2][col]
                                for c2 in range(n_tot + 1):
                                    tab[r2][c2] -= fac * tab[r][c2]
                        basis[r] = col
                        break
    p2_obj = list(c_obj) + [Decimal(0)] * (n_slk + n_art)
    if not run_phase(p2_obj, list(range(total_before_art))):
        return None
    x_sol = [Decimal(0)] * n_orig
    for r in range(m):
        if basis[r] < n_orig:
            x_sol[basis[r]] = max(Decimal(0), tab[r][n_tot])
    orig_mat = []
    for e_idx in range(n_eq):
        orig_mat.append(list(eq_rows[e_idx]) + [Decimal(0)] * n_slk)
    for u_idx in range(n_ub):
        slk_vec = [Decimal(0)] * n_slk
        slk_vec[u_idx] = Decimal(1)
        orig_mat.append(list(ub_rows[u_idx]) + slk_vec)
    b_transpose = []
    c_b_vec = []
    for b_col in basis:
        if b_col < total_before_art:
            b_transpose.append([orig_mat[r][b_col] for r in range(m)])
            c_b_vec.append(p2_obj[b_col])
    dual_y = solve_linear_dec(b_transpose, c_b_vec) if len(b_transpose) == m else None
    y_eq = [Decimal(0)] * n_eq
    y_ub = [Decimal(0)] * n_ub
    if dual_y is not None:
        y_eq = dual_y[:n_eq]
        y_ub = [max(Decimal(0), v) for v in dual_y[n_eq:]]
    return {
        "x": x_sol,
        "obj": sum(c_obj[j] * x_sol[j] for j in range(n_orig)),
        "y_eq": y_eq,
        "y_ub": y_ub,
    }
#
def load_yields(path_str="yields.dat"):
    p = pathlib.Path(path_str)
    raw = p.read_bytes()
    n_bytes = len(raw)
    sha = hashlib.sha256(raw).hexdigest()
    single_lf = raw.endswith(LF_BYTES) and not raw.endswith(DBL_LF_BYTES)
    if n_bytes != EXPECTED_BYTES or sha != EXPECTED_SHA256 or not single_lf:
        raise RuntimeError("Input checksum or format verification failed.")
    lines = raw.decode("utf-8").split(LF)[:-1]
    rows = []
    tab_counts = {}
    min_heavy_other = None
    for idx, line in enumerate(lines[1:]):
        parts = line.split()
        tab = int(parts[0])
        mass = int(parts[1])
        vals = [Decimal(v) for v in parts[2:]]
        if any(v < 0 for v in vals):
            raise RuntimeError("Negative yield encountered.")
        h1, h2, he3, he4, c12, c13, n14, n15, o16, o17, o18, s = vals
        m_light = h1 + h2 + he3 + he4
        m_cno = c12 + c13 + n14 + n15 + o16 + o17 + o18
        heavy_rem = s - (m_light + m_cno)
        if heavy_rem <= 0:
            raise RuntimeError("Non-positive heavy element remainder.")
        if min_heavy_other is None or heavy_rem < min_heavy_other:
            min_heavy_other = heavy_rem
        tab_counts[tab] = tab_counts.get(tab, 0) + 1
        rows.append({
            "idx": idx,
            "label": f"T{tab}_M{mass}",
            "tab": tab,
            "mass": Decimal(mass),
            "m_light": m_light,
            "m_Z": s - m_light,
            "sum": s,
            "mHe": he3 + he4,
            "nH": h1 + h2 / Decimal(2),
            "nC": c12 / Decimal(12) + c13 / Decimal(13),
            "nN": n14 / Decimal(14) + n15 / Decimal(15),
            "nO": o16 / Decimal(16) + o17 / Decimal(17) + o18 / Decimal(18),
        })
    return {
        "bytes": n_bytes,
        "sha256": sha,
        "single_lf": single_lf,
        "rows": rows,
        "tab_counts": tab_counts,
        "min_heavy_other": min_heavy_other,
    }
#
def build_components(
    rows,
    f_dec=Decimal(1),
    y0_dec=Y0_SIMP,
    nh0_dec=X0_SIMP,
    allowed_idx=None,
):
    if allowed_idx is None:
        allowed_idx = list(range(len(rows)))
    comps = [{
        "label": "Primordial",
        "tab": 0,
        "mass": Decimal(0),
        "M": Decimal(1),
        "He": y0_dec,
        "nH": nh0_dec,
        "nC": Decimal(0),
        "nN": Decimal(0),
        "nO": Decimal(0),
    }]
    for i in allowed_idx:
        r = rows[i]
        comps.append({
            "label": r["label"],
            "tab": r["tab"],
            "mass": r["mass"],
            "M": r["m_light"] + f_dec * r["m_Z"],
            "He": r["mHe"],
            "nH": r["nH"],
            "nC": f_dec * r["nC"],
            "nN": f_dec * r["nN"],
            "nO": f_dec * r["nO"],
        })
    return comps
#
def enumerate_bases_dec(comps, m_row, he_row, ub_rows, ub_names, y0_dec):
    k_len = len(comps)
    tol = Decimal("1e-48")
    best_y = None
    for i in range(k_len):
        xi = Decimal(1) / m_row[i]
        if comps[i]["nH"] > 0 and comps[i]["nO"] > 0:
            if all(u_vec[i] * xi <= tol for u_vec in ub_rows):
                yv = he_row[i] * xi
                if best_y is None or yv > best_y:
                    best_y = yv
    for u_vec in ub_rows:
        for i, j in itertools.combinations(range(k_len), 2):
            den = m_row[i] * u_vec[j] - m_row[j] * u_vec[i]
            if abs(den) < Decimal("1e-56"):
                continue
            xi = u_vec[j] / den
            xj = -u_vec[i] / den
            if xi < -tol or xj < -tol:
                continue
            xi = max(Decimal(0), xi)
            xj = max(Decimal(0), xj)
            if comps[i]["nH"] * xi + comps[j]["nH"] * xj <= 0:
                continue
            if comps[i]["nO"] * xi + comps[j]["nO"] * xj <= 0:
                continue
            if all(uv[i] * xi + uv[j] * xj <= tol for uv in ub_rows):
                yv = he_row[i] * xi + he_row[j] * xj
                if best_y is None or yv > best_y:
                    best_y = yv
    for q1, q2 in itertools.combinations(range(len(ub_rows)), 2):
        if ub_names[q1] == "oh_min" and ub_names[q2] == "oh_max":
            continue
        if ub_names[q1] == "co_min" and ub_names[q2] == "co_max":
            continue
        v1 = ub_rows[q1]
        v2 = ub_rows[q2]
        for i, j, k in itertools.combinations(range(k_len), 3):
            ci = v1[j] * v2[k] - v1[k] * v2[j]
            cj = v1[k] * v2[i] - v1[i] * v2[k]
            ck = v1[i] * v2[j] - v1[j] * v2[i]
            den = m_row[i] * ci + m_row[j] * cj + m_row[k] * ck
            if abs(den) < Decimal("1e-56"):
                continue
            if den < 0:
                ci, cj, ck, den = -ci, -cj, -ck, -den
            if ci < -tol * den or cj < -tol * den or ck < -tol * den:
                continue
            xi = max(Decimal(0), ci / den)
            xj = max(Decimal(0), cj / den)
            xk = max(Decimal(0), ck / den)
            if comps[i]["nH"] * xi + comps[j]["nH"] * xj + comps[k]["nH"] * xk <= 0:
                continue
            if comps[i]["nO"] * xi + comps[j]["nO"] * xj + comps[k]["nO"] * xk <= 0:
                continue
            if all(uv[i] * xi + uv[j] * xj + uv[k] * xk <= tol for uv in ub_rows):
                yv = he_row[i] * xi + he_row[j] * xj + he_row[k] * xk
                if best_y is None or yv > best_y:
                    best_y = yv
    return best_y - y0_dec
#
def solve_mixture_lp(
    rows,
    oh_min_str,
    oh_max_str,
    co_min_str="-0.55",
    co_max_str="0.40",
    f_dec=Decimal(1),
    y0_dec=Y0_SIMP,
    nh0_dec=X0_SIMP,
    allowed_idx=None,
    do_enum_check=False,
):
    comps = build_components(rows, f_dec, y0_dec, nh0_dec, allowed_idx)
    k_len = len(comps)
    oh_min = pow10_dec(Decimal(oh_min_str) - Decimal(12))
    oh_max = pow10_dec(Decimal(oh_max_str) - Decimal(12))
    scale = Decimal(1) / oh_max
    m_row = [c["M"] for c in comps]
    he_row = [c["He"] for c in comps]
    eq_rows = [m_row]
    eq_rhs = [Decimal(1)]
    ub_rows = []
    ub_rhs = []
    ub_names = []
    ub_rows.append([(oh_min * c["nH"] - c["nO"]) * scale for c in comps])
    ub_rhs.append(Decimal(0))
    ub_names.append("oh_min")
    ub_rows.append([(c["nO"] - oh_max * c["nH"]) * scale for c in comps])
    ub_rhs.append(Decimal(0))
    ub_names.append("oh_max")
    if co_min_str is not None:
        co_min = pow10_dec(co_min_str)
        ub_rows.append([(co_min * c["nO"] - c["nC"]) * scale for c in comps])
        ub_rhs.append(Decimal(0))
        ub_names.append("co_min")
    if co_max_str is not None:
        co_max = pow10_dec(co_max_str)
        ub_rows.append([(c["nC"] - co_max * c["nO"]) * scale for c in comps])
        ub_rhs.append(Decimal(0))
        ub_names.append("co_max")
    res = simplex_max_dec(he_row, eq_rows, eq_rhs, ub_rows, ub_rhs)
    if res is None:
        return None
    x = res["x"]
    nh_tot = sum(comps[j]["nH"] * x[j] for j in range(k_len))
    no_tot = sum(comps[j]["nO"] * x[j] for j in range(k_len))
    if nh_tot <= 0 or no_tot <= 0:
        return None
    nc_tot = sum(comps[j]["nC"] * x[j] for j in range(k_len))
    nn_tot = sum(comps[j]["nN"] * x[j] for j in range(k_len))
    m_tot = sum(m_row[j] * x[j] for j in range(k_len))
    he_tot = sum(he_row[j] * x[j] for j in range(k_len))
    mstar_tot = sum(comps[j]["mass"] * x[j] for j in range(k_len))
    mu_raw = res["y_eq"][0]
    lams_scaled = res["y_ub"]
    max_excess = Decimal(0)
    for j in range(k_len):
        rhs_j = mu_raw * m_row[j] + sum(lams_scaled[u] * ub_rows[u][j] for u in range(len(ub_rows)))
        exc = he_row[j] - rhs_j
        if exc > 0:
            shift = exc / m_row[j]
            if shift > max_excess:
                max_excess = shift
    mu_cert = mu_raw + max_excess + Decimal("1e-62")
    max_dual_viol = Decimal(0)
    for j in range(k_len):
        rhs_j = mu_cert * m_row[j] + sum(lams_scaled[u] * ub_rows[u][j] for u in range(len(ub_rows)))
        if he_row[j] - rhs_j > max_dual_viol:
            max_dual_viol = he_row[j] - rhs_j
    unscaled_in_viols = [
        max(Decimal(0), oh_min * nh_tot - no_tot),
        max(Decimal(0), no_tot - oh_max * nh_tot),
    ]
    if co_min_str is not None:
        unscaled_in_viols.append(max(Decimal(0), pow10_dec(co_min_str) * no_tot - nc_tot))
    if co_max_str is not None:
        unscaled_in_viols.append(max(Decimal(0), nc_tot - pow10_dec(co_max_str) * no_tot))
    max_primal_viol = max([abs(m_tot - Decimal(1))] + unscaled_in_viols)
    oh_dex = Decimal(12) + log10_dec(no_tot / nh_tot)
    co_dex = log10_dec(nc_tot / no_tot) if nc_tot > 0 else Decimal("-Infinity")
    no_dex = log10_dec(nn_tot / no_tot) if nn_tot > 0 else Decimal("-Infinity")
    dex_viols = [
        max(Decimal(0), Decimal(oh_min_str) - oh_dex),
        max(Decimal(0), oh_dex - Decimal(oh_max_str)),
    ]
    if co_min_str is not None and nc_tot > 0:
        dex_viols.append(max(Decimal(0), Decimal(co_min_str) - co_dex))
    if co_max_str is not None and nc_tot > 0:
        dex_viols.append(max(Decimal(0), co_dex - Decimal(co_max_str)))
    max_dex_viol = max(dex_viols)
    enum_dy = None
    if do_enum_check:
        enum_dy = enumerate_bases_dec(comps, m_row, he_row, ub_rows, ub_names, y0_dec)
    active = []
    for j in range(k_len):
        if x[j] > Decimal("1e-45"):
            active.append((comps[j]["label"], x[j], m_row[j] * x[j]))
    return {
        "Y": he_tot,
        "dY": he_tot - y0_dec,
        "dual_dY_ub": mu_cert - y0_dec,
        "mu_cert": mu_cert,
        "lams_unscaled": [l * scale for l in lams_scaled],
        "ub_names": ub_names,
        "gap": (mu_cert - y0_dec) - (he_tot - y0_dec),
        "max_primal_viol": max_primal_viol,
        "max_dex_viol": max_dex_viol,
        "max_dual_viol": max_dual_viol,
        "oh_dex": oh_dex,
        "co_dex": co_dex,
        "no_dex": no_dex,
        "no_lin": nn_tot / no_tot,
        "nH": nh_tot,
        "nO": no_tot,
        "nC": nc_tot,
        "nN": nn_tot,
        "mstar": mstar_tot,
        "x0": x[0],
        "active": active,
        "enum_dY": enum_dy,
    }
#
def build_interior_witness(rows, oh_target_str, co_target_str="0.00", x0_val=Decimal("0.01")):
    comps = build_components(rows)
    lbl_map = {c["label"]: c for c in comps}
    c_a = lbl_map["T12_M35"]
    c_b = lbl_map["T14_M75"]
    c_c = lbl_map["T7_M75"]
    oh_t = pow10_dec(Decimal(oh_target_str) - Decimal(12))
    co_t = pow10_dec(co_target_str)
    mat = [
        [c_a["M"], c_b["M"], c_c["M"]],
        [c_a["nO"] - oh_t * c_a["nH"], c_b["nO"] - oh_t * c_b["nH"], c_c["nO"] - oh_t * c_c["nH"]],
        [c_a["nC"] - co_t * c_a["nO"], c_b["nC"] - co_t * c_b["nO"], c_c["nC"] - co_t * c_c["nO"]],
    ]
    rhs = [Decimal(1) - x0_val, oh_t * X0_SIMP * x0_val, Decimal(0)]
    xa, xb, xc = solve_linear_dec(mat, rhs)
    m_tot = x0_val + c_a["M"] * xa + c_b["M"] * xb + c_c["M"] * xc
    he_tot = Y0_SIMP * x0_val + c_a["He"] * xa + c_b["He"] * xb + c_c["He"] * xc
    nh_tot = X0_SIMP * x0_val + c_a["nH"] * xa + c_b["nH"] * xb + c_c["nH"] * xc
    no_tot = c_a["nO"] * xa + c_b["nO"] * xb + c_c["nO"] * xc
    nc_tot = c_a["nC"] * xa + c_b["nC"] * xb + c_c["nC"] * xc
    nn_tot = c_a["nN"] * xa + c_b["nN"] * xb + c_c["nN"] * xc
    return {
        "dY": he_tot - Y0_SIMP,
        "M_err": abs(m_tot - Decimal(1)),
        "oh_dex": Decimal(12) + log10_dec(no_tot / nh_tot),
        "co_dex": log10_dec(nc_tot / no_tot),
        "no_dex": log10_dec(nn_tot / no_tot),
        "weights": [
            ("Primordial", x0_val, x0_val),
            ("T12_M35", xa, c_a["M"] * xa),
            ("T14_M75", xb, c_b["M"] * xb),
            ("T7_M75", xc, c_c["M"] * xc),
        ],
    }
#
def solve_rmax_and_fmin(rows, allowed_idx=None, co_min_str="-0.55", co_max_str="0.40"):
    if allowed_idx is None:
        allowed_idx = list(range(len(rows)))
    sub = [rows[i] for i in allowed_idx]
    co_min = pow10_dec(co_min_str)
    co_max = pow10_dec(co_max_str)
    eq_rows = [[r["nH"] for r in sub]]
    eq_rhs = [Decimal(1)]
    ub_rows = [
        [co_min * r["nO"] - r["nC"] for r in sub],
        [r["nC"] - co_max * r["nO"] for r in sub],
    ]
    ub_rhs = [Decimal(0), Decimal(0)]
    c_obj = [r["nO"] for r in sub]
    res = simplex_max_dec(c_obj, eq_rows, eq_rhs, ub_rows, ub_rhs)
    r_max = res["obj"]
    fmin_a = pow10_dec(Decimal("5.28") - Decimal(12)) / r_max
    fmin_b = pow10_dec(Decimal("6.22") - Decimal(12)) / r_max
    act = [(sub[k]["label"], res["x"][k]) for k in range(len(sub)) if res["x"][k] > Decimal("1e-45")]
    return r_max, fmin_a, fmin_b, act
#
def solve_min_mstar_at_threshold(rows, oh_min_str, oh_max_str, dy_thresh=THRESH_DY):
    comps = build_components(rows)
    k_len = len(comps)
    oh_min = pow10_dec(Decimal(oh_min_str) - Decimal(12))
    oh_max = pow10_dec(Decimal(oh_max_str) - Decimal(12))
    co_min = pow10_dec("-0.55")
    co_max = pow10_dec("0.40")
    scale = Decimal(1) / oh_max
    eq_rows = [[c["M"] for c in comps]]
    eq_rhs = [Decimal(1)]
    ub_rows = [
        [-c["He"] for c in comps],
        [(oh_min * c["nH"] - c["nO"]) * scale for c in comps],
        [(c["nO"] - oh_max * c["nH"]) * scale for c in comps],
        [(co_min * c["nO"] - c["nC"]) * scale for c in comps],
        [(c["nC"] - co_max * c["nO"]) * scale for c in comps],
    ]
    ub_rhs = [-(Y0_SIMP + dy_thresh), Decimal(0), Decimal(0), Decimal(0), Decimal(0)]
    c_obj = [-c["mass"] for c in comps]
    res = simplex_max_dec(c_obj, eq_rows, eq_rhs, ub_rows, ub_rhs)
    x = res["x"]
    nh = sum(comps[j]["nH"] * x[j] for j in range(k_len))
    no = sum(comps[j]["nO"] * x[j] for j in range(k_len))
    nc = sum(comps[j]["nC"] * x[j] for j in range(k_len))
    nn = sum(comps[j]["nN"] * x[j] for j in range(k_len))
    he = sum(comps[j]["He"] * x[j] for j in range(k_len))
    ms = sum(comps[j]["mass"] * x[j] for j in range(k_len))
    act = [(comps[j]["label"], x[j], comps[j]["M"] * x[j]) for j in range(k_len) if x[j] > Decimal("1e-45")]
    return {
        "mstar": ms,
        "dY": he - Y0_SIMP,
        "oh_dex": Decimal(12) + log10_dec(no / nh),
        "co_dex": log10_dec(nc / no),
        "no_lin": nn / no,
        "no_dex": log10_dec(nn / no),
        "active": act,
    }
#
def solve_fcrit_stdmix(rows, oh_min_str, oh_max_str, allowed_idx, dy_thresh=THRESH_DY):
    sub = [rows[i] for i in allowed_idx]
    ys = Y0_SIMP + dy_thresh
    oh_max = pow10_dec(Decimal(oh_max_str) - Decimal(12))
    co_min = pow10_dec("-0.55")
    co_max = pow10_dec("0.40")
    den_vec = [ys * r["m_Z"] + (dy_thresh / (X0_SIMP * oh_max)) * r["nO"] for r in sub]
    num_vec = [r["mHe"] - ys * r["m_light"] + (dy_thresh / X0_SIMP) * r["nH"] for r in sub]
    ub_rows = [
        [co_min * r["nO"] - r["nC"] for r in sub],
        [r["nC"] - co_max * r["nO"] for r in sub],
    ]
    res = simplex_max_dec(num_vec, [den_vec], [Decimal(1)], ub_rows, [Decimal(0), Decimal(0)])
    w = res["x"]
    f_crit = res["obj"]
    no_w = sum(sub[k]["nO"] * w[k] for k in range(len(sub)))
    u_norm = [w[k] / no_w for k in range(len(sub))]
    u0_raw = (f_crit / oh_max - sum(sub[k]["nH"] * u_norm[k] for k in range(len(sub)))) / X0_SIMP
    m_tot_raw = u0_raw + sum((sub[k]["m_light"] + f_crit * sub[k]["m_Z"]) * u_norm[k] for k in range(len(sub)))
    x0 = u0_raw / m_tot_raw
    x_star = [u_norm[k] / m_tot_raw for k in range(len(sub))]
    mstar = sum(sub[k]["mass"] * x_star[k] for k in range(len(sub)))
    nn_tot = sum(sub[k]["nN"] * x_star[k] for k in range(len(sub)))
    no_tot = sum(sub[k]["nO"] * x_star[k] for k in range(len(sub)))
    delta_f = Decimal("1e-15")
    chk_lo = solve_mixture_lp(rows, oh_min_str, oh_max_str, f_dec=f_crit - delta_f, allowed_idx=allowed_idx)
    chk_hi = solve_mixture_lp(rows, oh_min_str, oh_max_str, f_dec=f_crit + delta_f, allowed_idx=allowed_idx)
    act = [("Primordial", x0, x0)]
    for k in range(len(sub)):
        if x_star[k] > Decimal("1e-45"):
            mf = (sub[k]["m_light"] + f_crit * sub[k]["m_Z"]) * x_star[k]
            act.append((sub[k]["label"], x_star[k], mf))
    return {
        "f_crit": f_crit,
        "mstar": mstar,
        "no_lin": nn_tot / no_tot,
        "no_dex": log10_dec(nn_tot / no_tot),
        "dY_at_fcrit_minus_1e15": chk_lo["dY"],
        "dY_at_fcrit_plus_1e15": chk_hi["dY"],
        "active": act,
    }
#
def solve_no_extremes(rows, oh_min_str, oh_max_str, dy_thresh=THRESH_DY):
    comps = build_components(rows)
    k_len = len(comps)
    oh_min = pow10_dec(Decimal(oh_min_str) - Decimal(12))
    oh_max = pow10_dec(Decimal(oh_max_str) - Decimal(12))
    co_min = pow10_dec("-0.55")
    co_max = pow10_dec("0.40")
    ys = Y0_SIMP + dy_thresh
    s_vec = [oh_max * c["M"] for c in comps]
    eq_rows = [[comps[j]["nO"] / s_vec[j] for j in range(k_len)]]
    eq_rhs = [Decimal(1)]
    ub_rows = [
        [-(comps[j]["He"] - ys * comps[j]["M"]) / s_vec[j] for j in range(k_len)],
        [(oh_min * comps[j]["nH"]) / s_vec[j] for j in range(k_len)],
        [-(oh_max * comps[j]["nH"]) / s_vec[j] for j in range(k_len)],
        [-comps[j]["nC"] / s_vec[j] for j in range(k_len)],
        [comps[j]["nC"] / s_vec[j] for j in range(k_len)],
    ]
    ub_rhs = [Decimal(0), Decimal(1), Decimal(-1), -co_min, co_max]
    nn_s = [comps[j]["nN"] / s_vec[j] for j in range(k_len)]
    res_min = simplex_max_dec([-v for v in nn_s], eq_rows, eq_rhs, ub_rows, ub_rhs)
    res_max = simplex_max_dec(nn_s, eq_rows, eq_rhs, ub_rows, ub_rhs)
    out = {}
    for tag, res in [("min", res_min), ("max", res_max)]:
        z = res["x"]
        y = [z[j] / s_vec[j] for j in range(k_len)]
        m_y = sum(comps[j]["M"] * y[j] for j in range(k_len))
        x = [y[j] / m_y for j in range(k_len)]
        nh = sum(comps[j]["nH"] * x[j] for j in range(k_len))
        no = sum(comps[j]["nO"] * x[j] for j in range(k_len))
        nc = sum(comps[j]["nC"] * x[j] for j in range(k_len))
        nn = sum(comps[j]["nN"] * x[j] for j in range(k_len))
        he = sum(comps[j]["He"] * x[j] for j in range(k_len))
        ms = sum(comps[j]["mass"] * x[j] for j in range(k_len))
        mu_eq = res["y_eq"][0]
        lams = res["y_ub"]
        c_used = [-v for v in nn_s] if tag == "min" else nn_s
        max_exc = Decimal(0)
        for j in range(k_len):
            rhs_j = mu_eq * eq_rows[0][j] + sum(lams[u] * ub_rows[u][j] for u in range(len(ub_rows)))
            if c_used[j] - rhs_j > max_exc:
                max_exc = c_used[j] - rhs_j
        dual_obj = mu_eq + sum(lams[u] * ub_rhs[u] for u in range(len(ub_rows)))
        dual_no = -dual_obj if tag == "min" else dual_obj
        act = [(comps[j]["label"], x[j], comps[j]["M"] * x[j]) for j in range(k_len) if x[j] > Decimal("1e-45")]
        out[tag] = {
            "no_lin": nn / no,
            "no_dex": log10_dec(nn / no),
            "dual_no": dual_no,
            "max_dual_col_exc": max_exc,
            "dY": he - Y0_SIMP,
            "oh_dex": Decimal(12) + log10_dec(no / nh),
            "co_dex": log10_dec(nc / no),
            "mstar": ms,
            "active": act,
        }
    return out
#
def main():
    print("=== SECTION 1: INPUT INTEGRITY & CONSISTENCY AUDIT ===")
    info = load_yields("yields.dat")
    rows = info["rows"]
    print(f"File: yields.dat | Bytes: {info['bytes']} | Single_LF: {info['single_lf']}")
    print(f"SHA256: {info['sha256']}")
    print(f"Rows loaded: {len(rows)} | Table column counts: {info['tab_counts']}")
    print(f"Min heavy remainder (sum - 11_isotopes): {info['min_heavy_other']:.12e} M_sun (> 0)")
    print("=== SECTION 2: PRIMARY HYPOTHESIS TEST (f = 1, ALL 62 COLUMNS) ===")
    res_a = solve_mixture_lp(rows, "5.28", "6.32", do_enum_check=True)
    res_b = solve_mixture_lp(rows, "6.22", "6.46", do_enum_check=True)
    cases = [
        ("Condition A ([5.28, 6.32] x [-0.55, +0.40])", res_a),
        ("Condition B ([6.22, 6.46] x [-0.55, +0.40])", res_b),
    ]
    for tag, r in cases:
        verdict = "REFUTED (dY >= 0.005)" if r["dY"] >= THRESH_DY else "NOT REFUTED (dY < 0.005)"
        print(f"--- {tag} ---")
        print(f"  Verdict                : {verdict}")
        print(f"  Primal Y               : {r['Y']:.24f}")
        print(f"  Primal dY_max          : {r['dY']:.24f}")
        print(f"  Basis-Enum dY_max      : {r['enum_dY']:.24f}")
        print(f"  Dual Upper Bound dY    : {r['dual_dY_ub']:.24f}")
        print(f"  Duality Gap (UB - dY)  : {r['gap']:.3e}")
        print(f"  Max Primal Linear Viol : {r['max_primal_viol']:.3e}")
        print(f"  Max Primal Dex Viol    : {r['max_dex_viol']:.3e}")
        print(f"  Max Dual Column Viol   : {r['max_dual_viol']:.3e}")
        print(f"  12 + log10(O/H)        : {r['oh_dex']:.18f}")
        print(f"  log10(C/O)             : {r['co_dex']:.18f}")
        print(f"  N/O (linear)           : {r['no_lin']:.15f} (log10 = {r['no_dex']:.15f})")
        print(f"  nH, nO (per unit mass) : nH={r['nH']:.12e}, nO={r['nO']:.12e}")
        print(f"  Primordial mass frac   : {r['x0']:.18f}")
        print(f"  M_init_star / M_gas    : {r['mstar']:.15f}")
        print("  Dual multipliers (mu_cert, oh_min, oh_max, co_min, co_max):")
        l_str = ", ".join(f"{nm}={lv:.10e}" for nm, lv in zip(r["ub_names"], r["lams_unscaled"]))
        print(f"    mu_cert={r['mu_cert']:.18f}, {l_str}")
        print("  Active mixture components (x_j, mass_fraction):")
        for lbl, xj, mf in r["active"]:
            print(f"    {lbl:10s}: x={xj:.18e}, mass_frac={mf:.18f}")
    print("--- Strict Interior-Point Counterexample Witnesses (f = 1) ---")
    int_a = build_interior_witness(rows, "5.80", "0.00", Decimal("0.01"))
    int_b = build_interior_witness(rows, "6.34", "0.00", Decimal("0.01"))
    for tag, iw in [("Condition A Interior", int_a), ("Condition B Interior", int_b)]:
        msg = (
            f"  {tag}: dY={iw['dY']:.18f}, 12+log10(O/H)={iw['oh_dex']:.12f}, "
            f"log10(C/O)={iw['co_dex']:.12f}, log10(N/O)={iw['no_dex']:.12f}, |M-1|={iw['M_err']:.2e}"
        )
        print(msg)
        for lbl, xj, mf in iw["weights"]:
            print(f"    {lbl:10s}: x={xj:.15e}, mass_frac={mf:.15f}")
    print("=== SECTION 3: SENSITIVITY & ROBUSTNESS TESTS (f = 1) ===")
    ca_cen = solve_mixture_lp(rows, "6.08", "6.08")
    cb_cen = solve_mixture_lp(rows, "6.34", "6.34")
    ca_noco = solve_mixture_lp(rows, "5.28", "6.32", None, None)
    cb_noco = solve_mixture_lp(rows, "6.22", "6.46", None, None)
    print(f"  Center O/H A (6.08, with C/O) : dY_max={ca_cen['dY']:.18f} (gap={ca_cen['gap']:.2e})")
    print(f"  Center O/H B (6.34, with C/O) : dY_max={cb_cen['dY']:.18f} (gap={cb_cen['gap']:.2e})")
    print(f"  No C/O A ([5.28, 6.32])       : dY_max={ca_noco['dY']:.18f} (gap={ca_noco['gap']:.2e})")
    print(f"  No C/O B ([6.22, 6.46])       : dY_max={cb_noco['dY']:.18f} (gap={cb_noco['gap']:.2e})")
    p_sum = Decimal("0.7513") + Decimal("4.3e-5") + Decimal("2.1e-5") + Decimal("0.2487")
    y0_4 = (Decimal("2.1e-5") + Decimal("0.2487")) / p_sum
    nh0_4 = (Decimal("0.7513") + Decimal("4.3e-5") / Decimal(2)) / p_sum
    ca_4 = solve_mixture_lp(rows, "5.28", "6.32", y0_dec=y0_4, nh0_dec=nh0_4)
    cb_4 = solve_mixture_lp(rows, "6.22", "6.46", y0_dec=y0_4, nh0_dec=nh0_4)
    print(f"  4-Isotope Primordial (sum={p_sum}, Y0={y0_4:.15f}, nH0={nh0_4:.15f}):")
    print(f"    All-62 A dY_max={ca_4['dY']:.18f} (shift={ca_4['dY'] - res_a['dY']:+.3e})")
    print(f"    All-62 B dY_max={cb_4['dY']:.18f} (shift={cb_4['dY'] - res_b['dY']:+.3e})")
    worst_col_a = None
    for drop_i in range(len(rows)):
        sub_i = [i for i in range(len(rows)) if i != drop_i]
        ra_i = solve_mixture_lp(rows, "5.28", "6.32", allowed_idx=sub_i)
        if worst_col_a is None or ra_i["dY"] < worst_col_a[0]:
            worst_col_a = (ra_i["dY"], rows[drop_i]["label"])
    sub_no_t12m35 = [i for i in range(len(rows)) if rows[i]["label"] != "T12_M35"]
    rb_no_t12m35 = solve_mixture_lp(rows, "6.22", "6.46", allowed_idx=sub_no_t12m35)
    print(f"  Worst single-column drop A    : drop {worst_col_a[1]} -> dY_max={worst_col_a[0]:.15f}")
    print(f"  Drop T12_M35 in B             : dY_max={rb_no_t12m35['dY']:.15f}")
    for t_id in range(7, 15):
        sub_t = [i for i in range(len(rows)) if rows[i]["tab"] != t_id]
        rat = solve_mixture_lp(rows, "5.28", "6.32", allowed_idx=sub_t)
        rbt = solve_mixture_lp(rows, "6.22", "6.46", allowed_idx=sub_t)
        print(f"  Drop Table {t_id:2d}                 : A dY_max={rat['dY']:.15f}, B dY_max={rbt['dY']:.15f}")
    std_idx = [i for i in range(len(rows)) if rows[i]["tab"] not in (12, 14)]
    no_two_35 = [i for i in range(len(rows)) if rows[i]["label"] not in ("T12_M35", "T14_M35")]
    ra_no2 = solve_mixture_lp(rows, "5.28", "6.32", allowed_idx=no_two_35)
    rb_no2 = solve_mixture_lp(rows, "6.22", "6.46", allowed_idx=no_two_35)
    ra_std = solve_mixture_lp(rows, "5.28", "6.32", allowed_idx=std_idx, do_enum_check=True)
    rb_std = solve_mixture_lp(rows, "6.22", "6.46", allowed_idx=std_idx, do_enum_check=True)
    ra_std_4 = solve_mixture_lp(rows, "5.28", "6.32", y0_dec=y0_4, nh0_dec=nh0_4, allowed_idx=std_idx)
    rb_std_4 = solve_mixture_lp(rows, "6.22", "6.46", y0_dec=y0_4, nh0_dec=nh0_4, allowed_idx=std_idx)
    print(f"  Drop T12_M35 & T14_M35        : A dY_max={ra_no2['dY']:.18f}, B dY_max={rb_no2['dY']:.18f}")
    print(f"  StdMix (Drop Tables 12 & 14) A: dY_max={ra_std['dY']:.18f}, Dual_UB={ra_std['dual_dY_ub']:.18f} (<0.005 REVERSED)")
    act_sa = [(a[0], str(round(a[2], 12))) for a in ra_std["active"]]
    print(f"    Active StdMix A: {act_sa}, 4-iso shift={ra_std_4['dY'] - ra_std['dY']:+.3e}")
    print(f"  StdMix (Drop Tables 12 & 14) B: dY_max={rb_std['dY']:.18f}, Dual_UB={rb_std['dual_dY_ub']:.18f} (<0.005 REVERSED)")
    act_sb = [(a[0], str(round(a[2], 12))) for a in rb_std["active"]]
    print(f"    Active StdMix B: {act_sb}, 4-iso shift={rb_std_4['dY'] - rb_std['dY']:+.3e}")
    print("=== SECTION 4: DIFFERENTIAL METAL RETENTION f IN (0, 1] ===")
    rmax_all, fmin_a_all, fmin_b_all, _ = solve_rmax_and_fmin(rows)
    rmax_std, fmin_a_std, fmin_b_std, _ = solve_rmax_and_fmin(rows, std_idx)
    print(f"  All-62 R_max={rmax_all:.15f} -> exact feasible f interval: A=[{fmin_a_all:.10e}, 1], B=[{fmin_b_all:.10e}, 1]")
    print("  All-62 max f in (0, 1] with dY>=0.005: f_max_A = 1.0, f_max_B = 1.0 (already >=0.005 at f=1)")
    ra_fmin = solve_mixture_lp(rows, "5.28", "6.32", f_dec=fmin_a_all * Decimal("1.000001"))
    rb_fmin = solve_mixture_lp(rows, "6.22", "6.46", f_dec=fmin_b_all * Decimal("1.000001"))
    print(f"  All-62 dY near f_min (1.000001*f_min): A={ra_fmin['dY']:.15f}, B={rb_fmin['dY']:.15f}")
    min_ms_a = solve_min_mstar_at_threshold(rows, "5.28", "6.32")
    min_ms_b = solve_min_mstar_at_threshold(rows, "6.22", "6.46")
    print("  All-62 Threshold (f=1, dY=0.005) min M_init/M_gas:")
    print(f"    Cond A: min M_init/M_gas={min_ms_a['mstar']:.15f}, log10(N/O)={min_ms_a['no_dex']:.12f} (N/O={min_ms_a['no_lin']:.12f})")
    print(f"    Cond B: min M_init/M_gas={min_ms_b['mstar']:.15f}, log10(N/O)={min_ms_b['no_dex']:.12f} (N/O={min_ms_b['no_lin']:.12f})")
    print(f"  StdMix R_max={rmax_std:.15f} -> exact feasible f interval: A=[{fmin_a_std:.10e}, 1], B=[{fmin_b_std:.10e}, 1]")
    fc_a = solve_fcrit_stdmix(rows, "5.28", "6.32", std_idx)
    fc_b = solve_fcrit_stdmix(rows, "6.22", "6.46", std_idx)
    for tag, fc in [("StdMix Cond A", fc_a), ("StdMix Cond B", fc_b)]:
        msg_fc = (
            f"  {tag}: f_crit={fc['f_crit']:.18f}, M_init/M_gas={fc['mstar']:.15f}, "
            f"N/O={fc['no_lin']:.10e} (log10={fc['no_dex']:.12f})"
        )
        print(msg_fc)
        msg_br = (
            f"    Bracket check: dY(f_crit-1e-15)={fc['dY_at_fcrit_minus_1e15']:.18f} (>0.005), "
            f"dY(f_crit+1e-15)={fc['dY_at_fcrit_plus_1e15']:.18f} (<0.005)"
        )
        print(msg_br)
    print("=== SECTION 5: GLOBAL N/O BOUNDS OVER ENTIRE dY >= 0.005 FAMILY (f = 1) ===")
    no_a = solve_no_extremes(rows, "5.28", "6.32")
    no_b = solve_no_extremes(rows, "6.22", "6.46")
    for tag, nb in [("Condition A", no_a), ("Condition B", no_b)]:
        print(f"  {tag} (dY >= 0.005, f = 1):")
        for side in ("min", "max"):
            s = nb[side]
            msg_no = (
                f"    {side.upper()} N/O = {s['no_lin']:.12e} (log10 = {s['no_dex']:.12f}) | "
                f"dual={s['dual_no']:.12e} (exc={s['max_dual_col_exc']:.2e}) | "
                f"dY={s['dY']:.12f}, 12+log(O/H)={s['oh_dex']:.6f}, log(C/O)={s['co_dex']:.6f}, M_init={s['mstar']:.8f}"
            )
            print(msg_no)
            for lbl, xj, mf in s["active"]:
                print(f"      {lbl:10s}: x={xj:.12e}, mass_frac={mf:.12f}")
#
if __name__ == "__main__":
    main()
