#!/usr/bin/env python3
import hashlib
import math
import sys
import numpy as np
FROZEN_ASCII = """BASE 278306 2800 2.25954412498283e-06 -0.00029741708230242 -0.000395980444131924 -8.18765400946663e-05 -0.000133694377801259 -1.04933252444701e-05 -1.897632805045e-05 -4.79279326009004e-05 7.94867410015477e-05 0.000123863750303742 7.70476873536244e-05 4393.29354103359 50.765323370379 -36.6324920900147 37.2647071068233 37.9819503319404 155.672014938403 495.286170314598 -36.6887927505787 -88.0206773888766 446.696901297723 1023.97666614968 326.587386733158 235.406809383897 34.8222421584101 -52.1413226207259 -68.5767417280332 -160.432932873049 -328.060681901503 -137.375840555834 902.713638285467 -426.409812605766 11.1457385526948 -150.349696284864 130.472407595638 -23.2070489746674 -116.131026704841 -226.278002404592 1749.30342059355 8.07555637015411 73.508963478438 -539.584829931278 -49.1394391009712 -14.9501494552676 -163.421231595914 7.1522075999018 -0.108277248277916 2.17229415389884 -2.74845860930403 -9.91597197359988 -0.66407638811341 36.8647069492825 -6.07809213226311 5.87240604826907 16.3520998610019 51.0179867028861 255.042934184635 12.0873788169365 0.610947876915858 98.2599690505169 39.7027160940998 52.1833259537992 13.790901271842 137.533119162173 38.2910902391757 176.256620721569
POBS 278765 2800 2.23990118016324e-06 0.00028925910969598 0.0002625199557546 7.95129274446745e-05 6.77007134963777e-05 1.58819995322351e-05 2.03652805787744e-05 -1.02815711694757e-05 2.68206473947806e-05 -0.00010888030285653 -4.77075622462616e-05 4393.29414702062 50.2535300451407 -39.6080670780242 42.0510395711186 38.4618938052447 153.340132387668 505.969932800948 -33.7839843011997 -90.0094153339251 449.418568029824 1024.03144138051 324.456004492519 232.02896452277 34.3522849291488 -51.0487104764419 -68.0204609610933 -157.957359057335 -332.86385623585 -136.033252618859 901.744467921999 -429.094207514957 11.7365626695779 -147.655336890985 133.28456957924 -21.8303305161371 -115.826744417527 -231.788724850355 1742.32402101565 8.31567359074215 72.8701657085625 -545.276776230154 -46.8914641291786 -15.0844520193165 -153.236944247249 7.28550911199099 -0.248218923116923 2.32498256710029 -2.4513133128669 -10.1012316689731 -0.904580598053913 35.7909409458832 -6.05777175281466 5.70985771975592 16.0716128672956 51.3144767614188 261.852296996078 11.8056317624284 -0.160225493532992 97.3317961816328 38.7788195389992 52.2206397819972 12.8585823376685 141.039730717385 38.5130321565266 177.640387757305
PFIX 278306 2800 0.00274369817631185 0.0595966218762586 -0.138111022915134 -1.15770786390309 1.9377478315379 -0.00464511217463036 0.195228662649973 -0.596385499827225 -0.0123773944146414 0.109164745934149 0.0451694362757337 4391.86714806219 50.8796495539545 -35.4479239665095 35.3300689646213 37.9634046425962 155.848619167964 494.481542231381 -36.7069725704603 -87.8523418946871 446.576379922683 1023.64285928907 326.493915038122 235.309049612835 34.7793956702516 -52.2115549427614 -68.4368244589341 -160.685627291807 -327.477778133635 -137.229118470674 902.395201953606 -426.252326698081 11.1370354348976 -150.525286325814 130.359074685379 -23.3347944987306 -115.950893414949 -225.530993148295 1748.74428768756 8.05838602209628 73.549235034039 -538.794221769547 -49.1542056920535 -14.8449055131585 -164.275659962727 7.14738383274891 -0.107465378095552 2.16901575060248 -2.75293648299933 -9.88293319153596 -0.655963653178505 36.9589448068843 -6.07971960607841 5.89586192509339 16.3535992859106 50.9932858484153 254.304412319905 12.0770869393892 0.614782689058411 98.3123243187466 39.7864207854072 52.1882762945156 13.8369802374323 137.173248401233 38.1772364388669 176.095584338496
MOBS 277823 2800 2.24053318666399e-06 -0.000185735277016118 -0.000171112053628438 0.000188165056230877 9.21150417062569e-06 -3.14328494293286e-06 -3.67588252184634e-05 -2.1389049386217e-05 2.87883258301265e-05 2.24194022492469e-05 -0.000136205840756375 4393.29292209445 51.4096936104182 -33.6993372878618 36.1064818414612 37.1508351966323 158.801974022443 482.77576354577 -37.8308922277907 -90.8627924164432 448.183728371215 1026.85356036196 327.699457377101 238.056341962009 35.4253406857342 -52.8093142102246 -67.3396000265266 -164.376843742364 -324.139628253815 -136.880177782724 903.423615275101 -428.841569759162 11.3916502600934 -151.903358108223 129.402345772443 -24.4795279743626 -115.325514471759 -221.524131958917 1755.55576162733 8.10375808424557 74.8742867476156 -533.987553963412 -50.0545032353034 -14.6767302281557 -170.446863206063 7.05435786553721 -0.137617837684549 1.90714211247865 -3.22495367580552 -10.3054297720136 -0.770765062838377 37.6237812448917 -6.20047435870128 6.17161145251623 16.2661100223686 50.823521650071 246.930178804154 11.3030146951164 -1.66272920464216 98.9682030831751 40.5409370895419 52.8466208194665 13.7871219886715 133.517769742189 35.9763521674083 175.468235785411
MFIX 278306 2800 0.00274378863964692 -0.0601618348711192 0.137366548875093 1.15795031987107 -1.93865523397134 0.00465854278928851 -0.194647472497441 0.598282390014677 0.0127068477100273 -0.109187776952233 -0.0472178835661318 4394.72028883537 50.6509580730027 -37.8174401499474 39.1999274794768 38.0005022574087 155.49537192415 496.091088171317 -36.6706018868822 -88.1890691445527 446.817374345938 1024.31057932316 326.680958007633 235.504480123584 34.8651010141597 -52.0710517920444 -68.7167373398158 -160.180150586751 -328.643743929114 -137.522599913582 903.032810809672 -426.568396212545 11.1544410593358 -150.173925394255 130.585435270661 -23.0792752527137 -116.311138576077 -227.025222620648 1749.8644432976 8.09273703090711 73.4684819951258 -540.375113598166 -49.1246403656006 -15.055543792055 -162.566547985479 7.15703936575374 -0.109080649330821 2.17557764522942 -2.7439566946896 -9.94905037540572 -0.672206896872354 36.770616909156 -6.07639472669183 5.8490147583662 16.3505153091466 51.0423667406522 255.782638033727 12.0976374072794 0.607130788961808 98.2069086546008 39.6191732800114 52.1780862889608 13.7447164052299 137.893563334107 38.4051063112241 176.418642916597
"""
EXPECTED_BYTES = 5984
EXPECTED_SHA256 = "dfb680bc5ddda08d4e9943785370f03a372d8106112ee81161926953036dce16"
C_KM_S = 299792.458
V_INJ_KM_S = 369.82
L_INJ_DEG = 264.021
B_INJ_DEG = 48.253
BETA_MAX = 0.01
def unit_axis_from_lb(l_deg, b_deg):
    lr = math.radians(l_deg)
    br = math.radians(b_deg)
    return np.array([math.cos(br) * math.cos(lr), math.cos(br) * math.sin(lr), math.sin(br)], dtype=float)
def parse_frozen_input(raw):
    raw_bytes = raw.encode("utf-8")
    n_bytes = len(raw_bytes)
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if n_bytes != EXPECTED_BYTES or digest != EXPECTED_SHA256:
        raise ValueError(f"Frozen input check failed: bytes={n_bytes}, sha256={digest}")
    data = {}
    for line in raw.strip().splitlines():
        parts = line.split(" ")
        label = parts[0]
        n_obj = int(parts[1])
        n_shell = int(parts[2])
        vals = [float(v) for v in parts[3:]]
        if len(vals) != 66:
            raise ValueError(f"Expected 66 floats for {label}, got {len(vals)}")
        mat = np.zeros((11, 11), dtype=float)
        idx = 0
        for r in range(11):
            for c in range(r, 11):
                mat[r, c] = vals[idx]
                mat[c, r] = vals[idx]
                idx += 1
        data[label] = (n_obj, n_shell, mat)
    return n_bytes, digest, data
def eval_basis_and_derivs(beta, relativistic=True):
    bx, by, bz = float(beta[0]), float(beta[1]), float(beta[2])
    b2 = bx * bx + by * by + bz * bz
    if relativistic:
        if b2 >= 1.0:
            raise ValueError("Superluminal beta encountered")
        g = 1.0 / math.sqrt(1.0 - b2)
        g3 = g * g * g
        g5 = g3 * g * g
        i3 = np.eye(3, dtype=float)
        dg = g3 * beta
        d2g = g3 * i3 + 3.0 * g5 * np.outer(beta, beta)
    else:
        g = 1.0
        i3 = np.eye(3, dtype=float)
        dg = np.zeros(3, dtype=float)
        d2g = np.zeros((3, 3), dtype=float)
    c_vec = np.array([
        1.0,
        1.0 - g,
        -g * bx,
        -g * by,
        -g * bz,
        g * bx * bx,
        g * by * by,
        g * bz * bz,
        g * bx * by,
        g * bx * bz,
        g * by * bz,
    ], dtype=float)
    dc = np.zeros((11, 3), dtype=float)
    d2c = np.zeros((11, 3, 3), dtype=float)
    dc[1] = -dg
    d2c[1] = -d2g
    for i in range(3):
        ei = i3[i]
        dc[2 + i] = -beta[i] * dg - g * ei
        d2c[2 + i] = -beta[i] * d2g - np.outer(ei, dg) - np.outer(dg, ei)
    pairs = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
    for k, (i, j) in enumerate(pairs):
        ei, ej = i3[i], i3[j]
        p = beta[i] * beta[j]
        dp = beta[i] * ej + beta[j] * ei
        d2p = np.outer(ei, ej) + np.outer(ej, ei)
        dc[5 + k] = p * dg + g * dp
        d2c[5 + k] = p * d2g + np.outer(dp, dg) + np.outer(dg, dp) + g * d2p
    return c_vec, dc, d2c
def objective_grad_hess(beta, mat, relativistic=True):
    c_vec, dc, d2c = eval_basis_and_derivs(beta, relativistic=relativistic)
    mc = mat @ c_vec
    val = float(c_vec @ mc)
    grad = 2.0 * (dc.T @ mc)
    hess = 2.0 * (dc.T @ mat @ dc) + 2.0 * np.tensordot(mc, d2c, axes=([0], [0]))
    hess = 0.5 * (hess + hess.T)
    return val, grad, hess
def solve_newton(mat, b0=None, relativistic=True):
    if b0 is None:
        b = np.linalg.solve(mat[2:5, 2:5], mat[0, 2:5])
    else:
        b = np.array(b0, dtype=float)
    for _ in range(20):
        val, grad, hess = objective_grad_hess(b, mat, relativistic=relativistic)
        if float(np.linalg.norm(grad)) < 1e-19:
            break
        step = -np.linalg.solve(hess, grad)
        cand = b + step
        c_norm = float(np.linalg.norm(cand))
        if c_norm > BETA_MAX:
            cand = cand * (BETA_MAX / c_norm)
        b = cand
        if float(np.linalg.norm(step)) < 1e-18:
            break
    val, grad, hess = objective_grad_hess(b, mat, relativistic=relativistic)
    return b, val, grad, hess
def certify_global_convexity(mat, r_max=BETA_MAX):
    g_max = 1.0 / math.sqrt(1.0 - r_max * r_max)
    g3_max = g_max ** 3
    g5_max = g_max ** 5
    e_frob = math.sqrt(
        (g3_max * r_max) ** 2
        + (math.sqrt(3.0) * (g_max - 1.0) + g3_max * r_max * r_max) ** 2
        + 3.0 * (g3_max * (r_max ** 3) + 2.0 * g_max * r_max) ** 2
        + 3.0 * (0.5 * g3_max * (r_max ** 3) + g_max * r_max) ** 2
    )
    d2g_ub = g3_max + 3.0 * g5_max * r_max * r_max
    diag_d2 = (r_max ** 2) * d2g_ub + 4.0 * g3_max * (r_max ** 2) + 2.0 * g_max
    off_d2 = 0.5 * (r_max ** 2) * d2g_ub + 2.0 * g3_max * (r_max ** 2) + 1.0 * g_max
    lin_d2 = r_max * d2g_ub + 2.0 * g3_max * r_max
    d2c_ub = np.array([0.0, d2g_ub, lin_d2, lin_d2, lin_d2, diag_d2, diag_d2, diag_d2, off_d2, off_d2, off_d2])
    dc_max = np.array([
        0.0,
        g_max - 1.0,
        g_max * r_max,
        g_max * r_max,
        g_max * r_max,
        g_max * r_max * r_max,
        g_max * r_max * r_max,
        g_max * r_max * r_max,
        0.5 * g_max * r_max * r_max,
        0.5 * g_max * r_max * r_max,
        0.5 * g_max * r_max * r_max,
    ])
    lmin_sub = float(np.linalg.eigvalsh(mat[2:5, 2:5])[0])
    lmax_all = float(np.linalg.eigvalsh(mat)[-1])
    margin = math.sqrt(lmin_sub) - math.sqrt(lmax_all) * e_frob
    if margin <= 0.0:
        return -1.0
    g_lb = 2.0 * margin * margin
    mc_ub = np.abs(mat[:, 0]) + np.abs(mat) @ dc_max
    r_ub = 2.0 * float(np.sum(mc_ub * d2c_ub))
    return g_lb - r_ub
def run_micro_catalog_verification(d_axis):
    rng = np.random.default_rng(20260824)
    n_gal = 400
    z_orig = 0.1 + (rng.integers(120, 2880, size=n_gal) + 0.5) / 10000.0
    raw_dir = rng.normal(size=(n_gal, 3))
    n_dir = raw_dir / np.linalg.norm(raw_dir, axis=1, keepdims=True)
    weights = rng.uniform(0.6, 2.4, size=n_gal)
    z_prime = (1.0 + z_orig) * (1.0 - (V_INJ_KM_S / C_KM_S) * (n_dir @ d_axis)) - 1.0
    j_idx = np.floor((z_orig - 0.1) * 10000.0).astype(int)
    mask = (j_idx >= 100) & (j_idx < 2900)
    zp, nm, wm, jm = z_prime[mask], n_dir[mask], weights[mask], j_idx[mask]
    shells = {}
    for idx, j_val in enumerate(jm):
        shells.setdefault(int(j_val), []).append(idx)
    mat_micro = np.zeros((11, 11), dtype=float)
    for idxs in shells.values():
        arr = np.array(idxs, dtype=int)
        u = 1.0 + zp[arr]
        w = wm[arr]
        n = nm[arr]
        w1 = float(np.sum(w))
        w2 = float(np.sum(w * w))
        a_mean = float(np.sum(w * u)) / w1
        b_mean = np.sum((w * u)[:, None] * n, axis=0) / w1
        q = (w * w) / w2
        nx, ny, nz = n[:, 0], n[:, 1], n[:, 2]
        h = np.column_stack([
            u - a_mean,
            np.full_like(u, a_mean),
            b_mean[0] - a_mean * nx,
            b_mean[1] - a_mean * ny,
            b_mean[2] - a_mean * nz,
            b_mean[0] * nx,
            b_mean[1] * ny,
            b_mean[2] * nz,
            b_mean[0] * ny + b_mean[1] * nx,
            b_mean[0] * nz + b_mean[2] * nx,
            b_mean[1] * nz + b_mean[2] * ny,
        ])
        mat_micro += (h * q[:, None]).T @ h
    test_beta = np.array([0.0021, -0.0034, 0.0042], dtype=float)
    gamma = 1.0 / math.sqrt(1.0 - float(np.dot(test_beta, test_beta)))
    direct_sum = 0.0
    for idxs in shells.values():
        arr = np.array(idxs, dtype=int)
        zo, w, n = zp[arr], wm[arr], nm[arr]
        delta = gamma * (1.0 + n @ test_beta)
        zj = float(np.sum(w * ((1.0 + zo) * delta - 1.0))) / float(np.sum(w))
        zm = zj - (1.0 + zj) * (n @ test_beta)
        direct_sum += float(np.sum((w * w) * ((zo - zm) ** 2))) / float(np.sum(w * w))
    mat_val, _, _ = objective_grad_hess(test_beta, mat_micro, relativistic=True)
    rel_err = abs(direct_sum - mat_val) / direct_sum
    b_rec, _, _, _ = solve_newton(mat_micro, relativistic=True)
    v_proj = float(np.dot(C_KM_S * b_rec, d_axis))
    return rel_err, v_proj
def vec_to_lb(v):
    mag = float(np.linalg.norm(v))
    l_deg = math.degrees(math.atan2(float(v[1]), float(v[0]))) % 360.0
    b_deg = math.degrees(math.asin(float(v[2]) / mag))
    return mag, l_deg, b_deg
def main():
    n_bytes, digest, data = parse_frozen_input(FROZEN_ASCII)
    d_axis = unit_axis_from_lb(L_INJ_DEG, B_INJ_DEG)
    print("=== [DZ01/01] DESI DR1 BGS VELOCITY-INJECTION AUDIT LOG ===")
    print(f"Python={sys.version.split()[0]} | NumPy={np.__version__}")
    print(f"Frozen ASCII check: bytes={n_bytes} (expected {EXPECTED_BYTES}), sha256={digest}")
    print(f"Injection axis d (l={L_INJ_DEG} deg, b={B_INJ_DEG} deg) = [{d_axis[0]:.12f}, {d_axis[1]:.12f}, {d_axis[2]:.12f}]")
    rel_err, v_proj = run_micro_catalog_verification(d_axis)
    print(f"Micro-catalog check: direct_vs_matrix_rel_err={rel_err:.3e}, clean_PFIX_v_dot_d={v_proj:.6f} km/s (target +{V_INJ_KM_S:.2f})")
    m2_forensic = 0.5 * (data["PFIX"][2] + data["MFIX"][2]) - data["BASE"][2]
    m2_min_eig = float(np.linalg.eigvalsh(m2_forensic)[0])
    print(f"Forensic fixed-shell quadratic identity: min_eig(0.5*(M_PFIX+M_MFIX)-M_BASE) = {m2_min_eig:.6e} (>0)")
    print("--- FIVE VELOCITY FITS (EXACT RELATIVISTIC, |beta| <= 0.01) ---")
    exact_v = {}
    lin_v = {}
    nr_v = {}
    grid_pts = [np.array([x, y, z], dtype=float) for x in (-0.005, 0.0, 0.005) for y in (-0.005, 0.0, 0.005) for z in (-0.005, 0.0, 0.005)]
    for label in ("BASE", "POBS", "PFIX", "MOBS", "MFIX"):
        n_obj, n_shell, mat = data[label]
        eigs_m = np.linalg.eigvalsh(mat)
        b_opt, f_opt, grad_opt, hess_opt = solve_newton(mat, relativistic=True)
        heigs = np.linalg.eigvalsh(hess_opt)
        alpha_cert = certify_global_convexity(mat, BETA_MAX)
        max_multistart = max(float(np.linalg.norm(solve_newton(mat, b0=pt, relativistic=True)[0] - b_opt)) for pt in grid_pts)
        v_vec = C_KM_S * b_opt
        v_mag, l_deg, b_deg = vec_to_lb(v_vec)
        exact_v[label] = v_vec
        b_lin = np.linalg.solve(mat[2:5, 2:5], mat[0, 2:5])
        lin_v[label] = C_KM_S * b_lin
        b_nr, _, _, _ = solve_newton(mat, relativistic=False)
        nr_v[label] = C_KM_S * b_nr
        err_cert_kms = C_KM_S * float(np.linalg.norm(grad_opt)) / alpha_cert
        print(f"{label} (N={n_obj}, shells={n_shell}, min_eig_M={eigs_m[0]:.6e}):")
        print(f"  v_xyz (km/s) = [{v_vec[0]:+.8f}, {v_vec[1]:+.8f}, {v_vec[2]:+.8f}] | |v|={v_mag:.8f} km/s | (l,b)=({l_deg:.4f}, {b_deg:.4f}) deg")
        print(f"  chi2(0)={mat[0, 0]:.15e} | chi2(min)={f_opt:.15e} | dchi2={mat[0, 0] - f_opt:.12e}")
        print(f"  |grad|={np.linalg.norm(grad_opt):.3e} | H_eigs=[{heigs[0]:.2f}, {heigs[1]:.2f}, {heigs[2]:.2f}] | alpha_cert={alpha_cert:.2f} | multistart_diff={max_multistart:.2e} | cert_dv_bound={err_cert_kms:.2e} km/s")
    print("--- DIFFERENTIAL RESPONSE & LEAKAGE SUMMARY ---")
    responses = {}
    for mode, p_lbl, m_lbl in (("OBS", "POBS", "MOBS"), ("FIX", "PFIX", "MFIX")):
        dv = exact_v[p_lbl] - exact_v[m_lbl]
        proj = float(np.dot(dv, d_axis))
        g_val = proj / (2.0 * V_INJ_KM_S)
        dv_perp = dv - proj * d_axis
        g_perp = float(np.linalg.norm(dv_perp)) / (2.0 * V_INJ_KM_S)
        g_pos = float(np.dot(exact_v[p_lbl] - exact_v["BASE"], d_axis)) / V_INJ_KM_S
        g_neg = float(np.dot(exact_v["BASE"] - exact_v[m_lbl], d_axis)) / V_INJ_KM_S
        g_lin = float(np.dot(lin_v[p_lbl] - lin_v[m_lbl], d_axis)) / (2.0 * V_INJ_KM_S)
        g_nr = float(np.dot(nr_v[p_lbl] - nr_v[m_lbl], d_axis)) / (2.0 * V_INJ_KM_S)
        responses[mode] = g_val
        print(f"Mode {mode}:")
        print(f"  dv = v_pos - v_neg (km/s) = [{dv[0]:+.8f}, {dv[1]:+.8f}, {dv[2]:+.8f}] | dv.d = {proj:+.8f} km/s")
        print(f"  g_exact = {g_val:+.10f} | g_pos = {g_pos:+.10f} | g_neg = {g_neg:+.10f}")
        print(f"  dv_perp (km/s) = [{dv_perp[0]:+.8f}, {dv_perp[1]:+.8f}, {dv_perp[2]:+.8f}] | |dv_perp| = {np.linalg.norm(dv_perp):.8f} km/s | g_perp = {g_perp:.10f}")
        print(f"  g_1st_linear = {g_lin:+.10f} (diff={g_lin - g_val:+.3e}) | g_gamma1_nr = {g_nr:+.10f} (diff={g_nr - g_val:+.3e})")
    rng_mc = np.random.default_rng(20261225)
    max_dg_obs, max_dg_fix = 0.0, 0.0
    for _ in range(1000):
        pert = {}
        for lbl in ("POBS", "MOBS", "PFIX", "MFIX"):
            m0 = data[lbl][2]
            eps_mat = rng_mc.uniform(-1e-14, 1e-14, size=(11, 11))
            eps_mat = 0.5 * (eps_mat + eps_mat.T)
            bp, _, _, _ = solve_newton(m0 * (1.0 + eps_mat), relativistic=True)
            pert[lbl] = C_KM_S * bp
        go = float(np.dot(pert["POBS"] - pert["MOBS"], d_axis)) / (2.0 * V_INJ_KM_S)
        gf = float(np.dot(pert["PFIX"] - pert["MFIX"], d_axis)) / (2.0 * V_INJ_KM_S)
        max_dg_obs = max(max_dg_obs, abs(go - responses["OBS"]))
        max_dg_fix = max(max_dg_fix, abs(gf - responses["FIX"]))
    print(f"15-digit rounding perturbation audit (1000 trials, +/-1e-14 rel): max|dg_OBS|={max_dg_obs:.3e}, max|dg_FIX|={max_dg_fix:.3e}")
    obs_ok = abs(responses["OBS"]) < 0.10
    fix_ok = 0.90 <= responses["FIX"] <= 1.10
    verdict = "CONFIRMED" if (obs_ok and fix_ok) else "FALSIFIED"
    print(f"Pre-frozen criteria check: |g_OBS|={abs(responses['OBS']):.10f} < 0.10 -> {obs_ok} | 0.90 <= g_FIX={responses['FIX']:.10f} <= 1.10 -> {fix_ok}")
    print(f"FINAL PRE-FROZEN HYPOTHESIS VERDICT: {verdict}")
if __name__ == "__main__":
    main()
