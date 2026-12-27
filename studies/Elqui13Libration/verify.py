import json
import math
import numpy as np

AU_KM = 149597870.7
C_AU_DAY = 299792.458 * 86400.0 / AU_KM
OBLIQ_ARCSEC = 84381.448

STATES_JSON = (
    '{"epoch_mjd_tdb":60790.0,"axes":"equatorial J2000",'
    '"order":["x","y","z","vx","vy","vz"],'
    '"units":["au","au","au","au/day","au/day","au/day"],'
    '"sun_barycentric":[-0.004903876847665775,-0.004882435470140341,'
    '-0.0019363741977188437,7.254358374670143e-06,'
    '-2.1174690465491545e-06,-1.053989484101549e-06],'
    '"GM_au3_day2":[0.00029591220828411956,4.9125001948001294e-11,'
    '7.243452332644119e-10,8.887692446706601e-10,'
    '1.0931894623004141e-11,9.549548829780195e-11,'
    '2.8253458252257923e-07,8.45970599337629e-08,'
    '1.2920265649682404e-08,1.5243573478851052e-08,'
    '2.1750964648933585e-12],'
    '"states":{"fit_ELQUI13":{"object":"ELQUI13",'
    '"source":"deep/fit_ELQUI13.npz","state_key":"x","cov_key":"cov",'
    '"barycentric":[-4.830909750936805,1.7668817837170971,'
    '-0.004888967596679172,-0.003314681977245194,'
    '-0.006786825880197378,-0.0013819902966063094],'
    '"heliocentric":[-4.826005874089139,1.7717642191872376,'
    '-0.0029525933989603286,-0.003321936335619864,'
    '-0.006784708411150829,-0.0013809363071222078],'
    '"covariance":['
    '[3.717442101458678e-13,-1.2101819110340568e-13,-7.812407859373216e-15,'
    '-5.876353884139328e-17,-5.725020510492716e-16,-9.601041999116665e-17],'
    '[-1.210181911034061e-13,1.7168473183954204e-13,4.289455203316687e-15,'
    '-1.0555449684880824e-16,3.0288685051756213e-16,7.04018719308907e-17],'
    '[-7.812407859373238e-15,4.289455203316671e-15,1.1218255842241959e-13,'
    '-1.2999039259628346e-17,4.5214444660709815e-17,-1.2970673835785334e-16],'
    '[-5.876353884139274e-17,-1.0555449684880843e-16,-1.2999039259628363e-17,'
    '3.250873884580076e-19,-5.2458109106664246e-20,-1.7937614787295012e-19],'
    '[-5.72502051049272e-16,3.0288685051756163e-16,4.5214444660709797e-17,'
    '-5.2458109106663374e-20,1.106230025956087e-18,-3.1822662554305377e-19],'
    '[-9.601041999116673e-17,7.040187193089068e-17,-1.2970673835785334e-16,'
    '-1.7937614787294979e-19,-3.1822662554305377e-19,2.8956590706177215e-18]'
    ']}}}'
)

DE421_KM_KMDAY = {
    1: [9549264.72183995, -59560552.4704139, -32807093.0891862,
        3323365.26188806, 832496.686322744, 100279.760724941],
    2: [-61737716.4649758, -82626347.3240244, -33273558.4792041,
        2465484.4572282, -1528507.27796181, -843767.156804213],
    3: [-123727781.206734, -78590079.1485884, -34066673.0099562,
        1423231.38426594, -1950383.46588202, -845465.685493274],
    4: [-233591519.83013, 76320414.706521, 41307102.682962,
        -648265.554154089, -1628597.06510804, -729514.360024673],
    5: [28807011.0131371, 703932006.924145, 301023100.29918,
        -1142237.28528299, 77637.7164032472, 61081.3808745341],
    6: [1424380137.44338, -134693635.394584, -116966026.102132,
        52099.5406072274, 765527.583099199, 313936.573445141],
    7: [1604822932.78123, 2245240135.5714, 960635083.421567,
        -497151.010398581, 268600.149984645, 124673.852114246],
    8: [4470320585.52772, 3045176.1234237, -110039389.241998,
        205.660281385725, 437590.937544818, 179104.217325261],
}

Y6_W0 = 1.3151863206839084
Y6_W1 = -1.1776799841788702
Y6_W2 = 0.2355732133593565
Y6_W3 = 0.7845136104775594


def rot_eq2ec_matrix():
    eps = OBLIQ_ARCSEC * math.pi / (180.0 * 3600.0)
    ce = math.cos(eps)
    se = math.sin(eps)
    return np.array([[1.0, 0.0, 0.0], [0.0, ce, se], [0.0, -se, ce]])


def osculating_elements(r_eq, v_eq, mu, r_mat):
    r = np.einsum("ij,...j->...i", r_mat, r_eq)
    v = np.einsum("ij,...j->...i", r_mat, v_eq)
    rnorm = np.linalg.norm(r, axis=-1)
    v2 = np.sum(v * v, axis=-1)
    rv = np.sum(r * v, axis=-1)
    h = np.cross(r, v)
    hnorm = np.linalg.norm(h, axis=-1)
    inc = np.degrees(np.arccos(np.clip(h[..., 2] / hnorm, -1.0, 1.0)))
    n = np.stack([-h[..., 1], h[..., 0], np.zeros_like(h[..., 0])], axis=-1)
    nnorm = np.linalg.norm(n, axis=-1)
    evec = ((v2 - mu / rnorm)[..., None] * r - rv[..., None] * v) / mu
    ecc = np.linalg.norm(evec, axis=-1)
    sma = 1.0 / (2.0 / rnorm - v2 / mu)
    node = np.degrees(np.arctan2(n[..., 1], n[..., 0])) % 360.0
    n_cross_e = np.cross(n, evec)
    sin_om = np.sum(n_cross_e * h, axis=-1) / (nnorm * hnorm)
    cos_om = np.sum(n * evec, axis=-1) / nnorm
    argp = np.degrees(np.arctan2(sin_om, cos_om)) % 360.0
    ecos_e = 1.0 - rnorm / sma
    esin_e = rv / np.sqrt(mu * sma)
    eanom = np.arctan2(esin_e, ecos_e)
    manom = np.degrees(eanom - esin_e) % 360.0
    lam = (node + argp + manom) % 360.0
    return sma, ecc, inc, node, argp, manom, lam


def wrap_deg_pm180(angle_deg):
    wrapped = (angle_deg + 180.0) % 360.0 - 180.0
    return np.where(wrapped <= -180.0, wrapped + 360.0, wrapped)


def count_libration_cycles(phi_deg, target_deg=60.0, margin_deg=1.0):
    low_thr = target_deg - margin_deg
    high_thr = target_deg + margin_deg
    zones = []
    for val in phi_deg:
        if val < low_thr and (not zones or zones[-1] != -1):
            zones.append(-1)
        elif val > high_thr and (not zones or zones[-1] != 1):
            zones.append(1)
    return max(0, (len(zones) - 1) // 2)


def mean_libration_period_yr(phi_deg, dt_yr=0.25, center_deg=60.0):
    crossings = []
    for idx in range(len(phi_deg) - 1):
        if phi_deg[idx] <= center_deg and phi_deg[idx + 1] > center_deg:
            frac = (center_deg - phi_deg[idx]) / (phi_deg[idx + 1] - phi_deg[idx])
            crossings.append((idx + frac) * dt_yr)
    if len(crossings) < 2:
        return float("nan")
    return float(np.mean(np.diff(crossings)))


def energy_angmom_com(x, y, z, vx, vy, vz, gm_m):
    nm = len(gm_m)
    xm, ym, zm = x[:nm], y[:nm], z[:nm]
    vxm, vym, vzm = vx[:nm], vy[:nm], vz[:nm]
    ke = 0.5 * float(np.sum(gm_m * (vxm * vxm + vym * vym + vzm * vzm)))
    pe = 0.0
    for i in range(nm):
        for j in range(i + 1, nm):
            dx = xm[j] - xm[i]
            dy = ym[j] - ym[i]
            dz = zm[j] - zm[i]
            pe -= float(gm_m[i] * gm_m[j]) / math.sqrt(dx * dx + dy * dy + dz * dz)
    lx = float(np.sum(gm_m * (ym * vzm - zm * vym)))
    ly = float(np.sum(gm_m * (zm * vxm - xm * vzm)))
    lz = float(np.sum(gm_m * (xm * vym - ym * vxm)))
    mtot = float(np.sum(gm_m))
    com = np.array([np.sum(gm_m * xm), np.sum(gm_m * ym), np.sum(gm_m * zm)]) / mtot
    return ke + pe, np.array([lx, ly, lz]), float(np.linalg.norm(com))


def integrate_yoshida6_5body(massive_b0, clones_b0, gm_5, steps_per_qtr, direction, n_qtrs=20000):
    ws = [Y6_W3, Y6_W2, Y6_W1, Y6_W0, Y6_W1, Y6_W2, Y6_W3]
    c_drifts = [0.5 * ws[0]] + [0.5 * (ws[i] + ws[i + 1]) for i in range(6)] + [0.5 * ws[6]]
    dt = direction * (0.25 * 365.25) / steps_per_qtr
    c_dt = [c * dt for c in c_drifts]
    d_dt = [w * dt for w in ws]
    init_all = np.vstack([massive_b0, clones_b0])
    ntot = init_all.shape[0]
    nm = 5
    eye_mask = np.zeros((ntot, nm))
    for j in range(nm):
        eye_mask[j, j] = 1.0
    gm_mat = (1.0 - eye_mask) * gm_5[None, :]
    x = init_all[:, 0].copy()
    y = init_all[:, 1].copy()
    z = init_all[:, 2].copy()
    vx = init_all[:, 3].copy()
    vy = init_all[:, 4].copy()
    vz = init_all[:, 5].copy()
    e0, l0, com0 = energy_angmom_com(x, y, z, vx, vy, vz, gm_5)
    l0_norm = float(np.linalg.norm(l0))
    max_de = 0.0
    max_dl = 0.0
    max_com = com0
    pos_hist = np.empty((n_qtrs + 1, ntot, 3), dtype=np.float64)
    vel_hist = np.empty((n_qtrs + 1, ntot, 3), dtype=np.float64)
    pos_hist[0] = np.column_stack([x, y, z])
    vel_hist[0] = np.column_stack([vx, vy, vz])
    min_dj2_step = (x[5:] - x[1]) ** 2 + (y[5:] - y[1]) ** 2 + (z[5:] - z[1]) ** 2
    for q in range(1, n_qtrs + 1):
        for _ in range(steps_per_qtr):
            c0 = c_dt[0]
            x += c0 * vx
            y += c0 * vy
            z += c0 * vz
            for s in range(7):
                dx = x[:5] - x[:, None]
                dy = y[:5] - y[:, None]
                dz = z[:5] - z[:, None]
                r2 = dx * dx + dy * dy + dz * dz + eye_mask
                w = gm_mat / (r2 * np.sqrt(r2))
                ds = d_dt[s]
                vx += ds * (w * dx).sum(axis=1)
                vy += ds * (w * dy).sum(axis=1)
                vz += ds * (w * dz).sum(axis=1)
                cs = c_dt[s + 1]
                x += cs * vx
                y += cs * vy
                z += cs * vz
            dj2 = (x[5:] - x[1]) ** 2 + (y[5:] - y[1]) ** 2 + (z[5:] - z[1]) ** 2
            min_dj2_step = np.minimum(min_dj2_step, dj2)
        pos_hist[q, :, 0] = x
        pos_hist[q, :, 1] = y
        pos_hist[q, :, 2] = z
        vel_hist[q, :, 0] = vx
        vel_hist[q, :, 1] = vy
        vel_hist[q, :, 2] = vz
        if q % 500 == 0 or q == n_qtrs:
            eq, lq, comq = energy_angmom_com(x, y, z, vx, vy, vz, gm_5)
            max_de = max(max_de, abs(eq - e0) / abs(e0))
            max_dl = max(max_dl, float(np.linalg.norm(lq - l0)) / l0_norm)
            max_com = max(max_com, comq)
    return pos_hist, vel_hist, np.sqrt(min_dj2_step), max_de, max_dl, max_com


def kepler_elliptic_step(q_pos, v_bary, dt, gm_sun, sqrt_mu):
    r0 = np.linalg.norm(q_pos, axis=-1)
    v2 = np.sum(v_bary * v_bary, axis=-1)
    rv = np.sum(q_pos * v_bary, axis=-1)
    inv_a = 2.0 / r0 - v2 / gm_sun
    sma = 1.0 / inv_a
    sqrt_a = np.sqrt(sma)
    dm = (sqrt_mu / (sma * sqrt_a)) * dt
    sigma0 = rv / sqrt_mu
    ecos0 = 1.0 - r0 * inv_a
    esin0 = sigma0 / sqrt_a
    de = dm + esin0 * (1.0 - np.cos(dm)) + ecos0 * np.sin(dm)
    for _ in range(3):
        sd = np.sin(de)
        cd = np.cos(de)
        fval = de - ecos0 * sd + esin0 * (1.0 - cd) - dm
        fp = 1.0 - ecos0 * cd + esin0 * sd
        fpp = ecos0 * sd + esin0 * cd
        de -= fval / (fp - 0.5 * fval * fpp / fp)
    sd = np.sin(de)
    cd = np.cos(de)
    omcd = 2.0 * (np.sin(0.5 * de) ** 2)
    r_new = sma + (r0 - sma) * cd + (sigma0 * sqrt_a) * sd
    f_g = 1.0 - (sma / r0) * omcd
    g_g = dt - (sma * sqrt_a / sqrt_mu) * (de - sd)
    q_new = f_g[:, None] * q_pos + g_g[:, None] * v_bary
    fdot = -(sqrt_mu * sqrt_a / (r_new * r0)) * sd
    gdot = 1.0 - (sma / r_new) * omcd
    v_new = fdot[:, None] * q_pos + gdot[:, None] * v_bary
    return q_new, v_new


def integrate_dh_9body(planets_helio, elq_helio, gms, steps_per_qtr, direction, n_qtrs=20000):
    gm_sun = float(gms[0])
    sqrt_mu = math.sqrt(gm_sun)
    gm_p8 = np.array([
        gms[1], gms[2], gms[3] + gms[4], gms[5],
        gms[6], gms[7], gms[8], gms[9],
    ])
    gm_tot9 = gm_sun + float(np.sum(gm_p8))
    dt = direction * (0.25 * 365.25) / steps_per_qtr
    half_dt = 0.5 * dt
    sun_fac = half_dt / gm_sun
    q_pos = np.vstack([planets_helio[i][:3] for i in range(1, 9)] + [elq_helio[:3]])
    vh0 = np.vstack([planets_helio[i][3:] for i in range(1, 9)] + [elq_helio[3:]])
    vbary_off = np.dot(gm_p8, vh0[:8]) / gm_tot9
    v_bary = vh0 - vbary_off[None, :]
    eye_mask = np.zeros((9, 8))
    for j in range(8):
        eye_mask[j, j] = 1.0
    gm_mat = (1.0 - eye_mask) * gm_p8[None, :]

    def dh_energy_angmom(qp, vb):
        vsun = -np.dot(gm_p8, vb[:8]) / gm_sun
        rsun = -np.dot(gm_p8, qp[:8]) / gm_tot9
        rp = rsun[None, :] + qp[:8]
        ke = 0.5 * gm_sun * float(np.dot(vsun, vsun))
        ke += 0.5 * float(np.sum(gm_p8 * np.sum(vb[:8] * vb[:8], axis=1)))
        pe = -float(np.sum(gm_sun * gm_p8 / np.linalg.norm(qp[:8], axis=1)))
        for i in range(8):
            for j in range(i + 1, 8):
                pe -= float(gm_p8[i] * gm_p8[j]) / float(np.linalg.norm(qp[i] - qp[j]))
        ang = gm_sun * np.cross(rsun, vsun) + np.sum(gm_p8[:, None] * np.cross(rp, vb[:8]), axis=0)
        return ke + pe, ang

    e0, l0 = dh_energy_angmom(q_pos, v_bary)
    l0_norm = float(np.linalg.norm(l0))
    max_de = 0.0
    max_dl = 0.0
    q_hist = np.empty((n_qtrs + 1, 9, 3), dtype=np.float64)
    vh_hist = np.empty((n_qtrs + 1, 9, 3), dtype=np.float64)
    q_hist[0] = q_pos
    vh_hist[0] = vh0
    min_dj2 = float(np.sum((q_pos[8] - q_pos[4]) ** 2))
    for q in range(1, n_qtrs + 1):
        q_pos, v_bary = kepler_elliptic_step(q_pos, v_bary, half_dt, gm_sun, sqrt_mu)
        for s in range(steps_per_qtr):
            q_pos += (sun_fac * np.dot(gm_p8, v_bary[:8]))[None, :]
            dx = q_pos[:8, 0] - q_pos[:, 0:1]
            dy = q_pos[:8, 1] - q_pos[:, 1:2]
            dz = q_pos[:8, 2] - q_pos[:, 2:3]
            r2 = dx * dx + dy * dy + dz * dz + eye_mask
            w = gm_mat / (r2 * np.sqrt(r2))
            v_bary[:, 0] += dt * (w * dx).sum(axis=1)
            v_bary[:, 1] += dt * (w * dy).sum(axis=1)
            v_bary[:, 2] += dt * (w * dz).sum(axis=1)
            q_pos += (sun_fac * np.dot(gm_p8, v_bary[:8]))[None, :]
            k_dt = dt if s < steps_per_qtr - 1 else half_dt
            q_pos, v_bary = kepler_elliptic_step(q_pos, v_bary, k_dt, gm_sun, sqrt_mu)
            dvec = q_pos[8] - q_pos[4]
            dj2 = float(dvec[0] * dvec[0] + dvec[1] * dvec[1] + dvec[2] * dvec[2])
            if dj2 < min_dj2:
                min_dj2 = dj2
        q_hist[q] = q_pos
        vsun_neg = np.dot(gm_p8, v_bary[:8]) / gm_sun
        vh_hist[q] = v_bary + vsun_neg[None, :]
        if q % 500 == 0 or q == n_qtrs:
            eq, lq = dh_energy_angmom(q_pos, v_bary)
            max_de = max(max_de, abs(eq - e0) / abs(e0))
            max_dl = max(max_dl, float(np.linalg.norm(lq - l0)) / l0_norm)
    return q_hist, vh_hist, math.sqrt(min_dj2), max_de, max_dl


def propagate_9body_yoshida6_exact(init_all, gm_9, t_target_days, max_step=0.25):
    ws = [Y6_W3, Y6_W2, Y6_W1, Y6_W0, Y6_W1, Y6_W2, Y6_W3]
    c_drifts = [0.5 * ws[0]] + [0.5 * (ws[i] + ws[i + 1]) for i in range(6)] + [0.5 * ws[6]]
    n_steps = max(1, int(math.ceil(abs(t_target_days) / max_step)))
    dt = t_target_days / n_steps
    c_dt = [c * dt for c in c_drifts]
    d_dt = [w * dt for w in ws]
    ntot = init_all.shape[0]
    eye_mask = np.zeros((ntot, 9))
    for j in range(9):
        eye_mask[j, j] = 1.0
    gm_mat = (1.0 - eye_mask) * gm_9[None, :]
    x = init_all[:, 0].copy()
    y = init_all[:, 1].copy()
    z = init_all[:, 2].copy()
    vx = init_all[:, 3].copy()
    vy = init_all[:, 4].copy()
    vz = init_all[:, 5].copy()
    for _ in range(n_steps):
        x += c_dt[0] * vx
        y += c_dt[0] * vy
        z += c_dt[0] * vz
        for s in range(7):
            dx = x[:9] - x[:, None]
            dy = y[:9] - y[:, None]
            dz = z[:9] - z[:, None]
            r2 = dx * dx + dy * dy + dz * dz + eye_mask
            w = gm_mat / (r2 * np.sqrt(r2))
            vx += d_dt[s] * (w * dx).sum(axis=1)
            vy += d_dt[s] * (w * dy).sum(axis=1)
            vz += d_dt[s] * (w * dz).sum(axis=1)
            x += c_dt[s + 1] * vx
            y += c_dt[s + 1] * vy
            z += c_dt[s + 1] * vz
    return np.column_stack([x, y, z, vx, vy, vz])


def ctio_w84_j2000_au(mjd_utc):
    lon = math.radians(-70.8065)
    lat = math.radians(-30.1697)
    alt_km = 2.207
    a_e = 6378.137
    f_e = 1.0 / 298.257223563
    e2 = f_e * (2.0 - f_e)
    n_phi = a_e / math.sqrt(1.0 - e2 * (math.sin(lat) ** 2))
    x_itrf = (n_phi + alt_km) * math.cos(lat) * math.cos(lon)
    y_itrf = (n_phi + alt_km) * math.cos(lat) * math.sin(lon)
    z_itrf = (n_phi * (1.0 - e2) + alt_km) * math.sin(lat)
    tu = (mjd_utc + 2400000.5) - 2451545.0
    era = 2.0 * math.pi * (0.7790572732640 + 1.00273781191135448 * tu)
    xeq = (x_itrf * math.cos(era) - y_itrf * math.sin(era)) / AU_KM
    yeq = (x_itrf * math.sin(era) + y_itrf * math.cos(era)) / AU_KM
    zeq = z_itrf / AU_KM
    return np.array([xeq, yeq, zeq])


def main():
    parsed = json.loads(STATES_JSON)
    gms = np.array(parsed["GM_au3_day2"], dtype=np.float64)
    sun_bary = np.array(parsed["sun_barycentric"], dtype=np.float64)
    fit = parsed["states"]["fit_ELQUI13"]
    elq_bary = np.array(fit["barycentric"], dtype=np.float64)
    elq_helio = np.array(fit["heliocentric"], dtype=np.float64)
    cov_raw = np.array(fit["covariance"], dtype=np.float64)
    planets_helio = {
        idx: np.array(vals, dtype=np.float64) / AU_KM
        for idx, vals in DE421_KM_KMDAY.items()
    }
    frame_diff = float(np.max(np.abs(elq_bary - sun_bary - elq_helio)))
    cov_asym = float(np.max(np.abs(cov_raw - cov_raw.T)))
    cov_sym = 0.5 * (cov_raw + cov_raw.T)
    evals, evecs = np.linalg.eigh(cov_sym)
    for k in range(6):
        imax = int(np.argmax(np.abs(evecs[:, k])))
        if evecs[imax, k] < 0.0:
            evecs[:, k] = -evecs[:, k]

    clones_helio = [elq_helio.copy()]
    labels = ["nominal"]
    for k in range(6):
        sig_k = math.sqrt(float(evals[k]))
        vec_k = evecs[:, k]
        clones_helio.append(elq_helio + 3.0 * sig_k * vec_k)
        labels.append(f"eig{k}+3s")
        clones_helio.append(elq_helio - 3.0 * sig_k * vec_k)
        labels.append(f"eig{k}-3s")
    clones_helio = np.array(clones_helio, dtype=np.float64)

    r_mat = rot_eq2ec_matrix()
    aj0, ej0, ij0, _, _, _, lam_j0 = osculating_elements(
        planets_helio[5][:3], planets_helio[5][3:], gms[0] + gms[6], r_mat
    )
    a0s, e0s, i0s, om0s, w0s, m0s, lam0s = osculating_elements(
        clones_helio[:, :3], clones_helio[:, 3:], gms[0], r_mat
    )
    phi0s = wrap_deg_pm180(lam0s - lam_j0)
    r0_norm = float(np.linalg.norm(elq_helio[:3]))
    grad_a0 = np.concatenate([
        (2.0 * (a0s[0] ** 2) / (r0_norm ** 3)) * elq_helio[:3],
        (2.0 * (a0s[0] ** 2) / gms[0]) * elq_helio[3:],
    ])
    sig_a0 = math.sqrt(float(grad_a0 @ cov_sym @ grad_a0))

    print("=== 1. INITIAL CONSISTENCY & EIGENDECOMPOSITION (MJD 60790.0 TDB) ===")
    print(f"max|bary - sun_bary - helio| = {frame_diff:.3e}")
    print(f"max|cov - cov.T| = {cov_asym:.3e}")
    print(f"ELQUI13 nominal J2000 ecliptic: a={a0s[0]:.9f} au, e={e0s[0]:.9f}, i={i0s[0]:.6f} deg")
    print(f"  Omega={om0s[0]:.6f} deg, omega={w0s[0]:.6f} deg, M={m0s[0]:.6f} deg, phi0={phi0s[0]:.6f} deg")
    print(f"Jupiter initial J2000 ecliptic: a={aj0:.9f} au, e={ej0:.9f}, i={ij0:.6f} deg, lamJ0={lam_j0:.6f} deg")
    print(f"6D ellipsoid semimajor-axis 1-sigma = {sig_a0:.6e} au, 3-sigma = {3.0 * sig_a0:.6e} au")
    for k in range(6):
        print(f"  eig{k}: eval={evals[k]:.6e}, 1sig={math.sqrt(evals[k]):.6e}, 3sig={3.0 * math.sqrt(evals[k]):.6e}")

    gm_5 = np.array([gms[0], gms[6], gms[7], gms[8], gms[9]], dtype=np.float64)
    helio_5 = np.vstack([
        np.zeros(6), planets_helio[5], planets_helio[6], planets_helio[7], planets_helio[8],
    ])
    bary_off_5 = np.sum(gm_5[:, None] * helio_5, axis=0) / np.sum(gm_5)
    massive_b0 = helio_5 - bary_off_5
    clones_b0 = clones_helio - bary_off_5

    pf4, vf4, djf4, def4, dlf4, comf4 = integrate_yoshida6_5body(massive_b0, clones_b0, gm_5, 4, +1)
    pb4, vb4, djb4, deb4, dlb4, comb4 = integrate_yoshida6_5body(massive_b0, clones_b0, gm_5, 4, -1)
    pf8, vf8, djf8, def8, dlf8, comf8 = integrate_yoshida6_5body(massive_b0, clones_b0, gm_5, 8, +1)
    pb8, vb8, djb8, deb8, dlb8, comb8 = integrate_yoshida6_5body(massive_b0, clones_b0, gm_5, 8, -1)

    def extract_phi_dj(pos_h, vel_h):
        rsun = pos_h[:, 0, :]
        vsun = vel_h[:, 0, :]
        _, _, _, _, _, _, lj = osculating_elements(
            pos_h[:, 1, :] - rsun, vel_h[:, 1, :] - vsun, gms[0] + gms[6], r_mat
        )
        _, _, _, _, _, _, lc = osculating_elements(
            pos_h[:, 5:, :] - rsun[:, None, :],
            vel_h[:, 5:, :] - vsun[:, None, :],
            gms[0],
            r_mat,
        )
        phi = wrap_deg_pm180(lc - lj[:, None])
        dj_q = np.linalg.norm(pos_h[:, 5:, :] - pos_h[:, 1:2, :], axis=-1)
        return phi, np.min(dj_q, axis=0)

    phi_f4, djq_f4 = extract_phi_dj(pf4, vf4)
    phi_b4, djq_b4 = extract_phi_dj(pb4, vb4)
    phi_f8, djq_f8 = extract_phi_dj(pf8, vf8)
    phi_b8, djq_b8 = extract_phi_dj(pb8, vb8)

    print()
    print("=== 2. CONSERVATION & STEP-HALVING CONVERGENCE (5-BODY + 13 TRAJECTORIES) ===")
    print(f"Baseline dt=22.828125 d (+5000y): max|dE/E0|={def4:.3e}, max|dL/L0|={dlf4:.3e}, max|COM|={comf4:.3e}")
    print(f"Baseline dt=22.828125 d (-5000y): max|dE/E0|={deb4:.3e}, max|dL/L0|={dlb4:.3e}, max|COM|={comb4:.3e}")
    print(f"Halved   dt=11.414062 d (+5000y): max|dE/E0|={def8:.3e}, max|dL/L0|={dlf8:.3e}, max|COM|={comf8:.3e}")
    print(f"Halved   dt=11.414062 d (-5000y): max|dE/E0|={deb8:.3e}, max|dL/L0|={dlb8:.3e}, max|COM|={comb8:.3e}")
    print(f"Step-halving max|phi(dt)-phi(dt/2)|: Future={np.max(np.abs(phi_f4 - phi_f8)):.3e} deg, Past={np.max(np.abs(phi_b4 - phi_b8)):.3e} deg")

    all_pass = True
    for leg_name, phi_arr, djq_min, djs_min in [
        ("PAST [-5000, 0] JULIAN YR (dt/2 = 11.4140625 d)", phi_b8, djq_b8, djb8),
        ("FUTURE [0, +5000] JULIAN YR (dt/2 = 11.4140625 d)", phi_f8, djq_f8, djf8),
    ]:
        print()
        print(f"=== 3. {leg_name} ===")
        for idx in range(13):
            p = phi_arr[:, idx]
            pmin = float(np.min(p))
            pmax = float(np.max(p))
            in_semi = bool(np.all((p > 0.0) & (p < 180.0)))
            n_cyc = count_libration_cycles(p, 60.0, 1.0)
            p_lib = mean_libration_period_yr(p, 0.25, 60.0)
            ok = in_semi and (n_cyc >= 10)
            if not ok:
                all_pass = False
            status = "PASS" if ok else "FAIL"
            print(
                f"{labels[idx]:9s} | phi=[{pmin:9.6f}, {pmax:9.6f}] deg | "
                f"amp_pp={pmax - pmin:9.6f} | P={p_lib:7.3f}y | cyc={n_cyc:2d} | "
                f"dJ_qtr={djq_min[idx]:.6f} | dJ_step={djs_min[idx]:.6f} | {status}"
            )

    q9f, v9f, djs9f, de9f, dl9f = integrate_dh_9body(planets_helio, elq_helio, gms, 20, +1)
    q9b, v9b, djs9b, de9b, dl9b = integrate_dh_9body(planets_helio, elq_helio, gms, 20, -1)
    print()
    print("=== 4. NOMINAL 9-BODY INNER-PLANET SENSITIVITY (MER..NEP + EMB, dt=4.565625 d) ===")
    for leg_lbl, qh, vh, djs, de9, dl9 in [
        ("PAST   [-5000, 0]y", q9b, v9b, djs9b, de9b, dl9b),
        ("FUTURE [0, +5000]y", q9f, v9f, djs9f, de9f, dl9f),
    ]:
        _, _, _, _, _, _, lj9 = osculating_elements(qh[:, 4, :], vh[:, 4, :], gms[0] + gms[6], r_mat)
        _, _, _, _, _, _, le9 = osculating_elements(qh[:, 8, :], vh[:, 8, :], gms[0], r_mat)
        p9 = wrap_deg_pm180(le9 - lj9)
        djq9 = float(np.min(np.linalg.norm(qh[:, 8, :] - qh[:, 4, :], axis=-1)))
        cyc9 = count_libration_cycles(p9, 60.0, 1.0)
        plib9 = mean_libration_period_yr(p9, 0.25, 60.0)
        print(
            f"{leg_lbl} | phi=[{np.min(p9):9.6f}, {np.max(p9):9.6f}] deg | "
            f"P={plib9:7.3f}y | cyc={cyc9:2d} | dJ_qtr={djq9:.6f} | dJ_step={djs:.6f} | "
            f"max|dE/E0|={de9:.3e} | max|dL/L0|={dl9:.3e}"
        )

    print()
    print("=== 5. MAY 2027 RECOVERY FORECASTS (EMB + CTIO W84 TOPOCENTRIC + LIGHT-TIME) ===")
    gm_9 = np.array([
        gms[0], gms[1], gms[2], gms[3] + gms[4], gms[5],
        gms[6], gms[7], gms[8], gms[9],
    ])
    helio_9 = np.vstack([np.zeros(6)] + [planets_helio[i] for i in range(1, 9)])
    boff_9 = np.sum(gm_9[:, None] * helio_9, axis=0) / np.sum(gm_9)
    init_22 = np.vstack([helio_9 - boff_9, clones_helio - boff_9])
    dt_tdb = 69.184 / 86400.0
    visits = [
        ("2027-05-04 04:20 UTC", 61529.0 + (4.0 + 20.0 / 60.0) / 24.0, 215.30020, -7.19119),
        ("2027-05-07 04:10 UTC", 61532.0 + (4.0 + 10.0 / 60.0) / 24.0, 214.96246, -7.02474),
    ]
    for v_lbl, mjd_utc, pub_ra, pub_dec in visits:
        t_obs = (mjd_utc + dt_tdb) - 60790.0
        st_obs = propagate_9body_yoshida6_exact(init_22, gm_9, t_obs, 0.25)
        r_obs = st_obs[3, :3] + ctio_w84_j2000_au(mjd_utc)
        delta_approx = float(np.linalg.norm(st_obs[9, :3] - r_obs))
        tau = delta_approx / C_AU_DAY
        st_em = propagate_9body_yoshida6_exact(init_22, gm_9, t_obs - tau, 0.25)
        rho_all = st_em[9:, :3] - r_obs[None, :]
        deltas = np.linalg.norm(rho_all, axis=-1)
        tau = float(deltas[0]) / C_AU_DAY
        st_em = propagate_9body_yoshida6_exact(init_22, gm_9, t_obs - tau, 0.25)
        rho_all = st_em[9:, :3] - r_obs[None, :]
        deltas = np.linalg.norm(rho_all, axis=-1)
        ras = np.degrees(np.arctan2(rho_all[:, 1], rho_all[:, 0])) % 360.0
        decs = np.degrees(np.arcsin(rho_all[:, 2] / deltas))
        st_1h = propagate_9body_yoshida6_exact(init_22, gm_9, t_obs + 1.0 / 24.0, 0.25)
        r_obs_1h = st_1h[3, :3] + ctio_w84_j2000_au(mjd_utc + 1.0 / 24.0)
        st_em_1h = propagate_9body_yoshida6_exact(init_22, gm_9, t_obs + 1.0 / 24.0 - tau, 0.25)
        rho_1h = st_em_1h[9, :3] - r_obs_1h
        ra_1h = math.degrees(math.atan2(float(rho_1h[1]), float(rho_1h[0]))) % 360.0
        dec_1h = math.degrees(math.asin(float(rho_1h[2]) / float(np.linalg.norm(rho_1h))))
        dra_rate = (ra_1h - float(ras[0])) * math.cos(math.radians(float(decs[0]))) * 3600.0
        ddec_rate = (dec_1h - float(decs[0])) * 3600.0
        rate_as_h = math.hypot(dra_rate, ddec_rate)
        spread_3s = np.hypot(
            (ras[1:] - ras[0]) * math.cos(math.radians(float(decs[0]))) * 3600.0,
            (decs[1:] - decs[0]) * 3600.0,
        )
        r_hel = float(np.linalg.norm(st_em[9, :3] - st_obs[0, :3]))
        print(
            f"{v_lbl}: RA={ras[0]:.5f} deg (pub {pub_ra:.5f}), "
            f"Dec={decs[0]:.5f} deg (pub {pub_dec:.5f}), "
            f"rate={rate_as_h:.2f} arcsec/h, r={r_hel:.4f} au, Delta={deltas[0]:.4f} au, "
            f"3sig_spread={np.max(spread_3s):.4f} arcsec"
        )

    print()
    verdict = "SUPPORTED" if all_pass else "REFUTED"
    print(f"VERDICT: {verdict}")


if __name__ == "__main__":
    main()
