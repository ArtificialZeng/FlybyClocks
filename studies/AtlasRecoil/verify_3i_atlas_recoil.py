#!/usr/bin/env python3
"""
verify_3i_atlas_recoil.py
Two-body sensitivity test of JUICE/MAJIS H2O + CO2 maximum momentum recoil
against JPL Solution #54 and Spada et al. (2026) ng2 non-gravitational orbital solutions
for interstellar comet 3I/ATLAS (C/2025 N1).
"""

import math
from datetime import datetime, timezone

# 1. Physical and Astronomical Constants (SI / IAU 2012 exact)
AU_M = 149597870700.0                  # m / au (IAU 2012 exact)
DAY_S = 86400.0                        # s / day (Julian ephemeris day)
ACC_UNIT_SI = 1e-8 * AU_M / (DAY_S**2) # 1e-8 au/day^2 in m/s^2
K_GAUSS = 0.01720209895                # au^(3/2) / day
MU_SUN = K_GAUSS**2                    # au^3 / day^2
C_MPS = 299792458.0                    # m / s
C_AU_DAY = (C_MPS * DAY_S) / AU_M      # au / day
NA = 6.02214076e23                     # mol^-1 (SI exact)
M_H2O_KG = 18.01528e-3 / NA            # kg / molecule (IUPAC standard atomic weight)
M_CO2_KG = 44.0095e-3 / NA             # kg / molecule (IUPAC standard atomic weight)

# 2. Locked Benchmark & Thermal-IR Counterexample Parameters
R_BENCH_M = 1300.0                     # 1.30 km (Hui et al. 2026 HST optical at p_V = 0.04)
R_THERM_M = 1100.0                     # 1.10 km (Bolin & Delbo 2026 JWST/MIRI NEATM at eta = 1)
RHO_BENCH = 500.0                      # kg / m^3
V_BENCH_MPS = 600.0                    # 0.60 km/s = 600 m/s

# 3. JUICE/MAJIS Table 1 & Table A1 Data (Bockelee-Morvan et al. arXiv:2607.08603v1)
MAJIS_TABLE1 = [
    ("2025-11-02.25",  2.25, 1.363, 0.444, 8.0, 0.8, 8.2, 0.8),
    ("2025-11-12.30", 12.30, 1.447, 0.621, 6.8, 0.7, 6.9, 1.0),
    ("2025-11-19.30", 19.30, 1.555, 0.950, 4.7, 0.7, 5.9, 1.4),
    ("2025-11-25.63", 25.63, 1.678, 1.274, 4.1, 1.2, 4.0, 0.7),
]

# 4. Locked Non-Gravitational Parameters (Krolikowska et al. arXiv:2610.38485v1 Table 1)
NGA_LOCKED = {
    "JPL54": {
        "A1": 5.320, "eA1": 0.122,
        "A2": 1.148, "eA2": 0.214,
        "A3": -0.685, "eA3": 0.018,
        "DT": 9.48,  "eDT": 1.43,
    },
    "Spada_ng2": {
        "A1": 5.381, "eA1": 0.085,
        "A2": 1.149, "eA2": 0.139,
        "A3": -0.760, "eA3": 0.010,
        "DT": 7.49,  "eDT": 0.92,
    },
}

def calendar_to_jd(year, month, day_float):
    day_int = int(math.floor(day_float))
    frac = day_float - day_int
    dt0 = datetime(year, month, 1, tzinfo=timezone.utc)
    return 2440587.5 + dt0.timestamp() / 86400.0 + (day_int - 1) + frac

JD_EPOCH_2026FEB19 = calendar_to_jd(2026, 2, 19.0)  # JD 2461090.5

# 5. Osculating Hyperbolic Orbital Elements at Epoch 2026 Feb 19.0 (JD 2461090.5)
ELEMENTS = {
    "JPL54": {
        "e": 6.141351, "ee": 0.000025,
        "a": 1.3564811 / (1.0 - 6.141351), "ea": 0.0000010,
        "q": 1.3564811, "eq": 0.0000038,
        "M_deg": 818.2202, "eM_deg": 0.0029,
        "epoch_jd": JD_EPOCH_2026FEB19,
    },
    "Spada_ng2": {
        "e": 6.141330, "ee": 0.000015,
        "a": -0.26383836, "ea": 0.00000039,
        "q": 1.3564801, "eq": 0.0000024,
        "M_deg": 818.2165, "eM_deg": 0.0016,
        "epoch_jd": JD_EPOCH_2026FEB19,
    },
}

def solve_hyperbolic_kepler(M_rad, e):
    H = math.asinh(M_rad / e) if abs(M_rad) > 1.0 else M_rad / (e - 1.0)
    for _ in range(60):
        f = e * math.sinh(H) - H - M_rad
        df = e * math.cosh(H) - 1.0
        dH = -f / df
        H += dH
        if abs(dH) <= 1e-15:
            break
    res = abs(e * math.sinh(H) - H - M_rad)
    assert res < 1e-13, f"Kepler residual exceeded tolerance: {res}"
    return H

def r_kepler_au(jd, el, de=0.0, da=0.0, dM_deg=0.0, depoch_d=0.0):
    e = el["e"] + de
    a_abs = abs(el["a"] + da)
    n_rad = K_GAUSS / (a_abs**1.5)
    M_rad = math.radians(el["M_deg"] + dM_deg) + n_rad * (jd - (el["epoch_jd"] + depoch_d))
    H = solve_hyperbolic_kepler(M_rad, e)
    return a_abs * (e * math.cosh(H) - 1.0)

def closed_form_perturbation_bound_au(T_days):
    mu_J = MU_SUN / 1047.3486
    bJ, vJ, s0J = 0.35, 0.033, 24.0
    int_J = ((T_days + s0J) / (bJ * vJ)) * (math.atan(vJ * (s0J + T_days) / bJ) - math.atan(vJ * s0J / bJ)) \
            - (1.0 / (2.0 * vJ**2)) * math.log((bJ**2 + vJ**2 * (s0J + T_days)**2) / (bJ**2 + vJ**2 * s0J**2))
    dr_J = mu_J * int_J + 0.5 * (mu_J / (4.95**2)) * (T_days**2)
    a_other = (MU_SUN / 3497.898) * (1.0 / 49.0 + 1.0 / 81.0) \
            + (MU_SUN / 328900.56) * (1.0 / (1.79**2) + 1.0 / (0.983**2)) \
            + (MU_SUN / 408523.72) * (1.0 / (1.16**2) + 1.0 / (0.718**2)) \
            + (MU_SUN / 3098708.0) * (1.0 / (0.57**2) + 1.0 / (1.38**2)) \
            + 1.0e-9 + 3.5e-8
    return dr_J + 0.5 * a_other * (T_days**2)

def run_all():
    M_130 = (4.0 / 3.0) * math.pi * (R_BENCH_M**3) * RHO_BENCH
    M_110 = (4.0 / 3.0) * math.pi * (R_THERM_M**3) * RHO_BENCH

    print("1. UNIT & CONSTANT SELF-CHECK")
    print(f"   1e-8 au/day^2         = {ACC_UNIT_SI:.12e} m/s^2")
    print(f"   m_H2O, m_CO2          = {M_H2O_KG:.10e} kg, {M_CO2_KG:.10e} kg")
    print(f"   M_nuc(1.30 km, 500)   = {M_130:.10e} kg")
    print(f"   M_nuc(1.10 km, 500)   = {M_110:.10e} kg")
    el_ng2 = ELEMENTS["Spada_ng2"]
    q_chk = abs(el_ng2["a"]) * (el_ng2["e"] - 1.0)
    print(f"   ng2 |a|(e-1) vs q     = {q_chk:.8f} au vs {el_ng2['q']:.8f} au (diff = {abs(q_chk - el_ng2['q']):.2e} au)")

    print("\n2. EIGHT-COMPARISON MAIN & COUNTEREXAMPLE RESULTS")
    print("Date_UT | Solution | DT_bound_d | r_lag_max_au | a_req_min_1e-8au/d2 | a_req_min_m/s2 | a_avail_1.30_1e-8 | a_avail_1.30_m/s2 | Deficit_1.30 | a_avail_1.10_1e-8 | Deficit_1.10")
    pass_days_130 = 0
    pass_days_110 = 0
    for label, nov_d, r_tab, delta_au, qh, eqh, qc, eqc in MAJIS_TABLE1:
        Qh_max = (qh + 2.0 * eqh) * 1e28
        Qc_max = (qc + 2.0 * eqc) * 1e27
        F_max = (Qh_max * M_H2O_KG + Qc_max * M_CO2_KG) * V_BENCH_MPS
        a130_si = F_max / M_130
        a130_au = a130_si / ACC_UNIT_SI
        a110_si = F_max / M_110
        a110_au = a110_si / ACC_UNIT_SI

        jd_t = calendar_to_jd(2025, 11, nov_d)
        d130_both = True
        d110_both = True
        for sname in ["JPL54", "Spada_ng2"]:
            p = NGA_LOCKED[sname]
            el = ELEMENTS[sname]
            A1_min = p["A1"] - 2.0 * p["eA1"]
            A2_min = p["A2"] - 2.0 * p["eA2"]
            A3_min = abs(p["A3"]) - 2.0 * p["eA3"]
            assert A1_min > 0 and A2_min > 0 and A3_min > 0
            A_norm_min = math.sqrt(A1_min**2 + A2_min**2 + A3_min**2)

            DT_lo = p["DT"] - 2.0 * p["eDT"]
            DT_hi = p["DT"] + 2.0 * p["eDT"]
            r_lo = r_kepler_au(jd_t - DT_lo, el)
            r_hi = r_kepler_au(jd_t - DT_hi, el)
            r_grid = max(r_kepler_au(jd_t - (DT_lo + (DT_hi - DT_lo) * k / 1000.0), el) for k in range(1001))
            r_max = max(r_lo, r_hi)
            assert abs(r_max - r_grid) < 1e-14
            dt_arg = DT_hi if r_hi >= r_lo else DT_lo

            areq_au = A_norm_min / (r_max**2)
            areq_si = areq_au * ACC_UNIT_SI
            def130 = areq_au > a130_au
            def110 = areq_au > a110_au
            d130_both = d130_both and def130
            d110_both = d110_both and def110
            print(f"{label:13s} | {sname:9s} | {dt_arg:10.2f} | {r_max:12.6f} | {areq_au:19.4f} | {areq_si:14.4e} | {a130_au:17.4f} | {a130_si:17.4e} | {str(def130):12s} | {a110_au:17.4f} | {str(def110):12s}")
        if d130_both:
            pass_days_130 += 1
        if d110_both:
            pass_days_110 += 1

    print(f"RESULT R=1.30 km: {pass_days_130}/4 dates pass -> {'SUPPORTED' if pass_days_130 >= 1 else 'REFUTED'}")
    print(f"RESULT R=1.10 km: {pass_days_110}/4 dates pass -> {'SUPPORTED' if pass_days_110 >= 1 else 'REFUTED'}")

    print("\n3. EXPLORATORY SCENARIOS (SPADA_NG2 24H EPOCH + PERTURBATION + LIGHT-TIME; AND CONDITIONAL OUTBOUND CHECK)")
    p_ng2 = NGA_LOCKED["Spada_ng2"]
    A_min_ng2 = math.sqrt((p_ng2["A1"]-2*p_ng2["eA1"])**2 + (p_ng2["A2"]-2*p_ng2["eA2"])**2 + (abs(p_ng2["A3"])-2*p_ng2["eA3"])**2)
    A_min_jpl = math.sqrt((5.320-0.244)**2 + (1.148-0.428)**2 + (0.685-0.036)**2)
    for label, nov_d, r_tab, delta_au, qh, eqh, qc, eqc in MAJIS_TABLE1:
        Qh_max = (qh + 2.0 * eqh) * 1e28
        Qc_max = (qc + 2.0 * eqc) * 1e27
        a130_au = (((Qh_max * M_H2O_KG + Qc_max * M_CO2_KG) * V_BENCH_MPS) / M_130) / ACC_UNIT_SI
        jd_t = calendar_to_jd(2025, 11, nov_d)
        dt_lt = delta_au / C_AU_DAY
        r_env_max = 0.0
        for dep in [0.0, 1.0]:
            for t_c in [jd_t - dt_lt, jd_t]:
                for dt_c in [p_ng2["DT"] - 2*p_ng2["eDT"], p_ng2["DT"] + 2*p_ng2["eDT"]]:
                    for de in [-2*el_ng2["ee"], 2*el_ng2["ee"]]:
                        for da in [-2*el_ng2["ea"], 2*el_ng2["ea"]]:
                            for dM in [-2*el_ng2["eM_deg"], 2*el_ng2["eM_deg"]]:
                                r0 = r_kepler_au(t_c - dt_c, el_ng2, de, da, dM, dep)
                                T_back = (el_ng2["epoch_jd"] + dep) - (t_c - dt_c)
                                r_tot = r0 + closed_form_perturbation_bound_au(T_back)
                                if r_tot > r_env_max:
                                    r_env_max = r_tot
        areq_env = A_min_ng2 / (r_env_max**2)
        if nov_d > 10.0:
            r_mono_ub = r_tab + 0.0020
            areq_mono_jpl = A_min_jpl / (r_mono_ub**2)
            areq_mono_ng2 = A_min_ng2 / (r_mono_ub**2)
            mono_str = f"mono_ub={r_mono_ub:.4f} -> JPL54>{areq_mono_jpl:.4f}, ng2>{areq_mono_ng2:.4f}"
        else:
            mono_str = "lagged epoch pre-perihelion (covered by Kepler+pert envelope)"
        print(f"   {label}: ng2_env_r_max={r_env_max:.6f} au -> a_req_min>={areq_env:.4f} vs a_avail={a130_au:.4f} (PASS={areq_env>a130_au}) | {mono_str}")

    print("\n4. REVERSAL BOUNDARIES & MINIMUM DIRECT-RECOIL WATER FRACTION")
    print("Date_UT | Solution | R_crit_km | rho_max_1.30 | rho_max_1.10 | v_fixedQ_1.30 | v_scaledQ_1.30 | f_H2O_min_1.30 | f_H2O_min_1.10 | R_crit_fH2O=0")
    for label, nov_d, r_tab, delta_au, qh, eqh, qc, eqc in MAJIS_TABLE1:
        Qh_max = (qh + 2.0 * eqh) * 1e28
        Qc_max = (qc + 2.0 * eqc) * 1e27
        Fh = Qh_max * M_H2O_KG * V_BENCH_MPS
        Fc = Qc_max * M_CO2_KG * V_BENCH_MPS
        Ftot = Fh + Fc
        jd_t = calendar_to_jd(2025, 11, nov_d)
        for sname in ["JPL54", "Spada_ng2"]:
            p = NGA_LOCKED[sname]
            el = ELEMENTS[sname]
            Amin = math.sqrt((p["A1"]-2*p["eA1"])**2 + (p["A2"]-2*p["eA2"])**2 + (abs(p["A3"])-2*p["eA3"])**2)
            rmax = max(r_kepler_au(jd_t - (p["DT"]-2*p["eDT"]), el), r_kepler_au(jd_t - (p["DT"]+2*p["eDT"]), el))
            areq_si = (Amin / (rmax**2)) * ACC_UNIT_SI
            M_crit = Ftot / areq_si
            R_crit = ((3.0 * M_crit) / (4.0 * math.pi * RHO_BENCH))**(1.0/3.0) / 1000.0
            rho130 = M_crit / ((4.0 / 3.0) * math.pi * (R_BENCH_M**3))
            rho110 = M_crit / ((4.0 / 3.0) * math.pi * (R_THERM_M**3))
            ratio130 = (M_130 * areq_si) / Ftot
            vf130 = 0.60 * ratio130
            vs130 = 0.60 * math.sqrt(ratio130)
            fh130 = ((M_130 * areq_si) - Fc) / Fh
            fh110 = ((M_110 * areq_si) - Fc) / Fh
            R_crit_co2 = ((3.0 * (Fc / areq_si)) / (4.0 * math.pi * RHO_BENCH))**(1.0/3.0) / 1000.0
            print(f"{label:13s} | {sname:9s} | {R_crit:9.4f} | {rho130:12.1f} | {rho110:12.1f} | {vf130:13.4f} | {vs130:14.4f} | {fh130*100:13.1f}% | {fh110*100:13.1f}% | {R_crit_co2:13.4f}")

if __name__ == "__main__":
    run_all()
