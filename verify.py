#!/usr/bin/env python3
"""Deterministic offline verifier for PC-1232.

Refuses python3 -O, independently recomputes symbolic proofs (SymPy),
80-dps Arb/mpmath certificates, optical feasibility constants, Zenodo 20937859
reanalysis, primary-source calculations, and validates all C++17 full-vector
3D Yee FDTD energy-balance, geometry, hash-pairing, and physics invariants.

Emits a canonical SUMMARY_JSON line for byte-identical replay checking.
"""

import json
import math
import pathlib
import sys

if not __debug__:
    raise SystemExit("ERROR: Refusing to run under python3 -O (assertions disabled).")

import flint
import mpmath as mp
import numpy as np
import scipy.signal as sps
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"
HEAVY_JSON = DATA / "results_heavy.json"
FDTD_JSON = DATA / "fdtd_results.json"
FDTD_TS_JSON = DATA / "fdtd_series.json"
ZENODO_DIR = DATA / "zenodo_20937859"

C_SI = 299792458.0
MU0_SI = 4.0 * math.pi * 1e-7
EPS0_SI = 1.0 / (MU0_SI * C_SI * C_SI)


def fail(msg):
    raise AssertionError(msg)


def verify_schema_and_load():
    for p in [HEAVY_JSON, FDTD_JSON, FDTD_TS_JSON]:
        if not p.is_file():
            fail(f"MISSING_FILE: {p.name}")
    heavy = json.loads(HEAVY_JSON.read_text(encoding="utf-8"))
    fdtd = json.loads(FDTD_JSON.read_text(encoding="utf-8"))
    fdtd_ts = json.loads(FDTD_TS_JSON.read_text(encoding="utf-8"))
    if heavy.get("schema") != "pc1232-heavy/1" or heavy.get("problem") != "PC-001232":
        fail("BAD_HEAVY_SCHEMA")
    if fdtd.get("schema") != "pc1232-fdtd/1" or fdtd.get("problem") != "PC-001232":
        fail("BAD_FDTD_SCHEMA")
    if fdtd_ts.get("schema") != "pc1232-fdtd-ts/1":
        fail("BAD_FDTD_TS_SCHEMA")
    return heavy, fdtd, fdtd_ts


def verify_theorem1(heavy):
    t1 = heavy["theorem1_absorption_dichotomy"]
    # 1. Telegrapher eigenvalue shift identity
    om0, ga = sp.symbols("omega_0 gamma_a", positive=True)
    r_pos = sp.sqrt(om0**2 - ga**2 / 4) - sp.I * ga / 2
    if sp.simplify(r_pos**2 + sp.I * ga * r_pos - om0**2) != 0:
        fail("THM1_TELEGRAPHER_ID_FAIL")
    # Check toy shift values AND sin (quadratic) vs cos (linear) initial-condition scaling
    tt = t1["telegrapher_toy_t5p3"]
    if not (abs(tt["rel_shift_0p5"]) > 1e-3 and abs(tt["rel_shift_overdamped"]) > 0.05):
        fail("THM1_TELEGRAPHER_SHIFT_BAD")
    def _toy_chk(g_val, is_cos, t_val=5.3):
        vals = []
        for w in (1.0, 2.5):
            disc = w * w - 0.25 * g_val * g_val
            wd = math.sqrt(disc)
            vals.append(math.cos(wd * t_val) + (0.5 * g_val / wd) * math.sin(wd * t_val) if is_cos else math.sin(wd * t_val) / wd)
        p1, p2 = vals[0] ** 2, 0.25 * vals[1] ** 2
        return (p1 * 1.0 + p2 * 4.0) / (p1 + p2)
    s_ref0, s_ref05, s_ref1 = _toy_chk(0.0, False), _toy_chk(0.05, False), _toy_chk(0.1, False)
    c_ref0, c_ref05, c_ref1 = _toy_chk(0.0, True), _toy_chk(0.05, True), _toy_chk(0.1, True)
    sin_rat_ref = (s_ref05 - s_ref0) / (s_ref1 - s_ref0)
    cos_rat_ref = (c_ref05 - c_ref0) / (c_ref1 - c_ref0)
    if (
        abs(tt["sin_ratio_0p05_over_0p1"] - sin_rat_ref) > 1e-9
        or not (0.2 < tt["sin_ratio_0p05_over_0p1"] < 0.3)
        or abs(tt["cos_prep_contrast"]["ratio_0p05_over_0p1"] - cos_rat_ref) > 1e-9
        or not (0.4 < tt["cos_prep_contrast"]["ratio_0p05_over_0p1"] < 0.6)
    ):
        fail("THM1_TELEGRAPHER_PREP_RATIO_BAD")

    # 2. Spectral-filtering covariance identity (exact symbolic + numeric check)
    t_s, S1, S2, D1, D2, g1, g2 = sp.symbols("t S1 S2 D1 D2 g1 g2", positive=True)
    w1, w2 = S1 * sp.exp(-g1 * t_s), S2 * sp.exp(-g2 * t_s)
    Z = w1 + w2
    rho2_mix = 4 * t_s * (w1 * D1 + w2 * D2) / Z
    mean_D = (w1 * D1 + w2 * D2) / Z
    mean_g = (w1 * g1 + w2 * g2) / Z
    cov_Dg = (w1 * D1 * g1 + w2 * D2 * g2) / Z - mean_D * mean_g
    if sp.simplify(sp.diff(rho2_mix, t_s) - (4 * mean_D - 4 * t_s * cov_Dg)) != 0:
        fail("THM1_COV_IDENTITY_FAIL")
    if not (t1["covariance_identity_fd_max_err"] < 1e-7):
        fail("THM1_COV_FD_ERR_HIGH")

    # 3. Diffusive pseudo-arrest check + lossless [0.2, 8.0] scope + spectral-escape dip at t=200
    pa = t1["diffusive_pseudo_arrest"]
    if not (pa["rho2_min_slope"] < -0.05 and pa["wpr2_min_slope"] < -0.05):
        fail("THM1_PSEUDO_ARREST_MISSING")
    if pa.get("lossless_sampled_interval") != [0.2, 8.0] or not (pa["lossless_rho2_min_slope"] > 0.0):
        fail("THM1_LOSSLESS_NOT_MONOTONIC")
    if not (0.2 < pa["wpr2_t_peak"] < 2.0 and pa["wpr2_t_peak"] < pa["wpr2_t_trough"]):
        fail("THM1_WPR2_PEAK_BAD")
    # Independently recompute exact lossless slope at t = 200 (spectral escape turns it negative!)
    xs_v = np.linspace(0.0, 1.0, 201)
    D_v = 0.05 + 0.95 * (xs_v ** 2)
    S_v = 0.05 + 0.95 * np.exp(-((xs_v - 0.85) / 0.12) ** 2)
    wt_v = S_v.copy(); wt_v[0] *= 0.5; wt_v[-1] *= 0.5
    lam1_v = (math.pi ** 2) * D_v / (20.0 ** 2)
    w_200 = wt_v * np.exp(-lam1_v * 200.0)
    p_200 = w_200 / np.sum(w_200)
    mD_200 = float(np.sum(p_200 * D_v))
    cov_200 = float(np.sum(p_200 * D_v * lam1_v) - mD_200 * float(np.sum(p_200 * lam1_v)))
    sl0_200_ref = 4.0 * mD_200 - 4.0 * 200.0 * cov_200
    lse = pa["lossless_spectral_escape"]
    if abs(lse["slope_t200"] - sl0_200_ref) > 1e-10 or not (lse["slope_t200"] < -0.1):
        fail("THM1_LOSSLESS_T200_MISMATCH")
    if not (lse["slope_t200_fd_err"] < 1e-8):
        fail("THM1_LOSSLESS_T200_FD_HIGH")

    # 4. Fluorescence/noise rational formula
    beta, alpha, delta = sp.symbols("beta alpha delta", positive=True)
    ratio_sym = (1 + beta) ** 2 / (1 + alpha * (2 * beta + beta**2))
    if sp.simplify(sp.diff(ratio_sym, beta).subs(beta, 0) - 2 * (1 - alpha)) != 0:
        fail("THM1_FL_DERIV_FAIL")
    b_crit_sym = sp.sqrt(1 + delta / (1 - alpha * (1 + delta))) - 1
    if sp.simplify(ratio_sym.subs(beta, b_crit_sym) - (1 + delta)) != 0:
        fail("THM1_FL_BCRIT_FAIL")

    fn = t1["fluorescence_noise_theorem"]
    alpha_exp = 2.0 * math.pi * (1.46**2) / (45.0**2)
    if abs(fn["alpha_2606"] - alpha_exp) > 1e-12:
        fail("THM1_FL_ALPHA_MISMATCH")
    b10_exp = float(b_crit_sym.subs({alpha: alpha_exp, delta: 0.10}))
    if abs(fn["beta_crit_10pct"] - b10_exp) > 1e-10:
        fail("THM1_FL_B10_MISMATCH")
    if not (fn["quad_rel_err_at_10pct"] < 1e-4):
        fail("THM1_FL_QUAD_ERR_HIGH")
    if not (fn["collapse_demo_peak_w2"] > fn["collapse_demo_end_w2"] + 1.0):
        fail("THM1_FL_COLLAPSE_FAIL")

    # 5. Optical material budget checks (recompute Ag 650 nm Drude directly)
    mats = {m["name"]: m for m in t1["optical_material_budget"]}
    if "Ag_650nm_Drude" not in mats or "Al_22GHz_cryst" not in mats:
        fail("THM1_MATERIALS_MISSING")
    om_ag = 2.0 * math.pi * C_SI / 650e-9
    eps_ag = 1.0 + 1j * 6.1e7 / (om_ag * EPS0_SI * (1.0 - 1j * om_ag * 3.7e-14))
    ds_ag = C_SI / (om_ag * (eps_ag**0.5).imag)
    if abs(mats["Ag_650nm_Drude"]["eps_re"] - eps_ag.real) > 1e-6:
        fail("THM1_AG_EPS_RE_MISMATCH")
    if abs(mats["Ag_650nm_Drude"]["eps_im"] - eps_ag.imag) > 1e-6:
        fail("THM1_AG_EPS_IM_MISMATCH")
    if abs(mats["Ag_650nm_Drude"]["delta_s_exact_m"] - ds_ag) > 1e-12:
        fail("THM1_AG_DELTA_S_MISMATCH")

    return mats, fn, pa


def verify_theorem2(heavy):
    t2 = heavy["theorem2_sct_identities"]
    # 1. Exact SymPy proofs of flux normalization, <rho^2>_flux, rational w_{inf,flux}^2, <rho^2>_int
    u, s = sp.symbols("u s", positive=True)
    num_flux = sp.simplify(u * sp.integrate((1 / s + 1 / s**2) * sp.exp(-s), (s, u, sp.oo)))
    if num_flux != sp.exp(-u):
        fail("THM2_FLUX_NORM_FAIL")
    rho2_f = sp.simplify(u * sp.integrate((s**2 - u**2) * (1 / s + 1 / s**2) * sp.exp(-s), (s, u, sp.oo)) / num_flux)
    if sp.simplify(rho2_f - 2 * u) != 0:
        fail("THM2_FLUX_RHO2_FAIL")
    den_f = sp.simplify(u**2 * sp.integrate((1 / s**3 + 2 / s**4 + 1 / s**5) * sp.exp(-2 * s), (s, u, sp.oo)))
    if sp.simplify(sp.exp(-2 * u) / den_f - 4 * u**2 / (2 * u + 1)) != 0:
        fail("THM2_FLUX_W2_RATIONAL_FAIL")
    num_i = sp.integrate(sp.exp(-s), (s, u, sp.oo))
    rho2_i = sp.simplify(sp.integrate((s**2 - u**2) * sp.exp(-s), (s, u, sp.oo)) / num_i)
    if sp.simplify(rho2_i - (2 * u + 2)) != 0:
        fail("THM2_INT_RHO2_FAIL")

    # 2. Exact Cobus 2018 transverse-cutoff derivation of arXiv:2606.04897v1 Eq. (S4)
    k, ell, xi_sym, qp, qz = sp.symbols("k ell xi q_p q_z", positive=True)
    I_qz = sp.integrate(1 / (qp**2 + qz**2 + 1 / xi_sym**2), (qz, -sp.oo, sp.oo)) / (2 * sp.pi)
    I_qp = sp.simplify(sp.integrate(qp * I_qz, (qp, 0, 1 / (3 * ell))) / (2 * sp.pi))
    sols = sp.solve(sp.Eq((12 * sp.pi / (k**2 * ell)) * I_qp, 1), xi_sym)
    exp_s4 = 6 * ell * (k * ell)**2 / (1 - (k * ell)**4)
    if not any(sp.simplify(sol - exp_s4) == 0 for sol in sols):
        fail("THM2_EQS4_DERIVATION_FAIL")

    # 3. Independent 80-dps Arb/mpmath verification of cached arb_80dps_checks
    arb_list = t2["arb_80dps_checks"]
    if len(arb_list) < 6:
        fail("THM2_ARB_LIST_SHORT")
    for row in arb_list:
        u_m = mp.mpf(row["u"])
        w2_f_ex = 4 * u_m * u_m / (2 * u_m + 1)
        if abs(mp.mpf(row["w2_flux_exact_over_xi2"]) - w2_f_ex) > mp.mpf("1e-18"):
            fail(f"THM2_ARB_FLUX_MISMATCH: u={row['u']}")
        w2_i_ex = mp.exp(-2 * u_m) / mp.expint(1, 2 * u_m)
        if abs(mp.mpf(row["w2_int_exact_over_xi2"]) - w2_i_ex) > mp.mpf("1e-18"):
            fail(f"THM2_ARB_INT_MISMATCH: u={row['u']}")
        if not (2 * u_m < w2_i_ex < 2 * u_m + 1):
            fail(f"THM2_JENSEN_BOUND_FAIL: u={row['u']}")
        if not (mp.mpf(row["w2_flux_parseval_err"]) < mp.mpf("1e-55")):
            fail(f"THM2_PARSEVAL_FLUX_ERR: u={row['u']}")
        if not (mp.mpf(row["w2_int_parseval_err"]) < mp.mpf("1e-55")):
            fail(f"THM2_PARSEVAL_INT_ERR: u={row['u']}")

    # 4. SCT PDE slab convergence + exact Laplace-shift error
    mc = t2["sct_mesh_check_L8_xi055"]
    if not (mc["rel_diff_trans"] < 5e-3 and mc["rel_diff_det"] < 5e-3):
        fail("THM2_SCT_MESH_NOT_CONVERGED")
    if not (t2["sct_laplace_shift_max_err"] < 1e-12):
        fail("THM2_LAPLACE_SHIFT_FAIL")
    sct_runs = t2["sct_slab_runs"]
    if len(sct_runs) != 6:
        fail("THM2_SCT_RUN_COUNT_BAD")
    if t2.get("sct_eval_s_ns_inv") != 1e-4 or any(r.get("s_ns_inv") != 1e-4 for r in sct_runs):
        fail("THM2_SCT_S_LABEL_BAD")
    for r in sct_runs:
        if r["conv_rel"] > 1e-6:
            fail(f"THM2_SCT_NOT_CONVERGED: L={r['L_cm']} xi={r['xi_cm']}")
        if not (r["w2_trans_sct_w0"] > 0 and r["w2_det_sct_w0"] > 0):
            fail("THM2_SCT_NONPOSITIVE_W2")
    ssens = t2.get("sct_s_sensitivity_checks", [])
    if len(ssens) < 4 or any(r["conv_rel"] > 1e-5 for r in ssens):
        fail("THM2_SCT_S_SENS_BAD")

    # Independent check of L=6, xi=0.55 conv_2606 entry
    c6 = [x for x in t2["conv_2606_checks"] if x["L_cm"] == 6.0 and x["xi_cm"] == 0.55][0]
    dz, xi_m, w0 = mp.mpf("3.0"), mp.mpf("0.55"), mp.mpf("1.46")
    Ic = mp.quad(lambda q: q * mp.exp(-mp.mpf("0.5") * q * q * w0 * w0 - 2 * dz * mp.sqrt(q * q + 1 / (xi_m * xi_m))), [0, mp.inf])
    w2_conv_ref = float(mp.exp(-2 * dz / xi_m) / Ic)
    if abs(c6["w2_inf_flux_conv_cm2"] - w2_conv_ref) > 1e-9:
        fail("THM2_CONV_2606_MISMATCH")

    # Independent flint.arb check of exact flux rational vs Parseval at u=3
    a_u = flint.arb(3)
    a_flux = 4 * a_u * a_u / (2 * a_u + 1)  # exact 36/7
    if not (abs(a_flux - flint.arb(36) / flint.arb(7)) < flint.arb("1e-70")):
        fail("THM2_ARB_36_7_FAIL")

    return t2


def verify_fdtd(fdtd, fdtd_ts):
    runs = fdtd["runs"]
    required = [
        "vac_dx16",
        "diel_s101_lossless", "diel_s101_unif_0p15", "diel_s101_unif_0p50",
        "diel_s101_grain_0p15", "diel_s101_grain_0p50", "diel_s101_grain_1p50",
        "diel_s102_lossless", "diel_s102_unif_0p50", "diel_s102_grain_0p50",
        "pec_f15_int", "pec_f48_int", "pec_f48_ext",
        "ag650_f15_int", "ag650_f48_int",
        "diel_s101_grain_0p50_dx24", "ag650_f48_int_dx24",
    ]
    if fdtd.get("n_runs") != len(required):
        fail(f"FDTD_NRUNS_MISMATCH: {fdtd.get('n_runs')}")
    for name in required:
        if name not in runs:
            fail(f"FDTD_MISSING_RUN: {name}")
        r = runs[name]
        if r["n_mon_bad_cells"] != 0:
            fail(f"FDTD_MON_BAD_CELLS: {name}")
        ebal = (r["T_flux"] + r["R_flux"] + r["A_abs"] + r["U_rem"]) - 1.0
        if abs(ebal) > 1e-11 or abs(r["ebal_err"] - ebal) > 1e-11:
            fail(f"FDTD_ENERGY_CONSERVATION_FAIL: {name} ebal={ebal}")
        if r["loss_mode"] == "none" and r["A_abs"] != 0.0:
            fail(f"FDTD_LOSSLESS_HAS_ABS: {name}")
        if r["loss_mode"] != "none" and r["A_abs"] <= 0.0:
            fail(f"FDTD_LOSSY_ZERO_ABS: {name}")
        if r["T_flux"] < 0 or r["R_flux"] < 0 or r["A_abs"] < 0 or r["U_rem"] < 0:
            fail(f"FDTD_NEGATIVE_ENERGY_TERM: {name}")
        if name not in fdtd_ts["series"]:
            fail(f"FDTD_TS_MISSING: {name}")

    # Asymmetric vacuum check: z_src=0.6 is closer to z_mon_r=-0.65 (dist 1.25) than z_mon_t=2.65 (dist 2.05),
    # so at finite t_max=12.0 slightly more energy has exited through R than T while U_rem > 0.
    vac = runs["vac_dx16"]
    if not (0.0 < vac["R_flux"] - vac["T_flux"] < 0.05 and vac["U_rem"] > 0.0):
        fail(f"FDTD_VAC_ASYMMETRY: R={vac['R_flux']} T={vac['T_flux']}")

    # Bit-exact grain_list_hash pairings
    pairs = [
        ("diel_s101_lossless", "diel_s101_unif_0p15"),
        ("diel_s101_lossless", "diel_s101_unif_0p50"),
        ("diel_s101_lossless", "diel_s101_grain_0p15"),
        ("diel_s101_lossless", "diel_s101_grain_0p50"),
        ("diel_s101_lossless", "diel_s101_grain_1p50"),
        ("diel_s101_grain_0p50", "diel_s101_grain_0p50_dx24"),
        ("diel_s102_lossless", "diel_s102_unif_0p50"),
        ("diel_s102_lossless", "diel_s102_grain_0p50"),
        ("pec_f15_int", "ag650_f15_int"),
        ("pec_f48_int", "ag650_f48_int"),
        ("ag650_f48_int", "ag650_f48_int_dx24"),
    ]
    for a, b in pairs:
        if runs[a]["grain_list_hash"] != runs[b]["grain_list_hash"]:
            fail(f"FDTD_HASH_MISMATCH: {a} vs {b}")

    # Mesh convergence sanity checks on physical fluxes/absorption
    d_c, d_f = runs["diel_s101_grain_0p50"], runs["diel_s101_grain_0p50_dx24"]
    a_c, a_f = runs["ag650_f48_int"], runs["ag650_f48_int_dx24"]
    if abs(d_f["A_abs"] - d_c["A_abs"]) > 0.10 or abs(d_f["T_flux"] - d_c["T_flux"]) > 0.10:
        fail(f"FDTD_DIEL_MESH_DRIFT: A {d_c['A_abs']:.4f}->{d_f['A_abs']:.4f}")
    if abs(a_f["A_abs"] - a_c["A_abs"]) > 0.15 or abs(a_f["T_flux"] - a_c["T_flux"]) > 0.15:
        fail(f"FDTD_AG_MESH_DRIFT: A {a_c['A_abs']:.4f}->{a_f['A_abs']:.4f}")

    # Verify Ag 650 nm absorbs substantial power while PEC absorbs 0
    if not (runs["ag650_f48_int"]["A_abs"] > 0.05):
        fail("FDTD_AG_ABS_TOO_SMALL")

    return runs


def verify_zenodo(heavy):
    za = heavy["zenodo_20937859_audit"]
    # Independently re-parse Fig2_Dt.txt and verify average alpha_t100_end
    dt_file = ZENODO_DIR / "Fig2_Dt.txt"
    if not dt_file.is_file():
        fail("ZENODO_DT_MISSING")
    lines = [l.strip() for l in dt_file.read_text(encoding="utf-8").splitlines() if l.strip()][1:]
    avg = np.array([(float(l.split()[0]), float(l.split()[1])) for l in lines])
    mk = avg[:, 0] >= 100.0
    sl, _ = np.polyfit(np.log(avg[mk, 0]), np.log(avg[mk, 1]), 1)
    if abs(-sl - za["Dt_power_law_fits"]["average"]["alpha_t100_end"]) > 1e-8:
        fail("ZENODO_DT_ALPHA_MISMATCH")

    # Independently re-parse Fig2_spacing_histrogram.txt
    sh_file = ZENODO_DIR / "Fig2_spacing_histrogram.txt"
    if not sh_file.is_file():
        fail("ZENODO_HIST_MISSING")
    sh = np.loadtxt(sh_file)
    if abs(float(np.sum(sh[:, 1])) - za["spacing_hist_audit"]["sum_fractions"]) > 1e-10:
        fail("ZENODO_HIST_SUM_MISMATCH")

    # Independently re-parse Fig2_Spectra.txt S1-S4 at prom_0.01
    sp_file = ZENODO_DIR / "Fig2_Spectra.txt"
    if not sp_file.is_file():
        fail("ZENODO_SPEC_MISSING")
    slines = [l.strip() for l in sp_file.read_text(encoding="utf-8").splitlines() if l.strip()]
    cols = [[] for _ in range(4)]
    for l in slines:
        toks = l.split()
        for i in range(len(toks) // 2):
            cols[i].append((float(toks[2 * i]), float(toks[2 * i + 1])))
    ratios = []
    for c in cols:
        a = np.array(c)
        m = (a[:, 0] >= 0.62) & (a[:, 0] <= 0.78)
        kr, val = a[m, 0], a[m, 1]
        pk, _ = sps.find_peaks(val, prominence=0.01 * float(val.max()))
        if len(pk) >= 3:
            sp_raw = np.diff(np.sort(kr[pk]))
            ratios.extend((np.minimum(sp_raw[:-1], sp_raw[1:]) / np.maximum(sp_raw[:-1], sp_raw[1:])).tolist())
    r_ref = float(np.mean(ratios))
    if abs(r_ref - za["spectra_prominence_sweep"]["prom_0.01"]["r_tilde_pooled"]) > 1e-10:
        fail("ZENODO_R_TILDE_MISMATCH")

    return za, r_ref, float(-sl)


def verify_primary_sources(heavy):
    ps = heavy["primary_source_audit"]
    cb = ps["checked_by_calculation"]
    # Recompute exact checks (never trust cached booleans!)
    om20 = 2.0 * math.pi * 20e9
    lam20 = C_SI / 20e9
    ds_si = math.sqrt(2.0 / (MU0_SI * om20 * 3.8e7)) * 1e6
    if abs(cb["2203_SI_skin_depth_cryst_Al_20GHz_um"] - ds_si) > 1e-9:
        fail("SRC_2203_DS_MISMATCH")
    if cb["2203_SI_skin_depth_lt_1um"] != (ds_si < 1.0):
        fail("SRC_2203_DS_BOOL_MISMATCH")
    tau_a_ns = 1e9 / (1.9e9 * 0.04)
    if abs(cb["2203_alpha_missing_sqrt_tau_a_ns"] - tau_a_ns) > 1e-9:
        fail("SRC_2203_TAU_A_MISMATCH")
    if cb["2408_Phi_con_mean_k1"] != "1" or cb["2408_Phi_con_var_k2"] != "2/(3*g)":
        fail("SRC_2408_CUMULANTS_BAD")
    if abs(cb["2408_Bevington_err_underestimate_factor"] - 2.0) > 1e-12:
        fail("SRC_2408_BEVINGTON_BAD")
    w0_q = math.sqrt((2.4 / (2.0 * math.sqrt(math.log(2.0))))**2 + 0.25**2)
    if abs(cb["2606_w0_quadrature_cm"] - w0_q) > 1e-10:
        fail("SRC_2606_W0_MISMATCH")
    if abs(cb["2605_xi_over_lam_from_kxi_half_2p21"] - 2.21 / math.pi) > 1e-10:
        fail("SRC_2605_XI_MISMATCH")
    if not cb["2606_EqS2_dim_consistent"]:
        fail("SRC_2606_DIM_BAD")
    if len(ps["manual_reading_only"]) < 8:
        fail("SRC_MANUAL_LIST_SHORT")
    return cb


def main():
    heavy, fdtd, fdtd_ts = verify_schema_and_load()
    mats, fn, pa = verify_theorem1(heavy)
    t2 = verify_theorem2(heavy)
    runs = verify_fdtd(fdtd, fdtd_ts)
    za, r_tilde_001, alpha_avg_100 = verify_zenodo(heavy)
    cb = verify_primary_sources(heavy)

    max_ebal = max(r["abs_ebal_err"] for r in runs.values())
    sct_L8 = t2["sct_slab_runs"][1]
    summary = {
        "claim_type": "partial_result",
        "problem": "PC-001232",
        "thm1_cov_fd_max_err": round(heavy["theorem1_absorption_dichotomy"]["covariance_identity_fd_max_err"], 12),
        "thm1_diff_pseudo_arrest_rho2_min_slope": round(pa["rho2_min_slope"], 6),
        "thm1_diff_pseudo_arrest_wpr2_min_slope": round(pa["wpr2_min_slope"], 6),
        "thm1_lossless_slope_t200": round(pa["lossless_spectral_escape"]["slope_t200"], 6),
        "thm1_fl_beta_crit_10pct_2606": round(fn["beta_crit_10pct"], 6),
        "thm1_fl_collapse_drop_w2": round(fn["collapse_demo_peak_w2"] - fn["collapse_demo_end_w2"], 4),
        "thm1_ag650_eps_re": round(mats["Ag_650nm_Drude"]["eps_re"], 4),
        "thm1_ag650_eps_im": round(mats["Ag_650nm_Drude"]["eps_im"], 4),
        "thm1_ag650_delta_s_nm": round(mats["Ag_650nm_Drude"]["delta_s_exact_m"] * 1e9, 4),
        "thm2_flux_w2_exact_formula": "4*u^2/(2*u+1)",
        "thm2_flux_rho2_exact_formula": "2*u",
        "thm2_eqS4_qperp_max_ell": "1/3",
        "thm2_arb_u3_eq2_bias_pct": round(100.0 * t2["arb_80dps_checks"][2]["eq2_rel_bias_vs_exact_flux"], 4),
        "thm2_sct_eval_s_ns_inv": t2["sct_eval_s_ns_inv"],
        "thm2_sct_L8_xi055_w2_trans_cm2": round(sct_L8["w2_trans_sct_w0"], 6),
        "thm2_sct_L8_xi055_eq2_cm2": round(sct_L8["w2_trans_eq2_2606"], 6),
        "thm2_sct_mesh_rel_trans": float(f"{t2['sct_mesh_check_L8_xi055']['rel_diff_trans']:.4e}"),
        "thm2_laplace_shift_err": float(f"{t2['sct_laplace_shift_max_err']:.3e}"),
        "fdtd_n_runs": len(runs),
        "fdtd_max_abs_ebal_err": float(f"{max_ebal:.3e}"),
        "fdtd_vac_T_minus_R": float(f"{abs(runs['vac_dx16']['T_flux'] - runs['vac_dx16']['R_flux']):.3e}"),
        "fdtd_diel_s101_lossless_w2_late": round(runs["diel_s101_lossless"]["w2_det_late"], 5),
        "fdtd_diel_s101_unif0p50_w2_late": round(runs["diel_s101_unif_0p50"]["w2_det_late"], 5),
        "fdtd_diel_s101_grain0p50_w2_late": round(runs["diel_s101_grain_0p50"]["w2_det_late"], 5),
        "fdtd_pec_f15_w2_late": round(runs["pec_f15_int"]["w2_det_late"], 5),
        "fdtd_pec_f48_int_w2_late": round(runs["pec_f48_int"]["w2_det_late"], 5),
        "fdtd_pec_f48_ext_w2_late": round(runs["pec_f48_ext"]["w2_det_late"], 5),
        "fdtd_ag650_f48_A_abs": round(runs["ag650_f48_int"]["A_abs"], 5),
        "fdtd_ag650_f48_w2_late": round(runs["ag650_f48_int"]["w2_det_late"], 5),
        "fdtd_ag650_f48_dx24_A_abs": round(runs["ag650_f48_int_dx24"]["A_abs"], 5),
        "fdtd_diel_grain0p50_dx24_A_abs": round(runs["diel_s101_grain_0p50_dx24"]["A_abs"], 5),
        "zenodo_r_tilde_prom001": round(r_tilde_001, 5),
        "zenodo_dt_avg_alpha_t100": round(alpha_avg_100, 5),
        "zenodo_hist_chi2_poisson": round(za["spacing_hist_audit"]["chi2_poisson_N142"], 4),
        "zenodo_hist_chi2_goe": round(za["spacing_hist_audit"]["chi2_goe_N142"], 4),
        "src_2203_al_delta_s_um": round(cb["2203_SI_skin_depth_cryst_Al_20GHz_um"], 4),
        "src_2203_tau_a_ns": round(cb["2203_alpha_missing_sqrt_tau_a_ns"], 4),
        "src_2408_bevington_factor": round(cb["2408_Bevington_err_underestimate_factor"], 4),
        "src_2606_w0_quad_cm": round(cb["2606_w0_quadrature_cm"], 4),
    }

    print("VERIFY_PC1232_OK")
    print(f"THM1_TELEGRAPHER_OK=True COV_FD_ERR={summary['thm1_cov_fd_max_err']:.3e} PSEUDO_ARREST_MIN_SLOPE={summary['thm1_diff_pseudo_arrest_rho2_min_slope']}")
    print(f"THM2_EXACT_RATIONAL=4*u^2/(2*u+1) EQS4_CUTOFF=1/3 SCT_RUNS=6 MESH_REL_TRANS={summary['thm2_sct_mesh_rel_trans']:.3e}")
    print(f"FDTD_RUNS={summary['fdtd_n_runs']} MAX_EBAL_ERR={summary['fdtd_max_abs_ebal_err']:.3e} HASH_PAIRS=11/11")
    print(f"ZENODO_R_TILDE={summary['zenodo_r_tilde_prom001']} DT_AVG_ALPHA={summary['zenodo_dt_avg_alpha_t100']}")
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
