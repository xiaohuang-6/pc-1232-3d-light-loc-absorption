#!/usr/bin/env python3
"""Heavy certified symbolic, 80-dps Arb, self-consistent theory (SCT) PDE,
broadband absorption-breakdown, optical feasibility budget, and Zenodo 20937859
reanalysis script for PC-1232.

Run on Slurm CPU compute node.
"""

import json
import math
import pathlib
import sys

if not __debug__:
    raise SystemExit("Refusing to run under python3 -O (assertions disabled).")

import flint
import mpmath as mp
import numpy as np
import scipy.integrate as spi
import scipy.optimize as spo
import scipy.signal as sps
import scipy.special as scsp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
ZENODO_DIR = DATA_DIR / "zenodo_20937859"
OUT_JSON = DATA_DIR / "results_heavy.json"

C_SI = 299792458.0
MU0_SI = 4.0 * math.pi * 1e-7
EPS0_SI = 1.0 / (MU0_SI * C_SI * C_SI)


def theorem1_absorption_dichotomy():
    """Exact proofs & numerical checks for absorption robustness and breakdown."""
    # 1(a) Exact telegrapher eigenvalue shift for uniform sigma/eps = gamma_a
    om0, ga = sp.symbols("omega_0 gamma_a", positive=True)
    # Roots of omega^2 + i*gamma_a*omega - omega_0^2 = 0
    om = sp.Symbol("omega")
    roots = sp.solve(om**2 + sp.I * ga * om - om0**2, om)
    # Check exact closed form
    r_pos = sp.sqrt(om0**2 - ga**2 / 4) - sp.I * ga / 2
    assert sp.simplify(r_pos**2 + sp.I * ga * r_pos - om0**2) == 0

    # Uniform telegrapher 2-mode toy distortion check (demonstrating nonzero O(gamma_a^2/omega_0^2))
    # Two modes with omega_0 = [1.0, 2.5] (normalized to omega_ref=1), distinct spatial widths
    def mode_ratio_telegrapher(g_val, t_val=6.0):
        # E_k(t) = exp(-g t / 2) * sin(sqrt(wk^2 - g^2/4)*t) / sqrt(wk^2 - g^2/4)
        w1, w2 = 1.0, 2.5
        def amp(w):
            disc = w * w - 0.25 * g_val * g_val
            if disc > 0:
                wd = math.sqrt(disc)
                return math.sin(wd * t_val) / wd
            elif disc == 0:
                return t_val
            else:
                wd = math.sqrt(-disc)
                return math.sinh(wd * t_val) / wd
        a1, a2 = amp(w1), amp(w2)
        # Spatial profiles: mode 1 has width s1=1, mode 2 has width s2=2 (orthogonal 2D radial? Distinct weights)
        p1, p2 = a1 * a1, 0.25 * a2 * a2
        # Mean-squared radius <rho^2> = (p1*1^2 + p2*2^2) / (p1 + p2)
        return (p1 * 1.0 + p2 * 4.0) / (p1 + p2)

    # Check exact zero-loss vs weak/strong uniform loss at t = 5.3 (avoid exact sine zero)
    t_chk = 5.3
    r_0 = mode_ratio_telegrapher(0.0, t_chk)
    r_005 = mode_ratio_telegrapher(0.05, t_chk)
    r_w = mode_ratio_telegrapher(0.1, t_chk)
    r_m = mode_ratio_telegrapher(0.5, t_chk)
    r_over = mode_ratio_telegrapher(2.2, t_chk)  # overdamped mode 1 (2.2 > 2*1.0)!
    # General initial condition contrast: E_k(0) != 0, dE_k/dt(0) = 0 carries linear O(gamma_a/omega_0) term!
    def mode_ratio_telegrapher_cos(g_val, t_val=5.3):
        w1, w2 = 1.0, 2.5
        def amp_cos(w):
            disc = w * w - 0.25 * g_val * g_val
            if disc > 0:
                wd = math.sqrt(disc)
                return math.cos(wd * t_val) + (0.5 * g_val / wd) * math.sin(wd * t_val)
            elif disc == 0:
                return 1.0 + 0.5 * g_val * t_val
            else:
                wd = math.sqrt(-disc)
                return math.cosh(wd * t_val) + (0.5 * g_val / wd) * math.sinh(wd * t_val)
        a1, a2 = amp_cos(w1), amp_cos(w2)
        p1, p2 = a1 * a1, 0.25 * a2 * a2
        return (p1 * 1.0 + p2 * 4.0) / (p1 + p2)

    rc_0 = mode_ratio_telegrapher_cos(0.0, t_chk)
    rc_005 = mode_ratio_telegrapher_cos(0.05, t_chk)
    rc_w = mode_ratio_telegrapher_cos(0.1, t_chk)
    rc_m = mode_ratio_telegrapher_cos(0.5, t_chk)
    rc_over = mode_ratio_telegrapher_cos(2.2, t_chk)

    # 1(b) Exact spectral-filtering covariance identity for broadband diffusive slab
    # I(rho, t) = int d(omega) S(omega) exp(-Gamma(omega) t) / (4 pi D(omega) t) * exp(-rho^2 / (4 D(omega) t))
    # Verify symbolically on a 2-component mixture
    t_s, S1, S2, D1, D2, g1, g2 = sp.symbols("t S1 S2 D1 D2 g1 g2", positive=True)
    w1 = S1 * sp.exp(-g1 * t_s)
    w2 = S2 * sp.exp(-g2 * t_s)
    Z = w1 + w2
    rho2_mix = 4 * t_s * (w1 * D1 + w2 * D2) / Z
    d_rho2_dt = sp.simplify(sp.diff(rho2_mix, t_s))
    mean_D = (w1 * D1 + w2 * D2) / Z
    mean_g = (w1 * g1 + w2 * g2) / Z
    cov_Dg = (w1 * D1 * g1 + w2 * D2 * g2) / Z - mean_D * mean_g
    rhs = sp.simplify(4 * mean_D - 4 * t_s * cov_Dg)
    assert sp.simplify(d_rho2_dt - rhs) == 0, "Covariance identity failed!"

    # Explicit continuous optical band-edge diffusive counterexample:
    # A broadband pulse centered in a higher-D, lossier band (x ~ 0.85) with a 5% tail
    # in a slower, transparent band-edge region (x < 0.45):
    # I(rho, t) = int_0^1 dx S(x) exp(-(ga(x) + lam1(x)) t) / (4 pi D(x) t) exp(-rho^2 / (4 D(x) t))
    L_eff = 20.0
    xs_c = np.linspace(0.0, 1.0, 201)
    D_c = 0.05 + 0.95 * (xs_c ** 2)
    ga_c = 2.8 / (1.0 + np.exp(-20.0 * (xs_c - 0.45)))
    S_c = 0.05 + 0.95 * np.exp(-((xs_c - 0.85) / 0.12) ** 2)
    lam1_c = (math.pi ** 2) * D_c / (L_eff ** 2)
    Gam_c = ga_c + lam1_c
    wt_trap = S_c.copy()
    wt_trap[0] *= 0.5
    wt_trap[-1] *= 0.5
    inv_Dsum = 1.0 / (D_c[:, None] + D_c[None, :])

    def spec_eval(tv, G_arr):
        w = wt_trap * np.exp(-G_arr * tv)
        Z_v = float(np.sum(w))
        p = w / Z_v
        mD = float(np.sum(p * D_c))
        mG = float(np.sum(p * G_arr))
        covDG = float(np.sum(p * D_c * G_arr) - mD * mG)
        covDga = float(np.sum(p * D_c * ga_c) - mD * float(np.sum(p * ga_c)))
        covDl1 = float(np.sum(p * D_c * lam1_c) - mD * float(np.sum(p * lam1_c)))
        r2 = 4.0 * tv * mD
        wpr2 = 2.0 * tv * (Z_v * Z_v) / float(w @ inv_Dsum @ w)
        return r2, 4.0 * mD - 4.0 * tv * covDG, 4.0 * mD, -4.0 * tv * covDga, -4.0 * tv * covDl1, wpr2

    ts = np.linspace(0.2, 8.0, 157)
    rho2_vals = []
    wpr2_vals = []
    cov_rhs_err = 0.0
    dt_fd = 1e-5
    for tv in ts:
        r2, dr2_id, _, _, _, wpr2 = spec_eval(float(tv), Gam_c)
        rho2_vals.append(r2)
        wpr2_vals.append(wpr2)
        r2p = spec_eval(float(tv) + dt_fd, Gam_c)[0]
        r2m = spec_eval(float(tv) - dt_fd, Gam_c)[0]
        dr2_fd = (r2p - r2m) / (2.0 * dt_fd)
        cov_rhs_err = max(cov_rhs_err, abs(dr2_fd - dr2_id))

    rho2_arr = np.array(rho2_vals)
    wpr2_arr = np.array(wpr2_vals)
    dr2_arr = np.diff(rho2_arr) / np.diff(ts)
    dwpr2_arr = np.diff(wpr2_arr) / np.diff(ts)
    # True interior local peaks (+ -> - sign change in first difference) and subsequent local troughs (- -> +)
    rho2_pk_cands = [i + 1 for i in range(len(dr2_arr) - 1) if dr2_arr[i] > 0.0 and dr2_arr[i + 1] <= 0.0]
    wpr2_pk_cands = [i + 1 for i in range(len(dwpr2_arr) - 1) if dwpr2_arr[i] > 0.0 and dwpr2_arr[i + 1] <= 0.0]
    rho2_tr_cands = [i + 1 for i in range(len(dr2_arr) - 1) if dr2_arr[i] < 0.0 and dr2_arr[i + 1] >= 0.0]
    wpr2_tr_cands = [i + 1 for i in range(len(dwpr2_arr) - 1) if dwpr2_arr[i] < 0.0 and dwpr2_arr[i + 1] >= 0.0]
    assert rho2_pk_cands and wpr2_pk_cands, "Expected interior local peaks for absorbing counterexample"
    rho2_peak_idx = rho2_pk_cands[0]
    wpr2_peak_idx = wpr2_pk_cands[0]
    rho2_trough_idx = rho2_tr_cands[0]
    wpr2_trough_idx = wpr2_tr_cands[0]
    assert float(np.min(dr2_arr)) < -0.05, f"Expected diffusive pseudo-arrest rollover, got {np.min(dr2_arr)}"
    assert float(np.min(dwpr2_arr)) < -0.05, f"Expected PR diffusive pseudo-arrest rollover, got {np.min(dwpr2_arr)}"
    # Decomposition of absorbing slope at t_min_slope into 4*E[D], -4t*Cov(D,gamma_a), -4t*Cov(D,lambda_1)
    imin_abs = int(np.argmin(dr2_arr))
    t_min_abs = float(0.5 * (ts[imin_abs] + ts[imin_abs + 1]))
    _, sl_abs_tot, sl_abs_4ED, sl_abs_ga, sl_abs_l1, _ = spec_eval(t_min_abs, Gam_c)

    # Lossless baseline (ga = 0) on sampled interval [0.2, 8.0]: strictly increasing there,
    # BUT NOT globally monotone! Longitudinal spectral escape lambda_1(x) = pi^2 D(x) / L_eff^2
    # drives d<rho^2>_0/dt < 0 at intermediate times (e.g. t = 200 -> slope ~ -0.198) before recovering to 4*D_min.
    rho2_lossless = [spec_eval(float(tv), lam1_c)[0] for tv in ts]
    wpr2_lossless = [spec_eval(float(tv), lam1_c)[5] for tv in ts]
    assert np.all(np.diff(rho2_lossless) > 0.0)
    assert np.all(np.diff(wpr2_lossless) > 0.0)

    # Extended lossless spectral-escape audit (t in [0.2, 2000.0])
    _, sl0_200, t4ED_200, _, t_l1_200, wpr0_200 = spec_eval(200.0, lam1_c)
    dt_fd_200 = 1e-4
    sl0_200_fd = (spec_eval(200.0 + dt_fd_200, lam1_c)[0] - spec_eval(200.0 - dt_fd_200, lam1_c)[0]) / (2.0 * dt_fd_200)
    sl0_200_fd_err = abs(sl0_200_fd - sl0_200)
    assert sl0_200_fd_err < 1e-8 and sl0_200 < -0.1, f"Unexpected lossless t=200 slope: {sl0_200}, err={sl0_200_fd_err}"
    ts_ext = np.linspace(0.2, 2000.0, 4001)
    sl0_ext = np.array([spec_eval(float(tv), lam1_c)[1] for tv in ts_ext])
    wpr0_ext = np.array([spec_eval(float(tv), lam1_c)[5] for tv in ts_ext])
    dwpr0_ext = np.diff(wpr0_ext) / np.diff(ts_ext)
    i0_min = int(np.argmin(sl0_ext))
    neg0 = np.where(sl0_ext < 0.0)[0]
    t0_lo = spo.brentq(lambda tv: spec_eval(tv, lam1_c)[1], float(ts_ext[neg0[0] - 1]), float(ts_ext[neg0[0]]))
    t0_hi = spo.brentq(lambda tv: spec_eval(tv, lam1_c)[1], float(ts_ext[neg0[-1]]), float(ts_ext[neg0[-1] + 1]))
    iw0_min = int(np.argmin(dwpr0_ext))
    wneg0 = np.where(dwpr0_ext < 0.0)[0]
    tw0_lo = float(0.5 * (ts_ext[wneg0[0]] + ts_ext[wneg0[0] + 1]))
    tw0_hi = float(0.5 * (ts_ext[wneg0[-1]] + ts_ext[wneg0[-1] + 1]))
    tau_escape_scale = (L_eff ** 2) / ((math.pi ** 2) * (float(D_c.max()) - float(D_c.min())))

    # 1(c) Exact fluorescence / background rational formula for w_meas^2 / w_s^2
    beta, alpha, delta = sp.symbols("beta alpha delta", positive=True)
    ratio_sym = (1 + beta) ** 2 / (1 + alpha * (2 * beta + beta**2))
    deriv0 = sp.simplify(sp.diff(ratio_sym, beta).subs(beta, 0))
    assert deriv0 == 2 * (1 - alpha)
    # Solve ratio_sym = 1 + delta for beta > 0 (assuming 0 < alpha < 1 and 0 < delta < 1/alpha - 1)
    # (1 + b)^2 = (1 + d) (1 + a (2b + b^2))
    # => [1 - a(1+d)] b^2 + 2[1 - a(1+d)] b - d = 0
    # => b^2 + 2b - d / (1 - a(1+d)) = 0 => b = sqrt(1 + d/(1 - a(1+d))) - 1 !
    b_crit_sym = sp.sqrt(1 + delta / (1 - alpha * (1 + delta))) - 1
    assert sp.simplify(ratio_sym.subs(beta, b_crit_sym) - (1 + delta)) == 0
    # Verify numerically against 2D Gaussian + uniform background integral on disk R (A = pi R^2)
    alpha_test = 2.0 * math.pi * (1.46**2) / (45.0**2)  # 2606.04897v1 experimental scale!
    b_10pct = float(b_crit_sym.subs({alpha: alpha_test, delta: 0.10}))
    b_05pct = float(b_crit_sym.subs({alpha: alpha_test, delta: 0.05}))
    # Verify via 2D quadrature on square [-22.5, 22.5]^2 (R large so exp(-R^2/w^2) negligible)
    w_s = 1.46
    A_sq = 45.0**2
    b_bg = b_10pct / A_sq
    gx = np.linspace(-22.5, 22.5, 451)
    wg = np.ones_like(gx); wg[0] = wg[-1] = 0.5
    W2 = np.outer(wg, wg)
    X, Y = np.meshgrid(gx, gx)
    Is = (1.0 / (math.pi * w_s * w_s)) * np.exp(-(X * X + Y * Y) / (w_s * w_s))
    Im = Is + b_bg
    dA_q = (gx[1] - gx[0]) ** 2
    w_meas_num = ((np.sum(W2 * Im) * dA_q) ** 2 / (np.sum(W2 * Im * Im) * dA_q)) / (2.0 * math.pi)
    quad_rel_err = abs(w_meas_num / (w_s * w_s) - 1.10)
    assert quad_rel_err < 1e-4, f"quad_rel_err={quad_rel_err}"

    # Compact local fluorescence collapse counterexample (Sperling 2016 mechanism):
    # Signal w_s = 3.0 decaying with tau_a = 1.0, local fluorescence w_f = 1.0 decaying with tau_f = 4.0
    def pr_two_gauss(P1, w1, P2, w2):
        num = (P1 + P2) ** 2
        den = P1**2 / (2 * math.pi * w1**2) + P2**2 / (2 * math.pi * w2**2) + 2 * P1 * P2 / (math.pi * (w1**2 + w2**2))
        return (num / den) / (2 * math.pi)

    ts_fl = np.linspace(0.0, 10.0, 101)
    # Growing diffusive-like signal w_s(t) = sqrt(1 + 2*t), local fluorescence w_f = 1.2, eps_fl = 0.01
    w2_fl_mix = [pr_two_gauss(math.exp(-tv), math.sqrt(1.0 + 2.0 * tv), 0.01 * math.exp(-tv / 4.0), 1.2) for tv in ts_fl]
    fl_peak_t = float(ts_fl[int(np.argmax(w2_fl_mix))])
    fl_peak_w2 = float(max(w2_fl_mix))
    fl_end_w2 = float(w2_fl_mix[-1])
    assert fl_peak_w2 > fl_end_w2 + 1.0, "Expected non-monotonic fluorescence collapse!"

    # 1(d) Candidate PC-1232 material optical budget (SI constants)
    # Note: dielectric k_ext values are explicitly labeled as representative order-of-magnitude values,
    # NOT single-crystal handbook measurements. Metal Drude parameters are quoted from arXiv:2203.02842v2.
    def drude_props(name, lam_m, sigma0, tau_s, label):
        om_v = 2.0 * math.pi * C_SI / lam_m
        eps = 1.0 + 1j * sigma0 / (om_v * EPS0_SI * (1.0 - 1j * om_v * tau_s))
        nc = eps**0.5
        delta_s_exact = C_SI / (om_v * nc.imag)
        delta_s_lowf = math.sqrt(2.0 / (MU0_SI * om_v * sigma0))
        wp = math.sqrt(sigma0 / (EPS0_SI * tau_s))
        T0 = lam_m / C_SI
        return {
            "name": name, "source_note": label, "lambda_m": lam_m, "omega_rad_s": om_v,
            "T0_s": T0, "sigma0_S_m": sigma0, "tau_s": tau_s,
            "wp_rad_s": wp, "wp_dimless_T0": wp * T0, "gamma_dimless_T0": T0 / tau_s,
            "eps_re": float(eps.real), "eps_im": float(eps.imag),
            "delta_s_exact_m": float(delta_s_exact), "delta_s_lowfreq_m": float(delta_s_lowf),
            "bulk_energy_decay_time_s": float(tau_s) if om_v * tau_s > 1 else None,
            "dynamic_range_120dB_T0_if_10pct_in_metal": float((120.0 / 10.0) * math.log(10.0) * (tau_s / 0.10) / T0) if om_v * tau_s > 1 else None,
        }

    def diel_props(name, lam_m, n_re, k_ext, label):
        om_v = 2.0 * math.pi * C_SI / lam_m
        T0 = lam_m / C_SI
        eps_re = n_re * n_re - k_ext * k_ext
        eps_im = 2.0 * n_re * k_ext
        # Uniform bulk plane-wave intensity decay rate: alpha = 2 * omega * k_ext / c => tau_a = 1 / (c * alpha / n) = n / (2 * omega * k_ext)
        tau_a = n_re / (2.0 * om_v * k_ext)
        L_a_ballistic = C_SI / (2.0 * om_v * k_ext)
        return {
            "name": name, "source_note": label, "lambda_m": lam_m, "T0_s": T0,
            "n_re": n_re, "k_ext_rep": k_ext, "eps_re": eps_re, "eps_im": eps_im,
            "bulk_tau_a_s": tau_a, "bulk_tau_a_in_T0": tau_a / T0,
            "ballistic_L_a_m": L_a_ballistic,
            "dynamic_range_120dB_T0_uniform_bulk": float((120.0 / 10.0) * math.log(10.0) * (tau_a / T0)),
        }

    materials = [
        drude_props("Al_22GHz_cryst", C_SI / 22e9, 3.8e7, 8e-15, "arXiv:2203.02842v2 SI sigma0; tau nominal (omega*tau<<1)"),
        drude_props("Al_22GHz_expt_match", C_SI / 22e9, 3.8e4, 8e-15, "arXiv:2203.02842v2 SI Sec 5.1 effective sigma0"),
        drude_props("Ag_650nm_Drude", 650e-9, 6.1e7, 3.7e-14, "arXiv:2203.02842v2 SI Sec 5.2 (Ordal)"),
        drude_props("Au_1064nm_Drude_ref", 1064e-9, 4.5e7, 1.0e-14, "representative Drude-only reference (omits interband)"),
        diel_props("TiO2_532nm_rep", 532e-9, 2.67, 1e-5, "representative powder extinction k_ext=1e-5 (not handbook)"),
        diel_props("GaP_650nm_rep", 650e-9, 3.30, 1e-4, "representative sub-bandgap extinction k_ext=1e-4"),
        diel_props("Si_1550nm_rep", 1550e-9, 3.48, 1e-6, "representative telecom-NIR extinction k_ext=1e-6"),
        diel_props("Si_1064nm_rep", 1064e-9, 3.55, 1e-4, "representative near-band-edge extinction k_ext=1e-4"),
    ]

    return {
        "telegrapher_root_residual": "0",
        "telegrapher_toy_t5p3": {
            "prep_note": "Impulse-prepared 2-mode toy: E_k(t)=exp(-g*t/2)*sin(wd_k*t)/wd_k, omega_0=[1.0,2.5], squared-amplitude weights [1,0.25], mode widths s=[1.0,2.0], evaluated at t=5.3; quadratic O(gamma_a^2/omega_0^2) scaling holds for the modal frequency shift and this even-in-gamma_a preparation, not for general E(0)!=0 initial conditions.",
            "w2_gamma0": r_0, "w2_gamma0p05": r_005, "w2_gamma0p1": r_w, "w2_gamma0p5": r_m, "w2_overdamped_2p2": r_over,
            "rel_shift_0p05": (r_005 - r_0) / r_0,
            "rel_shift_0p1": (r_w - r_0) / r_0,
            "rel_shift_0p5": (r_m - r_0) / r_0,
            "rel_shift_overdamped": (r_over - r_0) / r_0,
            "sin_ratio_0p05_over_0p1": (r_005 - r_0) / (r_w - r_0),
            "cos_prep_contrast": {
                "prep_note": "Displacement-prepared E_k(0)!=0, dE_k/dt(0)=0 contrast with linear O(gamma_a/omega_0) term.",
                "rho2_gamma0": rc_0,
                "rel_shift_0p05": (rc_005 - rc_0) / rc_0,
                "rel_shift_0p1": (rc_w - rc_0) / rc_0,
                "rel_shift_0p5": (rc_m - rc_0) / rc_0,
                "rel_shift_overdamped": (rc_over - rc_0) / rc_0,
                "ratio_0p05_over_0p1": (rc_005 - rc_0) / (rc_w - rc_0),
            },
        },
        "covariance_identity_symbolic_residual": "0",
        "covariance_identity_fd_max_err": float(cov_rhs_err),
        "diffusive_pseudo_arrest": {
            "sampled_interval": [0.2, 8.0],
            "lossless_sampled_interval": [0.2, 8.0],
            "rho2_t_peak": float(ts[rho2_peak_idx]),
            "rho2_peak": float(rho2_arr[rho2_peak_idx]),
            "rho2_t_trough": float(ts[rho2_trough_idx]),
            "rho2_trough": float(rho2_arr[rho2_trough_idx]),
            "rho2_t_end": float(ts[-1]),
            "rho2_end": float(rho2_arr[-1]),
            "rho2_min_slope": float(np.min(dr2_arr)),
            "rho2_t_min_slope": t_min_abs,
            "wpr2_t_peak": float(ts[wpr2_peak_idx]),
            "wpr2_peak": float(wpr2_arr[wpr2_peak_idx]),
            "wpr2_t_trough": float(ts[wpr2_trough_idx]),
            "wpr2_trough": float(wpr2_arr[wpr2_trough_idx]),
            "wpr2_end": float(wpr2_arr[-1]),
            "wpr2_min_slope": float(np.min(dwpr2_arr)),
            "abs_slope_decomposition_at_min": {
                "t": t_min_abs,
                "total_slope": sl_abs_tot,
                "term_4E_D": sl_abs_4ED,
                "term_neg4t_cov_D_gamma_a": sl_abs_ga,
                "term_neg4t_cov_D_lambda1": sl_abs_l1,
            },
            "lossless_rho2_min_slope": float(np.min(np.diff(rho2_lossless) / np.diff(ts))),
            "lossless_wpr2_min_slope": float(np.min(np.diff(wpr2_lossless) / np.diff(ts))),
            "lossless_spectral_escape": {
                "extended_interval": [0.2, 2000.0],
                "tau_escape_scale": float(tau_escape_scale),
                "asymptotic_4Dmin": float(4.0 * D_c.min()),
                "slope_t200": float(sl0_200),
                "slope_t200_fd_err": float(sl0_200_fd_err),
                "term_4E_D_t200": float(t4ED_200),
                "term_neg4t_cov_D_lambda1_t200": float(t_l1_200),
                "wpr2_t200": float(wpr0_200),
                "rho2_min_slope_ext": float(sl0_ext[i0_min]),
                "rho2_t_min_slope_ext": float(ts_ext[i0_min]),
                "rho2_neg_t_start": float(t0_lo),
                "rho2_neg_t_end": float(t0_hi),
                "rho2_slope_t1000": float(spec_eval(1000.0, lam1_c)[1]),
                "rho2_slope_t2000": float(spec_eval(2000.0, lam1_c)[1]),
                "wpr2_min_slope_ext": float(dwpr0_ext[iw0_min]),
                "wpr2_t_min_slope_ext": float(0.5 * (ts_ext[iw0_min] + ts_ext[iw0_min + 1])),
                "wpr2_neg_t_start": tw0_lo,
                "wpr2_neg_t_end": tw0_hi,
            },
        },
        "fluorescence_noise_theorem": {
            "alpha_2606": alpha_test,
            "beta_crit_5pct": b_05pct,
            "beta_crit_10pct": b_10pct,
            "quad_rel_err_at_10pct": float(quad_rel_err),
            "deriv_at_0_formula": "2*(1-alpha)",
            "collapse_demo_peak_t": fl_peak_t,
            "collapse_demo_peak_w2": fl_peak_w2,
            "collapse_demo_end_w2": fl_end_w2,
        },
        "optical_material_budget": materials,
    }


def _gauss_convolve_radial(r_grid, I_func, w0):
    """Exact radial Gaussian convolution via modified Bessel I0:
    (G * I)(rho) = (1 / (pi w0^2)) int_0^inf 2pi r dr I(r) exp(-(rho^2 + r^2)/w0^2) I0(2 rho r / w0^2)
    Using exponentially scaled i0e to prevent overflow!
    """
    dr = r_grid[1] - r_grid[0]
    w_r = np.ones_like(r_grid)
    w_r[0] = w_r[-1] = 0.5
    I_r = I_func(r_grid)
    out = np.zeros_like(r_grid)
    pref = 2.0 / (w0 * w0)
    for idx, rho in enumerate(r_grid):
        arg = 2.0 * rho * r_grid / (w0 * w0)
        ker = np.exp(-((rho - r_grid) ** 2) / (w0 * w0)) * scsp.i0e(arg)
        out[idx] = pref * float(np.sum(w_r * r_grid * I_r * ker) * dr)
    return out


def _pr_w2_radial(r_grid, I_r):
    dr = r_grid[1] - r_grid[0]
    w_r = np.ones_like(r_grid)
    w_r[0] = w_r[-1] = 0.5
    s1 = float(np.sum(w_r * r_grid * I_r) * dr) * 2.0 * math.pi
    s2 = float(np.sum(w_r * r_grid * I_r * I_r) * dr) * 2.0 * math.pi
    s_rho2 = float(np.sum(w_r * (r_grid ** 3) * I_r) * dr) * 2.0 * math.pi
    return (s1 * s1 / s2) / (2.0 * math.pi), s_rho2 / s1


def solve_sct_slab(L_cm, z_src_cm, xi_cm, f_ghz=22.0, w0_cm=1.46, z_det_from_back=1.5,
                   Nz=121, Nq=48, tau_a_ns=None, s_val=1e-4, max_it=250):
    """Solve 1D-slab self-consistent theory (arXiv:2606.04897v1 Eqs. (S1),(S2),(S5)
    with Cobus 2018 arXiv:1810.06945 transverse cutoff q_perp^max = 1/(3*ell))
    in the localized regime (D(z, Omega) = -i*Omega*xi_loc(z)^2 at Omega -> 0!).

    Wait: exact localized-limit reduction of Eqs. (S1)-(S2)-(S5) as Omega -> 0:
      Let d(z) = lim_{Omega->0} D(z, Omega) / (-i Omega) = xi_loc(z)^2 > 0!
      Eq. (S1) becomes:  [1 - d_z( d(z) d_z ) + d(z) q_perp^2] c(q_perp, z, z') = delta(z - z')
      where c = lim_{Omega->0} (-i Omega) C!
      And Eq. (S2) becomes:  1/d(z) = (12 pi / (k^2 ell)) * (1/(2 pi)) int_0^{q_perp^max} dq_perp q_perp c(q_perp, z, z)
                                     = (6 / (k^2 ell)) int_0^{q_perp^max} dq_perp q_perp c(q_perp, z, z)!
      And BC Eq. (S5) becomes: [c +/- z_0 * (-i Omega) d(z)/D_B * d_z c]_{0,L} = 0 => c(0) = c(L) = 0
      (Dirichlet! Wait: because D(z, Omega) ~ -i Omega d(z) -> 0 as Omega -> 0, the Robin extrapolation
      length z_0 D(z,Omega)/D_B vanishes identically at Omega -> 0 in the deep localized limit!
      Check: with finite Omega, we keep Robin BC AND verify convergence to Dirichlet as Omega -> 0!).
    """
    c_cm_ns = C_SI * 1e2 * 1e-9  # 29.9792458 cm/ns
    k = 2.0 * math.pi * f_ghz / c_cm_ns  # cm^-1
    # Invert Eq. (S4) xi = 6*ell*(k*ell)^2 / (1 - (k*ell)^4) for ell (with k*ell < 1)
    def eq_s4(ell):
        kl = k * ell
        return 6.0 * ell * kl * kl / (1.0 - kl**4) - xi_cm
    ell_lo = 1e-6 / k
    ell_hi = (1.0 - 1e-6) / k
    ell = spo.brentq(eq_s4, ell_lo, ell_hi)
    kl = k * ell
    q_max = 1.0 / (3.0 * ell)  # exact transverse cutoff of Cobus 2018 for (kl)_c = 1, l_B* = l
    pref_sc = 6.0 / (k * k * ell)
    # Check infinite-medium self-consistency at this exact (k, ell, q_max):
    # 1 = pref_sc * int_0^{q_max} q dq * 1/(2 d_inf sqrt(1/d_inf + q^2)) = (3/(k^2 ell)) [sqrt(1/xi^2 + q_max^2) - 1/xi]
    inf_res = (3.0 / (k * k * ell)) * (math.sqrt(1.0 / (xi_cm * xi_cm) + q_max * q_max) - 1.0 / xi_cm) - 1.0
    assert abs(inf_res) < 1e-12, f"SCT inf_res={inf_res}"

    # 1D grid on [0, L]
    z = np.linspace(0.0, L_cm, Nz)
    hz = z[1] - z[0]
    # Gauss-Legendre quadrature on [0, q_max]
    xg, wg = np.polynomial.legendre.leggauss(Nq)
    q_nodes = 0.5 * q_max * (xg + 1.0)
    q_weights = 0.5 * q_max * wg

    # Note: for a finite slab, c(q, z, z) satisfies [1 - d_z(d d_z) + d q^2] c = delta(z - z')
    # with c = 0 at z = 0, L (exact Omega -> 0 localized limit of Robin BC Eq. (S5)!).
    # Note: the position-dependent d(z) is a property of the slab, symmetric about z = L/2,
    # independent of the source position z'!
    # Interior nodes: 1 .. Nz-2 (M = Nz - 2)
    M = Nz - 2
    d = np.full(Nz, xi_cm * xi_cm)

    def build_matrix_and_diag(d_arr, q_val):
        # Conservative finite-volume discretization of 1 - d_z(d d_z) + d q^2 on interior nodes
        d_half = 0.5 * (d_arr[:-1] + d_arr[1:])  # len Nz-1
        main = 1.0 + d_arr[1:-1] * (q_val * q_val) + (d_half[:-1] + d_half[1:]) / (hz * hz)
        sub = -d_half[1:-1] / (hz * hz)
        A = np.diag(main) + np.diag(sub, -1) + np.diag(sub, 1)
        return A, d_half

    # Self-consistent iteration for d(z) (damped fixed-point)
    # Note: at z=0, L, c=0 so d(z) diverges near boundaries unless capped at the bare/diffusion value;
    # physically, c(z,z) vanishes at z=0, L so the exact Omega -> 0 iteration gives d(z) -> inf at the walls!
    # That is the well-known surface-layer effect in 1D slab SCT! We solve with exact Omega -> 0 fixed point
    # capped smoothly at D_B / |Omega_reg| (using small dimensionless omega_reg = |Omega| * xi^2 / D_B)
    # Wait: let's solve the EXACT finite-Omega Eq. (S1)-(S2)-(S5) directly at tiny real s = -i*Omega > 0!
    D_B = c_cm_ns * ell / 3.0
    z0 = (2.0 / 3.0) * ell
    s_vals = [float(s_val)]  # fixed real Laplace frequency s = -i*Omega (ns^-1)
    s = s_vals[0]
    if tau_a_ns is not None:
        # Check exact shift theorem: at fixed s_eff = s + 1/tau_a, C_a(Omega) = C_0(Omega + i/tau_a)!
        s_eff = s + 1.0 / tau_a_ns
    else:
        s_eff = s

    # Actually solve the exact static-limit coupled PDE at s = s_eff:
    #   [s - d_z(D d_z) + D q^2] C = delta(z - z')
    #   [C +/- z_0 (D/D_B) d_z C]_{0,L} = 0
    #   1/D(z) = 1/D_B + (6 / (k^2 ell)) int_0^{q_max} q dq C(q, z, z)
    # Notice for s = 1e-4, D_bulk ~ s * xi^2 ~ 3e-5, while near walls D -> D_B ~ 0.1!
    D_arr = np.full(Nz, max(s * xi_cm * xi_cm, 1e-5))
    # Also compute uniform-loss shifted check at s_check = 1e-4

    def solve_slab_D(s_par, max_it=250):
        D = np.full(Nz, s_par * xi_cm * xi_cm)
        D[0] = D_B
        D[-1] = D_B
        for it in range(max_it):
            D_h = 0.5 * (D[:-1] + D[1:])
            inv_D_new = np.full(Nz, 1.0 / D_B)
            # Finite-volume matrix on ALL Nz nodes with exact Robin BC Eq. (S5):
            # At z=0: flux -D d_z C = -(D_B / z0) C  (outward flux = +D_B/z0 * C)
            # At z=L: flux -D d_z C = +(D_B / z0) C
            # Cell widths: hz/2 at endpoints, hz in interior
            inv_w = np.full(Nz, 1.0 / hz)
            inv_w[0] = 2.0 / hz
            inv_w[-1] = 2.0 / hz
            # For each q_node, invert symmetric positive-definite Nz x Nz matrix
            C_diag_int = np.zeros(Nz)
            for qv, qw in zip(q_nodes, q_weights):
                # Multiply equation by cell width w_i so operator is symmetric!
                w_cell = np.full(Nz, hz)
                w_cell[0] = 0.5 * hz
                w_cell[-1] = 0.5 * hz
                main = w_cell * (s_par + D * qv * qv)
                main[:-1] += D_h / hz
                main[1:] += D_h / hz
                main[0] += D_B / z0
                main[-1] += D_B / z0
                off = -D_h / hz
                A = np.diag(main) + np.diag(off, -1) + np.diag(off, 1)
                Ainv = np.linalg.inv(A)
                C_diag_int += qw * qv * np.diag(Ainv)
            inv_D_new = (1.0 / D_B) + pref_sc * C_diag_int
            D_new = 1.0 / inv_D_new
            rel = float(np.max(np.abs(D_new - D) / (D + 1e-18)))
            D = 0.5 * D + 0.5 * D_new
            if rel < 1e-8:
                return D, it + 1, rel
        return D, max_it, float(np.max(np.abs(D_new - D) / (D + 1e-18)))

    D_sol, n_it, conv_rel = solve_slab_D(s_eff, max_it=max_it)
    # Solve for source at z' = z_src_cm across dense transverse q grid to Hankel-transform to rho!
    z_idx_src = int(np.argmin(np.abs(z - z_src_cm)))
    z_src_actual = float(z[z_idx_src])
    z_det_actual_pos = L_cm - z_det_from_back
    z_idx_det = int(np.argmin(np.abs(z - z_det_actual_pos)))
    z_det_actual = float(z[z_idx_det])

    # Exact radial profile at z = L (flux T(q) = (D_B / z0) * C(q, L, z')) and at z = z_det (C(q, z_det, z'))
    # Using Gauss-Legendre Hankel transform on [0, q_lim] with q_lim = 12 / xi (well converged!)
    q_lim = 14.0 / xi_cm
    Nqh = 180
    xqh, wqh = np.polynomial.legendre.leggauss(Nqh)
    qh = 0.5 * q_lim * (xqh + 1.0)
    dqh = 0.5 * q_lim * wqh

    D_h = 0.5 * (D_sol[:-1] + D_sol[1:])
    w_cell = np.full(Nz, hz)
    w_cell[0] = 0.5 * hz
    w_cell[-1] = 0.5 * hz
    rhs = np.zeros(Nz)
    rhs[z_idx_src] = 1.0
    T_q = np.zeros(Nqh)
    Cdet_q = np.zeros(Nqh)
    off = -D_h / hz
    for iq, qv in enumerate(qh):
        main = w_cell * (s_eff + D_sol * qv * qv)
        main[:-1] += D_h / hz
        main[1:] += D_h / hz
        main[0] += D_B / z0
        main[-1] += D_B / z0
        A = np.diag(main) + np.diag(off, -1) + np.diag(off, 1)
        sol = np.linalg.solve(A, rhs)
        # Flux out at z=L via exact Robin BC: -D d_z C|_L = (D_B / z0) * C(L)
        T_q[iq] = (D_B / z0) * sol[-1]
        Cdet_q[iq] = sol[z_idx_det]

    # Exact Gaussian-convolved PR width DIRECTLY in Fourier space (Parseval!! ZERO real-space truncation error!):
    #   I_w0(q) = exp(-q^2 w0^2 / 4) * I(q)
    #   int I_w0(rho) d^2rho = I_w0(q=0) = I(0)
    #   int I_w0(rho)^2 d^2rho = (1/(2pi)) int_0^inf q dq |I_w0(q)|^2 = (1/(2pi)) int_0^inf q dq exp(-q^2 w0^2 / 2) |I(q)|^2
    #   Therefore:  w_inf^2 = PR / (2pi) = I(0)^2 / int_0^inf q dq exp(-q^2 w0^2 / 2) |I(q)|^2  !!
    # CHECK for Gaussian I(rho) = exp(-rho^2/w^2): I(q) = pi w^2 exp(-q^2 w^2 / 4),
    #   I(0)^2 = pi^2 w^4; int q dq exp(-q^2(w^2+w0^2)/2) pi^2 w^4 = pi^2 w^4 / (w^2 + w0^2)
    #   => w_inf^2 = w^2 + w0^2 !! EXACT!
    def w2_from_q(Iq, w0_val):
        I0 = float(Iq[0])  # extrapolate linearly to q=0 from first 2 nodes
        slope = (Iq[1] - Iq[0]) / (qh[1]**2 - qh[0]**2)
        I0 = float(Iq[0] - slope * qh[0]**2)
        denom = float(np.sum(dqh * qh * np.exp(-0.5 * qh * qh * w0_val * w0_val) * (Iq * Iq)))
        return (I0 * I0) / denom

    # Also exact second moment <rho^2> = -4 * [dI/d(q^2)]_{q=0} / I(0)
    def rho2_from_q(Iq, w0_val):
        I0 = float(Iq[0] - (Iq[1] - Iq[0]) / (qh[1]**2 - qh[0]**2) * qh[0]**2)
        dI_dq2 = float((Iq[1] - Iq[0]) / (qh[1]**2 - qh[0]**2))
        return w0_val * w0_val - 4.0 * dI_dq2 / I0

    w2_trans_w0 = w2_from_q(T_q, w0_cm)
    w2_trans_0 = w2_from_q(T_q, 0.0)
    w2_det_w0 = w2_from_q(Cdet_q, w0_cm)
    rho2_trans_w0 = rho2_from_q(T_q, w0_cm)
    rho2_det_w0 = rho2_from_q(Cdet_q, w0_cm)

    # Compare with exact infinite-medium (Theorem 2) and arXiv:2606.04897v1 Eqs. (2)/(S11)/(S12)
    dz_t = L_cm - z_src_actual
    dz_d = z_det_actual - z_src_actual
    eq2_val = w0_cm**2 + 2.0 * dz_t * xi_cm * (1.0 - xi_cm / (4.0 * dz_t))
    eqS12_val = w0_cm**2 + 2.0 * dz_d * xi_cm * (1.0 + xi_cm / (2.0 * dz_d))
    thm2_flux_0 = 4.0 * dz_t * dz_t * xi_cm / (2.0 * dz_t + xi_cm)
    thm2_flux_add = w0_cm**2 + thm2_flux_0
    # Exact Parseval Gaussian-convolved infinite-medium flux & interior!
    # T_inf(q) = exp(-dz * sqrt(q^2 + xi^-2)), C_inf(q) = exp(-dz * sqrt(q^2 + xi^-2)) / (2 sqrt(q^2 + xi^-2))
    T_inf_q = np.exp(-dz_t * np.sqrt(qh * qh + 1.0 / (xi_cm * xi_cm)))
    C_inf_q = np.exp(-dz_d * np.sqrt(qh * qh + 1.0 / (xi_cm * xi_cm))) / np.sqrt(qh * qh + 1.0 / (xi_cm * xi_cm))
    thm2_flux_conv_w0 = w2_from_q(T_inf_q, w0_cm)
    thm2_int_conv_w0 = w2_from_q(C_inf_q, w0_cm)

    return {
        "L_cm": L_cm, "z_src_cm": z_src_actual, "z_det_cm": z_det_actual, "xi_cm": xi_cm,
        "ell_cm": ell, "kl": kl, "D_B_cm2_ns": D_B, "s_ns_inv": s_eff,
        "D_mid_over_s_xi2": float(D_sol[Nz // 2] / (s_eff * xi_cm * xi_cm)),
        "D_wall_over_DB": float(D_sol[0] / D_B),
        "n_iter": n_it, "conv_rel": conv_rel,
        "w2_trans_sct_w0": w2_trans_w0,
        "w2_trans_sct_w0_zero": w2_trans_0,
        "w2_trans_eq2_2606": eq2_val,
        "w2_trans_thm2_exact_inf_conv": thm2_flux_conv_w0,
        "w2_trans_thm2_add": thm2_flux_add,
        "w2_trans_thm2_0": thm2_flux_0,
        "rho2_trans_sct_w0": rho2_trans_w0,
        "w2_det_sct_w0": w2_det_w0,
        "w2_det_eqS12_2606": eqS12_val,
        "w2_det_thm2_exact_inf_conv": thm2_int_conv_w0,
        "rho2_det_sct_w0": rho2_det_w0,
    }


def theorem2_sct_identities():
    """Exact SymPy proofs, 80-dps Arb certificates, and full 1D-slab SCT PDE audit."""
    # Exact SymPy proofs for Theorem 2
    u, s = sp.symbols("u s", positive=True)
    num_flux = sp.simplify(u * sp.integrate((1 / s + 1 / s**2) * sp.exp(-s), (s, u, sp.oo)))
    assert num_flux == sp.exp(-u)
    rho2_flux = sp.simplify(u * sp.integrate((s**2 - u**2) * (1 / s + 1 / s**2) * sp.exp(-s), (s, u, sp.oo)) / num_flux)
    assert sp.simplify(rho2_flux - 2 * u) == 0

    den_flux = sp.simplify(u**2 * sp.integrate((1 / s**3 + 2 / s**4 + 1 / s**5) * sp.exp(-2 * s), (s, u, sp.oo)))
    w2_flux_rat = sp.simplify(sp.exp(-2 * u) / den_flux)
    assert sp.simplify(w2_flux_rat - 4 * u**2 / (2 * u + 1)) == 0

    num_int = sp.integrate(sp.exp(-s), (s, u, sp.oo))
    rho2_int = sp.simplify(sp.integrate((s**2 - u**2) * sp.exp(-s), (s, u, sp.oo)) / num_int)
    assert sp.simplify(rho2_int - (2 * u + 2)) == 0

    # Exact Cobus 2018 transverse-cutoff derivation of arXiv:2606.04897v1 Eq. (S4)
    k, ell, xi_sym, qp, qz = sp.symbols("k ell xi q_p q_z", positive=True)
    qmax = 1 / (3 * ell)
    # 1/(2pi)^2 int_{-inf}^{inf} dq_z int_0^{qmax} qp dqp / (qp^2 + qz^2 + xi^-2)
    I_qz = sp.integrate(1 / (qp**2 + qz**2 + 1 / xi_sym**2), (qz, -sp.oo, sp.oo)) / (2 * sp.pi)
    I_qp = sp.simplify(sp.integrate(qp * I_qz, (qp, 0, qmax)) / (2 * sp.pi))
    sc_eq = sp.Eq((12 * sp.pi / (k**2 * ell)) * I_qp, 1)
    xi_sol = sp.solve(sc_eq, xi_sym)
    # Check it matches 6*ell*(k*ell)^2 / (1 - (k*ell)^4)
    expected_s4 = 6 * ell * (k * ell)**2 / (1 - (k * ell)**4)
    assert any(sp.simplify(sol - expected_s4) == 0 for sol in xi_sol), f"Got {xi_sol}"

    # 80-dps Arb / mpmath certificate at u = 3, 5, 10, 20 and exact 2D Hankel/Parseval check
    # Check exact flux integral in Fourier space: T(q) = exp(-u * sqrt(1 + (q*xi)^2))
    # Parseval: w_inf_flux^2 / xi^2 = exp(-2u) / int_0^inf q dq exp(-2 u sqrt(1 + q^2))
    arb_checks = []
    for uv in [1, 2, 3, 5, 10, 20]:
        u_m = mp.mpf(uv)
        # Flux Parseval
        I_f = mp.quad(lambda q: q * mp.exp(-2 * u_m * mp.sqrt(1 + q * q)), [0, mp.inf])
        w2_f_num = mp.exp(-2 * u_m) / I_f
        w2_f_exact = 4 * u_m * u_m / (2 * u_m + 1)
        err_f = abs(w2_f_num - w2_f_exact)
        assert err_f < mp.mpf("1e-60"), f"u={uv} err_f={err_f}"

        # Interior Parseval
        I_i = mp.quad(lambda q: q * mp.exp(-2 * u_m * mp.sqrt(1 + q * q)) / (1 + q * q), [0, mp.inf])
        w2_i_num = mp.exp(-2 * u_m) / I_i
        w2_i_exact = mp.exp(-2 * u_m) / mp.expint(1, 2 * u_m)
        err_i = abs(w2_i_num - w2_i_exact)
        assert err_i < mp.mpf("1e-60"), f"u={uv} err_i={err_i}"
        # Jensen bounds: 2u < w2_i < 2u + 1
        assert 2 * u_m < w2_i_exact < 2 * u_m + 1

        # Compare Eq. (2) [2u(1 - 1/(4u))] and Eq. (S12) [2u(1 + 1/(2u))]
        eq2_r = 2 * u_m * (1 - 1 / (4 * u_m))
        eqS12_r = 2 * u_m * (1 + 1 / (2 * u_m))
        arb_checks.append({
            "u": uv,
            "w2_flux_exact_over_xi2": mp.nstr(w2_f_exact, 20),
            "w2_flux_parseval_err": mp.nstr(err_f, 4),
            "eq2_over_xi2": mp.nstr(eq2_r, 12),
            "eq2_rel_bias_vs_exact_flux": float((eq2_r - w2_f_exact) / w2_f_exact),
            "w2_int_exact_over_xi2": mp.nstr(w2_i_exact, 20),
            "w2_int_parseval_err": mp.nstr(err_i, 4),
            "eqS12_over_xi2": mp.nstr(eqS12_r, 12),
            "eqS12_rel_bias_vs_exact_int": float((eqS12_r - w2_i_exact) / w2_i_exact),
        })

    # Full Gaussian-convolved exact Parseval check at arXiv:2606.04897v1 experimental parameters!
    # z' = 3 cm, L = 6, 8, 10 cm, w_0 = 1.46 cm, xi = 0.55 cm (and 1.0 cm simulation!)
    # Check non-additivity of w_0^2 in PR/(2pi)!
    conv_checks = []
    for L_cm, xi_cm in [(6.0, 0.55), (8.0, 0.55), (10.0, 0.55), (6.0, 1.0), (8.0, 1.0), (10.0, 1.0), (12.0, 1.0)]:
        dz = mp.mpf(L_cm - 3.0)
        xi_m = mp.mpf(xi_cm)
        w0 = mp.mpf("1.46")
        I_c = mp.quad(lambda q: q * mp.exp(-mp.mpf("0.5") * q * q * w0 * w0 - 2 * dz * mp.sqrt(q * q + 1 / (xi_m * xi_m))), [0, mp.inf])
        w2_conv = mp.exp(-2 * dz / xi_m) / I_c
        w2_add_exact = w0 * w0 + 4 * dz * dz * xi_m / (2 * dz + xi_m)
        w2_eq2 = w0 * w0 + 2 * dz * xi_m * (1 - xi_m / (4 * dz))
        # Exact <rho^2> IS strictly additive: w0^2 + 2*dz*xi
        rho2_add = w0 * w0 + 2 * dz * xi_m
        conv_checks.append({
            "L_cm": L_cm, "dz_cm": float(dz), "xi_cm": xi_cm,
            "w2_inf_flux_conv_cm2": float(w2_conv),
            "w2_add_thm2_cm2": float(w2_add_exact),
            "w2_eq2_2606_cm2": float(w2_eq2),
            "rho2_exact_cm2": float(rho2_add),
            "eq2_minus_conv_pct": float(100.0 * (w2_eq2 - w2_conv) / w2_conv),
            "add_minus_conv_pct": float(100.0 * (w2_add_exact - w2_conv) / w2_conv),
        })

    # Full 1D-slab numerical SCT PDE solves (uniform physical spacing hz = 0.05 cm so z'=3.0 and z_det=L-1.5 land EXACTLY on grid nodes!)
    sct_runs = []
    for L_cm, xi_cm in [(6.0, 0.55), (8.0, 0.55), (10.0, 0.55), (6.0, 1.0), (8.0, 1.0), (10.0, 1.0)]:
        nz_exact = int(round(L_cm / 0.05)) + 1
        sct_runs.append(solve_sct_slab(L_cm, 3.0, xi_cm, f_ghz=22.0, w0_cm=1.46, z_det_from_back=1.5, Nz=nz_exact, Nq=48))
    # Verify grid convergence at L=8, xi=0.55 (hz=0.05 cm Nz=161 vs hz=1/30 cm Nz=241, both hitting exact z'=3.0 and z_det=6.5!)
    sct_fine = solve_sct_slab(8.0, 3.0, 0.55, f_ghz=22.0, w0_cm=1.46, z_det_from_back=1.5, Nz=241, Nq=64)
    sct_ref = sct_runs[1]
    assert abs(sct_ref["z_det_cm"] - 6.5) < 1e-12 and abs(sct_fine["z_det_cm"] - 6.5) < 1e-12
    mesh_rel_trans = abs(sct_fine["w2_trans_sct_w0"] - sct_ref["w2_trans_sct_w0"]) / sct_ref["w2_trans_sct_w0"]
    mesh_rel_det = abs(sct_fine["w2_det_sct_w0"] - sct_ref["w2_det_sct_w0"]) / sct_ref["w2_det_sct_w0"]
    assert mesh_rel_trans < 5e-3 and mesh_rel_det < 5e-3, f"SCT mesh err: {mesh_rel_trans}, {mesh_rel_det}"

    # Compare lossless quasi-static s=1e-4 vs stationary absorbing s_eff = 1e-4 + 1/13.16 (tau_a = 13.16 ns)
    sct_stat_abs = solve_sct_slab(8.0, 3.0, 0.55, f_ghz=22.0, w0_cm=1.46, z_det_from_back=1.5, Nz=161, Nq=48, tau_a_ns=13.1578947)
    # Fixed-s sensitivity check (illustrates that s=1e-4 ns^-1 is NOT universally in an s->0+ plateau, especially at xi=1.0 cm)
    sct_s_sens = []
    for L_s, xi_s, s_test in [(8.0, 0.55, 1e-3), (8.0, 0.55, 1e-5), (6.0, 1.0, 1e-3), (6.0, 1.0, 1e-5)]:
        nz_s = int(round(L_s / 0.05)) + 1
        r_s = solve_sct_slab(L_s, 3.0, xi_s, f_ghz=22.0, w0_cm=1.46, z_det_from_back=1.5,
                             Nz=nz_s, Nq=48, s_val=s_test, max_it=450)
        sct_s_sens.append({
            "L_cm": L_s, "xi_cm": xi_s, "s_ns_inv": s_test,
            "D_mid_over_s_xi2": r_s["D_mid_over_s_xi2"],
            "w2_trans_sct_w0": r_s["w2_trans_sct_w0"],
            "w2_det_sct_w0": r_s["w2_det_sct_w0"],
            "n_iter": r_s["n_iter"], "conv_rel": r_s["conv_rel"],
        })
    # Verify exact Laplace-shift identity on dynamic diffusive Green's function:
    # C_a(q, s) = C_0(q, s + ga) => C_a(q, t) = exp(-ga*t) C_0(q, t), so PR_a(t) == PR_0(t) identically!
    ga_sh = mp.mpf("0.3")
    t_sh = mp.mpf("2.5")
    D_sh = mp.mpf("0.85")
    q_chk = [mp.mpf("0.2"), mp.mpf("0.7"), mp.mpf("1.3")]
    shift_max_err = max(
        float(abs(mp.invertlaplace(lambda sv: 1 / (sv + ga_sh + D_sh * qv**2), t_sh, method="stehfest")
                  - mp.exp(-ga_sh * t_sh) * mp.invertlaplace(lambda sv: 1 / (sv + D_sh * qv**2), t_sh, method="stehfest")))
        for qv in q_chk
    )
    assert shift_max_err < 1e-12, f"shift_max_err={shift_max_err}"

    c_cm_ns = C_SI * 1e2 * 1e-9
    k_22 = 2.0 * math.pi * 22.0 / c_cm_ns
    ell_055 = spo.brentq(lambda e: 6 * e * (k_22 * e)**2 / (1 - (k_22 * e)**4) - 0.55, 1e-6 / k_22, (1 - 1e-6) / k_22)
    D_B_22 = c_cm_ns * ell_055 / 3.0
    tau_a_al = 1.0 / (1.9e9 * 0.04) * 1e9  # 13.15789 ns from 2203.02842v2 SI Sec 5.1!
    L_abs_cm = math.sqrt(D_B_22 * tau_a_al)

    return {
        "sympy_exact_flux_norm": "exp(-u)",
        "sympy_exact_flux_rho2_over_xi2": "2*u",
        "sympy_exact_flux_w2_over_xi2": "4*u^2/(2*u+1)",
        "sympy_exact_int_rho2_over_xi2": "2*u+2",
        "sympy_eqS4_transverse_cutoff_qperp_ell": "1/3",
        "arb_80dps_checks": arb_checks,
        "conv_2606_checks": conv_checks,
        "sct_eval_s_ns_inv": 1e-4,
        "sct_eval_note": "All 6 rows of sct_slab_runs are evaluated at fixed real Laplace frequency s = 1e-4 ns^-1 (NOT inverted back to time t before forming PR); conclusions about the long-time t -> inf coefficient are reserved for a calculation that inverts the transform first or proves equivalence of normalized profiles.",
        "sct_slab_runs": sct_runs,
        "sct_s_sensitivity_checks": sct_s_sens,
        "sct_mesh_check_L8_xi055": {
            "rel_diff_trans": float(mesh_rel_trans),
            "rel_diff_det": float(mesh_rel_det),
            "Nz241_w2_trans": sct_fine["w2_trans_sct_w0"],
            "Nz241_w2_det": sct_fine["w2_det_sct_w0"],
        },
        "sct_al_22ghz_tau_a_ns": float(tau_a_al),
        "sct_al_22ghz_L_abs_bare_cm": float(L_abs_cm),
        "sct_stationary_abs_L8_xi055_w2_trans": sct_stat_abs["w2_trans_sct_w0"],
        "sct_stationary_abs_L8_xi055_D_mid_ratio": sct_stat_abs["D_mid_over_s_xi2"],
        "sct_laplace_shift_max_err": shift_max_err,
        "sct_stationary_vs_timedomain_note": "Uniform absorption shifts Omega->Omega+i/tau_a in both Eqs. (S1) and (S2): cancels identically in time-domain w^2(t), whereas at fixed Laplace frequency s (e.g. s=1e-4 ns^-1 vs s=1e-4+1/tau_a ns^-1) it introduces a finite absorption length sqrt(D*tau_a) and lowers the fixed-s width.",
    }


def zenodo_20937859_audit():
    """Independent reanalysis of all 5 CC-BY-4.0 Zenodo 20937859 files (arXiv:2605.25098v2)."""
    # 1. Fig2_Spectra.txt (4 ragged columns)
    lines = [l.strip() for l in (ZENODO_DIR / "Fig2_Spectra.txt").read_text(encoding="utf-8").splitlines() if l.strip()]
    cols = [[] for _ in range(4)]
    for l in lines:
        toks = l.split()
        for i in range(len(toks) // 2):
            cols[i].append((float(toks[2 * i]), float(toks[2 * i + 1])))

    def spacing_ratio_stats(peaks_x):
        if len(peaks_x) < 3:
            return None, None
        s = np.diff(np.sort(peaks_x))
        s = s[s > 0]
        if len(s) < 2:
            return None, None
        r = np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])
        return float(np.mean(r)), float(np.std(r, ddof=1) / math.sqrt(len(r)))

    # Sensitivity sweep over prominence fraction of max peak inside [0.62, 0.78]
    r_poisson = 2.0 * math.log(2.0) - 1.0  # 0.3862943611...
    r_goe_wigner = 4.0 - 2.0 * math.sqrt(3.0)  # 0.53589838... (exact GOE ~ 0.5307)
    spectra_summary = {}
    for prom_frac in [0.001, 0.005, 0.01, 0.02, 0.05]:
        per_s = {}
        all_r = []
        all_s_norm = []
        total_peaks = 0
        for idx, c in enumerate(cols):
            arr = np.array(c)
            m = (arr[:, 0] >= 0.62) & (arr[:, 0] <= 0.78)
            kr, val = arr[m, 0], arr[m, 1]
            pk, _ = sps.find_peaks(val, prominence=prom_frac * float(val.max()))
            px = kr[pk]
            total_peaks += len(px)
            rm, rse = spacing_ratio_stats(px)
            if len(px) >= 3:
                sp_raw = np.diff(np.sort(px))
                all_s_norm.extend((sp_raw / float(np.mean(sp_raw))).tolist())
                all_r.extend((np.minimum(sp_raw[:-1], sp_raw[1:]) / np.maximum(sp_raw[:-1], sp_raw[1:])).tolist())
            per_s[f"S{idx+1}"] = {"n_peaks": int(len(px)), "r_tilde": rm}
        arr_r = np.array(all_r)
        spectra_summary[f"prom_{prom_frac}"] = {
            "total_peaks": int(total_peaks),
            "n_spacings": int(len(all_s_norm)),
            "n_ratios": int(len(arr_r)),
            "r_tilde_pooled": float(np.mean(arr_r)) if len(arr_r) else None,
            "r_tilde_se": float(np.std(arr_r, ddof=1) / math.sqrt(len(arr_r))) if len(arr_r) > 1 else None,
            "per_sample": per_s,
        }

    # Also test full-range kr [0.49, 0.94] count vs [0.62, 0.78]
    full_ranges = []
    for idx, c in enumerate(cols):
        arr = np.array(c)
        dk = np.diff(arr[:, 0])
        full_ranges.append({
            "sample": f"S{idx+1}", "n_pts": int(len(arr)),
            "kr_min": float(arr[:, 0].min()), "kr_max": float(arr[:, 0].max()),
            "dkr_median": float(np.median(dk)), "max_val": float(arr[:, 1].max()),
        })

    # 2. Fig2_Dt.txt (5 ragged columns)
    dt_lines = [l.strip() for l in (ZENODO_DIR / "Fig2_Dt.txt").read_text(encoding="utf-8").splitlines() if l.strip()][1:]
    dt_cols = [[] for _ in range(5)]
    for l in dt_lines:
        toks = l.split()
        for i in range(len(toks) // 2):
            dt_cols[i].append((float(toks[2 * i]), float(toks[2 * i + 1])))
    dt_names = ["average", "S1", "S2", "S3", "S4"]
    dt_summary = {}
    for nm, c in zip(dt_names, dt_cols):
        arr = np.array(c)
        t_v, d_v = arr[:, 0], arr[:, 1]
        res = {"n_pts": int(len(arr)), "t_min": float(t_v.min()), "t_max": float(t_v.max()),
               "D_max": float(d_v.max()), "D_min": float(d_v.min())}
        for wname, lo, hi in [("t60_120", 60.0, 120.0), ("t100_end", 100.0, 1e9)]:
            mk = (t_v >= lo) & (t_v <= hi)
            if int(np.sum(mk)) >= 3:
                lt, ld = np.log(t_v[mk]), np.log(d_v[mk])
                sl, ic = np.polyfit(lt, ld, 1)
                resid = ld - (sl * lt + ic)
                se = math.sqrt(float(np.sum(resid**2)) / (len(lt) - 2) / float(np.sum((lt - np.mean(lt))**2)))
                res[f"alpha_{wname}"] = float(-sl)
                res[f"alpha_{wname}_se"] = float(se)
        dt_summary[nm] = res

    # 3. Fig2_spacing_histrogram.txt (note typo in original filename!)
    sh = np.loadtxt(ZENODO_DIR / "Fig2_spacing_histrogram.txt")
    centers, vals = sh[:, 0], sh[:, 1]
    widths = np.diff(centers)
    bw = float(np.median(widths))
    area = float(np.sum(vals) * bw)
    # Compare normalized densities against Poisson exp(-s) and Wigner GOE (pi/2)*s*exp(-pi*s^2/4)
    p_pois = np.exp(-centers)
    p_goe = 0.5 * math.pi * centers * np.exp(-0.25 * math.pi * centers * centers)
    # Also bin-averaged densities
    p_pois_bin = np.array([(math.exp(-(c - 0.5 * bw)) - math.exp(-(c + 0.5 * bw))) / bw for c in centers])
    p_goe_bin = np.array([(math.exp(-0.25 * math.pi * (c - 0.5 * bw)**2) - math.exp(-0.25 * math.pi * (c + 0.5 * bw)**2)) / bw for c in centers])
    # Effective N = 142 spacings reported in arXiv:2605.25098v2 p. 2
    N_sp = 142.0
    dens = vals / area
    l2_pois = float(np.sqrt(np.mean((dens - p_pois_bin)**2)))
    l2_goe = float(np.sqrt(np.mean((dens - p_goe_bin)**2)))
    # Check counts summing to vals * 142 (since vals.sum() = 0.915493 ~ 130/142!!)
    frac_sum = float(np.sum(vals))
    implied_in_range = frac_sum * N_sp
    # Exact chi2 against integrated bin probabilities for N=142 (normalized on bins!)
    obs_cnt = vals * N_sp
    exp_pois = p_pois_bin * bw * N_sp
    exp_goe = p_goe_bin * bw * N_sp
    chi2_pois = float(np.sum((obs_cnt - exp_pois)**2 / exp_pois))
    chi2_goe = float(np.sum((obs_cnt - exp_goe)**2 / exp_goe))

    # 4. Fig3_radial_mode_profiles.csv (10 modes separated by empty column)
    raw_m = (ZENODO_DIR / "Fig3_radial_mode_profiles.csv").read_text(encoding="utf-8").splitlines()
    mode_data = [[] for _ in range(10)]
    for line in raw_m:
        parts = line.split(",")
        for m in range(10):
            c0 = 3 * m
            if c0 + 1 < len(parts) and parts[c0].strip() != "" and parts[c0 + 1].strip() != "":
                mode_data[m].append((float(parts[c0]), float(parts[c0 + 1])))
    # Fit log(I) = a - 2*kr / (k*xi)  (since x-axis is kr, and I(r) ~ exp(-2r/xi) = exp(-2(kr)/(k*xi))!)
    kxi_half_fits = []
    core_kxi_half_fits = []
    mode_fits = []
    for m, pts in enumerate(mode_data):
        arr = np.array(pts)
        mk = arr[:, 1] > 0
        x_kr, y_I = arr[mk, 0], arr[mk, 1]
        ipk = int(np.argmax(y_I))
        xt, yt = x_kr[ipk:], y_I[ipk:]
        mc = (x_kr >= 0.5) & (x_kr <= 2.5)
        kxi_core = None
        if int(np.sum(mc)) >= 3:
            slc, _ = np.polyfit(x_kr[mc], np.log(y_I[mc]), 1)
            if slc < 0:
                kxi_core = float(-1.0 / slc)
                core_kxi_half_fits.append(kxi_core)
        if len(xt) >= 4:
            sl, ic = np.polyfit(xt, np.log(yt), 1)
            kxi_h = float(-1.0 / sl) if sl < 0 else float("nan")
            pred = sl * xt + ic
            ly = np.log(yt)
            r2 = float(1.0 - np.sum((ly - pred)**2) / np.sum((ly - np.mean(ly))**2))
            kxi_half_fits.append(kxi_h)
            mode_fits.append({"mode": m + 1, "n_pts": int(len(arr)), "n_tail": int(len(xt)),
                              "kxi_over_2": kxi_h, "core_kxi_over_2_0p5_2p5": kxi_core,
                              "r2_log": r2, "kr_max": float(x_kr.max())})
    valid_k = [v for v in kxi_half_fits if math.isfinite(v) and v > 0]

    # 5. FigA1_valley_profiles.csv (5 dark valleys separated by empty column)
    raw_v = (ZENODO_DIR / "FigA1_valley_profiles.csv").read_text(encoding="utf-8").splitlines()
    val_data = [[] for _ in range(5)]
    for line in raw_v:
        parts = line.split(",")
        for v in range(5):
            c0 = 3 * v
            if c0 + 1 < len(parts) and parts[c0].strip() != "" and parts[c0 + 1].strip() != "":
                val_data[v].append((float(parts[c0]), float(parts[c0 + 1])))
    valley_stats = []
    for v, pts in enumerate(val_data):
        arr = np.array(pts)
        xv, yv = arr[:, 0], arr[:, 1]
        imin = int(np.argmin(yv))
        vmin = float(yv[imin])
        vmax = float(yv.max())
        # Parabolic fit in local core around minimum (+/- 25% of points around min)
        hw = max(5, len(xv) // 6)
        lo, hi = max(0, imin - hw), min(len(xv), imin + hw + 1)
        xc, yc = xv[lo:hi], yv[lo:hi]
        coef = np.polyfit(xc, yc, 2)
        yp = np.polyval(coef, xc)
        r2_p = float(1.0 - np.sum((yc - yp)**2) / np.sum((yc - np.mean(yc))**2))
        valley_stats.append({
            "valley": v + 1, "n_pts": int(len(arr)), "min": vmin, "max": vmax,
            "contrast_max_over_min": float(vmax / vmin) if vmin > 0 else float("inf"),
            "parabola_c2": float(coef[0]), "parabola_r2_core": r2_p,
        })

    return {
        "r_tilde_benchmarks": {"poisson": r_poisson, "goe_wigner_surmise": r_goe_wigner, "goe_exact_lit": 0.5307},
        "spectra_meta": full_ranges,
        "spectra_prominence_sweep": spectra_summary,
        "Dt_power_law_fits": dt_summary,
        "spacing_hist_audit": {
            "filename_verbatim": "Fig2_spacing_histrogram.txt",
            "n_bins": int(len(sh)), "bin_width": bw, "sum_fractions": frac_sum,
            "implied_counts_out_of_142": implied_in_range,
            "implied_counts_times_141": float(frac_sum * 141.0),
            "area_under_hist": area,
            "rms_err_poisson_bin": l2_pois, "rms_err_goe_bin": l2_goe,
            "chi2_poisson_N142": chi2_pois, "chi2_goe_N142": chi2_goe,
        },
        "radial_mode_fits": {
            "modes": mode_fits,
            "n_valid_positive": len(valid_k),
            "mean_kxi_over_2": float(np.mean(valid_k)) if valid_k else None,
            "core_0p5_2p5_mean_neg_inv_slope": float(np.mean(core_kxi_half_fits)) if core_kxi_half_fits else None,
            "core_0p5_2p5_mean_neg_2_inv_slope": float(2.0 * np.mean(core_kxi_half_fits)) if core_kxi_half_fits else None,
            "median_kxi_over_2": float(np.median(valid_k)) if valid_k else None,
            "geom_mean_kxi_over_2": float(math.exp(np.mean(np.log(valid_k)))) if valid_k else None,
            "reported_2605_kxi_over_2": 2.21,
            "reported_2605_xi_over_lam": 2.21 / math.pi,
            "reported_2605_xi_over_lameff": 1.87 * 2.21 / math.pi,
        },
        "valley_profiles": valley_stats,
    }


def primary_source_audit():
    """Programmatic verification of checked_by_calculation items across 5 papers.
    No hardcoded verified=True booleans; every boolean is computed from an assertion/comparison.
    """
    # arXiv:2203.02842v2 (Nat. Phys. 19, 1308-1313, 2023)
    f20 = 20e9
    om20 = 2.0 * math.pi * f20
    lam20 = C_SI / f20
    sig_c = 3.8e7
    delta_si_um = math.sqrt(2.0 / (MU0_SI * om20 * sig_c)) * 1e6
    delta_cgs_with_si_inputs_m = (lam20 / (2.0 * math.pi)) * math.sqrt(om20 / (2.0 * math.pi * sig_c))
    sig_cgs = sig_c / (4.0 * math.pi * EPS0_SI)
    delta_cgs_with_cgs_inputs_um = (lam20 / (2.0 * math.pi)) * math.sqrt(om20 / (2.0 * math.pi * sig_cgs)) * 1e6
    tau_a_ns = (1.0 / (1.9e9 * (0.2**2))) * 1e9
    porosity_f48 = (1.0 - 0.48) ** (2.0 / 3.0)
    porosity_f67 = (1.0 - 0.67) ** (2.0 / 3.0)

    # arXiv:2408.04853v1 (PRL 134, 046302, 2025) Eq. (4)-(5) at 60 dps
    mp.mp.dps = 60
    def phi_con(x, g):
        return g * mp.log(mp.sqrt(1 + x / g) + mp.sqrt(x / g))**2

    # Check exact cumulants symbolically via Taylor series at x = 0 (avoids 0/0 from raw diff)
    xs, gs = sp.symbols("x g", positive=True)
    ph = gs * sp.log(sp.sqrt(1 + xs / gs) + sp.sqrt(xs / gs))**2
    ser = sp.series(ph, xs, 0, 4).removeO()
    k1 = sp.simplify(ser.coeff(xs, 1))
    k2 = sp.simplify(-2 * ser.coeff(xs, 2))
    # Verify exact numerical integral check for g = 1.0 using tilted Bromwich contour x = c + i*y
    g_test = mp.mpf("1.0")
    def P_sa(sa, g_val, c_shift=mp.mpf("0.25")):
        def integrand(y):
            x = c_shift + 1j * y
            return mp.re(mp.exp(x * sa - phi_con(x, g_val))) / mp.pi
        return mp.quad(integrand, [0, mp.inf])

    s_grid = ["0.1", "0.5", "1.0", "2.0", "3.5"]
    p_vals = [float(P_sa(mp.mpf(sv), g_test)) for sv in s_grid]
    # Note: exact integral check using shifted Laplace transform: int_0^inf e^{-x s_a} P(s_a) ds_a = exp(-Phi_con(x))
    # Check moments at g=1: mean = 1, var = 2/(3g) = 2/3; also check Bevington factor:
    # chi^2(nu) = chi^2_min + (1/2) chi'' * (dnu)^2 = chi^2_min + 1 => dnu = sqrt(2 / chi'') = [0.5 * chi'']^(-1/2)
    # Printed [2 * chi'']^(-1/2) = sqrt(1/(2*chi'')) = (1/2) * sqrt(2/chi'') => factor of 2 smaller!
    bev_ratio = math.sqrt(2.0) / math.sqrt(0.5)
    mp.mp.dps = 80

    # arXiv:2605.25098v2 transport parameter check:
    # Printed: kl*_eff = 3 k n_eff D / c = 1.21 with n_eff = 1.87
    # If k is vacuum k_0 and v_E = c / n_eff, then k_eff * l* = (n_eff * k_0) * (3 D / (c / n_eff)) = 3 k_0 n_eff^2 D / c
    # => ratio = n_eff = 1.87 (giving 1.21 * 1.87 = 2.2627!)
    # If instead v_E = c, then 3 k_0 n_eff D / c = 1.21. Report conditionally without claiming which convention was coded!
    neff_2605 = 1.87
    kl_if_vE_c_over_neff = 1.21 * neff_2605
    # Extrapolation-length correction factor for X_L = 16, n_eff = 1.87, L/l* ~ 16 / (1.21/1.87) = 24.7
    lstar_in_kr_v1 = 1.21 / neff_2605  # if k_eff l* = 1.21
    z0_over_lstar = 2.0 / 3.0  # matched index
    extrap_factor = (1.0 + 2.0 * z0_over_lstar * lstar_in_kr_v1 / 16.0) ** 2

    # Check Eq. (S2) dimensional consistency symbolically: [1/(k^2 ell) * C] vs [1/D_B]
    L_d, T_d = sp.symbols("L_d T_d", positive=True)
    dim_C = T_d / (L_d**3)  # from [-i*Omega - D*grad^2] C = delta^(3)(r)
    dim_DB = L_d**2 / T_d
    dim_s2_term = (1 / (L_d**(-2) * L_d)) * dim_C
    eqs2_dim_ok = bool(sp.simplify(dim_s2_term / (1 / dim_DB)) == 1)

    return {
        "checked_by_calculation": {
            "2203_SI_skin_depth_cryst_Al_20GHz_um": float(delta_si_um),
            "2203_SI_skin_depth_lt_1um": bool(delta_si_um < 1.0),
            "2203_CGS_formula_with_CGS_sigma_um": float(delta_cgs_with_cgs_inputs_um),
            "2203_CGS_matches_SI_rel_err": float(abs(delta_cgs_with_cgs_inputs_um - delta_si_um) / delta_si_um),
            "2203_CGS_formula_with_SI_sigma_wrong_m": float(delta_cgs_with_si_inputs_m),
            "2203_SI_vs_CGS_mix_factor": float(delta_cgs_with_si_inputs_m / (delta_si_um * 1e-6)),
            "2203_alpha_missing_sqrt_tau_a_ns": float(tau_a_ns),
            "2203_vs_2408_porosity_factor_f48": float(porosity_f48),
            "2203_vs_2408_porosity_factor_f67": float(porosity_f67),
            "2408_Phi_con_mean_k1": str(k1),
            "2408_Phi_con_var_k2": str(k2),
            "2408_P_sa_g1_samples": dict(zip([str(v) for v in s_grid], p_vals)),
            "2408_P_sa_all_positive": bool(all(v > 0.0 for v in p_vals)),
            "2408_Bevington_err_underestimate_factor": float(bev_ratio),
            "2606_w0_quadrature_cm": math.sqrt((2.4 / (2.0 * math.sqrt(math.log(2.0))))**2 + 0.25**2),
            "2606_w0_matches_1p46": bool(abs(math.sqrt((2.4 / (2.0 * math.sqrt(math.log(2.0))))**2 + 0.25**2) - 1.46) < 0.005),
            "2606_horn_rect_PR_w_cm": math.sqrt(4.0 * 5.0 / (2.0 * math.pi)),
            "2606_EqS2_dim_consistent": eqs2_dim_ok,
            "2605_xi_over_lam_from_kxi_half_2p21": 2.21 / math.pi,
            "2605_xi_over_lameff_from_kxi_half_2p21": neff_2605 * 2.21 / math.pi,
            "2605_kl_star_if_vE_c_over_neff": float(kl_if_vE_c_over_neff),
            "2605_extrap_D_factor_matched_XL16": float(extrap_factor),
        },
        "manual_reading_only": [
            "arXiv:2203.02842v2 SI Sec. 5.1 (PDF pp. 12-13): switches from SI permittivity epsilon(omega)=1+i*sigma/(omega*epsilon_0) to CGS epsilon~4*pi*i*sigma_0/omega and skin depth ~(lambda_0/2pi)(omega/2pi*sigma_0)^{1/2} without stating the unit switch.",
            "arXiv:2203.02842v2 SI Sec. 5.1 (PDF p. 13): prints alpha=(D*tau_a)^{-1} ~ 0.2 cm^{-1} (dimensionally cm^{-2}; missing exponent -1/2).",
            "arXiv:2203.02842v2 main text (PDF p. 4) vs arXiv:2408.04853v1 (PDF p. 2): transverse mode count drops porosity factor (1-f)^{2/3}.",
            "arXiv:2408.04853v1 Table I (PDF p. 2): prints '+' instead of '±' on mobility edge uncertainties (0.22+0.01, 0.44+0.02, 0.66+0.03, 0.93+0.05).",
            "arXiv:2408.04853v1 Eq. (3) (PDF p. 3): prints N(Delta*omega_fit*r, L_i) in denominator vs N(Delta*omega_fit, L_i) in numerator sum limit.",
            "arXiv:2408.04853v1 below Eq. (3) (PDF p. 3): prints Delta*nu = [2 * d^2(chi^2)/dnu^2]^{-1/2} citing Bevington (1992), a factor of 2 smaller than [0.5 * d^2(chi^2)/dnu^2]^{-1/2} for Delta*chi^2=1 (cannot verify from PDF whether the fitting code used 0.5 or 2).",
            "arXiv:2606.04897v1 SM Eqs. (S1)-(S12) (PDF pp. S4-S9): Eq. (S4) relies on the transverse-cutoff q_perp^max = 1/(3*ell) of Cobus et al. (2018, arXiv:1810.06945) rather than a spherical 3D cutoff; Eq. (2) / (S11) uses 1 - xi/(4(L-z')) while Fig. 4 caption cites Eq. (2) and Eq. (S12), and Fig. S3 caption cites (S11) and (S12).",
            "arXiv:2605.25098v2 (PDF pp. 2, 5): Supplemental Material states peaks near the Fourier resolution limit were excluded when estimating <g>, making <g> sensitive to both finite-window broadening and peak-selection censoring; Zenodo file Fig2_spacing_histrogram.txt retains its original spelling.",
            "arXiv:2106.13892v2 (Rev. Mod. Phys. 95, 045003, 2023), Sec. VI.B (PDF p. 38) and Sec. VIII.A: frames 3D optical Anderson localization as open due to longitudinal near fields and structural correlation requirements, using Ioffe-Regel criterion k_r*l_s ~ 1.",
        ],
    }


def main():
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    thm1 = theorem1_absorption_dichotomy()
    thm2 = theorem2_sct_identities()
    zen = zenodo_20937859_audit()
    src = primary_source_audit()
    out = {
        "schema": "pc1232-heavy/1",
        "problem": "PC-001232",
        "theorem1_absorption_dichotomy": thm1,
        "theorem2_sct_identities": thm2,
        "zenodo_20937859_audit": zen,
        "primary_source_audit": src,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON} ({OUT_JSON.stat().st_size} bytes)")
    print("THM1_COV_FD_ERR:", thm1["covariance_identity_fd_max_err"])
    print("THM1_PSEUDO_ARREST_RHO2_MIN_SLOPE:", thm1["diffusive_pseudo_arrest"]["rho2_min_slope"])
    print("THM1_PSEUDO_ARREST_WPR2_MIN_SLOPE:", thm1["diffusive_pseudo_arrest"]["wpr2_min_slope"])
    print("THM2_SCT_MESH_REL_TRANS:", thm2["sct_mesh_check_L8_xi055"]["rel_diff_trans"])
    print("THM2_SCT_L8_xi055:", thm2["sct_slab_runs"][1]["w2_trans_sct_w0"],
          "eq2:", thm2["sct_slab_runs"][1]["w2_trans_eq2_2606"],
          "inf_conv:", thm2["sct_slab_runs"][1]["w2_trans_thm2_exact_inf_conv"])
    print("ZENODO_R_TILDE_0.01:", zen["spectra_prominence_sweep"]["prom_0.01"]["r_tilde_pooled"])
    print("ZENODO_DT_AVG_ALPHA_100:", zen["Dt_power_law_fits"]["average"]["alpha_t100_end"])


if __name__ == "__main__":
    main()
