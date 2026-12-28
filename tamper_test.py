#!/usr/bin/env python3
"""Adversarial tamper test suite (>= 18 mutations + python3 -O refusal) for PC-1232."""

import json
import pathlib
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Refusing to run under python3 -O.")

REPO = pathlib.Path(__file__).resolve().parent


def run_verify(cwd, opt=False):
    cmd = [sys.executable] + (["-O"] if opt else ["-B"]) + ["verify.py"]
    return subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def mutate_json(path, fn):
    d = json.loads(path.read_text(encoding="utf-8"))
    fn(d)
    path.write_text(json.dumps(d, indent=2), encoding="utf-8")


def main():
    # 0. Verify python3 -O AND PYTHONOPTIMIZE=1 refusal
    import os
    r_opt = run_verify(REPO, opt=True)
    assert r_opt.returncode != 0 and "python3 -O" in (r_opt.stdout + r_opt.stderr), (
        f"Expected python3 -O refusal, got rc={r_opt.returncode}: {r_opt.stdout} {r_opt.stderr}"
    )
    print("[PASS 00a] python3 -O refused")
    env_opt = dict(os.environ, PYTHONOPTIMIZE="1")
    r_env = subprocess.run([sys.executable, "-B", "verify.py"], cwd=REPO, env=env_opt,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert r_env.returncode != 0 and "python3 -O" in (r_env.stdout + r_env.stderr), (
        f"Expected PYTHONOPTIMIZE=1 refusal, got rc={r_env.returncode}: {r_env.stdout} {r_env.stderr}"
    )
    print("[PASS 00b] PYTHONOPTIMIZE=1 refused")

    tests = [
        ("missing_heavy", lambda d: (d / "data/results_heavy.json").unlink(), "MISSING_FILE"),
        ("bad_heavy_schema", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x.__setitem__("schema", "bad")), "BAD_HEAVY_SCHEMA"),
        ("bad_fdtd_schema", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: x.__setitem__("problem", "PC-999999")), "BAD_FDTD_SCHEMA"),
        ("bad_cov_err", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem1_absorption_dichotomy"].__setitem__("covariance_identity_fd_max_err", 0.1)), "THM1_COV_FD_ERR_HIGH"),
        ("bad_pseudo_arrest", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem1_absorption_dichotomy"]["diffusive_pseudo_arrest"].__setitem__("rho2_min_slope", 0.5)), "THM1_PSEUDO_ARREST_MISSING"),
        ("bad_lossless_mono", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem1_absorption_dichotomy"]["diffusive_pseudo_arrest"].__setitem__("lossless_rho2_min_slope", -0.1)), "THM1_LOSSLESS_NOT_MONOTONIC"),
        ("bad_fl_alpha", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem1_absorption_dichotomy"]["fluorescence_noise_theorem"].__setitem__("alpha_2606", 0.5)), "THM1_FL_ALPHA_MISMATCH"),
        ("bad_fl_beta10", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem1_absorption_dichotomy"]["fluorescence_noise_theorem"].__setitem__("beta_crit_10pct", 0.99)), "THM1_FL_B10_MISMATCH"),
        ("bad_ag_eps_re", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: [m.__setitem__("eps_re", -10.0) for m in x["theorem1_absorption_dichotomy"]["optical_material_budget"] if m["name"] == "Ag_650nm_Drude"]), "THM1_AG_EPS_RE_MISMATCH"),
        ("bad_arb_flux", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem2_sct_identities"]["arb_80dps_checks"][2].__setitem__("w2_flux_exact_over_xi2", "99.0")), "THM2_ARB_FLUX_MISMATCH"),
        ("bad_arb_parseval", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem2_sct_identities"]["arb_80dps_checks"][0].__setitem__("w2_flux_parseval_err", "1e-5")), "THM2_PARSEVAL_FLUX_ERR"),
        ("bad_sct_mesh", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem2_sct_identities"]["sct_mesh_check_L8_xi055"].__setitem__("rel_diff_trans", 0.5)), "THM2_SCT_MESH_NOT_CONVERGED"),
        ("bad_laplace_shift", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem2_sct_identities"].__setitem__("sct_laplace_shift_max_err", 1e-3)), "THM2_LAPLACE_SHIFT_FAIL"),
        ("bad_conv_2606", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: [r.__setitem__("w2_inf_flux_conv_cm2", 99.0) for r in x["theorem2_sct_identities"]["conv_2606_checks"] if r["L_cm"] == 6.0 and r["xi_cm"] == 0.55]), "THM2_CONV_2606_MISMATCH"),
        ("fdtd_missing_run", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: x["runs"].pop("vac_dx16")), "FDTD_MISSING_RUN"),
        ("fdtd_mon_bad", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: x["runs"]["vac_dx16"].__setitem__("n_mon_bad_cells", 1)), "FDTD_MON_BAD_CELLS"),
        ("fdtd_ebal_break", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: x["runs"]["ag650_f48_int"].__setitem__("A_abs", 0.99)), "FDTD_ENERGY_CONSERVATION_FAIL"),
        ("fdtd_hash_mismatch", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: x["runs"]["ag650_f48_int_dx24"].__setitem__("grain_list_hash", "0000000000000000")), "FDTD_HASH_MISMATCH"),
        ("fdtd_lossless_abs", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: (x["runs"]["pec_f48_int"].__setitem__("A_abs", 0.01), x["runs"]["pec_f48_int"].__setitem__("U_rem", x["runs"]["pec_f48_int"]["U_rem"] - 0.01), x["runs"]["pec_f48_int"].__setitem__("ebal_err", 0.0))), "FDTD_LOSSLESS_HAS_ABS"),
        ("fdtd_neg_term", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: (x["runs"]["pec_f48_int"].__setitem__("T_flux", x["runs"]["pec_f48_int"]["T_flux"] + x["runs"]["pec_f48_int"]["R_flux"] + 0.01), x["runs"]["pec_f48_int"].__setitem__("R_flux", -0.01), x["runs"]["pec_f48_int"].__setitem__("ebal_err", 0.0))), "FDTD_NEGATIVE_ENERGY_TERM"),
        ("fdtd_vac_asym", lambda d: mutate_json(d / "data/fdtd_results.json", lambda x: (x["runs"]["vac_dx16"].__setitem__("T_flux", x["runs"]["vac_dx16"]["T_flux"] + 0.03), x["runs"]["vac_dx16"].__setitem__("R_flux", x["runs"]["vac_dx16"]["R_flux"] - 0.03))), "FDTD_VAC_ASYMMETRY"),
        ("zenodo_dt_tamper", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["zenodo_20937859_audit"]["Dt_power_law_fits"]["average"].__setitem__("alpha_t100_end", 0.123)), "ZENODO_DT_ALPHA_MISMATCH"),
        ("zenodo_rtilde_tamper", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["zenodo_20937859_audit"]["spectra_prominence_sweep"]["prom_0.01"].__setitem__("r_tilde_pooled", 0.999)), "ZENODO_R_TILDE_MISMATCH"),
        ("src_2203_ds_tamper", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["primary_source_audit"]["checked_by_calculation"].__setitem__("2203_SI_skin_depth_cryst_Al_20GHz_um", 5.0)), "SRC_2203_DS_MISMATCH"),
        ("src_2408_bev_tamper", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["primary_source_audit"]["checked_by_calculation"].__setitem__("2408_Bevington_err_underestimate_factor", 1.0)), "SRC_2408_BEVINGTON_BAD"),
        ("bad_lossless_t200", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem1_absorption_dichotomy"]["diffusive_pseudo_arrest"]["lossless_spectral_escape"].__setitem__("slope_t200", 0.5)), "THM1_LOSSLESS_T200_MISMATCH"),
        ("bad_telegrapher_prep", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem1_absorption_dichotomy"]["telegrapher_toy_t5p3"]["cos_prep_contrast"].__setitem__("ratio_0p05_over_0p1", 0.25)), "THM1_TELEGRAPHER_PREP_RATIO_BAD"),
        ("bad_sct_s_label", lambda d: mutate_json(d / "data/results_heavy.json", lambda x: x["theorem2_sct_identities"].__setitem__("sct_eval_s_ns_inv", 0.0)), "THM2_SCT_S_LABEL_BAD"),
    ]

    rejected = 0
    for idx, (name, mut_fn, expected) in enumerate(tests, 1):
        with tempfile.TemporaryDirectory() as td:
            dst = pathlib.Path(td) / "repo"
            shutil.copytree(REPO, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mut_fn(dst)
            res = run_verify(dst)
            combined = res.stdout + "\n" + res.stderr
            assert res.returncode != 0, f"{name}: unexpectedly passed!"
            assert expected in combined, f"{name}: expected {expected!r}, got:\n{combined[:500]}"
            rejected += 1
            print(f"[PASS {idx:02d}] {name} rejected ({expected})")

    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")


if __name__ == "__main__":
    main()
