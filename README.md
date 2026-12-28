# PC-1232: Absorption Robustness, Exact SCT Transverse-Width Identities, Full-Vector 3D ADE-FDTD Tests, and Primary-Source/Zenodo Audit

> **Status: Partial result.** This work does **not** perform a physical visible- or near-infrared experiment demonstrating 3D Anderson localization of light, and `PC-1232` remains experimentally open.

## Key Results

1. **Theorem 1 (Absorption-Robustness & Breakdown Dichotomy for Transverse Spreading $w^2(t)$):**
   - Explicit causal Laplace-shift re-derivation (verified by 80-dps Stehfest inversion, `err < 1e-12`; exact `1.032e-80`) of the **known result** that the transverse width after a short pulse is independent of spatially uniform, frequency-independent absorption ($\Omega \mapsto \Omega + i/\tau_a$ in dynamic SCT and scalar diffusion), already stated by Cherroret, Skipetrov, and van Tiggelen (*Phys. Rev. E* **82**, 056603 (2010), `arXiv:0810.0767`, cited as Ref. (34) in `arXiv:2606.04897v1`).
   - Exact telegrapher modal frequency shift $\omega_n = \sqrt{\omega_{n,0}^2 - \gamma_a^2/4} - i\gamma_a/2$ for uniform conductivity $\sigma/\varepsilon = \gamma_a$ in full-vector Maxwell (quadratic $O(\gamma_a^2/\omega_{n,0}^2)$ scaling holds for the modal frequency shift and the specified impulse-prepared 2-mode toy check, contrasted with $O(\gamma_a/\omega_0)$ linear scaling under displacement preparation $E(0)\neq 0$).
   - Exact broadband diffusive spectral-filtering covariance identity $\frac{d}{dt}\langle\rho^2\rangle = 4\langle D\rangle_t - 4t\operatorname{Cov}_t(D, \gamma_a + \lambda_1)$ with an explicit purely diffusive counterexample producing negative slope (pseudo-arrest rollover) in both $\langle\rho^2\rangle(t)$ and $w_{\mathrm{PR}}^2(t) = \mathrm{PR}(t)/(2\pi)$. The lossless ($\gamma_a \equiv 0$) baseline is strictly increasing on the sampled interval $[0.2, 8.0]$, **not** globally: longitudinal spectral escape $\lambda_1(\omega) = \pi^2 D(\omega)/L_{\mathrm{eff}}^2$ drives its slope negative at $t = 200$ (`-0.1979`, over `t ∈ [177.2, 420.7]`) before recovering toward $4D_{\min} = 0.20$.
   - Exact background/fluorescence participation-ratio law $w_{\mathrm{meas}}^2 / w_s^2 = (1+\beta)^2 / [1 + \alpha(2\beta + \beta^2)]$ ($\alpha = 2\pi w_s^2 / A$), closed-form tolerance threshold $\beta_{\max}(\delta, \alpha)$, and local-fluorescence peak-and-drop collapse demo.
   - SI optical-regime candidate material budget comparing Al (22 GHz), Ag (650 nm Drude), Au (1064 nm Drude ref.), and representative-extinction $\mathrm{TiO}_2$/$\mathrm{GaP}$/$\mathrm{Si}$.
2. **Theorem 2 (Exact Closed-Form 3D SCT Transverse-Width Identities & 1D-Slab PDE Audit):**
   - Elementary rational formula for the exact zero-aperture infinite-medium flux participation-ratio width: $w_{\infty,\mathrm{flux}}^2(\Delta z) = \frac{4(\Delta z)^2\xi}{2\Delta z + \xi}$ (exact for all $\Delta z, \xi > 0$), alongside $\langle\rho^2\rangle_{\mathrm{flux}} = 2\Delta z\,\xi$ (exact for all $\Delta z, \xi > 0$), $\langle\rho^2\rangle_{\mathrm{int}} = 2\Delta z\,\xi + 2\xi^2$, and $w_{\infty,\mathrm{int}}^2 = \xi^2 e^{-2u}/E_1(2u)$ with a 2-line Jensen proof of $2\Delta z\,\xi < w_{\infty,\mathrm{int}}^2 < 2\Delta z\,\xi + \xi^2$.
   - Exact SymPy derivation of `arXiv:2606.04897v1` Eq. (S4) from the Cobus et al. (2018, `arXiv:1810.06945`) transverse momentum cutoff $q_\perp^{\max} = 1/(3\ell)$.
   - 80-dps Arb/mpmath certification (`err < 1e-60`) and converged 1D-slab numerical SCT PDE solves of Eqs. (S1), (S2), and (S5) across `L = 6, 8, 10 cm` (`xi = 0.55, 1.0 cm`, `w_0 = 1.46 cm`) **evaluated at fixed Laplace frequency $s = 10^{-4}\,\mathrm{ns}^{-1}$** (conclusions on the long-time $t\to\infty$ coefficient are reserved for a calculation that inverts the transform before forming the participation ratio or proves equivalence of normalized profiles).
3. **Independent C++17 Full-Vector 3D Crank–Nicolson ADE-Yee Maxwell Benchmark (17 Runs):**
   - Machine-precision discrete energy conservation $|T_{\mathrm{flux}} + R_{\mathrm{flux}} + A_{\mathrm{abs}} + U_{\mathrm{rem}} - 1| < 10^{-13}$ (exact max `8.327e-14`) across vacuum, lossless/uniform-loss/grain-only-loss $n=3.0$ dielectric slabs, PEC slabs (internal + unpaired external control), and negative-permittivity Drude Ag at $\lambda_0 = 650\,\mathrm{nm}$ ($\varepsilon = -21.17 + 0.207i$), reporting last-quarter smoothed interior electric-intensity widths $w_{\mathrm{det,late}}^2$ (`z_det = 1.70 λ_0`, `FWHM_det = 0.35 λ_0`, `w_src = 0.08 λ_0`), with bit-exact FNV-1a `grain_list_hash` pairings (except `pec_f48_ext`, which changes both excitation and grain geometry; Drude Ag vs. PEC changes both dispersion and loss) and hash-matched $\Delta x = 1/16 \to 1/24$ mesh checks.
4. **Independent Zenodo `20937859` Reanalysis & 5-Paper Printed-PDF Audit:**
   - Reanalysis of all five CC-BY-4.0 raw data tables from `arXiv:2605.25098v2` (`Fig2_Spectra.txt` spacing ratio $\langle\tilde r\rangle$, `Fig2_Dt.txt` power-law exponents, `Fig2_spacing_histrogram.txt`, `Fig3_radial_mode_profiles.csv`, `FigA1_valley_profiles.csv`) and printed-PDF verification across `arXiv:2106.13892v2`, `arXiv:2203.02842v2`, `arXiv:2408.04853v1`, `arXiv:2605.25098v1/v2`, and `arXiv:2606.04897v1`.

## Reproducibility

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

Full heavy regeneration on Slurm CPU (jobs `64029001`, `64029136`, and final gate job documented in `log.md`): compile `fdtd_abs3d.cpp` with `g++ -O3 -Wall -Wextra -Werror -std=c++17 -fopenmp` and run `compute_heavy.py` (Python 3.13, `sympy`, `mpmath`, `python-flint`, `numpy`, `scipy`).

## Files

- `proof.md` — full proofs of Theorems 1–2, FDTD benchmark, and audit tables.
- `fdtd_abs3d.cpp` — independent C++17 OpenMP 3D Yee Maxwell ADE-Drude/Ohmic solver.
- `compute_heavy.py` — symbolic/Arb/SCT-PDE/Zenodo/primary-source certificate generator.
- `verify.py`, `verify.sh` — deterministic offline verifier (`python3 -O` refused).
- `tamper_test.py` — adversarial mutation suite (28 mutations + `python3 -O`/`PYTHONOPTIMIZE=1` refusal).
- `data/results_heavy.json`, `data/fdtd_results.json`, `data/fdtd_series.json` — certified outputs.
- `data/zenodo_20937859/` — unmodified CC-BY-4.0 raw excerpts (see `ATTRIBUTION.md`).
- `check_output.txt`, `summary.json`, `manifest.json`, `log.md`, `trace/events.jsonl`.

## License

Code: Apache-2.0. Original text, proofs, and derived datasets: CC BY 4.0. Redistributed raw files in `data/zenodo_20937859/`: CC BY 4.0 (Grynko & Förstner, DOI `10.5281/zenodo.20937859`).
