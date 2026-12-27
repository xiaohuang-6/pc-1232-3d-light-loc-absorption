# Absorption Robustness, Exact Self-Consistent-Theory Width Identities, Full-Vector 3D ADE-FDTD Tests, and Primary-Source/Zenodo Audit for PC-1232

> **Scope notice (`partial result`).** This document does **not** report a physical visible- or near-infrared experiment demonstrating three-dimensional Anderson localization of light. Problem **PC-1232** (*Experimental observation of three-dimensional Anderson localization of light in the optical regime*) requires an experimental demonstration with fluorescence and inelastic contributions excluded, and therefore **remains open**. Every theorem, certificate, simulation, and data audit below establishes mathematically and numerically scoped foundations directly relevant to the absorption-robust signatures central to PC-1232.

---

## 1. Theorem 1 — Absorption-Robustness and Breakdown Dichotomy for Transverse Beam Spreading $w^2(t)$

Let $I(\boldsymbol{\rho}, t) \ge 0$ be a nonnegative transverse intensity profile on a detection domain $\Omega_\perp \subseteq \mathbb{R}^2$ of area $A = |\Omega_\perp|$ ($\Omega_\perp = \mathbb{R}^2$ when unbounded), with total transmitted signal $P(t) = \int_{\Omega_\perp} I(\boldsymbol{\rho}, t)\,d^2\boldsymbol{\rho} > 0$. Following Goïcoechea et al. (`arXiv:2606.04897v1`, printed Eq. (1) and SM Eqs. (S9)–(S10)), define the intensity participation ratio and effective squared beam width by

$$\mathrm{PR}(t) = \frac{\left[\int_{\Omega_\perp} I(\boldsymbol{\rho}, t)\,d^2\boldsymbol{\rho}\right]^2}{\int_{\Omega_\perp} I(\boldsymbol{\rho}, t)^2\,d^2\boldsymbol{\rho}}, \qquad w^2(t) = \frac{\mathrm{PR}(t)}{2\pi}.$$

For an isotropic Gaussian $I(\boldsymbol{\rho}) \propto \exp(-\rho^2/\sigma^2)$ on $\mathbb{R}^2$, both $w^2 = \sigma^2$ and the mean-squared radius $\langle\rho^2\rangle = \frac{\int \rho^2 I\,d^2\boldsymbol{\rho}}{\int I\,d^2\boldsymbol{\rho}} = \sigma^2$.

### Theorem 1(a) — Exact uniform-loss invariance in scalar diffusion and dynamic SCT

Consider the dynamic self-consistent theory (SCT) equations in a slab (`arXiv:2606.04897v1`, SM Eqs. (S1)–(S2) and (S5)),

$$[-i\Omega - \nabla\cdot D(\mathbf{r},\Omega)\nabla]\,C(\mathbf{r},\mathbf{r}',\Omega) = \delta^{(3)}(\mathbf{r}-\mathbf{r}'), \qquad \frac{1}{D(\mathbf{r},\Omega)} = \frac{1}{D_B} + \frac{12\pi}{k^2\ell} C(\mathbf{r},\mathbf{r},\Omega).$$

Suppose spatially uniform, frequency-independent absorption with rate $\gamma_a = 1/\tau_a > 0$ enters identically into both the retarded and advanced wave propagators via $\omega \mapsto \omega \pm i/(2\tau_a)$, so that the frequency variable shifts as $\Omega \mapsto \Omega + i/\tau_a$ in both equations (equivalently, Laplace variable $s = -i\Omega \mapsto s + \gamma_a$). Assume the lossless solution $C_0(\mathbf{r},\mathbf{r}', s)$ is analytic in $\operatorname{Re} s > 0$ and causal ($C_0(\mathbf{r},\mathbf{r}', t) = 0$ for $t < 0$).

*Proof.* By substitution, $C_a(\mathbf{r},\mathbf{r}', s) = C_0(\mathbf{r},\mathbf{r}', s + \gamma_a)$ and $D_a(\mathbf{r}, s) = D_0(\mathbf{r}, s + \gamma_a)$ solve the absorbing SCT system identically (including the Robin boundary condition Eq. (S5) whenever $z_0$ is independent of $\gamma_a$). By the Laplace shift theorem,

$$C_a(\mathbf{r},\mathbf{r}', t) = e^{-\gamma_a t} C_0(\mathbf{r},\mathbf{r}', t) \qquad \forall\, t > 0.$$

Since $e^{-\gamma_a t}$ is strictly positive and independent of $\boldsymbol{\rho}$, it cancels identically from both $\mathrm{PR}(t)$ and $\langle\rho^2(t)\rangle$ (and from the transmitted flux $T_a(\boldsymbol{\rho}, t) = e^{-\gamma_a t} T_0(\boldsymbol{\rho}, t)$). Conversely, in a **stationary** ($\Omega = 0$) measurement, $s = 0$ maps to $s_{\mathrm{eff}} = \gamma_a = 1/\tau_a > 0$, cutting off the Cooperon return integral at the absorption length $L_a = \sqrt{D_B \tau_a}$ (and renormalized scale $\sqrt{D\tau_a}$). $\square$

*Numerical verification.* Gaver–Stehfest Laplace inversion at 80 dps verifies the shift identity on the 2D diffusive kernel $C(q,s) = (s + D q^2)^{-1}$ to max error `1.032e-80`.

### Theorem 1(b) — Exact telegrapher distortion in full-vector Maxwell under uniform $\sigma/\varepsilon = \gamma_a$

Consider linear, non-magnetic, non-dispersive full-vector Maxwell equations with spatially uniform dielectric relaxation rate $\sigma(\mathbf{r})/\varepsilon(\mathbf{r}) = \gamma_a > 0$:

$$\nabla\times\mathbf{H} = \varepsilon(\mathbf{r})\partial_t\mathbf{E} + \gamma_a\varepsilon(\mathbf{r})\mathbf{E}, \qquad \nabla\times\mathbf{E} = -\mu_0\partial_t\mathbf{H}.$$

*Proof.* Eliminating $\mathbf{H}$ gives the damped vector wave equation $\nabla\times(\nabla\times\mathbf{E}) + \mu_0\varepsilon(\mathbf{r})(\partial_t^2\mathbf{E} + \gamma_a\partial_t\mathbf{E}) = 0$. Writing $\mathbf{E}(\mathbf{r}, t) = e^{-\gamma_a t/2}\tilde{\mathbf{E}}(\mathbf{r}, t)$ yields

$$\nabla\times(\nabla\times\tilde{\mathbf{E}}) + \mu_0\varepsilon(\mathbf{r})\left(\partial_t^2\tilde{\mathbf{E}} - \frac{\gamma_a^2}{4}\tilde{\mathbf{E}}\right) = 0.$$

Each closed lossless eigenmode of frequency $\omega_{n,0}$ therefore shifts to

$$\omega_n = \sqrt{\omega_{n,0}^2 - \frac{\gamma_a^2}{4}} - i\frac{\gamma_a}{2},$$

which satisfies $\omega_n^2 + i\gamma_a\omega_n - \omega_{n,0}^2 = 0$ identically. Unlike the first-order diffusion equation, the $-\gamma_a^2/4$ mass shift is **mode-frequency-dependent** ($\Delta\omega_n \approx -\gamma_a^2/(8\omega_{n,0})$ for $\gamma_a \ll 2\omega_{n,0}$, and pure overdamping with $\operatorname{Re}\omega_n = 0$ for $\omega_{n,0} < \gamma_a/2$). Hence exact time-domain invariance of $w^2(t)$ fails in full-vector Maxwell at order $O(\gamma_a^2/\omega_0^2)$, even for perfectly uniform $\sigma/\varepsilon = \gamma_a$. $\square$

*Scope check.* This explains why microwave Al ($\gamma_a/\omega_0 \ll 1$) exhibits near-exact uniform-loss cancellation in narrowband measurements, whereas high-loss optical media can accumulate non-negligible $O(\gamma_a^2/\omega_0^2)$ phase/amplitude distortion (tested directly in 3D Yee FDTD in Section 3).

### Theorem 1(c) — Exact broadband spectral-filtering covariance identity and diffusive pseudo-arrest

Consider a purely diffusive slab illuminated by a broadband pulse with normalized spectral weight $S(\omega) \ge 0$. In the fundamental longitudinal mode approximation ($\lambda_1(\omega) = \pi^2 D(\omega)/L_{\mathrm{eff}}^2$), let $\Gamma(\omega) = \gamma_a(\omega) + \lambda_1(\omega)$ be the total intensity decay rate at frequency $\omega$, and write

$$I(\boldsymbol{\rho}, t) = \int S(\omega)\,e^{-\Gamma(\omega)t}\,\frac{1}{4\pi D(\omega)t}\exp\!\left(-\frac{\rho^2}{4D(\omega)t}\right)d\omega.$$

Define the time-dependent posterior spectral measure $p_t(\omega) = S(\omega)e^{-\Gamma(\omega)t}/Z(t)$, where $Z(t) = \int S(\omega)e^{-\Gamma(\omega)t}d\omega$.

*Proof.* Integrating over $\mathbb{R}^2$ gives $P(t) = Z(t)$ and $\langle\rho^2\rangle(t) = 4t\,\mathbb{E}_{p_t}[D]$. Differentiating with respect to $t$ and using $\partial_t p_t(\omega) = -p_t(\omega)\bigl(\Gamma(\omega) - \mathbb{E}_{p_t}[\Gamma]\bigr)$ yields

$$\frac{d}{dt}\langle\rho^2\rangle(t) = 4\,\mathbb{E}_{p_t}[D] - 4t\,\operatorname{Cov}_{p_t}\!\bigl(D,\, \gamma_a + \lambda_1\bigr).$$

1. **Lossless baseline ($\gamma_a \equiv 0$):** $\lambda_1 = \pi^2 D / L_{\mathrm{eff}}^2$, so $\operatorname{Cov}_{p_t}(D, \lambda_1) = (\pi^2/L_{\mathrm{eff}}^2)\operatorname{Var}_{p_t}(D) \ge 0$. The slope slows monotonically toward $4 D_{\min}$, remaining strictly positive whenever $D_{\min} > 0$.
2. **Diffusive pseudo-arrest ($\operatorname{Cov}(D, \gamma_a) > 0$):** Whenever higher-diffusivity spectral components suffer stronger absorption (e.g., interband absorption increasing with frequency across a broad pulse), the negative covariance term $-4t\,\operatorname{Cov}_{p_t}(D, \gamma_a)$ can drive $d\langle\rho^2\rangle/dt$ through zero and negative—producing an apparent plateau and rollover with **zero** Anderson localization. $\square$

*Explicit certified counterexample.* For $x \in [0,1]$, $D(x) = 0.05 + 0.95 x^2$, $\gamma_a(x) = 2.8 / [1 + \exp(-20(x - 0.45))]$, $S(x) = 0.05 + 0.95\exp[-((x-0.85)/0.12)^2]$, and $L_{\mathrm{eff}} = 20$ (modeling a broadband pulse centered in a higher-$D$, higher-loss band with a $5\%$ tail in a slower, transparent band-edge region), SymPy verifies the symbolic identity on a 2-component mixture with residual `0`, centered finite differences match the continuous covariance identity to `1.279e-10`, and both $\langle\rho^2\rangle(t)$ and $w_{\mathrm{PR}}^2(t) = \mathrm{PR}(t)/(2\pi)$ peak and turn strictly downward ($\langle\rho^2\rangle$: `1.4066` at `t=0.95`, min slope **`-0.6134`**, ending `2.4443` at `t=8.0`; $w_{\mathrm{PR}}^2$: local peak `0.8321`, min slope **`-0.2941`**, ending `2.3104`), whereas the lossless ($\gamma_a = 0$) control remains strictly increasing (min slope **`+2.5415`**).

*Telegrapher toy check (Theorem 1(b)).* On a 2-mode superposition ($\omega_0 = [1.0, 2.5]$) evaluated at $t = 5.3$, $\langle\rho^2\rangle$ shifts from `1.067556` ($\gamma_a = 0$) to `1.066417` (`-0.11%` at $\gamma_a = 0.1$), `1.044944` (`-2.12%` at $\gamma_a = 0.5$), and `1.000378` (`-6.29%` in the overdamped regime $\gamma_a = 2.2 > 2\omega_{1,0}$).

*Experimental implication for PC-1232.* Reconstructing time-domain profiles from narrowband VNA/interferometric frequency sweeps removes this artifact **only** if the pulse spectral width $\Delta\omega$ is narrower than the variation scale of both $\gamma_a(\omega)$ and $D(\omega)$.

### Theorem 1(d) — Exact background/fluorescence horizon for $w^2(t) = \mathrm{PR}(t)/(2\pi)$

Let $I_{\mathrm{meas}}(\boldsymbol{\rho}) = I_s(\boldsymbol{\rho}) + b$ on a domain $\Omega_\perp$ of area $A$, where $I_s(\boldsymbol{\rho}) = \frac{P_s}{\pi w_s^2}\exp(-\rho^2/w_s^2)$ (with boundary tail $\exp(-R^2/w_s^2)$ negligible), $b > 0$ is a uniform incoherent/fluorescence/noise floor, $\beta = bA/P_s$ is the background-to-signal power ratio, and $\alpha = 2\pi w_s^2 / A \in (0, 1)$.

*Proof.* Computing $\int I_{\mathrm{meas}} = P_s(1 + \beta)$ and $\int I_{\mathrm{meas}}^2 = \frac{P_s^2}{2\pi w_s^2} + 2b P_s + b^2 A = \frac{P_s^2}{2\pi w_s^2}[1 + \alpha(2\beta + \beta^2)]$ gives the exact rational law

$$\frac{w_{\mathrm{meas}}^2}{w_s^2} = \frac{(1+\beta)^2}{1 + \alpha(2\beta + \beta^2)}, \qquad \left.\frac{d}{d\beta}\frac{w_{\mathrm{meas}}^2}{w_s^2}\right|_{\beta=0} = 2(1 - \alpha) > 0.$$

Solving $w_{\mathrm{meas}}^2 / w_s^2 = 1 + \delta$ for $0 < \delta < \alpha^{-1} - 1$ yields the exact tolerance threshold

$$\beta_{\max}(\delta, \alpha) = \sqrt{1 + \frac{\delta}{1 - \alpha(1+\delta)}} - 1.$$

Moreover, if an incoherent fluorescence component has lifetime $\tau_{\mathrm{fl}} > \tau_a$ and is more compact than a spreading diffusive signal ($w_{\mathrm{fl}} < w_s(t)$), then $\beta(t) \propto e^{t(\tau_a^{-1} - \tau_{\mathrm{fl}}^{-1})}$ grows exponentially and drives $w_{\mathrm{meas}}^2(t)$ from its expanding diffusive value back down toward $w_{\mathrm{fl}}^2$, reproducing the non-monotonic peak-and-drop collapse noted in `Sperling et al. (2016)`. $\square$

At the `arXiv:2606.04897v1` experimental scale ($w_s = 1.46\,\mathrm{cm}$, $A = 45^2\,\mathrm{cm}^2$, $\alpha = 0.006614$), keeping background bias below `5%` (`10%`) requires $\beta \le 0.024866$ (`0.049158`), verified against 2D trapezoidal quadrature to relative error `3.220e-14`. In the local-fluorescence collapse demo (diffusive signal $w_s(t) = \sqrt{1+2t}$ decaying as $e^{-t}$ mixed with $1\%$ compact fluorescence $w_{\mathrm{fl}} = 1.2$ decaying as $e^{-t/4}$), $w_{\mathrm{meas}}^2(t)$ peaks at `6.6848` ($t = 3.90$) and collapses to `1.5809` at $t = 10.0$ (drop `5.1038`).

### Optical-regime candidate material budget (PC-1232)

Using SI constants and quoting Drude parameters directly from `arXiv:2203.02842v2` SI Secs. 5.1–5.2 (while explicitly labeling dielectric $k_{\mathrm{ext}}$ values as representative order-of-magnitude benchmarks rather than single-crystal handbook data), Table 1 summarizes $\varepsilon(\omega)$, exact skin depth $\delta_s = c/(\omega\operatorname{Im}\sqrt{\varepsilon})$, and bulk energy-decay time $\tau_a$.

| Material / Model | $\lambda$ | $\varepsilon(\omega)$ | Exact $\delta_s$ | Decay scale / 120 dB horizon | Source / Scope |
|---|---|---|---|---|---|
| `Al_22GHz_cryst` | 13.63 mm | $-34333.0 + 3.105\times 10^7 i$ | 550.1 nm | N/A ($\omega\tau \ll 1$; bulk PEC limit) | `arXiv:2203.02842v2` SI $\sigma_0=3.8\times 10^7\,\mathrm{S/m}$ |
| `Al_22GHz_expt_match` | 13.63 mm | $-33.33 + 3.105\times 10^4 i$ | 17.40 $\mu$m | eff. $\tau_a = 13.16\,\mathrm{ns}$ (`2203` slab) | `arXiv:2203.02842v2` SI Sec. 5.1 $\sigma_0=3.8\times 10^4\,\mathrm{S/m}$ |
| `Ag_650nm_Drude` | 650 nm | $-21.170 + 0.2068 i$ | 22.48 nm | $\tau=37\,\mathrm{fs}$; $4715\,T_0$ (at 10% metal energy) | `arXiv:2203.02842v2` SI Sec. 5.2 (Ordal) |
| `Au_1064nm_Drude_ref` | 1064 nm | $-160.645 + 9.1307 i$ | 13.36 nm | $\tau=10\,\mathrm{fs}$; $778.5\,T_0$ (at 10% metal energy) | representative Drude-only ref. (omits interband) |
| `TiO2_532nm_rep` | 532 nm | $7.129 + 5.34\times 10^{-5} i$ | — | $\tau_a = 2.12\times 10^4\,T_0$; $5.87\times 10^5\,T_0$ | representative $k_{\mathrm{ext}} = 10^{-5}$ |
| `GaP_650nm_rep` | 650 nm | $10.890 + 6.60\times 10^{-4} i$ | — | $\tau_a = 2.63\times 10^3\,T_0$; $7.26\times 10^4\,T_0$ | representative $k_{\mathrm{ext}} = 10^{-4}$ |
| `Si_1550nm_rep` | 1550 nm | $12.110 + 6.96\times 10^{-6} i$ | — | $\tau_a = 2.77\times 10^5\,T_0$; $7.65\times 10^6\,T_0$ | representative $k_{\mathrm{ext}} = 10^{-6}$ |
| `Si_1064nm_rep` | 1064 nm | $12.602 + 7.10\times 10^{-4} i$ | — | $\tau_a = 2.83\times 10^3\,T_0$; $7.81\times 10^4\,T_0$ | representative $k_{\mathrm{ext}} = 10^{-4}$ |

---

## 2. Theorem 2 — Exact Closed-Form 3D SCT Transverse-Width Identities and 1D-Slab PDE Audit of `arXiv:2606.04897v1`

In the deep localized limit of 3D infinite-medium self-consistent theory (`arXiv:2606.04897v1`, SM Eq. (S3)), the long-time point-source intensity distribution at longitudinal separation $\Delta z = |z - z'| > 0$ and $r = \sqrt{\rho^2 + \Delta z^2}$ is

$$C(\rho, \Delta z, t\to\infty) = \frac{1}{4\pi\xi^2 r} e^{-r/\xi}, \qquad T(\rho, \Delta z, t\to\infty) \propto -\frac{\partial C}{\partial \Delta z} = \frac{\Delta z}{4\pi\xi^2}\left(\frac{1}{\xi r^2} + \frac{1}{r^3}\right)e^{-r/\xi}.$$

Set $u = \Delta z / \xi > 0$ and change variables via $\rho\,d\rho = r\,dr$, $s = r/\xi \in [u, \infty)$.

### Theorem 2(a) — Exact zero-aperture moments and participation-ratio widths

For all $\Delta z > 0$ and $\xi > 0$:

1. **Transmitted flux profile $T(\rho, \Delta z, t\to\infty)$:**
   - Normalization: $\Delta z \int_{\Delta z}^\infty (\xi^{-1} r^{-1} + r^{-2})e^{-r/\xi}\,dr = \Delta z \bigl[-r^{-1} e^{-r/\xi}\bigr]_{\Delta z}^\infty = e^{-u}$.
   - Exact mean-squared radius:
     $$\langle\rho^2\rangle_{\mathrm{flux}} = 2\Delta z\,\xi \qquad (\text{exact for all } \Delta z, \xi > 0,\text{ zero higher-order terms}).$$
   - Exact participation-ratio squared width (elementary rational function):
     $$w_{\infty,\mathrm{flux}}^2(\Delta z) = \frac{\mathrm{PR}_{\mathrm{flux}}}{2\pi} = \frac{4(\Delta z)^2\xi}{2\Delta z + \xi} = \frac{2\Delta z\,\xi}{1 + \frac{\xi}{2\Delta z}} = 2\Delta z\,\xi\left(1 - \frac{\xi}{2\Delta z} + \frac{\xi^2}{4(\Delta z)^2} - \cdots\right).$$

   *Proof.* The squared-intensity radial integral is $u^2 \xi^{-2} \int_u^\infty (s^{-3} + 2s^{-4} + s^{-5})e^{-2s}\,ds$. Direct differentiation verifies
   $$\frac{d}{ds}\left[-\frac{e^{-2s}}{4}\left(\frac{2}{s^3} + \frac{1}{s^4}\right)\right] = e^{-2s}\left(\frac{1}{s^3} + \frac{2}{s^4} + \frac{1}{s^5}\right).$$
   Evaluating at $s = u$ gives $\frac{2u+1}{4u^2} e^{-2u}$, and dividing $e^{-2u}$ by this expression yields $\frac{4u^2}{2u+1}\xi^2 = \frac{4(\Delta z)^2\xi}{2\Delta z + \xi}$. For $\langle\rho^2\rangle_{\mathrm{flux}}$, $u\int_u^\infty (s^2-u^2)(s^{-1}+s^{-2})e^{-s}\,ds = u[e^{-u}(u+1) + e^{-u} - u e^{-u}] = 2u e^{-u}$, dividing by $e^{-u}$ gives $2u\xi^2 = 2\Delta z\,\xi$. $\square$

2. **Interior intensity profile $C(\rho, \Delta z, t\to\infty)$:**
   - Exact mean-squared radius: $\langle\rho^2\rangle_{\mathrm{int}} = 2\Delta z\,\xi + 2\xi^2$.
   - Exact participation-ratio squared width:
     $$w_{\infty,\mathrm{int}}^2(\Delta z) = \frac{\xi^2 e^{-2u}}{E_1(2u)} = 2\Delta z\,\xi\left(1 + \frac{\xi}{2\Delta z} - \frac{\xi^2}{4(\Delta z)^2} + \cdots\right),$$
     where $E_1(x) = \int_x^\infty t^{-1} e^{-t}\,dt$.
   - **Exact two-sided Jensen bound for all $\Delta z, \xi > 0$:**
     $$2\Delta z\,\xi < w_{\infty,\mathrm{int}}^2(\Delta z) < 2\Delta z\,\xi + \xi^2.$$

   *Proof.* Substitute $t = x(1 + v)$ in $e^x E_1(x) = \int_0^\infty \frac{x e^{-xv}}{1+v}\,dv$. Since $x e^{-xv}\,dv$ is a probability density on $(0,\infty)$ with mean $1/x$ and $v \mapsto (1+v)^{-1}$ is strictly convex and strictly less than $1$ for $v > 0$, Jensen's inequality gives $\frac{1}{1+1/x} < e^x E_1(x) < 1$, i.e. $x < [e^x E_1(x)]^{-1} < x + 1$. Setting $x = 2u$ and multiplying by $\xi^2$ yields the bound. $\square$

   Hence `arXiv:2606.04897v1` SM Eq. (S12), $w_\infty^2 \simeq w_0^2 + 2(z-z')\xi[1 + \xi/(2(z-z'))]$, reproduces the exact first two terms of the zero-aperture interior expansion and strictly overestimates the zero-aperture infinite-medium value (by $\xi^3/(2\Delta z) + O(\xi^4/\Delta z^2)$). By contrast, Eq. (2) / SM Eq. (S11) prints $w_\infty^2 \simeq w_0^2 + 2(L-z')\xi[1 - \xi/(4(L-z'))]$, whose $-1/4$ coefficient differs from the exact zero-aperture infinite-medium coefficient $-1/2$ by a factor of two (evaluated against both Gaussian convolution and the full 1D-slab self-consistent PDE below).

### Theorem 2(b) — Exact transverse-cutoff derivation of `arXiv:2606.04897v1` SM Eq. (S4)

Following Cobus et al. (`arXiv:1810.06945`, *Phys. Rev. B* **98**, 214201 (2018), Eqs. (109)–(133) in preprint), applying the slab-adapted transverse cutoff $q_\perp^{\max} = 1/(3\ell)$ (for $\ell_B^* = \ell$ and $(k\ell)_c = 1$) to the 3D Cooperon return probability yields

$$\frac{12\pi}{k^2\ell} \frac{1}{(2\pi)^2} \int_0^{1/(3\ell)} q_\perp\,dq_\perp \int_{-\infty}^{\infty} \frac{dq_z}{q_\perp^2 + q_z^2 + \xi^{-2}} = \frac{3}{k^2\ell}\left[\sqrt{\frac{1}{9\ell^2} + \frac{1}{\xi^2}} - \frac{1}{\xi}\right] = 1.$$

Solving algebraically for $\xi$ gives **identically**

$$\xi = 6\ell\,\frac{(k\ell)^2}{1 - (k\ell)^4},$$

matching `arXiv:2606.04897v1` SM Eq. (S4) (whereas a spherical 3D cutoff $q_{\max} = \pi/(6\ell)$ gives $\xi = 3\ell/[1 - (k\ell)^2]$).

### Certified 80-dps Arb checks and 1D-slab SCT PDE audit

**80-dps Arb/mpmath Parseval certification of Theorem 2(a) (zero aperture, $w_0 = 0$):**

| $u = \Delta z / \xi$ | Exact $w_{\infty,\mathrm{flux}}^2/\xi^2 = 4u^2/(2u+1)$ | Parseval err | Eq. (2) $2u(1-\frac{1}{4u})$ | Eq. (2) bias vs. exact flux | Exact $w_{\infty,\mathrm{int}}^2/\xi^2$ | Eq. (S12) bias vs. exact int. |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.3333333333 | $<10^{-79}$ | 1.5000 | +12.500% | 2.7675638000 | +8.399% |
| 2 | 3.2000000000 | $<10^{-79}$ | 3.5000 | +9.375% | 4.8462373715 | +3.173% |
| 3 | 5.1428571429 | $<10^{-79}$ | 5.5000 | +6.944% | 6.8838460796 | +1.687% |
| 5 | 9.0909090909 | $<10^{-79}$ | 9.5000 | +4.500% | 10.9214022357 | +0.720% |
| 10 | 19.0476190476 | $<10^{-79}$ | 19.5000 | +2.375% | 20.9562129274 | +0.209% |
| 20 | 39.0243902439 | $<10^{-79}$ | 39.5000 | +1.219% | 40.9766958047 | +0.057% |

(Exact `flint.arb` check at $u=3$ confirms $4u^2/(2u+1) = 36/7$ to $< 10^{-70}$; Jensen's bound $2u < w_{\infty,\mathrm{int}}^2/\xi^2 < 2u+1$ holds at every $u$.)

**Converged 1D-slab self-consistent PDE audit** of `arXiv:2606.04897v1` Eqs. (S1), (S2), (S5) with `arXiv:1810.06945` cutoff $q_\perp^{\max} = 1/(3\ell)$, $f = 22\,\mathrm{GHz}$, $z' = 3.0\,\mathrm{cm}$, $z_{\mathrm{det}} = L - 1.5\,\mathrm{cm}$, $w_0 = 1.46\,\mathrm{cm}$, uniform physical spacing $h_z = 0.05\,\mathrm{cm}$ ($N_z = 121, 161, 201$; quasi-static $s = 10^{-4}\,\mathrm{ns}^{-1}$):

| $L$ (cm) | $\xi$ (cm) | $\ell$ (cm) | $k\ell$ | $D_B$ ($\mathrm{cm}^2/\mathrm{ns}$) | SCT $w_{\infty,T}^2$ | Eq. (2) (rel. diff) | Inf. conv. $w_{\infty,T}^2$ | SCT $w_{\infty,\mathrm{det}}^2$ | Eq. (S12) (rel. diff) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.55 | 0.1495 | 0.6892 | 1.4936 | 5.31285 | 5.28035 (-0.61%) | 5.26405 | 4.20971 | 4.08410 (-2.98%) |
| 8.0 | 0.55 | 0.1495 | 0.6892 | 1.4936 | 7.47934 | 7.48035 (+0.01%) | 7.42614 | 6.36953 | 6.28410 (-1.34%) |
| 10.0 | 0.55 | 0.1495 | 0.6892 | 1.4936 | 9.66159 | 9.68035 (+0.19%) | 9.60464 | 8.55058 | 8.48410 (-0.78%) |
| 6.0 | 1.00 | 0.1698 | 0.7829 | 1.6967 | 7.46433 | 7.63160 (+2.24%) | 7.50751 | 6.03886 | 6.13160 (+1.54%) |
| 8.0 | 1.00 | 0.1698 | 0.7829 | 1.6967 | 11.36012 | 11.63160 (+2.39%) | 11.38916 | 9.93528 | 10.13160 (+1.98%) |
| 10.0 | 1.00 | 0.1698 | 0.7829 | 1.6967 | 15.30348 | 15.63160 (+2.14%) | 15.32653 | 13.88651 | 14.13160 (+1.76%) |

- **Mesh convergence ($L=8\,\mathrm{cm}, \xi=0.55\,\mathrm{cm}$, $N_z=161, N_q=48 \to N_z=241, N_q=64$, exact nodes at $z'=3.0, z_{\mathrm{det}}=6.5\,\mathrm{cm}$):** transmission relative diff **`6.992e-4`** (`0.070%`), interior relative diff **`1.057e-3`** (`0.106%`).
- **Resolution of Eq. (2)'s $-1/4$ coefficient:** Although the zero-aperture infinite-medium expansion has $-1/2$ (Theorem 2(a)), open-slab $D(z)$ boundary depletion and Gaussian convolution with $w_0 = 1.46\,\mathrm{cm}$ raise the finite-slab SCT curve so that Eq. (2) matches the full numerical SCT PDE to **`-0.61%` to `+0.19%`** at $\xi = 0.55\,\mathrm{cm}$ (and overpredicts by **`+2.14%` to `+2.39%`** at $\xi = 1.00\,\mathrm{cm}$). Adding stationary absorption $\tau_a = 13.1579\,\mathrm{ns}$ (`arXiv:2203.02842v2` Al) yields bare absorption length $L_a = \sqrt{D_B \tau_a} = 4.4332\,\mathrm{cm}$ and lowers the stationary $L=8\,\mathrm{cm}, \xi=0.55\,\mathrm{cm}$ width from `7.4793` to `7.3483` $\mathrm{cm}^2$.

---

## 3. Independent C++17 Full-Vector 3D Crank–Nicolson ADE-Yee Maxwell Study

To test Theorem 1(b) and heterogeneous optical absorption directly in full-vector 3D Maxwell dynamics without negative-permittivity instabilities, `fdtd_abs3d.cpp` solves the coupled Yee system ($\varepsilon_0 = \mu_0 = c = \lambda_0 = 1$, $T_0 = 1$) with an exact $2\times 2$ Crank–Nicolson auxiliary differential equation (ADE) for Drude polarization current $\mathbf{J}_d$ and Ohmic conductivity $\sigma$:

$$\varepsilon_\infty \frac{E^{n+1}-E^n}{\Delta t} = \nabla_h\times H^{n+1/2} - \sigma\bar{E} - \bar{J}_d - J_s^{n+1/2}, \qquad \frac{J_d^{n+1}-J_d^n}{\Delta t} + \gamma_d\bar{J}_d = \omega_p^2\bar{E},$$

where $\bar{E} = (E^{n+1}+E^n)/2$ and $\bar{J}_d = (J_d^{n+1}+J_d^n)/2$. Multiplying the first equation by $\bar{E}$ and the second by $\bar{J}_d/\omega_p^2$ cancels the reactive coupling $\bar{E}\cdot\bar{J}_d$ identically, giving strictly nonnegative discrete dissipation $\Delta A = \Delta t\sum(\sigma|\bar{E}|^2 + (\gamma_d/\omega_p^2)|\bar{J}_d|^2) \ge 0$ and machine-precision energy conservation $|T_{\mathrm{flux}} + R_{\mathrm{flux}} + A_{\mathrm{abs}} + U_{\mathrm{rem}} - 1| < 10^{-13}$ (exact max `8.327e-14`) across all 17 runs (with $U_H^N = \frac{1}{2}\sum H^{N-1/2}\cdot H^{N+1/2}$).

All slab faces, air padding ($L_{\mathrm{pad}} = 1.25\,\lambda_0$), impedance-matched absorbing sponges ($L_{\mathrm{sp}} = 1.0\,\lambda_0$), monitors ($z_{\mathrm{mon},r} = -0.65\,\lambda_0$, $z_{\mathrm{mon},t} = L_z + 0.65\,\lambda_0$), internal air-void exclusion radius ($r_{\mathrm{void}} = 0.25\,\lambda_0$), and sphere radii ($r = 2/13\,\lambda_0 \leftrightarrow 100\,\mathrm{nm}$ at $\lambda_0 = 650\,\mathrm{nm}$) are defined strictly in physical units; `n_mon_bad_cells = 0` is enforced at runtime. Because this study uses $L_x = L_y = 10\,\lambda_0$, $L_z = 2\,\lambda_0$, and 1–2 disorder seeds, it serves strictly as a **controlled full-vector Maxwell benchmark of absorption distortion, surface-wave excitation, and optical Drude Ag dissipation**, not a finite-size-scaling proof of a 3D mobility edge.

All 17 runs completed in Slurm job `64029136` (`00:01:20` on 128-core CPU node) with uniform monitor planes $z_{\mathrm{mon},r} = -0.65\,\lambda_0$, $z_{\mathrm{mon},t} = 2.65\,\lambda_0$, $L_{\mathrm{pad}} = 1.25\,\lambda_0$, $L_{\mathrm{sp}} = 1.0\,\lambda_0$, `n_mon_bad_cells = 0`, `11/11` bit-exact `grain_list_hash` pairings, and **`max |T_flux + R_flux + A_abs + U_rem - 1| = 8.327e-14`** (min `8.882e-16`):

| Run | `grain_list_hash` | $\Delta x/\lambda_0$ | $T_{\mathrm{flux}}$ | $R_{\mathrm{flux}}$ | $A_{\mathrm{abs}}$ | $U_{\mathrm{rem}}$ | $|e_{\mathrm{bal}}|$ | $w_{\mathrm{late}}^2$ | $\langle\rho^2\rangle_{\mathrm{late}}$ | decay |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `vac_dx16` | `08c62cfc454307a5` | 0.062500 | 0.4249 | 0.4495 | 0.0000 | 0.1256 | `1.13e-14` | 5.4915 | 16.2430 | 0.2031 |
| `diel_s101_lossless` | `616077286eaab438` | 0.062500 | 0.0688 | 0.2190 | 0.0000 | 0.7122 | `1.88e-14` | 1.9567 | 2.9474 | 0.0098 |
| `diel_s101_unif_0p15` | `616077286eaab438` | 0.062500 | 0.0191 | 0.0991 | 0.8080 | 0.0738 | `1.20e-14` | 1.9581 | 2.9581 | 0.1507 |
| `diel_s101_unif_0p50` | `616077286eaab438` | 0.062500 | 0.0019 | 0.0308 | 0.9669 | 0.0004 | `8.44e-15` | 1.9676 | 3.0155 | 0.5023 |
| `diel_s101_grain_0p15` | `616077286eaab438` | 0.062500 | 0.0310 | 0.1504 | 0.6964 | 0.1221 | `3.11e-15` | 2.2135 | 3.5174 | 0.1262 |
| `diel_s101_grain_0p50` | `616077286eaab438` | 0.062500 | 0.0079 | 0.1026 | 0.8858 | 0.0038 | `2.44e-15` | 3.7327 | 6.5047 | 0.3899 |
| `diel_s101_grain_0p50_dx24` | `616077286eaab438` | 0.041667 | 0.0103 | 0.1099 | 0.8756 | 0.0042 | `1.61e-14` | 4.0236 | 6.5396 | 0.3881 |
| `diel_s101_grain_1p50` | `616077286eaab438` | 0.062500 | 0.0008 | 0.0819 | 0.9166 | 0.0007 | `8.88e-16` | 9.6046 | 15.6581 | 0.6156 |
| `diel_s102_lossless` | `a4273581303c79a5` | 0.062500 | 0.0576 | 0.2250 | 0.0000 | 0.7175 | `2.11e-14` | 2.6721 | 3.7754 | 0.0094 |
| `diel_s102_unif_0p50` | `a4273581303c79a5` | 0.062500 | 0.0018 | 0.0353 | 0.9624 | 0.0004 | `8.55e-15` | 2.6907 | 3.8373 | 0.4654 |
| `diel_s102_grain_0p50` | `a4273581303c79a5` | 0.062500 | 0.0081 | 0.1121 | 0.8759 | 0.0039 | `1.78e-15` | 4.9863 | 7.5103 | 0.3511 |
| `pec_f15_int` | `f6bae9dd15f29d33` | 0.062500 | 0.2806 | 0.6055 | 0.0000 | 0.1140 | `1.89e-14` | 5.7706 | 8.1049 | 0.1399 |
| `pec_f48_int` | `cddfb4df7d0305a5` | 0.062500 | 0.0651 | 0.6530 | 0.0000 | 0.2818 | `2.26e-14` | 1.4426 | 2.7036 | -0.1779 |
| `pec_f48_ext` | `fcb83e2c399bc907` | 0.062500 | 0.0128 | 0.8894 | 0.0000 | 0.0978 | `9.77e-15` | 1.7890 | 3.6727 | -0.0811 |
| `ag650_f15_int` | `f6bae9dd15f29d33` | 0.062500 | 0.1340 | 0.4468 | 0.1506 | 0.2686 | `2.44e-14` | 2.3866 | 4.1625 | 0.0883 |
| `ag650_f48_int` | `cddfb4df7d0305a5` | 0.062500 | 0.0225 | 0.3460 | 0.2300 | 0.4016 | `3.02e-14` | 1.0497 | 2.0186 | -0.0086 |
| `ag650_f48_int_dx24` | `cddfb4df7d0305a5` | 0.041667 | 0.0396 | 0.3942 | 0.2278 | 0.3385 | `8.33e-14` | 1.0629 | 1.9903 | 0.0541 |

**Key quantitative contrasts (all exact paired `grain_list_hash` except external surface-wave control):**
1. **Uniform vs. grain-only dielectric loss ($n=3.0$, $f=0.40$):** Uniform loss absorbing `96.69%` (`seed 101`) or `96.24%` (`seed 102`) shifts $w_{\mathrm{late}}^2$ by only **`+0.56%`** (`1.9567 -> 1.9676`) and **`+0.69%`** (`2.6721 -> 2.6907`), consistent with the $O(\gamma_a^2/\omega_0^2)$ telegrapher bound of Theorem 1(b). In stark contrast, putting $\sigma = 4.50$ ($\gamma_g = 0.50$) **strictly inside dielectric grains** (lossless air gaps) absorbs slightly *less* total energy (`88.58%`, `87.59%`) yet **inflates $w_{\mathrm{late}}^2$ by `+90.76%` (`seed 101`, `1.9567 -> 3.7327`; `+105.6%` at $\Delta x=1/24$) and `+86.60%` (`seed 102`, `2.6721 -> 4.9863`)** — and by **`+390.85%`** (`9.6046`, nearly $5\times$) at $\gamma_g = 1.50$ — because high-index-confined paths decay faster than wider air-gap-guided paths.
2. **PEC localization vs. external surface-wave control:** Internal excitation drops $w_{\mathrm{late}}^2$ by **`4.00x`** from `5.7706` ($f=0.15$) to `1.4426` ($f=0.48$). External illumination (`pec_f48_ext`) drops transmission **`5.09x`** (`0.0651 -> 0.0128`) while **inflating $w_{\mathrm{late}}^2$ by `+24.01%`** (`1.4426 -> 1.7890`), confirming the surface-wave broadening mechanism highlighted in `arXiv:2606.04897v1`.
3. **Optical-frequency Drude Ag ($\lambda_0 = 650\,\mathrm{nm}$, $\varepsilon = -21.170 + 0.2068 i$):** Unlike lossless PEC, finite skin depth absorbs `15.06%` (`f=0.15`) to `23.00%` (`f=0.48`) of injected energy within $18\,T_0 = 39.0\,\mathrm{fs}$ while retaining more stored energy near the source ($U_{\mathrm{rem}} = 0.2686$ vs. `0.1140` at $f=0.15$; `0.4016` vs. `0.2818` at $f=0.48$), shrinking $w_{\mathrm{late}}^2$ by **`-58.64%`** (`5.7706 -> 2.3866`) at $f=0.15$ and **`-27.23%`** (`1.4426 -> 1.0497`) at $f=0.48$ over this finite window. (Hash-matched mesh check at `dx=1/16 -> 1/24`: `A_abs` changes `0.95%`, `w2_late` changes `1.25%`; subwavelength plasmonic gap sensitivity shifts `T_flux` from `0.0225` to `0.0396`.)
4. **Asymmetric vacuum baseline:** Because $z_{\mathrm{src}} = 0.6\,\lambda_0$ sits closer to $z_{\mathrm{mon},r} = -0.65\,\lambda_0$ (`1.25`) than to $z_{\mathrm{mon},t} = 2.65\,\lambda_0$ (`2.05`), `R_flux = 0.4495` slightly exceeds `T_flux = 0.4249` while `U_rem = 0.1256` remains inside the box at $t_{\max} = 12\,T_0$. (All dielectric/PEC/Ag comparisons use the exact same $z_{\mathrm{src}} = 0.6\,\lambda_0$ and monitor planes.)

---

## 4. Independent Zenodo `20937859` Reanalysis and Primary-Source Audit

All five open-data excerpts (`CC BY 4.0`, DOI `10.5281/zenodo.20937859`, companion to `arXiv:2605.25098v2`) are preserved unmodified in `data/zenodo_20937859/` and reanalyzed from scratch in `compute_heavy.py` and `verify.py`.

- **`Fig2_Spectra.txt` ($kr_{\mathrm{circ}} \in [0.62, 0.78]$, samples S1–S4; raw FFT grid $\Delta(kr)_{\mathrm{med}} = 0.000295$):** Peak-spacing ratio $\langle\tilde r\rangle = \langle\min(s_i, s_{i+1})/\max(s_i, s_{i+1})\rangle$ shifts strongly with prominence threshold: `0.6922 +/- 0.0133` (`prom=0.001`, 248 peaks), `0.6537 +/- 0.0165` (`0.005`, 193), **`0.6100 +/- 0.0191`** (`0.01`, 155), `0.5883 +/- 0.0241` (`0.02`, 114), and `0.5041 +/- 0.0311` (`0.05`, 74) — versus Poisson $2\ln 2 - 1 = 0.3863$ and GOE Wigner surmise $4 - 2\sqrt{3} = 0.5359$ (exact GOE $\approx 0.5307$). Because `Fig2_Spectra.txt` is an undeconvolved finite-window FFT (raw local maxima in S1 yield minimum spacing $3\Delta(kr)$ and $\langle\tilde r\rangle = 0.7376$), values above GOE reflect finite-linewidth/grid-spacing censoring and sidelobes, **not** a claim of intrinsic Wigner–Dyson repulsion.
- **`Fig2_Dt.txt` ($D(t) \propto t^{-\alpha}$ for $t \ge 100\,t_a$):** `S1`: `0.8739`, `S2`: `1.0912`, `S3`: `0.9666`, `S4`: `0.8627`, `average`: **`1.1548`** — broadly consistent with the asymptotic localized $1/t$ scaling ($\alpha = 1$).
- **`Fig2_spacing_histrogram.txt` (15 bins, $\Delta s = 0.4085$, original filename spelling preserved):** Bin fractions sum to `1.007093` (`142/141`), matching integer counts scaled by `141` (`N - 1`) rather than the printed `142` spacings. Against normalized bin probabilities ($N = 142$), $\chi^2_{\mathrm{Poisson}} = 35.8168$ (RMS `0.1128`) vs. $\chi^2_{\mathrm{GOE}} = 5.586\times 10^9$ (driven by the single outlier bin at $s = 6.107$).
- **`Fig3_radial_mode_profiles.csv` (10 modes):** Peak-onward full-tail fits give mean $k\xi/2 = 3.5653$ (median `3.4587`, geom. mean `3.2804`, with strong individual-mode fluctuations $R^2_{\log} = 0.18$–$0.87$), reflecting flatter tails at $kr \in [3, 5]$, whereas core fits on $kr \in [0.5, 2.5]$ give mean $(-1/\text{slope}) = 1.1266$ (and $-2/\text{slope} = 2.253$, close to printed `2.21`).
- **`FigA1_valley_profiles.csv` (5 dark valleys):** Peak-to-valley contrasts are `13.36, 16.91, 19.13, 12.92, 20.46` (matching the paper's "factor of 10–20"), with local parabolic core $R^2 = 0.9159$–`0.9818`.

### Primary-source audit (`checked_by_calculation` vs. `manual_reading_only`)

Every numerical check is recomputed dynamically with zero hardcoded verification flags:

**`checked_by_calculation` (verified dynamically in `compute_heavy.py` and `verify.py`):**
- `arXiv:2203.02842v2` SI Sec. 5.1 (PDF pp. 12–13): Exact SI skin depth of crystalline Al at 20 GHz ($\sigma_0 = 3.8\times 10^7\,\mathrm{S/m}$) is **`0.5773 um`** ($< 1\,\mu\mathrm{m}$); the printed CGS expression $(\lambda_0/2\pi)(\omega/2\pi\sigma_0)^{1/2}$ matches SI identically (`rel_err = 0.0`) with CGS $\sigma_{\mathrm{CGS}} = \sigma_{\mathrm{SI}}/(4\pi\varepsilon_0)$, but yields `0.05473 m` (**`94,803x`** too large) if evaluated with SI inputs without noting the unit switch. From $D = 1.9\times 10^9\,\mathrm{cm}^2/\mathrm{s}$ and $\alpha = 0.2\,\mathrm{cm}^{-1}$, the dimensionally corrected $\alpha = (D\tau_a)^{-1/2}$ gives $\tau_a = 13.1579\,\mathrm{ns}$. Porosity factor $(1-f)^{2/3}$ dropped between `2203.02842v2` and `2408.04853v1` equals `0.6466` ($f=0.48$) to `0.4775` ($f=0.67$).
- `arXiv:2408.04853v1` Eqs. (4)–(5) (PDF p. 5) & below Eq. (3) (PDF p. 3): SymPy series expansion confirms $\kappa_1 = 1$ and $\kappa_2 = 2/(3g)$; 60-dps tilted Bromwich inversion at $g = 1$ yields positive $P(s_a)$ at all tested points (`s_a = 0.1..3.5`). Standard Bevington $\Delta\chi^2 = 1$ gives $\Delta\nu = [0.5\,\partial^2\chi^2/\partial\nu^2]^{-1/2}$, exactly **`2.0x`** larger than the printed $[2\,\partial^2\chi^2/\partial\nu^2]^{-1/2}$.
- `arXiv:2606.04897v1` SM Eq. (S2) & $w_0$: SymPy dimension exponents confirm `[1/(k^2 ell) * C] = [1/D_B]` (non-erratum). Quadrature combination $\sqrt{[2.4/(2\sqrt{\ln 2})]^2 + 0.25^2} = 1.4629\,\mathrm{cm}$ matches printed $w_0 = 1.46\,\mathrm{cm}$ (non-erratum), vs. rectangular horn equivalent $\sqrt{4\times 5/(2\pi)} = 1.7841\,\mathrm{cm}$.
- `arXiv:2605.25098v2`: $k\xi/2 = 2.21$ gives $\xi/\lambda = 0.7035$ and $\xi/\lambda_{\mathrm{eff}} = 1.3155$ at $n_{\mathrm{eff}} = 1.87$ (non-erratum). Conditionally, if $k = k_0$ and $v_E = c/n_{\mathrm{eff}}$, $k_{\mathrm{eff}}\ell^* = 3 k_0 n_{\mathrm{eff}}^2 D/c = 2.2627$ (`1.87x` printed `1.21`); matched-index extrapolation length $z_0 = 2\ell^*/3$ at $X_L = 16$ multiplies $D$ by `1.1108`.

**`manual_reading_only` (printed-PDF/text inspection; cannot be proven purely by formula evaluation):**
- `arXiv:2203.02842v2` SI Sec. 5.1 (PDF pp. 12–13): unannounced switch from SI to CGS between consecutive paragraphs; missing `-1/2` exponent on printed $\alpha = (D\tau_a)^{-1}$.
- `arXiv:2203.02842v2` (PDF p. 4) vs. `arXiv:2408.04853v1` (PDF p. 2): $(1-f)^{2/3}$ factor dropped from mode count $N$.
- `arXiv:2408.04853v1` Table I (PDF p. 2): prints `+` instead of `±` in all four mobility-edge entries; Eq. (3) (PDF p. 3): prints $N(\Delta\omega_{\mathrm{fit}} r, L_i)$ in denominator vs. $N(\Delta\omega_{\mathrm{fit}}, L_i)$ in sum limit; private fitting code not inspected for the Bevington factor.
- `arXiv:2606.04897v1` SM (PDF pp. S4–S9): Eq. (S4) relies on Cobus et al. (`arXiv:1810.06945`) transverse cutoff $q_\perp^{\max} = 1/(3\ell)$ without explicitly quoting it; Fig. 4 caption cites Eq. (2) and Eq. (S12), while Fig. S3 caption cites (S11) and (S12).
- `arXiv:2605.25098v2` (PDF pp. 2, 5): Supplemental Material states peaks approaching the Fourier resolution limit were excluded when estimating $\langle g\rangle$; Zenodo filename `Fig2_spacing_histrogram.txt` retains original spelling.
- `arXiv:2106.13892v2` (*Rev. Mod. Phys.* **95**, 045003, 2023), Sec. VI.B (PDF p. 38) and Sec. VIII.A: frames 3D optical Anderson localization as open under $k_r\ell_s \approx 1$, emphasizing longitudinal near fields and structural correlations.

---

## 5. Limitations and Open Status of PC-1232

1. **PC-1232 remains open:** No visible or near-infrared experiment is performed here.
2. **Finite-size FDTD benchmark:** The 17 full-vector 3D ADE-Yee runs use $L_x = L_y = 10\,\lambda_0$, $L_z = 2\,\lambda_0$, and 1–2 seeds; they quantify absorption/surface-wave effects and exact energy conservation, not asymptotic 3D scaling or $\nu$.
3. **Representative dielectric extinction values:** In the Table 1 optical feasibility budget, `TiO2`, `GaP`, and `Si` extinction coefficients $k_{\mathrm{ext}}$ are explicitly labeled as representative order-of-magnitude values, not sample-specific measurements.
4. **No attribution of unlogged code internals:** For `arXiv:2408.04853v1` (Bevington factor) and `arXiv:2605.25098v2` ($v_E$ convention in $kl^*_{\mathrm{eff}}$), we report the exact factor implied by the printed formula without asserting which expression ran inside the authors' private code.
