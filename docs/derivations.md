# Derivations: Squeezed Light in Gravitational-Wave Detection

**EECE 480D/580B Final Project**

> This file is the spec that the code implements. Every formula in `src/theory.py` must point back to an equation number here (e.g. `# derivations.md Eq. (6.2)`).
>
> - Sources: every equation number, measured value and quoted formula has been checked against the cited paper. KLMTV equation numbers are the same in arXiv:gr-qc/0008026v2 and the *Phys. Rev. D* print.
> - All numerical values in Secs. 7–10 were computed with Python. Closed forms and numerical minimization agree to at least 4 decimal places. 
---

## 0. Question and scope

**Question:**
How do optical loss ($\eta$) and squeeze-angle phase noise (rms jitter $\theta$, plus an optional static offset $\delta_0$) limit the quantum-noise reduction from injecting squeezed vacuum into a gravitational-wave interferometer, and what is the optimal amount of squeezing given those imperfections?

**Observables calculated:**
1. Jitter-averaged quadrature noise variance $\langle V\rangle(r,\eta,\theta,\delta_0)$ in shot-noise units, and its minimum over $r$.
2. Quantum-noise-limited strain spectral density $S_h(f)$ for no squeezing, frequency-independent squeezing (FIS), and frequency-dependent squeezing (FDS), with and without loss and jitter. Loss is split into an injection part ($\eta_{\text{inj}}$) and a readout part ($\eta_{\text{ro}}$).

**What is varied, and over what range:**

| Parameter | Symbol | Range studied | Units |
|---|---|---|---|
| Squeeze factor | $r$ | 0 – 3.0 in steps of 0.05 (0 – 26 dB) | dimensionless |
| Total efficiency | $\eta = \eta_{\text{inj}}\eta_{\text{ro}}$ | 0.5, 0.7, 0.9, 1.0 | dimensionless |
| Loss split exponent ($\eta_{\text{inj}} = \eta^{s}$, $\eta_{\text{ro}} = \eta^{1-s}$) | $s$ | 0.5 (baseline, all results); 1 and 0 (brackets, low-frequency plots only) | dimensionless |
| RMS phase jitter | $\theta$ | 0, 10, 20, 30, 50 mrad | rad |
| Static squeeze-angle offset | $\delta_0$ | 0 (baseline); 0 – 50 mrad in Sec. 8.1 | rad |
| Frequency | $f = \Omega/2\pi$ | 10 Hz – 5 kHz | Hz |

**Why it matters for quantum sensing:**
Above about 100 Hz, ground-based detectors like Advanced LIGO are limited by quantum shot noise. Squeezed vacuum injected into the dark port lowers that noise without raising laser power, and LIGO and Virgo have used it in every observing run since O3. The benefit you actually get, though, is capped by loss and phase noise rather than by how strongly the light is squeezed. Knowing where the optimum lies tells you whether to build a stronger squeezer or reduce loss and jitter.

---

## 1. Conventions and units

| Convention | Choice |
|---|---|
| Quadratures | $\hat X = \hat a + \hat a^\dagger$, $\quad \hat P = -i(\hat a - \hat a^\dagger)$, so $[\hat X, \hat P] = 2i$ |
| Vacuum quadrature variance | $V_{\text{vac}} = 1$ (shot-noise units) |
| Squeeze operator | $\hat S(\xi) = \exp\!\big[\tfrac12(\xi^*\hat a^2 - \xi\,\hat a^{\dagger 2})\big]$, $\quad \xi = r e^{i\phi}$ |
| Sign convention | $r > 0$, $\phi = 0$ squeezes $\hat X$ |
| Squeezed quadrature for general $\phi$ | the quadrature at angle $\phi/2$, i.e. $\hat X_{\phi/2}$; see (2.2) |
| Squeezing level (injected) | $10\log_{10} e^{2r} = 20 r \log_{10} e \approx 8.686\,r$ dB |
| Observed noise reduction | $-10\log_{10} V$ dB (positive = quieter than vacuum) |
| Generic rotated quadrature | $\hat X_\zeta = \hat a e^{-i\zeta} + \hat a^\dagger e^{i\zeta} = \hat X\cos\zeta + \hat P\sin\zeta$ |
| Interferometer quadratures (Sec. 9) | KLMTV two-photon quadratures $a_1$ (amplitude), $a_2$ (phase), same normalization (vacuum spectral density = 1, KLMTV Eq. (26)) |
| Interferometer squeeze angle (Sec. 9) | $\lambda = \phi/2$: the squeezed quadrature is $a_1\cos\lambda + a_2\sin\lambda$. KLMTV's App. A writes this angle as $\phi$; it is our $\lambda$. |
| Spectral densities | single-sided, as in KLMTV |

Uncertainty relation in these units (Robertson–Schrödinger): $V_X V_P - \text{Cov}(X,P)^2 \ge 1$, which reduces to $V_X V_P \ge 1$ when $\text{Cov}(X,P) = 0$.

---

## 2. Squeezed vacuum: quadrature variances

**Bogoliubov transformation.** Write $\hat S = e^{\hat A}$ with $\hat A = \tfrac12(\xi^*\hat a^2 - \xi\,\hat a^{\dagger 2})$. The Hadamard lemma gives

$$\hat S^\dagger \hat a\,\hat S = e^{-\hat A}\hat a\,e^{\hat A} = \hat a - [\hat A,\hat a] + \tfrac{1}{2!}[\hat A,[\hat A,\hat a]] - \dots$$

From $[\hat a^{\dagger 2},\hat a] = -2\hat a^\dagger$ and $[\hat a^2,\hat a^\dagger] = 2\hat a$ we get $[\hat A,\hat a] = \xi\,\hat a^\dagger$ and $[\hat A,\hat a^\dagger] = \xi^*\hat a$, so $[\hat A,[\hat A,\hat a]] = r^2\hat a$. The even-order terms sum to $\hat a\cosh r$ and the odd-order terms to $-\hat a^\dagger e^{i\phi}\sinh r$:

$$\hat S^\dagger \hat a\, \hat S = \hat a\cosh r - \hat a^\dagger e^{i\phi}\sinh r. \tag{2.0}$$

Expectation values below are taken in the squeezed state $\hat S|0\rangle$, i.e. $\langle \hat O\rangle = \langle 0|\hat S^\dagger \hat O\hat S|0\rangle$ (Heisenberg picture).

For $\phi = 0$:

$$\hat S^\dagger \hat X \hat S = (\hat a + \hat a^\dagger)(\cosh r - \sinh r) = e^{-r}\hat X,$$
$$\hat S^\dagger \hat P \hat S = -i(\hat a - \hat a^\dagger)(\cosh r + \sinh r) = e^{+r}\hat P.$$

Taking vacuum expectation values ($\langle \hat X\rangle = \langle \hat P\rangle = 0$, $\langle \hat X^2\rangle = \langle\hat P^2\rangle = 1$, $\langle \hat X\hat P + \hat P\hat X\rangle = 0$):

$$V_X = e^{-2r}, \qquad V_P = e^{+2r}, \qquad \text{Cov}(X,P) \equiv \tfrac12\langle \hat X\hat P + \hat P\hat X\rangle = 0. \tag{2.1}$$

**Check:** ✅ $V_X V_P = 1$, so squeezed vacuum is a minimum-uncertainty state. $r = 0$ gives vacuum.

**General squeeze phase.** For any $\phi$, (2.0) gives $\hat S^\dagger \hat X_\zeta \hat S = \cosh r\,\hat X_\zeta - \sinh r\,\hat X_{\phi-\zeta}$. With the vacuum correlator $\tfrac12\langle\{\hat X_\alpha, \hat X_\beta\}\rangle_{\text{vac}} = \cos(\alpha - \beta)$:

$$V(\zeta) = \cosh 2r - \cos(2\zeta - \phi)\,\sinh 2r. \tag{2.2}$$

The squeezed quadrature (variance $e^{-2r}$) sits at $\zeta = \phi/2$ and the anti-squeezed one at $\phi/2 + \pi/2$. This is the bridge to Sec. 9, where the squeeze angle is $\lambda = \phi/2$. Setting $\delta = \zeta - \phi/2$ turns (2.2) into (4.2).

---

## 3. Optical loss as a beamsplitter

**Model.** A beamsplitter with power transmissivity $\eta$ mixes the signal mode $\hat a$ with an independent vacuum mode $\hat v$. The second port is required to keep $[\hat a_{\text{out}}, \hat a_{\text{out}}^\dagger] = 1$.

$$\hat a_{\text{out}} = \sqrt{\eta}\,\hat a + \sqrt{1-\eta}\,\hat v. \tag{3.1}$$

The other output, $\hat v_{\text{out}} = -\sqrt{1-\eta}\,\hat a + \sqrt\eta\,\hat v$, is the light lost from the system. It is discarded (traced out) and never measured. The quadratures transform in the same way as (3.1): $\hat X_{\text{out}} = \sqrt\eta\,\hat X + \sqrt{1-\eta}\,\hat X_v$.

**Variance:**

$$V_{\text{out}} = \eta\,V + (1-\eta)\,V_{\text{vac}} + 2\sqrt{\eta(1-\eta)}\,\text{Cov}(X, X_v).$$

The joint state is the product $\rho_a \otimes |0\rangle\langle 0|_v$, and $\hat X$, $\hat X_v$ act on different modes, so they commute. For a product state $\langle \hat X\hat X_v\rangle = \langle\hat X\rangle\langle\hat X_v\rangle$, so $\text{Cov}(X, X_v) = \langle \hat X\hat X_v\rangle - \langle\hat X\rangle\langle\hat X_v\rangle = 0$ identically. No assumption about the means is needed. With $V_{\text{vac}} = 1$:

$$V_{\text{out}} = \eta\,V + (1-\eta). \tag{3.2}$$

**Check:** ✅ $\eta = 1 \Rightarrow V$; $\eta = 0 \Rightarrow 1$ (pure vacuum). Loss pulls any variance linearly toward 1, and the floor is $1 - \eta$ even for infinite squeezing.

**Physical losses lumped into $\eta$** (total efficiency = product of the individual efficiencies):

*Injection side* (before the interferometer, product $= \eta_{\text{inj}}$):
- OPO escape efficiency
- Propagation and Faraday-isolator loss in the injection path
- Mode mismatch, squeezer → interferometer

*Readout side* (after the interferometer, product $= \eta_{\text{ro}}$):
- Mode mismatch, interferometer → output mode cleaner
- Output Faraday isolator and propagation in the readout path
- Output mode cleaner transmission
- Photodiode quantum efficiency

For the single-mode problem in Secs. 3–8, where a loss happens makes no difference: only the total $\eta = \eta_{\text{inj}}\eta_{\text{ro}}$ enters. In the interferometer (Sec. 9) it matters a lot at low frequency, so the two parts are kept separate there.

**OPO internal loss.** An OPO with internal loss is equivalent to a pure squeezer followed by a beamsplitter of transmissivity $\eta_{\text{esc}}$ (Collett and Gardiner 1984), so it is included in $\eta_{\text{inj}}$ and the squeezer output can be modelled as pure (Sec. 13, Assumption 1).

---

## 4. Phase rotation (squeeze-angle error)

**Rotated quadrature.** If the readout measures the quadrature at angle $\delta$ from the squeezed axis:

$$\hat X_\delta = \hat X\cos\delta + \hat P\sin\delta. \tag{4.1}$$

**Variance:**

$$V(\delta) = V_X\cos^2\delta + V_P\sin^2\delta + 2\sin\delta\cos\delta\;\text{Cov}(X,P).$$

The covariance is zero by (2.1). Then use $\cos^2\delta = \tfrac12(1+\cos 2\delta)$, $\sin^2\delta = \tfrac12(1-\cos 2\delta)$:

$$V(\delta) = e^{-2r}\cos^2\delta + e^{2r}\sin^2\delta = \cosh 2r - \cos 2\delta\,\sinh 2r. \tag{4.2}$$

**Check:** ✅ $\delta = 0 \Rightarrow e^{-2r}$; $\delta = \pi/2 \Rightarrow e^{2r}$. The anti-squeezed term is weighted by $\sin^2\delta \approx \delta^2$ but grows as $e^{2r}$. That's why small angles matter at high squeezing.

---

## 5. Loss and rotation together

**The order doesn't matter.** A rotation of mode $\hat a$ by $\delta$ is generated by $\hat n_a = \hat a^\dagger \hat a$. Two facts make the order of rotation and loss irrelevant:
1. The beamsplitter conserves total photon number, $[\hat U_{\text{BS}}, \hat n_a + \hat n_v] = 0$, so it commutes with the joint rotation $\hat R(\delta) = e^{-i\delta(\hat n_a + \hat n_v)}$.
2. The vacuum input is unchanged by rotation, $e^{-i\delta \hat n_v}|0\rangle = |0\rangle$, so rotating $\hat a$ alone before the beamsplitter is the same as applying the joint rotation.

So rotating and then losing equals losing and then rotating, and after the lost port is traced out the output mode is simply rotated by $\delta$. In quadrature form, rotating after the loss gives

$$\hat X_{\text{out},\delta} = \sqrt\eta\,\hat X_\delta + \sqrt{1-\eta}\,\hat X_{v,\delta},$$

and vacuum noise is the same in every direction: $\text{Var}(\hat X_{v,\delta}) = 1$ for every $\delta$. Only the squeezed part sees the angle.

**Combined variance at fixed $\delta$:** substitute (4.2) into (3.2):

$$V(\delta;\, r, \eta) = \eta\,\big[\cosh 2r - \cos 2\delta\,\sinh 2r\big] + (1-\eta). \tag{5.1}$$

---

## 6. Averaging over Gaussian phase jitter

**Assumptions on $\delta$:**
- **Distribution:** Gaussian, $\delta \sim \mathcal N(\delta_0, \theta^2)$.
- **Mean:** $\delta_0 = 0$ is the baseline used in Secs. 6–8 and in all plots unless stated otherwise. A static offset $\delta_0 \neq 0$ is handled exactly by (6.3)–(6.4) and Sec. 8.1.
- **Correlation:** statistically independent of the quantum fluctuations.
- **Timescale:** the average (6.2) holds however fast the jitter varies, provided the squeezed spectra are flat across the jitter bandwidth, which is true on the squeezer side (flat out to the MHz OPO linewidth); $\theta$ is then the total rms phase noise. It fails only for phase noise acting after a frequency-dependent element, such as between the filter cavity and the interferometer or at the homodyne readout (Sec. 13).
- **Angle range:** $V(\delta)$ has period $\pi$. A Gaussian wrapped onto one period has the same Fourier coefficient at $k = 2$ as the unwrapped Gaussian, so using the unwrapped Gaussian on $\mathbb R$ is exact here.

**Gaussian average.** Using the characteristic function of a Gaussian, $\langle e^{ik(\delta - \delta_0)}\rangle = e^{-k^2\theta^2/2}$, with $k = 2$ and $\delta_0 = 0$:

$$\langle \cos 2\delta\rangle = \text{Re}\,\langle e^{2i\delta}\rangle = e^{-2\theta^2}. \tag{6.1}$$

(Equivalently, $\frac{1}{\sqrt{2\pi}\theta}\int_{-\infty}^{\infty}\cos(2\delta)\,e^{-\delta^2/2\theta^2}\,d\delta = e^{-2\theta^2}$.)

**Result:** (5.1) is linear in $\cos 2\delta$, so the average passes straight through:

$$\boxed{\;\langle V\rangle(r,\eta,\theta) = \eta\,\big[\cosh 2r - e^{-2\theta^2}\sinh 2r\big] + (1-\eta)\;} \tag{6.2}$$

**Check:** ✅ $\theta = 0 \Rightarrow \eta e^{-2r} + 1 - \eta$. As $\theta \to \infty$, $\langle V\rangle \to \eta\cosh 2r + 1 - \eta \ge 1$: the angle is completely randomized, and squeezing only adds noise.

**Static offset.** With $\delta \sim \mathcal N(\delta_0, \theta^2)$, $\langle e^{2i\delta}\rangle = e^{2i\delta_0}e^{-2\theta^2}$, so

$$\langle \cos 2\delta\rangle = e^{-2\theta^2}\cos 2\delta_0, \tag{6.3}$$

$$\langle V\rangle(r,\eta,\theta,\delta_0) = \eta\,\big[\cosh 2r - e^{-2\theta^2}\cos 2\delta_0\,\sinh 2r\big] + (1-\eta). \tag{6.4}$$

$\delta_0 = 0$ recovers (6.2). For small angles $e^{-2\theta^2}\cos 2\delta_0 \approx e^{-2\theta_{\text{eff}}^2}$ with $\theta_{\text{eff}}^2 = \theta^2 + \delta_0^2$: to leading order, a static offset acts like extra rms jitter.

**Implementation (numerically stable form).** $\cosh 2r - c\sinh 2r$ subtracts two numbers of size $e^{2r}/2$ ($\approx 200$ at $r = 3$) and loses about 5 digits. Code the identical form

$$\langle V\rangle = \eta\,\big[e^{-2r} + (1-c)\sinh 2r\big] + 1-\eta, \qquad 1-c = -\operatorname{expm1}(-2\theta^2) + 2e^{-2\theta^2}\sin^2\delta_0, \tag{6.5}$$

with $c = e^{-2\theta^2}\cos 2\delta_0$. For the same reason compute $V_{\min}$ in (8.2)/(8.5) as $\eta\sqrt{(1-c)(1+c)} + 1-\eta$, and $r_{\text{opt}}$ as $\tfrac14\ln\big[(1+c)/(1-c)\big]$ with $1-c$ from (6.5). This matters for test 6: at $\theta = 0.1$ mrad, $(7.1) - (6.2) \approx \theta^2\langle V\rangle \sim 10^{-11}$, and the direct form gets the ratio in Sec. 7 wrong by 0.16%.

**Comparison with the form used in LIGO papers.** Tse et al. (2019), following Oelker et al. (2016, Eqs. (1)–(2)), insert the rms angle as if it were a fixed rotation: $V \approx \eta\,[e^{-2r}\cos^2\theta + e^{2r}\sin^2\theta] + 1 - \eta$. The exact Gaussian average (6.2) agrees with this to $O(\theta^2)$; the anti-squeezing weights differ by a relative $\tfrac23\theta^2$ (0.17% at 50 mrad). Say which form is used whenever comparing with those papers.

---

## 7. Small-jitter limit

Expand $e^{-2\theta^2} = 1 - 2\theta^2 + O(\theta^4)$:

$$\cosh 2r - (1 - 2\theta^2)\sinh 2r = e^{-2r} + 2\theta^2\sinh 2r = e^{-2r} + \theta^2\big(e^{2r} - e^{-2r}\big).$$

Drop $\theta^2 e^{-2r}$, which is small next to $e^{-2r}$:

$$\langle V\rangle \approx \eta\,\big[e^{-2r} + \theta^2 e^{2r}\big] + (1-\eta). \tag{7.1}$$

This is the same as substituting $\langle\cos^2\delta\rangle \approx 1$ and $\langle\sin^2\delta\rangle \approx \theta^2$ directly into (4.2).

**Range of validity:** two pieces are neglected: the $\theta^2 e^{-2r}$ term dropped above, and the $O(\theta^4)$ terms of $e^{-2\theta^2}$, which contribute $-\theta^4 e^{2r}$. Relative to the terms kept, each is $O(\theta^2)$. Expanding exactly (checked in sympy), the relative error of (7.1) with respect to (6.2) at $\eta = 1$ is

$$\frac{(7.1) - (6.2)}{(6.2)} = \theta^2 + O(\theta^4), \quad\text{uniformly in } r.$$

Numerically (evaluating (6.2) with (6.5)) it lies between $\theta^2$ and $1.0008\,\theta^2$ for every $r \in [0, 3]$ and $\theta \le 50$ mrad, with the maximum at $r = 3$, $\theta = 50$ mrad, and it is smaller for $\eta < 1$ because the loss term is exact. So (7.1) slightly *overestimates* $\langle V\rangle$, by at most 0.25% at 50 mrad. That covers every jitter value studied here.

---

## 8. Optimal squeezing ⭐ (headline result)

Write $c \equiv e^{-2\theta^2} \in (0, 1]$ and $f(r) = \cosh 2r - c\sinh 2r$, so that $\langle V\rangle = \eta f(r) + 1 - \eta$.

**Stationary point:**

$$\frac{\partial\langle V\rangle}{\partial r} = 2\eta\,\big[\sinh 2r - c\cosh 2r\big] = 0 \;\;\Longrightarrow\;\; \tanh 2r_{\text{opt}} = c = e^{-2\theta^2}.$$

$$\boxed{\;r_{\text{opt}}(\theta) = \tfrac12\,\text{artanh}\big(e^{-2\theta^2}\big) = \tfrac14\ln\frac{1 + e^{-2\theta^2}}{1 - e^{-2\theta^2}} = \tfrac14\ln\coth\theta^2\;} \tag{8.1}$$

For $\theta = 0$ ($c = 1$) there's no finite optimum, and more squeezing always helps, as expected.

**Minimum value.** At $\tanh 2r = c$: $\cosh 2r = 1/\sqrt{1-c^2}$ and $\sinh 2r = c/\sqrt{1-c^2}$, so $f_{\min} = (1 - c^2)/\sqrt{1-c^2} = \sqrt{1-c^2}$:

$$\boxed{\;V_{\min}(\eta,\theta) = \eta\sqrt{1 - e^{-4\theta^2}} + (1-\eta)\;} \tag{8.2}$$

**Small-$\theta$ forms.** With $1 - e^{-4\theta^2} \approx 4\theta^2$ and $\coth\theta^2 \approx 1/\theta^2$:

$$V_{\min} \approx 1 - \eta + 2\eta\theta, \qquad r_{\text{opt}} \approx \tfrac12\ln\frac{1}{\theta} \;\;\Longleftrightarrow\;\; e^{2r_{\text{opt}}} \approx \frac{1}{\theta}. \tag{8.3}$$

Equivalently, from (7.1): minimizing $e^{-2r} + \theta^2 e^{2r}$ balances the two terms, $e^{-2r} = \theta^2 e^{2r}$, so $e^{-2r_{\text{opt}}} = \theta$ and $V = 2\theta$. That's a useful one-line sanity argument for the report.

**Outside check.** Ganapathy et al. (2023, Eq. (7)) bound the measured squeezing by $10\log_{10}(2\theta_{\text{rms}} + \Lambda)$ with $\Lambda = 1 - \eta$. That is (8.3) with $2\eta\theta$ replaced by $2\theta$; the two agree to first order and differ by $2(1-\eta)\theta$.

**It's a minimum:**

$$f''(r) = 4\big[\cosh 2r - c\sinh 2r\big] = 4f(r) > 0 \quad\text{for all } r,$$

since $c \le 1$ and $\cosh 2r > \sinh 2r$. So $f$ is strictly convex and $r_{\text{opt}}$ is the global minimum.

**Why $r_{\text{opt}}$ doesn't depend on $\eta$:** loss enters as $\eta f(r) + \text{const}$, an affine map that doesn't move the location of the minimum. Physically, the vacuum that loss mixes in doesn't depend on $r$, so loss scales the squeezing benefit and the anti-squeezing penalty by the same factor $\eta$. The optimal squeeze level is set only by the competition between $e^{-2r}$ and $\theta^2 e^{2r}$. Loss changes how much you gain at the optimum, but not where it is.

**Two separate floors:** loss alone caps you at $V \ge 1 - \eta$, and jitter adds roughly $2\eta\theta$ on top. The maximum observable reduction is about $-10\log_{10}(1 - \eta + 2\eta\theta)$ dB, no matter how strong the squeezer is.

**Worked examples** (computed in Python; closed form (8.1)–(8.2) agrees with numerical minimization of (6.2) on $r \in [0, 3]$ to 4 decimals. Use these as regression tests):

| $\theta$ (mrad) | $\eta$ | $r_{\text{opt}}$ | Injected squeezing (dB) | $V_{\min}$ | Observed reduction (dB) | Small-$\theta$ $V_{\min}$ |
|---|---|---|---|---|---|---|
| 30 | 1.0 | 1.7533 | 15.23 | 0.05995 | 12.22 | 0.06000 |
| 30 | 0.7 | 1.7533 | 15.23 | 0.34196 | 4.66 | 0.34200 |
| 10 | 0.9 | 2.3026 | 20.00 | 0.11800 | 9.28 | 0.11800 |
| 50 | 0.9 | 1.4979 | 13.01 | 0.18978 | 7.22 | 0.19000 |
| 20 | 1.0 | 1.9560 | 16.99 | 0.03998 | 13.98 | 0.04000 |

Rows 1 and 2 show that $r_{\text{opt}}$ doesn't depend on $\eta$, while $V_{\min}$ is dominated by loss once $\eta < 1$. Row 2 is closest to a realistic detector: with 30% loss, the best you can observe is about 4.7 dB, even with 15 dB injected.

Row 3's optimum sits at exactly 20.00 dB ($r_{\text{opt}} = \ln 10$ to 6 digits, since $\coth\theta^2 \approx 1/\theta^2$). That is why the $r$ grid extends to 3.0 (26 dB): on a grid ending at 2.3, a bounded minimizer returns the endpoint and the $\theta = 10$ mrad curve never turns back up.

### 8.1 Static squeeze-angle offset

Replace $c$ by $c(\theta, \delta_0) = e^{-2\theta^2}\cos 2\delta_0$, from (6.4). Every step above goes through unchanged as long as $0 < c \le 1$, i.e. $|\delta_0| < \pi/4$:

$$r_{\text{opt}}(\theta,\delta_0) = \tfrac12\,\text{artanh}\big(e^{-2\theta^2}\cos 2\delta_0\big), \tag{8.4}$$

$$V_{\min}(\eta,\theta,\delta_0) = \eta\sqrt{1 - e^{-4\theta^2}\cos^2 2\delta_0} + (1-\eta) \;\approx\; 1 - \eta + 2\eta\sqrt{\theta^2 + \delta_0^2}. \tag{8.5}$$

For $|\delta_0| \ge \pi/4$, $c \le 0$ and the optimum is $r = 0$: squeezing only hurts.

**Example** ($\theta = 20$ mrad; values computed in Python):

| $\delta_0$ (mrad) | $r_{\text{opt}}$ | Injected (dB) | $V_{\min}$, $\eta = 1$ | Observed (dB), $\eta = 1$ | $V_{\min}$, $\eta = 0.7$ | Observed (dB), $\eta = 0.7$ | Small-angle $V_{\min}$, $\eta = 1$ |
|---|---|---|---|---|---|---|---|
| 0 | 1.9560 | 16.99 | 0.03998 | 13.98 | 0.32799 | 4.84 | 0.04000 |
| 10 | 1.9002 | 16.51 | 0.04470 | 13.50 | 0.33129 | 4.80 | 0.04472 |
| 20 | 1.7827 | 15.48 | 0.05653 | 12.48 | 0.33957 | 4.69 | 0.05657 |
| 30 | 1.6612 | 14.43 | 0.07203 | 11.42 | 0.35042 | 4.55 | 0.07211 |
| 50 | 1.4604 | 12.68 | 0.10747 | 9.69 | 0.37523 | 4.26 | 0.10770 |

A 30 mrad offset on top of 20 mrad jitter lowers the optimum injected squeezing from 17.0 to 14.4 dB and nearly doubles $V_{\min}$ at $\eta = 1$. With 30% loss, the observed reduction only drops from 4.84 to 4.55 dB: once loss dominates, angle errors matter much less.

### 8.2 Consistency with LIGO O4

Ganapathy et al. (2023) report, for O4: generated squeezing of 16.9 dB (H1) and 17 dB (L1, from a fit to their quantum-noise model), rms phase noise below 20 mrad, inferred total efficiency of at least 0.63 (H1) and 0.77 (L1), measured squeezing of 4.0 dB (H1) and 5.8 dB (L1) near 1 kHz, and measured anti-squeezing of 14.4 dB (H1) and 15.8 dB (L1). Put $r = 1.9457$ (16.9 dB, H1) or $r = 1.9572$ (17 dB, L1), $\theta = 20$ mrad and $\delta_0 = 0$ into (6.2), and into its anti-squeezed analogue $\eta\,[\cosh 2r + e^{-2\theta^2}\sinh 2r] + 1 - \eta$:

| Detector | $\eta$ (lower bound) | Model squeezing (dB) | Measured (dB) | Model anti-squeezing (dB) | Measured (dB) |
|---|---|---|---|---|---|
| H1 | 0.63 | 4.03 | 4.0 | 14.94 | 14.4 |
| L1 | 0.77 | 5.84 | 5.8 | 15.89 | 15.8 |

**Caveat:** this is a consistency check, not independent validation, because Ganapathy et al. inferred those efficiencies from their measurements with a model of the same kind. Also, $r_{\text{opt}}(20\text{ mrad}) = 1.956$ (16.99 dB) lands right at the generated level (16.9–17 dB). That's worth one sentence in the report, but don't claim it is *why* LIGO operates there: the operating point is also set by anti-squeezing in the radiation-pressure band.

---

## 9. Interferometer quantum noise (from KLMTV)

Source: H. J. Kimble, Y. Levin, A. B. Matsko, K. S. Thorne, S. P. Vyatchanin, *Phys. Rev. D* **65**, 022002 (2001), arXiv:gr-qc/0008026 (hereafter KLMTV).
Results (9.1), (9.2), the input–output relation, (9.4) and (9.5) all appear in KLMTV; equation numbers are given inline and are the same in arXiv v2 and the *Phys. Rev. D* print. (9.5) is also derived independently below. (9.6) and (9.6a)–(9.6c) are derived here.

**Configuration modelled:** a conventional interferometer, meaning a Michelson with Fabry–Pérot arm cavities and power recycling folded into the input power. It is tuned to the dark fringe, with lossless arms, and the phase quadrature is read out by homodyne detection.
**Simplifications compared with real Advanced LIGO:**
- No signal recycling. aLIGO uses resonant sideband extraction, which widens the detection bandwidth.
- No optical loss inside the interferometer arms.
- Quantum noise only (no seismic, thermal or other classical noise).
- Squeezer bandwidth assumed much larger than 5 kHz.

**From single-mode to sideband squeezing.** Secs. 2–8 use a single-mode squeezer. In the interferometer the squeezed vacuum is a two-mode state: KLMTV's squeeze operator (their Eq. (A5)) correlates the sidebands at $\omega_0 \pm \Omega$,

$$\hat S = \exp\!\big[r\big(\hat a_+\hat a_- e^{-2i\lambda} - \hat a_+^\dagger\hat a_-^\dagger e^{2i\lambda}\big)\big].$$

KLMTV's squeezed input is the state $\hat S|0\rangle$ (their Eq. (41)), so the noise operators are $\hat S^\dagger a_j \hat S$ (their Eq. (43)). Their Eq. (A8) is written for the opposite direction, $\hat S a_j \hat S^\dagger$. Since $\hat S^\dagger(r,\lambda) = \hat S(-r,\lambda)$ (their Eq. (A6)), $\hat S^\dagger a_j\hat S$ is (A8) with $r \to -r$. In the two-photon (Caves–Schumaker) formalism this is the same Bogoliubov matrix that (2.0) gives for $\hat X$, $\hat P$, with $\phi = 2\lambda$. (Reading (A8) directly as the transformation of the input would put the squeezed axis at $\lambda + \pi/2$.) So at each sideband frequency,

$$S_{a_\zeta}(\Omega) = \cosh 2r - \cos 2(\zeta - \lambda)\,\sinh 2r, \qquad a_\zeta \equiv a_1\cos\zeta + a_2\sin\zeta,$$

which is (2.2) with $\phi = 2\lambda$ and the variance replaced by the single-sided spectral density. Everything in Secs. 3–8 therefore carries over frequency by frequency. $r$ is independent of $\Omega$ only if the squeezer bandwidth is much larger than the detection band, as assumed here.

**Standard quantum limit:**

$$h_{\text{SQL}}(\Omega) = \sqrt{\frac{8\hbar}{m\,\Omega^2 L^2}} \qquad \text{(KLMTV Eq. (20))} \tag{9.1}$$

**Coupling constant:**

$$\mathcal{K}(\Omega) = \frac{2\,(I_0/I_{\text{SQL}})\,\gamma^4}{\Omega^2(\gamma^2 + \Omega^2)}, \qquad I_{\text{SQL}} = \frac{m L^2\gamma^4}{4\,\omega_0} \qquad \text{(KLMTV Eqs. (18), (19))} \tag{9.2}$$

- **Physical meaning of $\mathcal K$:** it measures how strongly radiation pressure turns amplitude fluctuations ($a_1$) into mirror motion and therefore into output phase fluctuations. It's large at low frequency, where free masses respond most ($\propto \Omega^{-2}$), and small at high frequency.
- **$I_0$:** carrier power at the beamsplitter's bright port, after power recycling (KLMTV Sec. II A). ✅ matches the definition used here.
- **$I_{\text{SQL}}$:** the input power at which the noise touches the SQL at $\Omega = \gamma$ (with $I_0 = I_{\text{SQL}}$ and $\Omega = \gamma$, (9.2) gives $\mathcal K = 1$ ✅).
- **$\gamma$:** arm-cavity half-bandwidth, $\gamma = Tc/4L$ for input-mirror power transmissivity $T$ (KLMTV Eq. (11)).

**Input–output relation** (lossless conventional interferometer, KLMTV Eq. (16); $\beta$ from KLMTV Eq. (17)):

$$b_1 = a_1 e^{2i\beta}, \qquad b_2 = (a_2 - \mathcal K a_1)\,e^{2i\beta} + \sqrt{2\mathcal K}\,\frac{h}{h_{\text{SQL}}}\,e^{i\beta}, \qquad \beta = \arctan(\Omega/\gamma).$$

Reading out $b_2$ and dividing by the signal coefficient gives the noise referred to strain:

$$h_n = \frac{h_{\text{SQL}}}{\sqrt{2\mathcal K}}\,(a_2 - \mathcal K a_1)\,e^{i\beta} \quad\Longrightarrow\quad S_h = \frac{h_{\text{SQL}}^2}{2\mathcal K}\; S_{a_2 - \mathcal K a_1}. \tag{9.3a}$$

**The angle $\Phi$:** define $\Phi \equiv \text{arccot}\,\mathcal K \in (0, \pi/2)$ (KLMTV Eq. (45)), so $\sin\Phi = 1/\sqrt{1+\mathcal K^2}$ and $\cos\Phi = \mathcal K/\sqrt{1+\mathcal K^2}$. Then

$$a_2 - \mathcal K a_1 = \sqrt{1+\mathcal K^2}\,\big(a_2\sin\Phi - a_1\cos\Phi\big). \tag{9.3}$$

So the interferometer effectively measures the input quadrature at angle $-\Phi$ (mod $\pi$) in the $(a_1, a_2)$ plane, amplified by $\sqrt{1+\mathcal K^2}$. At high frequency $\Phi \to \pi/2$ and it measures $a_2$, the phase quadrature (shot noise). At low frequency $\Phi \to 0$ and it measures $a_1$, the amplitude quadrature (radiation pressure).

**No squeezing, lossless** ($S_{a_1} = S_{a_2} = 1$, uncorrelated; KLMTV Eq. (27)):

$$S_h^{(0)}(\Omega) = \frac{h_{\text{SQL}}^2}{2}\left(\frac{1}{\mathcal K} + \mathcal K\right). \tag{9.4}$$

- $h_{\text{SQL}}^2/(2\mathcal K)$ is **shot noise**. It's $\propto (\gamma^2 + \Omega^2)$: flat below $\gamma$, then rising, with the amplitude spectral density $\propto f$ above the cavity pole.
- $h_{\text{SQL}}^2\mathcal K/2$ is **radiation-pressure noise**. It's $\propto \Omega^{-4}(\gamma^2+\Omega^2)^{-1}$, very steep at low frequency.
- They cross where $\mathcal K = 1$. By AM–GM, $\mathcal K + 1/\mathcal K \ge 2$, so $S_h^{(0)} \ge h_{\text{SQL}}^2$, with equality only at $\mathcal K = 1$. That's the SQL.

**With squeezed input, lossless.** Let the squeezed quadrature sit at angle $\lambda$ in the $(a_1, a_2)$ plane (variance $e^{-2r}$ along $a_1\cos\lambda + a_2\sin\lambda$, and $e^{+2r}$ perpendicular to it). The variance of the quadrature at angle $\zeta$ is $\cosh 2r - \cos 2(\zeta - \lambda)\sinh 2r$. With $\zeta = -\Phi$ from (9.3):

$$\boxed{\;S_h(\Omega) = \frac{h_{\text{SQL}}^2}{2\mathcal K}\,(1+\mathcal K^2)\,\big[\cosh 2r - \cos 2(\Phi + \lambda)\,\sinh 2r\big]\;} \tag{9.5}$$

This is KLMTV Eq. (46), written there as $\frac{h_{\text{SQL}}^2}{2}\big(\frac{1}{\mathcal K} + \mathcal K\big)\big[\cosh 2R - \cos 2(\lambda + \Phi)\sinh 2R\big]$; the two are identical since $\frac{1}{\mathcal K} + \mathcal K = (1+\mathcal K^2)/\mathcal K$.

> **Convention note:** $\lambda$ is the angle of the squeezed quadrature $a_1\cos\lambda + a_2\sin\lambda$, with $\lambda = \phi/2$ in terms of Sec. 1. With this convention the bracket contains $\cos 2(\Phi + \lambda)$, exactly as printed in KLMTV Eq. (46), and the FDS condition is $\lambda = -\Phi$ (KLMTV Eq. (47)). Checked numerically against $\text{Var}(a_2 - \mathcal K a_1)$ computed from the squeezed covariance matrix at 200 random $(\mathcal K, r, \lambda)$: agreement to $10^{-13}$, while the $\cos 2(\Phi - \lambda)$ form fails. Ganapathy et al. (2023, Eq. (4)) write the lossless bracket as $e^{-2r}\cos^2(\varphi - \theta(\Omega)) + e^{2r}\sin^2(\varphi - \theta(\Omega))$, with $\varphi$ the squeeze angle relative to the readout quadrature and $\theta(\Omega)$ an optomechanical angle (their Eq. (5)). Their $\theta(\Omega)$ is *not* the jitter $\theta$ used here. Comparing with the middle form of (4.2), the two agree when $\varphi - \theta(\Omega) \equiv \pm(\lambda + \Phi)$ (mod $\pi$); state the mapping if you quote it.

**Two squeezing strategies:**

| Strategy | Squeeze angle $\lambda$ | Bracket in (9.5) | High $f$ ($\Phi\to\pi/2$) | Low $f$ ($\Phi\to 0$) | At $\mathcal K = 1$ |
|---|---|---|---|---|---|
| FIS | $\lambda = \pi/2$ (squeeze phase quadrature $a_2$) | $\cosh 2r + \cos 2\Phi\,\sinh 2r$ | $e^{-2r}$ (shot noise reduced) | $e^{+2r}$ (radiation pressure increased) | $\cosh 2r > 1$ (worse than no squeezing) |
| FDS (ideal input filter) | $\lambda(\Omega) = -\Phi(\Omega)$ (mod $\pi$), KLMTV Eq. (47) | $e^{-2r}$ | $e^{-2r}$ | $e^{-2r}$ | $e^{-2r}$ (beats the SQL) |

So with FDS, $S_h = e^{-2r}S_h^{(0)}$ at every frequency (KLMTV Eq. (48)), and the noise can drop below $h_{\text{SQL}}^2$. The FIS result explains why LIGO added 300 m filter cavities for O4.

**Adding loss, jitter and offset.** Three steps, justified by Secs. 3–6:
1. **Injection loss** (efficiency $\eta_{\text{inj}}$, before the interferometer): the input quadratures become $\sqrt{\eta_{\text{inj}}}\,a + \sqrt{1-\eta_{\text{inj}}}\,v$. The vacuum $v$ is isotropic and is amplified by $(1 + \mathcal K^2)$ like any input noise, so the bracket $B$ becomes $\eta_{\text{inj}}B + (1-\eta_{\text{inj}})$.
2. **Jitter and offset:** $\lambda \to \lambda + \delta$ with $\delta \sim \mathcal N(\delta_0, \theta^2)$. As in (6.3), $\langle\cos 2(\Phi+\lambda+\delta)\rangle = e^{-2\theta^2}\cos 2(\Phi+\lambda+\delta_0)$; the zero-mean part of $\delta$ is symmetric, so the $\sin$ cross term averages to zero. This is squeeze-angle jitter on the injection side, before the filter cavity, where the squeezed spectra are flat, so by Sec. 6 its speed does not matter. Readout (homodyne-angle) phase noise is not modelled separately: it affects low frequencies less than squeeze-angle noise does, so folding it into $\theta$ overstates its effect below about 100 Hz.
3. **Readout loss** (efficiency $\eta_{\text{ro}}$, after the interferometer): $b_2 \to \sqrt{\eta_{\text{ro}}}\,b_2 + \sqrt{1-\eta_{\text{ro}}}\,n$. This attenuates the signal by $\sqrt{\eta_{\text{ro}}}$ and adds vacuum $n$ that is *not* amplified by $(1+\mathcal K^2)$. Referred to strain, it adds $(1-\eta_{\text{ro}})/\eta_{\text{ro}}$ inside the bracket of (9.3a).

$$\boxed{\;S_h(\Omega) = \frac{h_{\text{SQL}}^2}{2\mathcal K}\Big\{(1+\mathcal K^2)\big[\eta_{\text{inj}}\bar B(\Omega) + 1-\eta_{\text{inj}}\big] + \frac{1-\eta_{\text{ro}}}{\eta_{\text{ro}}}\Big\},\quad \bar B(\Omega) = \cosh 2r - e^{-2\theta^2}\cos 2(\Phi+\lambda+\delta_0)\,\sinh 2r\;} \tag{9.6}$$

The unsqueezed reference for the same detector is (9.6) with $r = 0$. Injection loss of vacuum is invisible ($\bar B = 1$), so only readout loss remains:

$$S_h^{(0)}(\Omega;\eta_{\text{ro}}) = \frac{h_{\text{SQL}}^2}{2\mathcal K}\Big[(1+\mathcal K^2) + \frac{1-\eta_{\text{ro}}}{\eta_{\text{ro}}}\Big]. \tag{9.6a}$$

$\eta_{\text{ro}} = 1$ gives (9.4).

**Effective efficiency.** Dividing (9.6) by (9.6a) gives, exactly and for both FIS and FDS,

$$\boxed{\;\frac{S_h(\Omega)}{S_h^{(0)}(\Omega;\eta_{\text{ro}})} = \eta_{\text{eff}}(\Omega)\,\bar B(\Omega) + 1 - \eta_{\text{eff}}(\Omega), \qquad \eta_{\text{eff}}(\Omega) = \frac{\eta_{\text{inj}}\,(1+\mathcal K^2)}{1+\mathcal K^2 + (1-\eta_{\text{ro}})/\eta_{\text{ro}}}\;} \tag{9.6b}$$

To see it, write $\varepsilon = (1-\eta_{\text{ro}})/\eta_{\text{ro}}$. The numerator of the ratio is $(1+\mathcal K^2)(\eta_{\text{inj}}\bar B + 1 - \eta_{\text{inj}}) + \varepsilon = (1+\mathcal K^2+\varepsilon)\,[\eta_{\text{eff}}\bar B + 1 - \eta_{\text{eff}}]$. So the interferometer improvement is the single-mode $\langle V\rangle$ of Sec. 6 with $\eta$ replaced by a frequency-dependent efficiency, and all of Sec. 8 carries over frequency by frequency with $\eta \to \eta_{\text{eff}}(\Omega)$. $\eta_{\text{eff}}$ falls monotonically as frequency rises.

**Limits of (9.6b):**
- $\eta_{\text{ro}} = 1$ ($s = 1$): $\eta_{\text{eff}} = \eta_{\text{inj}}$ at every frequency.
- **High frequency** ($\mathcal K \to 0$): $\eta_{\text{eff}} \to \eta_{\text{inj}}\eta_{\text{ro}} = \eta$. For FDS this is exactly $\langle V\rangle$ of (6.4), so the Sec. 8 results hold with the *total* efficiency.
- **Low frequency** ($\mathcal K \to \infty$): $\eta_{\text{eff}} \to \eta_{\text{inj}}$. Readout loss drops out, because its vacuum is not amplified by $(1+\mathcal K^2)$ while the radiation-pressure term is. This is consistent with KLMTV's remark that the squeezed-input interferometer is little affected by arm-cavity and output-train losses, though their argument rests on those losses being small next to $e^{-2R}$. (9.6b) shows that readout loss counts in full above the $\mathcal K = 1$ frequency.

**Loss split (decided: $s = 0.5$).**

$$\eta_{\text{inj}} = \eta^{s}, \qquad \eta_{\text{ro}} = \eta^{1-s}, \qquad s \in [0, 1]. \tag{9.6c}$$

$s = 1$ puts all loss at injection (most pessimistic for FDS at low frequency); $s = 0$ puts all of it at readout (most optimistic). Any $s \in [0, 1]$ keeps $0 < \eta_{\text{inj}}, \eta_{\text{ro}} \le 1$ for every $\eta \le 1$, and $\eta = 1$ means no loss on either side.

**Decision:** every result, table and plot uses $s = 0.5$, i.e. $\eta_{\text{inj}} = \eta_{\text{ro}} = \sqrt\eta$. The brackets $s = 1$ and $s = 0$ appear only as shaded bands on the low-frequency FDS and FIS plots. Reasons:
1. **It matches the measured budget.** In Ganapathy et al. (2023) the expected losses are split almost evenly, with $s = \ln\eta_{\text{inj}}/\ln(\eta_{\text{inj}}\eta_{\text{ro}})$ equal to 0.48 at H1 (injection 0.916, readout 0.91) and 0.58 at L1 (0.918, 0.94). $s = 0.5$ sits in that range and isn't tuned to either detector.
2. **Nothing favours one side for the unexplained loss.** Ganapathy et al. attribute the 10–25% they couldn't account for to mode mismatch and misalignment between the squeezed field, the interferometer cavities and the output mode cleaner, which touches both sides.
3. **Most results don't depend on it.** Above the $\mathcal K = 1$ frequency, $\eta_{\text{eff}} \to \eta$ for any $s$ (9.6b), so $s$ changes the *improvement* (9.7) only below about 100 Hz, and the brackets show that range. The absolute $\sqrt{S_h}$ does depend on $s$ at high frequency, where it scales as $1/\sqrt{\eta_{\text{ro}}}$ at fixed total $\eta$, because readout loss attenuates the signal: for $\eta = 0.7$ it is a factor $1/\sqrt{0.7} = 1.195$ higher at $s = 0$ than at $s = 1$. The unsqueezed reference (9.6a) scales the same way, so the factor cancels in the improvement.
4. **It's simple to state.** Equal efficiencies on both sides is one sentence in the report.

**Size of the effect** (FDS, $r = 1.7533$, $\theta = 0$, total $\eta = 0.7$; improvement (9.7) in dB, computed in Python):

| $f$ (Hz) | $\mathcal K$ | All loss at injection ($s = 1$) | All loss at readout ($s = 0$) | Baseline ($s = 0.5$: $\eta_{\text{inj}} = \eta_{\text{ro}} = 0.8367$) | $\eta_{\text{eff}}$, baseline |
|---|---|---|---|---|---|
| 10 | 198 | 4.93 | 15.23 | 7.25 | 0.8367 |
| 30 | 20.4 | 4.93 | 15.09 | 7.24 | 0.8363 |
| 100 | 1 | 4.93 | 6.96 | 5.84 | 0.7623 |
| 1000 | $2.0\times10^{-4}$ | 4.93 | 4.93 | 4.93 | 0.7000 |
| 5000 | $3.2\times10^{-7}$ | 4.93 | 4.93 | 4.93 | 0.7000 |

All three agree at high frequency; below 100 Hz, where the loss sits changes the answer by up to 10 dB.

**FDS optimum at every frequency.** For FDS ($\lambda = -\Phi$), $\bar B = \cosh 2r - e^{-2\theta^2}\cos 2\delta_0\sinh 2r$ is the same at every frequency, and by (9.6b) the noise is an increasing affine function of $\bar B$ at each $\Omega$ (since $\eta_{\text{eff}} > 0$). So the optimum $r$ is (8.4) at every frequency, with or without the loss split; only $V_{\min}$ changes, through $\eta_{\text{eff}}(\Omega)$. This ties the two halves of the project together.

**Sensitivity-improvement metric** (compare with the unsqueezed spectrum of the *same* detector, i.e. the same $\eta_{\text{ro}}$):

$$\text{Improvement (dB)} = 10\log_{10}\frac{S_h^{(0)}(\Omega;\eta_{\text{ro}})}{S_h(\Omega)} = 20\log_{10}\frac{\sqrt{S_h^{(0)}}}{\sqrt{S_h}}. \tag{9.7}$$

Positive means squeezing helps; negative (FIS at low $f$) means it hurts.

**FIS below the $\mathcal K = 1$ frequency.** For FIS ($\lambda = \pi/2$, $\delta_0 = 0$), $\bar B = \cosh 2r + e^{-2\theta^2}\cos 2\Phi\,\sinh 2r$, and $\cos 2\Phi \ge 0$ exactly when $\mathcal K \ge 1$. So below 100 Hz (fiducial parameters) any amount of frequency-independent squeezing raises the noise, and above it the high-frequency limit recovers Sec. 8.

**From improvement to detection range.** A $g$ dB improvement multiplies the range by $10^{g/20}$ and the surveyed volume by $10^{3g/20}$ *only* when the improvement is the same at all frequencies (lossless FDS, or the high-frequency limit). Otherwise the gain depends on where the improvement sits relative to the signal spectrum, through the matched-filter SNR; Ganapathy et al.'s 15–18% range gain in O4 came from the low-frequency improvement.

---

## 10. Parameter values

| Parameter | Symbol | Value | Units | Source |
|---|---|---|---|---|
| Arm length | $L$ | 4000 | m | LIGO arm length (≈ 3995 m; rounded); KLMTV fiducial |
| Laser wavelength | $\lambda_0$ | 1064 × 10⁻⁹ | m | Nd:YAG, LIGO |
| Carrier angular frequency | $\omega_0 = 2\pi c/\lambda_0$ | 1.7703 × 10¹⁵ | rad/s | computed |
| Test-mass mass | $m$ | 40 | kg | aLIGO test masses (KLMTV used 30 kg for LIGO-II) |
| Arm-cavity half-bandwidth | $\gamma$ | 2π × 100 | rad/s | KLMTV's fiducial choice (their $T \approx 0.033$, Eq. (11)); puts the SQL touch at 100 Hz |
| Input-mirror transmissivity | $T = 4L\gamma/c$ | 0.0335 | — | implied by $\gamma$ |
| SQL power | $I_{\text{SQL}}$ | ≈ 1.41 × 10⁴ | W | computed from (9.2); KLMTV quote ≈ 1.0 × 10⁴ W for $m = 30$ kg |
| Input power | $I_0$ | $= I_{\text{SQL}}$ | W | fiducial (KLMTV's choice too): SQL reached at $f = \gamma/2\pi = 100$ Hz |
| Arm circulating power at $I_0 = I_{\text{SQL}}$ | $(I_0/2)(4/T)$ | ≈ 840 | kW | computed |
| Reduced Planck constant | $\hbar$ | 1.054571817 × 10⁻³⁴ | J·s | CODATA |
| Total efficiency | $\eta$ | 0.5, 0.7, 0.9, 1.0 | — | illustrative. Measured: O3 L1 0.66 ± 0.02 (Tse et al. 2019; no H1 value reported); O4 inferred ≥ 0.63 (H1) and ≥ 0.77 (L1) (Ganapathy et al. 2023) |
| Loss split exponent | $s$ | 0.5 (baseline); 1 and 0 (brackets) | — | (9.6c): $\eta_{\text{inj}} = \eta^s$, $\eta_{\text{ro}} = \eta^{1-s}$. Decision and reasons in Sec. 9; Ganapathy et al. 2023 expected budget gives $s = 0.48$ (H1), 0.58 (L1) |
| Jitter values | $\theta$ | 0, 10, 20, 30, 50 | mrad | O3 L1 budget ≈ 15 mrad (Tse et al. 2019); O4 < 20 mrad (Ganapathy et al. 2023) |
| Static offset | $\delta_0$ | 0 (baseline); 0, 10, 20, 30, 50 in Sec. 8.1 | mrad | illustrative |
| Squeeze levels | $r$ | 0 – 3.0, step 0.05 (61 points) | — | 0 – 26 dB injected; contains $r_{\text{opt}}$ for every nonzero $\theta$ on the grid |
| Monte Carlo samples | $N$ | 10⁶ per grid point | — | statistical precision on $V$: 0.14% without jitter, up to about 0.28% with heavy jitter at $r = 3$ (Sec. 12) |
| Random seed | — | 12345 | — | set once in `src/config.py`; one independent child stream per grid point via `np.random.SeedSequence(12345).spawn(n)` |

> The $\gamma$ and $I_0$ choices follow KLMTV's fiducial LIGO-II design with $m$ updated to 40 kg. The model is a clean textbook interferometer, not a literal aLIGO noise budget: real aLIGO arm cavities have a narrower pole and use signal recycling to widen the band, which is not modelled. Say so in the report.

---

## 11. Limiting cases → test suite

Every row becomes one pytest in `tests/`.

| # | Condition | Expected result | Eq. | Test name |
|---|---|---|---|---|
| 1 | $r = 0$, any $\eta, \theta, \delta_0$ | $\langle V\rangle = 1$ | (6.4) | `test_no_squeezing` |
| 2 | $\eta = 0$, any $r, \theta, \delta_0$ | $\langle V\rangle = 1$ | (6.4) | `test_total_loss` |
| 3 | $\theta = 0$, $\delta_0 = 0$, $\eta = 1$ | $\langle V\rangle = e^{-2r}$ | (2.1) | `test_ideal_squeezing` |
| 4 | $\theta = 0$, $\delta_0 = 0$, general $\eta$ | $\langle V\rangle = \eta e^{-2r} + 1 - \eta$ | (3.2) | `test_loss_only` |
| 5 | numerical $\arg\min_r\langle V\rangle$ on $r \in [0, 3]$ with a bounded continuous minimizer (`xatol` $\le 10^{-8}$, not the 0.05-step $r$ grid), for $\eta \in \{0.5, 0.7, 0.9, 1.0\}$ and $\theta \in \{10, 20, 30, 50\}$ mrad | matches $r_{\text{opt}}$ to $10^{-4}$; same for every $\eta$. Exclude $\eta = 0$ ($\langle V\rangle \equiv 1$, no minimum). For $\theta = 0$ assert instead that $\langle V\rangle$ decreases monotonically in $r$ | (8.1) | `test_optimal_r` |
| 6 | $\theta \le 0.05$, $r \in [0, 3]$, all $\eta$ on the grid | $0 \le [(7.1) - (6.2)]/(6.2) \le 1.1\,\theta^2$ (actual maximum $1.0008\,\theta^2$), with (6.2) evaluated via (6.5) | (7.1), (6.5) | `test_small_jitter_limit` |
| 7 | $V_X V_P$ for squeezed vacuum | $= 1$ | (2.1) | `test_minimum_uncertainty` |
| 8 | $S_h$ with $r = 0$, any $\eta_{\text{inj}}$ | equals $S_h^{(0)}$ from (9.6a) for all $\Omega$; equals (9.4) when $\eta_{\text{ro}} = 1$ | (9.6a) | `test_unsqueezed_spectrum` |
| 9 | $S_h^{(0)}(\Omega) \ge h_{\text{SQL}}^2(\Omega)$, $\eta_{\text{ro}} = 1$ | equality at the $\mathcal K = 1$ frequency (100 Hz) | (9.4) | `test_sql_bound` |
| 10 | FDS, lossless | $S_h/S_h^{(0)} = e^{-2r}$ at all $\Omega$ | (9.5) | `test_fds_broadband` |
| 11 | FIS, $\Omega \gg \gamma$ and $\Omega \ll \gamma$ | ratio $\to e^{-2r}$ and $\to e^{+2r}$ | (9.5) | `test_fis_limits` |
| 12 | FDS with $\eta_{\text{inj}}, \theta, \delta_0$; $\eta_{\text{ro}} = 1$ | $S_h/S_h^{(0)} = \langle V\rangle$ from (6.4) at all $\Omega$ | (9.6) | `test_fds_matches_variance` |
| 13 | Tables in Sec. 8, 8.1, 8.2 and 9 | match to the digits shown | (8.1)–(8.5), (9.6)–(9.7) | `test_worked_examples` |
| 14 | Monte Carlo vs. analytic | both checks of Sec. 12 pass | Sec. 12 | `test_monte_carlo_agreement` |
| 15 | Split loss, FIS and FDS, any $\Omega$ in 10 Hz – 5 kHz, random $\eta_{\text{inj}}, \eta_{\text{ro}} \in (0, 1]$, $r$, $\theta$, $\delta_0$ | $S_h/S_h^{(0)} = \eta_{\text{eff}}\bar B + 1 - \eta_{\text{eff}}$, relative $10^{-12}$ | (9.6b) | `test_effective_efficiency` |
| 16 | Limits of $\eta_{\text{eff}}$ on the $(\eta, s)$ grid | $\eta_{\text{eff}}(5\text{ kHz}) = \eta_{\text{inj}}\eta_{\text{ro}}$ to relative $10^{-6}$; $\eta_{\text{eff}}(10\text{ Hz}) = \eta_{\text{inj}}$ to relative $10^{-4}$ (actual maximum $2.6\times10^{-5}$) | (9.6b) | `test_eta_eff_limits` |
| 17 | Static offset | (6.4) at $\delta_0 = 0$ equals (6.2); numerical argmin of (6.4) matches (8.4) to $10^{-4}$; $r_{\text{opt}}$ decreases as $\delta_0$ grows | (6.4), (8.4), (8.5) | `test_static_offset` |
| 18 | Loss split validity | for $s \in \{0, 0.5, 1\}$ and every $\eta$ on the grid, $0 < \eta_{\text{inj}}, \eta_{\text{ro}} \le 1$; $\eta = 1$ gives both $= 1$; $S_h > 0$ on the full $(r, \eta, \theta, s, f)$ grid; `strain_psd` raises `ValueError` if either efficiency is outside $(0, 1]$ | (9.6c) | `test_loss_split_valid` |
| 19 | Independent propagation of the $2\times2$ input covariance matrix: average $R(\lambda+\delta)\,\mathrm{diag}(e^{-2r}, e^{2r})\,R^T$ over $\delta \sim \mathcal N(\delta_0, \theta^2)$ by Gauss–Hermite quadrature (not with $e^{-2\theta^2}$), then injection loss, $a_2 - \mathcal K a_1$, readout loss; FIS and FDS, $\theta \in \{0, 20, 50, 300\}$ mrad, $\delta_0 \in \{0, 30\}$ mrad | equals $S_h$ from (9.6), relative $10^{-10}$ | (9.6) | `test_covariance_propagation` |

---

## 12. Monte Carlo check (independent of the analytic formula)

**Why sampling is valid:** squeezed vacuum, vacuum, beamsplitters and phase rotations are all Gaussian states and Gaussian operations. A Gaussian state's Wigner function is a positive Gaussian distribution, and Gaussian operations act on it as linear maps of the phase-space variables. Sample moments from it are unbiased estimators of every symmetrically ordered moment, including all the quadrature variances used here. This is what makes the method valid. The *model* it simulates (beamsplitter loss, Gaussian jitter) is the same as in the analytic calculation; see "What it does not test" below.

**Algorithm (doesn't use Eqs. 3.2–6.4 anywhere):**
1. Sample the squeezed state: $X_i \sim \mathcal N(0, e^{-2r})$, $P_i \sim \mathcal N(0, e^{2r})$, independent, for $i = 1 \ldots N$.
2. Sample vacuum: $X_{v,i}, P_{v,i} \sim \mathcal N(0, 1)$, independent.
3. Beamsplitter: $X'_i = \sqrt\eta\,X_i + \sqrt{1-\eta}\,X_{v,i}$, and likewise $P'_i$.
4. Jitter: $\delta_i \sim \mathcal N(\delta_0, \theta^2)$; measured value $Y_i = X'_i\cos\delta_i + P'_i\sin\delta_i$.
5. Estimate $\hat V = \frac{1}{N-1}\sum_i (Y_i - \bar Y)^2$.

**Statistical uncertainty of $\hat V$.** For i.i.d. samples, $\text{Var}(\hat V) \approx (\mu_4 - V^2)/N$, where $\mu_4$ is the fourth central moment. For Gaussian data $\mu_4 = 3V^2$, so

$$\sigma_{\hat V} \approx V\sqrt{\frac{2}{N-1}}. \tag{12.1}$$

With jitter, $Y$ is a *mixture* of Gaussians with different variances, so it has heavier tails than a Gaussian and $\mu_4 > 3V^2$. The test must therefore use the sample fourth moment:

$$\hat\sigma_{\hat V}^2 \approx \frac{\hat\mu_4 - \hat V^2}{N}. \tag{12.2}$$

On this grid, (12.1) underestimates $\sigma_{\hat V}$ by up to a factor of 2 (1.99 at $r = 3$, $\theta = 50$ mrad). The relative precision at $N = 10^6$ is then about 0.28% instead of 0.14%.

**Agreement criterion.** The grid has $61\ r \times 4\ \eta \times 5\ \theta = 1220$ points. Each point uses its own independent random stream, so the residuals are independent; reusing the same normal draws across $r$ values would correlate them and invalidate check 2. Two checks:
1. **Worst point:** $|\hat V - \langle V\rangle| < 5\hat\sigma_{\hat V}$ at every point. The chance that at least one of 1220 independent points exceeds $5\sigma$ by chance is $7\times10^{-4}$. A $3\sigma$ cut would fail with 96% probability, and a $4\sigma$ cut with 7%.
2. **Distribution:** the normalized residuals $z = (\hat V - \langle V\rangle)/\hat\sigma_{\hat V}$ have $|\text{mean}| < 4/\sqrt n$ and $|\text{std} - 1| < 4/\sqrt{2n}$, with $n = 1220$ (tolerances 0.115 and 0.081).

With a fixed seed both checks are deterministic: they either pass for that seed or they don't. The thresholds make a false failure unlikely for any seed. The figure also shows the normalized residuals, which should scatter as $\mathcal N(0,1)$.

**What this check establishes:** the algebra of Secs. 3–6 is correct, and so is its implementation in `theory.py`. That covers the vanishing cross terms, the claim that loss and rotation commute, and the Gaussian averages (6.1) and (6.3). It is also consistent with the closed-form optimum, but only to the grid resolution ($\pm 0.025$ in $r$): at $\theta = 30$ mrad, 10 out of 10 seeds put the Monte Carlo minimum at the grid point $r = 1.75$, against $r_{\text{opt}} = 1.7533$. Test 5, not the Monte Carlo, checks the optimum to $10^{-4}$.

**What it does *not* test:**
- The physical model itself. Both methods assume Gaussian states, loss as a beamsplitter, and Gaussian jitter, so any error in those assumptions would affect both the same way.
- The interferometer formula (9.5)–(9.6) beyond the FDS reduction. *Optional extension:* sample $(a_1, a_2)$, form $a_2 - \mathcal K a_1$ at each frequency, add readout vacuum, and compare with (9.6).
- Non-Gaussian effects. *Optional extension:* compute (6.2) and the general-phase variance (2.2) in a truncated Fock basis with QuTiP. That's fully independent of the Gaussian-sampling argument. Getting $V_X$ to $10^{-4}$ needs about 150 Fock states at $r = 1.5$ but about 3400 at $r = 3$, so either restrict this check to $r \le 1.5$ or show convergence in the cutoff.

---

## 13. Assumptions and limitations

**Assumptions (stated in the report):**
1. Gaussian states and linear optics only. The squeezed state at the squeezer output is pure; OPO internal loss is included as the escape efficiency in $\eta_{\text{inj}}$, which is equivalent (Sec. 3).
2. Loss is split into an injection part ($\eta_{\text{inj}}$, before the interferometer) and a readout part ($\eta_{\text{ro}}$, after it), each modelled as one beamsplitter (Secs. 3 and 9), with the split set by (9.6c) at $s = 0.5$ ($\eta_{\text{inj}} = \eta_{\text{ro}} = \sqrt\eta$). Mode mismatch is treated as pure loss.
3. Phase jitter is Gaussian with mean $\delta_0$ (baseline 0), independent of the quantum noise, and acts on the squeeze angle on the injection side, before the filter cavity. It's the same at every frequency. Its speed doesn't matter as long as it stays well inside the squeezer bandwidth (Sec. 6). Homodyne-angle (readout) phase noise is not modelled separately; folding it into $\theta$ overstates its effect below the $\mathcal K = 1$ frequency (Sec. 9).
4. Interferometer: conventional configuration, lossless arms, no signal recycling, quantum noise only, squeezer bandwidth much larger than the detection band.
5. FDS uses an ideal, lossless input filter that produces exactly $\lambda(\Omega) = -\Phi(\Omega)$. For this conventional configuration KLMTV realize it with two detuned Fabry–Pérot filter cavities in series.

**Main limitation that affects the conclusion:**
The optimum (8.1)/(8.4) assumes Gaussian phase noise and losses that act as pure beamsplitter loss. Mode mismatch is not purely loss: it can couple in anti-squeezed noise in a phase- and frequency-dependent way (McCuller et al. 2021). Within this model class (Gaussian states, beamsplitter losses, Gaussian phase noise), (8.1)–(8.2) with $\eta \to \eta_{\text{eff}}(\Omega)$ of (9.6b) are an *upper bound* on the achievable benefit at each frequency for given $(\eta_{\text{inj}}, \eta_{\text{ro}}, \theta)$, since any static offset only lowers $c$ (Sec. 8.1). With the *total* $\eta$ the bound holds only above the $\mathcal K = 1$ frequency: for $\eta = 0.7$, $s = 0.5$ and $\theta = 30$ mrad, (8.2) gives 4.66 dB, while FDS reaches 6.71 dB at 10 Hz ($\eta_{\text{eff}} = 0.837$). Effects outside the model, such as mismatch-induced phase-dependent noise, are not covered by that bound.

**Effects deliberately left out:**
- Phase noise acting after a frequency-dependent element (between the filter cavity and the interferometer, or at the homodyne readout) with bandwidth comparable to the spectral features there, and squeezer-side jitter approaching the OPO linewidth (Sec. 6)
- Homodyne-angle phase noise as a separate term (Sec. 9)
- Frequency-dependent phase noise and loss
- Filter-cavity loss and detuning errors, which degrade FDS at low frequency (Kwee et al. 2014)
- Phase- and frequency-dependent effects of mode mismatch (McCuller et al. 2021)
- Signal recycling and optical-spring dynamics (Buonanno and Chen 2001)
- All classical noise (seismic, thermal, suspension, laser)

---

## 14. Equation → code map

Suggested names. Claude Code can rename them, but update this table if it does.

| Eq. | Quantity | Function in `src/` |
|---|---|---|
| Sec. 1 | injected squeezing level in dB | `theory.squeezing_db(r)` |
| (2.1) | squeezed variances | `theory.squeezed_variances(r)` |
| (2.2) | variance for general squeeze phase | `theory.quadrature_variance(r, phi, zeta)` |
| (3.2) | loss | `theory.apply_loss(V, eta)` |
| (4.2) | rotated variance | `theory.rotated_variance(r, delta)` |
| (6.2), (6.4), (6.5) | jitter-averaged variance (with optional offset), coded in the stable form (6.5) | `theory.mean_variance(r, eta, theta, delta0=0.0)` |
| (7.1) | small-jitter approximation | `theory.mean_variance_small_theta(r, eta, theta)` |
| (8.1), (8.2), (8.4), (8.5) | optimum (with optional offset) | `theory.r_opt(theta, delta0=0.0)`, `theory.v_min(eta, theta, delta0=0.0)` |
| (9.1) | $h_{\text{SQL}}$ | `theory.h_sql(Omega, params)` |
| (9.2) | $\mathcal K$, $I_{\text{SQL}}$ | `theory.kappa(Omega, params)`, `theory.i_sql(params)` |
| Sec. 10 | implied $T$, arm circulating power | `theory.mirror_transmissivity(params)`, `theory.arm_power(params)` |
| (9.3) | $\Phi$ | `theory.phi(Omega, params)` |
| (9.4), (9.6a) | unsqueezed noise ((9.4) is `eta_ro=1`) | `theory.strain_psd_unsqueezed(Omega, params, eta_ro=1.0)` |
| (9.6) | noise with squeezing, split loss, jitter, offset; raises `ValueError` unless $0 < \eta_{\text{inj}}, \eta_{\text{ro}} \le 1$ | `theory.strain_psd(Omega, params, r, eta_inj, eta_ro, theta, delta0=0.0, mode="FIS"\|"FDS")` |
| (9.6b) | effective efficiency | `theory.eta_eff(Omega, params, eta_inj, eta_ro)` |
| (9.6c) | loss split | `theory.loss_split(eta, s=0.5)` → `(eta_inj, eta_ro)` |
| (9.7) | improvement in dB | `theory.improvement_db(S_reference, S)` |
| Sec. 12 | Monte Carlo, returns $(\hat V, \hat\sigma_{\hat V})$ using (12.2) | `montecarlo.sample_variance(r, eta, theta, N, rng, delta0=0.0)` |
| Sec. 12 | Monte Carlo over a grid, one child stream per point | `montecarlo.run_grid(r, eta, theta, N, seed)` |
| Sec. 10 | parameters + seed | `config.py` |

---

## 15. References

1. C. M. Caves, "Quantum-mechanical noise in an interferometer," *Phys. Rev. D* **23**, 1693 (1981). *Original proposal for squeezed-vacuum injection.*
2. H. J. Kimble, Y. Levin, A. B. Matsko, K. S. Thorne, S. P. Vyatchanin, "Conversion of conventional gravitational-wave interferometers into quantum nondemolition interferometers by modifying their input and/or output optics," *Phys. Rev. D* **65**, 022002 (2001), arXiv:gr-qc/0008026. *Source of (9.1) [Eq. 20], (9.2) [Eqs. 18–19], the input–output relation [Eqs. 16–17], $\gamma$ [Eq. 11], the vacuum normalization [Eq. 26], (9.4) [Eq. 27], the squeezed input state and noise operators [Eqs. 41, 43], $\Phi$ [Eq. 45], (9.5) [Eq. 46], the FDS condition [Eqs. 47–48], the two-mode squeeze operator [App. A, Eqs. A5–A8; (A8) is written for $\hat S a\hat S^\dagger$], and the two-cavity input filter [abstract]. Equation numbers are the same in arXiv v2 and the *Phys. Rev. D* print.*
3. C. C. Gerry and P. L. Knight, *Introductory Quantum Optics* (Cambridge University Press, 2005). *Squeezed states, Bogoliubov transform, beamsplitter loss (Secs. 2–3).* ✏️ swap for your course textbook if different.
4. M. Tse *et al.*, "Quantum-Enhanced Advanced LIGO Detectors in the Era of Gravitational-Wave Astronomy," *Phys. Rev. Lett.* **123**, 231107 (2019). *First squeezing in LIGO observing runs (O3). L1 total efficiency 0.66 ± 0.02, inferred from measured squeezing and anti-squeezing; L1 phase-noise budget ≈ 15 mrad (phase-lock residuals plus an rf-sideband term); no H1 values for either. Loss and phase-noise formulas taken from Ref. 7, Eqs. (1)–(2).*
5. D. Ganapathy *et al.* (LIGO O4 Detector Collaboration), "Broadband Quantum Enhancement of the LIGO Detectors with Frequency-Dependent Squeezing," *Phys. Rev. X* **13**, 041021 (2023). *300 m filter cavities; FDS in practice. Eq. (4): lossless squeezing model with an optomechanical angle $\theta(\Omega)$; Eq. (7): bound $N_{\text{dB}} \ge 10\log_{10}(2\theta_{\text{rms}} + \Lambda)$. Measured 4.0 dB (H1) and 5.8 dB (L1) near 1 kHz; anti-squeezing 14.4 and 15.8 dB; generated 16.9 dB (H1) and 17 dB (L1, from a model fit); inferred total efficiency ≥ 0.63 (H1), ≥ 0.77 (L1); expected injection 0.916/0.918, readout 0.91/0.94; unexplained loss ≈ 25% (H1) and 10% (L1), attributed to mode mismatch; phase noise < 20 mrad; BNS range +15–18% relative to no squeezing.*
6. C. M. Caves and B. L. Schumaker, "New formalism for two-photon quantum optics," *Phys. Rev. A* **31**, 3068 (1985). *Two-photon quadratures; justifies applying Secs. 2–8 sideband by sideband (Sec. 9).*
7. E. Oelker *et al.*, "Ultra-low phase noise squeezed vacuum source for gravitational wave detectors," *Optica* **3**, 682 (2016). *Loss and phase-noise formulas used by LIGO. Eq. (1): quadrature variance $V(\varphi)$ with the total efficiency inside; Eq. (2): $V'(\varphi) = V(\varphi)\cos^2\theta_{\text{rms}} + V(\varphi+\pi/2)\sin^2\theta_{\text{rms}}$, the fixed-angle form (Sec. 6).*
8. L. McCuller *et al.*, "LIGO's quantum response to squeezed states," *Phys. Rev. D* **104**, 062006 (2021). *Mode mismatch and frequency-dependent degradation of squeezing (Sec. 13).*
9. P. Kwee, J. Miller, T. Isogai, L. Barsotti, M. Evans, "Decoherence and degradation of squeezed states in quantum filter cavities," *Phys. Rev. D* **90**, 062006 (2014). *Filter-cavity loss and detuning errors (Sec. 13).*
10. A. Buonanno and Y. Chen, "Quantum noise in second generation, signal-recycled laser interferometric gravitational-wave detectors," *Phys. Rev. D* **64**, 042006 (2001). *Signal-recycled generalization of KLMTV (Sec. 13).*
11. M. J. Collett and C. W. Gardiner, "Squeezing of intracavity and traveling-wave light fields produced in parametric amplification," *Phys. Rev. A* **30**, 1386 (1984). *OPO output spectra; internal loss acts as an escape-efficiency beamsplitter (Sec. 3).*
12. ✏️ Any lecture notes or other references used.

