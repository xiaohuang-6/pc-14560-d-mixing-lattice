# PC-014560: Exact Mixing/Renormalization Proofs, Certified Smearing-Kernel Asymptotics, Finite-Volume Envelope Analysis (arXiv:2606.14349), Coupled $K$-Matrix $\epsilon \to 0$ Uncertainty Budgets, and ISO C++17 HLT Reconstruction

**Classification:** `partial result` (advancing the open analytical and computational core of PC-014560; no new gauge configurations, lattice four-point correlators, or first-principles $\Gamma_{12}$ predictions are claimed).

**Problem statement:** Determine the Standard Model long-distance absorptive amplitude $\Gamma_{12}$ for $D^0$–$\bar D^0$ mixing from lattice QCD at physical quark masses in a stated flavor-state phase convention, and quantify the uncertainty from restoring the on-shell energy constraint as the auxiliary smearing $\epsilon$ is removed after the infinite-volume limit and lattice-spacing effects are controlled.

---

## 1. Executive Summary of Verified Results

This contribution delivers five coupled direct-physics modules plus a zero-dependency ISO C++17 solver, 19 verbatim-verified primary-source errata (`E1`–`E17`, `E19`–`E20`: 5 major, 7 moderate, 7 minor), and 1 withdrawn entry offered as a suggested refinement (`E18`, formerly listed as a major erratum):

1. **Exact SymPy proofs (`src/mod1_uspin_renorm_sympy.py`):** Verified the $2\times 2$ non-Hermitian Hamiltonian $\mathbf{M} - \frac{i}{2}\mathbf{\Gamma}$, flavor-phase rephasing invariance, CP-conserving sign convention ($\mathrm{CP}|D^0\rangle = -|\bar D^0\rangle$), CKM/U-spin multiplet decomposition ($\lambda_d + \lambda_s + \lambda_b = 0$), $\mathcal{O}(\varepsilon_U^2)$ vanishing of $\Gamma_2$, split-even propagator identity, explicit $4\times 4$ Minkowski Weyl-basis Dirac Fierz matrix $\boldsymbol{M}^\pm$ (proving involution, **not** unitarity), $SU(4)$ dimension sum $256$, $SU(4)_L\times SU(4)_R$ chiral decomposition, exact tracelessness (zero penguin mixing) of $Q_\pm^{\bar s s} - Q_\pm^{\bar d d}$, $C$-eigenvalues of $O_1^-, \boldsymbol{O}_2^-$, and caught major errata in `arXiv:2504.16189` Eqs. (2.41) and (3.25)–(3.26) (`E3`, `E8`, `E9`, `E10`).
2. **80-digit Arb/ACB kernel & asymptotic certifications (`src/mod2_kernels_asymptotics_arb.py`):** Certified half-mass rescaling factors $\alpha_{\sf x}$, exact closed-form rational Hilbert transforms $\mathcal{K}_\epsilon^{\mathrm{R},{\sf c}s}$ matching ${}_2F_1(\frac{1}{2},1;\frac{1}{2}-s;-\epsilon^2/x^2)$ to $\le 2.42\times 10^{-80}$ and direct holomorphic Hilbert integrals to $\le 8.08\times 10^{-24}$ (plus Dawson Gaussian to $5.17\times 10^{-21}$), exact small-$\epsilon$ asymptotics ($\mathcal{O}(\epsilon)$ for ${\sf c}0$, nonzero odd $\mathcal{O}(\epsilon^3)$ for ${\sf c}1$, and non-analytic $\sqrt{\epsilon}$ at two-body thresholds — refining `E14`), `arXiv:2606.28167` Breit–Wigner Mellin transform (`7.63e-80` identity, `6.56e-11` direct integral), a **new closed-form principal-value Mellin transform** (`7.63e-80` identity, `3.10e-14` direct integral), `arXiv:2609.02239` Mellin resolution bounds, and Chebyshev `n_min >= 1` UV divergence.
3. **Coupled 3-channel ($\pi\pi, K\bar K, \eta\eta$) $K$-matrix & $\epsilon\to 0$ uncertainty budget (`src/mod3_coupled_kmatrix_uncertainty.py`):** Cracked the omitted `arXiv:1708.06667` normalization $s_{\mathrm{norm}} = (2 m_K)^2 = 4 m_K^2$, reproducing both the Sheet-I $\sigma$ pole ($a_t E = 0.13198$ vs pub $0.13197(72)$; $|g| = [0.0941, 0.1560, 0.0551]$ vs pub $[0.0942, 0.1561, 0.0551]$) and the Sheet-II $f_0$ pole ($a_t E = 0.21308 - \frac{i}{2}\,0.03909$ vs pub $0.2131 - \frac{i}{2}\,0.0391$; $|g| = [0.1666, 0.2058, 0.0770]$ vs pub $[0.167, 0.206, 0.077]$); caught the dimensional/UV discrepancy in `2504.16189` Eq. (5.45) (`E17`, $1/\omega^3$ vs $1/\omega^4$); identified **16/24** non-monotonic $\epsilon$-trajectories (quantifying the settled finding in `2504.16189` Sec. 5.4); and measured $\epsilon\to 0$ extrapolation errors on both the $K$-matrix model (up to $+215.4\%$ overshoot at $\bar\omega=3.1 m_\pi, \epsilon_{\min}=0.50 m_\pi$) and an **illustrative synthetic multi-resonance model** using PDG 2024 masses/widths with hand-chosen signed Breit–Wigner amplitudes (in the tested $J^P=0^-$ synthetic choice, `-10.2%` to `-38.4%` across the three kernels vs inter-kernel spread `3.1%`–`8.3%`, i.e., `3.1`–`4.6`$\times$ larger; scoped strictly to the tested models and parameters).
4. **Finite-volume envelope analysis (`arXiv:2606.14349`) & inverse-problem benchmarks (`src/mod4_fv_and_inverse_problem.py`, `src/hlt_reconstruct.cpp`):** Reproduced all **15/15** published rows of `arXiv:2606.14349` Table `tab:rho-A-vs-B` to $\le 0.23\%$; evaluated the finite-volume Cauchy-pole decay rate $m_{\mathrm{env}} = \mathrm{Im}\,p_\kappa$ credited to **Eqs. (60)–(64) of Bresciani, Bruno & Hansen (`arXiv:2606.14349`)** for unequal-mass two-body $D$-mixing channels as a **suggested refinement** (`E18`, withdrawn as a major erratum) to the tentative $\epsilon L \in [3,4]$ target in `2504.16189` Sec. 5.4 ($L \approx 5.92\text{--}7.89\,\mathrm{fm} \approx 6\text{--}8\,\mathrm{fm}$ at $\epsilon = 100$ MeV, explicitly noted there as needing further work: $\pi\pi$ has $m_{\mathrm{env}} = 50.568$ MeV $= 0.5057\,\epsilon$, so $L = 6$–$8$ fm yields $e^{-m_{\mathrm{env}}L} = 0.2149$–$0.1287$ and $m_{\mathrm{env}} L \in [3, 4]$ requires **$L = 11.71$–$15.61$ fm**, a **$7.43\times$** larger spatial volume $L^3$ relative to $6$–$8$ fm); quantified Mellin–Tikhonov ringing (`+74.6%` at $\alpha = 10^{-4}$, still `-12.4%` at $\alpha = 10^{-16}$ with $2.97\times 10^6$ noise amplification); proved a CPT + Cauchy–Schwarz positivity-transfer bound $|\rho_{D^0\to\bar D^0}(\omega)| \le \rho_{D^0\to D^0}(\omega)$; and executed **120** zero-dependency ISO C++17 HLT Backus–Gilbert reconstructions in 80-bit `long double` Cholesky arithmetic (byte-identical replay verified).
5. **Phenomenological & PDG 2024 audit (`src/mod5_phenom_audit_and_errata.py`):** Verified all 31 rows of `2504.16189` Table 1 (0 $\Delta$ mismatches, 0 highlight mismatches, catching $\pi(1800)^\star$ misfiled in $J^P = 0^+$ as `E16`), cross-checked LHCb Run 1+2+3 (`arXiv:2611.26449`), HFLAV 2022, `arXiv:2506.15584` CKM unitarity factors (`rel_diff = 1.16e-4`), and `arXiv:2508.16337` condensate benchmarks.

---

## 2. Exact Mixing Formalism, Flavor Phase Convention, and $U$-Spin Decomposition

### 2.1 Effective Hamiltonian and Stated Flavor-State Phase Convention

We adopt the explicit flavor-state phase convention $\mathrm{CP}|D^0\rangle = -|\bar D^0\rangle$ (so that $|D_1\rangle = p|D^0\rangle + q|\bar D^0\rangle$ is CP-odd and $|D_2\rangle = p|D^0\rangle - q|\bar D^0\rangle$ is CP-even when $p = q = 1/\sqrt{2}$). With CPT invariance ($M_{11}=M_{22}=m_D$, $\Gamma_{11}=\Gamma_{22}=\Gamma_D$) and Hermiticity ($M_{21}=M_{12}^*$, $\Gamma_{21}=\Gamma_{12}^*$), SymPy (`src/mod1_uspin_renorm_sympy.py`) verifies:

$$
\left(\frac{q}{p}\right)^2 = \frac{M_{12}^* - \frac{i}{2}\Gamma_{12}^*}{M_{12} - \frac{i}{2}\Gamma_{12}} = \frac{i\Gamma_{12}^* - 2M_{12}^*}{i\Gamma_{12} - 2M_{12}}\,,
$$

and in the CP-conserving limit ($M_{12}, \Gamma_{12} \in \mathbb{R}$, $p = q$):

$$
m_2 - m_1 = -2 M_{12}\,, \qquad \Gamma_2 - \Gamma_1 = -2 \Gamma_{12}\,.
$$

Physically, for a CP-even intermediate state such as $\pi^+\pi^-$, $\langle \pi^+\pi^-|\mathcal{H}_w|\bar D^0\rangle = -\langle \pi^+\pi^-|\mathcal{H}_w|D^0\rangle$, giving $\rho_{\pi\pi}(E_D) = -|\mathcal{A}(D^0\to\pi^+\pi^-)|^2 < 0$, $\Gamma_{12} = \rho/(2m_D) < 0$, and hence $\Gamma_2 - \Gamma_1 = -2\Gamma_{12} > 0$ (CP-even state shorter-lived). This catches **`E1`** (`2504.16189` `mixing.tex:L102` prints $+2M_{12}, +2\Gamma_{12}$). Likewise, $\mathcal{M}_{D^0\to\bar D^0} \propto \langle \bar D^0|\mathcal{T}|D^0\rangle$ determines the $(2,1)$ element $M_{12}^* - \frac{i}{2}\Gamma_{12}^*$, equal to $(1,2)$ only under CP conservation (**`E2`**, `mixing.tex:L142`).

Under flavor rephasing $|D^0\rangle \to e^{i\alpha}|D^0\rangle$, $|\bar D^0\rangle \to e^{-i\alpha}|\bar D^0\rangle$, both $M_{12}$ and $\Gamma_{12}$ pick up $e^{-2i\alpha}$, leaving $|M_{12}|$, $|\Gamma_{12}|$, and $\phi_{12} = \arg(M_{12}/\Gamma_{12})$ strictly invariant. The time-ordering factor $\frac{i}{2}$ cancels against the two time orderings $x_0 > 0$ and $x_0 < 0$ to yield exactly $(\omega - E_D - i\epsilon)^{-1}$, and the Kramers–Kronig/Hilbert transform signs in `2504.16189` Eqs. (2.31)–(2.32) are exact (verified algebraically; $\mathcal{K}_\epsilon$ has its pole at $\omega = \bar\omega + i\epsilon$ in the upper half-plane, hence is analytic in the lower half-plane).

### 2.2 CKM Unitarity, $U$-Spin Multiplet Decomposition, and Split-Even Identity

With $\lambda_q = G_F V_{uq} V_{cq}^*/\sqrt{2}$ and $\lambda_d + \lambda_s + \lambda_b = 0$, expanding the bilinear forms $\Gamma_{12} = \sum_{i,j=d,s}\lambda_i\lambda_j\Gamma_{ij}$ and $M_{12} = \sum_{i,j=d,s,b}\lambda_i\lambda_j M_{ij}$ shows that `2504.16189` Eq. (2.41) (`mixing.tex:L316`) fails to cancel identically (**`E3`, Major**):

$$
\mathrm{RHS}_{\mathrm{pub}} - \Gamma_{12} = (\lambda_s^2 - \lambda_d^2)(\Gamma_{dd} - \Gamma_{ss})\,, \qquad
\mathrm{RHS}_{\mathrm{pub}} - M_{12} = (\lambda_s^2 - \lambda_d^2)\bigl(M_{dd} - M_{ss} + 2(M_{sb} - M_{db})\bigr)\,.
$$

Replacing $(\lambda_d - \lambda_s)\lambda_b/2 \to (\lambda_s - \lambda_d)\lambda_b/2$ makes both residuals vanish identically. Independently, `arXiv:2506.15584` Eq. (6.1) (using $\lambda_d = -\lambda_s - \lambda_b$) vanishes identically, and the CF$\times$DCS identity $\lambda_s\lambda_d = -\frac{1}{4}(\lambda_s-\lambda_d)^2 + \frac{1}{4}\lambda_b^2$ is exact.

Expanding $\Gamma_{dd}(\varepsilon_U) = \Gamma_{ss}(-\varepsilon_U) = c_0 + c_1\varepsilon_U + c_2\varepsilon_U^2 + c_3\varepsilon_U^3$ and $\Gamma_{ds}(\varepsilon_U) = c_0 + d_2\varepsilon_U^2$ under $d\leftrightarrow s$ symmetry yields:

$$
\Gamma_2 = 2(c_2 - d_2)\varepsilon_U^2\,, \qquad
\Gamma_1 = -2c_1\varepsilon_U - 2c_3\varepsilon_U^3\,, \qquad
\Gamma_0 = 4c_0 + 2(c_2 + d_2)\varepsilon_U^2\,,
$$

proving exact $\mathcal{O}(\varepsilon_U^2)$ suppression of the dominant $\Delta U=2$ component along a fixed $\mathrm{Tr}\,M \propto 2m_K^2 + m_\pi^2$ trajectory. The split-even identity $(D_0 + m_s)^{-1} - (D_0 + m_d)^{-1} = (m_d - m_s)(D_0 + m_d)^{-1}(D_0 + m_s)^{-1}$ is verified algebraically.

---

## 3. $SU(4)_L \times SU(4)_R$ Renormalization and Explicit $4\times 4$ Fierz Audit

Using explicit $4\times 4$ Minkowski Weyl-basis Dirac matrices ($\gamma_5 = \mathrm{diag}(-1,-1,+1,+1)$, metric $(+,-,-,-)$) with Grassmann anticommutation sign $-1$:

- **Fierz matrix $\boldsymbol{M}^\pm$:** Matches `2504.16189` Eq. (3.15) entry-for-entry and satisfies $(\boldsymbol{M}^\pm)^2 = \mathbf{1}$. However, $\mathrm{diag}((\boldsymbol{M}^\pm)^\dagger \boldsymbol{M}^\pm) = (1, \frac{37}{4}, \frac{5}{16}, \frac{1}{4}, 4) \neq (1,1,1,1,1)$, so $\boldsymbol{M}^\pm$ is an **involution**, not unitary (**`E6`**).
- **Chiral decomposition (`renormalization.tex:L187`):** Rows 1–4 of Eq. (3.24) and the plus branch of row 5 ($O_{SS-PP}$) are exact, whereas $O_{SP-PS} = 2(\bar q_L q_R)(\bar q_R q_L) - 2(\bar q_R q_L)(\bar q_L q_R)$, opposite in sign to the minus branch printed on line 187 (**`E7`**).
- **Weak Hamiltonian operator mapping (`renormalization.tex:L195`–`L208`):** Full Dirac–color–flavor tensor evaluation yields three **major** errors:
  - **`E8`:** $Q_1^{\bar q q'}$ and $Q_2^{\bar q q'}$ are swapped (since $O_S - O_A = 4 O_F$ yields color-mixed $Q_2$), and the flavor subscript is printed ${}_{uq}^{cq'}$ instead of ${}_{qu}^{cq'}$.
  - **`E9`:** $Q_3 = \sum_q Q_2^{\bar q q}$ and $Q_4 = \sum_q Q_1^{\bar q q}$ have unit coefficient by the $LL$ Fierz eigenvalue $+1$; the printed factor $1/16$ is spurious.
  - **`E10`:** $Q_5$ is an $LR$ operator in $\boldsymbol{O}_3^\pm$ ($O_4^+ = O_{VV-AA}$, $O_4^- = O_{VA-AV}$ with $\mathrm{SA}/\mathrm{AS}$ projections), not $O_1^\pm$ ($RR/LL$). (By contrast, line 208 for $Q_6 = -\frac{1}{8}\sum_q[(O_5^+)_S - (O_5^+)_A + (O_5^-)_{\mathrm{AS}} - (O_5^-)_{\mathrm{SA}}]_{uq}^{cq}$ **is** exact when evaluated with the true $O_{SP-PS}$.)
- **$SU(4)$ dimensions & penguin decoupling:** Verified $\sum \dim = 1+1+4\cdot 15+20+2\cdot 45+84 = 256$ (and the general-$N_f$ polynomial identity identically). All four flavor contractions of $T(Q^{\bar s s} - Q^{\bar d d})$ vanish identically (confirming no penguin mixing in $\mathbf{84}_S \oplus \mathbf{20}_A$), whereas $\sum_n T^{jn}_{nk}(Q^{\bar s s} + Q^{\bar d d}) = 2\delta_{j,c}\delta_{k,u} \neq 0$. Charge conjugation gives $C O_1^- C^{-1} = -O_1^-$ and $C \boldsymbol{O}_2^- C^{-1} = +\boldsymbol{O}_2^-$ (with basis signs $S, P, A: +1$; $V, T, \widetilde T: -1$).
- **Definite-parity spectral density (`reconstruction.tex:L361`):** Finite-volume matching requires $\rho_L^P(\omega) = 2m_D L^6 (2\pi)\sum_n \langle \bar D^0|\mathcal{H}_w|n^P\rangle_L \langle n^P|\mathcal{H}_w|D^0\rangle_L \delta(\omega - E_n^P(L))$, catching $m_P \to m_D$ and the missing $(2\pi)$ factor (**`E15`**).

---

## 4. 80-Digit Arb/ACB Smearing Kernels, Asymptotics, and Mellin Transforms

### 4.1 Closed-Form Rational Hilbert Transforms & Half-Mass Rescaling

For integer $s \ge 0$, applying $\frac{(-1)^s}{s!}\partial_{\epsilon^2}^s$ to $\frac{x}{\epsilon(x^2+\epsilon^2)}$ yields the cancellation-free closed form:

$$
\mathcal{K}_\epsilon^{\mathrm{R},{\sf c}s}(x) = x \sum_{m=0}^{s} \frac{s!}{(s-m)!}\,\frac{\Gamma(s-m+\frac{1}{2})}{\Gamma(s+\frac{1}{2})}\,\frac{\epsilon^{2m}}{(x^2+\epsilon^2)^{m+1}}\,.
$$

Certified at $(x,\epsilon) = (1.7, 0.35)$ in 80-digit `python-flint` Arb/ACB (`data/arb_kernels_asymptotics.json`):

| Kernel | $\alpha_{\sf x}$ ($\int_{-\alpha_{\sf x}}^{\alpha_{\sf x}}\delta_1^{\sf x}=1/2$) | $\mathcal{K}_\epsilon^{\mathrm{R},{\sf x}}(1.7, 0.35)$ | ${}_2F_1$ vs rational diff | Holomorphic Hilbert diff |
|---|---|---|---|---|
| ${\sf c}0$ | `1.000000000000000000` | `0.56431535269709543568` | `1.274e-80` | `6.564e-24` |
| ${\sf c}1$ | `0.441610791705328381` | `0.61020987930648576987` | `1.996e-80` | `8.077e-24` |
| ${\sf c}2$ | `0.324984236218503334` | `0.59740003771620227134` | `2.117e-80` | `6.700e-24` |
| ${\sf c}3$ | — | `0.59346649146698148843` | `2.418e-80` | `5.534e-24` |
| ${\sf c}4$ | `0.234240715583775456` | — | — | — |
| ${\sf g}$ | `0.674489750196081743` | `0.61737699954451503062` | Dawson exact | `5.166e-21` |

As $s \to \infty$, $\alpha_{{\sf c}4}\sqrt{8} = 0.662533 \to \alpha_{\sf g} = 0.674490$. For half-integer $s = \frac{1}{2}$, `2504.16189` Eq. (5.32)'s ${}_2F_1(\frac{1}{2},1;\frac{1}{2}-s;-\epsilon^2/x^2)$ encounters a non-positive-integer pole $c = 0$ even though the Hilbert transform is finite (`0.617826872129149` at $x=1.7,\epsilon=0.35$, **`E20`**).

### 4.2 Exact Small-$\epsilon$ Asymptotics & Threshold Non-Analyticity (`E14`)

Tested on the smooth Gaussian density $\rho(\omega) = e^{-(\omega-2)^2/2}$ at $\bar\omega = 2.5$ (where $\rho''(\bar\omega) = -0.661873$, $\rho'(\bar\omega) = -0.441248$, $\rho'''(\bar\omega) = +1.213433$):

| Kernel | $c_1^{\mathrm{I}}$ | $c_2^{\mathrm{I}}$ exact (obs) | $c_3^{\mathrm{I}}$ exact (obs) | $c_1^{\mathrm{R}}$ | $c_2^{\mathrm{R}}$ exact (obs) |
|---|---|---|---|---|---|
| ${\sf c}0$ | `-0.307117` (obs `-0.307100` at $10^{-4}$) | — | — | `-\rho'/2 = +0.220624` (obs `+0.220607`) | — |
| ${\sf c}1$ | `0` | `-0.165468` (`-0.165320`) | `+0.148543` (`+0.148457`) | `0` | `+0.168605` (`+0.168403`) |
| ${\sf c}2$ | `0` | `-0.055156` (`-0.055156`) | — | `0` | `+0.056202` (`+0.056201`) |
| ${\sf g}$ | `0e-60` | `-0.165468` (err `5.18e-41`) | `0` | `0` | `+0.168605` (err `1.03e-40`) |

Key exact results: (i) ${\sf c}0$ carries $\mathcal{O}(\epsilon)$ linear terms in **both** $\mathrm{I}$ (UV tail) and $\mathrm{R}$ ($c_1^{\mathrm{R},{\sf c}0} = -\frac{1}{2}\rho'(\bar\omega)$); (ii) for $s \ge 1$, $c_2^{\mathrm{I},{\sf c}s} = \frac{\rho''(\bar\omega)}{4(2s-1)}$ and $c_2^{\mathrm{R},{\sf c}s} = \frac{c_2^{\mathrm{R},{\sf g}}}{2s-1}$, yet ${\sf c}1$ has **nonzero odd $\mathcal{O}(\epsilon^3)$ terms** in both $\mathrm{I}$ (`+0.148543`) and $\mathrm{R}$ (obs `-0.202085` vs `-0.201931` at $2\times 10^{-3}$); (iii) right at a two-body threshold $\bar\omega = \omega_{\mathrm{th}}$ with $\rho(\omega) \sim \sqrt{\omega - \omega_{\mathrm{th}}}$, $\hat\rho^{\mathrm{I}}(\omega_{\mathrm{th}}, \epsilon)$ scales non-analytically as $\sqrt{\epsilon}$, with exact coefficients $\frac{\Gamma(3/4)}{2^{7/4}\sqrt{\pi}} = 0.2055447397$ (Gaussian, diff `1.963e-21`) and $\frac{1}{2\sqrt{2}} = 0.3535533906$ (${\sf c}0$).

### 4.3 Mellin Transforms of Breit–Wigner & Principal-Value Kernels and Resolution Bound

At $(\omega^*, \sigma, s) = (1.865, 0.10, 1.3)$ with $b = \sqrt{\omega^{*2}+\sigma^2}$, $\cos\vartheta = -\omega^*/b$:

- **Breit–Wigner (`arXiv:2606.28167` Eq. (3.11)):** Verified $\hat\kappa_s^{\mathrm{I}} = 0.192550344562 + 0.192527523138\,i$ (`eq1_vs_eq2_diff = 7.626e-80`, direct integral over $y = \ln\omega$ diff `6.563e-11`, exact sign match).
- **Principal value (new closed form):**

$$
\hat\kappa_s^{\mathrm{R}} = \frac{|\lambda_s|^2}{2\pi}\bigl[u_s(-\omega^*-i\sigma) + u_s(-\omega^*+i\sigma)\bigr]
= \frac{1}{\cosh(\pi s)}\!\left[\sqrt{\frac{b-\omega^*}{2b}}\cosh(s\vartheta) + i\sqrt{\frac{b+\omega^*}{2b}}\sinh(s\vartheta)\right]\!u_s(b)\,,
$$

verified to `-0.192395531549 + 0.192431768937 i` (`eq1_vs_closed_diff = 7.625e-80`, direct integral over $y \in [-60, 60]$ diff `3.101e-14`).
- **Mellin resolution bound (`arXiv:2609.02239` Eq. (4.3)):** $|\lambda_s| = \sqrt{\pi/\cosh(\pi s)}$ verified to $<10^{-75}$ across $s \in \{0, 0.5, 1.3, 5, 10\}$; $\Delta\omega/\omega \sim \pi^2/(2\ln(1/\Delta))$ yields $1.072$ (`2000 MeV` at $m_D$) for $\Delta = 10^{-2}$, $0.536$ (`999 MeV`) for $10^{-4}$, $0.357$ (`666 MeV`) for $10^{-6}$, and $0.268$ (`500 MeV`) for $10^{-8}$.
- **Chebyshev UV divergence (`n_min = 1`, $a = 0.405\,\mathrm{GeV}^{-1}$):** The UV integrand tail grows as $e^{a\Lambda/2}/\Lambda$ for $\mathcal{K}_\epsilon^{\mathrm{R},{\sf c}0}$ (`0.878` at 5 GeV $\to$ `0.931` at 10 GeV $\to$ `3.165` at 20 GeV), whereas Gaussian $\mathcal{K}_\epsilon^{\mathrm{I},{\sf g}}$ collapses to $4.20\times 10^{-213}$ already at 5 GeV.

---

## 5. Coupled 3-Channel ($\pi\pi, K\bar K, \eta\eta$) $K$-Matrix Model and $\epsilon \to 0$ Uncertainty Quantification

### 5.1 Exact Pole Reproduction of `arXiv:1708.06667` & Phase-Space Audit (`E17`)

Using the unrounded 8-parameter fit from `arXiv:1708.06667` `SupplementalMaterial.pdf` ($\chi^2/N_{\mathrm{dof}} = 44.10/49 = 0.90$), $a_t m_\pi = 0.06906, a_t m_K = 0.09698, a_t m_\eta = 0.10364$, Chew–Mandelstam $I_i(s)$ subtracted at threshold ($\mathrm{Im}\,I_i = -2k_i/\sqrt{s}$), and $s_{\mathrm{norm}} = (2m_K)^2 = 4m_K^2$ (omitted in `2504.16189` lines 530–542):

| Pole | Our computed $a_t\sqrt{s}_p$ | Published `1708.06667` | Our $|g_{\pi\pi}, g_{K\bar K}, g_{\eta\eta}|$ | Published $|g|$ |
|---|---|---|---|---|
| Sheet-I $\sigma$ | `0.13198` | `0.13197(72)` | `[0.0941, 0.1560, 0.0551]` | `[0.0942, 0.1561, 0.0551]` |
| Sheet-II $f_0$ | `0.21308 - (i/2) 0.03909` | `0.2131 - (i/2) 0.0391` | `[0.1666, 0.2058, 0.0770]` | `[0.167, 0.206, 0.077]` |

The Sheet-II determinant residual is `2.282e-15`. By contrast, `2504.16189` Eq. (5.45) prints $\boldsymbol{\rho}_{ij} = i\delta_{ij}\xi_i\sqrt{\lambda}/(8\pi\omega)$, which has mass dimension $+1$ and produces $\rho(\omega) \propto \omega^{-2.9986}$ for $\mathcal{T}\propto 1/s$, contradicting line 554's $\mathcal{O}(\omega^{-4})$ claim (whereas dimensionless $\xi_i\sqrt{\lambda}/(16\pi\omega^2)$ gives $\omega^{-3.9986}$, **`E17`**).

### 5.2 Non-Monotonicity and $\epsilon\to 0$ Extrapolation Bias ($K$-Matrix & Illustrative Synthetic Model)

With the unitarity-consistent 3-channel model (`max rho = 1` at $\omega = 2.0551\,m_\pi$), **16 of 24** $(\bar\omega, {\sf x}, \mathrm{R/I})$ curves display genuine non-monotonic $\epsilon$-dependence (quantitatively confirming the settled remark in `2504.16189` Sec. 5.4, p. 40), e.g., at $\bar\omega = 3.1 m_\pi$, $\hat\rho^{\mathrm{I},{\sf g}}$ rises from `0.02227` to a peak `0.06460` at $\epsilon = 0.50 m_\pi$. Moreover, while ${\sf c}1$ falls between ${\sf c}0$ and ${\sf g}$ in `14/16`–`15/16` points for $\mathrm{I}$, it exits the bracket for $\mathrm{R}$ (`11/16` at `3.1`, `10/16` at `3.5`, `8/16` at `4.0`, `6/16` at `5.0`).

| $\bar\omega / m_\pi$ | True $\hat\rho^{\mathrm{I}}$ | $\epsilon_{\min}=0.10$ rel. err (`g` quad / joint3) | $\epsilon_{\min}=0.25$ rel. err (`g` quad / joint3) | $\epsilon_{\min}=0.50$ rel. err (`g` quad / joint3) |
|---|---|---|---|---|
| `3.1` | `0.022265` | `+17.8%` / `+27.4%` | `+106.4%` / `+97.0%` | `+215.4%` / `+183.2%` |
| `3.5` | `0.012361` | `-17.6%` / `+0.2%` | `+8.8%` / `+32.1%` | `+213.3%` (`g` bias `+0.0264`) |
| `4.0` | `0.005607` | `-16.4%` / `-2.7%` | `-42.5%` / `+0.05%` | `+128.4%` / `+142.4%` |
| `5.0` | `0.001563` | `-4.9%` / `-3.3%` | `-36.7%` / `-14.4%` | `-164.8%` / `-21.3%` |

*(For `3.5`, `emin=0.50` `extrap_bias_I_g_quad = +0.026363`, i.e., `213.3%` of `true_I = 0.012361`.)*

As an **illustrative synthetic multi-resonance model** (not a physical QCD prediction or a data-fitted decay amplitude), we also place Breit–Wigner resonances at the physical-mass ($m_D = 1864.84$ MeV) PDG 2024 masses and widths listed in `2504.16189` Table 1 with **hand-chosen signed amplitudes** to mimic destructive interference (`src/mod3_coupled_kmatrix_uncertainty.py`, `data/coupled_kmatrix_uncertainty.json`): for $J^P = 0^-$ ($\eta(1405),\eta(1475),\eta(1760),\pi(1800),X(1835),K(1830),\eta(2225)$) we set amplitudes $[+0.4, -0.3, +0.9, -0.7, +1.0, +0.6, +0.4]$ (plus $+1.5$ for $\eta'(958)$ in the unsubtracted variant, which leaves `I` unchanged to 8 digits at $m_D$), and for $J^P = 0^+$ ($f_0(1500),a_0(1710),f_0(1710),a_0(1950),K_0^*(1950),f_0(2020)$) we set $[+0.4, -0.8, +1.0, -0.7, +0.6, +0.5]$. For the tested $J^P = 0^-$ synthetic model and parameters:

| $\epsilon_{\min}$ [MeV] | ${\sf c}0$ lin err ($\mathrm{I}$) | ${\sf c}1$ quad err ($\mathrm{I}$) | ${\sf g}$ quad err ($\mathrm{I}$) | Inter-kernel spread | ${\sf g}$ quad err ($\mathrm{R}$) |
|---|---|---|---|---|---|
| `30` | `-10.2%` | `-13.3%` | `-10.7%` | `3.1%` | `+11.6%` |
| `50` | `-15.6%` | `-20.5%` | `-17.7%` | `5.0%` | `+25.6%` |
| `100` | `-23.5%` | `-30.3%` | `-27.8%` | `6.7%` | `+45.1%` |
| `150` | `-30.0%` | `-38.4%` | `-36.6%` | `8.3%` | `+56.8%` |

**Scoped methodological observation:** Strictly within the tested models and parameters above, the illustrative $J^P = 0^-$ synthetic model produces an inter-kernel spread (`3.1%`–`8.3%`) that is **`3.1`–`4.6`$\times$ smaller** than the corresponding $\epsilon\to 0$ extrapolation errors (`-10.2%` to `-38.4%` across ${\sf c}0$, ${\sf c}1$, ${\sf g}$; `-10.7%` to `-36.6%` for ${\sf g}$ alone). This illustrates that kernel-to-kernel agreement does not automatically bound shared $\epsilon\to 0$ extrapolation bias when overlapping resonances satisfy $\Delta \sim \Gamma \sim \epsilon$ — it does **not** prove the magnitude of the bias for the true QCD spectral density. Indeed, in the tested $J^P = 0^+$ synthetic choice, the $\mathrm{I}$-part errors are smaller (`-5.5%` to `+10.5%` for ${\sf g}$, and at $\epsilon_{\min}=100$ MeV all three kernels lie between `-2.5%` and `+1.9%`, inside the `4.4%` inter-kernel spread), while the $\mathrm{R}$-part ${\sf g}$ errors remain `+17.4%`–`+21.0%`.

---

## 6. Finite-Volume Envelope Analysis (`arXiv:2606.14349`), Suggested Refinement `E18`, and Inverse-Problem Benchmarks

### 6.1 Exact Reproduction of `arXiv:2606.14349` Table `tab:rho-A-vs-B`

Evaluating Eq. (25) (`\label{eq:final-result}`) of Bresciani–Bruno–Hansen (`arXiv:2606.14349`) with Gounaris–Sakurai parameters ($m_\rho/m = 5.0$, $g_{\rho\pi\pi}=6.0$, yielding $f_0 = 14.29286$, $b = -2.721744$), Cauchy kernel $\omega^* = 3m$, and shells $|\boldsymbol n|\le 6$ reproduces **all 15/15** published values to $\le 0.23\%$:

| $\sigma/m$ | $mL = 4$ | $mL = 5$ | $mL = 6$ | $mL = 7$ | $mL = 8$ |
|---|---|---|---|---|---|
| `0.5` | `-4.398e-4` (`-4.40e-4`) | `+1.926e-4` (`+1.93e-4`) | `+1.049e-4` (`+1.05e-4`) | `+8.390e-5` (`+8.39e-5`) | `+1.143e-5` (`+1.14e-5`) |
| `0.8` | `-1.609e-4` (`-1.61e-4`) | `+6.146e-5` (`+6.15e-5`) | `+4.905e-5` (`+4.91e-5`) | `+1.941e-5` (`+1.94e-5`) | `-7.711e-6` (`-7.71e-6`) |
| `1.0` | `-9.844e-5` (`-9.84e-5`) | `+2.973e-5` (`+2.97e-5`) | `+2.480e-5` (`+2.48e-5`) | `+5.354e-6` (`+5.35e-6`) | `-5.036e-6` (`-5.04e-6`) |

We also confirm the Cauchy-pole envelope values from Eqs. (60)–(64) of `arXiv:2606.14349`: $m_{\mathrm{env}}(3m, 0.5m) = 0.3294\,m$ (pub `0.33`), $m_{\mathrm{env}}(3m, m) = 0.63355\,m$ (pub `0.63`), $\sigma_{\mathrm{crit}} = 1.6641\,m$ (pub `1.7`), and the non-interacting residue formula (Eq. (60)) vs exact integral at $mL=12$ (`rel_diff = 0.00046`).

### 6.2 Unequal-Mass Evaluation of the `arXiv:2606.14349` Envelope Rate for $D^0$–$\bar D^0$ Mixing (`E18`: Withdrawn as Major Erratum; Suggested Refinement)

**Attribution:** The finite-volume exponential decay rate $m_{\mathrm{env}} = \mathrm{Im}\,p_\kappa$ (along with higher-shell scaling $e^{-|\boldsymbol n| m_{\mathrm{env}} L}$, form-factor invariance of the exponent, and saturation at the kinematic scale $e^{-mL}$ once $m_{\mathrm{env}} > m$) was derived by Bresciani, Bruno & Hansen in **Eqs. (60)–(64) of `arXiv:2606.14349`** (and accompanying text), not as a new theorem of this work. Here we simply evaluate that decay rate kinematically for unequal-mass two-body intermediate states $(m_1, m_2)$ at $\omega^* = m_D = 1864.84$ MeV by solving $\sqrt{m_1^2 + p_\kappa^2} + \sqrt{m_2^2 + p_\kappa^2} = \omega^* + i\sigma$, i.e., $p_\kappa = \sqrt{\lambda((\omega^*+i\sigma)^2, m_1^2, m_2^2)}/(2(\omega^*+i\sigma))$, with $m_{\mathrm{eff}} = \min(\mathrm{Im}\,p_\kappa, m_1, m_2)$. At $\sigma = 100$ MeV (with $m_\pi = 139.57$ MeV and $\hbar c = 197.3269804$ MeV$\cdot$fm):

| Channel | $\mathrm{Re}\,p_\kappa$ [MeV] | $m_{\mathrm{env}} = \mathrm{Im}\,p_\kappa$ [MeV] | $m_{\mathrm{env}}/\sigma$ | $L$ [fm] ($m_{\mathrm{eff}}L = 3$) | $L$ [fm] ($m_{\mathrm{eff}}L = 4$) | $L$ [fm] ($e^{-m_{\mathrm{eff}}L}=10^{-2}$) |
|---|---|---|---|---|---|---|
| $\pi\pi$ | `921.946` | **`50.568`** | **`0.5057`** | **`11.71`** | **`15.61`** | `17.97` |
| $\pi K$ | `861.276` | `53.906` | `0.5391` | `10.98` | `14.64` | `16.86` |
| $\pi \eta$ | `845.993` | `54.751` | `0.5475` | `10.81` | `14.42` | `16.60` |
| $K\bar K$ | `791.616` | `58.893` | `0.5889` | `10.05` | `13.40` | `15.43` |
| $K\eta$ | `773.839` | `60.231` | `0.6023` | `9.83` | `13.10` | `15.09` |
| $\eta\eta$ | `755.358` | `61.720` | `0.6172` | `9.59` | `12.79` | `14.72` |
| $\pi\eta'$ | `678.285` | `64.178` | `0.6418` | `9.22` | `12.30` | `14.16` |

**Status of `E18` (withdrawn as major erratum; suggested refinement):** Sec. 5.4 of `arXiv:2504.16189` (`reconstruction.tex:L569`) states only a *tentative* target — *"A target of $\epsilon L$ between 3 and 4, corresponding to $L \approx 6$-$8$ fm, seems reasonable. Again, future work is required to understand this more reliably"* — and its unit conversion is accurate ($3$–$4\,\hbar c / 100\,\mathrm{MeV} = 5.92$–$7.89\,\mathrm{fm} \approx 6$–$8\,\mathrm{fm}$). We therefore **withdraw `E18` as a major erratum** and offer this observation as a **suggested refinement** for future lattice-volume planning: because two light pions split $m_D$ equally, `arXiv:2606.14349` Eqs. (60)–(64) give $m_{\mathrm{env}} = 50.568\,\mathrm{MeV} = 0.5057\,\epsilon$ (rather than $\epsilon$), so $L = 6$–$8$ fm yields $e^{-m_{\mathrm{env}} L} = 0.2149$–$0.1287$ (**13–21%** before shell multiplicities), whereas reaching $m_{\mathrm{env}} L \in [3, 4]$ ($\epsilon L \approx 5.93$–$7.91$) requires **$L = 11.71$–$15.61$ fm**, a **$7.43\times$** larger spatial volume $L^3$ relative to $6$–$8$ fm.

### 6.3 ISO C++17 HLT Backus–Gilbert, Mellin–Tikhonov Ringing, and CPT–CS Bound

Selected rows from the 120-run zero-dependency ISO C++17 HLT solver (`src/hlt_reconstruct.cpp`, $N = 24$ timeslices, $a m_\pi = 0.20$, $E_0 = 1.95 m_\pi$, 80-bit `long double` Cholesky, $\bar\omega = 3.5 m_\pi$):

| $\epsilon/m_\pi$ | Kernel | Rel. noise | Exact | Reconstructed | Stat. err | Signed bias | $A[\boldsymbol g]/N_A$ | $\lambda^*$ |
|---|---|---|---|---|---|---|---|---|
| `0.50` | `I_g` | `1e-6` | `+0.03694` | `+0.03695` | `0.00897` | `+0.00001` | `0.00e+00` | `5.62e-5` |
| `0.50` | `I_c1` | `1e-6` | `+0.03327` | `+0.03332` | `0.00196` | `+0.00006` | `3.92e-4` | `1.78e-2` |
| `0.50` | `I_c0` | `1e-6` | `+0.02689` | `+0.02693` | `0.00545` | `+0.00004` | `6.27e-3` | `3.16e-2` |
| `0.50` | `R_c0` | `1e-6` | `-0.04472` | `-0.04434` | `0.00676` | `+0.00038` | `1.92e-2` | `3.16e-2` |
| `0.25` | `I_g` | `1e-2` | `+0.01563` | `+0.01536` | `0.06779` | `-0.00027` | `1.24e-1` | `1.00e-2` |
| `0.25` | `I_g` | `1e-6` | `+0.01563` | `+0.01567` | `0.01222` | `+0.00004` | `1.02e-2` | `1.78e-2` |

In the continuum Mellin–Tikhonov scan at $(\bar\omega, \epsilon) = (3.5, 0.50)\,m_\pi$ (`exact_bw = 0.053772`, `exact_pv = -0.089447`), leakage from the giant threshold peak at $\omega = 2.0551\,m_\pi$ creates severe ringing: `+74.6%` error at $\alpha = 10^{-4}$ (`noise_amp = 10.35`), `+34.1%` at $\alpha = 10^{-8}$ (`noise_amp = 682.6`), and still **`-12.4%`** at $\alpha = 10^{-16}$ (`noise_amp = 2.97\times 10^6`). Finally, because $\rho_{D^0\to\bar D^0}(\omega)$ is sign-indefinite, direct positivity LP bounds (`2609.02239` Sec. 4.4) fail; however, by pointwise Cauchy–Schwarz and CPT ($\rho_{\bar D^0\to\bar D^0} = \rho_{D^0\to D^0}$), $|\rho_{D^0\to\bar D^0}(\omega)| \le \rho_{D^0\to D^0}(\omega)$, so any non-negative kernel satisfies $|\hat\rho^{\mathrm{I}}_{D^0\to\bar D^0}| \le \hat\rho^{\mathrm{I}}_{D^0\to D^0}$ (and $|y| \le 1$, cf. LHCb `0.00618`).

---

## 7. Phenomenology & PDG 2024 Audit

From `data/phenom_audit.json` (using $\tau_{D^0} = 410.3$ fs, $\Gamma_D = 1.604221\times 10^{-12}$ GeV):

- **HFLAV 2022 (`2504.16189` Eq. (1.1)):** $x = 0.407\%$, $y = 0.643\% \implies |M_{12}| = 3.2646\,\mu\mathrm{eV}$, $|\Gamma_{12}| = 10.3151\,\mu\mathrm{eV}$.
- **LHCb Run 1+2+3 (`arXiv:2611.26449`):** $x_{12} = 4.2\times 10^{-3}$, $y_{12} = 6.18\times 10^{-3}$, $\phi_2^M = 4$ mrad, $\phi_2^\Gamma = 19$ mrad $\implies |M_{12}| = 3.3689\,\mu\mathrm{eV}$, $|\Gamma_{12}| = 9.9141\,\mu\mathrm{eV}$, $\Delta\Gamma_D = 19.8282\,\mu\mathrm{eV}$, $\Delta m_D = 6.7377\,\mu\mathrm{eV}$.
- **HQE/condensate gap:** $y_{\mathrm{exp}} / y_{\mathrm{HQE}}(3.6\times 10^{-7}) = 1.72\times 10^4$ (`arXiv:2506.15584`); $x_{\mathrm{exp}} / x_{\mathrm{cond}}(1.27\times 10^{-5}) = 330.7$ (`arXiv:2508.16337`, where $0.99 + 0.051 + 0.24 = 1.281$ vs printed `1.27` from unrounded inputs, and $x_{\mathrm{LO}} + x_{\mathrm{NLO}} = -0.08\times 10^{-5}$).
- **CKM unitarity (`2506.15584` Eq. (6.2)):** $(2\lambda_s\lambda_b)^2 / (4(-\lambda_s^2)) = 1.563\times 10^{-8} + 1.764\times 10^{-8}i$ (`rel_diff = 1.16e-4`), hierarchy $U_2:U_1:U_0 = 1 : 7.01\times 10^{-4} : 4.92\times 10^{-7}$.
- **PDG 2024 Table 1 (`2504.16189`):** 31/31 entries checked; 0 $\Delta$ mismatches, 0 bolding mismatches, $K(1830)$ quadrature errors verified ($122.776 \to 123$, $294.109 \to 294$), and 1 misfiled $J^P$ entry: $\pi(1800)^\star$ ($J^P = 0^-$) in the $J^P = 0^+$ panel (**`E16`**).

---

## 8. Summary of 19 Verbatim-Verified Primary-Source Errata and 1 Suggested Refinement (`data/errata_ledger.json`)

All 19 errata (`E1`–`E17`, `E19`–`E20`) target `arXiv:2504.16189` (`JHEP 07 (2025) 229`) and passed literal substring verification (`ERRATA_LEDGER_VALIDATED=19/19`, `major=5, moderate=7, minor=7`). Original IDs are preserved without renumbering after withdrawing `E18` from the errata list in Revision 1:

| ID | Location | Severity | Summary |
|---|---|---|---|
| `E1` | `mixing.tex:L102` | moderate | $m_2 - m_1 = +2M_{12}$, $\Gamma_2 - \Gamma_1 = +2\Gamma_{12}$ (exact: $-2M_{12}, -2\Gamma_{12}$) |
| `E2` | `mixing.tex:L142` | moderate | $(\mathbf{M} - \frac{i}{2}\mathbf{\Gamma})_{12}$ for $\mathcal{M}_{D^0\to\bar D^0}$ (exact: $_{21}$ unless CP conserved) |
| `E3` | `mixing.tex:L316` | **major** | $(\lambda_d - \lambda_s)\lambda_b\xi_1/2$ sign error; residual $(\lambda_s^2 - \lambda_d^2)(\Gamma_{dd}-\Gamma_{ss})$ |
| `E4` | `mixing.tex:L332` | minor | Swaps CF ($Q_i^{\bar s d}$) and DCS ($Q_i^{\bar d s}$) labels |
| `E5` | `mixing.tex:L261` | minor | Euclidean $\mu = 1,\dots,4$ inside Minkowski section |
| `E6` | `renormalization.tex:L95` | minor | Calls $\boldsymbol{M}^\pm$ "unitary" (it is involutory, non-unitary) |
| `E7` | `renormalization.tex:L187` | moderate | Minus branch $O_{SP-PS}$ has opposite sign vs $2(\bar q_L q_R)(\bar q_R q_L) - 2(\bar q_R q_L)(\bar q_L q_R)$ |
| `E8` | `renormalization.tex:L195` | **major** | Swaps $Q_1, Q_2$ and prints subscript ${}_{uq}^{cq'}$ instead of ${}_{qu}^{cq'}$ |
| `E9` | `renormalization.tex:L203` | **major** | Spurious $1/16$ factor in $Q_3 = \sum_q Q_2^{\bar q q}$ and $Q_4 = \sum_q Q_1^{\bar q q}$ |
| `E10` | `renormalization.tex:L206` | **major** | $Q_5$ written with $O_1^\pm$ ($RR/LL$) instead of $O_4^\pm$ ($LR/RL$) |
| `E11` | `correlators.tex:L197` | minor | Cites `fig:wick_contractions` instead of `fig:diags` for (a),(e) |
| `E12` | `reconstruction.tex:L123` | minor | Undefined $\omega_0$ instead of $E_0$ (also L145) |
| `E13` | `reconstruction.tex:L234` | minor | Mixes $t$ and $\tau$ in Mellin formulas (also L198) |
| `E14` | `reconstruction.tex:L289` | moderate | ${\sf c}0$ has $\mathcal{O}(\epsilon)$, ${\sf c}1$ has odd $\mathcal{O}(\epsilon^3)$, threshold gives $\sqrt{\epsilon}$ |
| `E15` | `reconstruction.tex:L361` | moderate | Prints $2m_P L^6 \delta(\omega - E_n^P)$ instead of $2m_D L^6 (2\pi)\delta(\omega - E_n^P)$ |
| `E16` | `reconstruction.tex:L391` | moderate | Pseudoscalar $\pi(1800)^\star$ ($0^-$) placed in scalar $J^P = 0^+$ Table 1 |
| `E17` | `reconstruction.tex:L483` | **major** | $\sqrt{\lambda}/(8\pi\omega)$ gives dim $+1$ & $\mathcal{O}(\omega^{-3})$ (contradicting L554); omits $s_{\mathrm{norm}}=4m_K^2$ |
| `E19` | `reconstruction.tex:L441` | minor | L441 $M\to|\Delta|$, L524 `depedence`, L563 wrong `\cref` |
| `E20` | `reconstruction.tex:L317` | moderate | ${}_2F_1(\frac{1}{2},1;\frac{1}{2}-s;-\epsilon^2/x^2)$ hits poles at half-integer $s = \frac{1}{2},\frac{3}{2},\dots$ |

**Withdrawn erratum offered as a suggested refinement (`suggested_refinements`, count = 1):**

| ID | Location | Status | Summary |
|---|---|---|---|
| `E18` | `reconstruction.tex:L569` | withdrawn as major erratum; **suggested refinement** | Sec. 5.4 gives only a tentative target $\epsilon L \in [3,4]$ (correctly converted to $5.92$–$7.89 \approx 6$–$8$ fm at $\epsilon=100$ MeV) and notes more work is needed. Evaluating $m_{\mathrm{env}} = \mathrm{Im}\,p_\kappa$ from `arXiv:2606.14349` Eqs. (60)–(64) for $\pi\pi$ at $m_D=1864.84$ MeV, $m_\pi=139.57$ MeV, $\epsilon=100$ MeV gives $m_{\mathrm{env}} = 50.568$ MeV $= 0.5057\,\epsilon$, so $L=6$–$8$ fm yields $e^{-m_{\mathrm{env}}L} = 0.2149$–$0.1287$ and $m_{\mathrm{env}}L \in [3,4]$ requires $11.71$–$15.61$ fm ($7.43\times$ $L^3$ relative to $6$–$8$ fm). |

---

## 9. Honest Scope & Open Limitations

- Strictly a **partial result** on PC-014560: does not perform lattice QCD Monte Carlo simulations, compute $\Delta C = 1$ four-point correlators, implement non-perturbative RI-SMOM matching, or include 3- and 4-hadron finite-volume Lellouch–Lüscher terms (which remain active below $m_D$).
- The 3-channel $K$-matrix model and the **illustrative synthetic multi-resonance model** (PDG 2024 masses/widths with hand-chosen signed Breit–Wigner amplitudes) are controlled diagnostic examples — not ab-initio predictions of the true QCD spectral density $\rho(\omega)$ and not a general proof of the size of the $\epsilon\to 0$ bias outside the specific models and parameters tested.
- The finite-volume decay rate $m_{\mathrm{env}} = \mathrm{Im}\,p_\kappa$ is credited to Bresciani, Bruno & Hansen (`arXiv:2606.14349`, Eqs. (60)–(64)), not claimed as a new theorem of this work.
- All `python-flint` Arb balls provide outward-rounded enclosures of the stated expressions; `scipy.integrate.quad` and the C++17 Gauss–Legendre/Cholesky solver are verified by tolerances and byte-identical replay, not interval ODE enclosures.

---

## 10. Primary Sources Opened

1. M. Di Carlo, F. Erben, and M. T. Hansen, *Long distance contributions to neutral $D$-meson mixing from lattice QCD*, JHEP 07 (2025) 229, `arXiv:2504.16189`.
2. S. Hashimoto, *Smeared spectral functions from lattice QCD: opportunities and challenges*, Lattice 2026 proceedings, `arXiv:2609.02239`.
3. LHCb Collaboration, *Progress in measurements of the CKM angle $\gamma$ and charm mixing at LHCb*, `arXiv:2611.26449` (2026).
4. F. A. Bresciani, M. Bruno, and M. T. Hansen, *Finite-volume effects on smeared spectral densities*, `arXiv:2606.14349` (2026).
5. L. Giusti, M. Saccardi, and D. Toniolo, *Spectral densities from Euclidean correlators via integral transforms: theoretical framework*, `arXiv:2606.28167` (2026).
6. R. A. Briceño, J. J. Dudek, R. G. Edwards, and D. J. Wilson, *Isoscalar $\pi\pi, K\bar K, \eta\eta$ scattering and the $\sigma, f_0, f_2$ mesons from QCD*, Phys. Rev. D 97, 054513 (2018), `arXiv:1708.06667` (including `SupplementalMaterial.pdf`).
7. D. Friday, E. Gersabeck, A. Lenz, and M. L. Piscopo, *Charm physics*, `arXiv:2506.15584` (2026 revision).
8. L. Dulibić, B. Melić, and A. A. Petrov, *Nonperturbative Dynamics in $D$-meson Mixing*, `arXiv:2508.16337` (2025).
9. A. L. Kagan and L. Silvestrini, *Dispersive and absorptive CP violation in $D^0$–$\bar D^0$ mixing*, Phys. Rev. D 103, 053008 (2021), `arXiv:2001.07207`.
10. J. Bulava, M. T. Hansen, M. W. Hansen, A. Patella, and N. Tantalo, *Inclusive rates from smeared spectral densities in the two-dimensional $O(3)$ non-linear $\sigma$-model*, JHEP 07 (2022) 034, `arXiv:2111.12774`.
11. M. Bruno, L. Giusti, and M. Saccardi, *Spectral densities from Euclidean lattice correlators via the Mellin transform*, `arXiv:2407.04141` (2024).
12. M. Hansen, A. Lupo, and N. Tantalo, *Extraction of spectral densities from lattice correlators*, Phys. Rev. D 99, 094508 (2019), `arXiv:1903.06476`.
