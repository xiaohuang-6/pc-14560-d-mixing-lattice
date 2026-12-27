# PC-014560: Long-Distance Absorptive Amplitude for Neutral $D$-Meson Mixing from Lattice QCD

**Claim classification:** `partial result` (computational/analytical physics framework, exact SymPy & 80-digit Arb certifications, coupled 3-channel $K$-matrix smearing-removal uncertainty budget, unequal-mass evaluation of the `arXiv:2606.14349` Eqs. (60)–(64) finite-volume envelope rate, zero-dependency ISO C++17 HLT reconstruction solver, 19 verbatim-verified primary-source errata, and 1 withdrawn entry offered as a suggested refinement).

This repository advances the open core of **PC-014560** (*Long-distance absorptive amplitude for neutral $D$-meson mixing from lattice QCD*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-014560`) **without** any synthetic toy-script audit and **without** redistributing copyrighted arXiv LaTeX sources or tarballs.

## Honest Scope

PC-014560 remains **open**: this submission does **not** generate new QCD gauge configurations, lattice four-point correlation functions, non-perturbative RI-SMOM renormalization constants, or first-principles physical-point predictions for $\Gamma_{12}$ or $M_{12}$.

## Repository Structure

| Path | Description | License |
|---|---|---|
| [`proof.md`](proof.md) | Complete mathematical derivations, certified numerical tables, uncertainty budgets, 19 verified errata (`E1`–`E17`, `E19`–`E20`), and 1 withdrawn entry offered as suggested refinement (`E18`) | CC BY 4.0 |
| [`src/mod1_uspin_renorm_sympy.py`](src/mod1_uspin_renorm_sympy.py) | Exact SymPy proofs: $2\times 2$ mixing Hamiltonian & CP phase convention, CKM/U-spin multiplet decomposition, split-even identity, $4\times 4$ Minkowski Weyl-basis Dirac Fierz matrix $\boldsymbol{M}^\pm$, $SU(4)_L\times SU(4)_R$ chiral decomposition, $Q_1$–$Q_6$ audit, tracelessness (no penguin mixing), and $C$-eigenvalues | Apache-2.0 |
| [`src/mod2_kernels_asymptotics_arb.py`](src/mod2_kernels_asymptotics_arb.py) | 80-digit outward-rounded `python-flint` Arb/ACB certifications of smearing kernels (${\sf c}0$–${\sf c}4$, ${\sf g}$), exact closed-form rational Hilbert transforms, small-$\epsilon$ asymptotics ($\mathcal{O}(\epsilon)$, $\mathcal{O}(\epsilon^3)$, and threshold $\sqrt{\epsilon}$ non-analyticity), Mellin transforms of Breit–Wigner (`2606.28167`) & principal-value kernels, Mellin resolution bound (`2609.02239`), and Chebyshev UV divergence proof | Apache-2.0 |
| [`src/mod3_coupled_kmatrix_uncertainty.py`](src/mod3_coupled_kmatrix_uncertainty.py) | Coupled 3-channel ($\pi\pi, K\bar K, \eta\eta$) $K$-matrix model: exact reproduction of `1708.06667` Sheet-I $\sigma$ and Sheet-II $f_0$ poles, phase-space UV audit, non-monotonic $\epsilon$-dependence, $\epsilon\to 0$ extrapolation error budgets, and illustrative synthetic multi-resonance model (PDG 2024 masses/widths, hand-chosen signed amplitudes) | Apache-2.0 |
| [`src/mod4_fv_and_inverse_problem.py`](src/mod4_fv_and_inverse_problem.py) | Exact reproduction of all 15 rows of `2606.14349` Table `tab:rho-A-vs-B` ($\le 0.23\%$), unequal-mass kinematic evaluation of the `2606.14349` Eqs. (60)–(64) Cauchy-pole decay rate $m_{\mathrm{env}} = \mathrm{Im}\,p_\kappa$ for $D$-mixing (offered as suggested refinement `E18` to the tentative target in `2504.16189` Sec. 5.4), Mellin–Tikhonov ringing scan, Chebyshev UV-cutoff growth, and CPT + Cauchy–Schwarz positivity-transfer bound | Apache-2.0 |
| [`src/mod5_phenom_audit_and_errata.py`](src/mod5_phenom_audit_and_errata.py) | Full 31-row PDG 2024 Table 1 audit (`2504.16189`), LHCb Run 3 (`2611.26449`) vs HFLAV 2022 vs HQE/condensate (`2506.15584`, `2508.16337`) benchmark checks | Apache-2.0 |
| [`src/hlt_reconstruct.cpp`](src/hlt_reconstruct.cpp) | Zero-dependency ISO C++17 3-channel $K$-matrix correlator generator & 80-bit `long double` Cholesky HLT Backus–Gilbert solver (120 runs across $\bar\omega, \epsilon, \text{kernel}, \text{noise}$) | Apache-2.0 |
| [`src/literature_audit.py`](src/literature_audit.py) | Pure-stdlib validator for `data/errata_ledger.json` | Apache-2.0 |
| [`src/tamper_tests.py`](src/tamper_tests.py) | Data schema/invariant checker and 16 adversarial tamper tests | Apache-2.0 |
| [`src/make_manifest.py`](src/make_manifest.py) | Deterministic SHA-256 `manifest.json` builder | Apache-2.0 |
| [`data/`](data/) | Certified JSON outputs for all 6 modules plus `errata_ledger.json` (19 verbatim-checked errata + 1 withdrawn entry offered as suggested refinement `E18`) | CC BY 4.0 |
| [`verify.sh`](verify.sh) | Deterministic verification script (errata validation, invariants, `PYC_COUNT=0`, ISO C++17 byte-identical replay, 16/16 tamper rejection) | Apache-2.0 |
| [`check_output.txt`](check_output.txt) | Captured byte-identical output of double-run `verify.sh` | CC BY 4.0 |
| [`log.md`](log.md) | Engineering log documenting every caught bug, failed assertion, and fix | CC BY 4.0 |
| [`trace/events.jsonl`](trace/events.jsonl) | Redacted `pc-trace/1` timestamped AI research trajectory | CC BY 4.0 |
| [`manifest.json`](manifest.json) | SHA-256 checksums of all repository files | CC BY 4.0 |

## Reproducing

```bash
# Full deterministic verification (pure-stdlib + optional g++ C++17 rebuild replay):
bash verify.sh
```

To re-run the upstream derivation scripts from scratch (requires Python 3.13 with `sympy`, `python-flint`, `numpy`, `scipy`, and `g++` with C++17 support):

```bash
python3 -B src/mod1_uspin_renorm_sympy.py data/sympy_uspin_renorm.json
python3 -B src/mod2_kernels_asymptotics_arb.py data/arb_kernels_asymptotics.json
python3 -B src/mod3_coupled_kmatrix_uncertainty.py data/coupled_kmatrix_uncertainty.json
python3 -B src/mod4_fv_and_inverse_problem.py data/fv_and_inverse_problem.json
python3 -B src/mod5_phenom_audit_and_errata.py data/phenom_audit.json
g++ -O2 -std=c++17 -Wall -Wextra -o /tmp/hlt_reconstruct src/hlt_reconstruct.cpp
/tmp/hlt_reconstruct data/hlt_cpp_results.json
```

## Licensing

- Source code (`src/*`, `verify.sh`): **Apache-2.0** ([`LICENSE`](LICENSE)).
- Prose, proofs, tables, data, and trace (`README.md`, `proof.md`, `log.md`, `check_output.txt`, `data/*.json`, `trace/events.jsonl`): **CC BY 4.0** ([`LICENSE-PROSE`](LICENSE-PROSE)).

## Author

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6`
