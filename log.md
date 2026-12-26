# Engineering & Verification Log (`PC-014560`)

All iterations, caught bugs, failed intermediate checks, and verified resolutions are recorded honestly below (UTC timestamps).

## 2026-12-26 — Preflight & Primary Source Extraction
- `19:07Z`: Read `jobs/PC-014560/problem.json`; confirmed title, statement, and settled quote (`2504.16189` Sec. 5.4, p. 40, non-monotonic $\epsilon$-behavior).
- `19:09Z`: Verified zero prior submissions for `PC-14560` / `PC-014560` on `OpenRSI-Foundation/physics-commons` (`--state all`, `gh api --paginate` + `gh issue list --search 14560`; hits `#3779` and `#1491` are unrelated substring matches).
- `19:08Z–19:10Z`: Fetched open-access arXiv e-print sources locally outside the public repo (`2504.16189`, `2609.02239`, `2611.26449`, `2506.15584`, `2508.16337`, `2606.14349`, `2606.28167`, `1708.06667`, `2111.12774`, `2306.07228`, `2407.04141`, `2001.07207`, `1903.06476`, `2208.14798`, `hep-ph/0110317`, `hep-ph/0402204`, `2408.11766`). None are redistributed in the public repo.
- Extracted unrounded 8-parameter HadSpec fit from `1708.06667/SupplementalMaterial.pdf` via Ghostscript `txtwrite`; identified omitted `s_norm = (2 m_K)^2 = 4 m_K^2` normalization by reproducing `a_t E_sigma = 0.13198` (pub `0.13197(72)`) and `|g| = [0.0941, 0.1560, 0.0551]`.

## 2026-12-26 — Bugs Caught and Fixed During Implementation
1. **`mod1_uspin_renorm_sympy.py` (`63957862` -> `63958277`):**
   - Initially omitted `.subs(lb, -(ld + ls))` on `M12` itself before subtracting `Mrhs_fix`, causing a false assertion failure (`Mdiff_fix != 0`). Adding `.subs` proved `Mdiff_fix == 0` identically and isolated exact `E3` residual `(lambda_s^2 - lambda_d^2)(M_dd - M_ss + 2(M_sb - M_db))`.
   - Used `==` instead of `sp.expand(...) == 0` on `G2_t` (SymPy structural vs algebraic equality); fixed.
   - Swapped `(LL_S, RR_S)` in row 2 and `(RL_S, LR_S)` in row 5 of the chiral check, and `RL_S` instead of `LR_S` on line 499; correcting these verified `Q_6` on `2504.16189` line 208 as **exact** (with true $O_{SP-PS}$), preventing a false-positive erratum on `Q_6`.
2. **`mod2_kernels_asymptotics_arb.py` (`63957919` -> `63958399`):**
   - Called `arb(p, q)` thinking it constructed rational $p/q$; in `python-flint`, `arb(mid, rad)` constructs a ball `[mid +/- rad]`. Fixed all 23 occurrences to `arb(p) / q` (keeping `acb(0, 1)` for $i$).
   - Called `acb.hypgeom_2f1(a, b, c, z)` instead of `z.hypgeom_2f1(a, b, c)`; fixed and confirmed `< 2.42e-80` agreement.
   - Caught wrong series ansatz for `K_R_cs_rational` at `s >= 2` (diff `0.0153` at `s = 2`); re-derived exact closed form from `((-1)^s/s!) d^s/d(eps^2)^s [x/(eps(x^2+eps^2))]` via Leibniz rule, matching ${}_2F_1$ to `<= 2.42e-80` for `s = 0,1,2,3`.
   - Replaced non-holomorphic `t.real` inside `acb.integral` and `0/0` removable singularities at `t = 0, pi/2` with fully holomorphic `acb` integrands (clearing `cos(t)` and cancelling `tan(t)` algebraically).
   - Added exact analytic UV tails `[25, inf)` to `c1_I_c0_exact` (`-2 d0 / 25`) and `c3_I_c1_exact` (`-2 d0/(3*25^3) - d2/25`), turning a `0.0112` discrepancy into `0.000017` agreement at `eps = 1e-4`.
   - Widened `pv_mellin_y` integration range from `[-35, 35]` (`1.7e-9` cutoff tail) to `[-60, 60]` (`3.101e-14` agreement).
3. **`mod3_coupled_kmatrix_uncertainty.py`:** Fixed raw docstring escape sequence warning (`SyntaxWarning: '\d'`). Verified both Sheet-I $\sigma$ and Sheet-II $f_0$ poles (`det_residual = 2.282e-15`).
4. **`mod4_fv_and_inverse_problem.py`:**
   - Caught wrong normalization `exact_bw = (2/pi) * smear_I` instead of `2.0 * smear_I` (and `2.0 * smear_R`) in the Mellin–Tikhonov scan, and added overflow-safe `cosh(s theta)/cosh(pi s)` evaluation across `s in [-55, 55]` and `alpha` down to `1e-16`. Confirmed `alpha = 0` Parseval identity matches to `0.000000`, proving the `+74.6%` (`alpha=1e-4`) and `-12.4%` (`alpha=1e-16`) ringing errors are genuine physical threshold-peak leakage.
   - Replaced hardcoded rounded numbers in `correction_to_2504_line569["finding"]` with exact f-string values from the computed variables (`0.5057`, `0.2149`, `0.1287`, `11.71–15.61 fm`, `7.43x`).
5. **`mod5_phenom_audit_and_errata.py`:** Upgraded `|M_12|` and `|Gamma_12|` output precision from rounded `eV` (`1e-05`) to `µeV` (`9.9141`, `3.3689`) and scientific `eV`.
6. **`hlt_reconstruct.cpp`:** Removed unused `fmt()` warning; changed `log_lam` lower bound from `-14.0` to `-11.0` and caught SPD failure cleanly for ultra-small $\lambda$ where the $N=24$ Laplace Gram matrix exceeds 80-bit `long double` condition limit. Compiled with `-O2 -std=c++17 -Wall -Wextra` with **zero warnings**; produced 120 deterministic runs.
7. **Slurm scheduling:** Initial 4-CPU `shared` request (`63957697`) sat behind priority; downsizing single-threaded jobs to `-c 2` enabled rapid `shared` backfill (`11–41s` wall time).

## 2026-12-26 — Final Verification (`63958399`, `nid004079`)
- `MOD1_SYMPY_STATUS=PASS`
- `MOD2_ARB_STATUS=PASS` (`dps=80`)
- `MOD3_KMATRIX_STATUS=PASS` (`16/24` non-monotonic trajectories)
- `MOD4_FV_INV_STATUS=PASS` (`15/15` `2606.14349` rows `<= 0.23%`)
- `MOD5_PHENOM_STATUS=PASS` (`31/31` PDG Table 1 entries audited)
- `HLT_CPP17_STATUS=PASS runs=120`
- Double-run `verify.sh` byte-identical (`DOUBLE_RUN_BYTE_IDENTICAL=OK`, `check_output.txt` SHA-256 `3f4a583546bf3d6a3962ba04a98a2f650f592d4066f68a036ed09e5fb9aa84ce`): `ERRATA_LEDGER_VALIDATED=20/20`, `DATA_SCHEMA_AND_INVARIANTS=PASS`, `PYC_COUNT=0`, `CPP_REPLAY_BYTE_IDENTICAL=OK`, `TAMPER_TESTS_REJECTED=16/16`, `VERIFY_STATUS=PASS`.
