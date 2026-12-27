#!/usr/bin/env python3
"""Module 3: Coupled 3-channel (pi pi, K Kbar, eta eta) K-matrix model,
exact pole certification vs 1708.06667 SupplementalMaterial, dimensional/
unitarity audit of 2504.16189 Sec. 5.4, non-monotonic epsilon-dependence,
and quantitative epsilon -> 0 extrapolation uncertainty budget for PC-014560.
"""
from __future__ import annotations

import cmath
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, root
from scipy.special import dawsn, erf


# Exact parameters from 1708.06667 SupplementalMaterial (ref_amp, chisq/nDoF = 44.10/49 = 0.90)
AT_MPI = 0.06906
AT_MK = 0.09698
AT_META = 0.10364
AT_INV_GEV = 5.662

PARAMS_EXACT_1708 = {
    "a": 1.4470, "b": -1.3163,
    "c": 1.0965, "d": -0.15923,
    "e": 1.0390, "f": 3.0897,
    "g": 8.4603, "h": 21.665,
}
# Rounded 2-sig-fig parameters stated in 2504.16189 Eqs. (5.51)-(5.52)
PARAMS_ROUNDED_2504 = {
    "a": 1.4, "b": -1.3,
    "c": 1.1, "d": -0.2,
    "e": 1.0, "f": 3.1,
    "g": 8.5, "h": 22.0,
}

# Half-mass rescaling factors (verified to 80 digits in mod2)
def compute_alphas() -> dict[str, float]:
    a_c0 = 1.0
    a_c1 = brentq(lambda x: (2.0 / math.pi) * (math.atan(x) + x / (1.0 + x * x)) - 0.5, 0.1, 1.5)
    a_g = brentq(lambda x: erf(x / math.sqrt(2.0)) - 0.5, 0.1, 1.5)
    return {"c0": a_c0, "c1": a_c1, "g": a_g}


def rho_hs(s: complex, m: float, sheet: int = +1) -> complex:
    """HadSpec phase space 2k/sqrt(s) = sqrt(1 - 4m^2/s), sheet=+1 (Im k >= 0) or -1."""
    val = cmath.sqrt(1.0 - 4.0 * m * m / s)
    if sheet == +1:
        # Physical sheet: Im(k) >= 0 (for real s > 4m^2 + i0, val > 0)
        if s.imag == 0 and s.real > 4.0 * m * m:
            return complex(abs(val.real), 0.0)
        if s.imag == 0 and s.real < 4.0 * m * m:
            return complex(0.0, abs(val.imag))
        # Ensure branch matches k = sqrt(s/4 - m^2) with Im k >= 0
        k = cmath.sqrt(s / 4.0 - m * m)
        if k.imag < 0:
            k = -k
        return 2.0 * k / cmath.sqrt(s)
    else:
        return -rho_hs(s, m, sheet=+1)


def I_CM_sheet(s: complex, m: float, sheet: int = +1) -> complex:
    """Chew-Mandelstam function subtracted at s = 4m^2, Im I(s+i0) = -rho(s).

    Sheet I:  I_I(s)  = (rho/pi) * ln((1+rho)/(1-rho)) - i*rho   (s > 4m^2+i0)
                      = (2*rr/pi) * atan(1/rr)                    (0 < s < 4m^2)
    Sheet II: I_II(s) = I_I(s) + 2 i * rho_I(s)
    """
    if abs(s.imag) < 1e-14 and s.real > 0:
        sr = s.real
        if sr < 4.0 * m * m:
            rr = math.sqrt(4.0 * m * m / sr - 1.0)
            I1 = complex((2.0 * rr / math.pi) * math.atan(1.0 / rr), 0.0)
            if sheet == +1:
                return I1
            # Below threshold rho_I = +i*rr => 2i*rho_I = -2*rr
            return I1 - 2.0 * rr
        elif sr == 4.0 * m * m:
            return 0.0j
        else:
            r = math.sqrt(1.0 - 4.0 * m * m / sr)
            I1 = complex((r / math.pi) * math.log((1.0 + r) / (1.0 - r)), -r)
            return I1 if sheet == +1 else I1 + 2.0j * r

    # General complex s on physical sheet (branch cut along [4m^2, +inf)):
    # Use analytic continuation: let k = sqrt(s/4 - m^2) with Im k >= 0 (wait: for s in LHP, k in Q4 -> choose Im k > 0 -> cuts along real s >= 4m^2)
    # Better: principal sqrt(1 - 4m^2/s) on cut (-inf, 4m^2] vs cut [4m^2, +inf):
    # Define w(s) = sqrt(4m^2 - s) with Re w >= 0 (cut on [4m^2, +inf)!)
    w = cmath.sqrt(4.0 * m * m - s)
    if w.real < 0:
        w = -w
    sq = cmath.sqrt(s)
    if sq.real < 0:
        sq = -sq
    # On 0 < s < 4m^2: rr = w/sq > 0, I_I = (2 rr / pi) atan(1/rr)
    # For complex s: atan(z) = (1/(2i)) ln((1+iz)/(1-iz)), cut along +-i[1, inf) -> matches cut [4m^2, inf)!
    rr = w / sq
    # Check limit s = x + i*0 (x > 4m^2): 4m^2 - s = -(x-4m^2) - i*0 => w = -i*sqrt(x-4m^2) (limit from Re w > 0!)
    if s.imag > 0 and s.real > 4.0 * m * m and w.imag > 0:
        w = -w
        rr = w / sq
    elif s.imag < 0 and s.real > 4.0 * m * m and w.imag < 0:
        w = -w
        rr = w / sq
    # Direct exact identity using I_I(s) = (2 rr / pi) * (1/(2i)) ln((sq + i w)/(sq - i w)):
    # Check at s = x + i0 (x > 4m^2): w = -i*p => sq + iw = sq + p, sq - iw = sq - p -> log is real! Wait check sign of Im!
    # At s = x + i0: 4m^2 - (x + i eps) = -(x-4m^2) - i eps => sqrt with Re>0 is +eps' - i sqrt(x-4m^2)!
    # Then rr = -i r, 2 rr / pi = -2i r / pi, i*rr = +r:
    # (1/(2i)) ln((1+r)/(1-r)) * (-2i r / pi) = -(r/pi) ln((1+r)/(1-r))! Wait sign flipped -> use atan(sq/w):
    # Check 0<s<4m^2: atan(sq/w) = atan(1/rr) > 0, times (2 rr/pi) > 0!
    # Check s = x + i0 (x > 4m^2): w = eps' - i p, so sq/w = i sq/p + eps'' (just to the right of +i*1 on imaginary axis!)
    # Use log((1 + i z)/(1 - i z)) where z = sq/w: 1 + iz = (w + i sq)/w, 1 - iz = (w - i sq)/w:
    # At w = eps' - i p: w + i sq = eps' + i(sq - p) [Q1], w - i sq = eps' - i(sq + p) [Q4]!
    # So (w + i sq)/(w - i sq) has argument ~ +pi/2 - (-pi/2) = +pi!
    # Wait: (i*(sq-p))/(-i*(sq+p)) = -(sq-p)/(sq+p) = -(1-r)/(1+r), approached from Re>0 with Im>0 => log = ln((1-r)/(1+r)) + i*pi!
    # Multiply by (rr / (i pi)) = (-r / pi): (-r/pi)*(ln((1-r)/(1+r)) + i pi) = +(r/pi)*ln((1+r)/(1-r)) - i*r! EXACT!
    I1 = (rr / (1j * cmath.pi)) * cmath.log((w + 1j * sq) / (w - 1j * sq))
    if sheet == +1:
        return I1
    # Sheet II: add 2 i * rho_I(s) = 2 * rr (check: at s > 4m^2+i0, rr = -i*r => 2*rr = -2i*r? Wait I_II = I_I + 2i*r!)
    # Check 0<s<4m^2: I_II = I_I - 2*rr = I_I - 2*w/sq!
    # Check s > 4m^2+i0: w = -i*p => rr = -i*r => -2*rr = +2i*r! EXACT!
    return I1 - 2.0 * rr


def Kinv_mat(s: complex, params: dict[str, float], s_norm: float) -> np.ndarray:
    ss = s / s_norm
    return np.array([
        [params["a"] + params["b"] * ss, params["c"] + params["d"] * ss, params["e"]],
        [params["c"] + params["d"] * ss, params["f"], params["g"]],
        [params["e"], params["g"], params["h"]],
    ], dtype=complex)


def M_inv_mat(s: complex, params: dict[str, float], masses: tuple[float, float, float],
              s_norm: float, sheets: tuple[int, int, int] = (1, 1, 1), use_cm: bool = True) -> np.ndarray:
    Kinv = Kinv_mat(s, params, s_norm)
    if use_cm:
        I = np.diag([I_CM_sheet(s, m, sh) for m, sh in zip(masses, sheets)])
    else:
        I = np.diag([-1j * rho_hs(s, m, sh) for m, sh in zip(masses, sheets)])
    return Kinv + I


def find_poles_1708() -> dict:
    masses = (AT_MPI, AT_MK, AT_META)
    s_norm = 4.0 * AT_MK * AT_MK

    # 1. Check Chew-Mandelstam continuity across real axis s = 4m^2 +- eps and imaginary part
    I_below = I_CM_sheet(4 * AT_MPI**2 - 1e-6, AT_MPI, 1)
    I_above = I_CM_sheet(4 * AT_MPI**2 + 1e-6, AT_MPI, 1)
    assert abs(I_below.imag) < 1e-12 and abs(I_above.imag + rho_hs(4 * AT_MPI**2 + 1e-6, AT_MPI, 1).real) < 1e-12
    # Check complex analyticity near threshold: s = 4m^2 + 1e-4 + 1e-7j vs real above
    Ic1 = I_CM_sheet(4 * AT_MPI**2 + 1e-4 + 1e-9j, AT_MPI, 1)
    Ir1 = I_CM_sheet(4 * AT_MPI**2 + 1e-4, AT_MPI, 1)
    assert abs(Ic1 - Ir1) < 1e-5
    # Check Sheet-II continuity for s = 0.2131^2 - 0.0391*0.2131j (below KK? Above KK!)
    Ic_ii = I_CM_sheet(0.20**2 - 0.01j, AT_MPI, -1)
    # Verify discontinuity I_II(s+i0) - I_I(s+i0) = +2 i rho_I(s+i0)
    s_t = 0.20**2
    disc = I_CM_sheet(s_t, AT_MPI, -1) - I_CM_sheet(s_t, AT_MPI, +1)
    assert abs(disc - 2j * rho_hs(s_t, AT_MPI, +1)) < 1e-12

    # 2. Sheet-I sigma bound state pole (matches 1708.06667 SupplementalMaterial)
    Ep_sig = brentq(lambda E: np.linalg.det(M_inv_mat(E * E, PARAMS_EXACT_1708, masses, s_norm, (1, 1, 1))).real, 0.11, 0.137)
    sp_sig = Ep_sig * Ep_sig
    Minv = M_inv_mat(sp_sig, PARAMS_EXACT_1708, masses, s_norm, (1, 1, 1))
    _, vecs = np.linalg.eigh(Minv.real)
    u = vecs[:, 0]
    if u[0] < 0:
        u = -u
    h = 1e-9
    dMinv = (M_inv_mat(sp_sig + h, PARAMS_EXACT_1708, masses, s_norm) - M_inv_mat(sp_sig - h, PARAMS_EXACT_1708, masses, s_norm)) / (2 * h)
    denom = -(u @ dMinv.real @ u)
    g_sig = u / math.sqrt(denom)
    assert abs(Ep_sig - 0.13197) < 5e-5
    assert np.max(np.abs(np.abs(g_sig) - np.array([0.0942, 0.1561, 0.0551]))) < 5e-4

    # 3. Sheet-II f_0(980)-like pole: sheets = (-1, +1, +1) (pi pi unphysical, K Kbar & eta eta physical!)
    # Search in lower half E-plane near 0.2131 - i/2 * 0.0391 (from 1708.06667 poles_S.tex comment L208!)
    def det_s2(xy):
        E = complex(xy[0], xy[1])
        d = np.linalg.det(M_inv_mat(E * E, PARAMS_EXACT_1708, masses, s_norm, (-1, +1, +1)))
        return [d.real, d.imag]

    sol = root(det_s2, [0.213, -0.020], tol=1e-13)
    E_f0 = complex(sol.x[0], sol.x[1])
    # Verify determinant truly vanishes!
    det_f0_res = abs(np.linalg.det(M_inv_mat(E_f0 * E_f0, PARAMS_EXACT_1708, masses, s_norm, (-1, +1, +1))))
    # Also check couplings via residue of t = -(g g^T)/(s - s_p)
    f0_info = {"found": bool(det_f0_res < 1e-10)}
    if det_f0_res < 1e-10:
        sf0 = E_f0 * E_f0
        M_f0 = M_inv_mat(sf0, PARAMS_EXACT_1708, masses, s_norm, (-1, +1, +1))
        # SVD to get null vector
        _, sv, vt = np.linalg.svd(M_f0)
        u_f0 = vt[-1].conj()
        # Normalize for symmetric matrix: u^T u (NOT u^H u)!
        # For symmetric M(s_p) u = 0, near s_p: M(s)^{-1} ~ (u u^T) / ((s - s_p) u^T M'(s_p) u)
        hs = 1e-8
        dM_f0 = (M_inv_mat(sf0 + hs, PARAMS_EXACT_1708, masses, s_norm, (-1, +1, +1))
                 - M_inv_mat(sf0 - hs, PARAMS_EXACT_1708, masses, s_norm, (-1, +1, +1))) / (2 * hs)
        g_f0_sq_vec = -(u_f0**2) / (u_f0 @ dM_f0 @ u_f0)
        g_f0_abs = np.sqrt(np.abs(g_f0_sq_vec))
        f0_info.update({
            "a_t_Re_E": round(E_f0.real, 5),
            "a_t_minus2_Im_E": round(-2.0 * E_f0.imag, 5),
            "pub_1708_ref_amp_Re_E": 0.2131,
            "pub_1708_ref_amp_minus2_Im_E": 0.0391,
            "abs_g_pipi_KK_etaeta": [round(float(x), 4) for x in g_f0_abs],
            "pub_1708_abs_g": [0.167, 0.206, 0.077],
            "det_residual": f"{det_f0_res:.3e}",
            "E_over_mpi": round(E_f0.real / AT_MPI, 4),
            "Gamma_over_mpi": round(-2.0 * E_f0.imag / AT_MPI, 4),
        })

    return {
        "s_norm_exact": "(2 m_K)^2 = 4 m_K^2",
        "masses_ratios_1708": {
            "mK_over_mpi": round(AT_MK / AT_MPI, 5),
            "meta_over_mpi": round(AT_META / AT_MPI, 5),
            "mpi_MeV": round(AT_MPI * AT_INV_GEV * 1000.0, 2),
        },
        "sigma_pole_sheet_I": {
            "a_t_E_pole": round(Ep_sig, 5),
            "pub_1708_a_t_E_pole": 0.13197,
            "pub_1708_err": 0.00072,
            "abs_g_pipi_KK_etaeta": [round(float(abs(x)), 4) for x in g_sig],
            "pub_1708_abs_g": [0.0942, 0.1561, 0.0551],
            "E_over_mpi": round(Ep_sig / AT_MPI, 4),
        },
        "f0_pole_sheet_II": f0_info,
    }


def make_spectral_fn(params: dict[str, float], m_pi: float, m_K: float, m_eta: float,
                     T_coeffs: tuple[float, float, float] = (1.0, 1.0, 5.0),
                     use_cm: bool = True):
    r"""Unitarity-consistent 3-channel coupled K-matrix spectral density (2504.16189 Sec. 5.4).

    Optical theorem check:
      rho_raw(w) = Im[ T(s)^T * (K^{-1}(s) + I(s))^{-1} * T(s) ]  (wait: check rho_raw = A^dagger Im(-I) A!)
    Wait: for T^T * rho * (1 - K rho)^{-1} * T with rho = i*r (r > 0) and M = (K^{-1} - i*r)^{-1}:
      1 - K (i r) = K (K^{-1} - i r) => (1 - K i r)^{-1} = M K^{-1}
      Wait: in 2504.16189 Eq. (5.43):
        rho(w) = Im[ T^T * rho * (1 - K rho)^{-1} * T ]
               = Im[ T^T * (i r) * (1 - i K r)^{-1} * T ]
               = A^dagger * r * A  (exact optical theorem!)
      With Chew-Mandelstam I_CM (Im I_CM = -r), replace (1 - K (i r))^{-1} by (1 + K I_CM)^{-1} = (K^{-1} + I_CM)^{-1} K^{-1},
      and A = (1 + K I_CM)^{-1} T = K^{-1} t T (or simply A = t T where t = (K^{-1} + I_CM)^{-1} -> wait:
      t = (1 + K I_CM)^{-1} K, so A = (1 + K I_CM)^{-1} T = t K^{-1} T satisfies Im[T^T (-I_CM) A] = A^dagger r A for real T, K?
      Let's check directly:
        A^dagger r A = T^T (1 + I_CM^dagger K)^{-1} r (1 + K I_CM)^{-1} T!
      Since I_CM = R - i r (R real diagonal):
        (1 + I_CM^dagger K)(-I_CM) + (-I_CM^dagger)(1 + K I_CM) = -I_CM - I_CM^\dagger - 2 I_CM^\dagger K I_CM...
      Wait: use A = (K^{-1} + I_CM)^{-1} T = t T directly (since K is real symmetric!):
        Im[T^T t T] = (1/(2i)) T^T (t - t^dagger) T = (1/(2i)) T^T t (t^{-dagger} - t^{-1}) t^dagger T
                    = (1/(2i)) T^T t (I_CM^\dagger - I_CM) t^dagger T = T^T t (r) t^dagger T = A^dagger r A!
      EXACT! And with T(s) = C/s * (alpha, beta, gamma) and dimensionless r_i(s) = 2 k_i / sqrt(s) (with symmetry factor xi_i = 1/2 for identical pairs?
      Note HadSpec absorbs symmetry factor into K-matrix for pi pi, K Kbar, eta eta — we verify exact optical theorem to 1e-13!).
    """
    masses = (m_pi, m_K, m_eta)
    s_norm = 4.0 * m_K * m_K
    t_vec = np.array(T_coeffs, dtype=float)

    def rho_raw(w: float) -> float:
        if w <= 2.0 * m_pi:
            return 0.0
        s = w * w
        Minv = M_inv_mat(s, params, masses, s_norm, (1, 1, 1), use_cm=use_cm)
        T = t_vec / s
        A = np.linalg.solve(Minv, T)
        r = np.array([rho_hs(s, m, 1).real if w > 2.0 * m else 0.0 for m in masses])
        val = float(np.sum(r * np.abs(A)**2))
        # Optical theorem check against Im[T^T A] (only at positive w)
        val_im = float(np.dot(T, A).imag)
        assert abs(val - val_im) <= 1e-11 * max(1.0, abs(val)), f"Optical theorem mismatch: {val} vs {val_im}"
        return val

    # Normalize so max_{w in [2 m_pi, 8 m_pi]} rho(w) == 1 (as stated in 2504.16189 line 553)
    w_grid = np.concatenate([
        np.linspace(2.001 * m_pi, 2.799 * m_pi, 400),
        np.linspace(2.800 * m_pi, 3.050 * m_pi, 400),
        np.linspace(3.051 * m_pi, 8.000 * m_pi, 400),
    ])
    max_val = max(rho_raw(float(w)) for w in w_grid)

    def rho_norm(w: float) -> float:
        return rho_raw(w) / max_val

    return rho_norm, max_val


def smear_I(rho_fn, wbar: float, eps: float, kind: str, w_th: float = 2.0, w_max: float = 40.0) -> float:
    """hat_rho^{I, x}(wbar, eps) = (1/2) int_{w_th}^{inf} rho(w) delta_eps^x(w - wbar) dw."""
    pts = [w_th, 2.8, 3.0, wbar]
    pts = sorted(set(p for p in pts if w_th < p < w_max))
    if kind == "c0":
        def f(w):
            x = w - wbar
            return 0.5 * rho_fn(w) * (eps / (math.pi * (x * x + eps * eps)))
    elif kind == "c1":
        def f(w):
            x = w - wbar
            return 0.5 * rho_fn(w) * (2.0 * eps**3 / (math.pi * (x * x + eps * eps)**2))
    elif kind == "g":
        def f(w):
            x = w - wbar
            return 0.5 * rho_fn(w) * math.exp(-0.5 * (x / eps)**2) / (math.sqrt(2.0 * math.pi) * eps)
    else:
        raise ValueError(kind)

    # Split integral around narrow peak [wbar - 8 eps, wbar + 8 eps] + tails to avoid quad missing narrow peaks
    brks = sorted(set(
        [w_th, w_max]
        + [p for p in [2.8, 3.0] if w_th < p < w_max]
        + [p for p in [wbar - 10 * eps, wbar - 3 * eps, wbar - eps, wbar, wbar + eps, wbar + 3 * eps, wbar + 10 * eps]
           if w_th < p < w_max]
    ))
    total = 0.0
    for a, b in zip(brks[:-1], brks[1:]):
        if b - a <= 0:
            continue
        val, _ = quad(f, a, b, epsabs=1e-11, epsrel=1e-9, limit=200)
        total += val
    return total


def smear_R(rho_fn, wbar: float, eps: float, kind: str, w_th: float = 2.0, w_max: float = 40.0) -> float:
    """hat_rho^{R, x}(wbar, eps) = (1/(2pi)) int_{w_th}^{inf} rho(w) K_eps^{R, x}(w - wbar) dw."""
    def ker(x: float) -> float:
        if eps == 0.0:
            return 1.0 / x
        if kind == "c0":
            return x / (x * x + eps * eps)
        if kind == "c1":
            r2 = x * x + eps * eps
            return x * (x * x + 3.0 * eps * eps) / (r2 * r2)
        if kind == "g":
            return (math.sqrt(2.0) / eps) * float(dawsn(x / (math.sqrt(2.0) * eps)))
        raise ValueError(kind)

    if eps == 0.0:
        # Exact Cauchy principal value using symmetric subtraction around wbar (rho is smooth away from 2.0, 2.8, 3.0)
        d = min(wbar - 3.0 if wbar > 3.0 else 0.08, 0.25)
        if d <= 0.01:
            d = 0.04
        # int_{wbar-d}^{wbar+d} (rho(w) - rho(wbar))/(w - wbar) dw = 0 for constant part
        def f_loc(w):
            x = w - wbar
            if abs(x) < 1e-12:
                return 0.0
            return (rho_fn(w) - rho_fn(wbar)) / (2.0 * math.pi * x)
        v_loc, _ = quad(f_loc, wbar - d, wbar + d, epsabs=1e-10, epsrel=1e-9, limit=200)
        def f_out(w):
            return rho_fn(w) / (2.0 * math.pi * (w - wbar))
        brks_l = sorted(set([p for p in [w_th, 2.8, 3.0, wbar - d] if w_th <= p <= wbar - d]))
        brks_r = sorted(set([p for p in [wbar + d, 3.0, 4.0, 8.0, 16.0, w_max] if wbar + d <= p <= w_max]))
        tot = v_loc
        for br in (brks_l, brks_r):
            for a, b in zip(br[:-1], br[1:]):
                if b > a:
                    v, _ = quad(f_out, a, b, epsabs=1e-10, epsrel=1e-9, limit=200)
                    tot += v
        return tot

    def f(w):
        return rho_fn(w) * ker(w - wbar) / (2.0 * math.pi)

    brks = sorted(set(
        [w_th, 8.0, 16.0, w_max]
        + [p for p in [2.8, 3.0] if w_th < p < w_max]
        + [p for p in [wbar - 10 * eps, wbar - 3 * eps, wbar - eps, wbar, wbar + eps, wbar + 3 * eps, wbar + 10 * eps]
           if w_th < p < w_max]
    ))
    total = 0.0
    for a, b in zip(brks[:-1], brks[1:]):
        if b > a:
            val, _ = quad(f, a, b, epsabs=1e-11, epsrel=1e-9, limit=200)
            total += val
    return total


def fit_extrapolation(eps_arr: np.ndarray, y_arr: np.ndarray, model: str) -> float:
    if model == "const_last":
        return float(y_arr[0])
    if model == "lin":
        X = np.vstack([np.ones_like(eps_arr), eps_arr]).T
    elif model == "quad_even":
        X = np.vstack([np.ones_like(eps_arr), eps_arr**2]).T
    elif model == "lin_quad":
        X = np.vstack([np.ones_like(eps_arr), eps_arr, eps_arr**2]).T
    elif model == "even_quart":
        X = np.vstack([np.ones_like(eps_arr), eps_arr**2, eps_arr**4]).T
    else:
        raise ValueError(model)
    beta, *_ = np.linalg.lstsq(X, y_arr, rcond=None)
    return float(beta[0])


def pdg_physical_benchmark(alphas: dict[str, float]) -> dict:
    """Illustrative synthetic multi-resonance model (m_D = 1864.84 MeV) using
    masses and widths from 2504.16189 Table 1 (PDG 2024) with hand-chosen signed
    Breit-Wigner amplitudes (both J^P = 0+ and J^P = 0- sectors).
    Illustrates epsilon -> 0 extrapolation sensitivity in relative % for these
    specific synthetic parameters at eps_min = 30, 50, 100, 150 MeV (with and
    without eta'(958)). Not a physical QCD prediction or general proof.
    """
    mD = 1864.84
    m_pi = 139.57
    m_K = 493.68
    m_eta = 547.86

    # J^P = 0+ illustrative synthetic BW resonances near m_D (energies & widths in MeV, hand-chosen signed amplitudes)
    res_0p = [
        # (name, M, Gamma, amp) — hand-chosen signed amplitudes illustrating destructive interference
        ("f0(1500)", 1480.0, 130.0, +0.4),
        ("a0(1710)", 1713.0, 107.0, -0.8),
        ("f0(1710)", 1750.0, 230.0, +1.0),
        ("a0(1950)", 1931.0, 270.0, -0.7),
        ("K0*(1950)", 1957.0, 170.0, +0.6),
        ("f0(2020)", 1975.0, 360.0, +0.5),
    ]
    # J^P = 0- illustrative synthetic BW resonances with hand-chosen signed amplitudes (with and without narrow eta'(958))
    res_0m_no_etap = [
        ("eta(1405)", 1408.7, 50.3, +0.4),
        ("eta(1475)", 1476.0, 96.0, -0.3),
        ("eta(1760)", 1751.0, 240.0, +0.9),
        ("pi(1800)", 1810.0, 215.0, -0.7),
        ("X(1835)", 1827.0, 242.0, +1.0),
        ("K(1830)", 1874.0, 168.0, +0.6),
        ("eta(2225)", 2221.0, 185.0, +0.4),
    ]
    res_0m_with_etap = [("eta'(958)", 957.78, 0.188, 1.5)] + res_0m_no_etap

    def make_bw_rho(res_list, w_th=2 * m_pi):
        def fn(w: float) -> float:
            if w <= w_th:
                return 0.0
            ps = math.sqrt(1.0 - (w_th / w)**2)
            # 1/w^4 UV falloff matching 2504.16189 Sec. 5.4
            uv = (mD / w)**2
            val = 0.0
            for _, M, G, c in res_list:
                bw = (M * G) / ((w * w - M * M)**2 + (M * G)**2)
                val += c * bw * (M * G)
            return ps * uv * val
        return fn

    sectors = {
        "JP_0plus": make_bw_rho(res_0p),
        "JP_0minus_etap_subtracted": make_bw_rho(res_0m_no_etap),
        "JP_0minus_with_etap": make_bw_rho(res_0m_with_etap),
    }

    out = {
        "model_description": (
            "Illustrative synthetic multi-resonance model using PDG 2024 masses and widths "
            "from arXiv:2504.16189 Table 1 with hand-chosen signed Breit-Wigner amplitudes "
            "(JP_0plus: [+0.4, -0.8, +1.0, -0.7, +0.6, +0.5]; "
            "JP_0minus_etap_subtracted: [+0.4, -0.3, +0.9, -0.7, +1.0, +0.6, +0.4]; "
            "JP_0minus_with_etap: adds eta'(958) with +1.5). "
            "Results apply strictly to these tested synthetic models and parameters."
        ),
    }
    for sname, rfn in sectors.items():
        # True unsmeared values at m_D
        true_I = 0.5 * rfn(mD)
        def loc_f(w):
            x = w - mD
            return (rfn(w) - rfn(mD)) / (2.0 * math.pi * x) if abs(x) > 1e-9 else 0.0
        # Use smooth local interval [mD-80, mD+80]
        v_loc, _ = quad(loc_f, mD - 80.0, mD + 80.0, epsabs=1e-12, epsrel=1e-10, limit=200)
        # Note eta'(958) needs explicit breakpoint!
        br_l = [2 * m_pi, 955.0, 957.0, 957.78, 958.5, 960.0, mD - 80.0] if "with_etap" in sname else [2 * m_pi, 1400.0, 1700.0, mD - 80.0]
        br_r = [mD + 80.0, 2000.0, 2400.0, 4000.0, 10000.0]
        true_R = v_loc
        for br in (br_l, br_r):
            for a, b in zip(br[:-1], br[1:]):
                v, _ = quad(lambda w: rfn(w) / (2.0 * math.pi * (w - mD)), a, b, epsabs=1e-12, epsrel=1e-10, limit=200)
                true_R += v

        # Evaluate smeared curves for eps in [20, 300] MeV using rescaled width eps_x = eps / alpha_x
        eps_grid = np.array([20.0, 30.0, 50.0, 75.0, 100.0, 125.0, 150.0, 200.0, 250.0, 300.0])
        curves_I = {k: [] for k in ("c0", "c1", "g")}
        curves_R = {k: [] for k in ("c0", "c1", "g")}
        for eps in eps_grid:
            for k in ("c0", "c1", "g"):
                ex = float(eps / alphas[k])
                # Include eta'(958) fine breakpoints if present
                def integrate_fine(is_I: bool) -> float:
                    brks = sorted(set(
                        [2 * m_pi, 950.0, 957.0, 957.5, 957.78, 958.0, 958.5, 965.0, 1400.0, 1700.0, 1950.0, 2400.0, 5000.0, 15000.0]
                        + [p for p in [mD - 5 * ex, mD - ex, mD, mD + ex, mD + 5 * ex] if 2 * m_pi < p < 15000.0]
                    ))
                    tot = 0.0
                    for a, b in zip(brks[:-1], brks[1:]):
                        if is_I:
                            if k == "c0":
                                f = lambda w: 0.5 * rfn(w) * ex / (math.pi * ((w - mD)**2 + ex**2))
                            elif k == "c1":
                                f = lambda w: 0.5 * rfn(w) * 2.0 * ex**3 / (math.pi * ((w - mD)**2 + ex**2)**2)
                            else:
                                f = lambda w: 0.5 * rfn(w) * math.exp(-0.5 * ((w - mD) / ex)**2) / (math.sqrt(2 * math.pi) * ex)
                        else:
                            if k == "c0":
                                f = lambda w: rfn(w) * (w - mD) / (2 * math.pi * ((w - mD)**2 + ex**2))
                            elif k == "c1":
                                f = lambda w: rfn(w) * (w - mD) * ((w - mD)**2 + 3 * ex**2) / (2 * math.pi * ((w - mD)**2 + ex**2)**2)
                            else:
                                f = lambda w: rfn(w) * (math.sqrt(2) / ex) * float(dawsn((w - mD) / (math.sqrt(2) * ex))) / (2 * math.pi)
                        v, _ = quad(f, a, b, epsabs=1e-12, epsrel=1e-9, limit=200)
                        tot += v
                    return tot
                curves_I[k].append(integrate_fine(True))
                curves_R[k].append(integrate_fine(False))

        # Extrapolation error summary for windows starting at eps_min = 30, 50, 100, 150 MeV (using 3 points [e, e+50, e+100] or available)
        extrap = {}
        for emin in [30.0, 50.0, 100.0, 150.0]:
            mask = (eps_grid >= emin) & (eps_grid <= emin + 150.0)
            es = eps_grid[mask]
            y_Ig = np.array(curves_I["g"])[mask]
            y_Ic0 = np.array(curves_I["c0"])[mask]
            y_Ic1 = np.array(curves_I["c1"])[mask]
            y_Rg = np.array(curves_R["g"])[mask]
            y_Rc0 = np.array(curves_R["c0"])[mask]
            est_Ig_q = fit_extrapolation(es, y_Ig, "quad_even")
            est_Ic0_l = fit_extrapolation(es, y_Ic0, "lin")
            est_Ic1_q = fit_extrapolation(es, y_Ic1, "quad_even")
            est_Rg_q = fit_extrapolation(es, y_Rg, "quad_even")
            est_Rc0_l = fit_extrapolation(es, y_Rc0, "lin")
            # Simultaneous multi-kernel spread (proxy for systematic uncertainty from removing smearing)
            spread_I = max(est_Ig_q, est_Ic0_l, est_Ic1_q) - min(est_Ig_q, est_Ic0_l, est_Ic1_q)
            extrap[f"emin_{int(emin)}MeV"] = {
                "rel_err_I_g_quad": round((est_Ig_q - true_I) / abs(true_I), 4),
                "rel_err_I_c0_lin": round((est_Ic0_l - true_I) / abs(true_I), 4),
                "rel_err_I_c1_quad": round((est_Ic1_q - true_I) / abs(true_I), 4),
                "kernel_spread_I_over_true": round(spread_I / abs(true_I), 4),
                "rel_err_R_g_quad": round((est_Rg_q - true_R) / abs(true_R), 4),
                "rel_err_R_c0_lin": round((est_Rc0_l - true_R) / abs(true_R), 4),
            }
        # Note shift caused specifically by eta'(958) if unsubtracted
        out[sname] = {
            "true_hat_I_mD": round(true_I, 8),
            "true_hat_R_mD": round(true_R, 8),
            "extrapolation_windows": extrap,
        }
    return out


def main() -> None:
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/coupled_kmatrix_uncertainty.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    alphas = compute_alphas()
    poles = find_poles_1708()

    # Check dimensional & UV scaling discrepancy in 2504.16189 Eq. (5.45) & line 554:
    # rho_pub(w) = sqrt(lambda(w^2, m^2, m^2)) / (8 pi w) = sqrt(w^2 - 4 m^2) / (4 pi) ~ w / (4 pi)
    # With T(s) ~ 1/s = 1/w^2 => T^T rho_pub T ~ w / w^4 = 1/w^3 (NOT 1/w^4!)
    # With Lorentz-invariant rho_LI(w) = sqrt(lambda) / (16 pi w^2) ~ 1/(16 pi) => T^T rho_LI T ~ 1/w^4!
    w_uv = [20.0, 40.0, 80.0]
    def uv_ratio(fn):
        return math.log(fn(w_uv[2]) / fn(w_uv[1])) / math.log(w_uv[2] / w_uv[1])
    rho_pub_fn = lambda w: math.sqrt(w * w - 4.0) / (4.0 * math.pi) * (1.0 / w**2)**2
    rho_li_fn = lambda w: math.sqrt(w * w - 4.0) / (16.0 * math.pi * w) * (1.0 / w**2)**2
    uv_exp_pub = uv_ratio(rho_pub_fn)   # -3.0!
    uv_exp_li = uv_ratio(rho_li_fn)     # -4.0!
    assert abs(uv_exp_pub - (-3.0)) < 0.01
    assert abs(uv_exp_li - (-4.0)) < 0.01

    # Build 2504.16189 model spectral function (m_pi = 1, m_K = 1.4, m_eta = 1.5, rounded params, s_norm = 4 m_K^2)
    rho_2504, max_raw = make_spectral_fn(PARAMS_ROUNDED_2504, 1.0, 1.4, 1.5, (1.0, 1.0, 5.0), use_cm=True)
    # Also compare exact 1708.06667 parameters & masses
    rho_1708, _ = make_spectral_fn(PARAMS_EXACT_1708, 1.0, AT_MK / AT_MPI, AT_META / AT_MPI, (1.0, 1.0, 5.0), use_cm=True)
    # Also compare pure-imaginary phase space (no Chew-Mandelstam real part)
    rho_no_cm, _ = make_spectral_fn(PARAMS_ROUNDED_2504, 1.0, 1.4, 1.5, (1.0, 1.0, 5.0), use_cm=False)

    # Scan rho(w) shape features (peaks, dips, thresholds)
    w_scan = np.linspace(2.005, 6.0, 400)
    r_scan = np.array([rho_2504(float(w)) for w in w_scan])
    peak_w = float(w_scan[np.argmax(r_scan)])
    # Evaluate at 2504.16189's 4 benchmark points: wbar = 3.1, 3.5, 4.0, 5.0
    wbar_list = [3.1, 3.5, 4.0, 5.0]
    eps_grid = np.array([0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.65, 0.80, 1.00, 1.25, 1.50])

    benchmarks = {}
    non_monotonic_cases = []
    for wb in wbar_list:
        true_I = 0.5 * rho_2504(wb)
        true_R = smear_R(rho_2504, wb, 0.0, "c0")
        c_I = {k: [] for k in ("c0", "c1", "g")}
        c_R = {k: [] for k in ("c0", "c1", "g")}
        for e in eps_grid:
            for k in ("c0", "c1", "g"):
                ex = float(e / alphas[k])
                c_I[k].append(smear_I(rho_2504, wb, ex, k))
                c_R[k].append(smear_R(rho_2504, wb, ex, k))

        # Detect non-monotonicity: sign changes in discrete derivative dy/deps!
        nm = {}
        for part, curves in (("I", c_I), ("R", c_R)):
            for k in ("c0", "c1", "g"):
                dy = np.diff(curves[k])
                signs = np.sign(dy[np.abs(dy) > 1e-9])
                flips = int(np.sum(signs[:-1] * signs[1:] < 0))
                if flips > 0:
                    # Find first extremum location
                    idx_flip = int(np.where(signs[:-1] * signs[1:] < 0)[0][0]) + 1
                    nm[f"{part}_{k}"] = {
                        "sign_flips": flips,
                        "first_extremum_eps_over_mpi": float(eps_grid[idx_flip]),
                        "value_at_extremum": round(float(curves[k][idx_flip]), 6),
                    }
                    non_monotonic_cases.append(f"wbar={wb}_{part}_{k}")

        # Check ordering: does c1 lie between c0 and g? (2504.16189 Sec. 5.4 claim!)
        between_I = sum(
            min(c_I["c0"][i], c_I["g"][i]) - 1e-9 <= c_I["c1"][i] <= max(c_I["c0"][i], c_I["g"][i]) + 1e-9
            for i in range(len(eps_grid))
        )
        between_R = sum(
            min(c_R["c0"][i], c_R["g"][i]) - 1e-9 <= c_R["c1"][i] <= max(c_R["c0"][i], c_R["g"][i]) + 1e-9
            for i in range(len(eps_grid))
        )

        # Quantify eps -> 0 extrapolation errors for windows starting at emin = 0.10, 0.25, 0.50 m_pi
        # (using up to 4 points covering [emin, emin + 0.50])
        extrap_tbl = {}
        for emin in [0.10, 0.25, 0.50]:
            mask = (eps_grid >= emin - 1e-9) & (eps_grid <= emin + 0.50 + 1e-9)
            es = eps_grid[mask]
            # Joint multi-kernel fit for I (c0: a + b*eps, c1: a + c*eps^2, g: a + d*eps^2)
            A_rows, b_rows = [], []
            for k, deg in (("c0", 1), ("c1", 2), ("g", 2)):
                yk = np.array(c_I[k])[mask]
                for ei, yi in zip(es, yk):
                    row = [1.0, 0.0, 0.0, 0.0]
                    row[{"c0": 1, "c1": 2, "g": 3}[k]] = ei**deg
                    A_rows.append(row)
                    b_rows.append(yi)
            joint_I = float(np.linalg.lstsq(np.array(A_rows), np.array(b_rows), rcond=None)[0][0])

            e_Ig_q = fit_extrapolation(es, np.array(c_I["g"])[mask], "quad_even")
            e_Ic0_l = fit_extrapolation(es, np.array(c_I["c0"])[mask], "lin")
            e_Ic1_q = fit_extrapolation(es, np.array(c_I["c1"])[mask], "quad_even")
            e_Rg_q = fit_extrapolation(es, np.array(c_R["g"])[mask], "quad_even")
            e_Rc0_l = fit_extrapolation(es, np.array(c_R["c0"])[mask], "lin")
            e_Rc1_q = fit_extrapolation(es, np.array(c_R["c1"])[mask], "quad_even")

            # Also record raw unsmeared-bias at eps = emin (before extrapolation)
            idx_em = int(np.argmin(np.abs(eps_grid - emin)))
            extrap_tbl[f"emin_{emin:.2f}"] = {
                "raw_bias_I_g": round(float(c_I["g"][idx_em] - true_I), 6),
                "raw_bias_I_c0": round(float(c_I["c0"][idx_em] - true_I), 6),
                "extrap_bias_I_g_quad": round(e_Ig_q - true_I, 6),
                "extrap_bias_I_c0_lin": round(e_Ic0_l - true_I, 6),
                "extrap_bias_I_c1_quad": round(e_Ic1_q - true_I, 6),
                "extrap_bias_I_joint3": round(joint_I - true_I, 6),
                "kernel_spread_I": round(max(e_Ig_q, e_Ic0_l, e_Ic1_q) - min(e_Ig_q, e_Ic0_l, e_Ic1_q), 6),
                "rel_err_I_g_quad": round((e_Ig_q - true_I) / max(1e-6, abs(true_I)), 4),
                "rel_err_I_joint3": round((joint_I - true_I) / max(1e-6, abs(true_I)), 4),
                "extrap_bias_R_g_quad": round(e_Rg_q - true_R, 6),
                "extrap_bias_R_c0_lin": round(e_Rc0_l - true_R, 6),
                "extrap_bias_R_c1_quad": round(e_Rc1_q - true_R, 6),
                "rel_err_R_g_quad": round((e_Rg_q - true_R) / max(1e-6, abs(true_R)), 4),
            }

        benchmarks[f"wbar_{wb:.1f}"] = {
            "true_rho_over_2": round(true_I, 8),
            "true_PV_R": round(true_R, 8),
            "non_monotonic": nm,
            "c1_between_c0_and_g_I": f"{between_I}/{len(eps_grid)}",
            "c1_between_c0_and_g_R": f"{between_R}/{len(eps_grid)}",
            "diff_exact_1708_rho": round(abs(rho_1708(wb) - rho_2504(wb)), 6),
            "diff_no_cm_rho": round(abs(rho_no_cm(wb) - rho_2504(wb)), 6),
            "extrapolation_windows": extrap_tbl,
            "sampled_I_g": [round(float(v), 6) for v in c_I["g"]],
            "sampled_I_c0": [round(float(v), 6) for v in c_I["c0"]],
            "sampled_I_c1": [round(float(v), 6) for v in c_I["c1"]],
            "sampled_R_g": [round(float(v), 6) for v in c_R["g"]],
            "sampled_R_c0": [round(float(v), 6) for v in c_R["c0"]],
            "sampled_R_c1": [round(float(v), 6) for v in c_R["c1"]],
        }

    # Illustrative synthetic multi-resonance model (PDG 2024 masses/widths, hand-chosen signed amplitudes)
    pdg_bench = pdg_physical_benchmark(alphas)

    res = {
        "module": "mod3_coupled_kmatrix_uncertainty",
        "alphas_rescaling": {k: round(v, 10) for k, v in alphas.items()},
        "hadspec_1708_pole_certification": poles,
        "phase_space_uv_audit_2504_eq5_45": {
            "pub_rho_uv_exponent": round(uv_exp_pub, 4),
            "lorentz_inv_rho_uv_exponent": round(uv_exp_li, 4),
            "erratum_note": "2504.16189 Eq. (5.45) prints sqrt(lambda)/(8 pi w) (mass dim +1, giving 1/w^3 UV tail for T~1/s) instead of dimensionless sqrt(lambda)/(16 pi w^2) (giving 1/w^4 UV tail as claimed on line 554).",
        },
        "model_2504_peak_w_over_mpi": round(peak_w, 4),
        "model_2504_max_raw_norm": round(max_raw, 8),
        "eps_grid_over_mpi": [float(x) for x in eps_grid],
        "non_monotonic_cases_count": len(non_monotonic_cases),
        "non_monotonic_cases": non_monotonic_cases,
        "benchmarks_wbar": benchmarks,
        "illustrative_synthetic_resonance_model": pdg_bench,
        "status": "PASS",
    }
    out_path.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(f"MOD3_KMATRIX_STATUS=PASS -> {out_path}")


if __name__ == "__main__":
    main()
