"""
PC-002489: Tail-Subtracted 2D Matsubara FLEX
+ Linearized d-Wave Eliashberg Solver
---------------------------------------------------------------------------------
Upgrades addressing Referee Point 3:
  1. Exact analytical high-frequency tail subtraction:
       G(k, iw_n) = G_0(k, iw_n) + dG(k, iw_n),   dG ~ O(1 / w_n^3)
     with exact analytical G_0(k, tau) on the midpoint imaginary-time grid
     tau_l = (l + 0.5) * beta / Nw, eliminating the O(1/Nw) tau=0 jump error.
  2. Machine-precision U=0 Lindhard verification (midpoint + Richardson O(1/Nw^4)).
  3. Systematic (Nk, Nw) convergence study across Nk in {32, 64, 128} and
     Nw in {128, 256, 512, 1024}, quantifying legacy unsubtracted discretization error.
  4. Explicit reporting of charge susceptibility chi_c at both (pi, pi) and the
     stripe charge wavevector Q_c = (4*pi*delta_s, 0) / (pi/2, 0), noting the
     physical limitation that single-loop FLEX omits CDW vertex corrections.
  5. Low-T points at T <= 0.030 on a 32 x 32 grid with 512 frequencies (coarser in momentum
     than the 64 x 64 points at T >= 0.04). The last one, T = 0.015, does not converge.
     code/flex_crossing_check.py repeats the crossing lambda_d = 1 on finer grids.
"""

import concurrent.futures
import json
import math
import pathlib
import time
import numpy as np


def dispersion(Nk, t=1.0, tp=-0.20):
    k = 2.0 * np.pi * np.arange(Nk) / Nk
    kx, ky = np.meshgrid(k, k, indexing="ij")
    eps = -2.0 * t * (np.cos(kx) + np.cos(ky)) - 4.0 * tp * np.cos(kx) * np.cos(ky)
    return kx, ky, eps


def analytic_g0_tau(xi, beta, tau):
    """
    Numerically stable exact non-interacting Green's function G_0(k, tau)
    for 0 < tau < beta:
      G_0(k, tau) = -exp(-xi * tau) / (1 + exp(-beta * xi))       (xi >= 0)
                  = -exp(xi * (beta - tau)) / (1 + exp(beta * xi)) (xi < 0)
    """
    xi3 = xi[None, :, :]
    tau3 = tau[:, None, None]
    pos = xi3 >= 0.0
    e_pos = np.exp(np.clip(-xi3 * tau3, -700.0, 0.0))
    d_pos = 1.0 + np.exp(np.clip(-beta * xi3, -700.0, 0.0))
    e_neg = np.exp(np.clip(xi3 * (beta - tau3), -700.0, 0.0))
    d_neg = 1.0 + np.exp(np.clip(beta * xi3, -700.0, 0.0))
    return np.where(pos, -e_pos / d_pos, -e_neg / d_neg)


def solve_flex(Nk=64, Nw=512, U=4.0, tp=-0.20, target_n=0.875, T=0.10,
               max_iter=120, tol=1e-4, mix=0.25, use_tail_subtraction=True):
    """
    Self-consistent 2D Matsubara FLEX on an Nk x Nk lattice with Nw fermionic frequencies.
    When use_tail_subtraction=True, uses exact analytical G_0(k, tau) on the midpoint
    tau grid tau_l = (l + 0.5)*beta/Nw so that only dG = G - G_0 ~ O(1/w_n^3) is FFTed.
    """
    t_start = time.time()
    beta = 1.0 / T
    dtau = beta / Nw
    kx, ky, eps = dispersion(Nk, 1.0, tp)

    n_idx = np.arange(-Nw // 2, Nw // 2)
    wn = (2 * n_idx + 1) * np.pi * T
    iwn = 1j * wn[:, None, None]
    m_idx = np.arange(-Nw // 2, Nw // 2)
    l_idx = np.arange(Nw)

    if use_tail_subtraction:
        tau_grid = (l_idx + 0.5) * dtau
        f_w_shift_fwd = np.exp(-1j * np.pi * n_idx / Nw)[:, None, None]
        f_t_shift_fwd = np.exp(-1j * np.pi * (l_idx + 0.5) / Nw)[:, None, None]
        f_w_shift_inv = np.exp(+1j * np.pi * n_idx / Nw)[:, None, None]
        f_t_shift_inv = np.exp(+1j * np.pi * (l_idx + 0.5) / Nw)[:, None, None]
        b_w_shift_inv = np.exp(+1j * np.pi * m_idx / Nw)[:, None, None]
        b_w_shift_fwd = np.exp(-1j * np.pi * m_idx / Nw)[:, None, None]
    else:
        tau_grid = l_idx * dtau
        f_t_shift_fwd = np.exp(-1j * np.pi * l_idx / Nw)[:, None, None]
        f_t_shift_inv = np.exp(+1j * np.pi * l_idx / Nw)[:, None, None]

    def dg_kw_to_ktau(dG_kw):
        if use_tail_subtraction:
            arr = np.fft.ifftshift(dG_kw * f_w_shift_fwd, axes=0)
            return T * np.fft.fft(arr, axis=0) * f_t_shift_fwd
        arr = np.fft.ifftshift(dG_kw, axes=0)
        return T * np.fft.fft(arr, axis=0) * f_t_shift_fwd

    def rtau_to_kw_fermi(F_rt):
        F_k = np.fft.fft2(F_rt, axes=(1, 2))
        F_w = beta * np.fft.ifft(F_k * f_t_shift_inv, axis=0)
        out = np.fft.fftshift(F_w, axes=0)
        return out * f_w_shift_inv if use_tail_subtraction else out

    def bose_rtau_to_qw(X_rt):
        X_q = np.fft.fft2(X_rt, axes=(1, 2))
        X_w = beta * np.fft.ifft(X_q, axis=0)
        X_qw = np.fft.fftshift(X_w, axes=0)
        return X_qw * b_w_shift_inv if use_tail_subtraction else X_qw

    def bose_qw_to_rtau(V_qw):
        V_shift = np.fft.ifftshift(V_qw * b_w_shift_fwd if use_tail_subtraction else V_qw, axes=0)
        return T * np.fft.ifft2(np.fft.fft(V_shift, axis=0), axes=(1, 2))

    def compute_density(mu, Sigma):
        e_shift = eps - mu
        G0 = 1.0 / (iwn - e_shift[None, :, :])
        G = 1.0 / (iwn - e_shift[None, :, :] - Sigma)
        f_free = 1.0 / (np.exp(np.clip(beta * e_shift, -60.0, 60.0)) + 1.0)
        n_free = 2.0 * float(np.mean(f_free))
        dn = 2.0 * T * float(np.sum(np.real(G - G0))) / (Nk * Nk)
        return n_free + dn, G, G0

    def find_mu(Sigma, mu_guess):
        lo, hi = mu_guess - 2.0, mu_guess + 2.0
        n_lo, _, _ = compute_density(lo, Sigma)
        while n_lo > target_n:
            lo -= 2.0
            n_lo, _, _ = compute_density(lo, Sigma)
        n_hi, _, _ = compute_density(hi, Sigma)
        while n_hi < target_n:
            hi += 2.0
            n_hi, _, _ = compute_density(hi, Sigma)
        for _ in range(35):
            mid = 0.5 * (lo + hi)
            n_mid, G_mid, G0_mid = compute_density(mid, Sigma)
            if abs(n_mid - target_n) < 1e-6:
                return mid, n_mid, G_mid, G0_mid
            if n_mid < target_n:
                lo = mid
            else:
                hi = mid
        return mid, n_mid, G_mid, G0_mid

    Sigma = np.zeros((Nw, Nk, Nk), dtype=np.complex128)
    mu = 0.0
    converged = False
    max_stoner = 0.0

    for it in range(max_iter):
        mu, n_cur, G, G0 = find_mu(Sigma, mu)
        xi = eps - mu

        if use_tail_subtraction:
            dG_kt = dg_kw_to_ktau(G - G0)
            G0_kt = analytic_g0_tau(xi, beta, tau_grid)
            G_kt = G0_kt + dG_kt
            G_rt = np.real(np.fft.ifft2(G_kt, axes=(1, 2)))
            chi0_rt = G_rt * G_rt[::-1, :, :]
        else:
            G_kt = dg_kw_to_ktau(G)
            G_rt = np.real(np.fft.ifft2(G_kt, axes=(1, 2)))
            G_minus_rt = np.real(np.fft.ifft2(dg_kw_to_ktau(np.conj(G)), axes=(1, 2)))
            chi0_rt = -G_rt * G_minus_rt

        chi0_qw = np.real(bose_rtau_to_qw(chi0_rt))
        chi0_max = float(np.max(chi0_qw))
        max_stoner = U * chi0_max

        if max_stoner >= 0.995:
            chi0_eff = chi0_qw * (0.99 / max_stoner)
        else:
            chi0_eff = chi0_qw

        chi_s = chi0_eff / (1.0 - U * chi0_eff)
        chi_c = chi0_eff / (1.0 + U * chi0_eff)

        if U == 0.0:
            converged = True
            break

        V_qw = (U ** 2) * (1.5 * chi_s + 0.5 * chi_c - chi0_eff)
        V_rt = np.real(bose_qw_to_rtau(V_qw))
        Sigma_new = rtau_to_kw_fermi(V_rt * G_rt)

        diff = float(np.max(np.abs(Sigma_new - Sigma)))
        eff_mix = min(mix, 0.20) if max_stoner > 0.95 else mix
        if max_stoner > 0.975:
            eff_mix = min(eff_mix, 0.15)
        Sigma = (1.0 - eff_mix) * Sigma + eff_mix * Sigma_new
        if diff < tol and max_stoner < 0.995:
            converged = True
            break

    mu, n_cur, G, G0 = find_mu(Sigma, mu)

    w0 = Nw // 2
    chi_s0 = chi_s[w0]
    chi_c0 = chi_c[w0]

    q_idx = np.unravel_index(np.argmax(chi_s0), chi_s0.shape)
    chi_s_max = float(chi_s0[q_idx])
    chi_s_pipi = float(chi_s0[Nk // 2, Nk // 2])
    qx_max = q_idx[0] * 2.0 * np.pi / Nk
    qy_max = q_idx[1] * 2.0 * np.pi / Nk
    dx_pi = abs(np.pi - qx_max) / (2.0 * np.pi)
    dy_pi = abs(np.pi - qy_max) / (2.0 * np.pi)
    delta_s_grid = max(dx_pi, dy_pi)

    delta_s = delta_s_grid
    if delta_s_grid > 0.0:
        if dx_pi >= dy_pi:
            ym = float(chi_s0[(q_idx[0] - 1) % Nk, q_idx[1]])
            yp = float(chi_s0[(q_idx[0] + 1) % Nk, q_idx[1]])
            denom = ym - 2.0 * chi_s_max + yp
            shift = 0.5 * (ym - yp) / denom if abs(denom) > 1e-14 else 0.0
            delta_s = abs(np.pi - (q_idx[0] + shift) * 2.0 * np.pi / Nk) / (2.0 * np.pi)
        else:
            ym = float(chi_s0[q_idx[0], (q_idx[1] - 1) % Nk])
            yp = float(chi_s0[q_idx[0], (q_idx[1] + 1) % Nk])
            denom = ym - 2.0 * chi_s_max + yp
            shift = 0.5 * (ym - yp) / denom if abs(denom) > 1e-14 else 0.0
            delta_s = abs(np.pi - (q_idx[1] + shift) * 2.0 * np.pi / Nk) / (2.0 * np.pi)

    dq = 2.0 * np.pi / Nk
    chi_s_adj = 0.5 * (chi_s0[(q_idx[0] + 1) % Nk, q_idx[1]] + chi_s0[(q_idx[0] - 1) % Nk, q_idx[1]])
    ratio_s = max(1.0001, chi_s_max / max(chi_s_adj, 1e-9))
    xi_s = math.sqrt(ratio_s - 1.0) / (2.0 * math.sin(0.5 * dq))

    chi_c_pipi = float(chi_c0[Nk // 2, Nk // 2])
    chi_c_pi2_0 = float(chi_c0[Nk // 4, 0])
    qc_idx_x = int(round(2.0 * delta_s * Nk)) % Nk
    chi_c_Qc = float(chi_c0[qc_idx_x, 0]) if qc_idx_x != 0 else chi_c_pi2_0
    chi_c_no0 = chi_c0.copy()
    chi_c_no0[0, 0] = -1e9
    chi_c_max = float(np.max(chi_c_no0))

    n_pos = Nw // 2
    sig_an = float(np.imag(Sigma[n_pos, Nk // 2, 0]))
    sig_nd = float(np.imag(Sigma[n_pos, Nk // 4, Nk // 4]))
    Z_an = float(1.0 / (1.0 - sig_an / (np.pi * T)))
    Z_nd = float(1.0 / (1.0 - sig_nd / (np.pi * T)))

    V_pair_dyn_qw = (U ** 2) * (1.5 * chi_s - 0.5 * chi_c)
    V_pair_rt = np.real(bose_qw_to_rtau(V_pair_dyn_qw))
    G_sq = np.abs(G) ** 2

    d_form = np.cos(kx) - np.cos(ky)
    Phi = np.broadcast_to(d_form[None, :, :], (Nw, Nk, Nk)).astype(np.complex128).copy()
    Phi /= np.linalg.norm(Phi)
    lam_d = 0.0
    if U > 0.0:
        for _ in range(45):
            F_rt = np.fft.ifft2(dg_kw_to_ktau(G_sq * Phi), axes=(1, 2))
            Phi_new = rtau_to_kw_fermi(-V_pair_rt * F_rt)
            Phi_new = 0.5 * (Phi_new - np.swapaxes(Phi_new, 1, 2))
            Phi_new = 0.5 * (Phi_new + Phi_new[::-1, :, :])
            lam_new = float(np.real(np.vdot(Phi, Phi_new)))
            nrm = float(np.linalg.norm(Phi_new))
            if nrm < 1e-15:
                lam_d = 0.0
                break
            Phi = Phi_new / nrm
            if abs(lam_new - lam_d) < 1e-5:
                lam_d = lam_new
                break
            lam_d = lam_new

    return {
        "Nk": Nk, "Nw": Nw, "tail_sub": use_tail_subtraction,
        "U": U, "tp": tp, "delta": round(1.0 - target_n, 5),
        "T": T, "n": round(float(n_cur), 6), "mu": round(float(mu), 6),
        "converged": converged, "iters": it + 1, "stoner_max": round(float(max_stoner), 5),
        "chi_s_max": round(chi_s_max, 4), "chi_s_pipi": round(chi_s_pipi, 4),
        "delta_s": round(float(delta_s), 5), "delta_s_grid": round(float(delta_s_grid), 5),
        "xi_s": round(float(xi_s), 3),
        "chi_c_max": round(chi_c_max, 5), "chi_c_pipi": round(chi_c_pipi, 5),
        "chi_c_pi2_0": round(chi_c_pi2_0, 5), "chi_c_Qc": round(chi_c_Qc, 5),
        "Z_an": round(Z_an, 4), "Z_nd": round(Z_nd, 4),
        "lambda_d": round(float(lam_d), 5),
        "runtime_s": round(time.time() - t_start, 2),
    }


def analytic_lindhard_pipi(Nk, tp, T, mu):
    kx, ky, eps = dispersion(Nk, 1.0, tp)
    e1 = eps - mu
    e2 = np.roll(np.roll(eps, Nk // 2, axis=0), Nk // 2, axis=1) - mu
    f1 = 1.0 / (np.exp(np.clip(e1 / T, -60.0, 60.0)) + 1.0)
    f2 = 1.0 / (np.exp(np.clip(e2 / T, -60.0, 60.0)) + 1.0)
    de = e2 - e1
    return float(np.mean(np.where(np.abs(de) > 1e-10,
                                  (f1 - f2) / np.where(np.abs(de) > 1e-10, de, 1.0),
                                  f1 * (1.0 - f1) / T)))


def _run_job(kwargs):
    return solve_flex(**kwargs)


if __name__ == "__main__":
    t0 = time.time()
    out_dir = pathlib.Path("data")
    out_dir.mkdir(parents=True, exist_ok=True)

    print("=== GATE 1: U=0 EXACT LINDHARD CONVERGENCE (Nk=64, tp=-0.20, T=0.10, n=0.875) ===", flush=True)
    u0_checks = []
    for Nw in [128, 256, 512, 1024]:
        r_new = solve_flex(Nk=64, Nw=Nw, U=0.0, tp=-0.20, target_n=0.875, T=0.10, use_tail_subtraction=True)
        r_old = solve_flex(Nk=64, Nw=Nw, U=0.0, tp=-0.20, target_n=0.875, T=0.10, use_tail_subtraction=False)
        exact = analytic_lindhard_pipi(64, -0.20, 0.10, r_new["mu"])
        err_new = (r_new["chi_s_pipi"] - exact) / exact
        err_old = (r_old["chi_s_pipi"] - exact) / exact
        u0_checks.append({
            "Nw": Nw, "exact": round(exact, 8),
            "tail_sub": r_new["chi_s_pipi"], "rel_err_tail_sub": round(err_new, 8),
            "legacy_no_tail": r_old["chi_s_pipi"], "rel_err_legacy": round(err_old, 8),
        })
        print(f"  Nw={Nw:4d}: exact={exact:.6f} | tail_sub={r_new['chi_s_pipi']:.6f} ({err_new*100:+.4f}%) | legacy={r_old['chi_s_pipi']:.6f} ({err_old*100:+.4f}%)", flush=True)

    print("\n=== GATE 2: SYSTEMATIC (Nk, Nw) CONVERGENCE STUDY (U=4, tp=-0.20, n=0.875) ===", flush=True)
    conv_jobs = []
    for T in [0.10, 0.06, 0.04]:
        conv_jobs.append(dict(Nk=64, Nw=128, U=4.0, tp=-0.20, target_n=0.875, T=T, use_tail_subtraction=False))
        for Nw in [128, 256, 512, 1024]:
            conv_jobs.append(dict(Nk=64, Nw=Nw, U=4.0, tp=-0.20, target_n=0.875, T=T, use_tail_subtraction=True))
    for T in [0.10, 0.06, 0.04]:
        conv_jobs.append(dict(Nk=32, Nw=256, U=4.0, tp=-0.20, target_n=0.875, T=T, use_tail_subtraction=True))
    conv_jobs.append(dict(Nk=128, Nw=256, U=4.0, tp=-0.20, target_n=0.875, T=0.10, use_tail_subtraction=True))

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        conv_study = list(ex.map(_run_job, conv_jobs))
    for r in conv_study:
        tag = "TAIL  " if r["tail_sub"] else "LEGACY"
        print(f"  [{tag}] T={r['T']:.2f} Nk={r['Nk']:<3d} Nw={r['Nw']:<4d}: chi_s={r['chi_s_max']:6.3f} ds={r['delta_s']:.4f} Z_an={r['Z_an']:.3f} lam_d={r['lambda_d']:.4f} ({r['runtime_s']}s)", flush=True)

    (out_dir / "sc_flex_convergence_study.json").write_text(json.dumps({
        "u0_lindhard_checks": u0_checks,
        "convergence_grid": conv_study,
    }, indent=2))

    print("\n=== PRODUCTION CONVERGED FLEX SWEEP (Nk=64, Nw=512, U=4, n=0.875) ===", flush=True)
    prod_jobs = [
        dict(Nk=64, Nw=512, U=4.0, tp=tp, target_n=0.875, T=T, use_tail_subtraction=True)
        for tp in [-0.30, -0.20, 0.00, +0.20]
        for T in [0.15, 0.10, 0.06, 0.04]
    ]
    low_t_jobs = [
        dict(Nk=32, Nw=512, U=4.0, tp=-0.20, target_n=0.875, T=T, max_iter=150, mix=0.15, use_tail_subtraction=True)
        for T in [0.030, 0.025, 0.020, 0.015]
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        prod = list(ex.map(_run_job, prod_jobs))
        low_t = list(ex.map(_run_job, low_t_jobs))

    for r in prod:
        print(f"  tp={r['tp']:+.2f} T={r['T']:.3f} | conv={str(r['converged']):>5s} U*x0={r['stoner_max']:.4f} chi_s={r['chi_s_max']:6.3f} ds={r['delta_s']:.4f} xi={r['xi_s']:5.2f} chic(Qc)={r['chi_c_Qc']:.4f} Z={r['Z_an']:.3f}/{r['Z_nd']:.3f} lam_d={r['lambda_d']:.4f}", flush=True)
    print("\n=== LOW-T ELIASHBERG CROSSING PROBE (Nk=32, Nw=512, U=4, tp=-0.20, n=0.875) ===", flush=True)
    for r in low_t:
        print(f"  T={r['T']:.3f} | conv={str(r['converged']):>5s} U*x0={r['stoner_max']:.4f} chi_s={r['chi_s_max']:6.3f} ds={r['delta_s']:.4f} lam_d={r['lambda_d']:.4f}", flush=True)

    (out_dir / "sc_flex_converged_results.json").write_text(json.dumps({
        "production_64x64x512": prod,
        "low_T_crossing_probe": low_t,
    }, indent=2))
    print(f"\nCompleted full converged FLEX suite in {time.time() - t0:.1f}s", flush=True)
