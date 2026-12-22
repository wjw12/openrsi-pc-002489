"""
Two checks of the solvers against independent small-lattice calculations. About 30 s on one core.

    python3 code/check_small_exact.py

1. Exact diagonalization of the 2x2 torus (U=4, t'=-0.2, mu=0.9, bt=3, grand canonical, bonds built
   as in the DQMC code) against two stored runs of code/unbiased_dqmc_stiffness.cpp:
     --Lx 2 --Ly 2 --U 4 --tp -0.2 --mu 0.9 --beta 3 --dtau 0.08 (0.04) --warm 500 --meas 20000
     --eq_stride 2 --ut_stride 4 --seed 5
2. FLEX and the linearized gap equation on a 4x4 momentum grid (U=4, t'=-0.2, n=0.875, T=0.2) with
   explicit momentum sums and linear frequency convolutions, against solve_flex.
"""
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.signal import fftconvolve

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from sc_flex_2d import solve_flex


def exact_2x2(U, tp, mu, beta):
    N, dim = 4, 256
    c = []
    for m in range(2 * N):
        a = np.zeros((dim, dim))
        for s in range(dim):
            if s >> m & 1:
                a[s ^ (1 << m), s] = (-1) ** bin(s & ((1 << m) - 1)).count("1")
        c.append(a)
    n = [a.T @ a for a in c]
    idx = lambda x, y: x % 2 + 2 * (y % 2)
    H, K, J = np.zeros((dim, dim)), np.zeros((dim, dim)), [np.zeros((dim, dim)) for _ in range(2)]
    for i in range(N):
        x, y = i % 2, i // 2
        for dx, dy, tv in [(1, 0, 1.0), (0, 1, 1.0), (1, 1, tp), (1, -1, tp)]:
            for s in (0, N):
                hop = c[idx(x + dx, y + dy) + s].T @ c[i + s]
                H -= tv * (hop + hop.T)
                if dx:
                    K += tv * (hop + hop.T)
                    J[0] += tv * np.cos(np.pi * (x + 0.5)) * (hop - hop.T)
                    J[1] += tv * np.sin(np.pi * (x + 0.5)) * (hop - hop.T)
        H += U * n[i] @ n[i + N] - mu * (n[i] + n[i + N])
    E, V = np.linalg.eigh(H)
    w = np.exp(-beta * (E - E[0]))
    w /= w.sum()
    ev = lambda A: float(np.einsum("i,ji,jk,ki->", w, V, A, V, optimize=True))

    def static(A, B):  # integral over imaginary time of <A(tau) B>
        a, b, dE = V.T @ A @ V, V.T @ B @ V, E[None, :] - E[:, None]
        far = abs(dE) > 1e-10
        k = np.where(far, (w[:, None] - w[None, :]) / np.where(far, dE, 1), beta * w[:, None])
        return float((a * b.T * k).sum())

    st = [1, -1, -1, 1]
    Mz = sum(st[i] * (n[i] - n[i + N]) for i in range(N))
    Mc = sum(st[i] * (n[i] + n[i + N]) for i in range(N))
    D = sum(f * c[idx(i % 2 + a, i // 2 + b) + N] @ c[i] for i in range(N)
            for a, b, f in [(1, 0, 1), (-1, 0, 1), (0, 1, -1), (0, -1, -1)])
    return {"n": sum(map(ev, n)) / N, "mKx": ev(K) / N, "S_pipi": ev(Mz @ Mz) / N, "Sc_pipi": ev(Mc @ Mc) / N,
            "Lam_qx1": -(static(J[0], J[0]) + static(J[1], J[1])) / N,
            "Pd": ev(D.T @ D) / (4 * N), "chi_d": static(D, D.T) / (4 * N)}


def flex_direct(Nk, U, tp, nt, T, Nw=1024):
    N = Nk * Nk
    k = 2 * np.pi * np.arange(Nk) / Nk
    kx, ky = [a.ravel() for a in np.meshgrid(k, k, indexing="ij")]
    eps = -2 * (np.cos(kx) + np.cos(ky)) - 4 * tp * np.cos(kx) * np.cos(ky)
    ix, iy = np.arange(N) // Nk, np.arange(N) % Nk
    add = lambda a, b: ((ix[a] + ix[b]) % Nk) * Nk + (iy[a] + iy[b]) % Nk
    sub = lambda a, b: ((ix[a] - ix[b]) % Nk) * Nk + (iy[a] - iy[b]) % Nk
    wn = (2 * np.arange(-Nw // 2, Nw // 2) + 1) * np.pi * T
    M = Nw // 2
    w_out = (2 * np.arange(M, 400000) + 1) * np.pi * T
    tail = 2 * T * np.sum(1 / w_out ** 2)

    def density(mu, S):
        G, G0 = 1 / (1j * wn[:, None] + mu - eps - S), 1 / (1j * wn[:, None] + mu - eps)
        return 2 * np.mean(1 / (np.exp((eps - mu) / T) + 1)) + 2 * T * np.sum((G - G0).real) / N, G

    S = np.zeros((Nw, N), complex)
    for _ in range(400):
        mu = brentq(lambda m: density(m, S)[0] - nt, -6, 6, xtol=1e-12)
        G = density(mu, S)[1]
        chi = np.zeros((2 * M + 1, N))
        for q in range(N):
            s = sum(fftconvolve(G[:, add(p, q)], G[::-1, p]) for p in range(N))
            chi[:, q] = (-T / N * s).real[Nw - 1 - M:Nw + M]
        chi[M - M // 4:M + M // 4 + 1] += tail
        cs, cc = chi / (1 - U * chi), chi / (1 + U * chi)
        V = U * U * (1.5 * cs + 0.5 * cc - chi)
        new = np.array([T / N * sum(fftconvolve(G[:, sub(p, q)], V[:, q]) for q in range(N))[M:M + Nw]
                        for p in range(N)]).T
        d = abs(new - S).max()
        S = 0.6 * S + 0.4 * new
        if d < 1e-7:
            break
    W, G2 = U * U * (1.5 * cs - 0.5 * cc), abs(G) ** 2
    P, lam = np.tile(np.cos(kx) - np.cos(ky), (Nw, 1)), 0.0
    for _ in range(300):
        P /= np.linalg.norm(P)
        Q = np.array([-T / N * sum(fftconvolve((G2 * P)[:, sub(p, q)], W[:, q]) for q in range(N))[M:M + Nw]
                      for p in range(N)]).T
        old, lam, P = lam, float((P * Q).sum()), Q
        if abs(lam - old) < 1e-9:
            break
    return mu, cs[M].max(), lam


if __name__ == "__main__":
    ed = exact_2x2(4.0, -0.2, 0.9, 3.0)
    runs = [json.loads((HERE.parent / "data" / "check_2x2" / f"dqmc_2x2_dtau{t}.json").read_text()) for t in ("008", "004")]
    print("2x2, U=4, t'=-0.2, mu=0.9, bt=3: exact diagonalization | " + " | ".join(f"DQMC dtau={r['dtau']:.4f}" for r in runs))
    for k in ed:
        print(f"  {k:8s} {ed[k]:.5f} | " + " | ".join(
            f"{r[k]:.5f} +- {r[k + '_err']:.5f} ({(r[k] - ed[k]) / r[k + '_err']:+.1f} s)" for r in runs))
    mu, cs, lam = flex_direct(4, 4.0, -0.2, 0.875, 0.2)
    print(f"FLEX 4x4, U=4, T=0.2, direct sums: mu={mu:.5f} chi_s_max={cs:.4f} lambda_d={lam:.5f}")
    for Nw in (512, 1024):
        r = solve_flex(Nk=4, Nw=Nw, U=4.0, tp=-0.2, target_n=0.875, T=0.2, max_iter=400, tol=1e-7)
        print(f"  solve_flex, {Nw} frequencies:           mu={r['mu']:.5f} chi_s_max={r['chi_s_max']:.4f} lambda_d={r['lambda_d']:.5f}")
