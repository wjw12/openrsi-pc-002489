#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

extern "C" {
    void dgemm_(const char* transa, const char* transb,
                const int* m, const int* n, const int* k,
                const double* alpha, const double* a, const int* lda,
                const double* b, const int* ldb,
                const double* beta, double* c, const int* ldc);
    void dgesv_(const int* n, const int* nrhs, double* a, const int* lda,
                int* ipiv, double* b, const int* ldb, int* info);
    void dsyev_(const char* jobz, const char* uplo, const int* n,
                double* a, const int* lda, double* w,
                double* work, const int* lwork, int* info);
}

static constexpr double PI = 3.14159265358979323846;

inline void matmul(int n, const double* A, const double* B, double* C) {
    const double alpha = 1.0, beta = 0.0;
    dgemm_("N", "N", &n, &n, &n, &alpha, A, &n, B, &n, &beta, C, &n);
}

inline void mat_identity(int n, double* A) {
    std::fill(A, A + n * n, 0.0);
    for (int i = 0; i < n; ++i) A[i + i * n] = 1.0;
}

void udt_decompose(int n, const double* A, double* Q, double* D, double* T) {
    std::vector<double> M(A, A + n * n);
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<double> norms(n, 0.0);
    for (int j = 0; j < n; ++j) {
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += M[i + j * n] * M[i + j * n];
        norms[j] = s;
    }
    std::vector<double> Tp(n * n, 0.0);
    for (int k = 0; k < n; ++k) {
        int piv = k;
        double maxn = norms[k];
        for (int j = k + 1; j < n; ++j)
            if (norms[j] > maxn) { maxn = norms[j]; piv = j; }
        if (piv != k) {
            std::swap(perm[k], perm[piv]);
            std::swap(norms[k], norms[piv]);
            for (int i = 0; i < n; ++i) std::swap(M[i + k * n], M[i + piv * n]);
            for (int i = 0; i < k; ++i) std::swap(Tp[i + k * n], Tp[i + piv * n]);
        }
        double d = std::sqrt(std::max(0.0, norms[k]));
        D[k] = d;
        if (d > 1e-15) {
            double invd = 1.0 / d;
            for (int i = 0; i < n; ++i) Q[i + k * n] = M[i + k * n] * invd;
        } else {
            for (int i = 0; i < n; ++i) Q[i + k * n] = (i == k ? 1.0 : 0.0);
            for (int prev = 0; prev < k; ++prev) {
                double dot = 0.0;
                for (int i = 0; i < n; ++i) dot += Q[i + prev * n] * Q[i + k * n];
                for (int i = 0; i < n; ++i) Q[i + k * n] -= dot * Q[i + prev * n];
            }
            double nrm = 0.0;
            for (int i = 0; i < n; ++i) nrm += Q[i + k * n] * Q[i + k * n];
            nrm = std::sqrt(nrm);
            if (nrm > 1e-15) for (int i = 0; i < n; ++i) Q[i + k * n] /= nrm;
        }
        Tp[k + k * n] = 1.0;
        for (int j = k + 1; j < n; ++j) {
            double dot = 0.0;
            for (int i = 0; i < n; ++i) dot += Q[i + k * n] * M[i + j * n];
            Tp[k + j * n] = (d > 1e-15) ? (dot / d) : 0.0;
            double ns = 0.0;
            for (int i = 0; i < n; ++i) {
                M[i + j * n] -= dot * Q[i + k * n];
                ns += M[i + j * n] * M[i + j * n];
            }
            norms[j] = ns;
        }
    }
    std::fill(T, T + n * n, 0.0);
    for (int j = 0; j < n; ++j) {
        int orig_j = perm[j];
        for (int i = 0; i < n; ++i) T[i + orig_j * n] = Tp[i + j * n];
    }
}

void green_from_udt(int n, const double* U, const double* D, const double* T, double* G) {
    std::vector<double> inv_dmax(n), dmin(n);
    for (int i = 0; i < n; ++i) {
        if (std::abs(D[i]) > 1.0) { inv_dmax[i] = 1.0 / D[i]; dmin[i] = 1.0; }
        else { inv_dmax[i] = 1.0; dmin[i] = D[i]; }
    }
    std::vector<double> M(n * n, 0.0), rhs(n * n, 0.0);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            M[i + j * n] = inv_dmax[i] * U[j + i * n] + dmin[i] * T[i + j * n];
            rhs[i + j * n] = inv_dmax[i] * U[j + i * n];
        }
    std::vector<int> ipiv(n);
    int info = 0;
    dgesv_(&n, &n, M.data(), &n, ipiv.data(), rhs.data(), &n, &info);
    std::copy(rhs.begin(), rhs.end(), G);
}

void compute_green_stable(int n, int L, int l_cur, const std::vector<double>& expK,
                          const std::vector<int>& hs, int spin, double alpha,
                          int nwrap, double* G_out) {
    std::vector<double> U(n * n), D(n, 1.0), T(n * n);
    mat_identity(n, U.data()); mat_identity(n, T.data());
    std::vector<double> tmp(n * n), tmp2(n * n);
    for (int step = 0; step < L; step += nwrap) {
        int step_end = std::min(L, step + nwrap);
        mat_identity(n, tmp.data());
        for (int s = step; s < step_end; ++s) {
            int t = (l_cur + 1 + s) % L;
            matmul(n, expK.data(), tmp.data(), tmp2.data());
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    tmp[i + j * n] = std::exp(spin * alpha * hs[t * n + i]) * tmp2[i + j * n];
        }
        matmul(n, tmp.data(), U.data(), tmp2.data());
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) tmp[i + j * n] = tmp2[i + j * n] * D[j];
        std::vector<double> Unew(n * n), Dnew(n), Tnew(n * n);
        udt_decompose(n, tmp.data(), Unew.data(), Dnew.data(), Tnew.data());
        matmul(n, Tnew.data(), T.data(), tmp2.data());
        T.swap(tmp2); U.swap(Unew); D.swap(Dnew);
    }
    green_from_udt(n, U.data(), D.data(), T.data(), G_out);
}

void compute_udt_range(int n, int L, int t_start, int count, const std::vector<double>& expK,
                       const std::vector<int>& hs, int spin, double alpha, int nwrap,
                       std::vector<double>& U, std::vector<double>& D, std::vector<double>& T) {
    U.assign(n * n, 0.0); D.assign(n, 1.0); T.assign(n * n, 0.0);
    mat_identity(n, U.data()); mat_identity(n, T.data());
    std::vector<double> tmp(n * n), tmp2(n * n);
    for (int step = 0; step < count; step += nwrap) {
        int step_end = std::min(count, step + nwrap);
        mat_identity(n, tmp.data());
        for (int s = step; s < step_end; ++s) {
            int t = (t_start + s) % L;
            matmul(n, expK.data(), tmp.data(), tmp2.data());
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    tmp[i + j * n] = std::exp(spin * alpha * hs[t * n + i]) * tmp2[i + j * n];
        }
        matmul(n, tmp.data(), U.data(), tmp2.data());
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) tmp[i + j * n] = tmp2[i + j * n] * D[j];
        std::vector<double> Unew(n * n), Dnew(n), Tnew(n * n);
        udt_decompose(n, tmp.data(), Unew.data(), Dnew.data(), Tnew.data());
        matmul(n, Tnew.data(), T.data(), tmp2.data());
        T.swap(tmp2); U.swap(Unew); D.swap(Dnew);
    }
}

void compute_unequal_time_green_full(int n,
    const std::vector<double>& UL, const std::vector<double>& DL, const std::vector<double>& TL,
    const std::vector<double>& UR, const std::vector<double>& DR, const std::vector<double>& TR,
    std::vector<double>& G_00, std::vector<double>& G_ll,
    std::vector<double>& G_l0, std::vector<double>& G_0l) {
    int N2 = 2 * n;
    std::vector<double> M(N2 * N2, 0.0), rhs(N2 * N2, 0.0);
    std::vector<double> dlp(n), dlm(n), drp(n), drm(n);
    for (int i = 0; i < n; ++i) {
        if (std::abs(DL[i]) > 1.0) { dlp[i] = 1.0 / DL[i]; dlm[i] = 1.0; }
        else { dlp[i] = 1.0; dlm[i] = DL[i]; }
        if (std::abs(DR[i]) > 1.0) { drp[i] = 1.0 / DR[i]; drm[i] = 1.0; }
        else { drp[i] = 1.0; drm[i] = DR[i]; }
    }
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            double r_ut = drp[i] * UR[j + i * n];
            double l_ut = dlp[i] * UL[j + i * n];
            M[i + j * N2]             = r_ut;
            M[i + (j + n) * N2]       = drm[i] * TR[i + j * n];
            M[(i + n) + j * N2]       = -dlm[i] * TL[i + j * n];
            M[(i + n) + (j + n) * N2] = l_ut;
            rhs[i + j * N2]             = r_ut;
            rhs[(i + n) + (j + n) * N2] = l_ut;
        }
    }
    std::vector<int> ipiv(N2);
    int info = 0;
    dgesv_(&N2, &N2, M.data(), &N2, ipiv.data(), rhs.data(), &N2, &info);
    G_00.resize(n * n); G_ll.resize(n * n); G_l0.resize(n * n); G_0l.resize(n * n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            G_00[i + j * n] = rhs[i + j * N2];
            G_ll[i + j * n] = rhs[(i + n) + (j + n) * N2];
            G_l0[i + j * n] = rhs[(i + n) + j * N2];
            G_0l[i + j * n] = rhs[i + (j + n) * N2];
        }
}

struct Lattice {
    int Lx, Ly, N;
    double t, tp;
    std::vector<double> K, expK, expK_inv;
    std::vector<int> nbr_px, nbr_mx, nbr_py, nbr_my, nbr_pxpy, nbr_pxmy, nbr_mxpy, nbr_mxmy;
    int idx(int x, int y) const { return ((x % Lx + Lx) % Lx) + ((y % Ly + Ly) % Ly) * Lx; }
    void build(int lx, int ly, double t_, double tp_, double mu, double dtau) {
        Lx = lx; Ly = ly; N = lx * ly; t = t_; tp = tp_;
        K.assign(N * N, 0.0);
        nbr_px.resize(N); nbr_mx.resize(N); nbr_py.resize(N); nbr_my.resize(N);
        nbr_pxpy.resize(N); nbr_pxmy.resize(N); nbr_mxpy.resize(N); nbr_mxmy.resize(N);
        for (int y = 0; y < Ly; ++y)
            for (int x = 0; x < Lx; ++x) {
                int i = idx(x, y);
                nbr_px[i] = idx(x + 1, y); nbr_mx[i] = idx(x - 1, y);
                nbr_py[i] = idx(x, y + 1); nbr_my[i] = idx(x, y - 1);
                nbr_pxpy[i] = idx(x + 1, y + 1); nbr_pxmy[i] = idx(x + 1, y - 1);
                nbr_mxpy[i] = idx(x - 1, y + 1); nbr_mxmy[i] = idx(x - 1, y - 1);
                K[i + nbr_px[i] * N] -= t; K[i + nbr_mx[i] * N] -= t;
                K[i + nbr_py[i] * N] -= t; K[i + nbr_my[i] * N] -= t;
                K[i + nbr_pxpy[i] * N] -= tp; K[i + nbr_pxmy[i] * N] -= tp;
                K[i + nbr_mxpy[i] * N] -= tp; K[i + nbr_mxmy[i] * N] -= tp;
                K[i + i * N] -= mu;
            }
        std::vector<double> eigvecs = K, eigvals(N), work(4 * N);
        int lwork = 4 * N, info = 0;
        dsyev_("V", "U", &N, eigvecs.data(), &N, eigvals.data(), work.data(), &lwork, &info);
        expK.assign(N * N, 0.0); expK_inv.assign(N * N, 0.0);
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                double vm = 0.0, vp = 0.0;
                for (int k = 0; k < N; ++k) {
                    double u = eigvecs[i + k * N] * eigvecs[j + k * N];
                    vm += u * std::exp(-dtau * eigvals[k]);
                    vp += u * std::exp(+dtau * eigvals[k]);
                }
                expK[i + j * N] = vm; expK_inv[i + j * N] = vp;
            }
    }
};

struct CurrentOp {
    int qx_idx, qy_idx;
    std::vector<double> Ac, As;
};

// Gauge-invariant Peierls midpoint current operator j_x(q) for arbitrary (qx_idx, qy_idx)
CurrentOp build_current_op(const Lattice& lat, int qx_idx, int qy_idx) {
    int N = lat.N;
    double px = 2.0 * PI * qx_idx / lat.Lx;
    double py = 2.0 * PI * qy_idx / lat.Ly;
    CurrentOp op;
    op.qx_idx = qx_idx;
    op.qy_idx = qy_idx;
    op.Ac.assign(N * N, 0.0);
    op.As.assign(N * N, 0.0);
    for (int i = 0; i < N; ++i) {
        int xi = i % lat.Lx;
        int yi = i / lat.Lx;
        auto add_bond = [&](int j, double dx, double dy, double tv) {
            // Unwrapped midpoint coordinate (critical for PBC gauge invariance!)
            double phi = px * (xi + 0.5 * dx) + py * (yi + 0.5 * dy);
            double c = tv * std::cos(phi);
            double s = tv * std::sin(phi);
            op.Ac[j + i * N] += c; op.Ac[i + j * N] -= c;
            op.As[j + i * N] += s; op.As[i + j * N] -= s;
        };
        add_bond(lat.nbr_px[i], 1.0, 0.0, lat.t);
        if (std::abs(lat.tp) > 1e-12) {
            add_bond(lat.nbr_pxpy[i], 1.0, +1.0, lat.tp);
            add_bond(lat.nbr_pxmy[i], 1.0, -1.0, lat.tp);
        }
    }
    return op;
}

// Fast O(N^2) d-wave bond stencil: F(i, j) = sum_{a,b} f_a f_b M(i+a, j+b)
// where M is stored column-major as M[row + col * N].
void apply_dwave_stencil(const Lattice& lat, const std::vector<double>& M, std::vector<double>& F) {
    int N = lat.N;
    std::vector<double> H(N * N, 0.0);
    for (int k = 0; k < N; ++k) {
        const double* Mk = &M[k * N];
        double* Hk = &H[k * N];
        for (int i = 0; i < N; ++i) {
            Hk[i] = Mk[lat.nbr_px[i]] + Mk[lat.nbr_mx[i]] - Mk[lat.nbr_py[i]] - Mk[lat.nbr_my[i]];
        }
    }
    F.assign(N * N, 0.0);
    for (int j = 0; j < N; ++j) {
        int jpx = lat.nbr_px[j], jmx = lat.nbr_mx[j], jpy = lat.nbr_py[j], jmy = lat.nbr_my[j];
        const double* hpx = &H[jpx * N];
        const double* hmx = &H[jmx * N];
        const double* hpy = &H[jpy * N];
        const double* hmy = &H[jmy * N];
        double* Fj = &F[j * N];
        for (int i = 0; i < N; ++i) {
            Fj[i] = hpx[i] + hmx[i] - hpy[i] - hmy[i];
        }
    }
}

// Evaluate translationally-averaged d-wave bubble from Gbar_u(dr), Gbar_d(dr):
// bar_P(dr) = (1/4) * Gbar_u(dr) * sum_{a,b} f_a f_b Gbar_d(dr + b - a)
double eval_dwave_bubble_dr(const Lattice& lat, const std::vector<double>& gu_dr,
                            const std::vector<double>& gd_dr, std::vector<double>* per_dr = nullptr) {
    int Lx = lat.Lx, Ly = lat.Ly, N = lat.N;
    int ax[4] = {1, -1, 0, 0}, ay[4] = {0, 0, 1, -1};
    double fa[4] = {1.0, 1.0, -1.0, -1.0};
    if (per_dr) per_dr->assign(N, 0.0);
    double total = 0.0;
    for (int dy = 0; dy < Ly; ++dy) {
        for (int dx = 0; dx < Lx; ++dx) {
            int dr = dx + dy * Lx;
            double fd = 0.0;
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    int sx = ((dx + ax[b] - ax[a]) % Lx + Lx) % Lx;
                    int sy = ((dy + ay[b] - ay[a]) % Ly + Ly) % Ly;
                    fd += fa[a] * fa[b] * gd_dr[sx + sy * Lx];
                }
            }
            double v = 0.25 * gu_dr[dr] * fd;
            if (per_dr) (*per_dr)[dr] = v;
            total += v;
        }
    }
    return total;
}

struct UnequalTimeResult {
    std::vector<double> lam;           // Lambda_xx(q, iw=0) for each CurrentOp
    double chi_d;                      // Imaginary-time d-wave pair susceptibility (1/(4N) norm)
    std::vector<double> gu_tau_dr;     // Translationally averaged G_up(dr, tau_l), size L * N
    std::vector<double> gd_tau_dr;     // Translationally averaged G_dn(dr, tau_l), size L * N
};

// Jointly compute exact full (connected + disconnected) Lambda_xx(q) for multiple q's
// AND imaginary-time d-wave pair-field susceptibility chi_d + G_sigma(dr, tau_l) in ONE pass over l=0..L-1!
UnequalTimeResult compute_unequal_time_observables(
    const Lattice& lat, int L, double dtau, const std::vector<int>& hs,
    double alpha, int nwrap, const std::vector<CurrentOp>& ops) {
    int N = lat.N, Lx = lat.Lx, Ly = lat.Ly;
    int nops = (int)ops.size();
    UnequalTimeResult res;
    res.lam.assign(nops, 0.0);
    res.chi_d = 0.0;
    res.gu_tau_dr.assign(L * N, 0.0);
    res.gd_tau_dr.assign(L * N, 0.0);

    auto tr_AG = [&](const std::vector<double>& A, const std::vector<double>& G) {
        double s = 0.0;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i)
                s -= A[i + j * N] * G[j + i * N];
        return s;
    };

    std::vector<double> G00_u(N * N), G00_d(N * N);
    compute_green_stable(N, L, L - 1, lat.expK, hs, +1, alpha, nwrap, G00_u.data());
    compute_green_stable(N, L, L - 1, lat.expK, hs, -1, alpha, nwrap, G00_d.data());

    std::vector<double> jc0(nops, 0.0), js0(nops, 0.0);
    for (int m = 0; m < nops; ++m) {
        jc0[m] = tr_AG(ops[m].Ac, G00_u) + tr_AG(ops[m].Ac, G00_d);
        js0[m] = tr_AG(ops[m].As, G00_u) + tr_AG(ops[m].As, G00_d);
    }

    std::vector<double> tmp1(N * N), tmp2(N * N), Fdn(N * N);

    for (int l = 0; l < L; ++l) {
        std::vector<double> G00_s[2], Gll_s[2], Gl0_s[2], G0l_s[2];
        for (int sidx = 0; sidx < 2; ++sidx) {
            int spin = (sidx == 0) ? +1 : -1;
            if (l == 0) {
                G00_s[sidx] = (spin == +1) ? G00_u : G00_d;
                Gll_s[sidx] = G00_s[sidx];
                Gl0_s[sidx] = G00_s[sidx];
                G0l_s[sidx] = G00_s[sidx];
                for (int i = 0; i < N; ++i) G0l_s[sidx][i + i * N] -= 1.0;
            } else {
                std::vector<double> UL, DL, TL, UR, DR, TR;
                compute_udt_range(N, L, 0, l, lat.expK, hs, spin, alpha, nwrap, UL, DL, TL);
                compute_udt_range(N, L, l, L - l, lat.expK, hs, spin, alpha, nwrap, UR, DR, TR);
                compute_unequal_time_green_full(N, UL, DL, TL, UR, DR, TR,
                                                G00_s[sidx], Gll_s[sidx], Gl0_s[sidx], G0l_s[sidx]);
            }
        }

        // 1) Current-current correlator Lambda_xx(q) for all requested q's
        for (int m = 0; m < nops; ++m) {
            double conn_l = 0.0, jc_l = 0.0, js_l = 0.0;
            for (int sidx = 0; sidx < 2; ++sidx) {
                matmul(N, ops[m].Ac.data(), Gl0_s[sidx].data(), tmp1.data());
                matmul(N, ops[m].Ac.data(), G0l_s[sidx].data(), tmp2.data());
                for (int j = 0; j < N; ++j)
                    for (int i = 0; i < N; ++i)
                        conn_l += tmp1[i + j * N] * tmp2[j + i * N];

                matmul(N, ops[m].As.data(), Gl0_s[sidx].data(), tmp1.data());
                matmul(N, ops[m].As.data(), G0l_s[sidx].data(), tmp2.data());
                for (int j = 0; j < N; ++j)
                    for (int i = 0; i < N; ++i)
                        conn_l += tmp1[i + j * N] * tmp2[j + i * N];

                jc_l += tr_AG(ops[m].Ac, Gll_s[sidx]);
                js_l += tr_AG(ops[m].As, Gll_s[sidx]);
            }
            double disc_l = -(jc_l * jc0[m] + js_l * js0[m]);
            res.lam[m] += (conn_l + disc_l) * dtau / N;
        }

        // 2) Imaginary-time d-wave pair-field susceptibility chi_d(tau_l)
        // Note: at l=0, Gl0 = G(0+, 0) = G00, exact for <Delta_d(tau) Delta_d^dag(0)>.
        apply_dwave_stencil(lat, Gl0_s[1], Fdn);
        double ch_l = 0.0;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i)
                ch_l += Gl0_s[0][i + j * N] * Fdn[i + j * N];
        res.chi_d += (ch_l / (4.0 * N)) * dtau;

        // Accumulate translationally averaged G_sigma(dr, tau_l) for bubble \bar{chi}_d
        double* gu_out = &res.gu_tau_dr[l * N];
        double* gd_out = &res.gd_tau_dr[l * N];
        for (int i = 0; i < N; ++i) {
            int xi = i % Lx, yi = i / Lx;
            for (int j = 0; j < N; ++j) {
                int dx = (j % Lx - xi + Lx) % Lx;
                int dy = (j / Lx - yi + Ly) % Ly;
                int dr = dx + dy * Lx;
                gu_out[dr] += Gl0_s[0][i + j * N];
                gd_out[dr] += Gl0_s[1][i + j * N];
            }
        }
        for (int dr = 0; dr < N; ++dr) { gu_out[dr] /= N; gd_out[dr] /= N; }
    }
    return res;
}

// Madras-Sokal automatic windowing integrated autocorrelation time tau_int (c = 5.0)
// Convention: tau_int = 0.5 + sum_{k=1}^W rho(k), so uncorrelated data has tau_int = 0.5.
double compute_tau_int(const std::vector<double>& x, int& W_out) {
    int M = (int)x.size();
    W_out = 0;
    if (M < 8) return 0.5;
    double mean = std::accumulate(x.begin(), x.end(), 0.0) / M;
    double c0 = 0.0;
    for (double v : x) c0 += (v - mean) * (v - mean);
    c0 /= M;
    if (c0 < 1e-18) return 0.5;
    double tau = 0.5;
    int max_lag = M / 2;
    for (int k = 1; k <= max_lag; ++k) {
        double ck = 0.0;
        for (int t = 0; t < M - k; ++t) ck += (x[t] - mean) * (x[t + k] - mean);
        ck /= (M - k);
        double rho = ck / c0;
        if (k > 1 && rho < 0.0 && k >= 5.0 * tau) { W_out = k - 1; break; }
        tau += rho;
        W_out = k;
        if (k >= 5.0 * std::max(0.5, tau)) break;
    }
    return std::max(0.5, tau);
}

void jackknife_ratio_nb(const std::vector<double>& num, const std::vector<double>& den,
                        int nb_req, double& m, double& se) {
    int M = (int)num.size();
    double sn = std::accumulate(num.begin(), num.end(), 0.0);
    double sd = std::accumulate(den.begin(), den.end(), 0.0);
    m = sn / sd;
    int nb = std::min(nb_req, M);
    if (nb < 2) { se = 0.0; return; }
    int bs = M / nb;
    int used = nb * bs;
    double sn_u = 0.0, sd_u = 0.0;
    for (int k = 0; k < used; ++k) { sn_u += num[k]; sd_u += den[k]; }
    std::vector<double> jk(nb);
    for (int b = 0; b < nb; ++b) {
        double bn = 0.0, bd = 0.0;
        for (int k = b * bs; k < (b + 1) * bs; ++k) { bn += num[k]; bd += den[k]; }
        jk[b] = (sn_u - bn) / (sd_u - bd);
    }
    double jm = std::accumulate(jk.begin(), jk.end(), 0.0) / nb;
    double var = 0.0;
    for (double v : jk) var += (v - jm) * (v - jm);
    se = std::sqrt((nb - 1.0) / nb * var);
}

std::string run_unbiased_dqmc(int Lx, int Ly, double tp, double U, double target_n,
                              double beta, double dtau_req, int nwarm, int nmeas,
                              int eq_stride, int ut_stride, int seed,
                              bool fixed_mu, double mu_in) {
    int L = std::max(8, static_cast<int>(std::round(beta / dtau_req)));
    double dtau = beta / L;
    double alpha = (U > 1e-12) ? std::acosh(std::exp(0.5 * dtau * U)) : 0.0;
    int nwrap = 4;
    double delta = 1.0 - target_n;
    double mu = fixed_mu ? mu_in : (0.5 * U - 2.2 * delta * (1.0 + 0.08 * U) + 1.8 * tp);

    Lattice lat;
    lat.build(Lx, Ly, 1.0, tp, mu - 0.5 * U, dtau);
    int N = lat.N;

    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> bit_dist(0, 1);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::vector<int> hs(L * N, 1);
    for (int i = 0; i < L * N; ++i) hs[i] = bit_dist(rng) ? 1 : -1;

    std::vector<double> Gup(N * N), Gdn(N * N), tmp(N * N), tmp2(N * N), row_buf(N), col_buf(N);
    double cur_sign = 1.0;

    auto recompute_G = [&](int l_cur) {
        compute_green_stable(N, L, l_cur, lat.expK, hs, +1, alpha, nwrap, Gup.data());
        compute_green_stable(N, L, l_cur, lat.expK, hs, -1, alpha, nwrap, Gdn.data());
    };
    auto wrap_next = [&](int l_cur) {
        int l_next = (l_cur + 1) % L;
        matmul(N, lat.expK.data(), Gup.data(), tmp.data());
        matmul(N, tmp.data(), lat.expK_inv.data(), tmp2.data());
        for (int j = 0; j < N; ++j) {
            double vj = std::exp(-alpha * hs[l_next * N + j]);
            for (int i = 0; i < N; ++i) Gup[i + j * N] = std::exp(+alpha * hs[l_next * N + i]) * tmp2[i + j * N] * vj;
        }
        matmul(N, lat.expK.data(), Gdn.data(), tmp.data());
        matmul(N, tmp.data(), lat.expK_inv.data(), tmp2.data());
        for (int j = 0; j < N; ++j) {
            double vj = std::exp(+alpha * hs[l_next * N + j]);
            for (int i = 0; i < N; ++i) Gdn[i + j * N] = std::exp(-alpha * hs[l_next * N + i]) * tmp2[i + j * N] * vj;
        }
    };
    auto flip = [&](int l, int i) {
        if (alpha < 1e-12) return;
        int s_old = hs[l * N + i];
        double du = std::exp(-2.0 * alpha * s_old) - 1.0;
        double dd = std::exp(+2.0 * alpha * s_old) - 1.0;
        double ru = 1.0 + (1.0 - Gup[i + i * N]) * du;
        double rd = 1.0 + (1.0 - Gdn[i + i * N]) * dd;
        double r = ru * rd;
        if (uni(rng) < std::min(1.0, std::abs(r))) {
            hs[l * N + i] = -s_old;
            if (r < 0.0) cur_sign = -cur_sign;
            double cu = du / ru, cd = dd / rd;
            for (int k = 0; k < N; ++k) { row_buf[k] = Gup[i + k * N] - (i == k ? 1.0 : 0.0); col_buf[k] = Gup[k + i * N]; }
            for (int j = 0; j < N; ++j) { double rj = row_buf[j] * cu; for (int k = 0; k < N; ++k) Gup[k + j * N] += col_buf[k] * rj; }
            for (int k = 0; k < N; ++k) { row_buf[k] = Gdn[i + k * N] - (i == k ? 1.0 : 0.0); col_buf[k] = Gdn[k + i * N]; }
            for (int j = 0; j < N; ++j) { double rj = row_buf[j] * cd; for (int k = 0; k < N; ++k) Gdn[k + j * N] += col_buf[k] * rj; }
        }
    };

    // Tight mu tuning (|dn| < 0.002) when mu is not fixed
    if (!fixed_mu) {
        if (alpha < 1e-12) {
            // Exact bisection for U = 0
            double lo = -6.0, hi = 6.0;
            for (int it = 0; it < 40; ++it) {
                mu = 0.5 * (lo + hi);
                lat.build(Lx, Ly, 1.0, tp, mu, dtau);
                recompute_G(0);
                double ns = 0.0;
                for (int i = 0; i < N; ++i) ns += (1.0 - Gup[i + i * N]) + (1.0 - Gdn[i + i * N]);
                double n_est = ns / N;
                if (n_est < target_n) lo = mu; else hi = mu;
            }
            lat.build(Lx, Ly, 1.0, tp, mu, dtau);
        } else {
            for (int it = 0; it < 12; ++it) {
                recompute_G(0); cur_sign = 1.0;
                double sw = 0.0, sn = 0.0;
                for (int swp = 0; swp < 20; ++swp) {
                    for (int l = 0; l < L; ++l) {
                        if (l % nwrap == 0) recompute_G(l);
                        for (int i = 0; i < N; ++i) flip(l, i);
                        wrap_next(l);
                    }
                    if (swp >= 8) {
                        double ns = 0.0;
                        for (int i = 0; i < N; ++i) ns += (1.0 - Gup[i + i * N]) + (1.0 - Gdn[i + i * N]);
                        sw += cur_sign; sn += cur_sign * (ns / N);
                    }
                }
                double n_est = (std::abs(sw) > 1e-9) ? (sn / sw) : target_n;
                if (std::abs(target_n - n_est) < 0.002) break;
                double step = std::max(-0.4, std::min(0.4, 2.2 * (target_n - n_est)));
                mu += step;
                lat.build(Lx, Ly, 1.0, tp, mu - 0.5 * U, dtau);
            }
        }
    }

    // Build gauge-invariant midpoint current operators:
    // op 0: transverse qy1 = (0, 2pi/Ly)
    // op 1: transverse qy2 = (0, 4pi/Ly) (if Ly >= 4)
    // op 2: longitudinal qx1 = (2pi/Lx, 0) for exact Ward-identity check!
    std::vector<CurrentOp> current_ops;
    current_ops.push_back(build_current_op(lat, 0, 1));
    if (Ly >= 4) current_ops.push_back(build_current_op(lat, 0, 2));
    else current_ops.push_back(build_current_op(lat, 0, 1));
    current_ops.push_back(build_current_op(lat, 1, 0));

    // Precompute minimum-image distance masks for |r| >= 2 and |r| >= 3
    std::vector<int> mask_r2(N, 0), mask_r3(N, 0);
    for (int dy = 0; dy < Ly; ++dy) {
        for (int dx = 0; dx < Lx; ++dx) {
            int mdx = std::min(dx, Lx - dx);
            int mdy = std::min(dy, Ly - dy);
            double r2 = double(mdx * mdx + mdy * mdy);
            if (r2 >= 4.0 - 1e-9) mask_r2[dx + dy * Lx] = 1;
            if (r2 >= 9.0 - 1e-9) mask_r3[dx + dy * Lx] = 1;
        }
    }

    // Target wavevector indices
    int qx_pi = Lx / 2, qy_pi = Ly / 2;
    int qx_ic = Lx / 2 - 1;                // (pi - 2pi/Lx, pi) -> (3pi/4, pi) for Lx=8
    int qy_ic = Ly / 2 - 1;                // (pi, pi - 2pi/Ly)
    int qx_cdw = std::max(1, Lx / 4);      // (pi/2, 0) for Lx=8
    int qy_cdw = (Ly % 4 == 0) ? (Ly / 4) : -1;

    recompute_G(0); cur_sign = 1.0;

    // Equal-time measurement time series
    std::vector<double> w_v, n_v, kx_v, spipi_v, sicx_v, sicy_v, ds_icx_v, ds_icy_v;
    std::vector<double> sc_pipi_v, sc_cdwx_v, sc_cdwy_v;
    std::vector<double> pd_v, pd_r2_v, pd_r3_v;
    std::vector<double> Ss_acc(N, 0.0), Sc_acc(N, 0.0);
    double w_acc = 0.0;

    // Equal-time block accumulators for exact leave-one-block-out bubble \bar{P}_d
    const int NB_EQ = 16;
    std::vector<double> eq_blk_w(NB_EQ, 0.0);
    std::vector<std::vector<double>> eq_blk_cu(NB_EQ, std::vector<double>(N, 0.0));
    std::vector<std::vector<double>> eq_blk_cd(NB_EQ, std::vector<double>(N, 0.0));
    std::vector<double> eq_blk_pd(NB_EQ, 0.0), eq_blk_pdr2(NB_EQ, 0.0), eq_blk_pdr3(NB_EQ, 0.0);

    // Unequal-time measurement time series
    std::vector<double> ut_w_v, ut_kx_v, ut_lam_qy1_v, ut_lam_qy2_v, ut_lam_qx1_v;
    std::vector<double> ut_R_qy1_v, ut_R_qy2_v, ut_ward_v, ut_chid_v;
    const int NB_UT = 16;
    std::vector<double> ut_blk_w(NB_UT, 0.0), ut_blk_chid(NB_UT, 0.0);
    std::vector<std::vector<double>> ut_blk_gu(NB_UT, std::vector<double>(L * N, 0.0));
    std::vector<std::vector<double>> ut_blk_gd(NB_UT, std::vector<double>(L * N, 0.0));

    int n_eq_expected = (nmeas + eq_stride - 1) / eq_stride;
    int n_ut_expected = (ut_stride > 0) ? ((nmeas + ut_stride - 1) / ut_stride) : 0;
    int eq_idx = 0, ut_idx = 0;

    std::vector<double> Cup_mat(N * N), Cdn_mat(N * N), Fdn_eq(N * N);

    for (int swp = 0; swp < nwarm + nmeas; ++swp) {
        if (alpha >= 1e-12) {
            for (int l = 0; l < L; ++l) {
                if (l % nwrap == 0) recompute_G(l);
                for (int i = 0; i < N; ++i) flip(l, i);
                wrap_next(l);
            }
        }
        if (swp < nwarm) continue;
        int mstep = swp - nwarm;

        bool do_eq = (mstep % eq_stride == 0);
        bool do_ut = (ut_stride > 0 && (mstep % ut_stride == 0));
        if (!do_eq && !do_ut) continue;

        // Equal-time observables
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                Cup_mat[i + j * N] = (i == j ? 1.0 : 0.0) - Gup[j + i * N];
                Cdn_mat[i + j * N] = (i == j ? 1.0 : 0.0) - Gdn[j + i * N];
            }
        auto Cup = [&](int i, int j) { return Cup_mat[i + j * N]; };
        auto Cdn = [&](int i, int j) { return Cdn_mat[i + j * N]; };

        double dens = 0.0, mKx = 0.0;
        for (int i = 0; i < N; ++i) {
            dens += Cup(i, i) + Cdn(i, i);
            mKx += 1.0 * (Cup(i, lat.nbr_px[i]) + Cup(lat.nbr_px[i], i) + Cdn(i, lat.nbr_px[i]) + Cdn(lat.nbr_px[i], i))
                 + tp * (Cup(i, lat.nbr_pxpy[i]) + Cup(lat.nbr_pxpy[i], i) + Cdn(i, lat.nbr_pxpy[i]) + Cdn(lat.nbr_pxpy[i], i))
                 + tp * (Cup(i, lat.nbr_pxmy[i]) + Cup(lat.nbr_pxmy[i], i) + Cdn(i, lat.nbr_pxmy[i]) + Cdn(lat.nbr_pxmy[i], i));
        }
        dens /= N; mKx /= N;

        if (do_eq) {
            std::vector<double> cs_r(N, 0.0), cc_r(N, 0.0);
            std::vector<double> cu_dr(N, 0.0), cd_dr(N, 0.0);
            for (int i = 0; i < N; ++i) {
                int xi = i % Lx, yi = i / Lx;
                double nu_i = Cup(i, i), nd_i = Cdn(i, i);
                double mz_i = nu_i - nd_i, nt_i = nu_i + nd_i;
                for (int j = 0; j < N; ++j) {
                    int dx = (j % Lx - xi + Lx) % Lx;
                    int dy = (j / Lx - yi + Ly) % Ly;
                    int dr = dx + dy * Lx;
                    double nu_j = Cup(j, j), nd_j = Cdn(j, j);
                    double gup_ij = Gup[i + j * N], gup_ji = Gup[j + i * N];
                    double gdn_ij = Gdn[i + j * N], gdn_ji = Gdn[j + i * N];
                    double d_ij = (i == j) ? 1.0 : 0.0;
                    double conn_u = gup_ij * (d_ij - gup_ji);
                    double conn_d = gdn_ij * (d_ij - gdn_ji);
                    double mz_j = nu_j - nd_j, nt_j = nu_j + nd_j;
                    cs_r[dr] += (mz_i * mz_j + conn_u + conn_d);
                    cc_r[dr] += ((nt_i - dens) * (nt_j - dens) + conn_u + conn_d);
                    cu_dr[dr] += Cup_mat[i + j * N];
                    cd_dr[dr] += Cdn_mat[i + j * N];
                }
            }
            for (int dr = 0; dr < N; ++dr) {
                cs_r[dr] /= N; cc_r[dr] /= N;
                cu_dr[dr] /= N; cd_dr[dr] /= N;
            }

            double s_pipi = 0.0, s_icx = 0.0, s_icy = 0.0;
            double sc_pipi = 0.0, sc_cdwx = 0.0, sc_cdwy = 0.0;
            for (int qy = 0; qy < Ly; ++qy) {
                for (int qx = 0; qx < Lx; ++qx) {
                    double kx = 2.0 * PI * qx / Lx, ky = 2.0 * PI * qy / Ly;
                    double ss = 0.0, sc = 0.0;
                    for (int dy = 0; dy < Ly; ++dy)
                        for (int dx = 0; dx < Lx; ++dx) {
                            double c = std::cos(kx * dx + ky * dy);
                            ss += cs_r[dx + dy * Lx] * c;
                            sc += cc_r[dx + dy * Lx] * c;
                        }
                    int qi = qx + qy * Lx;
                    Ss_acc[qi] += cur_sign * ss;
                    Sc_acc[qi] += cur_sign * sc;
                    if (qx == qx_pi && qy == qy_pi) { s_pipi = ss; sc_pipi = sc; }
                    if (qx == qx_ic && qy == qy_pi) s_icx = ss;
                    if (qx == qx_pi && qy == qy_ic) s_icy = ss;
                    if (qx == qx_cdw && qy == 0) sc_cdwx = sc;
                    if (qy_cdw >= 0 && qx == 0 && qy == qy_cdw) sc_cdwy = sc;
                }
            }

            // Fast O(N^2) equal-time d-wave pairing P_d(dr)
            apply_dwave_stencil(lat, Cdn_mat, Fdn_eq);
            std::vector<double> pd_dr(N, 0.0);
            for (int i = 0; i < N; ++i) {
                int xi = i % Lx, yi = i / Lx;
                for (int j = 0; j < N; ++j) {
                    int dx = (j % Lx - xi + Lx) % Lx;
                    int dy = (j / Lx - yi + Ly) % Ly;
                    pd_dr[dx + dy * Lx] += Cup_mat[i + j * N] * Fdn_eq[i + j * N];
                }
            }
            double pd_val = 0.0, pd_r2 = 0.0, pd_r3 = 0.0;
            for (int dr = 0; dr < N; ++dr) {
                double v = pd_dr[dr] / (4.0 * N);
                pd_val += v;
                if (mask_r2[dr]) pd_r2 += v;
                if (mask_r3[dr]) pd_r3 += v;
            }

            w_acc += cur_sign;
            w_v.push_back(cur_sign);
            n_v.push_back(cur_sign * dens);
            kx_v.push_back(cur_sign * mKx);
            spipi_v.push_back(cur_sign * s_pipi);
            sicx_v.push_back(cur_sign * s_icx);
            sicy_v.push_back(cur_sign * s_icy);
            ds_icx_v.push_back(cur_sign * (s_icx - s_pipi));
            ds_icy_v.push_back(cur_sign * (s_icy - s_pipi));
            sc_pipi_v.push_back(cur_sign * sc_pipi);
            sc_cdwx_v.push_back(cur_sign * sc_cdwx);
            sc_cdwy_v.push_back(cur_sign * sc_cdwy);
            pd_v.push_back(cur_sign * pd_val);
            pd_r2_v.push_back(cur_sign * pd_r2);
            pd_r3_v.push_back(cur_sign * pd_r3);

            int b = std::min(NB_EQ - 1, (eq_idx * NB_EQ) / std::max(1, n_eq_expected));
            eq_blk_w[b] += cur_sign;
            eq_blk_pd[b] += cur_sign * pd_val;
            eq_blk_pdr2[b] += cur_sign * pd_r2;
            eq_blk_pdr3[b] += cur_sign * pd_r3;
            for (int dr = 0; dr < N; ++dr) {
                eq_blk_cu[b][dr] += cur_sign * cu_dr[dr];
                eq_blk_cd[b][dr] += cur_sign * cd_dr[dr];
            }
            eq_idx++;
        }

        if (do_ut) {
            UnequalTimeResult ut = compute_unequal_time_observables(
                lat, L, dtau, hs, alpha, nwrap, current_ops);
            ut_w_v.push_back(cur_sign);
            ut_kx_v.push_back(cur_sign * mKx);
            ut_lam_qy1_v.push_back(cur_sign * ut.lam[0]);
            ut_lam_qy2_v.push_back(cur_sign * ut.lam[1]);
            ut_lam_qx1_v.push_back(cur_sign * ut.lam[2]);
            ut_R_qy1_v.push_back(cur_sign * 0.25 * (mKx - ut.lam[0]));
            ut_R_qy2_v.push_back(cur_sign * 0.25 * (mKx - ut.lam[1]));
            ut_ward_v.push_back(cur_sign * (mKx - ut.lam[2]));
            ut_chid_v.push_back(cur_sign * ut.chi_d);

            int b = std::min(NB_UT - 1, (ut_idx * NB_UT) / std::max(1, n_ut_expected));
            ut_blk_w[b] += cur_sign;
            ut_blk_chid[b] += cur_sign * ut.chi_d;
            for (int k = 0; k < L * N; ++k) {
                ut_blk_gu[b][k] += cur_sign * ut.gu_tau_dr[k];
                ut_blk_gd[b][k] += cur_sign * ut.gd_tau_dr[k];
            }
            ut_idx++;
        }
    }

    int M_eq = (int)w_v.size();
    int M_ut = (int)ut_w_v.size();
    double sgn = std::accumulate(w_v.begin(), w_v.end(), 0.0) / std::max(1, M_eq);

    // Jackknife stats on equal-time observables (16 blocks)
    double nm, ne, kxm, kxe, spm, spe, sicxm, sicxe, sicym, sicye;
    double dsxm, dsxe, dsym, dsye, scpm, scpe, sccxm, sccxe, sccym, sccye;
    double pdm, pde, pdr2m, pdr2e, pdr3m, pdr3e;
    jackknife_ratio_nb(n_v, w_v, NB_EQ, nm, ne);
    jackknife_ratio_nb(kx_v, w_v, NB_EQ, kxm, kxe);
    jackknife_ratio_nb(spipi_v, w_v, NB_EQ, spm, spe);
    jackknife_ratio_nb(sicx_v, w_v, NB_EQ, sicxm, sicxe);
    jackknife_ratio_nb(sicy_v, w_v, NB_EQ, sicym, sicye);
    jackknife_ratio_nb(ds_icx_v, w_v, NB_EQ, dsxm, dsxe);
    jackknife_ratio_nb(ds_icy_v, w_v, NB_EQ, dsym, dsye);
    jackknife_ratio_nb(sc_pipi_v, w_v, NB_EQ, scpm, scpe);
    jackknife_ratio_nb(sc_cdwx_v, w_v, NB_EQ, sccxm, sccxe);
    jackknife_ratio_nb(sc_cdwy_v, w_v, NB_EQ, sccym, sccye);
    jackknife_ratio_nb(pd_v, w_v, NB_EQ, pdm, pde);
    jackknife_ratio_nb(pd_r2_v, w_v, NB_EQ, pdr2m, pdr2e);
    jackknife_ratio_nb(pd_r3_v, w_v, NB_EQ, pdr3m, pdr3e);

    // Madras-Sokal autocorrelation time tau_int on linearized ratio variable z_t = (y_t - R * s_t) / <s>
    auto linearized_tau = [&](const std::vector<double>& y, double R, int& W_out) {
        std::vector<double> z(M_eq);
        for (int t = 0; t < M_eq; ++t) z[t] = (y[t] - R * w_v[t]) / sgn;
        return compute_tau_int(z, W_out);
    };
    int W_dsx = 0, W_sp = 0, W_n = 0;
    double tau_dsx = linearized_tau(ds_icx_v, dsxm, W_dsx);
    double tau_sp = linearized_tau(spipi_v, spm, W_sp);
    double tau_n = linearized_tau(n_v, nm, W_n);

    // Blocking curve for ds_icx across block sizes B in {1, 2, 4, 8, 16, 32, 64}
    std::vector<std::pair<int, double>> block_curve;
    for (int B : {1, 2, 4, 8, 16, 32, 64}) {
        int nb = M_eq / B;
        if (nb >= 8) {
            double tm, tse;
            jackknife_ratio_nb(ds_icx_v, w_v, nb, tm, tse);
            block_curve.push_back({B, tse});
        }
    }

    // Leave-one-block-out jackknife for equal-time bubble \bar{P}_d and vertex P_d^{vertex}
    int nb_eq_active = 0;
    for (int b = 0; b < NB_EQ; ++b) if (std::abs(eq_blk_w[b]) > 1e-12) nb_eq_active++;
    double tot_eq_w = 0.0, tot_pd = 0.0, tot_pdr2 = 0.0, tot_pdr3 = 0.0;
    std::vector<double> tot_cu(N, 0.0), tot_cd(N, 0.0);
    for (int b = 0; b < NB_EQ; ++b) {
        tot_eq_w += eq_blk_w[b];
        tot_pd += eq_blk_pd[b];
        tot_pdr2 += eq_blk_pdr2[b];
        tot_pdr3 += eq_blk_pdr3[b];
        for (int dr = 0; dr < N; ++dr) {
            tot_cu[dr] += eq_blk_cu[b][dr];
            tot_cd[dr] += eq_blk_cd[b][dr];
        }
    }
    auto eval_eq_vertex = [&](double w_sum, double pd_s, double pdr2_s, double pdr3_s,
                              const std::vector<double>& cu_s, const std::vector<double>& cd_s,
                              double& pbar, double& pvert, double& pvert_r2, double& pvert_r3) {
        std::vector<double> gu(N), gd(N), bar_dr;
        for (int dr = 0; dr < N; ++dr) { gu[dr] = cu_s[dr] / w_sum; gd[dr] = cd_s[dr] / w_sum; }
        pbar = eval_dwave_bubble_dr(lat, gu, gd, &bar_dr);
        double bar_r2 = 0.0, bar_r3 = 0.0;
        for (int dr = 0; dr < N; ++dr) {
            if (mask_r2[dr]) bar_r2 += bar_dr[dr];
            if (mask_r3[dr]) bar_r3 += bar_dr[dr];
        }
        pvert = (pd_s / w_sum) - pbar;
        pvert_r2 = (pdr2_s / w_sum) - bar_r2;
        pvert_r3 = (pdr3_s / w_sum) - bar_r3;
    };
    double pd_bar = 0.0, pd_vert = 0.0, pd_vert_r2 = 0.0, pd_vert_r3 = 0.0;
    eval_eq_vertex(tot_eq_w, tot_pd, tot_pdr2, tot_pdr3, tot_cu, tot_cd,
                   pd_bar, pd_vert, pd_vert_r2, pd_vert_r3);
    double pd_vert_err = 0.0, pd_vert_r2_err = 0.0, pd_vert_r3_err = 0.0;
    if (nb_eq_active >= 2) {
        std::vector<double> jv, jv2, jv3;
        for (int b = 0; b < NB_EQ; ++b) {
            if (std::abs(eq_blk_w[b]) <= 1e-12) continue;
            std::vector<double> cu_m(N), cd_m(N);
            for (int dr = 0; dr < N; ++dr) {
                cu_m[dr] = tot_cu[dr] - eq_blk_cu[b][dr];
                cd_m[dr] = tot_cd[dr] - eq_blk_cd[b][dr];
            }
            double pb, pv, pv2, pv3;
            eval_eq_vertex(tot_eq_w - eq_blk_w[b], tot_pd - eq_blk_pd[b],
                           tot_pdr2 - eq_blk_pdr2[b], tot_pdr3 - eq_blk_pdr3[b],
                           cu_m, cd_m, pb, pv, pv2, pv3);
            jv.push_back(pv); jv2.push_back(pv2); jv3.push_back(pv3);
        }
        auto jk_se = [](const std::vector<double>& v) {
            int n = (int)v.size();
            double m = std::accumulate(v.begin(), v.end(), 0.0) / n;
            double s = 0.0; for (double x : v) s += (x - m) * (x - m);
            return std::sqrt((n - 1.0) / n * s);
        };
        pd_vert_err = jk_se(jv);
        pd_vert_r2_err = jk_se(jv2);
        pd_vert_r3_err = jk_se(jv3);
    }

    // Unequal-time jackknife stats (Lambda_xx, R(qy), Ward residual, chi_d, bar_chi_d, Delta_chi_d, Gamma_d)
    double lam1m = 0, lam1e = 0, lam2m = 0, lam2e = 0, lamxm = 0, lamxe = 0;
    double R1m = 0, R1e = 0, R2m = 0, R2e = 0, wardm = 0, warde = 0;
    double chidm = 0, chide = 0, chid_bar = 0, dchid = 0, dchid_err = 0, gamma_d = 0, gamma_d_err = 0;
    if (M_ut > 0) {
        jackknife_ratio_nb(ut_lam_qy1_v, ut_w_v, NB_UT, lam1m, lam1e);
        jackknife_ratio_nb(ut_lam_qy2_v, ut_w_v, NB_UT, lam2m, lam2e);
        jackknife_ratio_nb(ut_lam_qx1_v, ut_w_v, NB_UT, lamxm, lamxe);
        jackknife_ratio_nb(ut_R_qy1_v, ut_w_v, NB_UT, R1m, R1e);
        jackknife_ratio_nb(ut_R_qy2_v, ut_w_v, NB_UT, R2m, R2e);
        jackknife_ratio_nb(ut_ward_v, ut_w_v, NB_UT, wardm, warde);
        jackknife_ratio_nb(ut_chid_v, ut_w_v, NB_UT, chidm, chide);

        int nb_ut_active = 0;
        double tot_ut_w = 0.0, tot_chid = 0.0;
        std::vector<double> tot_gu(L * N, 0.0), tot_gd(L * N, 0.0);
        for (int b = 0; b < NB_UT; ++b) {
            if (std::abs(ut_blk_w[b]) > 1e-12) nb_ut_active++;
            tot_ut_w += ut_blk_w[b];
            tot_chid += ut_blk_chid[b];
            for (int k = 0; k < L * N; ++k) {
                tot_gu[k] += ut_blk_gu[b][k];
                tot_gd[k] += ut_blk_gd[b][k];
            }
        }
        auto eval_ut_vertex = [&](double w_sum, double ch_s,
                                  const std::vector<double>& gu_s, const std::vector<double>& gd_s,
                                  double& cbar, double& dc, double& gd_val) {
            cbar = 0.0;
            std::vector<double> gu_l(N), gd_l(N);
            for (int l = 0; l < L; ++l) {
                for (int dr = 0; dr < N; ++dr) {
                    gu_l[dr] = gu_s[l * N + dr] / w_sum;
                    gd_l[dr] = gd_s[l * N + dr] / w_sum;
                }
                cbar += eval_dwave_bubble_dr(lat, gu_l, gd_l) * dtau;
            }
            double ch = ch_s / w_sum;
            dc = ch - cbar;
            gd_val = (std::abs(cbar) > 1e-12 && std::abs(ch) > 1e-12) ? (1.0 / cbar - 1.0 / ch) : 0.0;
        };
        eval_ut_vertex(tot_ut_w, tot_chid, tot_gu, tot_gd, chid_bar, dchid, gamma_d);
        if (nb_ut_active >= 2) {
            std::vector<double> jdc, jgd;
            for (int b = 0; b < NB_UT; ++b) {
                if (std::abs(ut_blk_w[b]) <= 1e-12) continue;
                std::vector<double> gu_m(L * N), gd_m(L * N);
                for (int k = 0; k < L * N; ++k) {
                    gu_m[k] = tot_gu[k] - ut_blk_gu[b][k];
                    gd_m[k] = tot_gd[k] - ut_blk_gd[b][k];
                }
                double cb, dc, gv;
                eval_ut_vertex(tot_ut_w - ut_blk_w[b], tot_chid - ut_blk_chid[b], gu_m, gd_m, cb, dc, gv);
                jdc.push_back(dc); jgd.push_back(gv);
            }
            auto jk_se = [](const std::vector<double>& v) {
                int n = (int)v.size();
                double m = std::accumulate(v.begin(), v.end(), 0.0) / n;
                double s = 0.0; for (double x : v) s += (x - m) * (x - m);
                return std::sqrt((n - 1.0) / n * s);
            };
            dchid_err = jk_se(jdc);
            gamma_d_err = jk_se(jgd);
        }
    }

    double Ss_peak = -1e9, Sc_peak = -1e9;
    int qsx = 0, qsy = 0, qcx = 0, qcy = 0;
    for (int qy = 0; qy < Ly; ++qy) {
        for (int qx = 0; qx < Lx; ++qx) {
            double sv = Ss_acc[qx + qy * Lx] / w_acc;
            double cv = Sc_acc[qx + qy * Lx] / w_acc;
            if (sv > Ss_peak) { Ss_peak = sv; qsx = qx; qsy = qy; }
            if ((qx != 0 || qy != 0) && cv > Sc_peak) { Sc_peak = cv; qcx = qx; qcy = qy; }
        }
    }
    double dx_pi = std::abs((double)qsx / Lx - 0.5);
    double dy_pi = std::abs((double)qsy / Ly - 0.5);
    double delta_s = std::max(dx_pi, dy_pi);

    std::ostringstream js;
    js << std::fixed << std::setprecision(6);
    js << "{\n"
       << "  \"Lx\": " << Lx << ", \"Ly\": " << Ly << ", \"L_tau\": " << L << ",\n"
       << "  \"U\": " << U << ", \"tp\": " << tp << ", \"mu\": " << mu << ",\n"
       << "  \"target_n\": " << target_n << ", \"beta\": " << beta << ", \"dtau\": " << dtau << ",\n"
       << "  \"seed\": " << seed << ", \"nwarm\": " << nwarm << ", \"nmeas\": " << nmeas
       << ", \"eq_samples\": " << M_eq << ", \"ut_samples\": " << M_ut << ",\n"
       << "  \"sign\": " << sgn << ",\n"
       << "  \"n\": " << nm << ", \"n_err\": " << ne << ",\n"
       << "  \"mKx\": " << kxm << ", \"mKx_err\": " << kxe << ",\n"
       << "  \"Lam_qy1\": " << lam1m << ", \"Lam_qy1_err\": " << lam1e << ",\n"
       << "  \"Lam_qy2\": " << lam2m << ", \"Lam_qy2_err\": " << lam2e << ",\n"
       << "  \"Lam_qx1\": " << lamxm << ", \"Lam_qx1_err\": " << lamxe << ",\n"
       << "  \"R_qy1\": " << R1m << ", \"R_qy1_err\": " << R1e << ",\n"
       << "  \"R_qy2\": " << R2m << ", \"R_qy2_err\": " << R2e << ",\n"
       << "  \"ward_res\": " << wardm << ", \"ward_res_err\": " << warde << ",\n"
       << "  \"S_pipi\": " << spm << ", \"S_pipi_err\": " << spe << ",\n"
       << "  \"S_icx\": " << sicxm << ", \"S_icx_err\": " << sicxe << ",\n"
       << "  \"S_icy\": " << sicym << ", \"S_icy_err\": " << sicye << ",\n"
       << "  \"dS_icx\": " << dsxm << ", \"dS_icx_err\": " << dsxe << ",\n"
       << "  \"dS_icy\": " << dsym << ", \"dS_icy_err\": " << dsye << ",\n"
       << "  \"tau_int_dS_icx\": " << tau_dsx << ", \"W_dS_icx\": " << W_dsx
       << ", \"tau_int_S_pipi\": " << tau_sp << ", \"tau_int_n\": " << tau_n << ",\n"
       << "  \"block_curve_dS_icx\": [";
    for (size_t i = 0; i < block_curve.size(); ++i) {
        if (i) js << ", ";
        js << "[" << block_curve[i].first << ", " << block_curve[i].second << "]";
    }
    js << "],\n"
       << "  \"S_peak\": " << Ss_peak << ", \"qs_x\": " << qsx << ", \"qs_y\": " << qsy << ", \"delta_s\": " << delta_s << ",\n"
       << "  \"Sc_pipi\": " << scpm << ", \"Sc_pipi_err\": " << scpe << ",\n"
       << "  \"Sc_cdwx\": " << sccxm << ", \"Sc_cdwx_err\": " << sccxe << ",\n"
       << "  \"Sc_cdwy\": " << sccym << ", \"Sc_cdwy_err\": " << sccye << ",\n"
       << "  \"Sc_peak\": " << Sc_peak << ", \"qc_x\": " << qcx << ", \"qc_y\": " << qcy << ",\n"
       << "  \"Pd\": " << pdm << ", \"Pd_err\": " << pde << ",\n"
       << "  \"Pd_bar\": " << pd_bar << ", \"Pd_vertex\": " << pd_vert << ", \"Pd_vertex_err\": " << pd_vert_err << ",\n"
       << "  \"Pd_r2\": " << pdr2m << ", \"Pd_r2_err\": " << pdr2e << ",\n"
       << "  \"Pd_r3\": " << pdr3m << ", \"Pd_r3_err\": " << pdr3e << ",\n"
       << "  \"Pd_vertex_r2\": " << pd_vert_r2 << ", \"Pd_vertex_r2_err\": " << pd_vert_r2_err << ",\n"
       << "  \"Pd_vertex_r3\": " << pd_vert_r3 << ", \"Pd_vertex_r3_err\": " << pd_vert_r3_err << ",\n"
       << "  \"chi_d\": " << chidm << ", \"chi_d_err\": " << chide << ",\n"
       << "  \"chi_d_bar\": " << chid_bar << ", \"dchi_d\": " << dchid << ", \"dchi_d_err\": " << dchid_err << ",\n"
       << "  \"Gamma_d\": " << gamma_d << ", \"Gamma_d_err\": " << gamma_d_err << "\n"
       << "}\n";

    std::cout << std::fixed << std::setprecision(4)
              << Lx << "x" << Ly << " U=" << U << " tp=" << tp << " b=" << beta << " dt=" << dtau
              << " | <s>=" << sgn << " n=" << nm << "±" << ne
              << " | dS=" << std::showpos << dsxm << std::noshowpos << "±" << dsxe << " (tau=" << tau_dsx << ")"
              << " | R1=" << std::showpos << R1m << std::noshowpos << "±" << R1e
              << " W=" << std::showpos << wardm << std::noshowpos
              << " | Pv=" << std::showpos << pd_vert << std::noshowpos << "±" << pd_vert_err
              << " dChi=" << std::showpos << dchid << std::noshowpos << "±" << dchid_err << "\n";
    return js.str();
}

int main(int argc, char** argv) {
    int Lx = 8, Ly = 6, nwarm = 200, nmeas = 800, eq_stride = 2, ut_stride = 8, seed = 2026;
    double U = 4.0, tp = -0.20, target_n = 0.875, beta = 3.0, dtau = 0.08, mu_in = 0.0;
    bool fixed_mu = false;
    std::string out_path = "";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() { return std::string(argv[++i]); };
        if (a == "--Lx") Lx = std::stoi(next());
        else if (a == "--Ly") Ly = std::stoi(next());
        else if (a == "--U") U = std::stod(next());
        else if (a == "--tp") tp = std::stod(next());
        else if (a == "--n") target_n = std::stod(next());
        else if (a == "--beta") beta = std::stod(next());
        else if (a == "--dtau") dtau = std::stod(next());
        else if (a == "--warm") nwarm = std::stoi(next());
        else if (a == "--meas") nmeas = std::stoi(next());
        else if (a == "--eq_stride") eq_stride = std::stoi(next());
        else if (a == "--ut_stride") ut_stride = std::stoi(next());
        else if (a == "--seed") seed = std::stoi(next());
        else if (a == "--mu") { mu_in = std::stod(next()); fixed_mu = true; }
        else if (a == "--out") out_path = next();
    }
    std::string js = run_unbiased_dqmc(Lx, Ly, tp, U, target_n, beta, dtau, nwarm, nmeas,
                                       eq_stride, ut_stride, seed, fixed_mu, mu_in);
    if (!out_path.empty()) {
        FILE* fp = std::fopen(out_path.c_str(), "w");
        if (fp) { std::fwrite(js.data(), 1, js.size(), fp); std::fclose(fp); }
    }
    return 0;
}
