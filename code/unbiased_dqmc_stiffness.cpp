#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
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

// EXACT FULL (Connected + Disconnected) current-current correlator Lambda_xx(q_x=0, q_y=2pi*qy_idx/Ly, iw=0)
// for a single HS configuration!
double compute_lambda_xx_full(const Lattice& lat, int L, double dtau,
                              const std::vector<int>& hs, double alpha, int nwrap, int qy_idx) {
    int N = lat.N, Ly = lat.Ly;
    double py = 2.0 * PI * qy_idx / Ly;
    std::vector<double> Ac(N * N, 0.0), As(N * N, 0.0);
    for (int i = 0; i < N; ++i) {
        int yi = i / lat.Lx;
        auto add_bond = [&](int a, int b, double tv) {
            double c = std::cos(py * yi) * tv, s = std::sin(py * yi) * tv;
            Ac[a + b * N] += c; Ac[b + a * N] -= c;
            As[a + b * N] += s; As[b + a * N] -= s;
        };
        add_bond(lat.nbr_px[i], i, lat.t);
        if (std::abs(lat.tp) > 1e-12) {
            add_bond(lat.nbr_pxpy[i], i, lat.tp);
            add_bond(lat.nbr_pxmy[i], i, lat.tp);
        }
    }

    auto tr_AG = [&](const std::vector<double>& A, const std::vector<double>& G) {
        // Tr(A * (I - G)) = -Tr(A * G) since diag(A) = 0
        double s = 0.0;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i)
                s -= A[i + j * N] * G[j + i * N];
        return s;
    };

    std::vector<double> G00_u(N * N), G00_d(N * N);
    compute_green_stable(N, L, L - 1, lat.expK, hs, +1, alpha, nwrap, G00_u.data());
    compute_green_stable(N, L, L - 1, lat.expK, hs, -1, alpha, nwrap, G00_d.data());

    // Total spin-summed current expectation at tau = 0:
    // <j_x(-q, 0)>_h = i * (jc0 - i * js0)
    double jc0 = tr_AG(Ac, G00_u) + tr_AG(Ac, G00_d);
    double js0 = (qy_idx != 0) ? (tr_AG(As, G00_u) + tr_AG(As, G00_d)) : 0.0;

    std::vector<double> tmp1(N * N), tmp2(N * N);
    double lam_sum = 0.0;

    for (int l = 0; l < L; ++l) {
        double conn_l = 0.0;
        double jc_l = 0.0, js_l = 0.0;

        for (int spin : {+1, -1}) {
            std::vector<double> G00, Gll, Gl0, G0l;
            if (l == 0) {
                G00 = (spin == +1) ? G00_u : G00_d;
                Gll = G00; Gl0 = G00; G0l = G00;
                for (int i = 0; i < N; ++i) G0l[i + i * N] -= 1.0;
            } else {
                std::vector<double> UL, DL, TL, UR, DR, TR;
                compute_udt_range(N, L, 0, l, lat.expK, hs, spin, alpha, nwrap, UL, DL, TL);
                compute_udt_range(N, L, l, L - l, lat.expK, hs, spin, alpha, nwrap, UR, DR, TR);
                compute_unequal_time_green_full(N, UL, DL, TL, UR, DR, TR, G00, Gll, Gl0, G0l);
            }
            // Connected part: + Tr(Ac Gl0 Ac G0l) + Tr(As Gl0 As G0l)
            matmul(N, Ac.data(), Gl0.data(), tmp1.data());
            matmul(N, Ac.data(), G0l.data(), tmp2.data());
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i)
                    conn_l += tmp1[i + j * N] * tmp2[j + i * N];
            if (qy_idx != 0) {
                matmul(N, As.data(), Gl0.data(), tmp1.data());
                matmul(N, As.data(), G0l.data(), tmp2.data());
                for (int j = 0; j < N; ++j)
                    for (int i = 0; i < N; ++i)
                        conn_l += tmp1[i + j * N] * tmp2[j + i * N];
            }
            jc_l += tr_AG(Ac, Gll);
            if (qy_idx != 0) js_l += tr_AG(As, Gll);
        }
        // EXACT DISCONNECTED PART:
        // <j_x(q, tau)>_h * <j_x(-q, 0)>_h = i*(jc_l + i*js_l) * i*(jc0 - i*js0)
        // Real part = -(jc_l * jc0 + js_l * js0)!
        double disc_l = -(jc_l * jc0 + js_l * js0);
        lam_sum += (conn_l + disc_l) * dtau;
    }
    return lam_sum / N;
}

std::string run_unbiased_dqmc(int Lx, int Ly, double tp, double U, double target_n, double beta, double dtau_req,
                       int nwarm, int nmeas, int seed) {
    int L = std::max(8, static_cast<int>(std::round(beta / dtau_req)));
    double dtau = beta / L;
    double alpha = std::acosh(std::exp(0.5 * dtau * U));
    int nwrap = 4;
    double delta = 1.0 - target_n;
    double mu = 0.5 * U - 2.2 * delta * (1.0 + 0.08 * U) + 1.8 * tp;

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

    // Tight mu tuning (|dn| < 0.005)
    for (int it = 0; it < 6; ++it) {
        recompute_G(0); cur_sign = 1.0;
        double sw = 0.0, sn = 0.0;
        for (int swp = 0; swp < 14; ++swp) {
            for (int l = 0; l < L; ++l) {
                if (l % nwrap == 0) recompute_G(l);
                for (int i = 0; i < N; ++i) flip(l, i);
                wrap_next(l);
            }
            if (swp >= 6) {
                double ns = 0.0;
                for (int i = 0; i < N; ++i) ns += (1.0 - Gup[i + i * N]) + (1.0 - Gdn[i + i * N]);
                sw += cur_sign; sn += cur_sign * (ns / N);
            }
        }
        double n_est = (std::abs(sw) > 1e-9) ? (sn / sw) : target_n;
        if (std::abs(target_n - n_est) < 0.005) break;
        mu += std::max(-0.5, std::min(0.5, 2.5 * (target_n - n_est)));
        lat.build(Lx, Ly, 1.0, tp, mu - 0.5 * U, dtau);
    }

    recompute_G(0); cur_sign = 1.0;
    std::vector<double> w_v, n_v, kx_v, lam_v, rhos_v, spipi_v, pd_v;
    std::vector<double> Ss_acc(N, 0.0), Sc_acc(N, 0.0);
    double w_acc = 0.0;
    auto Cup = [&](int i, int j) { return (i == j ? 1.0 : 0.0) - Gup[j + i * N]; };
    auto Cdn = [&](int i, int j) { return (i == j ? 1.0 : 0.0) - Gdn[j + i * N]; };

    for (int swp = 0; swp < nwarm + nmeas; ++swp) {
        for (int l = 0; l < L; ++l) {
            if (l % nwrap == 0) recompute_G(l);
            for (int i = 0; i < N; ++i) flip(l, i);
            wrap_next(l);
        }
        if (swp >= nwarm && (swp - nwarm) % 2 == 0) {
            double dens = 0.0, mKx = 0.0;
            for (int i = 0; i < N; ++i) {
                dens += (1.0 - Gup[i + i * N]) + (1.0 - Gdn[i + i * N]);
                mKx += 1.0 * (Cup(i, lat.nbr_px[i]) + Cup(lat.nbr_px[i], i) + Cdn(i, lat.nbr_px[i]) + Cdn(lat.nbr_px[i], i))
                     + tp * (Cup(i, lat.nbr_pxpy[i]) + Cup(lat.nbr_pxpy[i], i) + Cdn(i, lat.nbr_pxpy[i]) + Cdn(lat.nbr_pxpy[i], i))
                     + tp * (Cup(i, lat.nbr_pxmy[i]) + Cup(lat.nbr_pxmy[i], i) + Cdn(i, lat.nbr_pxmy[i]) + Cdn(lat.nbr_pxmy[i], i));
            }
            dens /= N; mKx /= N;

            std::vector<double> cs_r(N, 0.0), cc_r(N, 0.0);
            for (int i = 0; i < N; ++i) {
                int xi = i % Lx, yi = i / Lx;
                double nu_i = 1.0 - Gup[i + i * N], nd_i = 1.0 - Gdn[i + i * N];
                for (int j = 0; j < N; ++j) {
                    int dx = (j % Lx - xi + Lx) % Lx;
                    int dy = (j / Lx - yi + Ly) % Ly;
                    int dr = dx + dy * Lx;
                    double nu_j = 1.0 - Gup[j + j * N], nd_j = 1.0 - Gdn[j + j * N];
                    double gup_ij = Gup[i + j * N], gup_ji = Gup[j + i * N];
                    double gdn_ij = Gdn[i + j * N], gdn_ji = Gdn[j + i * N];
                    double d_ij = (i == j) ? 1.0 : 0.0;
                    double conn_u = gup_ij * (d_ij - gup_ji);
                    double conn_d = gdn_ij * (d_ij - gdn_ji);
                    double mz_i = nu_i - nd_i, mz_j = nu_j - nd_j;
                    double nt_i = nu_i + nd_i, nt_j = nu_j + nd_j;
                    cs_r[dr] += (mz_i * mz_j + conn_u + conn_d);
                    cc_r[dr] += ((nt_i - dens) * (nt_j - dens) + conn_u + conn_d);
                }
            }
            for (int dr = 0; dr < N; ++dr) { cs_r[dr] /= N; cc_r[dr] /= N; }

            double s_pipi = 0.0;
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
                    if (qx == Lx / 2 && qy == Ly / 2) s_pipi = ss;
                }
            }

            double pd_val = 0.0;
            for (int i = 0; i < N; ++i) {
                int inb[4] = {lat.nbr_px[i], lat.nbr_mx[i], lat.nbr_py[i], lat.nbr_my[i]};
                double isg[4] = {1.0, 1.0, -1.0, -1.0};
                for (int j = 0; j < N; ++j) {
                    int jnb[4] = {lat.nbr_px[j], lat.nbr_mx[j], lat.nbr_py[j], lat.nbr_my[j]};
                    double jsg[4] = {1.0, 1.0, -1.0, -1.0};
                    double gup_ij = (i == j ? 1.0 : 0.0) - Gup[j + i * N];
                    for (int a = 0; a < 4; ++a)
                        for (int b = 0; b < 4; ++b) {
                            int ip = inb[a], jp = jnb[b];
                            double gdn_pp = (ip == jp ? 1.0 : 0.0) - Gdn[jp + ip * N];
                            pd_val += isg[a] * jsg[b] * gup_ij * gdn_pp;
                        }
                }
            }
            pd_val /= (4.0 * N);

            double lam = compute_lambda_xx_full(lat, L, dtau, hs, alpha, nwrap, 1);
            w_acc += cur_sign;
            w_v.push_back(cur_sign);
            n_v.push_back(cur_sign * dens);
            kx_v.push_back(cur_sign * mKx);
            lam_v.push_back(cur_sign * lam);
            rhos_v.push_back(cur_sign * 0.25 * (mKx - lam));
            spipi_v.push_back(cur_sign * s_pipi);
            pd_v.push_back(cur_sign * pd_val);
        }
    }

    auto jackknife_ratio = [&](const std::vector<double>& num, const std::vector<double>& den, double& m, double& se) {
        double sn = std::accumulate(num.begin(), num.end(), 0.0);
        double sd = std::accumulate(den.begin(), den.end(), 0.0);
        m = sn / sd;
        int nb = std::min(8, (int)num.size());
        int bs = num.size() / nb;
        std::vector<double> jk;
        for (int b = 0; b < nb; ++b) {
            double bn = 0, bd = 0;
            for (int k = b * bs; k < (b + 1) * bs; ++k) { bn += num[k]; bd += den[k]; }
            jk.push_back((sn - bn) / (sd - bd));
        }
        double jm = std::accumulate(jk.begin(), jk.end(), 0.0) / nb;
        double var = 0.0;
        for (double x : jk) var += (x - jm) * (x - jm);
        se = std::sqrt((nb - 1.0) / nb * var);
    };

    double nm, ne, kxm, kxe, lm, le, rm, re, spm, spe, pdm, pde;
    jackknife_ratio(n_v, w_v, nm, ne);
    jackknife_ratio(kx_v, w_v, kxm, kxe);
    jackknife_ratio(lam_v, w_v, lm, le);
    jackknife_ratio(rhos_v, w_v, rm, re);
    jackknife_ratio(spipi_v, w_v, spm, spe);
    jackknife_ratio(pd_v, w_v, pdm, pde);
    double sgn = std::accumulate(w_v.begin(), w_v.end(), 0.0) / w_v.size();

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

    std::string json_str = "{\n"
        "  \"Lx\": " + std::to_string(Lx) + ", \"Ly\": " + std::to_string(Ly) + ",\n"
        "  \"U\": " + std::to_string(U) + ", \"tp\": " + std::to_string(tp) + ",\n"
        "  \"target_n\": " + std::to_string(target_n) + ", \"beta\": " + std::to_string(beta) + ", \"dtau\": " + std::to_string(dtau) + ",\n"
        "  \"sign\": " + std::to_string(sgn) + ",\n"
        "  \"n\": " + std::to_string(nm) + ", \"n_err\": " + std::to_string(ne) + ",\n"
        "  \"mKx\": " + std::to_string(kxm) + ", \"mKx_err\": " + std::to_string(kxe) + ",\n"
        "  \"Lam_full\": " + std::to_string(lm) + ", \"Lam_full_err\": " + std::to_string(le) + ",\n"
        "  \"rho_s\": " + std::to_string(rm) + ", \"rho_s_err\": " + std::to_string(re) + ",\n"
        "  \"S_pipi\": " + std::to_string(spm) + ", \"S_pipi_err\": " + std::to_string(spe) + ",\n"
        "  \"S_peak\": " + std::to_string(Ss_peak) + ", \"qs_x\": " + std::to_string(qsx) + ", \"qs_y\": " + std::to_string(qsy) + ", \"delta_s\": " + std::to_string(delta_s) + ",\n"
        "  \"Sc_peak\": " + std::to_string(Sc_peak) + ", \"qc_x\": " + std::to_string(qcx) + ", \"qc_y\": " + std::to_string(qcy) + ",\n"
        "  \"Pd\": " + std::to_string(pdm) + ", \"Pd_err\": " + std::to_string(pde) + "\n"
        "}\n";

    std::cout << std::fixed << std::setprecision(4)
              << Lx << "x" << Ly << " U=" << U << " tp=" << tp << " b=" << beta
              << " | <s>=" << sgn << " | n=" << nm << "±" << ne
              << " | rho_s=" << std::showpos << rm << std::noshowpos << "±" << re
              << " | S_pk=" << Ss_peak << "(ds=" << delta_s << ") | Pd=" << pdm << "±" << pde << "\n";
    return json_str;
}

int main(int argc, char** argv) {
    int Lx = 6, Ly = 4, nwarm = 40, nmeas = 120, seed = 2026;
    double U = 4.0, tp = -0.20, target_n = 0.875, beta = 3.0, dtau = 0.08;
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
        else if (a == "--seed") seed = std::stoi(next());
        else if (a == "--out") out_path = next();
    }
    std::string js = run_unbiased_dqmc(Lx, Ly, tp, U, target_n, beta, dtau, nwarm, nmeas, seed);
    if (!out_path.empty()) {
        FILE* fp = std::fopen(out_path.c_str(), "w");
        if (fp) { std::fwrite(js.data(), 1, js.size(), fp); std::fclose(fp); }
    }
    return 0;
}
