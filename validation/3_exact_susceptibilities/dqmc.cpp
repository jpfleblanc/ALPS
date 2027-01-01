// Determinant quantum Monte Carlo for the half-filled Hubbard model on an L x L periodic square lattice (t = 1).
// Written for this check only; uses nothing of ALPS or OpenDF. Method: Blankenbecler, Scalapino, Sugar (1981),
// discrete Hubbard-Stratonovich field of Hirsch (1983). No sign problem at half filling.
// Output: one line per consecutive block with the static susceptibilities int_0^beta dtau <O(q,tau) O(-q,0)> / L^2
// of m = n_up - n_dn, of n = n_up + n_dn, and of 2 S_x (equal to that of m by spin rotation symmetry, with much less
// noise because it has no disconnected part), for all q = (i, j), 0 <= j <= i <= L/2.
// usage: dqmc L beta U slices warmup sweeps_per_block blocks seed
#include <Eigen/Dense>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using M = Eigen::MatrixXd;
using V = Eigen::VectorXd;

int main(int argc, char** argv)
{
    if (argc != 9) { std::fprintf(stderr, "usage: dqmc L beta U slices warmup sweeps_per_block blocks seed\n"); return 1; }
    const int L = std::atoi(argv[1]), S = std::atoi(argv[4]), warm = std::atoi(argv[5]), per = std::atoi(argv[6]),
              blocks = std::atoi(argv[7]);
    const double beta = std::atof(argv[2]), U = std::atof(argv[3]), dt = beta / S;
    const int N = L * L;
    std::mt19937_64 rng(std::atoi(argv[8]));
    std::uniform_real_distribution<double> u01(0, 1);
    const double lambda = std::acosh(std::exp(dt * U / 2));

    M K = M::Zero(N, N);
    auto id = [&](int x, int y) { return ((x + L) % L) * L + (y + L) % L; };
    for (int x = 0; x < L; ++x)
        for (int y = 0; y < L; ++y) {
            K(id(x, y), id(x + 1, y)) -= 1; K(id(x + 1, y), id(x, y)) -= 1;
            K(id(x, y), id(x, y + 1)) -= 1; K(id(x, y + 1), id(x, y)) -= 1;
        }
    Eigen::SelfAdjointEigenSolver<M> es(K);
    auto expk = [&](double a) -> M { return es.eigenvectors() * (a * es.eigenvalues().array()).exp().matrix().asDiagonal() * es.eigenvectors().transpose(); };
    const M ek = expk(-dt), ekinv = expk(dt), ehalf = expk(-dt / 2), ehalfinv = expk(dt / 2);

    Eigen::MatrixXi h(N, S);
    for (int l = 0; l < S; ++l) for (int i = 0; i < N; ++i) h(i, l) = u01(rng) < 0.5 ? 1 : -1;
    // B_l = exp(V_l) exp(-dt K); up: +lambda h, down: -lambda h
    auto ev = [&](int l, double s) -> V { return (s * lambda * h.col(l).cast<double>().array()).exp(); };
    const M one = M::Identity(N, N);
    // product B_{b-1} ... B_a
    auto prod = [&](int a, int b, double s) { M P = one; for (int l = a; l < b; ++l) P = ev(l, s).asDiagonal() * (ek * P); return P; };
    // G after slice l: (1 + B(l,0) B(S,l))^-1, in the form that is stable when both factors are large
    auto green = [&](int l, double s) -> M {
        const M A = prod(0, l, s), B = prod(l, S, s);
        return (one + A * B).partialPivLu().inverse();
    };
    auto sweep = [&] {
        M G[2];
        for (int l = 0; l < S; ++l) {
            for (int f = 0; f < 2; ++f) {
                const double s = f ? -1 : 1;
                if (l % 8 == 0) G[f] = green(l, s);                                     // recomputed every 8 slices
                const V e = ev(l, s);
                G[f] = (e.asDiagonal() * (ek * G[f] * ekinv) * e.cwiseInverse().asDiagonal()).eval();
            }
            for (int i = 0; i < N; ++i) {
                double R = 1, g[2], r[2];
                for (int f = 0; f < 2; ++f) {
                    g[f] = std::exp((f ? 2 : -2) * lambda * h(i, l)) - 1;
                    r[f] = 1 + (1 - G[f](i, i)) * g[f];
                    R *= r[f];
                }
                if (u01(rng) < R) {
                    for (int f = 0; f < 2; ++f) {
                        const V c = G[f].col(i);
                        V w = -G[f].row(i).transpose(); w(i) += 1;
                        G[f].noalias() -= (g[f] / r[f]) * c * w.transpose();
                    }
                    h(i, l) = -h(i, l);
                }
            }
        }
    };
    std::vector<std::pair<int, int>> qs;
    for (int i = 0; i <= L / 2; ++i) for (int j = 0; j <= i; ++j) qs.push_back({i, j});
    std::vector<V> cosq;                                                                  // cos(q r), averaged over the star of q
    for (auto [a, b] : qs) {
        V c(N);
        for (int x = 0; x < L; ++x) for (int y = 0; y < L; ++y)
            c(x * L + y) = 0.5 * (std::cos(2 * M_PI * a * x / L) * std::cos(2 * M_PI * b * y / L) +
                                  std::cos(2 * M_PI * b * x / L) * std::cos(2 * M_PI * a * y / L));
        cosq.push_back(c);
    }
    std::vector<int> disp(N * N);
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j)
        disp[i * N + j] = id(i / L - j / L, i % L - j % L);

    V mm(N), nn(N), xx(N);
    auto measure = [&] {                                                                  // adds the tau integral to mm(r), nn(r)
        M d0[2], dl[2], a[2], b[2];
        std::vector<std::vector<M>> left(2), right(2);
        for (int f = 0; f < 2; ++f) {
            const double s = f ? -1 : 1;
            left[f].assign(S + 1, one); right[f].assign(S + 1, one);
            for (int l = 0; l < S; ++l) left[f][l + 1] = ev(l, s).asDiagonal() * (ek * left[f][l]);      // B(l,0)
            for (int l = S - 1; l >= 0; --l) right[f][l] = right[f][l + 1] * ev(l, s).asDiagonal() * ek; // B(S,l)
            d0[f] = ehalf * (one + left[f][S]).partialPivLu().inverse() * ehalfinv;
        }
        for (int l = 0; l <= S; ++l) {
            const double w = (l == 0 || l == S) ? dt / 2 : dt;
            for (int f = 0; f < 2; ++f) {
                // G(l,0) = (B(l,0)^-1 + B(S,l))^-1,  G(0,l) = -(B(l,0) + B(S,l)^-1)^-1; half steps make the split symmetric
                const M Li = left[f][l].partialPivLu().inverse(), Ri = right[f][l].partialPivLu().inverse();
                a[f] = ehalf * (Li + right[f][l]).partialPivLu().inverse() * ehalfinv;     // <c_i(l) c+_j(0)>
                b[f] = ehalf * (left[f][l] + Ri).partialPivLu().inverse() * ehalfinv;      // <c+_i(l) c_j(0)> = b(j,i)
                dl[f] = ehalf * (one + left[f][l] * right[f][l]).partialPivLu().inverse() * ehalfinv;
            }
            V ni[2], nj[2];
            for (int f = 0; f < 2; ++f) { ni[f] = 1 - dl[f].diagonal().array(); nj[f] = 1 - d0[f].diagonal().array(); }
            const V mi = ni[0] - ni[1], mj = nj[0] - nj[1], di = ni[0].array() + ni[1].array() - 1, dj = nj[0].array() + nj[1].array() - 1;
            for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
                const double x = a[0](i, j) * b[0](j, i) + a[1](i, j) * b[1](j, i);
                mm(disp[i * N + j]) += w / N * (mi(i) * mj(j) + x);
                nn(disp[i * N + j]) += w / N * (di(i) * dj(j) + x);
                xx(disp[i * N + j]) += w / N * (a[0](i, j) * b[1](j, i) + a[1](i, j) * b[0](j, i));
            }
        }
    };
    std::printf("# L=%d beta=%g U=%g slices=%d seed=%s; columns: block, then chi_m(q) chi_n(q) chi_2Sx(q) for q =", L, beta, U, S, argv[8]);
    for (auto [a, b] : qs) std::printf(" (%d,%d)", a, b);
    std::printf("\n");
    for (int i = 0; i < warm; ++i) sweep();
    for (int k = 0; k < blocks; ++k) {
        mm.setZero(); nn.setZero(); xx.setZero();
        for (int i = 0; i < per; ++i) { sweep(); measure(); }
        std::printf("%d", k);
        for (auto const& c : cosq) std::printf(" %.8f %.8f %.8f", c.dot(mm) / per, c.dot(nn) / per, c.dot(xx) / per);
        std::printf("\n"); std::fflush(stdout);
    }
}
