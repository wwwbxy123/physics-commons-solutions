// Low-rank solver for the edge process of oriented bond percolation (floating point; not part of the proof).
//
// Window: x_1 = 1 is the rightmost occupied site, x_2..x_n the sites behind it, x_i = 1 for i > n.  One time step draws independently
//   z_m ~ Bernoulli(h(x_m + x_{m+1})), m = 0..n  (x_0 = 0, x_1 = x_{n+1} = 1),  h(0) = 0, h(1) = p, h(2) = p (2 - p),   z_m = 1 for m > n,
// j = first m with z_m = 1, the edge moves by 1 - 2 j, new window x'_i = z_{j+i-1}.
//   (S f)(z) = 1 - 2 j(z) + f(z_{j+1}, ..., z_{j+n-1}) ,     (T g)(x) = E[ g(z_0..z_n) | x ] .
// Iteration  g <- fit(S f),  f <- fit(T g) - const  with f(x) = A_2(x_2)...A_n(x_n), g(z) = B_0(z_0)...B_n(z_n), matrices of size D, weighted least squares.
//
// usage: op n p D steps out.bin in.bin|- rho_near rho_far length [noise [alpha0]]          (D multiple of 12)
// file: int32 n, D; f: for i = 2..n, x = 0,1: D x D doubles; g: for m = 0..n, z = 0,1: D x D doubles
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <immintrin.h>
#include <omp.h>
using namespace std;
typedef vector<double> V;
static int n, D, DD; static double P1, H[3]; static V W0, W1;
static inline double wt(int i, int x) { return x ? W1[i] : W0[i]; }
struct Mem { double *p = nullptr; size_t m = 0; void need(size_t k) { if (k > m) { free(p); p = (double *)aligned_alloc(64, (k * 8 + 63) / 64 * 64); m = k; } } void zero() { memset(p, 0, m * 8); } double *operator()(size_t k) { return p + k * DD; } };

// C(p x r) (+)= A(p x q) B(q x r), row-major; p multiple of 4, r multiple of 12
static inline void kernel(int q, const double *a, int lda, const double *b, int ldb, double *c, int ldc, bool add) {
  __m256d s[4][3]; for (auto &r : s) for (auto &v : r) v = _mm256_setzero_pd();
  for (int k = 0; k < q; k++) { __m256d b0 = _mm256_loadu_pd(b + k * ldb), b1 = _mm256_loadu_pd(b + k * ldb + 4), b2 = _mm256_loadu_pd(b + k * ldb + 8);
    for (int i = 0; i < 4; i++) { __m256d t = _mm256_broadcast_sd(a + i * lda + k); s[i][0] = _mm256_fmadd_pd(t, b0, s[i][0]); s[i][1] = _mm256_fmadd_pd(t, b1, s[i][1]); s[i][2] = _mm256_fmadd_pd(t, b2, s[i][2]); } }
  for (int i = 0; i < 4; i++) for (int j = 0; j < 3; j++) { double *d = c + i * ldc + 4 * j; _mm256_storeu_pd(d, add ? _mm256_add_pd(_mm256_loadu_pd(d), s[i][j]) : s[i][j]); }
}
static void gemm(int p, int q, int r, const double *a, int lda, const double *b, int ldb, double *c, int ldc, bool add) { for (int j = 0; j < r; j += 12) for (int i = 0; i < p; i += 4) kernel(q, a + i * lda, lda, b + j, ldb, c + i * ldc + j, ldc, add); }
static inline void mm(const double *a, const double *b, double *c, bool add) { gemm(D, D, D, a, D, b, D, c, D, add); }
static inline void transpose(const double *a, double *b, double w) { for (int i = 0; i < D; i++) for (int j = 0; j < D; j++) b[j * D + i] = w * a[i * D + j]; }

struct Mps { Mem r; int lo, hi; void init(int l, int h) { lo = l; hi = h; r.need((size_t)(n + 2) * 2 * DD); r.zero(); } double *M(int i, int x) { return r.p + ((size_t)2 * i + x) * DD; } };
static void unweighted(Mps &A, Mps &U) { for (int i = A.lo; i <= A.hi; i++) for (int x = 0; x < 2; x++) { double w = 1 / wt(i, x); double *s = A.M(i, x), *d = U.M(i, x); for (int q = 0; q < DD; q++) d[q] = w * s[q]; } }

static void orthonormalise(V &M) {                    // Householder, columns of M (length 2D, column-major)
  int R = 2 * D; static thread_local V v, be; v.assign(R * D, 0); be.assign(D, 0);
  for (int j = 0; j < D; j++) { double *x = &M[j * R], s = 0; for (int i = j; i < R; i++) s += x[i] * x[i]; if (s == 0) continue; double *u = &v[j * R], al = x[j] > 0 ? -sqrt(s) : sqrt(s); for (int i = j; i < R; i++) u[i] = x[i]; u[j] -= al; double vv = s - 2 * al * x[j] + al * al; be[j] = vv > 0 ? 2 / vv : 0;
    for (int c = j; c < D; c++) { double *y = &M[c * R], t = 0; for (int i = j; i < R; i++) t += u[i] * y[i]; t *= be[j]; for (int i = j; i < R; i++) y[i] -= t * u[i]; } }
  fill(M.begin(), M.end(), 0.); for (int j = 0; j < D; j++) M[j * R + j] = 1;
  for (int j = D - 1; j >= 0; j--) if (be[j] != 0) { double *u = &v[j * R]; for (int c = j; c < D; c++) { double *y = &M[c * R], t = 0; for (int i = j; i < R; i++) t += u[i] * y[i]; t *= be[j]; for (int i = j; i < R; i++) y[i] -= t * u[i]; } }
}
static void leftOrth(Mps &A, int i, V &C) {           // A_i = orthonormal columns of C (rows (x,a), columns b); C[x*DD + a*D + b]
  static V Q; Q.resize(2 * DD); for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) Q[b * 2 * D + x * D + a] = C[x * DD + a * D + b]; orthonormalise(Q);
  for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) A.M(i, x)[a * D + b] = Q[b * 2 * D + x * D + a]; }
static void rightCanon(Mps &A) {                      // orthonormal rows for i > lo; the weight moves to site lo
  V Q(2 * DD), Q0, R(DD), t(2 * DD);
  for (int i = A.hi; i > A.lo; i--) { for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) Q[a * 2 * D + x * D + b] = A.M(i, x)[a * D + b]; Q0 = Q; orthonormalise(Q);
    for (int a = 0; a < D; a++) for (int c = 0; c < D; c++) { double s = 0; const double *u = &Q0[a * 2 * D], *v = &Q[c * 2 * D]; for (int r = 0; r < 2 * D; r++) s += u[r] * v[r]; R[a * D + c] = s; }
    for (int x = 0; x < 2; x++) { for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) A.M(i, x)[a * D + b] = Q[a * 2 * D + x * D + b]; mm(A.M(i - 1, x), R.data(), t.data() + x * DD, false); } memcpy(A.M(i - 1, 0), t.data(), 2 * DD * 8); } }
static inline void vecL(const V &v, const double *M, double w, V &r) { for (int a = 0; a < D; a++) if (v[a] != 0) for (int b = 0; b < D; b++) r[b] += w * v[a] * M[a * D + b]; }   // r += w v M
static inline void vecR(const double *M, const V &v, double w, V &r) { for (int a = 0; a < D; a++) { double t = 0; for (int b = 0; b < D; b++) t += M[a * D + b] * v[b]; r[a] += w * t; } }  // r += w M v

static Mem ENV, CUR, BUF, TC, GT, WK, TL, TR, GG;
static inline size_t idx(int m, int j) { return (size_t)m * (m + 1) / 2 + j; }     // channel j at bond m, 0 <= j <= m <= n

// g <- fit of S f - c0; g weighted and right-canonical on entry, left-canonical (weight at site n) on exit.  U = unweighted f
static void fitS(Mps &U, Mps &g, double c0) {
  int nt = omp_get_max_threads(); ENV.need(idx(n + 1, 0) * DD); CUR.need((size_t)(n + 1) * DD); BUF.need((size_t)(n + 1) * 2 * DD); TC.need((size_t)nt * 2 * DD); GT.need((size_t)(n + 1) * 2 * DD); WK.need((size_t)nt * 4 * DD);
  V zero(D, 0); vector<V> tail(n + 2, zero), z(n + 2, zero), q(n + 2, zero), S(n + 1, zero), o(n + 1, zero);
  tail[1][0] = 1; for (int j = 2; j <= n; j++) vecR(U.M(n - j + 2, 1), tail[j - 1], 1, tail[j]);                 // A_{n-j+2}(1) ... A_n(1)
  double fones = 0; { V v = zero; v[0] = 1; for (int i = 2; i <= n; i++) { V r = zero; vecL(v, U.M(i, 1), 1, r); v = r; } fones = v[0]; }
  auto G = [&](int m, int x) { return GT.p + ((size_t)2 * m + x) * DD; };                                          // w_x g_m(x)^T
  for (int m = 0; m <= n; m++) for (int x = 0; x < 2; x++) transpose(g.M(m, x), G(m, x), wt(m, x));
  #pragma omp parallel for schedule(dynamic, 1)
  for (int j = 0; j <= n; j++) { double *w = WK(omp_get_thread_num() * 4); int top = n;                             // environments from the right: (bond of f) x (bond of g)
    double *e = ENV(idx(n, j)); memset(e, 0, DD * 8); if (j) for (int a = 0; a < D; a++) e[a * D] = tail[j][a];
    else { top = n - 1; e = ENV(idx(n - 1, 0)); memset(e, 0, DD * 8); for (int b = 0; b < D; b++) e[b] = G(n, 0)[b] + G(n, 1)[b]; }
    for (int m = top; m > j; m--) { double *d = ENV(idx(m - 1, j)); for (int x = 0; x < 2; x++) { mm(U.M(m - j + 1, x), ENV(idx(m, j)), w, false); mm(w, G(m, x), d, x); } } }
  o[n][0] = 1; S[n][0] = 1 - 2. * (n + 1) - c0 + fones;
  auto first = [&](int m, V &e) { for (int b = 0; b < D; b++) e[b] = ENV(idx(m, m))[b] + (1 - 2. * m - c0) * o[m][b]; }; // everything behind z_m = 1 if it is the first occupied site
  for (int m = n; m >= 1; m--) { V e(D); first(m, e); for (int x = 0; x < 2; x++) vecR(g.M(m, x), o[m], wt(m, x), o[m - 1]); vecR(g.M(m, 0), S[m], wt(m, 0), S[m - 1]); vecR(g.M(m, 1), e, wt(m, 1), S[m - 1]); }
  V C(2 * DD), zl(D, 0), ql(D, 0); zl[0] = 1;                                                                      // projections of the empty prefix / of the finished constants
  #pragma omp parallel
  { int me = omp_get_thread_num(); double *t = TC(me * 2);
    for (int m = 0; m <= n; m++) {
      memset(t, 0, 2 * DD * 8);
      #pragma omp for schedule(dynamic, 2)
      for (int j = 0; j < m; j++) { if (j == 0 && m == n) { for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) t[x * DD + a * D] += CUR(0)[a * D]; continue; }
        for (int x = 0; x < 2; x++) { double *b = BUF(j * 2 + x); mm(CUR(j), U.M(m - j + 1, x), b, false); mm(b, ENV(idx(m, j)), t + x * DD, true); } }
      #pragma omp single
      { fill(C.begin(), C.end(), 0.); for (int s = 0; s < nt; s++) { const double *u = TC(s * 2); for (int a = 0; a < 2 * DD; a++) C[a] += u[a]; }
        V e(D); first(m, e); for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) { double c = ql[a] * o[m][b]; C[a * D + b] += zl[a] * S[m][b] + c; C[DD + a * D + b] += zl[a] * e[b] + c; }
        for (int x = 0; x < 2; x++) for (int a = 0; a < DD; a++) C[x * DD + a] *= wt(m, x);
        if (m == n) memcpy(g.M(m, 0), C.data(), 2 * DD * 8); else leftOrth(g, m, C);
        if (m < n) { for (int x = 0; x < 2; x++) transpose(g.M(m, x), G(m, x), wt(m, x)); V z2(D, 0), h(D, 0), q2(D, 0); vecL(zl, g.M(m, 0), wt(m, 0), z2); vecL(zl, g.M(m, 1), wt(m, 1), h); for (int x = 0; x < 2; x++) vecL(ql, g.M(m, x), wt(m, x), q2); for (int a = 0; a < D; a++) q2[a] += (1 - 2. * m - c0) * h[a];
          double *d = CUR(m); memset(d, 0, DD * 8); for (int a = 0; a < D; a++) d[a * D] = h[a]; zl = z2; ql = q2; } }
      if (m < n) {
        #pragma omp for schedule(dynamic, 2)
        for (int j = 0; j < m; j++) { mm(G(m, 0), BUF(j * 2), CUR(j), false); mm(G(m, 1), BUF(j * 2 + 1), CUR(j), true); } } } }
}
// f <- fit of T g; f weighted and right-canonical on entry, left-canonical on exit.  U = unweighted g
static void fitT(Mps &U, Mps &f) {
  TL.need((size_t)2 * DD); TR.need((size_t)(n + 1) * 2 * DD); GG.need((size_t)(n + 1) * 4 * DD); static V w, w2, C; w.resize(2 * DD); w2.resize(2 * DD); C.resize(2 * DD);
  auto Gm = [&](int m, int a, int b) { return GG(m * 4 + a * 2 + b); };                                              // sum_z P(z | a, b) B_m(z)
  for (int m = 0; m <= n; m++) for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) { double h = H[a + b], *d = Gm(m, a, b); const double *u = U.M(m, 0), *v = U.M(m, 1); for (int s = 0; s < DD; s++) d[s] = (1 - h) * u[s] + h * v[s]; }
  V ft(2 * DD); auto TRm = [&](int l, int a) { return TR(l * 2 + a); };                                              // (bond of g) x (bond of f), given x_l = a: sites z_l.. and x_{l+1}..
  for (int a = 0; a < 2; a++) { double *d = TRm(n, a); memset(d, 0, DD * 8); for (int s = 0; s < D; s++) d[s * D] = Gm(n, a, 1)[s * D]; }
  for (int l = n; l > 2; l--) { for (int x = 0; x < 2; x++) transpose(f.M(l, x), &ft[x * DD], wt(l, x)); for (int x = 0; x < 2; x++) mm(TRm(l, x), &ft[x * DD], &w[x * DD], false); for (int a = 0; a < 2; a++) for (int x = 0; x < 2; x++) mm(Gm(l - 1, a, x), &w[x * DD], TRm(l - 1, a), x); }
  // left: (bond of f) x (bond of g) after x_2..x_l with x_l = a, sites z_0..z_{l-1}
  TL.zero(); { double *d = TL(1); for (int b = 0; b < D; b++) d[b] = Gm(0, 0, 1)[b]; }                                 // x_1 = 1, z_0 has the parents x_0 = 0 and x_1
  for (int l = 2; l <= n; l++) { for (int x = 0; x < 2; x++) { mm(TL(0), Gm(l - 1, 0, x), &w[x * DD], false); mm(TL(1), Gm(l - 1, 1, x), &w[x * DD], true); mm(&w[x * DD], TRm(l, x), &C[x * DD], false); for (int s = 0; s < DD; s++) C[x * DD + s] *= wt(l, x); }
    if (l == n) memcpy(f.M(l, 0), C.data(), 2 * DD * 8); else { leftOrth(f, l, C); for (int x = 0; x < 2; x++) { transpose(f.M(l, x), &ft[x * DD], wt(l, x)); mm(&ft[x * DD], &w[x * DD], TL(x), false); } } }
}
static double mean(Mps &A) { V v(D, 0); v[0] = 1; for (int i = A.lo; i <= A.hi; i++) { V r(D, 0); for (int x = 0; x < 2; x++) vecL(v, A.M(i, x), wt(i, x), r); v = r; } return v[0]; }
static void save(Mps &f, Mps &g, const char *fn) { FILE *o = fopen(fn, "wb"); int h[2] = {n, D}; fwrite(h, 4, 2, o); V t(DD); for (Mps *A : {&f, &g}) for (int i = A->lo; i <= A->hi; i++) for (int x = 0; x < 2; x++) { for (int a = 0; a < DD; a++) t[a] = A->M(i, x)[a] / wt(i, x); fwrite(t.data(), 8, DD, o); } fclose(o); }

int main(int argc, char **argv) {
  if (argc < 7) { puts("usage: op n p D steps out.bin in.bin|- rho_near rho_far length [noise [alpha0]]"); return 1; }
  n = atoi(argv[1]); P1 = atof(argv[2]); D = atoi(argv[3]); DD = D * D; int steps = atoi(argv[4]); const char *out = argv[5], *in = argv[6][0] == '-' ? nullptr : argv[6]; double r0 = argc > 7 ? atof(argv[7]) : .35, r1 = argc > 8 ? atof(argv[8]) : r0, ell = argc > 9 ? atof(argv[9]) : 20, eps = argc > 10 ? atof(argv[10]) : 1e-6; if (D % 12) return 1;
  H[0] = 0; H[1] = P1; H[2] = P1 * (2 - P1); W0.assign(n + 2, 1); W1 = W0; for (int i = 0; i <= n + 1; i++) { double s = max(0, i - 2) / ell, r = r1 + (r0 - r1) / (1 + s * s); W0[i] = sqrt(1 - r); W1[i] = sqrt(r); }
  Mps f, g, U; f.init(2, n); g.init(0, n); U.init(0, n);
  if (in) { FILE *q = fopen(in, "rb"); int h[2]; if (!q || fread(h, 4, 2, q) != 2) return 1; int n0 = h[0], D0 = h[1], m = min(D, D0); V b(2 * D0 * D0); for (Mps *A : {&f, &g}) for (int i = A->lo; i <= n0; i++) { if (fread(b.data(), 8, b.size(), q) != b.size()) return 1; if (i <= n) for (int x = 0; x < 2; x++) for (int a = 0; a < m; a++) for (int c = 0; c < m; c++) A->M(i, x)[a * D + c] = b[x * D0 * D0 + a * D0 + c] * wt(i, x); } fclose(q); for (Mps *A : {&f, &g}) for (int i = n0 + 1; i <= n; i++) for (int x = 0; x < 2; x++) A->M(i, x)[0] = wt(i, x); }
  else { for (Mps *A : {&f, &g}) for (int i = A->lo; i <= n; i++) for (int x = 0; x < 2; x++) A->M(i, x)[0] = (i == A->lo ? 1e-3 : 1) * wt(i, x); }
  { unsigned long long r = 88172645463325252ULL; auto u = [&]() { r ^= r << 13; r ^= r >> 7; r ^= r << 17; return (double)(r >> 11) / 9007199254740992.; }; for (Mps *A : {&f, &g}) for (int i = A->lo; i <= n; i++) for (int x = 0; x < 2; x++) for (int a = 0; a < DD; a++) A->M(i, x)[a] += eps * wt(i, x) * sqrt(-2 * log(u() + 1e-300)) * cos(6.283185307179586 * u()); }
  rightCanon(f); rightCanon(g); double t0 = omp_get_wtime(), al = argc > 11 ? atof(argv[11]) : 0, prev = 0; int rep = max(1, steps / 12); double m0 = mean(f);
  for (int it = 1; it <= steps; it++) { U.lo = 2; unweighted(f, U); fitS(U, g, al); rightCanon(g); U.lo = 0; unweighted(g, U); fitT(U, f); rightCanon(f); double m1 = mean(f); al += .5 * (m1 - m0); m0 = m1;
    if (it % rep == 0 || it == steps) { printf("  step %d  alpha %.7f (change %.1e)  %.0f s\n", it, al, al - prev, omp_get_wtime() - t0); fflush(stdout); prev = al; save(f, g, out); } }
}
