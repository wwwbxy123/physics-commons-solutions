// Low-rank solver for the edge process of oriented bond percolation with hidden-Markov weights (floating point; not part of the proof).
//
// Window: x_1 = 1 is the rightmost occupied site, x_2..x_n the sites behind it, x_i = 1 for i > n.  One time step draws independently
//   z_m ~ Bernoulli(h(x_m + x_{m+1})), m = 0..n  (x_0 = 0, x_1 = x_{n+1} = 1),  h(0) = 0, h(1) = p, h(2) = p (2 - p),   z_m = 1 for m > n,
// j = first m with z_m = 1, the edge moves by 1 - 2 j, new window x'_i = z_{j+i-1}.
//   (S f)(z) = 1 - 2 j(z) + f(z_{j+1}, ..., z_{j+n-1}) ,     (T g)(x) = E[ g(z_0..z_n) | x ] .
// Iteration  g <- fit(S f - alpha),  f <- fit(T g)  with f(x) = A_2(x_2)...A_n(x_n), g(z) = B_0(z_0)...B_n(z_n), matrices of size D.
//
// The least-squares fits use the weight  w(z) = sum over hidden paths h of  prod_m P(h_{m-1}, h_m) mu_{h_m}(z_m)  with two hidden states:
// a dense one and a sparse one.  Words that consist of dense and sparse stretches all get a reasonable weight.
//
// usage: op3 n p D steps out.bin in.bin|- r_dense r_sparse leave_dense leave_sparse [noise [alpha0 [r_near length]]]          (D multiple of 12)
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
static int n, D, DD; static double P1, H[3];
static V MU[2][2];                                           // MU[h][x][i]: probability of the value x at site i in the hidden state h
static double PR[2][2], PI0[2], TOL2 = 1e-20;                              // transition matrix, stationary law of the hidden chain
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
static inline void axpy(double w, const double *a, double *b) { for (int s = 0; s < DD; s++) b[s] += w * a[s]; }
static inline void lin2(double u, const double *a, double v, const double *b, double *c) { for (int s = 0; s < DD; s++) c[s] = u * a[s] + v * b[s]; }

struct Mps { Mem r; int lo, hi; void init(int l, int h) { lo = l; hi = h; r.need((size_t)(n + 2) * 2 * DD); r.zero(); } double *M(int i, int x) { return r.p + ((size_t)2 * i + x) * DD; } };

// ---- small dense linear algebra
static bool chol(double *K) {                                 // K = L L^T, L in the lower triangle
  for (int j = 0; j < D; j++) { double d = K[j * D + j]; for (int k = 0; k < j; k++) d -= K[j * D + k] * K[j * D + k]; if (!(d > 0)) return false; d = sqrt(d); K[j * D + j] = d;
    for (int i = j + 1; i < D; i++) { double s = K[i * D + j]; const double *u = K + i * D, *v = K + j * D; for (int k = 0; k < j; k++) s -= u[k] * v[k]; K[i * D + j] = s / d; } }
  for (int i = 0; i < D; i++) for (int j = i + 1; j < D; j++) K[i * D + j] = 0;
  return true;
}
static void ltSolve(const double *L, double *X) {             // X <- L^{-T} X  (X: D x D, row-major)
  for (int i = D - 1; i >= 0; i--) { double *x = X + i * D; double d = 1 / L[i * D + i]; for (int c = 0; c < D; c++) x[c] *= d; for (int k = 0; k < i; k++) { double t = L[i * D + k]; double *y = X + k * D; for (int c = 0; c < D; c++) y[c] -= t * x[c]; } }
}
static void qr(V &M) {                                        // Householder: M (2D x D, column-major) <- orthonormal columns
  int R = 2 * D; static V v, be; v.assign(R * D, 0); be.assign(D, 0);
  for (int j = 0; j < D; j++) { double *x = &M[j * R], s = 0; for (int i = j; i < R; i++) s += x[i] * x[i]; if (s == 0) continue; double *u = &v[j * R], al = x[j] > 0 ? -sqrt(s) : sqrt(s); for (int i = j; i < R; i++) u[i] = x[i]; u[j] -= al; double vv = s - 2 * al * x[j] + al * al; be[j] = vv > 0 ? 2 / vv : 0;
    for (int c = j; c < D; c++) { double *y = &M[c * R], t = 0; for (int i = j; i < R; i++) t += u[i] * y[i]; t *= be[j]; for (int i = j; i < R; i++) y[i] -= t * u[i]; } }
  fill(M.begin(), M.end(), 0.); for (int j = 0; j < D; j++) M[j * R + j] = 1;
  for (int j = D - 1; j >= 0; j--) if (be[j] != 0) { double *u = &v[j * R]; for (int c = j; c < D; c++) { double *y = &M[c * R], t = 0; for (int i = j; i < R; i++) t += u[i] * y[i]; t *= be[j]; for (int i = j; i < R; i++) y[i] -= t * u[i]; } }
}

// ---- gauge.  Left frames L(prefix): NL[i][h] = sum_prefix w(prefix, h_i = h) L^T L, normalised to NL[i][0] + NL[i][1] = I.
//      Right frames R(suffix): NR[i][h] = pi_h sum_suffix w(suffix | h_i = h) R R^T, normalised to NR[i][0] + NR[i][1] = I.  (bond i = after site i)
struct Gram { Mem r; void init() { r.need((size_t)(n + 3) * 2 * DD); r.zero(); } double *M(int i, int h) { return r.p + ((size_t)2 * (i + 1) + h) * DD; } };
static double REV[2][2];                                      // REV[h][h'] = P(h_{i} = h | h_{i+1} = h') = pi_h P(h,h') / pi_h'
static V tmpK, tmpQ, tmpA;
static void sym(double *A) { for (int i = 0; i < D; i++) for (int j = 0; j < i; j++) A[i * D + j] = A[j * D + i] = .5 * (A[i * D + j] + A[j * D + i]); }

// orthonormalise site i of A as a left-canonical tensor (after a new X has been written there); LG = left Gram matrices.  Also returns nothing else: the caller has the target.
static void leftStep(Mps &A, int i, Gram &LG) {
  static V K; K.resize(DD); tmpQ.resize(2 * DD); static V L; L.resize(2 * DD);
  static V Ah; Ah.resize(2 * DD); for (int h = 0; h < 2; h++) lin2(PR[0][h], LG.M(i - 1, 0), PR[1][h], LG.M(i - 1, 1), &Ah[h * DD]);
  for (int x = 0; x < 2; x++) { lin2(MU[0][x][i], &Ah[0], MU[1][x][i], &Ah[DD], &L[x * DD]); chol(&L[x * DD]); double *X = A.M(i, x), *l = &L[x * DD];
    for (int b = 0; b < D; b++) for (int a = 0; a < D; a++) { double s = 0; for (int k = a; k < D; k++) s += l[k * D + a] * X[k * D + b]; tmpQ[b * 2 * D + x * D + a] = s; } }      // L^T X
  qr(tmpQ);
  for (int x = 0; x < 2; x++) { double *X = A.M(i, x); for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) X[a * D + b] = tmpQ[b * 2 * D + x * D + a]; ltSolve(&L[x * DD], X); }
  static V t1, t2; t1.resize(DD); t2.resize(DD);
  for (int h = 0; h < 2; h++) { double *N = LG.M(i, h); memset(N, 0, DD * 8); for (int x = 0; x < 2; x++) { transpose(A.M(i, x), t1.data(), MU[h][x][i]); mm(t1.data(), &Ah[h * DD], t2.data(), false); mm(t2.data(), A.M(i, x), N, true); } sym(N); }
}
// the same from the right for all sites; R-factors are absorbed to the left.  RG = right Gram matrices
static void rightCanon(Mps &A, Gram &RG) {
  static V L, C, t1, t2, Y; L.resize(2 * DD); C.resize(2 * DD); t1.resize(DD); t2.resize(DD); tmpQ.resize(2 * DD); Y.resize(2 * DD);
  for (int h = 0; h < 2; h++) { double *N = RG.M(A.hi, h); memset(N, 0, DD * 8); for (int a = 0; a < D; a++) N[a * D + a] = PI0[h]; }
  for (int i = A.hi; i >= A.lo; i--) {
    double *N0 = RG.M(i, 0), *N1 = RG.M(i, 1);                // K_x = sum_h mu_h(x) NR[i][h]
    if (i > A.lo) {
      for (int x = 0; x < 2; x++) { lin2(MU[0][x][i], N0, MU[1][x][i], N1, &L[x * DD]); chol(&L[x * DD]); double *X = A.M(i, x), *l = &L[x * DD];
        for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) { double s = 0; for (int k = b; k < D; k++) s += X[a * D + k] * l[k * D + b]; tmpQ[a * 2 * D + x * D + b] = s; } }        // X L
      static V Q0; Q0 = tmpQ; qr(tmpQ);
      for (int a = 0; a < D; a++) for (int c = 0; c < D; c++) { double s = 0; const double *u = &Q0[a * 2 * D], *v = &tmpQ[c * 2 * D]; for (int r = 0; r < 2 * D; r++) s += u[r] * v[r]; t1[a * D + c] = s; }
      for (int x = 0; x < 2; x++) { for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) t2[b * D + a] = tmpQ[a * 2 * D + x * D + b]; ltSolve(&L[x * DD], t2.data()); transpose(t2.data(), A.M(i, x), 1); mm(A.M(i - 1, x), t1.data(), &Y[x * DD], false); }
      memcpy(A.M(i - 1, 0), Y.data(), 2 * DD * 8);
    }
    for (int h = 0; h < 2; h++) { double *S = &C[h * DD]; memset(S, 0, DD * 8); for (int x = 0; x < 2; x++) { lin2(MU[h][x][i], RG.M(i, h), 0, RG.M(i, h), t1.data()); mm(A.M(i, x), t1.data(), t2.data(), false); static V tr; tr.resize(DD); transpose(A.M(i, x), tr.data(), 1); mm(t2.data(), tr.data(), S, true); } }
    for (int h = 0; h < 2; h++) { lin2(REV[h][0], &C[0], REV[h][1], &C[DD], RG.M(i - 1, h)); sym(RG.M(i - 1, h)); }
  }
}
// solve  sum_h mu_h(x) / pi_h  A_h X C_h = B  for x = 0, 1 by conjugate gradients, start from X (A_h = left Gram matrices before site i, C_h = RG(i)); two tasks
static int solveOne(int i, int x, const double *Ah, Gram &RG, const double *b, double *X) {
  static thread_local V R, Pd, Ap, t; R.resize(DD); Pd.resize(DD); Ap.resize(DD); t.resize(DD); int its = 0;
  auto op = [&](const double *u, double *v) { memset(v, 0, DD * 8); for (int h = 0; h < 2; h++) { mm(Ah + h * DD, u, t.data(), false); double w = MU[h][x][i] / PI0[h]; for (auto &q : t) q *= w; mm(t.data(), RG.M(i, h), v, true); } };
  op(X, Ap.data()); double bb = 0, rr = 0; for (int s = 0; s < DD; s++) { R[s] = b[s] - Ap[s]; rr += R[s] * R[s]; bb += b[s] * b[s]; } Pd = R;
  for (int k = 0; k < 60 && rr > TOL2 * bb; k++, its++) { op(Pd.data(), Ap.data()); double pa = 0; for (int s = 0; s < DD; s++) pa += Pd[s] * Ap[s]; double a = rr / pa, r2 = 0; for (int s = 0; s < DD; s++) { X[s] += a * Pd[s]; R[s] -= a * Ap[s]; r2 += R[s] * R[s]; } double be = r2 / rr; rr = r2; for (int s = 0; s < DD; s++) Pd[s] = R[s] + be * Pd[s]; }
  return its;
}
static int solve(int i, Gram &LG, Gram &RG, const double *B, Mps &A) {
  static V Ah; Ah.resize(2 * DD); for (int h = 0; h < 2; h++) lin2(PR[0][h], LG.M(i - 1, 0), PR[1][h], LG.M(i - 1, 1), &Ah[h * DD]); int k0 = 0, k1 = 0;
  #pragma omp task shared(k0, Ah) firstprivate(i, B)
  k0 = solveOne(i, 0, Ah.data(), RG, B, A.M(i, 0));
  k1 = solveOne(i, 1, Ah.data(), RG, B + DD, A.M(i, 1));
  #pragma omp taskwait
  return k0 + k1;
}
// overlap of new and old left frames, E[h] = sum_prefix w(prefix, h) L_new^T L_old; gives the starting value of the local problem
struct Overlap { V E, Old, t, u; void init() { E.assign(2 * DD, 0); Old.resize(2 * DD); t.resize(2 * DD); u.resize(DD); for (int h = 0; h < 2; h++) for (int a = 0; a < D; a++) E[h * DD + a * D + a] = PI0[h]; }
  void guess(Mps &A, int i) { memcpy(Old.data(), A.M(i, 0), 2 * DD * 8); lin2(1, &E[0], 1, &E[DD], u.data()); for (int x = 0; x < 2; x++) mm(u.data(), &Old[x * DD], A.M(i, x), false); }
  void advance(Mps &A, int i) { static V tr, z; tr.resize(DD); z.resize(DD); for (int h = 0; h < 2; h++) lin2(PR[0][h], &E[0], PR[1][h], &E[DD], &t[h * DD]); fill(E.begin(), E.end(), 0.); for (int x = 0; x < 2; x++) { transpose(A.M(i, x), tr.data(), 1); for (int h = 0; h < 2; h++) { mm(tr.data(), &t[h * DD], u.data(), false); lin2(MU[h][x][i], u.data(), 0, u.data(), z.data()); mm(z.data(), &Old[x * DD], &E[h * DD], true); } } } };
static Overlap OG, OF;
static inline void vecL(const double *v, const double *M, double w, double *r) { for (int a = 0; a < D; a++) if (v[a] != 0) for (int b = 0; b < D; b++) r[b] += w * v[a] * M[a * D + b]; }   // r += w v M
static inline void vecR(const double *M, const double *v, double w, double *r) { for (int a = 0; a < D; a++) { double t = 0; for (int b = 0; b < D; b++) t += M[a * D + b] * v[b]; r[a] += w * t; } }  // r += w M v

static Gram LF, RF, LGg, RGg;                                 // Gram matrices for f and g
static Mem ENV, CUR, TC, GT, WK, TL, TR, GG;
static inline size_t idx(int m, int j) { return ((size_t)m * (m + 1) / 2 + j) * 2; }     // channel j at bond m, 0 <= j <= m <= n; two hidden states
static long cgits; static double clk[8]; static inline double now() { return omp_get_wtime(); }

// g <- fit of S f - c0; g right-canonical on entry (RGg set), left-canonical (weight at site n) on exit.
static void fitS(Mps &f, Mps &g, double c0) {
  int nt = omp_get_max_threads(); ENV.need(idx(n + 1, 0) * DD); CUR.need((size_t)(n + 1) * 2 * DD); TC.need((size_t)nt * 2 * DD); GT.need((size_t)(n + 1) * 2 * DD); WK.need((size_t)nt * 8 * DD);
  V tail((n + 2) * D, 0); tail[1 * D] = 1; for (int j = 2; j <= n; j++) vecR(f.M(n - j + 2, 1), &tail[(j - 1) * D], 1, &tail[j * D]);      // A_{n-j+2}(1) ... A_n(1)
  double fones = 0; { V v(D, 0); v[0] = 1; for (int i = 2; i <= n; i++) { V r(D, 0); vecL(v.data(), f.M(i, 1), 1, r.data()); v = r; } fones = v[0]; }
  auto G = [&](int m, int x) { return GT.p + ((size_t)2 * m + x) * DD; };                                          // g_m(x)^T
  for (int m = 0; m <= n; m++) for (int x = 0; x < 2; x++) transpose(g.M(m, x), G(m, x), 1);
  double c1 = now();
  // environments from the right, ENV(m, j)[h] = E[ (right part of f in channel j) (right part of g)^T | h_m = h ]  : (bond of f) x (bond of g)
  #pragma omp parallel for schedule(dynamic, 1)
  for (int j = 0; j <= n; j++) { double *w = WK(omp_get_thread_num() * 8); int top = n;
    if (j) for (int h = 0; h < 2; h++) { double *e = ENV(idx(n, j) + h); memset(e, 0, DD * 8); for (int a = 0; a < D; a++) e[a * D] = tail[j * D + a]; }
    else { top = n - 1; double *y[2]; for (int h = 0; h < 2; h++) { y[h] = w + h * DD; memset(y[h], 0, DD * 8); for (int b = 0; b < D; b++) y[h][b] = MU[h][0][n] * G(n, 0)[b] + MU[h][1][n] * G(n, 1)[b]; } for (int h = 0; h < 2; h++) lin2(PR[h][0], y[0], PR[h][1], y[1], ENV(idx(n - 1, 0) + h)); }
    for (int m = top; m > j; m--) { double *y[2] = {w, w + DD}, *t = w + 2 * DD, *u = w + 3 * DD;
      for (int h = 0; h < 2; h++) for (int x = 0; x < 2; x++) { double c = MU[h][x][m]; mm(f.M(m - j + 1, x), ENV(idx(m, j) + h), t, false); for (int s = 0; s < DD; s++) u[s] = c * t[s]; mm(u, G(m, x), y[h], x); }
      for (int h = 0; h < 2; h++) lin2(PR[h][0], y[0], PR[h][1], y[1], ENV(idx(m - 1, j) + h)); } }
  clk[0] += now() - c1; c1 = now();
  // vectors for the constants: o = E[right part of g | h], S = E[(1 - 2j - c0 + f) (right part of g) | h] behind an empty prefix
  auto at = [&](V &v, int m, int h) { return &v[((size_t)2 * (m + 1) + h) * D]; };
  V o((size_t)(n + 3) * 2 * D, 0), S((size_t)(n + 3) * 2 * D, 0); for (int h = 0; h < 2; h++) { at(o, n, h)[0] = 1; at(S, n, h)[0] = 1 - 2. * (n + 1) - c0 + fones; }
  auto first = [&](int m, int h, double *e) { for (int b = 0; b < D; b++) e[b] = ENV(idx(m, m) + h)[b] + (1 - 2. * m - c0) * at(o, m, h)[b]; };              // everything behind z_m = 1 if it is the first occupied site
  for (int m = n; m >= 0; m--) { V y(2 * D, 0), s(2 * D, 0), e(D); for (int h = 0; h < 2; h++) { for (int x = 0; x < 2; x++) vecR(g.M(m, x), at(o, m, h), MU[h][x][m], &y[h * D]); first(m, h, e.data()); vecR(g.M(m, 0), at(S, m, h), MU[h][0][m], &s[h * D]); vecR(g.M(m, 1), e.data(), MU[h][1][m], &s[h * D]); }
    for (int h = 0; h < 2; h++) for (int b = 0; b < D; b++) { at(o, m - 1, h)[b] = PR[h][0] * y[b] + PR[h][1] * y[D + b]; at(S, m - 1, h)[b] = PR[h][0] * s[b] + PR[h][1] * s[D + b]; } }
  // left: zl[h] = projections of the empty prefix, ql[h] = of the finished constants, CUR(j)[h] = (bond of g) x (bond of f)
  V C(2 * DD), zl(2 * D, 0), ql(2 * D, 0); for (int h = 0; h < 2; h++) { double *N = LGg.M(-1, h); memset(N, 0, DD * 8); for (int a = 0; a < D; a++) N[a * D + a] = PI0[h]; zl[h * D] = PI0[h]; }
  OG.init();
  // LGg(-1) carries the law of h before site 0; the left Gram matrices before site m are PR^T LGg(m-1)
  #pragma omp parallel
  { int me = omp_get_thread_num(); double *t = TC(me * 2), *w = WK(me * 8);
    for (int m = 0; m <= n; m++) {
      memset(t, 0, 2 * DD * 8);
      #pragma omp for schedule(dynamic, 2)
      for (int j = 0; j < m; j++) { double *c0_ = CUR(j * 2), *c1_ = CUR(j * 2 + 1); lin2(PR[0][0], c0_, PR[1][0], c1_, w); lin2(PR[0][1], c0_, PR[1][1], c1_, w + DD); memcpy(c0_, w, 2 * DD * 8);       // left parts before site m, by the state at m
        if (j == 0 && m == n) { for (int h = 0; h < 2; h++) for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) t[x * DD + a * D] += MU[h][x][m] * CUR(h)[a * D]; continue; }
        for (int h = 0; h < 2; h++) for (int x = 0; x < 2; x++) { double c = MU[h][x][m]; mm(CUR(j * 2 + h), f.M(m - j + 1, x), w, false); for (int s = 0; s < DD; s++) w[s] *= c; mm(w, ENV(idx(m, j) + h), t + x * DD, true); } }
      #pragma omp single
      { double c2 = now(); fill(C.begin(), C.end(), 0.); for (int s = 0; s < nt; s++) { const double *u = TC(s * 2); for (int a = 0; a < 2 * DD; a++) C[a] += u[a]; }
        V zz(2 * D), qq(2 * D), e(D); for (int h = 0; h < 2; h++) for (int a = 0; a < D; a++) { zz[h * D + a] = PR[0][h] * zl[a] + PR[1][h] * zl[D + a]; qq[h * D + a] = PR[0][h] * ql[a] + PR[1][h] * ql[D + a]; }
        for (int h = 0; h < 2; h++) { first(m, h, e.data()); double u0 = MU[h][0][m], u1 = MU[h][1][m]; for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) { double c = qq[h * D + a] * at(o, m, h)[b]; C[a * D + b] += u0 * (zz[h * D + a] * at(S, m, h)[b] + c); C[DD + a * D + b] += u1 * (zz[h * D + a] * e[b] + c); } }
        OG.guess(g, m); { double c3 = now(); cgits += solve(m, LGg, RGg, C.data(), g); clk[2] += now() - c3; }
        if (m < n) { leftStep(g, m, LGg); OG.advance(g, m); for (int x = 0; x < 2; x++) transpose(g.M(m, x), G(m, x), 1);
          V z2(2 * D, 0), q2(2 * D, 0); for (int h = 0; h < 2; h++) { V k(D, 0); vecL(&zz[h * D], g.M(m, 0), MU[h][0][m], &z2[h * D]); vecL(&zz[h * D], g.M(m, 1), MU[h][1][m], k.data()); for (int x = 0; x < 2; x++) vecL(&qq[h * D], g.M(m, x), MU[h][x][m], &q2[h * D]); for (int a = 0; a < D; a++) q2[h * D + a] += (1 - 2. * m - c0) * k[a];
            double *d = CUR(m * 2 + h); memset(d, 0, DD * 8); for (int a = 0; a < D; a++) d[a * D] = k[a]; }
          zl = z2; ql = q2; } clk[3] += now() - c2; }
      if (m < n) {
        #pragma omp for schedule(dynamic, 2)
        for (int j = 0; j < m; j++) for (int h = 0; h < 2; h++) { double *c = CUR(j * 2 + h), *y = w + DD, *t1 = w + 2 * DD; for (int x = 0; x < 2; x++) { mm(c, f.M(m - j + 1, x), w, false); double u = MU[h][x][m]; for (int s = 0; s < DD; s++) t1[s] = u * w[s]; mm(G(m, x), t1, y, x); } memcpy(c, y, DD * 8); } } } }
  clk[1] += now() - c1;
}
// f <- fit of T g; f right-canonical on entry (RF set), left-canonical on exit.
static void fitT(Mps &g, Mps &f) {
  TL.need((size_t)4 * DD); TR.need((size_t)(n + 1) * 4 * DD); GG.need((size_t)(n + 1) * 4 * DD); static V w, y, C, ft; w.resize(8 * DD); y.resize(8 * DD); C.resize(2 * DD); ft.resize(2 * DD);
  auto Gm = [&](int m, int a, int b) { return GG(m * 4 + a * 2 + b); };                                              // sum_z P(z | a, b) B_m(z)
  for (int m = 0; m <= n; m++) for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) { double h = H[a + b], *d = Gm(m, a, b); const double *u = g.M(m, 0), *v = g.M(m, 1); for (int s = 0; s < DD; s++) d[s] = (1 - h) * u[s] + h * v[s]; }
  auto TRm = [&](int l, int a, int h) { return TR(l * 4 + a * 2 + h); };                                             // (bond of g) x (bond of f), given x_l = a, h_l = h: sites z_l.. and x_{l+1}..
  for (int a = 0; a < 2; a++) for (int h = 0; h < 2; h++) { double *d = TRm(n, a, h); memset(d, 0, DD * 8); for (int s = 0; s < D; s++) d[s * D] = Gm(n, a, 1)[s * D]; }
  for (int l = n; l > 2; l--) { for (int x = 0; x < 2; x++) transpose(f.M(l, x), &ft[x * DD], 1);
    #pragma omp parallel for collapse(2) schedule(static)
    for (int x = 0; x < 2; x++) for (int h = 0; h < 2; h++) { double *t = &w[(x * 2 + h) * DD]; mm(TRm(l, x, h), &ft[x * DD], t, false); double c = MU[h][x][l]; for (int s = 0; s < DD; s++) t[s] *= c; }
    #pragma omp parallel for collapse(2) schedule(static)
    for (int a = 0; a < 2; a++) for (int h = 0; h < 2; h++) { double *d = &y[(a * 2 + h) * DD]; for (int x = 0; x < 2; x++) mm(Gm(l - 1, a, x), &w[(x * 2 + h) * DD], d, x); }
    for (int a = 0; a < 2; a++) for (int h = 0; h < 2; h++) lin2(PR[h][0], &y[(a * 2) * DD], PR[h][1], &y[(a * 2 + 1) * DD], TRm(l - 1, a, h)); }
  // left: (bond of f) x (bond of g) after x_2..x_l with x_l = a and h_l = h, sites z_0..z_{l-1}
  TL.zero(); for (int h = 0; h < 2; h++) { double *d = TL(2 + h); for (int b = 0; b < D; b++) d[b] = PI0[h] * Gm(0, 0, 1)[b]; double *N = LF.M(1, h); memset(N, 0, DD * 8); for (int a = 0; a < D; a++) N[a * D + a] = PI0[h]; }      // x_1 = 1
  OF.init();
  for (int l = 2; l <= n; l++) {
    #pragma omp parallel for collapse(2) schedule(static)
    for (int x = 0; x < 2; x++) for (int h = 0; h < 2; h++) { double *t = &y[(4 + x * 2 + h) * DD]; mm(TL(h), Gm(l - 1, 0, x), t, false); mm(TL(2 + h), Gm(l - 1, 1, x), t, true); }
    for (int x = 0; x < 2; x++) for (int h = 0; h < 2; h++) lin2(PR[0][h], &y[(4 + x * 2) * DD], PR[1][h], &y[(4 + x * 2 + 1) * DD], &w[(x * 2 + h) * DD]);
    #pragma omp parallel for schedule(static)
    for (int x = 0; x < 2; x++) { double *c = &C[x * DD]; memset(c, 0, DD * 8); for (int h = 0; h < 2; h++) { double *t = &w[(x * 2 + h) * DD]; double u = MU[h][x][l]; for (int s = 0; s < DD; s++) t[s] *= u; mm(t, TRm(l, x, h), c, true); } }
    OF.guess(f, l);
    #pragma omp parallel
    #pragma omp single
    cgits += solve(l, LF, RF, C.data(), f);
    if (l < n) { leftStep(f, l, LF); OF.advance(f, l); for (int x = 0; x < 2; x++) transpose(f.M(l, x), &ft[x * DD], 1);
      #pragma omp parallel for collapse(2) schedule(static)
      for (int x = 0; x < 2; x++) for (int h = 0; h < 2; h++) mm(&ft[x * DD], &w[(x * 2 + h) * DD], TL(x * 2 + h), false); } }
}
static double mean(Mps &A) { V v(2 * D, 0); v[0] = PI0[0]; v[D] = PI0[1]; for (int i = A.lo; i <= A.hi; i++) { V u(2 * D, 0), r(2 * D, 0); for (int h = 0; h < 2; h++) for (int a = 0; a < D; a++) u[h * D + a] = PR[0][h] * v[a] + PR[1][h] * v[D + a]; for (int h = 0; h < 2; h++) for (int x = 0; x < 2; x++) vecL(&u[h * D], A.M(i, x), MU[h][x][i], &r[h * D]); v = r; } return v[0] + v[D]; }
static void save(Mps &f, Mps &g, const char *fn) { FILE *o = fopen(fn, "wb"); int h[2] = {n, D}; fwrite(h, 4, 2, o); for (Mps *A : {&f, &g}) for (int i = A->lo; i <= A->hi; i++) for (int x = 0; x < 2; x++) fwrite(A->M(i, x), 8, DD, o); fclose(o); }

int main(int argc, char **argv) {
  if (argc < 11) { puts("usage: op3 n p D steps out.bin in.bin|- r_dense r_sparse leave_dense leave_sparse [noise [alpha0 [r_near length]]]"); return 1; }
  n = atoi(argv[1]); P1 = atof(argv[2]); D = atoi(argv[3]); DD = D * D; int steps = atoi(argv[4]); const char *out = argv[5], *in = argv[6][0] == '-' ? nullptr : argv[6]; double rd = atof(argv[7]), rs = atof(argv[8]), qd = atof(argv[9]), qs = atof(argv[10]), eps = argc > 11 ? atof(argv[11]) : 1e-6, rn = argc > 13 ? atof(argv[13]) : rd, ell = argc > 14 ? atof(argv[14]) : 20; if (D % 12) return 1;
  H[0] = 0; H[1] = P1; H[2] = P1 * (2 - P1); PR[0][0] = 1 - qd; PR[0][1] = qd; PR[1][0] = qs; PR[1][1] = 1 - qs; PI0[0] = qs / (qd + qs); PI0[1] = qd / (qd + qs); for (int h = 0; h < 2; h++) for (int k = 0; k < 2; k++) REV[h][k] = PI0[h] * PR[h][k] / PI0[k];
  for (int h = 0; h < 2; h++) for (int x = 0; x < 2; x++) MU[h][x].assign(n + 2, 0); for (int i = 0; i <= n + 1; i++) { double s = max(0, i - 2) / ell, r = rd + (rn - rd) / (1 + s * s); MU[0][1][i] = r; MU[0][0][i] = 1 - r; MU[1][1][i] = rs; MU[1][0][i] = 1 - rs; }
  Mps f, g; f.init(2, n); g.init(0, n); LF.init(); RF.init(); LGg.init(); RGg.init();
  if (in) { FILE *q = fopen(in, "rb"); int h[2]; if (!q || fread(h, 4, 2, q) != 2) return 1; int n0 = h[0], D0 = h[1], m = min(D, D0); V b(2 * D0 * D0); for (Mps *A : {&f, &g}) for (int i = A->lo; i <= n0; i++) { if (fread(b.data(), 8, b.size(), q) != b.size()) return 1; if (i <= n) for (int x = 0; x < 2; x++) for (int a = 0; a < m; a++) for (int c = 0; c < m; c++) A->M(i, x)[a * D + c] = b[x * D0 * D0 + a * D0 + c]; } fclose(q); for (Mps *A : {&f, &g}) for (int i = n0 + 1; i <= n; i++) for (int x = 0; x < 2; x++) A->M(i, x)[0] = 1; }
  else { for (Mps *A : {&f, &g}) for (int i = A->lo; i <= n; i++) for (int x = 0; x < 2; x++) A->M(i, x)[0] = i == A->lo ? 1e-3 : 1; }
  { unsigned long long r = 88172645463325252ULL; auto u = [&]() { r ^= r << 13; r ^= r >> 7; r ^= r << 17; return (double)(r >> 11) / 9007199254740992.; }; for (Mps *A : {&f, &g}) for (int i = A->lo; i <= n; i++) for (int x = 0; x < 2; x++) for (int a = 0; a < DD; a++) A->M(i, x)[a] += eps * sqrt(-2 * log(u() + 1e-300)) * cos(6.283185307179586 * u()); }
  rightCanon(f, RF); rightCanon(g, RGg); double t0 = omp_get_wtime(), al = argc > 12 ? atof(argv[12]) : 0, prev = 0; int rep = max(1, steps / 12); double m0 = mean(f); long c0 = 0;
  if (getenv("GONLY")) {                                       // f fixed, only g is fitted (g may then use larger matrices than f)
    for (int it = 1; it <= steps; it++) { fitS(f, g, al); rightCanon(g, RGg); printf("  g sweep %d  mean of g %.9f  %.0f s\n", it, mean(g), omp_get_wtime() - t0); fflush(stdout); }
    save(f, g, out); return 0; }
  for (int it = 1; it <= steps; it++) { fitS(f, g, al); double c4 = now(); rightCanon(g, RGg); clk[4] += now() - c4; c4 = now(); fitT(g, f); clk[5] += now() - c4; c4 = now(); rightCanon(f, RF); clk[4] += now() - c4; double m1 = mean(f); al += .5 * (m1 - m0); m0 = m1;
    if (it % rep == 0 || it == steps) { printf("  step %d  alpha %.7f (change %.1e)  CG/site %.1f  %.0f s\n", it, al, al - prev, (cgits - c0) / (4. * n * (it % rep == 0 ? rep : it % rep)), omp_get_wtime() - t0); if (getenv("OPTIME")) printf("    per step: environments %.3f, forward %.3f (local solves %.3f, serial part %.3f), right gauge %.3f, fit T %.3f\n", clk[0] / it, clk[1] / it, clk[2] / it, clk[3] / it, clk[4] / it, clk[5] / it); fflush(stdout); prev = al; c0 = cgits; save(f, g, out); } }
}
