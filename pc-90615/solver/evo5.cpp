// Low-rank solver for the drift equation of the window process (floating point; not part of the proof).
//
//   df/dt = L f + lambda - k(x) - alpha ,   f(x_2..x_n) = e_0 A_2(x_2) ... A_n(x_n) e_0 ,  matrices of fixed size D
//
// Time stepping: first-order stabilised Runge-Kutta (Chebyshev) steps with `stages` stages.  After every stage the exact image, a sum
// of about n matrix products, is projected back to matrix size D by one sweep of alternating least squares in a weighted norm
// (weight rho_i for x_i = 1, 1 - rho_i for x_i = 0; rho_i goes from rho_near at the edge to rho_far far away, or is read from a file: @file).
//
// usage: evo5 n lambda D dt steps out.bin in.bin|- stages rho_near alpha0 rho_far length [noise]        (D must be a multiple of 12)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <immintrin.h>
#include <omp.h>
using namespace std;

static int n, D, DD;                          // window size, matrix size, D*D
static double lam;
static vector<double> W0, W1;                 // square roots of the weights at site i
static inline double wt(int i, int x) { return x ? W1[i] : W0[i]; }

struct Mem {                                  // 64-byte aligned storage
  double *p = nullptr; size_t m = 0;
  void need(size_t k) { if (k > m) { free(p); p = (double *)aligned_alloc(64, (k * 8 + 63) / 64 * 64); m = k; } }
  void zero() { memset(p, 0, m * 8); }
  double *operator()(size_t k) { return p + k * DD; }
};

// ---- C(p x r) (+)= A(p x q) B(q x r), row-major; p multiple of 4, r multiple of 12
static inline void kernel(int q, const double *a, int lda, const double *b, int ldb, double *c, int ldc, bool add) {
  __m256d s[4][3];
  for (int i = 0; i < 4; i++) for (int j = 0; j < 3; j++) s[i][j] = _mm256_setzero_pd();
  for (int k = 0; k < q; k++) {
    __m256d b0 = _mm256_loadu_pd(b + k * ldb), b1 = _mm256_loadu_pd(b + k * ldb + 4), b2 = _mm256_loadu_pd(b + k * ldb + 8);
    __m256d t = _mm256_broadcast_sd(a + k);
    s[0][0] = _mm256_fmadd_pd(t, b0, s[0][0]); s[0][1] = _mm256_fmadd_pd(t, b1, s[0][1]); s[0][2] = _mm256_fmadd_pd(t, b2, s[0][2]);
    t = _mm256_broadcast_sd(a + lda + k);
    s[1][0] = _mm256_fmadd_pd(t, b0, s[1][0]); s[1][1] = _mm256_fmadd_pd(t, b1, s[1][1]); s[1][2] = _mm256_fmadd_pd(t, b2, s[1][2]);
    t = _mm256_broadcast_sd(a + 2 * lda + k);
    s[2][0] = _mm256_fmadd_pd(t, b0, s[2][0]); s[2][1] = _mm256_fmadd_pd(t, b1, s[2][1]); s[2][2] = _mm256_fmadd_pd(t, b2, s[2][2]);
    t = _mm256_broadcast_sd(a + 3 * lda + k);
    s[3][0] = _mm256_fmadd_pd(t, b0, s[3][0]); s[3][1] = _mm256_fmadd_pd(t, b1, s[3][1]); s[3][2] = _mm256_fmadd_pd(t, b2, s[3][2]);
  }
  for (int i = 0; i < 4; i++) for (int j = 0; j < 3; j++) {
    double *d = c + i * ldc + 4 * j;
    _mm256_storeu_pd(d, add ? _mm256_add_pd(_mm256_loadu_pd(d), s[i][j]) : s[i][j]);
  }
}
static void gemm(int p, int q, int r, const double *a, int lda, const double *b, int ldb, double *c, int ldc, bool add) {
  for (int j = 0; j < r; j += 12) for (int i = 0; i < p; i += 4) kernel(q, a + i * lda, lda, b + j, ldb, c + i * ldc + j, ldc, add);
}

// ---- matrix products: for every core three layouts are kept
struct Mps {
  Mem r, c;                                   // r: rows (x,a), columns b (2D x D);  c: rows a, columns (x,b) (D x 2D)
  void init() { r.need((size_t)(n + 2) * 2 * DD); c.need((size_t)(n + 2) * 2 * DD); r.zero(); c.zero(); }
  double &at(int i, int x, int a, int b) { return r.p[(size_t)(2 * i + x) * DD + a * D + b]; }
  double *R(int i) { return r.p + (size_t)2 * i * DD; }
  double *C(int i) { return c.p + (size_t)2 * i * DD; }
  void sync(int i) { double *s = R(i), *d = C(i); for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) memcpy(d + a * 2 * D + x * D, s + (x * D + a) * D, D * 8); }
};
static void unweighted(Mps &A, Mps &U) {      // cores of A carry the weights; U = the function values
  for (int i = 2; i <= n; i++) { for (int x = 0; x < 2; x++) { double w = 1 / wt(i, x); double *s = A.R(i) + x * DD, *d = U.R(i) + x * DD; for (int q = 0; q < DD; q++) d[q] = w * s[q]; } U.sync(i); }
}

// ---- Householder orthonormalisation of the columns of M (2D x D, column-major, column length 2D)
static void orthonormalise(vector<double> &M) {
  int R = 2 * D; static thread_local vector<double> V, beta; V.assign(R * D, 0); beta.assign(D, 0);
  for (int j = 0; j < D; j++) {
    double *x = &M[j * R], s = 0; for (int i = j; i < R; i++) s += x[i] * x[i];
    double *v = &V[j * R]; if (s == 0) { beta[j] = 0; continue; }
    double al = x[j] > 0 ? -sqrt(s) : sqrt(s); for (int i = j; i < R; i++) v[i] = x[i]; v[j] -= al; double vv = s - 2 * al * x[j] + al * al; beta[j] = vv > 0 ? 2 / vv : 0;
    for (int c = j; c < D; c++) { double *y = &M[c * R], t = 0; for (int i = j; i < R; i++) t += v[i] * y[i]; t *= beta[j]; for (int i = j; i < R; i++) y[i] -= t * v[i]; }
  }
  fill(M.begin(), M.end(), 0.0); for (int j = 0; j < D; j++) M[j * R + j] = 1;
  for (int j = D - 1; j >= 0; j--) if (beta[j] != 0) { double *v = &V[j * R]; for (int c = j; c < D; c++) { double *y = &M[c * R], t = 0; for (int i = j; i < R; i++) t += v[i] * y[i]; t *= beta[j]; for (int i = j; i < R; i++) y[i] -= t * v[i]; } }
}

// ---- one stage:  g = projection of  cA f + tau (L f + lambda - k - alpha) + cY y
static Mem ENV, CUR, BUF, SP, SPC, SPM, WK, TC, GT;   // environments of the shifted channels k: stored for all bonds / at the current bond; work space
static inline size_t idx(int i, int k) { return (size_t)(i - 1) * (i - 2) / 2 + (k - 1); }   // bond i, 1 <= k <= i-1
enum { ADV = 0, YY = 1, LOC = 2, NSP = 6 };   // special channels: advance, previous stage, four local ones
static inline size_t sp(int i, int s) { return (size_t)i * NSP + s; }

static void scaledT(Mps &g, int i, double *t) { // t(x) = w_x g_i(x)^T
  for (int x = 0; x < 2; x++) { double w = wt(i, x); const double *s = g.R(i) + x * DD; double *d = t + x * DD; for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) d[b * D + a] = w * s[a * D + b]; }
}
static inline void lin(double *d, double a, const double *x, double b, const double *y) { for (int q = 0; q < DD; q++) d[q] = a * x[q] + b * y[q]; }
static inline void addm(double *d, double a, const double *x) { for (int q = 0; q < DD; q++) d[q] += a * x[q]; }

// local channel, from the right: K_u(x) = sum_{v,y} w(u,v,x,y) U_i(y) RT_v ;  K: 4 blocks (u) of 2 D x D matrices
static void locRight(Mps &U, int i, const double *RT, double *K, double *tmp) {
  for (int v = 0; v < 4; v++) gemm(2 * D, D, D, U.R(i), D, RT + v * DD, D, tmp + v * 2 * DD, D, false);
  auto T = [&](int v, int y) { return tmp + (v * 2 + y) * DD; }; auto O = [&](int u, int x) { return K + (u * 2 + x) * DD; }; double bc = lam * ((i == 2) + (i == n));
  memcpy(O(3, 0), T(3, 0), 2 * DD * 8);
  memset(O(2, 0), 0, DD * 8); lin(O(2, 1), lam, T(3, 1), 0, T(3, 1));
  lin(O(1, 0), lam, T(3, 1), -lam, T(3, 0)); memset(O(1, 1), 0, DD * 8);
  double *a = O(0, 0), *b = O(0, 1); const double *t00 = T(0, 0), *t01 = T(0, 1), *t11 = T(1, 1), *t20 = T(2, 0), *t21 = T(2, 1), *t30 = T(3, 0), *t31 = T(3, 1);
  for (int q = 0; q < DD; q++) { a[q] = t00[q] + t21[q] - t20[q] + bc * (t31[q] - t30[q]); b[q] = t01[q] + t11[q] + t30[q] - t31[q]; }
}
// local channel, from the left: M_v(x) = sum_{u,y} w(u,v,x,y) L_u U_i(y);  M: 4 blocks of D x 2D
static void locLeft(Mps &U, int i, const double *L, double *M, double *tmp) {
  for (int u = 0; u < 4; u++) gemm(D, D, 2 * D, L + u * DD, D, U.C(i), 2 * D, tmp + u * 2 * DD, 2 * D, false);
  double bc = lam * ((i == 2) + (i == n)); int E = 2 * D;
  for (int a = 0; a < D; a++) { const double *p0 = tmp + a * E, *p1 = tmp + 2 * DD + a * E, *p2 = tmp + 4 * DD + a * E, *p3 = tmp + 6 * DD + a * E; double *m0 = M + a * E, *m1 = M + 2 * DD + a * E, *m2 = M + 4 * DD + a * E, *m3 = M + 6 * DD + a * E;
    for (int b = 0; b < D; b++) { double y0 = p0[b], y1 = p0[D + b]; m0[b] = y0; m0[D + b] = y1; m1[b] = 0; m1[D + b] = y1; m2[b] = y1 - y0; m2[D + b] = 0;
      m3[b] = p3[b] + bc * (y1 - y0) + lam * (p1[D + b] - p1[b]); m3[D + b] = p3[D + b] + y0 - y1 + lam * p2[D + b]; } }
}


static void stage(Mps &A, Mps &g, double tau, double al, int dir, double cA, Mps *Yw, double cY) {
  static Mps U, Y; static bool first = true; if (first) { U.init(); Y.init(); first = false; }
  unweighted(A, U); if (Yw) unweighted(*Yw, Y);
  const int nt = omp_get_max_threads(), E = 2 * D; const size_t tri = (size_t)n * (n - 1) / 2;
  ENV.need(tri * DD); CUR.need((size_t)(n + 1) * DD); BUF.need((size_t)(n + 1) * 2 * DD); SP.need((size_t)(n + 1) * NSP * DD); SPC.need((size_t)NSP * DD);
  SPM.need((size_t)12 * DD); WK.need((size_t)nt * 24 * DD); TC.need((size_t)nt * 2 * DD); GT.need((size_t)(n + 2) * 2 * DD);
  double *const MA = SPM(0), *const MY = SPM(2), *const ML = SPM(4);
  typedef vector<vector<double>> VV; vector<double> zero(D, 0); VV tail(n, zero), z(n + 1, zero), q(n + 1, zero), S(n + 1, zero), o(n + 1, zero);
  tail[0][0] = 1; for (int k = 1; k < n; k++) { const double *M = U.R(n - k + 1) + DD; for (int a = 0; a < D; a++) { double t = 0; for (int b = 0; b < D; b++) t += M[a * D + b] * tail[k - 1][b]; tail[k][a] = t; } }
  z[1][0] = 1; o[n][0] = 1; S[n][0] = tau * (tail[n - 1][0] + lam - al - n);
  auto cst = [&](int i) { return tau * (lam - al - (i - 1)); };                       // constant for the states with first occupied site i (k = i-1)
  auto G = [&](int i, int x) { return GT.p + ((size_t)2 * i + x) * DD; };             // w_x g_i(x)^T
  auto endRT = [&](double *d, int s) { memset(d, 0, DD * 8); if (s == ADV || s == YY) d[0] = 1; if (s == LOC) d[0] = cA - tau * (lam + 1); if (s == LOC + 3) d[0] = tau; };
  auto startL = [&](double *d, int s) { memset(d, 0, DD * 8); if (s == ADV) for (int b = 0; b < D; b++) d[b] = lam * tau * U.R(2)[DD + b]; if (s == YY) d[0] = Yw ? cY : 0; if (s == LOC) d[0] = 1; };
  auto toLeft = [&](const double *M, const double *v, vector<double> &r) { for (int b = 0; b < D; b++) if (v[b] != 0) for (int a = 0; a < D; a++) r[a] += M[b * D + a] * v[b]; };          // r += M^T v   (bond i -> i-1)
  auto toRight = [&](const double *M, const double *v, vector<double> &r, double f) { for (int b = 0; b < D; b++) { double t = 0; for (int a = 0; a < D; a++) t += M[b * D + a] * v[a]; r[b] += f * t; } };   // r += f M v   (bond i-1 -> i)
  // contraction helpers: right environments RT are (target bond) x (g bond), left environments L are (g bond) x (target bond)
  auto pullR = [&](const double *N, int i, double *d) { gemm(D, D, D, N, D, G(i, 0), D, d, D, false); gemm(D, D, D, N + DD, D, G(i, 1), D, d, D, true); };          // d = sum_x N(x) G(i,x)
  auto pushL = [&](const double *M, int i, double *d) { gemm(D, D, D, G(i, 0), D, M, E, d, D, false); gemm(D, D, D, G(i, 1), D, M + D, E, d, D, true); };           // d = sum_x G(i,x) M(x)
  vector<double> Cc(2 * DD), Q(2 * DD);
  auto finish = [&](int i) {                                                           // new core g_i from C(x), scaled by the weights
    for (int x = 0; x < 2; x++) { double w = wt(i, x); for (int a = 0; a < DD; a++) Cc[x * DD + a] *= w; } double *d = g.R(i);
    if ((dir > 0 && i == n) || (dir < 0 && i == 2)) memcpy(d, Cc.data(), 2 * DD * 8);
    else { for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) { double v = Cc[x * DD + a * D + b]; if (dir > 0) Q[b * E + x * D + a] = v; else Q[a * E + x * D + b] = v; }
      orthonormalise(Q); for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) d[x * DD + a * D + b] = dir > 0 ? Q[b * E + x * D + a] : Q[a * E + x * D + b]; }
    scaledT(g, i, G(i, 0)); };
  auto edgeTerm = [&](int i, const double *row, vector<double> &e) { double c = cst(i); for (int b = 0; b < D; b++) e[b] = row[b] + c * o[i][b]; };       // everything behind the first occupied site i
  auto trivial = [&](int i, const vector<double> &e) { for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) { double c = q[i - 1][a] * o[i][b]; Cc[a * D + b] += z[i - 1][a] * S[i][b] + c; Cc[DD + a * D + b] += z[i - 1][a] * e[b] + c; } };
  for (int i = 2; i <= n; i++) scaledT(A, i, G(i, 0));
  if (dir > 0) {
    #pragma omp parallel
    { double *w = WK(omp_get_thread_num() * 24);
      #pragma omp for schedule(dynamic, 1)
      for (int k = -2; k < n; k++) {                                                   // all environments from the right, frames = A
        if (k == -2) { for (int v = 0; v < 4; v++) endRT(SP(sp(n, LOC + v)), LOC + v); for (int i = n; i >= 3; i--) { locRight(U, i, SP(sp(i, LOC)), w, w + 8 * DD); for (int u = 0; u < 4; u++) pullR(w + 2 * u * DD, i, SP(sp(i - 1, LOC + u))); } }
        else if (k == -1) { endRT(SP(sp(n, ADV)), ADV); double *d = SP(sp(n - 1, ADV)); memset(d, 0, DD * 8); for (int a = 0; a < D; a++) d[a] = G(n, 0)[a] + G(n, 1)[a]; for (int i = n - 1; i >= 3; i--) { gemm(E, D, D, U.R(i + 1), D, SP(sp(i, ADV)), D, w, D, false); pullR(w, i, SP(sp(i - 1, ADV))); } }
        else if (k == 0) { if (Yw) { endRT(SP(sp(n, YY)), YY); for (int i = n; i >= 3; i--) { gemm(E, D, D, Y.R(i), D, SP(sp(i, YY)), D, w, D, false); pullR(w, i, SP(sp(i - 1, YY))); } } }
        else { double *e = ENV(idx(n, k)); memset(e, 0, DD * 8); for (int a = 0; a < D; a++) e[a * D] = tau * tail[k][a]; for (int i = n; i >= k + 2; i--) { gemm(E, D, D, U.R(i - k), D, ENV(idx(i, k)), D, w, D, false); pullR(w, i, ENV(idx(i - 1, k))); } } } }
    vector<double> e(D); for (int i = n; i >= 3; i--) { edgeTerm(i, ENV(idx(i, i - 1)), e); toLeft(G(i, 0), S[i].data(), S[i - 1]); toLeft(G(i, 1), e.data(), S[i - 1]); toLeft(G(i, 0), o[i].data(), o[i - 1]); toLeft(G(i, 1), o[i].data(), o[i - 1]); }
    for (int s = 0; s < NSP; s++) startL(SPC(s), s);
    #pragma omp parallel
    { int me = omp_get_thread_num(); double *w = WK(me * 24), *C = TC(me * 2);
      for (int i = 2; i <= n; i++) {
        memset(C, 0, 2 * DD * 8);
        #pragma omp for schedule(dynamic, 2)
        for (int k = -2; k <= i - 2; k++) {
          auto add = [&](const double *M, const double *RT) { for (int x = 0; x < 2; x++) gemm(D, D, D, M + x * D, E, RT, D, C + x * DD, D, true); };
          if (k == -2) { locLeft(U, i, SPC(LOC), ML, w); for (int v = 0; v < 4; v++) add(ML + 2 * v * DD, SP(sp(i, LOC + v))); }
          else if (k == -1) { if (i < n) { gemm(D, D, E, SPC(ADV), D, U.C(i + 1), E, MA, E, false); add(MA, SP(sp(i, ADV))); } else for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) C[x * DD + a * D] += SPC(ADV)[a * D]; }
          else if (k == 0) { if (Yw) { gemm(D, D, E, SPC(YY), D, Y.C(i), E, MY, E, false); add(MY, SP(sp(i, YY))); } }
          else { double *M = BUF(k * 2); gemm(D, D, E, CUR(k), D, U.C(i - k), E, M, E, false); add(M, ENV(idx(i, k))); } }
        #pragma omp single
        { fill(Cc.begin(), Cc.end(), 0.0); for (int t = 0; t < nt; t++) { const double *s = TC(t * 2); for (int a = 0; a < 2 * DD; a++) Cc[a] += s[a]; } vector<double> e(D); edgeTerm(i, ENV(idx(i, i - 1)), e); trivial(i, e); finish(i);
          if (i < n) { toRight(G(i, 0), z[i - 1].data(), z[i], 1); vector<double> h(D, 0); toRight(G(i, 1), z[i - 1].data(), h, 1); double *d = CUR(i - 1); memset(d, 0, DD * 8); for (int a = 0; a < D; a++) { d[a * D] = h[a]; q[i][a] += cst(i) * h[a]; } toRight(G(i, 0), q[i - 1].data(), q[i], 1); toRight(G(i, 1), q[i - 1].data(), q[i], 1); } }
        if (i < n) {
          #pragma omp for schedule(dynamic, 2)
          for (int k = -6; k <= i - 2; k++) { if (k <= -3) pushL(ML + 2 * (k + 6) * DD, i, SPC(LOC + k + 6)); else if (k == -2) pushL(MA, i, SPC(ADV)); else if (k == -1) { if (Yw) pushL(MY, i, SPC(YY)); } else if (k >= 1) pushL(BUF(k * 2), i, CUR(k)); } } } }
  } else {
    for (int i = 2; i < n; i++) { toRight(G(i, 0), z[i - 1].data(), z[i], 1); vector<double> h(D, 0); toRight(G(i, 1), z[i - 1].data(), h, 1); double *d = ENV(idx(i, i - 1)); memset(d, 0, DD * 8); for (int a = 0; a < D; a++) { d[a * D] = h[a]; q[i][a] += cst(i) * h[a]; } toRight(G(i, 0), q[i - 1].data(), q[i], 1); toRight(G(i, 1), q[i - 1].data(), q[i], 1); }
    #pragma omp parallel
    { double *w = WK(omp_get_thread_num() * 24);
      #pragma omp for schedule(dynamic, 1)
      for (int k = -2; k < n - 2; k++) {                                               // all environments from the left, frames = A
        if (k == -2) { for (int v = 0; v < 4; v++) startL(SP(sp(1, LOC + v)), LOC + v); for (int i = 2; i < n; i++) { locLeft(U, i, SP(sp(i - 1, LOC)), w, w + 8 * DD); for (int v = 0; v < 4; v++) pushL(w + 2 * v * DD, i, SP(sp(i, LOC + v))); } }
        else if (k == -1) { startL(SP(sp(1, ADV)), ADV); for (int i = 2; i < n; i++) { gemm(D, D, E, SP(sp(i - 1, ADV)), D, U.C(i + 1), E, w, E, false); pushL(w, i, SP(sp(i, ADV))); } }
        else if (k == 0) { if (Yw) { startL(SP(sp(1, YY)), YY); for (int i = 2; i < n; i++) { gemm(D, D, E, SP(sp(i - 1, YY)), D, Y.C(i), E, w, E, false); pushL(w, i, SP(sp(i, YY))); } } }
        else for (int i = k + 2; i < n; i++) { gemm(D, D, E, ENV(idx(i - 1, k)), D, U.C(i - k), E, w, E, false); pushL(w, i, ENV(idx(i, k))); } } }
    for (int s = 0; s < NSP; s++) endRT(SPC(s), s);
    for (int k = 1; k < n; k++) { double *d = CUR(k); memset(d, 0, DD * 8); for (int a = 0; a < D; a++) d[a * D] = tau * tail[k][a]; }
    #pragma omp parallel
    { int me = omp_get_thread_num(); double *w = WK(me * 24), *C = TC(me * 2);
      for (int i = n; i >= 2; i--) {
        memset(C, 0, 2 * DD * 8);
        #pragma omp for schedule(dynamic, 2)
        for (int k = -2; k <= i - 2; k++) {
          auto add = [&](const double *L, const double *N) { for (int x = 0; x < 2; x++) gemm(D, D, D, L, D, N + x * DD, D, C + x * DD, D, true); };
          if (k == -2) { locRight(U, i, SPC(LOC), ML, w); for (int u = 0; u < 4; u++) add(SP(sp(i - 1, LOC + u)), ML + 2 * u * DD); }
          else if (k == -1) { if (i < n) { gemm(E, D, D, U.R(i + 1), D, SPC(ADV), D, MA, D, false); add(SP(sp(i - 1, ADV)), MA); } else { memset(MA, 0, 2 * DD * 8); MA[0] = MA[DD] = 1; const double *L = SP(sp(i - 1, ADV)); for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) C[x * DD + a * D] += L[a * D]; } }
          else if (k == 0) { if (Yw) { gemm(E, D, D, Y.R(i), D, SPC(YY), D, MY, D, false); add(SP(sp(i - 1, YY)), MY); } }
          else { double *N = BUF(k * 2); gemm(E, D, D, U.R(i - k), D, CUR(k), D, N, D, false); add(ENV(idx(i - 1, k)), N); } }
        #pragma omp single
        { fill(Cc.begin(), Cc.end(), 0.0); for (int t = 0; t < nt; t++) { const double *s = TC(t * 2); for (int a = 0; a < 2 * DD; a++) Cc[a] += s[a]; } vector<double> e(D); edgeTerm(i, CUR(i - 1), e); trivial(i, e); finish(i);
          if (i > 2) { toLeft(G(i, 0), S[i].data(), S[i - 1]); toLeft(G(i, 1), e.data(), S[i - 1]); toLeft(G(i, 0), o[i].data(), o[i - 1]); toLeft(G(i, 1), o[i].data(), o[i - 1]); } }
        if (i > 2) {
          #pragma omp for schedule(dynamic, 2)
          for (int k = -6; k <= i - 2; k++) { if (k <= -3) pullR(ML + 2 * (k + 6) * DD, i, SPC(LOC + k + 6)); else if (k == -2) pullR(MA, i, SPC(ADV)); else if (k == -1) { if (Yw) pullR(MY, i, SPC(YY)); } else if (k >= 1) pullR(BUF(k * 2), i, CUR(k)); } } } }
  }
}

static double mean(Mps &A) { vector<double> v(D, 0); v[0] = 1; for (int i = 2; i <= n; i++) { vector<double> w(D, 0); for (int a = 0; a < D; a++) if (v[a] != 0) for (int b = 0; b < D; b++) w[b] += v[a] * (W0[i] * A.at(i, 0, a, b) + W1[i] * A.at(i, 1, a, b)); v = w; } return v[0]; }
static void save(Mps &A, const char *fn) { FILE *f = fopen(fn, "wb"); int h[2] = {n, D}; fwrite(h, 4, 2, f); vector<double> t(DD); for (int i = 2; i <= n; i++) for (int x = 0; x < 2; x++) { for (int a = 0; a < DD; a++) t[a] = A.R(i)[x * DD + a] / wt(i, x); fwrite(t.data(), 8, DD, f); } fclose(f); }
static void copy(Mps &a, Mps &b) { memcpy(b.r.p, a.r.p, (size_t)(n + 2) * 2 * DD * 8); }

int main(int argc, char **argv) {
  if (argc < 9) { puts("usage: evo5 n lambda D dt steps out.bin in.bin|- stages rho_near alpha0 rho_far length [noise]"); return 1; }
  n = atoi(argv[1]); lam = atof(argv[2]); D = atoi(argv[3]); DD = D * D; double dt = atof(argv[4]); int steps = atoi(argv[5]); const char *out = argv[6], *in = argv[7][0] == '-' ? nullptr : argv[7]; int ns = atoi(argv[8]);
  double rho0 = argc > 9 ? atof(argv[9]) : .35, al = argc > 10 ? atof(argv[10]) : 0, rho1 = argc > 11 ? atof(argv[11]) : rho0, ell = argc > 12 ? atof(argv[12]) : 20; if (D % 12) { puts("D must be a multiple of 12"); return 1; }
  vector<double> prof; if (argc > 9 && argv[9][0] == '@') { FILE *f = fopen(argv[9] + 1, "r"); double v; prof.push_back(0); while (f && fscanf(f, "%lf", &v) == 1) prof.push_back(v); if ((int)prof.size() <= n) return 1; fclose(f); }      // weights rho_i from a file
  W0.assign(n + 2, 1); W1 = W0; for (int i = 2; i <= n; i++) { double r = prof.empty() ? rho1 + (rho0 - rho1) / (1 + ((i - 2) / ell) * ((i - 2) / ell)) : prof[i]; W0[i] = sqrt(1 - r); W1[i] = sqrt(r); }
  Mps A, B, C0; A.init(); B.init(); C0.init();
  if (in) { FILE *f = fopen(in, "rb"); int h[2]; if (!f || fread(h, 4, 2, f) != 2) return 1; int D0 = h[1], m = min(D, D0); vector<double> b(2 * D0 * D0); for (int i = 2; i <= n; i++) { if (i <= h[0]) { if (fread(b.data(), 8, b.size(), f) != b.size()) return 1; for (int x = 0; x < 2; x++) for (int a = 0; a < m; a++) for (int c = 0; c < m; c++) A.at(i, x, a, c) = b[x * D0 * D0 + a * D0 + c] * wt(i, x); } else for (int x = 0; x < 2; x++) A.at(i, x, 0, 0) = wt(i, x); } fclose(f); }
  else for (int i = 2; i <= n; i++) for (int x = 0; x < 2; x++) A.at(i, x, 0, 0) = (i == 2 ? 1e-3 : 1.) * wt(i, x);
  // a small random perturbation lets the fits find directions that the start does not contain
  { double eps = argc > 13 ? atof(argv[13]) : 1e-6; unsigned long long r = 88172645463325252ULL; auto u = [&]() { r ^= r << 13; r ^= r >> 7; r ^= r << 17; return (double)(r >> 11) / 9007199254740992.0; };
    for (int i = 2; i <= n; i++) for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int c = 0; c < D; c++) A.at(i, x, a, c) += eps * wt(i, x) * sqrt(-2 * log(u() + 1e-300)) * cos(6.283185307179586 * u()); }
  // right-canonical form: g_i(x)[a,b] orthonormal rows; the first stage runs from left to right
  { vector<double> Q(2 * DD), Q0, R(DD), t(2 * DD); for (int i = n; i > 2; i--) { for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) Q[a * 2 * D + x * D + b] = A.at(i, x, a, b); Q0 = Q; orthonormalise(Q); for (int a = 0; a < D; a++) for (int c = 0; c < D; c++) { double s = 0; for (int r = 0; r < 2 * D; r++) s += Q0[a * 2 * D + r] * Q[c * 2 * D + r]; R[a * D + c] = s; }
      for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) A.at(i, x, a, b) = Q[a * 2 * D + x * D + b]; for (int x = 0; x < 2; x++) for (int a = 0; a < D; a++) for (int c = 0; c < D; c++) { double s = 0; for (int b = 0; b < D; b++) s += A.at(i - 1, x, a, b) * R[b * D + c]; t[x * DD + a * D + c] = s; } memcpy(A.R(i - 1), t.data(), 2 * DD * 8); } }
  vector<double> T(ns + 1), dT(ns + 1), b(ns + 1); double w0 = 1 + .15 / (ns * ns); T[0] = 1; T[1] = w0; dT[0] = 0; dT[1] = 1; for (int j = 2; j <= ns; j++) { T[j] = 2 * w0 * T[j - 1] - T[j - 2]; dT[j] = 2 * T[j - 1] + 2 * w0 * dT[j - 1] - dT[j - 2]; } double w1 = T[ns] / dT[ns]; for (int j = 0; j <= ns; j++) b[j] = 1 / T[j];
  printf("n %d lambda %g D %d stages %d, largest stable dt about %.3f\n", n, lam, D, ns, (w0 + 1) / w1 / (2 * (2.1 * (n - 1) + lam + 1)));
  double t0 = omp_get_wtime(), m0 = mean(A), prev = 0; int dir = 1, rep = max(1, steps / 10);
  for (int it = 1; it <= steps; it++) {
    copy(A, C0);                                                                       // y_{j-2}
    for (int j = 1; j <= ns; j++) { if (j == 1) stage(A, B, w1 / w0 * dt, al, dir, 1, nullptr, 0); else stage(A, B, 2 * w1 * b[j] / b[j - 1] * dt, al, dir, 2 * w0 * b[j] / b[j - 1], &C0, -b[j] / b[j - 2]); dir = -dir; copy(A, C0); copy(B, A); }
    double m1 = mean(A); al += .5 * (m1 - m0) / dt; m0 = m1;
    if (it % rep == 0) { printf("  step %d  T %.1f  alpha %.7f (change %.1e)  mean f %.4f  %.0f s\n", it, it * dt, al, al - prev, m1, omp_get_wtime() - t0); fflush(stdout); prev = al; save(A, out); } }
  save(A, out); return 0;
}
