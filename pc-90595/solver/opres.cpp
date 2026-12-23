// Errors of the two inequalities of a solution of op.cpp at many test states (floating point; not part of the proof).
//   (a) S f(z) - g(z) over words z in {0,1}^(n+1),   (b) T g(x) - f(x) over windows x in {0,1}^(n-1);  the drift of the edge is at most max(a) + max(b).
// usage: opres file.bin p [states per density] [greedy starts]
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
#include <functional>
#include <omp.h>
using namespace std;
static int n, D; static double p, H[3]; static vector<double> A, B, GG; typedef vector<signed char> St;
static const double *FA(int i, int x) { return &A[((size_t)2 * i + x) * D * D]; }
static const double *GB(int m, int z) { return &B[((size_t)2 * m + z) * D * D]; }
static const double *GM(int m, int a, int b) { return &GG[((size_t)4 * m + 2 * a + b) * D * D]; }
static inline void row(const double *v, const double *m, double *r) { memset(r, 0, D * 8); for (int a = 0; a < D; a++) { double t = v[a]; if (t == 0) continue; const double *s = m + a * D; for (int b = 0; b < D; b++) r[b] += t * s[b]; } }
static double fval(function<int(int)> x) { static thread_local vector<double> v, r; v.assign(D, 0); r.resize(D); v[0] = 1; for (int i = 2; i <= n; i++) { row(v.data(), FA(i, x(i)), r.data()); swap(v, r); } return v[0]; }
static double errA(const St &z) { static thread_local vector<double> v, r; v.assign(D, 0); r.resize(D); v[0] = 1; for (int m = 0; m <= n; m++) { row(v.data(), GB(m, z[m]), r.data()); swap(v, r); } double g = v[0]; int j = 0; while (j <= n && !z[j]) j++; return 1 - 2 * j + fval([&](int i) { int m = j + i - 1; return m > n ? 1 : (int)z[m]; }) - g; }
static double errB(const St &x) { static thread_local vector<double> v, r; v.assign(D, 0); r.resize(D); v[0] = 1; auto X = [&](int m) { return m == 0 ? 0 : m == 1 || m > n ? 1 : (int)x[m]; }; for (int m = 0; m <= n; m++) { row(v.data(), GM(m, X(m), X(m + 1)), r.data()); swap(v, r); } return v[0] - fval([&](int i) { return (int)x[i]; }); }
int main(int argc, char **argv) {
  FILE *q = fopen(argv[1], "rb"); int h[2]; if (!q || fread(h, 4, 2, q) != 2) return 1; n = h[0]; D = h[1]; p = atof(argv[2]); int per = argc > 3 ? atoi(argv[3]) : 1000, gs = argc > 4 ? atoi(argv[4]) : 6; H[0] = 0; H[1] = p; H[2] = p * (2 - p);
  size_t DD = (size_t)D * D; A.assign(2 * (n + 1) * DD, 0); B.assign(2 * (n + 1) * DD, 0); if (fread(&A[4 * DD], 8, 2 * (n - 1) * DD, q) != 2 * (n - 1) * DD || fread(&B[0], 8, 2 * (n + 1) * DD, q) != 2 * (n + 1) * DD) return 1; fclose(q);
  GG.resize(4 * (n + 1) * DD); for (int m = 0; m <= n; m++) for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (size_t s = 0; s < DD; s++) GG[((size_t)4 * m + 2 * a + b) * DD + s] = (1 - H[a + b]) * GB(m, 0)[s] + H[a + b] * GB(m, 1)[s];
  double tot = 0; for (int part = 0; part < 2; part++) { int lo = part ? 2 : 0; auto err = part ? errB : errA; vector<St> X; vector<int> cl; mt19937_64 rng(7); uniform_real_distribution<double> u(0, 1); St z(n + 1, 0); auto add = [&](const St &x, int c) { X.push_back(x); cl.push_back(c); };
    add(z, 0); for (int i = lo; i <= n; i++) { St x = z; x[i] = 1; add(x, 0); for (int j = i + 1; j <= n; j += 1 + (j - i) / 3) { St y = x; y[j] = 1; add(y, 1); } }
    const double de[] = {.01, .02, .05, .1, .2, .35, .5, .7, .9, .97, 1}; for (int c = 0; c < 11; c++) for (int s = 0; s < (c == 10 ? 1 : per); s++) { St x = z; for (int i = lo; i <= n; i++) x[i] = u(rng) < de[c]; add(x, 2 + c); }
    vector<double> E(X.size());
    #pragma omp parallel for schedule(dynamic, 16)
    for (size_t s = 0; s < X.size(); s++) E[s] = err(X[s]);
    vector<double> S = E; nth_element(S.begin(), S.begin() + S.size() / 2, S.end()); printf("%s n %d D %d p %g: %s, %zu states, median %.7f\n", argv[1], n, D, p, part ? "T g - f" : "S f - g", X.size(), S[S.size() / 2]);
    const char *nm[] = {"empty, one", "two", ".01", ".02", ".05", ".10", ".20", ".35", ".50", ".70", ".90", ".97", "full"}; for (int c = 0; c < 13; c++) { double a = 1e300, b = -1e300; for (size_t s = 0; s < X.size(); s++) if (cl[s] == c) a = min(a, E[s]), b = max(b, E[s]); printf("  %-10s %10.6f .. %10.6f%s", nm[c], a, b, c % 2 ? "\n" : "   |"); } puts("");
    vector<size_t> o(X.size()); for (size_t s = 0; s < o.size(); s++) o[s] = s; sort(o.begin(), o.end(), [&](size_t a, size_t b) { return E[a] > E[b]; }); double top = E[o[0]]; St best = X[o[0]];
    for (int g = 0; g < gs; g++) { St x = X[g < (gs + 1) / 2 ? o[g * 7] : o[rng() % o.size()]]; double v = err(x); for (;;) { vector<double> w(n + 1, -1e300);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = lo; i <= n; i++) { St y = x; y[i] = !y[i]; w[i] = err(y); }
        int m = max_element(w.begin(), w.end()) - w.begin(); if (w[m] <= v + 1e-13) break; v = w[m]; x[m] = !x[m]; } if (v > top) top = v, best = x; }
    printf("  largest found %.7f at ", top); for (int i = lo; i <= n; i++) putchar('0' + best[i]); puts(""); tot += top; }
  printf("sum of the two maxima (upper estimate of the drift): %.7f\n", tot);
}
