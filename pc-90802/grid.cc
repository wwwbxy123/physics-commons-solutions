#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
using std::max;
using std::min;
using F = long double;
void check(bool b) {
  if (!b) {
    std::cerr << "failed check\n";
    std::exit(1);
  }
}
// Midpoint-radius arithmetic. Roundoff cushions are justified in the proof.
struct I {
  F m, r;
  I(F x = 0, F y = 0) : m(x), r(y) {}
};
I ball(F m, F r) {
  return {m, (r + 0x1p-60L * std::abs(m)) * (1 + 0x1p-56L) + 1.e-45L};
}
I operator+(I a, I b) { return ball(a.m + b.m, a.r + b.r); }
I operator-(I a, I b) { return ball(a.m - b.m, a.r + b.r); }
I operator*(I a, I b) {
  return ball(a.m * b.m, a.r * (std::abs(b.m) + b.r) + std::abs(a.m) * b.r);
}
I operator/(I a, I b) {
  check(b.m > 2 * b.r);
  F m = a.m / b.m;
  return ball(m, (a.r + std::abs(m) * b.r) / (b.m - b.r));
}
I root(I a) {
  check(a.m > 2 * a.r);
  F m = std::sqrt(a.m);
  return ball(m, a.r / m);
}
// The dimensionless fourth derivative, before the four-term subtraction.
I L(I u, I v, I w, I t, I x) {
  I y = v + w, z = v * w;
  return u * (4 * t - y +
              x * (6 * y * y - 24 * t * y - 8 * z +
                   x * (y * (24 * t * y - 5 * y * y + 12 * z - 16 * t * t) -
                        32 * t * z)));
}
I f(int chart, I a, I b, I x) {
  I d = 2 * x - 1, h = chart ? b / 4 : a * b / 2, r = chart ? a * h : a / 2,
    R = r * r;
  I g, c, A, U, V, W, T, U0, V0, W0, B;
  if (chart == 2) {
    R = 4 * a * a;
    A = 2 + R * (1 + 2 * h);
    g = 1 + R * (1 + R * h * h + 2 * h * d);
    c = R * R + 4 * g;
    U = 2 * a * A / root(g * c);
    V = A / g;
    W = 4 * A / c;
    T = 1 / A;
    U0 = 2 * a / root(1 + R);
    V0 = (2 + R) / (1 + R);
    W0 = 4 / (2 + R);
    B = 1 / root(1 + R * h * h);
  } else {
    A = 1 + 2 * R + 2 * h;
    g = chart ? 1 + a * a * (1 + R + 2 * h * d) : 1 + R + 2 * h * d + b * b;
    c = 1 + 4 * (chart ? h * h : R) * g;
    I k = chart ? a : I(1);
    U = k * A / root(g * c);
    V = k * k * A / g;
    W = 4 * R * A / c;
    T = R / A;
    U0 = 1 / root(1 + R);
    V0 = (1 + 2 * R) / (1 + R);
    W0 = 4 * R / (1 + 2 * R);
    B = chart ? a / root(1 + a * a) : 1 / root(1 + b * b);
  }
  return 12 *
         (L(U, V, W, T, x) - L(U0, V0, W0, W0 / 4, x) - L(B, B * B, 0, 0, x) +
          L(1, 1, 0, 0, x)) /
         h;
}
constexpr int N = 224, P = 160, H = 16, D = 16000;
constexpr int use_ratio = 12;
struct Range {
  int l = 100000000, u = -100000000;
  void include(int v) {
    l = min(l, v);
    u = max(u, v);
  }
};
int value[N + 2][N + 2][N + 2];
Range hull[P + 1][H][N + 1];
I grid[N + 2], sq[N + 2];
int bin(F v, int n, bool up) {
  return int(min(F(n), max(F(0), v + (up ? 1.e-9L : -1.e-9L))));
}
F rat(F a, F b) { return b > 0 ? a / b : 1.e40L; }
// Push each interpolation box to all compatible frequency/parameter bins.
void cover(int chart) {
  for (int i = 0; i <= N; i++)
    for (int j = 0; j <= N; j++) {
      F a = grid[i].m, A = grid[i + 1].m, b = grid[j].m, B = grid[j + 1].m;
      F h = chart ? b / 4 : a * b / 2, M = chart ? B / 4 : A * B / 2;
      if (h > 0.250000001L) continue;
      int jl = bin(4 * H * h, H - 1, false), ju = bin(4 * H * M, H - 1, true);
      for (int k = 0; k <= N; k++) {
        F x = sq[k].m, X = sq[k + 1].m;
        F w = chart == 0 ? a * x / 2 : (chart == 1 ? h * a * x : rat(x, 2 * A));
        F W = chart == 0 ? A * X / 2 : (chart == 1 ? M * A * X : rat(X, 2 * a));
        int l = bin(P * w, P, false), u = bin(P * W, P, true);
        int tl = 0, tu = 0;
        if (l < use_ratio) {
          F t = chart == 0 ? rat(b, X)
                           : (chart == 1 ? rat(1, A * X) : rat(a * b, 2 * X));
          F T = chart == 0 ? rat(B, x)
                           : (chart == 1 ? rat(1, a * x) : rat(A * B, 2 * x));
          tl = bin(6 * t, H - 1, false);
          tu = bin(6 * T, H - 1, true);
        }
        Range z;
        for (int di : {0, 1})
          for (int dj : {0, 1})
            for (int dk : {0, 1}) z.include(value[i + di][j + dj][k + dk]);
        for (int p = l; p <= u; p++) {
          int first = p < use_ratio ? tl : jl, last = p < use_ratio ? tu : ju;
          for (int m = first; m <= last; m++) {
            hull[p][m][k].include(z.l);
            hull[p][m][k].include(z.u);
          }
        }
      }
    }
}
int main() {
  check(LDBL_MANT_DIG >= 64 && std::numeric_limits<F>::is_iec559);
  check(std::fegetround() == FE_TONEAREST);
  grid[N + 1] = sq[N + 1] = I(1);
  for (int i = 1; i <= N; i++) {
    long long a, b;
    std::cin >> a >> b;
    check(std::cin.good());
    grid[i] = I(a * 0x1p-62L, 0x1p-62L);
    sq[i] = I(b * 0x1p-62L, 0x1p-62L);
  }
  for (int chart = 0; chart < 3; chart++) {
    F error = 0;
    for (int i = 1; i <= N; i++)
      for (int j = 1; j <= N; j++)
        for (int k = 1; k <= N; k++) {
          I y = f(chart, grid[i], grid[j], grid[k]);
          check(std::abs(y.m) < 200 && y.r >= 0);
          error = max(error, y.r);
          value[i][j][k] = int(y.m * D);
        }
    for (int i = 0; i <= N + 1; i++)
      for (int j = 0; j <= N + 1; j++)
        for (int k = 0; k <= N + 1; k++)
          value[i][j][k] = value[std::clamp(i, 1, N)][std::clamp(j, 1, N)]
                                [std::clamp(k, 1, N)];
    // Coordinate second differences, including reflections across 0 and pi.
    int dd = 0;
    for (int i = 1; i <= N; i++)
      for (int j = 1; j <= N; j++)
        for (int k = 1; k <= N; k++) {
          int v = value[i][j][k] * 2;
          dd = max(dd, std::abs(value[i - 1][j][k] + value[i + 1][j][k] - v));
          dd = max(dd, std::abs(value[i][j - 1][k] + value[i][j + 1][k] - v));
          dd = max(dd, std::abs(value[i][j][k - 1] + value[i][j][k + 1] - v));
        }
    check(error < 0.00021L && dd <= 4048);
    cover(chart);
  }
  for (int p = 0; p <= P; p++)
    for (int m = 0; m < H; m++) {
      I sum, neg;
      for (int k = 0; k <= N; k++) {
        Range z = hull[p][m][k];
        check(z.l <= z.u);
        sum = sum + (sq[N + 1 - k] - sq[N - k]) * z.u;
        neg = neg + (sq[N + 1 - k] - sq[N - k]) * (-z.l);
      }
      std::cout << int(1000 * (sum.m + sum.r) / D) + 2 << ' '
                << int(1000 * (neg.m + neg.r) / D) + 2 << ' ';
    }
  std::cout << '\n';
}
