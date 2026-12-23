// Non-rigorous generator for spec.txt (defining the trapping ribbon N+,
// the analytic cubic-centered saddle tower T, its z-grid, and slope cones).
// All numerical values in spec.txt are written as exact IEEE-754 hex floats (%a)
// and are treated as UNTRUSTED input by verify_lorenz.cpp, which verifies every
// property from scratch using rigorous interval arithmetic.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

constexpr double SIGMA = 10.0;
constexpr double RHO = 28.0;
constexpr double BETA = 8.0 / 3.0;
constexpr double TR = -(SIGMA + 1.0 + BETA);

using Vec6 = std::array<double, 6>;

inline Vec6 rhs(const Vec6& Y) {
    double x = Y[0], y = Y[1], z = Y[2];
    double w1 = Y[3], w2 = Y[4], w3 = Y[5];
    return {
        SIGMA * (y - x),
        RHO * x - y - x * z,
        x * y - BETA * z,
        (TR + SIGMA) * w1 - (RHO - z) * w2 - y * w3,
        -SIGMA * w1 + (TR + 1.0) * w2 - x * w3,
        x * w2 + (TR + BETA) * w3
    };
}

inline Vec6 rk4(const Vec6& Y, double h) {
    Vec6 k1 = rhs(Y), t;
    for (int i = 0; i < 6; ++i) t[i] = Y[i] + 0.5 * h * k1[i];
    Vec6 k2 = rhs(t);
    for (int i = 0; i < 6; ++i) t[i] = Y[i] + 0.5 * h * k2[i];
    Vec6 k3 = rhs(t);
    for (int i = 0; i < 6; ++i) t[i] = Y[i] + h * k3[i];
    Vec6 k4 = rhs(t);
    Vec6 o;
    for (int i = 0; i < 6; ++i) o[i] = Y[i] + (h / 6.0) * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]);
    return o;
}

struct Hit {
    bool ok;
    double x, y, tau, m, w1, w2, w3;
    bool flip;
};

Hit integrate_to_27(double x0, double y0, double z0, double w1, double w2, double w3,
                    bool start_on_27, double h = 0.00025) {
    double wn = std::sqrt(w1*w1 + w2*w2 + w3*w3);
    Vec6 Y = {x0, y0, z0, w1/wn, w2/wn, w3/wn};
    double t = 0.0;
    while (t < 15.0) {
        Vec6 Yn = rk4(Y, h);
        if ((!start_on_27 || t > 0.01) && Y[2] > 27.0 && Yn[2] <= 27.0) {
            double lo = 0.0, hi = h;
            for (int it = 0; it < 45; ++it) {
                double mid = 0.5 * (lo + hi);
                if (rk4(Y, mid)[2] > 27.0) lo = mid; else hi = mid;
            }
            double dt = 0.5 * (lo + hi);
            Vec6 Yc = rk4(Y, dt);
            double x = Yc[0], y = Yc[1];
            double n = std::sqrt(Yc[3]*Yc[3] + Yc[4]*Yc[4] + Yc[5]*Yc[5]);
            double nw1 = Yc[3]/n, nw2 = Yc[4]/n, nw3 = Yc[5]/n;
            bool flip = (x - y < 0.0);
            if (flip) { x = -x; y = -y; nw1 = -nw1; nw2 = -nw2; }
            return {true, x, y, t + dt, -nw1 / nw2, nw1, nw2, nw3, flip};
        }
        Y = Yn; t += h;
        double n = std::sqrt(Y[3]*Y[3] + Y[4]*Y[4] + Y[5]*Y[5]);
        if (n > 1e4 || n < 1e-4) { Y[3]/=n; Y[4]/=n; Y[5]/=n; }
    }
    return {false, 0, 0, 0, 0, 0, 0, 0, false};
}

Hit integrate_down(double x0, double y0, double z0, double z_tgt,
                   double w1, double w2, double w3, double h = 0.00025) {
    double wn = std::sqrt(w1*w1 + w2*w2 + w3*w3);
    Vec6 Y = {x0, y0, z0, w1/wn, w2/wn, w3/wn};
    double t = 0.0;
    while (t < 10.0) {
        Vec6 Yn = rk4(Y, h);
        if (Y[2] > z_tgt && Yn[2] <= z_tgt) {
            double lo = 0.0, hi = h;
            for (int it = 0; it < 45; ++it) {
                double mid = 0.5 * (lo + hi);
                if (rk4(Y, mid)[2] > z_tgt) lo = mid; else hi = mid;
            }
            double dt = 0.5 * (lo + hi);
            Vec6 Yc = rk4(Y, dt);
            double n = std::sqrt(Yc[3]*Yc[3] + Yc[4]*Yc[4] + Yc[5]*Yc[5]);
            return {true, Yc[0], Yc[1], t + dt, -Yc[3]/Yc[4], Yc[3]/n, Yc[4]/n, Yc[5]/n, false};
        }
        if (t > 0.05 && Yn[2] > Y[2]) break;
        Y = Yn; t += h;
        double n = std::sqrt(Y[3]*Y[3] + Y[4]*Y[4] + Y[5]*Y[5]);
        if (n > 1e4 || n < 1e-4) { Y[3]/=n; Y[4]/=n; Y[5]/=n; }
    }
    return {false, 0, 0, 0, 0, 0, 0, 0, false};
}

int main(int argc, char** argv) {
    const char* out_path = (argc > 1) ? argv[1] : "spec.txt";
    int n_base = (argc > 2) ? std::atoi(argv[2]) : 1200;
    double kap_base = (argc > 3) ? std::atof(argv[3]) : 0.008;

    double sq = std::sqrt(1201.0);
    double k1 = (9.0 + sq) / 20.0;
    double k2 = (9.0 - sq) / 20.0;
    double c = 10.0 / sq;
    auto to_us = [&](double x, double y) -> std::pair<double,double> {
        return {-c*k2*x + c*y, c*k1*x - c*y};
    };
    auto to_xy = [&](double u, double s) -> std::pair<double,double> {
        return {u + s, k1*u + k2*s};
    };

    // 1. Sample the ENTIRE N+ curve densely (including slightly past q+ using z = -0.05 on u = 1/16,
    //    and past P(q+) by iterating!).
    struct Sample { double x, y, m; };
    std::vector<Sample> samps;

    // From u = 1/16, s = 0, z in [-0.15, 8.0] -> covers x from ~ -5.29 to ~ -2.5 smoothly!
    for (int i = 0; i <= 1200; ++i) {
        double z0 = -0.15 + (8.15) * i / 1200.0;
        auto [x0, y0] = to_xy(0.0625, 0.0);
        Hit h = integrate_to_27(x0, y0, z0, -k1, 1.0, 0.0, false, 0.0004);
        if (h.ok) {
            samps.push_back({h.x, h.y, h.m});
            // Also iterate first 28 steps for every 4th point to cover the entire right wing!
            if (i % 4 == 0) {
                Hit cur = h;
                for (int r = 0; r < 28; ++r) {
                    cur = integrate_to_27(cur.x, cur.y, 27.0, cur.w1, cur.w2, cur.w3, true, 0.0005);
                    if (!cur.ok) break;
                    samps.push_back({cur.x, cur.y, cur.m});
                }
            }
        }
    }
    // Also a long orbit of 25000 returns to capture BOTH branches of the Cantor-like thickness!
    {
        auto [x0, y0] = to_xy(1e-6, 0.0);
        Hit cur = integrate_to_27(x0, y0, 0.0, -k1, 1.0, 0.0, false, 0.0004);
        std::printf("q+ approx = (%.6f, %.6f), m=%.6f\n", cur.x, cur.y, cur.m);
        for (int r = 0; r < 25000; ++r) {
            cur = integrate_to_27(cur.x, cur.y, 27.0, cur.w1, cur.w2, cur.w3, true, 0.0006);
            if (!cur.ok) break;
            samps.push_back({cur.x, cur.y, cur.m});
        }
    }
    // Also map a dense sweep of the left tail [-5.26, 2.85] forward by 1 step (flip=1 branch)
    // and [2.95, 7.75] forward by 1 step (flip=0 branch) to be sure we capture full thickness everywhere!
    std::sort(samps.begin(), samps.end(), [](const Sample& a, const Sample& b){ return a.x < b.x; });
    std::printf("Collected %zu samples, x in [%.5f, %.5f]\n", samps.size(), samps.front().x, samps.back().x);

    // Check max gap in x inside [-5.24, 7.74]
    double max_gap = 0, gap_x = 0;
    for (size_t i = 1; i < samps.size(); ++i) {
        if (samps[i].x >= -5.24 && samps[i-1].x <= 7.74) {
            double g = samps[i].x - samps[i-1].x;
            if (g > max_gap) { max_gap = g; gap_x = samps[i].x; }
        }
    }
    std::printf("Max x-gap in [-5.24, 7.74]: %.5f at x=%.4f\n", max_gap, gap_x);

    // Local linear fit of y(x) and m(x), plus min/max residual (envelope of BOTH branches!).
    auto fit_at = [&](double xq, double& y_mid, double& y_half, double& m_mid, double& m_half) {
        double win = 0.03;
        auto lo = std::lower_bound(samps.begin(), samps.end(), xq - win,
                                   [](const Sample& a, double v){ return a.x < v; });
        auto hi = std::upper_bound(samps.begin(), samps.end(), xq + win,
                                   [](double v, const Sample& a){ return v < a.x; });
        while (hi - lo < 20 && win < 0.5) {
            win *= 1.5;
            lo = std::lower_bound(samps.begin(), samps.end(), xq - win,
                                  [](const Sample& a, double v){ return a.x < v; });
            hi = std::upper_bound(samps.begin(), samps.end(), xq + win,
                                  [](double v, const Sample& a){ return v < a.x; });
        }
        // Quadratic fit for y(x) to avoid curvature bias in thickness!
        // Simple linear fit on small window + subtract quadratic using 3x3 normal eqs
        double S[5] = {0,0,0,0,0}, Ty[3] = {0,0,0}, Tm[2] = {0,0};
        for (auto it = lo; it != hi; ++it) {
            double d = it->x - xq;
            double d2 = d*d;
            S[0] += 1; S[1] += d; S[2] += d2; S[3] += d2*d; S[4] += d2*d2;
            Ty[0] += it->y; Ty[1] += it->y * d; Ty[2] += it->y * d2;
            Tm[0] += it->m; Tm[1] += it->m * d;
        }
        // Solve 3x3 for y = a0 + a1*d + a2*d^2 (with tiny ridge on a2)
        double A[3][4] = {
            {S[0], S[1], S[2], Ty[0]},
            {S[1], S[2], S[3], Ty[1]},
            {S[2], S[3], S[4] + 1e-12, Ty[2]}
        };
        for (int i = 0; i < 3; ++i) {
            int p = i;
            for (int r = i+1; r < 3; ++r) if (std::fabs(A[r][i]) > std::fabs(A[p][i])) p = r;
            for (int j = i; j < 4; ++j) std::swap(A[i][j], A[p][j]);
            for (int r = 0; r < 3; ++r) if (r != i) {
                double f = A[r][i] / A[i][i];
                for (int j = i; j < 4; ++j) A[r][j] -= f * A[i][j];
            }
        }
        double a0 = A[0][3]/A[0][0], a1 = A[1][3]/A[1][1], a2 = A[2][3]/A[2][2];
        double detm = S[0]*S[2] - S[1]*S[1] + 1e-18;
        double m0 = (S[2]*Tm[0] - S[1]*Tm[1]) / detm;
        double m1 = (S[0]*Tm[1] - S[1]*Tm[0]) / detm;
        double rmin = 1e9, rmax = -1e9, mrmin = 1e9, mrmax = -1e9;
        for (auto it = lo; it != hi; ++it) {
            double d = it->x - xq;
            double ry = it->y - (a0 + a1*d + a2*d*d);
            rmin = std::min(rmin, ry); rmax = std::max(rmax, ry);
            double rm = it->m - (m0 + m1*d);
            mrmin = std::min(mrmin, rm); mrmax = std::max(mrmax, rm);
        }
        y_mid = a0 + 0.5 * (rmin + rmax);
        y_half = 0.5 * (rmax - rmin);
        m_mid = m0 + 0.5 * (mrmin + mrmax);
        m_half = 0.5 * (mrmax - mrmin);
    };

    // Fill any gaps near the left/right ends and print thickness profile!
    double x_min = -5.26, x_max = 7.755;
    // Check image of x_min and x_max!
    {
        double ym, yh, mm, mh;
        fit_at(x_min, ym, yh, mm, mh);
        Hit h0 = integrate_to_27(x_min, ym, 27.0, -mm, 1.0, 0.0, true, 0.0003);
        fit_at(x_max, ym, yh, mm, mh);
        Hit h1 = integrate_to_27(x_max, ym, 27.0, -mm, 1.0, 0.0, true, 0.0003);
        std::printf("P(x_min=%.3f) = %.5f (need < %.3f), P(x_max=%.3f) = %.5f (need < %.3f)\n",
                    x_min, h0.x, x_max, x_max, h1.x, x_max);
    }

    // Add 1-step images of 2000 uniform points across [x_min, x_max] (and 2-step) to ensure exact envelope!
    {
        std::vector<Sample> extra;
        for (int i = 0; i <= 2000; ++i) {
            double x = x_min + (x_max - x_min) * i / 2000.0;
            if (std::fabs(x - 2.900) < 0.002) continue;
            double ym, yh, mm, mh;
            fit_at(x, ym, yh, mm, mh);
            Hit h = integrate_to_27(x, ym, 27.0, -mm, 1.0, 0.0, true, 0.0004);
            if (h.ok) extra.push_back({h.x, h.y, h.m});
        }
        samps.insert(samps.end(), extra.begin(), extra.end());
        std::sort(samps.begin(), samps.end(), [](const Sample& a, const Sample& b){ return a.x < b.x; });
    }

    std::printf("Thickness profile along N+:\n");
    for (int i = 0; i <= 13; ++i) {
        double x = x_min + (x_max - x_min) * i / 13.0;
        double ym, yh, mm, mh;
        fit_at(x, ym, yh, mm, mh);
        std::printf("  x=%6.3f y=%7.4f y_half=%.5f m=%.4f m_half=%.5f\n", x, ym, yh, mm, mh);
    }

    // 2. Find exact x_star where W^s(0) crosses N+ (using down to z=8, u=0).
    double x_star = 2.9;
    {
        double lo = 2.89, hi = 2.91;
        for (int it = 0; it < 45; ++it) {
            double xm = 0.5*(lo+hi);
            double ym, yh, mm, mh; fit_at(xm, ym, yh, mm, mh);
            Hit h = integrate_down(xm, ym, 27.0, 8.0, -mm, 1.0, 0.0, 0.00025);
            auto [u, s] = to_us(h.x, h.y);
            if (u < 0.0) lo = xm; else hi = xm;
        }
        x_star = 0.5*(lo+hi);
        std::printf("x_star (u=0 at z=8) = %.8f\n", x_star);
    }

    // 3. Build non-uniform x-grid of knots for N+:
    //    - Cutoff around x_star: [x_star - dx_down, x_star + dx_down] goes DOWN_TO_Z = z_top = 10!
    //      At dx_down = 0.07, u at z=10 is ~ +-0.44 (inside r_u = 0.5).
    double dx_down = 0.07;
    double x_dl = x_star - dx_down, x_dr = x_star + dx_down;
    std::vector<double> xs;
    // Left region [x_min, x_dl]: uniform + finer near x_dl (within 0.5 of x_star)
    auto add_graded = [&](double a, double b, double x_ref, int n_unif) {
        // Put points using spacing proportional to min(h_max, c * |x - x_ref|)
        double h_max = (x_max - x_min) / n_unif;
        if (a < x_ref) {
            // go from b down to a
            std::vector<double> tmp;
            double x = b;
            while (x > a + 1e-12) {
                tmp.push_back(x);
                double d = std::fabs(x - x_ref);
                double step = std::min(h_max, std::max(0.0005, 0.06 * d));
                if (x - step < a + 0.3 * step) { x = a; }
                else x -= step;
            }
            tmp.push_back(a);
            std::reverse(tmp.begin(), tmp.end());
            for (double v : tmp) if (xs.empty() || v > xs.back() + 1e-12) xs.push_back(v);
        } else {
            double x = a;
            while (x < b - 1e-12) {
                if (xs.empty() || x > xs.back() + 1e-12) xs.push_back(x);
                double d = std::fabs(x - x_ref);
                // Also slightly finer near x_max (where step is 0.046)
                double h_loc = (x > 5.5) ? std::min(h_max, 0.0025) : h_max;
                double step = std::min(h_loc, std::max(0.0005, 0.06 * d));
                if (x + step > b - 0.3 * step) x = b;
                else x += step;
            }
            if (xs.empty() || b > xs.back() + 1e-12) xs.push_back(b);
        }
    };
    add_graded(x_min, x_dl, x_star, n_base);
    // Inside [x_dl, x_dr]: 40 uniform cells (all go_down = 1 to z = z_top = 10)
    int n_down = 40;
    for (int i = 1; i < n_down; ++i) {
        xs.push_back(x_dl + (x_dr - x_dl) * i / n_down);
    }
    add_graded(x_dr, x_max, x_star, n_base);
    int K = (int)xs.size() - 1;
    std::printf("N+ grid: K = %d cells (x_dl=%.5f, x_dr=%.5f)\n", K, x_dl, x_dr);

    // 4. Compute approximate stable direction e^s(x) at each knot (smoothly!).
    //    Compute on a coarse grid of 60 points and linearly interpolate so e^s is super smooth
    //    (guaranteeing adjacent divider lines never cross!).
    const int NS = 80;
    std::vector<double> sx_g(NS+1), esx_g(NS+1), esy_g(NS+1);
    for (int i = 0; i <= NS; ++i) {
        double x = x_min + (x_max - x_min) * i / NS;
        sx_g[i] = x;
        double ym, yh, mm, mh; fit_at(x, ym, yh, mm, mh);
        double eps = 1e-5;
        double gx, gy;
        if (std::fabs(x - x_star) < 0.08) {
            // Use gradient of u at z = 8!
            auto ev = [&](double xx, double yy) {
                Hit h = integrate_down(xx, yy, 27.0, 8.0, -mm, 1.0, 0.0, 0.0003);
                return to_us(h.x, h.y).first;
            };
            double f0 = ev(x, ym);
            gx = (ev(x + eps, ym) - f0) / eps;
            gy = (ev(x, ym + eps) - f0) / eps;
        } else {
            auto ev = [&](double xx, double yy) {
                Hit h = integrate_to_27(xx, yy, 27.0, -mm, 1.0, 0.0, true, 0.0004);
                return h.x;
            };
            double f0 = ev(x, ym);
            gx = (ev(x + eps, ym) - f0) / eps;
            gy = (ev(x, ym + eps) - f0) / eps;
        }
        // Stable vector perpendicular to (gx, gy), oriented to the LEFT of (1, mm):
        // cross((1, mm), (vx, vy)) = vy - mm * vx > 0.
        double vx = -gy, vy = gx;
        double vn = std::hypot(vx, vy);
        vx /= vn; vy /= vn;
        if (vy - mm * vx < 0.0) { vx = -vx; vy = -vy; }
        esx_g[i] = vx; esy_g[i] = vy;
        if (i % 10 == 0) {
            double sin_ang = (vy - mm * vx) / std::hypot(1.0, mm);
            std::printf("  stable at x=%6.3f: (%.4f, %.4f), sin(angle with u)=%.4f\n", x, vx, vy, sin_ang);
        }
    }
    auto get_es = [&](double x) -> std::pair<double,double> {
        double pos = (x - x_min) / (x_max - x_min) * NS;
        int i = std::clamp((int)pos, 0, NS - 1);
        double f = pos - i;
        double vx = esx_g[i] + f * (esx_g[i+1] - esx_g[i]);
        double vy = esy_g[i] + f * (esy_g[i+1] - esy_g[i]);
        double vn = std::hypot(vx, vy);
        return {vx / vn, vy / vn};
    };

    // Smooth y_mid and delta (half-width along e^s) at each knot!
    // Note: vertical half-width y_half corresponds to e^s half-width y_half / (esy - m * esx).
    std::vector<double> ym_k(K+1), yh_k(K+1), mm_k(K+1), mh_k(K+1), del_k(K+1);
    for (int i = 0; i <= K; ++i) {
        fit_at(xs[i], ym_k[i], yh_k[i], mm_k[i], mh_k[i]);
        auto [vx, vy] = get_es(xs[i]);
        double proj = vy - mm_k[i] * vx; // > 0
        // Need delta * proj > y_half + margin!
        double y_need = std::max(0.0008, yh_k[i] * 1.6 + 0.0008);
        del_k[i] = y_need / proj;
    }
    // Smooth del_k and take local max over +-0.05 in x so there are no sharp dips
    std::vector<double> del_s(K+1);
    for (int i = 0; i <= K; ++i) {
        double mx = del_k[i];
        for (int j = i; j >= 0 && xs[i] - xs[j] < 0.08; --j) mx = std::max(mx, del_k[j]);
        for (int j = i; j <= K && xs[j] - xs[i] < 0.08; ++j) mx = std::max(mx, del_k[j]);
        del_s[i] = mx;
    }
    // Gentle smoothing pass (only increasing or averaging slightly)
    for (int pass = 0; pass < 3; ++pass) {
        std::vector<double> tmp = del_s;
        for (int i = 1; i < K; ++i) tmp[i] = 0.25*del_s[i-1] + 0.5*del_s[i] + 0.25*del_s[i+1];
        del_s = tmp;
    }
    // Also check convexity of b_i, t_i!
    std::vector<double> bx(K+1), by(K+1), tx(K+1), ty(K+1);
    for (int i = 0; i <= K; ++i) {
        auto [vx, vy] = get_es(xs[i]);
        bx[i] = xs[i] - del_s[i] * vx;
        by[i] = ym_k[i] - del_s[i] * vy;
        tx[i] = xs[i] + del_s[i] * vx;
        ty[i] = ym_k[i] + del_s[i] * vy;
    }
    double min_del = *std::min_element(del_s.begin(), del_s.end());
    double max_del = *std::max_element(del_s.begin(), del_s.end());
    std::printf("delta along e^s in [%.5f, %.5f]\n", min_del, max_del);

    // 5. Analytic cubic-centered saddle tower T (replaces all intermediate sections!).
    double r_u = 0.5;             // 2^-1
    double rho_s = 1.0 / 128.0;   // 2^-7 = 0.0078125
    double z_top = 10.0;
    double z_bot = 0.5;           // 2^-1
    double r_zm = 1.0 / 4096.0;   // 2^-12
    double t_k1 = 1.0 / 128.0;    // 2^-7 = 0.0078125
    double t_k3 = 1.0 / 64.0;     // 2^-6 = 0.015625

    // Check image of [x_dl, x_dr] on z = z_top!
    {
        double lam1 = (sq - 11.0)/2.0, lam2 = (-11.0 - sq)/2.0, lam3 = -BETA;
        double q1 = c / (lam1 - lam2 + lam3);
        double q2 = 2*c*q1 / (lam1 - lam2 + 2*lam3);
        double q3 = c*(2*q2 + q1*q1) / (lam1 - lam2 + 3*lam3);
        double qT = q1*z_top + q2*z_top*z_top + q3*z_top*z_top*z_top;
        double umin=1e9, umax=-1e9, emin=1e9, emax=-1e9, e1min=1e9, e1max=-1e9, r3min=1e9, r3max=-1e9;
        for (int i = 0; i <= 40; ++i) {
            double x = x_dl + (x_dr - x_dl) * i / 40.0;
            double ym, yh, mm, mh; fit_at(x, ym, yh, mm, mh);
            Hit h = integrate_down(x, ym, 27.0, z_top, -mm, 1.0, 0.0, 0.00025);
            auto [u, s] = to_us(h.x, h.y);
            double e = s - qT * u;
            double wt1 = -c*(h.w1 + k1*h.w2), wt2 = -c*(h.w1 + k2*h.w2), wt3 = -c*h.w3;
            umin = std::min(umin, u); umax = std::max(umax, u);
            emin = std::min(emin, e); emax = std::max(emax, e);
            e1min = std::min(e1min, wt1/wt2 + qT); e1max = std::max(e1max, wt1/wt2 + qT);
            r3min = std::min(r3min, wt3/wt2); r3max = std::max(r3max, wt3/wt2);
        }
        std::printf("Tower entry z=%.1f: u=[%.4f,%.4f] (r_u=%.3f) e=[%.5f,%.5f] (rho_s=%.5f) e1=[%.5f,%.5f] r3=[%.5f,%.5f]\n",
                    z_top, umin, umax, r_u, emin, emax, rho_s, e1min, e1max, r3min, r3max);
    }

    // Build strictly decreasing z_grid: m_up = 240 geometric slabs from z_top to z_bot,
    // plus 10 bottom slices from z_bot to -r_zm.
    int m_up = 240;
    std::vector<double> z_grid;
    z_grid.push_back(z_top);
    for (int j = 1; j < m_up; ++j) {
        double frac = double(j) / m_up;
        z_grid.push_back(z_top * std::pow(z_bot / z_top, frac));
    }
    z_grid.push_back(z_bot);
    for (double zv : {0.375, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125, 0.00390625, 0.001953125, -r_zm}) {
        z_grid.push_back(zv);
    }

    // 6. Write spec.txt with exact hex floats!
    FILE* fp = std::fopen(out_path, "w");
    if (!fp) { std::perror("fopen"); return 1; }
    std::fprintf(fp, "LORENZ_SPEC_V2\n");
    std::fprintf(fp, "SADDLE_TOWER %a %a %a %a %a %a %a %d %zu\n",
                 r_u, rho_s, z_top, z_bot, r_zm, t_k1, t_k3, m_up, z_grid.size() - 1);
    for (double zv : z_grid) std::fprintf(fp, "%a\n", zv);

    std::fprintf(fp, "RIBBON %d\n", K);
    for (int i = 0; i <= K; ++i) {
        std::fprintf(fp, "%a %a %a %a\n", bx[i], by[i], tx[i], ty[i]);
    }
    for (int i = 0; i < K; ++i) {
        double xm = 0.5 * (xs[i] + xs[i+1]);
        double m_cell = 0.5 * (mm_k[i] + mm_k[i+1]);
        double dm_cell = 0.5 * std::fabs(mm_k[i+1] - mm_k[i]) + std::max(mh_k[i], mh_k[i+1]);
        // Slightly wider cone near x_min (where incoming trajectories came from near W^s(0)!)
        // and tighter cone on x > 4 (where L^15 R spends most of its time!).
        double kap = kap_base + dm_cell;
        if (xm < 0.0)  kap = std::max(kap, 0.008 + dm_cell);
        if (xm > 4.0)  kap = std::min(kap, 0.003 + dm_cell);
        int gd = (xm > x_dl && xm < x_dr) ? 1 : 0;
        std::fprintf(fp, "%a %a %d\n", m_cell, kap, gd);
    }
    std::fclose(fp);
    std::printf("Wrote %s successfully.\n", out_path);
    return 0;
}
