// Non-rigorous generator for spec.txt (LORENZ_SPEC_V4):
//   - Degree-8 polynomial p(x) approximating -e^s_x(x) / e^s_y(x) for omega(x, m)
//   - Tight stable-aligned trapping ribbon N+ = union_{i=0}^{K-1} C_i on z = 27
//   - Single small singular core cell [x_star - d_core, x_star + d_core] (go_down = 1)
//     entering the analytic cubic-centered saddle tower T at z = z_top
//   - Geometrically graded cells around x_star with optional heuristic u-reset hints
// All values are written as exact IEEE-754 hex floats (%a) and treated as
// UNTRUSTED input by verify_lorenz.cpp.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

constexpr double SIGMA = 10.0, RHO = 28.0, BETA = 8.0 / 3.0;
constexpr double TR = -(SIGMA + 1.0 + BETA);
using Vec6 = std::array<double, 6>;

inline Vec6 rhs(const Vec6& Y) {
    double x = Y[0], y = Y[1], z = Y[2], w1 = Y[3], w2 = Y[4], w3 = Y[5];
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

struct Hit { bool ok; double x, y, tau, m, w1, w2, w3; bool flip; };

Hit integrate_to_27(double x0, double y0, double z0, double w1, double w2, double w3,
                    bool start_on_27, double h = 0.0003) {
    double wn = std::sqrt(w1*w1 + w2*w2 + w3*w3);
    Vec6 Y = {x0, y0, z0, w1/wn, w2/wn, w3/wn};
    double t = 0.0;
    while (t < 20.0) {
        Vec6 Yn = rk4(Y, h);
        if ((!start_on_27 || t > 0.01) && Y[2] > 27.0 && Yn[2] <= 27.0) {
            double lo = 0.0, hi = h;
            for (int it = 0; it < 48; ++it) {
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
            for (int it = 0; it < 48; ++it) {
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
    double h_max    = (argc > 2) ? std::atof(argv[2]) : 0.0015;
    double kap_base = (argc > 3) ? std::atof(argv[3]) : 0.0001;
    double y_pad    = (argc > 4) ? std::atof(argv[4]) : 0.00008;
    double z_top    = (argc > 5) ? std::atof(argv[5]) : 2.0;
    double grade_c  = (argc > 6) ? std::atof(argv[6]) : 0.02;

    double sq = std::sqrt(1201.0);
    double lam1 = (sq - 11.0)/2.0, lam2 = (-11.0 - sq)/2.0, lam3 = -BETA;
    double k1 = (9.0 + sq)/20.0, k2 = (9.0 - sq)/20.0, c = 10.0/sq;
    double q1 = c / (lam1 - lam2 + lam3);
    double q2 = 2*c*q1 / (lam1 - lam2 + 2*lam3);
    double q3 = c*(2*q2 + q1*q1) / (lam1 - lam2 + 3*lam3);
    auto to_us = [&](double x, double y) -> std::pair<double,double> {
        return {-c*k2*x + c*y, c*k1*x - c*y};
    };
    auto to_xy = [&](double u, double s) -> std::pair<double,double> {
        return {u + s, k1*u + k2*s};
    };

    struct Sample { double x, y, m; };
    std::vector<Sample> samps;
    // 1. Dense sweep from u = 0.0625, z in [-0.08, 8.0] + iterates
    for (int i = 0; i <= 1600; ++i) {
        double z0 = -0.08 + 8.08 * i / 1600.0;
        auto [x0, y0] = to_xy(0.0625, 0.0);
        Hit h = integrate_to_27(x0, y0, z0, -k1, 1.0, 0.0, false, 0.0003);
        if (h.ok) {
            samps.push_back({h.x, h.y, h.m});
            if (i % 4 == 0) {
                Hit cur = h;
                for (int r = 0; r < 28; ++r) {
                    cur = integrate_to_27(cur.x, cur.y, 27.0, cur.w1, cur.w2, cur.w3, true, 0.00035);
                    if (!cur.ok) break;
                    samps.push_back({cur.x, cur.y, cur.m});
                }
            }
        }
    }
    // Also long orbit of 20000 returns
    {
        auto [x0, y0] = to_xy(1e-6, 0.0);
        Hit cur = integrate_to_27(x0, y0, 0.0, -k1, 1.0, 0.0, false, 0.0003);
        std::printf("q+ approx = (%.8f, %.8f), m=%.6f\n", cur.x, cur.y, cur.m);
        for (int r = 0; r < 20000; ++r) {
            cur = integrate_to_27(cur.x, cur.y, 27.0, cur.w1, cur.w2, cur.w3, true, 0.0004);
            if (!cur.ok) break;
            samps.push_back({cur.x, cur.y, cur.m});
        }
    }
    std::sort(samps.begin(), samps.end(), [](const Sample& a, const Sample& b){ return a.x < b.x; });

    auto solve_quad = [](double S[5], double T[3], double& a0, double& a1, double& a2) {
        double A[3][4] = {
            {S[0], S[1], S[2], T[0]},
            {S[1], S[2], S[3], T[1]},
            {S[2], S[3], S[4] + 1e-18, T[2]}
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
        a0 = A[0][3]/A[0][0]; a1 = A[1][3]/A[1][1]; a2 = A[2][3]/A[2][2];
    };

    auto fit_at = [&](double xq, double& y_mid, double& y_half, double& m_mid, double& m_half) {
        double win = 0.015;
        auto lo = std::lower_bound(samps.begin(), samps.end(), xq - win,
                                   [](const Sample& a, double v){ return a.x < v; });
        auto hi = std::upper_bound(samps.begin(), samps.end(), xq + win,
                                   [](double v, const Sample& a){ return v < a.x; });
        while (hi - lo < 25 && win < 0.3) {
            win *= 1.5;
            lo = std::lower_bound(samps.begin(), samps.end(), xq - win,
                                  [](const Sample& a, double v){ return a.x < v; });
            hi = std::upper_bound(samps.begin(), samps.end(), xq + win,
                                  [](double v, const Sample& a){ return v < a.x; });
        }
        double S[5]={0,0,0,0,0}, Ty[3]={0,0,0}, Tm[3]={0,0,0};
        for (auto it = lo; it != hi; ++it) {
            double d = it->x - xq, d2 = d*d;
            S[0]+=1; S[1]+=d; S[2]+=d2; S[3]+=d2*d; S[4]+=d2*d2;
            Ty[0]+=it->y; Ty[1]+=it->y*d; Ty[2]+=it->y*d2;
            Tm[0]+=it->m; Tm[1]+=it->m*d; Tm[2]+=it->m*d2;
        }
        double a0,a1,a2, b0,b1,b2;
        solve_quad(S, Ty, a0, a1, a2);
        solve_quad(S, Tm, b0, b1, b2);
        double rmin=1e9, rmax=-1e9, mrmin=1e9, mrmax=-1e9;
        for (auto it = lo; it != hi; ++it) {
            double d = it->x - xq;
            double ry = it->y - (a0 + a1*d + a2*d*d);
            rmin = std::min(rmin, ry); rmax = std::max(rmax, ry);
            double rm = it->m - (b0 + b1*d + b2*d*d);
            mrmin = std::min(mrmin, rm); mrmax = std::max(mrmax, rm);
        }
        y_mid = a0 + 0.5*(rmin + rmax);
        y_half = 0.5*(rmax - rmin);
        m_mid = b0 + 0.5*(mrmin + mrmax);
        m_half = 0.5*(mrmax - mrmin);
    };

    double x_min = -5.235, x_max = 7.735;
    // Also add 1-step images of 4000 points across [x_min, x_max] (both branches!) and
    // bottom-box exit u = 0.25, z in [-1e-4, z_top].
    {
        std::vector<Sample> extra;
        for (int i = 0; i <= 4000; ++i) {
            double x = x_min + (x_max - x_min) * i / 4000.0;
            if (std::fabs(x - 2.900068) < 1e-4) continue;
            double ym, yh, mm, mh; fit_at(x, ym, yh, mm, mh);
            for (double dy : {-yh, 0.0, yh}) {
                double yy = ym + dy;
                double w3 = (10.0*mm + 1.0)*(yy - x)/(x*yy - 72.0);
                Hit h = integrate_to_27(x, yy, 27.0, -mm, 1.0, w3, true, 0.0003);
                if (h.ok) extra.push_back({h.x, h.y, h.m});
            }
        }
        for (int i = 0; i <= 200; ++i) {
            double z = -1.0/16384.0 + (z_top + 1.0/16384.0) * i / 200.0;
            double qz = q1*z + q2*z*z + q3*z*z*z;
            for (double e : {-1.0/1024.0, 1.0/1024.0}) {
                auto [x0, y0] = to_xy(0.25, qz*0.25 + e);
                Hit h = integrate_to_27(x0, y0, z, -k1, 1.0, 0.0, false, 0.0003);
                if (h.ok) extra.push_back({h.x, h.y, h.m});
            }
        }
        samps.insert(samps.end(), extra.begin(), extra.end());
        std::sort(samps.begin(), samps.end(), [](const Sample& a, const Sample& b){ return a.x < b.x; });
    }

    // Check endpoints and tower bottom exit x
    {
        auto [x0, y0] = to_xy(0.25, 0.0);
        Hit hb = integrate_to_27(x0, y0, -1.0/16384.0, -k1, 1.0, 0.0, false, 0.00025);
        double ym, yh, mm, mh;
        fit_at(x_min, ym, yh, mm, mh);
        Hit h0 = integrate_to_27(x_min, ym, 27.0, -mm, 1.0, 0.0, true, 0.00025);
        fit_at(x_max, ym, yh, mm, mh);
        Hit h1 = integrate_to_27(x_max, ym, 27.0, -mm, 1.0, 0.0, true, 0.00025);
        std::printf("bot_exit(z=-r_zm) x=%.6f (flip=%d, need > %.4f); P(x_min)=%.6f (need < %.4f); P(x_max)=%.6f\n",
                    hb.x, (int)hb.flip, x_min, h0.x, x_max, h1.x);
    }

    std::printf("True thickness/slope-spread profile (quadratic fit, win=0.015):\n");
    for (int i = 0; i <= 13; ++i) {
        double x = x_min + (x_max - x_min) * i / 13.0;
        double ym, yh, mm, mh; fit_at(x, ym, yh, mm, mh);
        std::printf("  x=%6.3f y=%8.5f y_half=%.2e m=%7.5f m_half=%.2e\n", x, ym, yh, mm, mh);
    }

    // Smooth spline-like (coarse quadratic-fit) curve y_mid(x) so y_mid doesn't jitter by 1e-6 between
    // adjacent 1e-6-wide cells near x_star!
    const int NC = 600;
    std::vector<double> cx_g(NC+1), cy_g(NC+1), cyh_g(NC+1), cm_g(NC+1), cmh_g(NC+1);
    for (int i = 0; i <= NC; ++i) {
        cx_g[i] = x_min + (x_max - x_min) * i / NC;
        fit_at(cx_g[i], cy_g[i], cyh_g[i], cm_g[i], cmh_g[i]);
    }
    // Smooth cy_g, cm_g slightly with cubic Hermite using cm_g (for y) and centered diff (for m)
    std::vector<double> cdy_g(NC+1), cdm_g(NC+1);
    double hC = (x_max - x_min) / NC;
    for (int i = 0; i <= NC; ++i) {
        if (i == 0) { cdy_g[i] = (cy_g[1]-cy_g[0])/hC; cdm_g[i] = (cm_g[1]-cm_g[0])/hC; }
        else if (i == NC) { cdy_g[i] = (cy_g[NC]-cy_g[NC-1])/hC; cdm_g[i] = (cm_g[NC]-cm_g[NC-1])/hC; }
        else { cdy_g[i] = (cy_g[i+1]-cy_g[i-1])/(2*hC); cdm_g[i] = (cm_g[i+1]-cm_g[i-1])/(2*hC); }
    }
    auto hermite = [&](const std::vector<double>& y, const std::vector<double>& dy, double x) {
        double pos = (x - x_min) / hC;
        int i = std::clamp((int)std::floor(pos), 0, NC - 1);
        double t = pos - i, t2 = t*t, t3 = t2*t;
        return (2*t3 - 3*t2 + 1)*y[i] + (t3 - 2*t2 + t)*hC*dy[i]
             + (-2*t3 + 3*t2)*y[i+1] + (t3 - t2)*hC*dy[i+1];
    };
    auto eval_env = [&](const std::vector<double>& v, double x) {
        double pos = (x - x_min) / hC;
        int i = std::clamp((int)std::floor(pos), 0, NC - 1);
        double t = pos - i;
        return v[i] + t * (v[i+1] - v[i]);
    };
    // Re-measure true max |y - hermite(y)| and |m - hermite(m)| in each bin of NC!
    std::vector<double> yh_bin(NC+1, 0.0), mh_bin(NC+1, 0.0);
    for (const auto& sp : samps) {
        if (sp.x < x_min - 0.005 || sp.x > x_max + 0.005) continue;
        int i = std::clamp((int)std::llround((sp.x - x_min) / hC), 0, NC);
        double ry = std::fabs(sp.y - hermite(cy_g, cdy_g, sp.x));
        double rm = std::fabs(sp.m - hermite(cm_g, cdm_g, sp.x));
        yh_bin[i] = std::max(yh_bin[i], ry);
        mh_bin[i] = std::max(mh_bin[i], rm);
    }
    // Dilate by +-2 bins and smooth (non-decreasingly: take max with dilated)
    auto dilate = [&](std::vector<double> v) {
        std::vector<double> d(NC+1, 0.0);
        for (int i = 0; i <= NC; ++i)
            for (int j = std::max(0, i-2); j <= std::min(NC, i+2); ++j)
                d[i] = std::max(d[i], v[j]);
        for (int pass = 0; pass < 2; ++pass) {
            std::vector<double> s = d;
            for (int i = 1; i < NC; ++i)
                s[i] = std::max(d[i], 0.25*d[i-1] + 0.5*d[i] + 0.25*d[i+1]);
            d = s;
        }
        return d;
    };
    yh_bin = dilate(yh_bin);
    mh_bin = dilate(mh_bin);

    // 2. Find exact x_star where u = 0 at z = z_top (using smooth curve!)
    double x_star = 2.9;
    {
        double lo = 2.899, hi = 2.901;
        for (int it = 0; it < 60; ++it) {
            double xm = 0.5*(lo + hi);
            double ym = hermite(cy_g, cdy_g, xm);
            double mm = hermite(cm_g, cdm_g, xm);
            Hit h = integrate_down(xm, ym, 27.0, z_top, -mm, 1.0, 0.0, 0.0002);
            if (!h.ok) {
                // fallback: check flip
                Hit hr = integrate_to_27(xm, ym, 27.0, -mm, 1.0, 0.0, true, 0.0002);
                if (hr.flip) lo = xm; else hi = xm;
                continue;
            }
            auto [u, s] = to_us(h.x, h.y);
            if (u < 0.0) lo = xm; else hi = xm;
        }
        x_star = 0.5*(lo + hi);
        std::printf("x_star (u=0 at z_top=%.2f) = %.14f\n", z_top, x_star);
    }

    // 3. Find d_core such that |u(x_star +- d_core)| at z_top is ~ 0.18 (< r_u = 0.25)
    double r_u = 0.25;
    double rho_s = 1.0 / 1024.0;
    double z_bot = 0.125;
    double r_zm = 1.0 / 16384.0;
    double t_k1 = 1.0 / 512.0;
    double t_k3 = 1.0 / 128.0;
    double d_core = 1e-4;
    {
        double lo = 1e-9, hi = 0.01;
        for (int it = 0; it < 50; ++it) {
            double md = std::sqrt(lo * hi);
            double umax = 0.0; bool ok = true;
            for (int sg : {-1, 1}) {
                double x = x_star + sg * md;
                double y = hermite(cy_g, cdy_g, x);
                double m = hermite(cm_g, cdm_g, x);
                Hit h = integrate_down(x, y, 27.0, z_top, -m, 1.0, 0.0, 0.0002);
                if (!h.ok) { ok = false; break; }
                auto [u, s] = to_us(h.x, h.y);
                umax = std::max(umax, std::fabs(u));
            }
            if (ok && umax < 0.18) lo = md; else hi = md;
        }
        d_core = lo;
        std::printf("d_core = %.6e (for z_top=%.2f, r_u=%.3f)\n", d_core, z_top, r_u);
    }

    // 4. Compute smooth stable direction e^s(x) on 200-pt grid (plus exact W^s(0) direction at x_star!)
    const int NS = 200;
    std::vector<double> sx_g(NS+1), esx_g(NS+1), esy_g(NS+1);
    auto compute_es = [&](double x) -> std::pair<double,double> {
        double ym = hermite(cy_g, cdy_g, x);
        double mm = hermite(cm_g, cdm_g, x);
        double gx, gy;
        if (std::fabs(x - x_star) < 0.02) {
            double zt = (std::fabs(x - x_star) < 5e-4) ? std::max(z_top, 2.0) : 6.0;
            double eps = 1e-7;
            auto ev = [&](double xx, double yy) {
                Hit h = integrate_down(xx, yy, 27.0, zt, -mm, 1.0, 0.0, 0.0002);
                return to_us(h.x, h.y).first;
            };
            gx = (ev(x + eps, ym) - ev(x - eps, ym)) / (2*eps);
            gy = (ev(x, ym + eps) - ev(x, ym - eps)) / (2*eps);
        } else {
            double eps = 1e-6;
            auto ev = [&](double xx, double yy) {
                return integrate_to_27(xx, yy, 27.0, -mm, 1.0, 0.0, true, 0.0003).x;
            };
            gx = (ev(x + eps, ym) - ev(x - eps, ym)) / (2*eps);
            gy = (ev(x, ym + eps) - ev(x, ym - eps)) / (2*eps);
        }
        double vx = -gy, vy = gx;
        double vn = std::hypot(vx, vy);
        vx /= vn; vy /= vn;
        if (vy - mm * vx < 0.0) { vx = -vx; vy = -vy; }
        return {vx, vy};
    };
    for (int i = 0; i <= NS; ++i) {
        sx_g[i] = x_min + (x_max - x_min) * i / NS;
        auto [vx, vy] = compute_es(sx_g[i]);
        esx_g[i] = vx; esy_g[i] = vy;
    }
    // Insert x_star and x_star +- 0.002, +- 0.01 into sorted (sx_g, esx_g, esy_g)
    struct EsPt { double x, vx, vy; };
    std::vector<EsPt> es_pts;
    for (int i = 0; i <= NS; ++i) es_pts.push_back({sx_g[i], esx_g[i], esy_g[i]});
    for (double off : {-0.01, -0.002, 0.0, 0.002, 0.01}) {
        auto [vx, vy] = compute_es(x_star + off);
        es_pts.push_back({x_star + off, vx, vy});
    }
    std::sort(es_pts.begin(), es_pts.end(), [](const EsPt& a, const EsPt& b){ return a.x < b.x; });
    auto get_es = [&](double x) -> std::pair<double,double> {
        auto it = std::lower_bound(es_pts.begin(), es_pts.end(), x,
                                   [](const EsPt& p, double v){ return p.x < v; });
        int i = std::clamp((int)(it - es_pts.begin()) - 1, 0, (int)es_pts.size() - 2);
        double f = (x - es_pts[i].x) / (es_pts[i+1].x - es_pts[i].x);
        double vx = es_pts[i].vx + f*(es_pts[i+1].vx - es_pts[i].vx);
        double vy = es_pts[i].vy + f*(es_pts[i+1].vy - es_pts[i].vy);
        double vn = std::hypot(vx, vy);
        return {vx/vn, vy/vn};
    };

    // Check tower entry at [x_star - d_core, x_star + d_core] across full thickness!
    {
        double qT = q1*z_top + q2*z_top*z_top + q3*z_top*z_top*z_top;
        double umin=1e9, umax=-1e9, emin=1e9, emax=-1e9, e1max=0, r3max=0;
        double del_s = (eval_env(yh_bin, x_star) * 1.15 + y_pad);
        auto [vx, vy] = get_es(x_star);
        double mm = hermite(cm_g, cdm_g, x_star);
        del_s /= (vy - mm * vx);
        double du_div = 0;
        for (int i = -10; i <= 10; ++i) {
            double x = x_star + d_core * (i / 10.0);
            double y = hermite(cy_g, cdy_g, x);
            double u_lo = 1e9, u_hi = -1e9;
            for (double et : {-del_s, 0.0, del_s}) {
                Hit h = integrate_down(x + et*vx, y + et*vy, 27.0, z_top, -mm, 1.0, 0.0, 0.0002);
                auto [u, s] = to_us(h.x, h.y);
                double e = s - qT * u;
                double wt1 = -c*(h.w1 + k1*h.w2), wt2 = -c*(h.w1 + k2*h.w2), wt3 = -c*h.w3;
                umin = std::min(umin, u); umax = std::max(umax, u);
                u_lo = std::min(u_lo, u); u_hi = std::max(u_hi, u);
                emin = std::min(emin, e); emax = std::max(emax, e);
                e1max = std::max(e1max, std::fabs(wt1/wt2 + qT));
                r3max = std::max(r3max, std::fabs(wt3/wt2));
            }
            du_div = std::max(du_div, u_hi - u_lo);
        }
        std::printf("Tower entry z=%.2f (del=%.2e): u=[%.4f,%.4f] du_div=%.2e e=[%.2e,%.2e] (rho_s=%.2e) |e1|<=%.2e (%.2e) |r3|<=%.2e (%.2e)\n",
                    z_top, del_s, umin, umax, du_div, emin, emax, rho_s, e1max, t_k1, r3max, t_k3);
    }

    // 5. Build x-grid: [x_min, x_star - d_core], single core cell [x_star - d_core, x_star + d_core],
    //    [x_star + d_core, x_max].
    double x_dl = x_star - d_core, x_dr = x_star + d_core;
    std::vector<double> xs;
    {
        std::vector<double> tmp;
        double x = x_dl;
        while (x > x_min + 1e-12) {
            tmp.push_back(x);
            double d = x_star - x;
            double step = std::min(h_max, grade_c * d);
            if (x - step < x_min + 0.3 * step) x = x_min;
            else x -= step;
        }
        tmp.push_back(x_min);
        std::reverse(tmp.begin(), tmp.end());
        xs = tmp;
    }
    int i_core = (int)xs.size() - 1;
    {
        double x = x_dr;
        while (x < x_max - 1e-12) {
            xs.push_back(x);
            double d = x - x_star;
            double step = std::min(h_max, grade_c * d);
            if (x + step > x_max - 0.3 * step) x = x_max;
            else x += step;
        }
        xs.push_back(x_max);
    }
    int K = (int)xs.size() - 1;
    std::printf("Grid: K = %d cells, i_core = %d, core = [%.10f, %.10f] (width %.3e)\n",
                K, i_core, xs[i_core], xs[i_core+1], xs[i_core+1] - xs[i_core]);

    // 6. Build knots (b_i, t_i)
    std::vector<double> bx(K+1), by(K+1), tx(K+1), ty(K+1), mm_k(K+1), mh_k(K+1);
    double min_del = 1e9, max_del = 0;
    for (int i = 0; i <= K; ++i) {
        double x = xs[i];
        double ym = hermite(cy_g, cdy_g, x);
        double mm = hermite(cm_g, cdm_g, x);
        double yh = eval_env(yh_bin, x);
        double mh = eval_env(mh_bin, x);
        auto [vx, vy] = get_es(x);
        double proj = vy - mm * vx;
        double del = (yh * 1.15 + y_pad) / proj;
        bx[i] = x - del * vx; by[i] = ym - del * vy;
        tx[i] = x + del * vx; ty[i] = ym + del * vy;
        mm_k[i] = mm; mh_k[i] = mh;
        min_del = std::min(min_del, del); max_del = std::max(max_del, del);
    }
    std::printf("delta along e^s in [%.2e, %.2e]\n", min_del, max_del);

    // 7. Saddle tower z_grid: m_up = 80 geometric slabs + 7 bottom slices
    int m_up = 80;
    std::vector<double> z_grid;
    z_grid.push_back(z_top);
    for (int j = 1; j < m_up; ++j)
        z_grid.push_back(z_top * std::pow(z_bot / z_top, double(j) / m_up));
    z_grid.push_back(z_bot);
    for (double zv : {0.0625, 0.03125, 0.015625, 0.0078125, 0.00390625, 0.001953125, -r_zm})
        z_grid.push_back(zv);

    // 7b. Fit degree-8 polynomial p(x) = sum_{d=0}^8 c_d * (x/8)^d to -e^s_x(x) / e^s_y(x)
    //     so omega(x, m) = 1 + p(x) * m kills slope-cone sensitivity along e^s(x).
    constexpr int DP = 8;
    double pcoef[DP + 1] = {};
    {
        double A[DP + 1][DP + 2] = {};
        for (int i = 0; i <= 1000; ++i) {
            double x = x_min + (x_max - x_min) * i / 1000.0;
            auto [vx, vy] = get_es(x);
            double val = -vx / vy;
            double z = x * 0.125;
            double pw[DP + 1]; pw[0] = 1.0;
            for (int d = 1; d <= DP; ++d) pw[d] = pw[d - 1] * z;
            for (int r = 0; r <= DP; ++r) {
                for (int c_ = 0; c_ <= DP; ++c_) A[r][c_] += pw[r] * pw[c_];
                A[r][DP + 1] += pw[r] * val;
            }
        }
        for (int i = 0; i <= DP; ++i) {
            int pv = i;
            for (int r = i + 1; r <= DP; ++r) if (std::fabs(A[r][i]) > std::fabs(A[pv][i])) pv = r;
            for (int c_ = i; c_ <= DP + 1; ++c_) std::swap(A[i][c_], A[pv][c_]);
            for (int r = 0; r <= DP; ++r) if (r != i) {
                double f = A[r][i] / A[i][i];
                for (int c_ = i; c_ <= DP + 1; ++c_) A[r][c_] -= f * A[i][c_];
            }
        }
        for (int i = 0; i <= DP; ++i) pcoef[i] = A[i][DP + 1] / A[i][i];
        double merr = 0.0;
        for (int i = 0; i <= K; ++i) {
            auto [vx, vy] = get_es(xs[i]);
            double z = xs[i] * 0.125;
            double s = pcoef[DP];
            for (int d = DP - 1; d >= 0; --d) s = s * z + pcoef[d];
            merr = std::max(merr, std::fabs(s - (-vx / vy)));
        }
        std::printf("POLY_P deg=%d max |p(x) - (-vx/vy)| = %.3e\n", DP, merr);
    }

    // 8. Write spec file (LORENZ_SPEC_V4)
    FILE* fp = std::fopen(out_path, "w");
    if (!fp) { std::perror("fopen"); return 1; }
    std::fprintf(fp, "LORENZ_SPEC_V4\n");
    std::fprintf(fp, "POLY_P %d", DP);
    for (int d = 0; d <= DP; ++d) std::fprintf(fp, " %a", pcoef[d]);
    std::fprintf(fp, "\n");
    std::fprintf(fp, "SADDLE_TOWER %a %a %a %a %a %a %a %d %zu\n",
                 r_u, rho_s, z_top, z_bot, r_zm, t_k1, t_k3, m_up, z_grid.size() - 1);
    for (double zv : z_grid) std::fprintf(fp, "%a\n", zv);
    std::fprintf(fp, "RIBBON %d\n", K);
    for (int i = 0; i <= K; ++i)
        std::fprintf(fp, "%a %a %a %a\n", bx[i], by[i], tx[i], ty[i]);
    double max_kap = 0, min_kap = 1e9;
    for (int i = 0; i < K; ++i) {
        double xm = 0.5 * (xs[i] + xs[i+1]);
        double m_cell = 0.5 * (mm_k[i] + mm_k[i+1]);
        double dm_cell = 0.5 * std::fabs(mm_k[i+1] - mm_k[i]) + std::max(mh_k[i], mh_k[i+1]) * 1.15;
        // Also account for x-span of tilted divider (del * |vx|) * |dm/dx|
        double dmdx = std::fabs(mm_k[i+1] - mm_k[i]) / std::max(xs[i+1] - xs[i], 1e-12);
        double tilt_x = 0.5 * std::max(std::fabs(tx[i]-bx[i]), std::fabs(tx[i+1]-bx[i+1]));
        double kap = kap_base + dm_cell + dmdx * tilt_x;
        // Slightly wider near x_min (where tower exit and near-x* land)
        if (xm < -3.0) kap = std::max(kap, 2.0 * kap_base + dm_cell + dmdx * tilt_x);
        int gd = (i == i_core) ? 1 : 0;
        // Heuristic u-reset hint (0 = none, -1 or +1 with u_val)
        int u_sgn = 0; double u_val = 0.0;
        if (!gd) {
            double d = std::fabs(xm - x_star);
            if (d < 0.08) { u_sgn = (i < i_core) ? -1 : 1; u_val = 0.5; }
            else if (d < 0.45) { u_sgn = (i < i_core) ? -1 : 1; u_val = 2.0; }
            else if (d < 1.2) { u_sgn = (i < i_core) ? -1 : 1; u_val = 4.0; }
        }
        max_kap = std::max(max_kap, kap); min_kap = std::min(min_kap, kap);
        std::fprintf(fp, "%a %a %d %d %a\n", m_cell, kap, gd, u_sgn, u_val);
    }
    std::fclose(fp);
    std::printf("kap in [%.2e, %.2e]; wrote %s\n", min_kap, max_kap, out_path);
    return 0;
}
