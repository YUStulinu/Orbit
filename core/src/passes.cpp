#include "passes.hpp"

#include <cmath>

namespace orbit {

bool elevation_at(Sgp4& s, const Observer& o, double jd, LookAngles& out) {
    State st;
    if (!s.propagate((jd - s.tle().jd_epoch) * 1440.0, st)) return false;
    Vec3 r{st.r[0], st.r[1], st.r[2]}, v{st.v[0], st.v[1], st.v[2]}, re, ve;
    teme_to_ecef(r, v, jd, re, ve);
    out = look_angles({o.lat, o.lon, o.alt}, re);
    return true;
}

namespace {
double el(Sgp4& s, const Observer& o, double jd) {
    LookAngles la;
    return elevation_at(s, o, jd, la) ? la.el : -10.0;
}

// The time in [a, b] where elevation crosses zero (sign differs at the ends).
double crossing(Sgp4& s, const Observer& o, double a, double b) {
    double ea = el(s, o, a);
    for (int i = 0; i < 40 && (b - a) * 86400.0 > 0.05; ++i) {
        double m = 0.5 * (a + b);
        double em = el(s, o, m);
        if ((em > 0) == (ea > 0)) {
            a = m;
            ea = em;
        } else {
            b = m;
        }
    }
    return 0.5 * (a + b);
}

double golden_max(Sgp4& s, const Observer& o, double a, double b) {
    const double g = 0.6180339887498949;
    double c = b - g * (b - a), d = a + g * (b - a);
    double fc = el(s, o, c), fd = el(s, o, d);
    while ((b - a) * 86400.0 > 0.1) {
        if (fc > fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            fc = el(s, o, c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            fd = el(s, o, d);
        }
    }
    return 0.5 * (a + b);
}
}  // namespace

std::vector<Pass> find_passes(Sgp4& s, const Observer& o, double jd0, double jd1, double min_el) {
    std::vector<Pass> out;
    // Coarse step: a fraction of the time a low satellite spends above the horizon.
    double step = std::min(60.0, std::max(10.0, s.period_minutes() * 60.0 / 200.0)) / 86400.0;
    double t = jd0 - 0.1;  // start a little early so a pass in progress at jd0 is complete
    double prev = el(s, o, t);
    while (t < jd1) {
        double t2 = t + step;
        double e2 = el(s, o, t2);
        if (prev <= 0 && e2 > 0) {
            Pass p;
            p.rise = crossing(s, o, t, t2);
            // Follow the pass to its end.
            double u = t2, eu = e2;
            while (eu > 0 && u - p.rise < 1.0) {
                double u2 = u + step;
                double e3 = el(s, o, u2);
                if (e3 <= 0) {
                    p.set = crossing(s, o, u, u2);
                    break;
                }
                u = u2;
                eu = e3;
            }
            if (p.set == 0) p.set = u;
            t = p.set;
            prev = el(s, o, t + 1e-6);
            if (p.set < jd0) continue;
            p.culminate = golden_max(s, o, p.rise, p.set);
            LookAngles la;
            elevation_at(s, o, p.culminate, la);
            p.max_el = la.el;
            if (p.max_el < min_el) continue;
            elevation_at(s, o, p.rise, la);
            p.rise_az = la.az;
            elevation_at(s, o, p.set, la);
            p.set_az = la.az;
            // Path every ~10 s (at most 120 points) and optical visibility.
            int n = std::min(120, std::max(2, static_cast<int>((p.set - p.rise) * 86400.0 / 10.0)));
            Geodetic og{o.lat, o.lon, o.alt};
            for (int k = 0; k <= n; ++k) {
                double jd = p.rise + (p.set - p.rise) * k / n;
                State st;
                if (!s.propagate((jd - s.tle().jd_epoch) * 1440.0, st)) break;
                Vec3 r{st.r[0], st.r[1], st.r[2]}, v{st.v[0], st.v[1], st.v[2]}, re, ve;
                teme_to_ecef(r, v, jd, re, ve);
                LookAngles a = look_angles(og, re);
                p.path.push_back(a);
                Vec3 sun = sun_position(jd);
                if (!p.visible && a.el > 0 && sunlit(r, sun)) {
                    // Sun elevation for the observer: rotate the sun into the earth-fixed frame.
                    Vec3 se, sv;
                    teme_to_ecef(sun, Vec3{}, jd, se, sv);
                    if (look_angles(og, se).el < -6.0 * M_PI / 180.0) p.visible = true;
                }
            }
            out.push_back(p);
            continue;
        }
        t = t2;
        prev = e2;
    }
    return out;
}

}  // namespace orbit
