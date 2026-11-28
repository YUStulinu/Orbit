#include "passes.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>

namespace orbit {

Ephemeris sgp4_ephemeris(Sgp4& s) {
    return [&s](double jd, Vec3& out) {
        State st;
        if (!s.propagate((jd - s.tle().jd_epoch) * 1440.0, st)) return false;
        Vec3 r{st.r[0], st.r[1], st.r[2]}, v{st.v[0], st.v[1], st.v[2]}, ve;
        teme_to_ecef(r, v, jd, out, ve);
        return true;
    };
}

bool elevation_at(Sgp4& s, const Observer& o, double jd, LookAngles& out) {
    Vec3 r;
    if (!sgp4_ephemeris(s)(jd, r)) return false;
    out = look_angles({o.lat, o.lon, o.alt}, r);
    return true;
}

namespace {
struct Elev {
    const Ephemeris& eph;
    Geodetic og;
    double operator()(double jd) const {
        Vec3 r;
        return eph(jd, r) ? look_angles(og, r).el : -10.0;
    }
};

double crossing(const Elev& el, double a, double b) {
    double ea = el(a);
    for (int i = 0; i < 40 && (b - a) * 86400.0 > 0.05; ++i) {
        double m = 0.5 * (a + b);
        double em = el(m);
        if ((em > 0) == (ea > 0)) {
            a = m;
            ea = em;
        } else {
            b = m;
        }
    }
    return 0.5 * (a + b);
}

double golden_max(const Elev& el, double a, double b) {
    const double g = 0.6180339887498949;
    double c = b - g * (b - a), d = a + g * (b - a);
    double fc = el(c), fd = el(d);
    while ((b - a) * 86400.0 > 0.1) {
        if (fc > fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            fc = el(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            fd = el(d);
        }
    }
    return 0.5 * (a + b);
}
}  // namespace

std::vector<Pass> find_passes(const Ephemeris& eph, const Observer& o, double jd0, double jd1, double min_el, double step_s) {
    std::vector<Pass> out;
    Elev el{eph, {o.lat, o.lon, o.alt}};
    const double step = step_s / 86400.0;
    double t = jd0;
    double prev = el(t);
    if (prev > 0) {
        // Already above the horizon at the start: walk back to the rise.
        while (prev > 0 && jd0 - t < 0.1) {
            t -= step;
            prev = el(t);
        }
    }
    while (t < jd1) {
        double t2 = t + step;
        double e2 = el(t2);
        if (prev <= 0 && e2 > 0) {
            Pass p;
            p.rise = crossing(el, t, t2);
            double u = t2;
            while (u - p.rise < 1.0) {
                double u2 = u + step;
                if (el(u2) <= 0) {
                    p.set = crossing(el, u, u2);
                    break;
                }
                u = u2;
            }
            if (p.set == 0) p.set = u;
            t = p.set;
            prev = el(t + 1e-6);
            p.culminate = golden_max(el, p.rise, p.set);
            p.max_el = el(p.culminate);
            if (p.max_el < min_el) continue;
            Geodetic og{o.lat, o.lon, o.alt};
            Vec3 r;
            eph(p.rise, r);
            p.rise_az = look_angles(og, r).az;
            eph(p.set, r);
            p.set_az = look_angles(og, r).az;
            // Path every ~10 s (at most 120 points) and optical visibility.
            int n = std::min(120, std::max(2, static_cast<int>((p.set - p.rise) * 86400.0 / 10.0)));
            for (int k = 0; k <= n; ++k) {
                double jd = p.rise + (p.set - p.rise) * k / n;
                if (!eph(jd, r)) break;
                LookAngles a = look_angles(og, r);
                p.path.push_back(a);
                if (a.el > 0) {
                    Vec3 sun_e, sv;
                    teme_to_ecef(sun_position(jd), Vec3{}, jd, sun_e, sv);
                    if (sunlit(r, sun_e) && look_angles(og, sun_e).el < -6.0 * M_PI / 180.0) {
                        if (!p.visible) p.vis_start = jd, p.vis_start_at = a;
                        p.visible = true;
                        p.vis_end = jd, p.vis_end_at = a;
                        p.vis_max_el = std::max(p.vis_max_el, a.el);
                    }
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

std::vector<Pass> find_passes(Sgp4& s, const Observer& o, double jd0, double jd1, double min_el) {
    double step = std::min(60.0, std::max(10.0, s.period_minutes() * 60.0 / 200.0));
    return find_passes(sgp4_ephemeris(s), o, jd0, jd1, min_el, step);
}

// ---------------------------------------------------------------- OEM files

OemEphemeris::OemEphemeris(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line;
    while (std::getline(in, line)) {
        int y, mo, d, h, mi;
        double s;
        Vec3 r, v;
        if (std::sscanf(line.c_str(), "%d-%d-%dT%d:%d:%lf %lf %lf %lf %lf %lf %lf", &y, &mo, &d, &h, &mi, &s, &r.x, &r.y, &r.z, &v.x, &v.y,
                        &v.z) == 12) {
            jd_.push_back(julian_date(y, mo, d, h, mi, s));
            r_.push_back(r);
            v_.push_back(v);
        }
    }
    if (jd_.size() < 8) throw std::runtime_error("no states in " + path);
}

bool OemEphemeris::state_j2000(double jd, Vec3& r, Vec3& v) const {
    if (jd < jd_.front() || jd > jd_.back()) return false;
    size_t i = static_cast<size_t>(std::upper_bound(jd_.begin(), jd_.end(), jd) - jd_.begin());
    // Eight points around jd (four on each side where possible).
    size_t lo = i >= 4 ? i - 4 : 0;
    lo = std::min(lo, jd_.size() - 8);
    r = v = Vec3{};
    for (size_t k = lo; k < lo + 8; ++k) {
        double w = 1.0;
        for (size_t m = lo; m < lo + 8; ++m)
            if (m != k) w *= (jd - jd_[m]) / (jd_[k] - jd_[m]);
        r = r + r_[k] * w;
        v = v + v_[k] * w;
    }
    return true;
}

bool OemEphemeris::ecef(double jd, Vec3& out) const {
    Vec3 r, v, ve;
    if (!state_j2000(jd, r, v)) return false;
    j2000_to_ecef(r, v, jd, out, ve);
    return true;
}

}  // namespace orbit
