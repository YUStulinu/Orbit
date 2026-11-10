#include "coords.hpp"

#include "sgp4.hpp"

namespace orbit {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2 * kPi;
constexpr double kArcsec = kPi / (180.0 * 3600.0);
constexpr double kOmegaEarth = 7.292115146706979e-5;  // rad/s
constexpr double kA = 6378.137;                        // WGS-84 equatorial radius, km
constexpr double kF = 1.0 / 298.257223563;
constexpr double kE2 = kF * (2 - kF);

Vec3 rot1(const Vec3& v, double a) {
    double c = std::cos(a), s = std::sin(a);
    return {v.x, c * v.y + s * v.z, -s * v.y + c * v.z};
}
Vec3 rot2(const Vec3& v, double a) {
    double c = std::cos(a), s = std::sin(a);
    return {c * v.x - s * v.z, v.y, s * v.x + c * v.z};
}
Vec3 rot3(const Vec3& v, double a) {
    double c = std::cos(a), s = std::sin(a);
    return {c * v.x + s * v.y, -s * v.x + c * v.y, v.z};
}

void to_rotating(const Vec3& r, const Vec3& v, double theta, Vec3& r_ecef, Vec3& v_ecef) {
    r_ecef = rot3(r, theta);
    Vec3 vr = rot3(v, theta);
    Vec3 w{0, 0, kOmegaEarth};
    v_ecef = vr - w.cross(r_ecef);
}

// IAU-80 nutation: the 20 largest terms. Multipliers of (l, l', F, D, Omega); longitude and
// obliquity coefficients in 0.0001 arcsec (with rates per century).
struct NutTerm {
    int l, lp, f, d, om;
    double s, st, c, ct;
};
constexpr NutTerm kNut[] = {
    {0, 0, 0, 0, 1, -171996, -174.2, 92025, 8.9}, {0, 0, 2, -2, 2, -13187, -1.6, 5736, -3.1}, {0, 0, 2, 0, 2, -2274, -0.2, 977, -0.5},
    {0, 0, 0, 0, 2, 2062, 0.2, -895, 0.5},       {0, 1, 0, 0, 0, 1426, -3.4, 54, -0.1},      {1, 0, 0, 0, 0, 712, 0.1, -7, 0},
    {0, 1, 2, -2, 2, -517, 1.2, 224, -0.6},      {0, 0, 2, 0, 1, -386, -0.4, 200, 0},        {1, 0, 2, 0, 2, -301, 0, 129, -0.1},
    {0, -1, 2, -2, 2, 217, -0.5, -95, 0.3},      {1, 0, 0, -2, 0, -158, 0, -1, 0},           {0, 0, 2, -2, 1, 129, 0.1, -70, 0},
    {-1, 0, 2, 0, 2, 123, 0, -53, 0},            {1, 0, 0, 0, 1, 63, 0.1, -33, 0},           {0, 0, 0, 2, 0, 63, 0, -2, 0},
    {-1, 0, 2, 2, 2, -59, 0, 26, 0},             {-1, 0, 0, 0, 1, -58, -0.1, 32, 0},         {1, 0, 2, 0, 1, -51, 0, 27, 0},
    {2, 0, 0, -2, 0, 48, 0, 1, 0},               {-2, 0, 2, 0, 1, 46, 0, -24, 0},
};
}  // namespace

void teme_to_ecef(const Vec3& r, const Vec3& v, double jd_utc, Vec3& r_ecef, Vec3& v_ecef) {
    to_rotating(r, v, gmst(jd_utc), r_ecef, v_ecef);
}

void j2000_to_ecef(const Vec3& r, const Vec3& v, double jd_utc, Vec3& r_ecef, Vec3& v_ecef) {
    double t = (jd_utc + 69.184 / 86400.0 - 2451545.0) / 36525.0;  // TT centuries (TT - UTC = 69.184 s)
    // Precession.
    double zeta = (2306.2181 * t + 0.30188 * t * t + 0.017998 * t * t * t) * kArcsec;
    double theta = (2004.3109 * t - 0.42665 * t * t - 0.041833 * t * t * t) * kArcsec;
    double z = (2306.2181 * t + 1.09468 * t * t + 0.018203 * t * t * t) * kArcsec;
    auto precess = [&](const Vec3& a) { return rot3(rot2(rot3(a, -zeta), theta), -z); };
    // Nutation.
    auto deg = [](double d) { return std::fmod(d, 360.0) * kPi / 180.0; };
    double l = deg(134.96340251 + (1717915923.2178 * t + 31.8792 * t * t) / 3600.0);
    double lp = deg(357.52910918 + (129596581.0481 * t - 0.5532 * t * t) / 3600.0);
    double f = deg(93.27209062 + (1739527262.8478 * t - 12.7512 * t * t) / 3600.0);
    double d = deg(297.85019547 + (1602961601.2090 * t - 6.3706 * t * t) / 3600.0);
    double om = deg(125.04455501 + (-6962890.5431 * t + 7.4722 * t * t) / 3600.0);
    double dpsi = 0, deps = 0;
    for (const NutTerm& n : kNut) {
        double arg = n.l * l + n.lp * lp + n.f * f + n.d * d + n.om * om;
        dpsi += (n.s + n.st * t) * std::sin(arg);
        deps += (n.c + n.ct * t) * std::cos(arg);
    }
    dpsi *= 1e-4 * kArcsec;
    deps *= 1e-4 * kArcsec;
    double eps = (84381.448 - 46.8150 * t - 0.00059 * t * t + 0.001813 * t * t * t) * kArcsec;
    auto nutate = [&](const Vec3& a) { return rot1(rot3(rot1(a, eps), -dpsi), -(eps + deps)); };
    double gast = gmst(jd_utc) + dpsi * std::cos(eps);
    to_rotating(nutate(precess(r)), nutate(precess(v)), gast, r_ecef, v_ecef);
}

Geodetic ecef_to_geodetic(const Vec3& r) {
    Geodetic g;
    g.lon = std::atan2(r.y, r.x);
    double p = std::sqrt(r.x * r.x + r.y * r.y);
    double lat = std::atan2(r.z, p * (1 - kE2));
    for (int i = 0; i < 6; ++i) {
        double s = std::sin(lat);
        double n = kA / std::sqrt(1 - kE2 * s * s);
        lat = std::atan2(r.z + n * kE2 * s, p);
    }
    double s = std::sin(lat);
    double n = kA / std::sqrt(1 - kE2 * s * s);
    g.lat = lat;
    g.alt = std::fabs(std::cos(lat)) > 1e-10 ? p / std::cos(lat) - n : std::fabs(r.z) - n * (1 - kE2);
    return g;
}

Vec3 geodetic_to_ecef(const Geodetic& g) {
    double s = std::sin(g.lat), c = std::cos(g.lat);
    double n = kA / std::sqrt(1 - kE2 * s * s);
    return {(n + g.alt) * c * std::cos(g.lon), (n + g.alt) * c * std::sin(g.lon), (n * (1 - kE2) + g.alt) * s};
}

LookAngles look_angles(const Geodetic& o, const Vec3& r_ecef) {
    Vec3 d = r_ecef - geodetic_to_ecef(o);
    double sl = std::sin(o.lat), cl = std::cos(o.lat), so = std::sin(o.lon), co = std::cos(o.lon);
    // South-east-zenith components.
    double s = sl * co * d.x + sl * so * d.y - cl * d.z;
    double e = -so * d.x + co * d.y;
    double z = cl * co * d.x + cl * so * d.y + sl * d.z;
    LookAngles la;
    la.range = d.norm();
    la.el = std::asin(z / la.range);
    la.az = std::atan2(e, -s);
    if (la.az < 0) la.az += kTwoPi;
    return la;
}

Vec3 sun_position(double jd) {
    double t = (jd - 2451545.0) / 36525.0;
    double lmean = std::fmod(280.460 + 36000.77 * t, 360.0);
    double m = std::fmod(357.5277233 + 35999.05034 * t, 360.0) * kPi / 180.0;
    double lecl = (lmean + 1.914666471 * std::sin(m) + 0.019994643 * std::sin(2 * m)) * kPi / 180.0;
    double obl = (23.439291 - 0.0130042 * t) * kPi / 180.0;
    double rau = 1.000140612 - 0.016708617 * std::cos(m) - 0.000139589 * std::cos(2 * m);
    double rkm = rau * 149597870.7;
    return {rkm * std::cos(lecl), rkm * std::cos(obl) * std::sin(lecl), rkm * std::sin(obl) * std::sin(lecl)};
}

bool sunlit(const Vec3& r, const Vec3& sun) {
    Vec3 u = sun * (1.0 / sun.norm());
    double along = r.dot(u);
    if (along > 0) return true;
    Vec3 perp = r - u * along;
    return perp.norm() > kA;
}

}  // namespace orbit
