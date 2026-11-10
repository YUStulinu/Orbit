// Coordinate frames: TEME (SGP4's output), J2000/EME2000, ECEF, WGS-84 geodetic, topocentric.
#pragma once
#include <cmath>

namespace orbit {

struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double k) const { return {x * k, y * k, z * k}; }
    double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    double norm() const { return std::sqrt(dot(*this)); }
    Vec3 cross(const Vec3& o) const { return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x}; }
};

struct Geodetic {
    double lat = 0, lon = 0;  // radians
    double alt = 0;           // km above the WGS-84 ellipsoid
};

// TEME -> earth-fixed, rotating by Greenwich mean sidereal time (UT1 taken as UTC; polar motion
// ignored). Velocity includes the earth's rotation.
void teme_to_ecef(const Vec3& r, const Vec3& v, double jd_utc, Vec3& r_ecef, Vec3& v_ecef);
// J2000 (EME2000) -> earth-fixed: IAU-76 precession, IAU-80 nutation (the 20 largest terms),
// apparent sidereal time. Accurate to well under a metre of rotation for this use.
void j2000_to_ecef(const Vec3& r, const Vec3& v, double jd_utc, Vec3& r_ecef, Vec3& v_ecef);

Geodetic ecef_to_geodetic(const Vec3& r);
Vec3 geodetic_to_ecef(const Geodetic& g);

struct LookAngles {
    double az = 0, el = 0;  // radians; azimuth from north, clockwise
    double range = 0;       // km
};
LookAngles look_angles(const Geodetic& observer, const Vec3& r_ecef);

// Sun position (low-precision almanac formula, ~0.01 deg), mean-of-date frame, km.
Vec3 sun_position(double jd);
// Whether a satellite (inertial position, km) is in sunlight: cylindrical earth shadow.
bool sunlit(const Vec3& r_sat, const Vec3& r_sun);

}  // namespace orbit
