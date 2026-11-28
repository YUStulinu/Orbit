// Passes of a satellite over an observer.
#pragma once
#include <functional>
#include <string>
#include <vector>

#include "coords.hpp"
#include "sgp4.hpp"

namespace orbit {

struct Observer {
    double lat = 0, lon = 0;  // radians
    double alt = 0;           // km
};

struct Pass {
    double rise = 0, culminate = 0, set = 0;  // Julian dates (UTC): crossing 0 deg elevation, maximum, crossing back
    double max_el = 0, rise_az = 0, set_az = 0;
    bool visible = false;  // sunlit while the observer's sky is dark (sun below -6 deg) at some point
    // The visible part (when `visible`), from the path samples (about 10 s apart): when the satellite
    // can first and last be seen, where, and its highest elevation in between.
    double vis_start = 0, vis_end = 0;
    LookAngles vis_start_at{}, vis_end_at{};
    double vis_max_el = 0;
    std::vector<LookAngles> path;
};

// Where the satellite is (earth-fixed, km) at a Julian date; false when unknown.
using Ephemeris = std::function<bool(double jd, Vec3& r_ecef)>;

// An SGP4 ephemeris (TEME rotated to earth-fixed).
Ephemeris sgp4_ephemeris(Sgp4& s);

// Passes with any part between jd0 and jd1 whose maximum elevation is at least min_el (radians).
// Rise and set are found to 0.05 s by bisection, the maximum by golden-section search.
// `step_s` is the coarse search step (a fraction of the time a satellite stays above the horizon).
std::vector<Pass> find_passes(const Ephemeris& eph, const Observer& o, double jd0, double jd1, double min_el, double step_s);
std::vector<Pass> find_passes(Sgp4& s, const Observer& o, double jd0, double jd1, double min_el);

bool elevation_at(Sgp4& s, const Observer& o, double jd, LookAngles& out);

// A CCSDS OEM ephemeris (EME2000 state vectors), interpolated with 8-point Lagrange polynomials.
class OemEphemeris {
public:
    explicit OemEphemeris(const std::string& path);
    bool state_j2000(double jd, Vec3& r, Vec3& v) const;
    bool ecef(double jd, Vec3& r_ecef) const;
    double start() const { return jd_.front(); }
    double stop() const { return jd_.back(); }

private:
    std::vector<double> jd_;
    std::vector<Vec3> r_, v_;
};

}  // namespace orbit
