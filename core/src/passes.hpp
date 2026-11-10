// Passes of a satellite over an observer.
#pragma once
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
    std::vector<LookAngles> path;
};

// Elevation of the satellite seen from the observer at a time; false when propagation fails.
bool elevation_at(Sgp4& s, const Observer& o, double jd, LookAngles& out);

// Passes with any part between jd0 and jd1 whose maximum elevation is at least min_el (radians).
// Rise and set are found to 0.1 s by bisection, the maximum by golden-section search.
std::vector<Pass> find_passes(Sgp4& s, const Observer& o, double jd0, double jd1, double min_el);

}  // namespace orbit
