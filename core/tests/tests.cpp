// Unit tests: TLE parsing, known near-earth and deep-space states, coordinate round trips,
// look angles, the sun, and pass finding.
#include <cmath>
#include <cstdio>

#include "../src/coords.hpp"
#include "../src/passes.hpp"
#include "../src/sgp4.hpp"

using namespace orbit;

static int failures = 0;
#define CHECK(c, ...)                                                       \
    do {                                                                    \
        if (!(c)) {                                                         \
            ++failures;                                                     \
            std::fprintf(stderr, "FAIL %s:%d: %s ", __FILE__, __LINE__, #c); \
            std::fprintf(stderr, __VA_ARGS__);                              \
            std::fprintf(stderr, "\n");                                     \
        }                                                                   \
    } while (0)

int main() {
    // Satellite 5 from the verification set: reference states (km) at 0 and 4320 minutes.
    Tle t = parse_tle("1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753",
                      "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667");
    CHECK(t.satnum == 5 && t.epoch_year == 2000, "parse");
    CHECK(std::fabs(t.bstar - 0.28098e-4) < 1e-12, "bstar %g", t.bstar);
    Sgp4 s(t);
    State st;
    CHECK(s.propagate(0, st), "propagate");
    CHECK(std::fabs(st.r[0] - 7022.46529266) < 1e-6 && std::fabs(st.r[1] + 1400.08296755) < 1e-6 && std::fabs(st.r[2] - 0.03995155) < 1e-6,
          "r = %.8f %.8f %.8f", st.r[0], st.r[1], st.r[2]);
    CHECK(s.propagate(4320, st), "propagate 3 days");
    CHECK(std::fabs(st.r[0] + 9060.47373569) < 1e-6, "r(4320) x = %.8f", st.r[0]);

    // A deep-space case with the half-day resonance (satellite 08195).
    Tle d = parse_tle("1 08195U 75081A   06176.33215444  .00000099  00000-0  11873-3 0   813",
                      "2 08195  64.1586 279.0717 6877146 264.7651  20.2257  2.00491383225656");
    Sgp4 ds(d);
    CHECK(ds.deep_space(), "deep space");
    CHECK(ds.propagate(2880, st), "deep propagate");

    // Geodetic round trip; look angles straight up and due north.
    Geodetic g{0.7, -1.2, 0.35};
    Geodetic g2 = ecef_to_geodetic(geodetic_to_ecef(g));
    CHECK(std::fabs(g.lat - g2.lat) < 1e-12 && std::fabs(g.lon - g2.lon) < 1e-12 && std::fabs(g.alt - g2.alt) < 1e-9, "geodetic round trip");
    Geodetic high = g;
    high.alt += 500;
    LookAngles la = look_angles(g, geodetic_to_ecef(high));
    CHECK(std::fabs(la.el - M_PI / 2) < 1e-9 && std::fabs(la.range - 500) < 1e-9, "zenith el %f range %f", la.el, la.range);
    Geodetic north = g;
    north.lat += 0.01;
    double az = look_angles(g, geodetic_to_ecef(north)).az;
    CHECK(std::fabs(az) < 1e-3 || std::fabs(az - 2 * M_PI) < 1e-3, "north az %f", az);

    // Sun: declination near zero at the March equinox; the earth's shadow.
    Vec3 sun = sun_position(julian_date(2024, 3, 20, 3, 6, 0));
    CHECK(std::fabs(std::asin(sun.z / sun.norm())) < 0.2 * M_PI / 180, "equinox declination");
    CHECK(sunlit(Vec3{7000, 0, 0}, Vec3{1.5e8, 0, 0}) && !sunlit(Vec3{-7000, 0, 0}, Vec3{1.5e8, 0, 0}), "shadow");

    // Passes of satellite 5 over a mid-latitude observer.
    Observer o{45 * M_PI / 180, 26 * M_PI / 180, 0.1};
    auto passes = find_passes(s, o, t.jd_epoch, t.jd_epoch + 2, 10 * M_PI / 180);
    CHECK(!passes.empty(), "no passes");
    for (const Pass& p : passes) {
        CHECK(p.rise < p.culminate && p.culminate < p.set && p.max_el >= 10 * M_PI / 180, "pass order");
        LookAngles a;
        elevation_at(s, o, p.rise, a);
        CHECK(std::fabs(a.el) < 1e-3, "rise elevation %g", a.el);
        if (p.visible)
            CHECK(p.rise <= p.vis_start && p.vis_start <= p.vis_end && p.vis_end <= p.set && p.vis_max_el <= p.max_el + 1e-9 &&
                      p.vis_start_at.el > 0 && p.vis_end_at.el > 0,
                  "visible part inside the pass");
    }

    // The ISS over Bucharest on 10-12 November 2026: the evening passes are visible, the night ones
    // are in the earth's shadow, and some "visible" passes are seen only for seconds near the horizon.
    Tle iss = parse_tle("1 25544U 98067A   26314.17503267  .00009346  00000+0  17575-3 0  9996",
                        "2 25544  51.6322 297.6644 0007292   8.9462 351.1656 15.49289712594382", "ISS (ZARYA)");
    Sgp4 si(iss);
    Observer buc{44.43 * M_PI / 180, 26.10 * M_PI / 180, 0.08};
    double jd = julian_date(2026, 11, 10, 4, 0, 0);
    int visible = 0, low = 0, n = 0;
    for (const Pass& p : find_passes(si, buc, jd, jd + 3, 10 * M_PI / 180)) {
        ++n;
        if (!p.visible) continue;
        ++visible;
        CHECK(p.rise <= p.vis_start && p.vis_start <= p.vis_end && p.vis_end <= p.set && p.vis_max_el <= p.max_el + 1e-9,
              "visible part inside the pass");
        low += p.vis_max_el < 5 * M_PI / 180;
    }
    CHECK(visible > 0 && visible < n && low > 0, "visible %d of %d, %d only near the horizon", visible, n, low);
    if (failures) {
        std::fprintf(stderr, "%d failures\n", failures);
        return 1;
    }
    std::printf("all tests passed\n");
    return 0;
}
