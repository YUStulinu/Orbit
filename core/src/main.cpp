// orbit: command-line front end of the propagator.
//
//   orbit verify SGP4-VER.TLE [--mode a|i]
//       for each test case, the state at every step from start to stop (minutes, as listed after
//       line 2), as "satnum minutes x y z vx vy vz" lines; errors as "satnum minutes error N".
//   orbit propagate TLEFILE --catnr N --start ISO --minutes M --step S
//   orbit passes TLEFILE --lat --lon [--alt-m] --start ISO --hours H [--min-el D] [--catnr N,...]
//   orbit track TLEFILE --catnr N --start ISO --minutes M --step S     (geodetic ground track)
//   orbit positions TLEFILE --start ISO                                (all satellites, ECEF + geodetic)
//   orbit pairs TLEFILE PAIRSFILE        states of pairs of element sets at given times (TLE aging)
//   orbit oem-passes OEMFILE --lat --lon --start ISO --hours H      passes from a NASA OEM ephemeris
//   orbit oem-ecef OEMFILE --start ISO --minutes M --step S         earth-fixed positions from an OEM
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <algorithm>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "coords.hpp"
#include "passes.hpp"
#include "sgp4.hpp"

using namespace orbit;

namespace {

struct Entry {
    Tle tle;
    double start = 0, stop = 0, step = 0;  // verify-file extras
};

std::vector<Entry> read_tles(const std::string& path, bool verify_extras) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::vector<Entry> out;
    std::string line, name, l1;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        if (line[0] == '1' && line.size() >= 64) {
            l1 = line;
        } else if (line[0] == '2' && line.size() >= 63 && !l1.empty()) {
            Entry e;
            e.tle = parse_tle(l1, line.substr(0, 69), name);
            if (verify_extras && line.size() > 69) {
                std::istringstream extra(line.substr(69));
                extra >> e.start >> e.stop >> e.step;
            }
            out.push_back(e);
            l1.clear();
            name.clear();
        } else {
            name = line;
            while (!name.empty() && name.back() == ' ') name.pop_back();
            if (name.rfind("0 ", 0) == 0) name = name.substr(2);
        }
    }
    return out;
}

std::string arg(int argc, char** argv, const char* key, const std::string& def = "") {
    for (int i = 0; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], key) == 0) return argv[i + 1];
    return def;
}

std::set<int> catnrs(const std::string& s) {
    std::set<int> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ','))
        if (!tok.empty()) out.insert(std::stoi(tok));
    return out;
}

int cmd_verify(int argc, char** argv) {
    char mode = arg(argc, argv, "--mode", "a")[0];
    for (const Entry& e : read_tles(argv[2], true)) {
        Sgp4 s(e.tle, mode);
        auto emit = [&](double t) {
            State st;
            if (!s.propagate(t, st)) {
                std::printf("%d %.8f error %d\n", e.tle.satnum, t, s.error());
                return false;
            }
            std::printf("%d %.8f %.8f %.8f %.8f %.9f %.9f %.9f\n", e.tle.satnum, t, st.r[0], st.r[1], st.r[2], st.v[0], st.v[1], st.v[2]);
            return true;
        };
        if (s.error()) {
            std::printf("%d 0 error %d\n", e.tle.satnum, s.error());
            continue;
        }
        // The reference runs always start with the state at the epoch.
        bool ok = e.start == 0.0 || emit(0.0);
        double t = e.start;
        while (ok && t <= e.stop + 1e-9) {
            ok = emit(t);
            t += e.step;
        }
        // The reference runs also report the stop time when it is not on a step.
        if (ok && std::fabs(t - e.step - e.stop) > 1e-6) emit(e.stop);
    }
    return 0;
}

double parse_time(const std::string& iso) {
    int y, mo, d, h = 0, mi = 0;
    double s = 0;
    if (std::sscanf(iso.c_str(), "%d-%d-%dT%d:%d:%lf", &y, &mo, &d, &h, &mi, &s) < 3) throw std::runtime_error("bad time " + iso);
    return julian_date(y, mo, d, h, mi, s);
}

// A name as a JSON string body: quotes, backslashes and control characters escaped.
std::string json_escape(const std::string& s) {
    std::string out;
    for (unsigned char c : s) {
        if (c == '"' || c == '\\') out += '\\', out += char(c);
        else if (c < 0x20) out += ' ';
        else out += char(c);
    }
    return out;
}

std::string iso(double jd) {
    double day = jd + 0.5;
    long z = static_cast<long>(std::floor(day));
    double f = day - z;
    long a = z;
    if (z >= 2299161) {
        long alpha = static_cast<long>((z - 1867216.25) / 36524.25);
        a = z + 1 + alpha - alpha / 4;
    }
    long b = a + 1524;
    long c = static_cast<long>((b - 122.1) / 365.25);
    long dd = static_cast<long>(365.25 * c);
    long e = static_cast<long>((b - dd) / 30.6001);
    int dom = static_cast<int>(b - dd - static_cast<long>(30.6001 * e));
    int month = static_cast<int>(e < 14 ? e - 1 : e - 13);
    int year = static_cast<int>(month > 2 ? c - 4716 : c - 4715);
    double secs = std::round(f * 86400.0 * 10.0) / 10.0;
    int hh = static_cast<int>(secs / 3600);
    int mm = static_cast<int>((secs - hh * 3600) / 60);
    double ss = secs - hh * 3600 - mm * 60;
    char buf[64];
    std::snprintf(buf, sizeof buf, "%04d-%02d-%02dT%02d:%02d:%04.1fZ", year, month, dom, hh, mm, ss);
    return buf;
}

std::vector<Entry> selected(int argc, char** argv) {
    auto all = read_tles(argv[2], false);
    auto want = catnrs(arg(argc, argv, "--catnr"));
    if (want.empty()) return all;
    std::vector<Entry> out;
    for (auto& e : all)
        if (want.count(e.tle.satnum)) out.push_back(e);
    return out;
}

int cmd_propagate(int argc, char** argv) {
    double jd0 = parse_time(arg(argc, argv, "--start"));
    double minutes = std::stod(arg(argc, argv, "--minutes", "0"));
    double step = std::stod(arg(argc, argv, "--step", "1"));
    std::string frame = arg(argc, argv, "--frame", "teme");
    for (auto& e : selected(argc, argv)) {
        Sgp4 s(e.tle);
        for (double m = 0; m <= minutes + 1e-9; m += step) {
            double jd = jd0 + m / 1440.0;
            State st;
            if (!s.propagate((jd - e.tle.jd_epoch) * 1440.0, st)) break;
            Vec3 r{st.r[0], st.r[1], st.r[2]}, v{st.v[0], st.v[1], st.v[2]};
            if (frame == "ecef") {
                teme_to_ecef(r, v, jd, r, v);
            }
            std::printf("%d %.9f %.6f %.6f %.6f %.9f %.9f %.9f\n", e.tle.satnum, jd, r.x, r.y, r.z, v.x, v.y, v.z);
        }
    }
    return 0;
}

int cmd_track(int argc, char** argv) {
    double jd0 = parse_time(arg(argc, argv, "--start"));
    double minutes = std::stod(arg(argc, argv, "--minutes", "100"));
    double step = std::stod(arg(argc, argv, "--step", "1"));
    std::printf("[");
    bool first_sat = true;
    for (auto& e : selected(argc, argv)) {
        Sgp4 s(e.tle);
        std::printf("%s{\"catnr\":%d,\"name\":\"%s\",\"points\":[", first_sat ? "" : ",", e.tle.satnum, json_escape(e.tle.name).c_str());
        first_sat = false;
        bool first = true;
        for (double m = 0; m <= minutes + 1e-9; m += step) {
            double jd = jd0 + m / 1440.0;
            State st;
            if (!s.propagate((jd - e.tle.jd_epoch) * 1440.0, st)) break;
            Vec3 r{st.r[0], st.r[1], st.r[2]}, v{st.v[0], st.v[1], st.v[2]}, re, ve;
            teme_to_ecef(r, v, jd, re, ve);
            Geodetic g = ecef_to_geodetic(re);
            std::printf("%s[%.2f,%.4f,%.4f,%.1f]", first ? "" : ",", m, g.lat * 180 / M_PI, g.lon * 180 / M_PI, g.alt);
            first = false;
        }
        std::printf("]}");
    }
    std::printf("]\n");
    return 0;
}

int cmd_positions(int argc, char** argv) {
    double jd = parse_time(arg(argc, argv, "--start"));
    std::printf("[");
    bool first = true;
    for (auto& e : selected(argc, argv)) {
        Sgp4 s(e.tle);
        State st;
        if (!s.propagate((jd - e.tle.jd_epoch) * 1440.0, st)) continue;
        Vec3 r{st.r[0], st.r[1], st.r[2]}, v{st.v[0], st.v[1], st.v[2]}, re, ve;
        teme_to_ecef(r, v, jd, re, ve);
        Geodetic g = ecef_to_geodetic(re);
        std::printf("%s{\"catnr\":%d,\"name\":\"%s\",\"ecef\":[%.3f,%.3f,%.3f],\"vel\":[%.5f,%.5f,%.5f],\"lat\":%.4f,\"lon\":%.4f,\"alt\":%.2f}",
                    first ? "" : ",", e.tle.satnum, json_escape(e.tle.name).c_str(), re.x, re.y, re.z, ve.x, ve.y, ve.z, g.lat * 180 / M_PI, g.lon * 180 / M_PI, g.alt);
        first = false;
    }
    std::printf("]\n");
    return 0;
}

Observer observer_args(int argc, char** argv) {
    Observer obs;
    obs.lat = std::stod(arg(argc, argv, "--lat")) * M_PI / 180;
    obs.lon = std::stod(arg(argc, argv, "--lon")) * M_PI / 180;
    obs.alt = std::stod(arg(argc, argv, "--alt-m", "0")) / 1000.0;
    return obs;
}

void print_pass(bool first, int catnr, const std::string& name, const Pass& p) {
    std::printf("%s{\"catnr\":%d,\"name\":\"%s\",\"rise\":\"%s\",\"culminate\":\"%s\",\"set\":\"%s\",\"rise_jd\":%.8f,\"culminate_jd\":%.8f,"
                "\"set_jd\":%.8f,\"max_el\":%.3f,\"rise_az\":%.1f,\"set_az\":%.1f,\"visible\":%s,\"path\":[",
                first ? "" : ",", catnr, json_escape(name).c_str(), iso(p.rise).c_str(), iso(p.culminate).c_str(), iso(p.set).c_str(), p.rise, p.culminate, p.set,
                p.max_el * 180 / M_PI, p.rise_az * 180 / M_PI, p.set_az * 180 / M_PI, p.visible ? "true" : "false");
    for (size_t k = 0; k < p.path.size(); ++k) std::printf("%s[%.1f,%.2f]", k ? "," : "", p.path[k].az * 180 / M_PI, p.path[k].el * 180 / M_PI);
    std::printf("]");
    if (p.visible)
        std::printf(",\"visible_from\":\"%s\",\"visible_from_az\":%.1f,\"visible_from_el\":%.2f,\"visible_to\":\"%s\",\"visible_to_az\":%.1f,"
                    "\"visible_to_el\":%.2f,\"visible_max_el\":%.2f",
                    iso(p.vis_start).c_str(), p.vis_start_at.az * 180 / M_PI, p.vis_start_at.el * 180 / M_PI, iso(p.vis_end).c_str(),
                    p.vis_end_at.az * 180 / M_PI, p.vis_end_at.el * 180 / M_PI, p.vis_max_el * 180 / M_PI);
    std::printf("}");
}

int cmd_passes(int argc, char** argv) {
    Observer obs = observer_args(argc, argv);
    double jd0 = parse_time(arg(argc, argv, "--start"));
    double hours = std::stod(arg(argc, argv, "--hours", "24"));
    double min_el = std::stod(arg(argc, argv, "--min-el", "10")) * M_PI / 180;
    std::printf("[");
    bool first = true;
    for (auto& e : selected(argc, argv)) {
        Sgp4 s(e.tle);
        if (s.error()) continue;
        for (const Pass& p : find_passes(s, obs, jd0, jd0 + hours / 24.0, min_el)) {
            print_pass(first, e.tle.satnum, e.tle.name, p);
            first = false;
        }
    }
    std::printf("]\n");
    return 0;
}

// Passes computed from a CCSDS OEM ephemeris instead of element sets.
int cmd_oem_passes(int argc, char** argv) {
    OemEphemeris oem(argv[2]);
    Observer obs = observer_args(argc, argv);
    double jd0 = std::max(oem.start(), parse_time(arg(argc, argv, "--start")));
    double jd1 = std::min(oem.stop(), jd0 + std::stod(arg(argc, argv, "--hours", "24")) / 24.0);
    double min_el = std::stod(arg(argc, argv, "--min-el", "10")) * M_PI / 180;
    Ephemeris eph = [&oem](double jd, Vec3& r) { return oem.ecef(jd, r); };
    std::printf("[");
    bool first = true;
    for (const Pass& p : find_passes(eph, obs, jd0, jd1, min_el, 20.0)) {
        print_pass(first, 0, "OEM", p);
        first = false;
    }
    std::printf("]\n");
    return 0;
}

// Earth-fixed positions from an OEM file: "jd x y z".
int cmd_oem_ecef(int argc, char** argv) {
    OemEphemeris oem(argv[2]);
    double jd0 = parse_time(arg(argc, argv, "--start"));
    double minutes = std::stod(arg(argc, argv, "--minutes", "0"));
    double step = std::stod(arg(argc, argv, "--step", "1"));
    for (double m = 0; m <= minutes + 1e-9; m += step) {
        double jd = jd0 + m / 1440.0;
        Vec3 r;
        if (oem.ecef(jd, r)) std::printf("%.9f %.6f %.6f %.6f\n", jd, r.x, r.y, r.z);
    }
    return 0;
}

// For each line "i j jd" of PAIRSFILE: the TEME states of element sets i and j (0-based, in file
// order) at jd: "i j x y z vx vy vz x y z vx vy vz", or "i j error".
int cmd_pairs(int argc, char** argv) {
    if (argc < 4) throw std::runtime_error("usage: orbit pairs TLEFILE PAIRSFILE");
    auto all = read_tles(argv[2], false);
    std::vector<std::unique_ptr<Sgp4>> props(all.size());
    std::ifstream in(argv[3]);
    long i, j;
    double jd;
    while (in >> i >> j >> jd) {
        State a, b;
        bool ok = true;
        for (long k : {i, j}) {
            if (!props[k]) props[k] = std::make_unique<Sgp4>(all[k].tle);
        }
        ok = props[i]->propagate((jd - all[i].tle.jd_epoch) * 1440.0, a) && props[j]->propagate((jd - all[j].tle.jd_epoch) * 1440.0, b);
        if (!ok) {
            std::printf("%ld %ld error\n", i, j);
            continue;
        }
        std::printf("%ld %ld %.6f %.6f %.6f %.9f %.9f %.9f %.6f %.6f %.6f %.9f %.9f %.9f\n", i, j, a.r[0], a.r[1], a.r[2], a.v[0], a.v[1], a.v[2], b.r[0],
                    b.r[1], b.r[2], b.v[0], b.v[1], b.v[2]);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: orbit verify|propagate|track|positions|passes|pairs|oem-passes|oem-ecef FILE [options]\n");
        return 2;
    }
    try {
        std::string cmd = argv[1];
        if (cmd == "verify") return cmd_verify(argc, argv);
        if (cmd == "propagate") return cmd_propagate(argc, argv);
        if (cmd == "track") return cmd_track(argc, argv);
        if (cmd == "positions") return cmd_positions(argc, argv);
        if (cmd == "passes") return cmd_passes(argc, argv);
        if (cmd == "oem-passes") return cmd_oem_passes(argc, argv);
        if (cmd == "oem-ecef") return cmd_oem_ecef(argc, argv);
        if (cmd == "pairs") return cmd_pairs(argc, argv);
    } catch (const std::exception& ex) {
        std::fprintf(stderr, "error: %s\n", ex.what());
        return 1;
    }
    std::fprintf(stderr, "unknown command\n");
    return 2;
}
