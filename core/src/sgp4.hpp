// SGP4/SDP4 orbit propagation from two-line element sets, written from the published
// algorithm (Hoots & Roehrich, Spacetrack Report #3, with the corrections of Vallado,
// Crawford, Hujsak & Kelso, "Revisiting Spacetrack Report #3", AIAA 2006-6753).
// Output frame: TEME (true equator, mean equinox), kilometres and km/s.
#pragma once
#include <string>

namespace orbit {

// WGS-72 constants, the ones SGP4 element sets are fitted with.
struct Gravity {
    double mu = 398600.8;            // km^3/s^2
    double radius = 6378.135;        // km
    double xke = 0.0;                // sqrt(mu) in earth radii^1.5 per minute
    double tumin = 0.0;              // minutes per time unit
    double j2 = 0.001082616;
    double j3 = -0.00000253881;
    double j4 = -0.00000165597;
    double j3oj2 = 0.0;
    Gravity();
};

struct Tle {
    std::string name;
    int satnum = 0;
    int epoch_year = 0;     // four digits
    double epoch_days = 0;  // day of year with fraction (1.0 = January 1, 0h)
    double jd_epoch = 0;    // Julian date of the epoch (UTC)
    double ndot = 0, nddot = 0, bstar = 0;
    double inclo = 0, nodeo = 0, ecco = 0, argpo = 0, mo = 0;  // radians
    double no_kozai = 0;                                       // radians per minute
};

// Parses the two element lines (the optional name line is passed separately).
Tle parse_tle(const std::string& line1, const std::string& line2, const std::string& name = "");

struct State {
    double r[3];
    double v[3];
};

class Sgp4 {
public:
    // mode 'a': the AFSPC operational settings (as the reference implementation's default),
    // 'i': the "improved" variant (different sidereal time and a node-angle fix).
    explicit Sgp4(const Tle& tle, char mode = 'a');
    // Propagates to `tsince` minutes after the epoch. Returns false on an error (see error()).
    bool propagate(double tsince, State& out);
    int error() const { return error_; }  // 0 ok; 1 eccentricity, 2 mean motion, 3 perturbed ecc, 4 semi-latus, 6 decayed
    bool deep_space() const { return method_ == 'd'; }
    const Tle& tle() const { return tle_; }
    double period_minutes() const;

private:
    void init();
    void dscom(double epoch, double ep, double argpp, double tc, double inclp, double nodep, double np);
    void dpper(double t, bool init, double& ep, double& inclp, double& nodep, double& argpp, double& mp);
    void dsinit(double t, double tc, double& em, double& argpm, double& inclm, double& mm, double& nm, double& nodem);
    void dspace(double t, double tc, double& em, double& argpm, double& inclm, double& mm, double& nodem, double& dndt, double& nm);

    Tle tle_;
    Gravity g_;
    char mode_;
    char method_ = 'n';
    int error_ = 0;
    // Near-earth terms.
    int isimp = 0;
    double no = 0, ao = 0, con41 = 0, con42 = 0, cc1 = 0, cc2 = 0, cc3 = 0, cc4 = 0, cc5 = 0, d2 = 0, d3 = 0, d4 = 0;
    double delmo = 0, eta = 0, argpdot = 0, omgcof = 0, sinmao = 0, t2cof = 0, t3cof = 0, t4cof = 0, t5cof = 0;
    double x1mth2 = 0, x7thm1 = 0, mdot = 0, nodedot = 0, xlcof = 0, xmcof = 0, nodecf = 0, aycof = 0, gsto = 0;
    // Deep-space terms.
    int irez = 0;
    double d2201 = 0, d2211 = 0, d3210 = 0, d3222 = 0, d4410 = 0, d4422 = 0, d5220 = 0, d5232 = 0, d5421 = 0, d5433 = 0;
    double dedt = 0, del1 = 0, del2 = 0, del3 = 0, didt = 0, dmdt = 0, dnodt = 0, domdt = 0;
    double e3 = 0, ee2 = 0, peo = 0, pgho = 0, pho = 0, pinco = 0, plo = 0, se2 = 0, se3 = 0, sgh2 = 0, sgh3 = 0, sgh4 = 0;
    double sh2 = 0, sh3 = 0, si2 = 0, si3 = 0, sl2 = 0, sl3 = 0, sl4 = 0, xfact = 0, xgh2 = 0, xgh3 = 0, xgh4 = 0;
    double xh2 = 0, xh3 = 0, xi2 = 0, xi3 = 0, xl2 = 0, xl3 = 0, xl4 = 0, xlamo = 0, zmol = 0, zmos = 0, atime = 0, xli = 0, xni = 0;
    // dscom outputs needed by dsinit.
    struct Common {
        double snodm, cnodm, sinim, cosim, sinomm, cosomm, day, em, emsq, gam, rtemsq;
        double s1, s2, s3, s4, s5, s6, s7, ss1, ss2, ss3, ss4, ss5, ss6, ss7;
        double sz1, sz2, sz3, sz11, sz12, sz13, sz21, sz22, sz23, sz31, sz32, sz33;
        double z1, z2, z3, z11, z12, z13, z21, z22, z23, z31, z32, z33, nm;
    } c_{};
    double xpidot = 0, eccsq = 0;
};

// Julian date from calendar date and time (UTC).
double julian_date(int year, int month, int day, int hour, int minute, double second);
// Greenwich mean sidereal time (IAU-82), radians, from a UT1 Julian date.
double gmst(double jd_ut1);

}  // namespace orbit
