#include "sgp4.hpp"

#include <cmath>
#include <stdexcept>

namespace orbit {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;
constexpr double kDeg2Rad = kPi / 180.0;
constexpr double kX2o3 = 2.0 / 3.0;

double field(const std::string& s, size_t a, size_t n) {
    std::string t = s.substr(a, n);
    size_t k = t.find_first_not_of(' ');
    if (k == std::string::npos) return 0.0;
    return std::stod(t);
}

// "-11606-4" style: an implied leading decimal point and an exponent.
double implied_decimal(const std::string& s, size_t a, size_t n) {
    std::string t = s.substr(a, n);
    while (!t.empty() && t[0] == ' ') t.erase(0, 1);
    if (t.empty()) return 0.0;
    char sign = '+';
    if (t[0] == '-' || t[0] == '+') {
        sign = t[0];
        t.erase(0, 1);
    }
    size_t e = t.find_first_of("+-", 1);
    std::string mant = t.substr(0, e), expo = e == std::string::npos ? "0" : t.substr(e);
    while (!mant.empty() && mant.back() == ' ') mant.pop_back();
    double v = std::stod("0." + mant) * std::pow(10.0, std::stoi(expo));
    return sign == '-' ? -v : v;
}
}  // namespace

Gravity::Gravity() {
    xke = 60.0 / std::sqrt(radius * radius * radius / mu);
    tumin = 1.0 / xke;
    j3oj2 = j3 / j2;
}

double julian_date(int year, int month, int day, int hour, int minute, double second) {
    return 367.0 * year - std::floor(7 * (year + std::floor((month + 9) / 12.0)) * 0.25) + std::floor(275 * month / 9.0) + day +
           1721013.5 + ((second / 60.0 + minute) / 60.0 + hour) / 24.0;
}

double gmst(double jd_ut1) {
    double t = (jd_ut1 - 2451545.0) / 36525.0;
    double sec = -6.2e-6 * t * t * t + 0.093104 * t * t + (876600.0 * 3600.0 + 8640184.812866) * t + 67310.54841;
    double g = std::fmod(sec * kDeg2Rad / 240.0, kTwoPi);
    return g < 0 ? g + kTwoPi : g;
}

Tle parse_tle(const std::string& l1, const std::string& l2, const std::string& name) {
    if (l1.size() < 64 || l2.size() < 63 || l1[0] != '1' || l2[0] != '2') throw std::runtime_error("not a two-line element set");
    Tle t;
    t.name = name;
    t.satnum = static_cast<int>(field(l1, 2, 5));
    int yy = static_cast<int>(field(l1, 18, 2));
    t.epoch_year = yy < 57 ? 2000 + yy : 1900 + yy;
    t.epoch_days = field(l1, 20, 12);
    t.ndot = field(l1, 33, 10);
    t.nddot = implied_decimal(l1, 44, 8);
    t.bstar = implied_decimal(l1, 53, 8);
    t.inclo = field(l2, 8, 8) * kDeg2Rad;
    t.nodeo = field(l2, 17, 8) * kDeg2Rad;
    t.ecco = std::stod("0." + l2.substr(26, 7));
    t.argpo = field(l2, 34, 8) * kDeg2Rad;
    t.mo = field(l2, 43, 8) * kDeg2Rad;
    double revs_per_day = field(l2, 52, 11);
    const double xpdotp = 1440.0 / kTwoPi;  // rev/day -> rad/min
    t.no_kozai = revs_per_day / xpdotp;
    t.ndot /= xpdotp * 1440.0;
    t.nddot /= xpdotp * 1440.0 * 1440.0;
    // Julian date of 0h on January 1, then the day of year.
    t.jd_epoch = julian_date(t.epoch_year, 1, 1, 0, 0, 0.0) + t.epoch_days - 1.0;
    return t;
}

Sgp4::Sgp4(const Tle& tle, char mode) : tle_(tle), mode_(mode) { init(); }

double Sgp4::period_minutes() const { return kTwoPi / no; }

// ---------------------------------------------------------------- initialisation

void Sgp4::init() {
    const Tle& t = tle_;
    const double ss = 78.0 / g_.radius + 1.0;
    const double qzms2t = std::pow((120.0 - 78.0) / g_.radius, 4);
    const double temp4 = 1.5e-12;
    const double epoch = t.jd_epoch - 2433281.5;  // days since 1950 January 0
    const double ecco = t.ecco, inclo = t.inclo, argpo = t.argpo, mo = t.mo, nodeo = t.nodeo, bstar = t.bstar;

    // initl: recover the original (Brouwer) mean motion and semi-major axis.
    eccsq = ecco * ecco;
    double omeosq = 1.0 - eccsq;
    double rteosq = std::sqrt(omeosq);
    double cosio = std::cos(inclo);
    double cosio2 = cosio * cosio;
    double ak = std::pow(g_.xke / t.no_kozai, kX2o3);
    double d1 = 0.75 * g_.j2 * (3.0 * cosio2 - 1.0) / (rteosq * omeosq);
    double del = d1 / (ak * ak);
    double adel = ak * (1.0 - del * del - del * (1.0 / 3.0 + 134.0 * del * del / 81.0));
    del = d1 / (adel * adel);
    no = t.no_kozai / (1.0 + del);
    ao = std::pow(g_.xke / no, kX2o3);
    double sinio = std::sin(inclo);
    double po = ao * omeosq;
    con42 = 1.0 - 5.0 * cosio2;
    con41 = -con42 - cosio2 - cosio2;
    double posq = po * po;
    double rp = ao * (1.0 - ecco);
    if (mode_ == 'a') {
        // The operational sidereal time: a polynomial from 1970.
        double ts70 = epoch - 7305.0;
        double ds70 = std::floor(ts70 + 1.0e-8);
        double tfrac = ts70 - ds70;
        const double c1 = 1.72027916940703639e-2, thgr70 = 1.7321343856509374, fk5r = 5.07551419432269442e-15;
        const double c1p2p = c1 + kTwoPi;
        gsto = std::fmod(thgr70 + c1 * ds70 + c1p2p * tfrac + ts70 * ts70 * fk5r, kTwoPi);
        if (gsto < 0.0) gsto += kTwoPi;
    } else {
        gsto = gmst(epoch + 2433281.5);
    }

    error_ = 0;
    if (omeosq >= 0.0 || no >= 0.0) {
        isimp = rp < 220.0 / g_.radius + 1.0 ? 1 : 0;
        double sfour = ss, qzms24 = qzms2t;
        double perige = (rp - 1.0) * g_.radius;
        // A low perigee changes the atmospheric model's parameters.
        if (perige < 156.0) {
            sfour = perige - 78.0;
            if (perige < 98.0) sfour = 20.0;
            qzms24 = std::pow((120.0 - sfour) / g_.radius, 4);
            sfour = sfour / g_.radius + 1.0;
        }
        double pinvsq = 1.0 / posq;
        double tsi = 1.0 / (ao - sfour);
        eta = ao * ecco * tsi;
        double etasq = eta * eta;
        double eeta = ecco * eta;
        double psisq = std::fabs(1.0 - etasq);
        double coef = qzms24 * std::pow(tsi, 4);
        double coef1 = coef / std::pow(psisq, 3.5);
        cc2 = coef1 * no * (ao * (1.0 + 1.5 * etasq + eeta * (4.0 + etasq)) + 0.375 * g_.j2 * tsi / psisq * con41 * (8.0 + 3.0 * etasq * (8.0 + etasq)));
        cc1 = bstar * cc2;
        cc3 = 0.0;
        if (ecco > 1.0e-4) cc3 = -2.0 * coef * tsi * g_.j3oj2 * no * sinio / ecco;
        x1mth2 = 1.0 - cosio2;
        cc4 = 2.0 * no * coef1 * ao * omeosq *
              (eta * (2.0 + 0.5 * etasq) + ecco * (0.5 + 2.0 * etasq) -
               g_.j2 * tsi / (ao * psisq) *
                   (-3.0 * con41 * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta)) + 0.75 * x1mth2 * (2.0 * etasq - eeta * (1.0 + etasq)) * std::cos(2.0 * argpo)));
        cc5 = 2.0 * coef1 * ao * omeosq * (1.0 + 2.75 * (etasq + eeta) + eeta * etasq);
        double cosio4 = cosio2 * cosio2;
        double temp1 = 1.5 * g_.j2 * pinvsq * no;
        double temp2 = 0.5 * temp1 * g_.j2 * pinvsq;
        double temp3 = -0.46875 * g_.j4 * pinvsq * pinvsq * no;
        mdot = no + 0.5 * temp1 * rteosq * con41 + 0.0625 * temp2 * rteosq * (13.0 - 78.0 * cosio2 + 137.0 * cosio4);
        argpdot = -0.5 * temp1 * con42 + 0.0625 * temp2 * (7.0 - 114.0 * cosio2 + 395.0 * cosio4) + temp3 * (3.0 - 36.0 * cosio2 + 49.0 * cosio4);
        double xhdot1 = -temp1 * cosio;
        nodedot = xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * cosio2) + 2.0 * temp3 * (3.0 - 7.0 * cosio2)) * cosio;
        xpidot = argpdot + nodedot;
        omgcof = bstar * cc3 * std::cos(argpo);
        xmcof = 0.0;
        if (ecco > 1.0e-4) xmcof = -kX2o3 * coef * bstar / eeta;
        nodecf = 3.5 * omeosq * xhdot1 * cc1;
        t2cof = 1.5 * cc1;
        if (std::fabs(cosio + 1.0) > 1.5e-12)
            xlcof = -0.25 * g_.j3oj2 * sinio * (3.0 + 5.0 * cosio) / (1.0 + cosio);
        else
            xlcof = -0.25 * g_.j3oj2 * sinio * (3.0 + 5.0 * cosio) / temp4;
        aycof = -0.5 * g_.j3oj2 * sinio;
        delmo = std::pow(1.0 + eta * std::cos(mo), 3);
        sinmao = std::sin(mo);
        x7thm1 = 7.0 * cosio2 - 1.0;

        // Deep space: periods of 225 minutes or more.
        if (kTwoPi / no >= 225.0) {
            method_ = 'd';
            isimp = 1;
            double tc = 0.0;
            double inclm = inclo;
            dscom(epoch, ecco, argpo, tc, inclo, nodeo, no);
            double ep = ecco, inclp = inclo, nodep = nodeo, argpp = argpo, mp = mo;
            dpper(0.0, true, ep, inclp, nodep, argpp, mp);
            double argpm = 0.0, nodem = 0.0, mm = 0.0, em = c_.em, nm = c_.nm;
            dsinit(0.0, tc, em, argpm, inclm, mm, nm, nodem);
        }

        if (isimp != 1) {
            double cc1sq = cc1 * cc1;
            d2 = 4.0 * ao * tsi * cc1sq;
            double temp = d2 * tsi * cc1 / 3.0;
            d3 = (17.0 * ao + sfour) * temp;
            d4 = 0.5 * temp * ao * tsi * (221.0 * ao + 31.0 * sfour) * cc1;
            t3cof = d2 + 2.0 * cc1sq;
            t4cof = 0.25 * (3.0 * d3 + cc1 * (12.0 * d2 + 10.0 * cc1sq));
            t5cof = 0.2 * (3.0 * d4 + 12.0 * cc1 * d3 + 6.0 * d2 * d2 + 15.0 * cc1sq * (2.0 * d2 + cc1sq));
        }
    }
    State s;
    propagate(0.0, s);  // sets error_ for element sets that fail immediately
}

// ---------------------------------------------------------------- propagation

bool Sgp4::propagate(double t, State& out) {
    const double temp4 = 1.5e-12;
    const double vkmpersec = g_.radius * g_.xke / 60.0;
    error_ = 0;
    const Tle& e = tle_;

    // Secular gravity and atmospheric drag.
    double xmdf = e.mo + mdot * t;
    double argpdf = e.argpo + argpdot * t;
    double nodedf = e.nodeo + nodedot * t;
    double argpm = argpdf;
    double mm = xmdf;
    double t2 = t * t;
    double nodem = nodedf + nodecf * t2;
    double tempa = 1.0 - cc1 * t;
    double tempe = e.bstar * cc4 * t;
    double templ = t2cof * t2;
    if (isimp != 1) {
        double delomg = omgcof * t;
        double delmtemp = 1.0 + eta * std::cos(xmdf);
        double delm = xmcof * (delmtemp * delmtemp * delmtemp - delmo);
        double temp = delomg + delm;
        mm = xmdf + temp;
        argpm = argpdf - temp;
        double t3 = t2 * t, t4 = t3 * t;
        tempa = tempa - d2 * t2 - d3 * t3 - d4 * t4;
        tempe = tempe + e.bstar * cc5 * (std::sin(mm) - sinmao);
        templ = templ + t3cof * t3 + t4 * (t4cof + t * t5cof);
    }
    double nm = no;
    double em = e.ecco;
    double inclm = e.inclo;
    if (method_ == 'd') {
        double dndt = 0.0;
        dspace(t, t, em, argpm, inclm, mm, nodem, dndt, nm);
    }
    if (nm <= 0.0) {
        error_ = 2;
        return false;
    }
    double am = std::pow(g_.xke / nm, kX2o3) * tempa * tempa;
    nm = g_.xke / std::pow(am, 1.5);
    em = em - tempe;
    if (em >= 1.0 || em < -0.001) {
        error_ = 1;
        return false;
    }
    if (em < 1.0e-6) em = 1.0e-6;
    mm = mm + no * templ;
    double xlm = mm + argpm + nodem;
    nodem = std::fmod(nodem, kTwoPi);
    argpm = std::fmod(argpm, kTwoPi);
    xlm = std::fmod(xlm, kTwoPi);
    mm = std::fmod(xlm - argpm - nodem, kTwoPi);

    // Lunar-solar periodics.
    double sinim = std::sin(inclm), cosim = std::cos(inclm);
    double ep = em, xincp = inclm, argpp = argpm, nodep = nodem, mp = mm;
    double sinip = sinim, cosip = cosim;
    if (method_ == 'd') {
        dpper(t, false, ep, xincp, nodep, argpp, mp);
        if (xincp < 0.0) {
            xincp = -xincp;
            nodep += kPi;
            argpp -= kPi;
        }
        if (ep < 0.0 || ep > 1.0) {
            error_ = 3;
            return false;
        }
        sinip = std::sin(xincp);
        cosip = std::cos(xincp);
        aycof = -0.5 * g_.j3oj2 * sinip;
        if (std::fabs(cosip + 1.0) > 1.5e-12)
            xlcof = -0.25 * g_.j3oj2 * sinip * (3.0 + 5.0 * cosip) / (1.0 + cosip);
        else
            xlcof = -0.25 * g_.j3oj2 * sinip * (3.0 + 5.0 * cosip) / temp4;
    }

    // Long-period periodics.
    double axnl = ep * std::cos(argpp);
    double temp = 1.0 / (am * (1.0 - ep * ep));
    double aynl = ep * std::sin(argpp) + temp * aycof;
    double xl = mp + argpp + nodep + temp * xlcof * axnl;

    // Kepler's equation.
    double u = std::fmod(xl - nodep, kTwoPi);
    double eo1 = u, tem5 = 9999.9, sineo1 = 0, coseo1 = 0;
    int ktr = 1;
    while (std::fabs(tem5) >= 1.0e-12 && ktr <= 10) {
        sineo1 = std::sin(eo1);
        coseo1 = std::cos(eo1);
        tem5 = 1.0 - coseo1 * axnl - sineo1 * aynl;
        tem5 = (u - aynl * coseo1 + axnl * sineo1 - eo1) / tem5;
        if (std::fabs(tem5) >= 0.95) tem5 = tem5 > 0.0 ? 0.95 : -0.95;
        eo1 += tem5;
        ++ktr;
    }

    // Short-period periodics.
    double ecose = axnl * coseo1 + aynl * sineo1;
    double esine = axnl * sineo1 - aynl * coseo1;
    double el2 = axnl * axnl + aynl * aynl;
    double pl = am * (1.0 - el2);
    if (pl < 0.0) {
        error_ = 4;
        return false;
    }
    double rl = am * (1.0 - ecose);
    double rdotl = std::sqrt(am) * esine / rl;
    double rvdotl = std::sqrt(pl) / rl;
    double betal = std::sqrt(1.0 - el2);
    temp = esine / (1.0 + betal);
    double sinu = am / rl * (sineo1 - aynl - axnl * temp);
    double cosu = am / rl * (coseo1 - axnl + aynl * temp);
    double su = std::atan2(sinu, cosu);
    double sin2u = (cosu + cosu) * sinu;
    double cos2u = 1.0 - 2.0 * sinu * sinu;
    temp = 1.0 / pl;
    double temp1 = 0.5 * g_.j2 * temp;
    double temp2 = temp1 * temp;
    double lcon41 = con41, lx1mth2 = x1mth2, lx7thm1 = x7thm1;
    if (method_ == 'd') {
        double cosisq = cosip * cosip;
        lcon41 = 3.0 * cosisq - 1.0;
        lx1mth2 = 1.0 - cosisq;
        lx7thm1 = 7.0 * cosisq - 1.0;
    }
    double mrt = rl * (1.0 - 1.5 * temp2 * betal * lcon41) + 0.5 * temp1 * lx1mth2 * cos2u;
    su = su - 0.25 * temp2 * lx7thm1 * sin2u;
    double xnode = nodep + 1.5 * temp2 * cosip * sin2u;
    double xinc = xincp + 1.5 * temp2 * cosip * sinip * cos2u;
    double mvt = rdotl - nm * temp1 * lx1mth2 * sin2u / g_.xke;
    double rvdot = rvdotl + nm * temp1 * (lx1mth2 * cos2u + 1.5 * lcon41) / g_.xke;

    // Orientation vectors.
    double sinsu = std::sin(su), cossu = std::cos(su);
    double snod = std::sin(xnode), cnod = std::cos(xnode);
    double sini = std::sin(xinc), cosi = std::cos(xinc);
    double xmx = -snod * cosi, xmy = cnod * cosi;
    double ux = xmx * sinsu + cnod * cossu, uy = xmy * sinsu + snod * cossu, uz = sini * sinsu;
    double vx = xmx * cossu - cnod * sinsu, vy = xmy * cossu - snod * sinsu, vz = sini * cossu;
    out.r[0] = mrt * ux * g_.radius;
    out.r[1] = mrt * uy * g_.radius;
    out.r[2] = mrt * uz * g_.radius;
    out.v[0] = (mvt * ux + rvdot * vx) * vkmpersec;
    out.v[1] = (mvt * uy + rvdot * vy) * vkmpersec;
    out.v[2] = (mvt * uz + rvdot * vz) * vkmpersec;
    if (mrt < 1.0) {
        error_ = 6;  // decayed: below the earth's surface
        return false;
    }
    return true;
}

// ---------------------------------------------------------------- deep space

void Sgp4::dscom(double epoch, double ep, double argpp, double tc, double inclp, double nodep, double np) {
    const double zes = 0.01675, zel = 0.05490, c1ss = 2.9864797e-6, c1l = 4.7968065e-7;
    const double zsinis = 0.39785416, zcosis = 0.91744867, zcosgs = 0.1945905, zsings = -0.98088458;
    Common& c = c_;
    c.nm = np;
    c.em = ep;
    c.snodm = std::sin(nodep);
    c.cnodm = std::cos(nodep);
    c.sinomm = std::sin(argpp);
    c.cosomm = std::cos(argpp);
    c.sinim = std::sin(inclp);
    c.cosim = std::cos(inclp);
    c.emsq = c.em * c.em;
    double betasq = 1.0 - c.emsq;
    c.rtemsq = std::sqrt(betasq);
    peo = pinco = plo = pgho = pho = 0.0;
    c.day = epoch + 18261.5 + tc / 1440.0;
    double xnodce = std::fmod(4.5236020 - 9.2422029e-4 * c.day, kTwoPi);
    double stem = std::sin(xnodce), ctem = std::cos(xnodce);
    double zcosil = 0.91375164 - 0.03568096 * ctem;
    double zsinil = std::sqrt(1.0 - zcosil * zcosil);
    double zsinhl = 0.089683511 * stem / zsinil;
    double zcoshl = std::sqrt(1.0 - zsinhl * zsinhl);
    c.gam = 5.8351514 + 0.0019443680 * c.day;
    double zx = 0.39785416 * stem / zsinil;
    double zy = zcoshl * ctem + 0.91744867 * zsinhl * stem;
    zx = std::atan2(zx, zy);
    zx = c.gam + zx - xnodce;
    double zcosgl = std::cos(zx), zsingl = std::sin(zx);

    // Solar terms first, then lunar.
    double zcosg = zcosgs, zsing = zsings, zcosi = zcosis, zsini = zsinis, zcosh = c.cnodm, zsinh = c.snodm, cc = c1ss;
    double xnoi = 1.0 / c.nm;
    for (int lsflg = 1; lsflg <= 2; ++lsflg) {
        double a1 = zcosg * zcosh + zsing * zcosi * zsinh;
        double a3 = -zsing * zcosh + zcosg * zcosi * zsinh;
        double a7 = -zcosg * zsinh + zsing * zcosi * zcosh;
        double a8 = zsing * zsini;
        double a9 = zsing * zsinh + zcosg * zcosi * zcosh;
        double a10 = zcosg * zsini;
        double a2 = c.cosim * a7 + c.sinim * a8;
        double a4 = c.cosim * a9 + c.sinim * a10;
        double a5 = -c.sinim * a7 + c.cosim * a8;
        double a6 = -c.sinim * a9 + c.cosim * a10;
        double x1 = a1 * c.cosomm + a2 * c.sinomm;
        double x2 = a3 * c.cosomm + a4 * c.sinomm;
        double x3 = -a1 * c.sinomm + a2 * c.cosomm;
        double x4 = -a3 * c.sinomm + a4 * c.cosomm;
        double x5 = a5 * c.sinomm;
        double x6 = a6 * c.sinomm;
        double x7 = a5 * c.cosomm;
        double x8 = a6 * c.cosomm;
        c.z31 = 12.0 * x1 * x1 - 3.0 * x3 * x3;
        c.z32 = 24.0 * x1 * x2 - 6.0 * x3 * x4;
        c.z33 = 12.0 * x2 * x2 - 3.0 * x4 * x4;
        c.z1 = 3.0 * (a1 * a1 + a2 * a2) + c.z31 * c.emsq;
        c.z2 = 6.0 * (a1 * a3 + a2 * a4) + c.z32 * c.emsq;
        c.z3 = 3.0 * (a3 * a3 + a4 * a4) + c.z33 * c.emsq;
        c.z11 = -6.0 * a1 * a5 + c.emsq * (-24.0 * x1 * x7 - 6.0 * x3 * x5);
        c.z12 = -6.0 * (a1 * a6 + a3 * a5) + c.emsq * (-24.0 * (x2 * x7 + x1 * x8) - 6.0 * (x3 * x6 + x4 * x5));
        c.z13 = -6.0 * a3 * a6 + c.emsq * (-24.0 * x2 * x8 - 6.0 * x4 * x6);
        c.z21 = 6.0 * a2 * a5 + c.emsq * (24.0 * x1 * x5 - 6.0 * x3 * x7);
        c.z22 = 6.0 * (a4 * a5 + a2 * a6) + c.emsq * (24.0 * (x2 * x5 + x1 * x6) - 6.0 * (x4 * x7 + x3 * x8));
        c.z23 = 6.0 * a4 * a6 + c.emsq * (24.0 * x2 * x6 - 6.0 * x4 * x8);
        c.z1 = c.z1 + c.z1 + betasq * c.z31;
        c.z2 = c.z2 + c.z2 + betasq * c.z32;
        c.z3 = c.z3 + c.z3 + betasq * c.z33;
        c.s3 = cc * xnoi;
        c.s2 = -0.5 * c.s3 / c.rtemsq;
        c.s4 = c.s3 * c.rtemsq;
        c.s1 = -15.0 * c.em * c.s4;
        c.s5 = x1 * x3 + x2 * x4;
        c.s6 = x2 * x3 + x1 * x4;
        c.s7 = x2 * x4 - x1 * x3;
        if (lsflg == 1) {
            c.ss1 = c.s1, c.ss2 = c.s2, c.ss3 = c.s3, c.ss4 = c.s4, c.ss5 = c.s5, c.ss6 = c.s6, c.ss7 = c.s7;
            c.sz1 = c.z1, c.sz2 = c.z2, c.sz3 = c.z3;
            c.sz11 = c.z11, c.sz12 = c.z12, c.sz13 = c.z13;
            c.sz21 = c.z21, c.sz22 = c.z22, c.sz23 = c.z23;
            c.sz31 = c.z31, c.sz32 = c.z32, c.sz33 = c.z33;
            zcosg = zcosgl;
            zsing = zsingl;
            zcosi = zcosil;
            zsini = zsinil;
            zcosh = zcoshl * c.cnodm + zsinhl * c.snodm;
            zsinh = c.snodm * zcoshl - c.cnodm * zsinhl;
            cc = c1l;
        }
    }
    zmol = std::fmod(4.7199672 + 0.22997150 * c.day - c.gam, kTwoPi);
    zmos = std::fmod(6.2565837 + 0.017201977 * c.day, kTwoPi);
    // Solar coefficients.
    se2 = 2.0 * c.ss1 * c.ss6;
    se3 = 2.0 * c.ss1 * c.ss7;
    si2 = 2.0 * c.ss2 * c.sz12;
    si3 = 2.0 * c.ss2 * (c.sz13 - c.sz11);
    sl2 = -2.0 * c.ss3 * c.sz2;
    sl3 = -2.0 * c.ss3 * (c.sz3 - c.sz1);
    sl4 = -2.0 * c.ss3 * (-21.0 - 9.0 * c.emsq) * zes;
    sgh2 = 2.0 * c.ss4 * c.sz32;
    sgh3 = 2.0 * c.ss4 * (c.sz33 - c.sz31);
    sgh4 = -18.0 * c.ss4 * zes;
    sh2 = -2.0 * c.ss2 * c.sz22;
    sh3 = -2.0 * c.ss2 * (c.sz23 - c.sz21);
    // Lunar coefficients.
    ee2 = 2.0 * c.s1 * c.s6;
    e3 = 2.0 * c.s1 * c.s7;
    xi2 = 2.0 * c.s2 * c.z12;
    xi3 = 2.0 * c.s2 * (c.z13 - c.z11);
    xl2 = -2.0 * c.s3 * c.z2;
    xl3 = -2.0 * c.s3 * (c.z3 - c.z1);
    xl4 = -2.0 * c.s3 * (-21.0 - 9.0 * c.emsq) * zel;
    xgh2 = 2.0 * c.s4 * c.z32;
    xgh3 = 2.0 * c.s4 * (c.z33 - c.z31);
    xgh4 = -18.0 * c.s4 * zel;
    xh2 = -2.0 * c.s2 * c.z22;
    xh3 = -2.0 * c.s2 * (c.z23 - c.z21);
}

void Sgp4::dpper(double t, bool init, double& ep, double& inclp, double& nodep, double& argpp, double& mp) {
    const double zns = 1.19459e-5, zes = 0.01675, znl = 1.5835218e-4, zel = 0.05490;
    double zm = init ? zmos : zmos + zns * t;
    double zf = zm + 2.0 * zes * std::sin(zm);
    double sinzf = std::sin(zf);
    double f2 = 0.5 * sinzf * sinzf - 0.25;
    double f3 = -0.5 * sinzf * std::cos(zf);
    double ses = se2 * f2 + se3 * f3;
    double sis = si2 * f2 + si3 * f3;
    double sls = sl2 * f2 + sl3 * f3 + sl4 * sinzf;
    double sghs = sgh2 * f2 + sgh3 * f3 + sgh4 * sinzf;
    double shs = sh2 * f2 + sh3 * f3;
    zm = init ? zmol : zmol + znl * t;
    zf = zm + 2.0 * zel * std::sin(zm);
    sinzf = std::sin(zf);
    f2 = 0.5 * sinzf * sinzf - 0.25;
    f3 = -0.5 * sinzf * std::cos(zf);
    double sel = ee2 * f2 + e3 * f3;
    double sil = xi2 * f2 + xi3 * f3;
    double sll = xl2 * f2 + xl3 * f3 + xl4 * sinzf;
    double sghl = xgh2 * f2 + xgh3 * f3 + xgh4 * sinzf;
    double shll = xh2 * f2 + xh3 * f3;
    double pe = ses + sel, pinc = sis + sil, pl = sls + sll, pgh = sghs + sghl, ph = shs + shll;
    if (init) return;
    pe -= peo;
    pinc -= pinco;
    pl -= plo;
    pgh -= pgho;
    ph -= pho;
    inclp += pinc;
    ep += pe;
    double sinip = std::sin(inclp), cosip = std::cos(inclp);
    if (inclp >= 0.2) {
        ph /= sinip;
        pgh -= cosip * ph;
        argpp += pgh;
        nodep += ph;
        mp += pl;
    } else {
        // Lyddane modification for low inclinations.
        double sinop = std::sin(nodep), cosop = std::cos(nodep);
        double alfdp = sinip * sinop, betdp = sinip * cosop;
        double dalf = ph * cosop + pinc * cosip * sinop;
        double dbet = -ph * sinop + pinc * cosip * cosop;
        alfdp += dalf;
        betdp += dbet;
        nodep = std::fmod(nodep, kTwoPi);
        if (nodep < 0.0 && mode_ == 'a') nodep += kTwoPi;
        double xls = mp + argpp + cosip * nodep;
        double dls = pl + pgh - pinc * nodep * sinip;
        xls += dls;
        double xnoh = nodep;
        nodep = std::atan2(alfdp, betdp);
        if (nodep < 0.0 && mode_ == 'a') nodep += kTwoPi;
        if (std::fabs(xnoh - nodep) > kPi) nodep += nodep < xnoh ? kTwoPi : -kTwoPi;
        mp += pl;
        argpp = xls - mp - cosip * nodep;
    }
}

void Sgp4::dsinit(double t, double tc, double& em, double& argpm, double& inclm, double& mm, double& nm, double& nodem) {
    const double q22 = 1.7891679e-6, q31 = 2.1460748e-6, q33 = 2.2123015e-7;
    const double root22 = 1.7891679e-6, root44 = 7.3636953e-9, root54 = 2.1765803e-9;
    const double rptim = 4.37526908801129966e-3, root32 = 3.7393792e-7, root52 = 1.1428639e-7;
    const double znl = 1.5835218e-4, zns = 1.19459e-5;
    const Common& c = c_;
    double emsq = c.emsq;
    const Tle& e = tle_;

    irez = 0;
    if (nm < 0.0052359877 && nm > 0.0034906585) irez = 1;
    if (nm >= 8.26e-3 && nm <= 9.24e-3 && em >= 0.5) irez = 2;

    // Solar secular terms.
    double ses = c.ss1 * zns * c.ss5;
    double sis = c.ss2 * zns * (c.sz11 + c.sz13);
    double sls = -zns * c.ss3 * (c.sz1 + c.sz3 - 14.0 - 6.0 * emsq);
    double sghs = c.ss4 * zns * (c.sz31 + c.sz33 - 6.0);
    double shs = -zns * c.ss2 * (c.sz21 + c.sz23);
    if (inclm < 5.2359877e-2 || inclm > kPi - 5.2359877e-2) shs = 0.0;
    if (c.sinim != 0.0) shs = shs / c.sinim;
    double sgs = sghs - c.cosim * shs;
    // Lunar secular terms.
    dedt = ses + c.s1 * znl * c.s5;
    didt = sis + c.s2 * znl * (c.z11 + c.z13);
    dmdt = sls - znl * c.s3 * (c.z1 + c.z3 - 14.0 - 6.0 * emsq);
    double sghl = c.s4 * znl * (c.z31 + c.z33 - 6.0);
    double shll = -znl * c.s2 * (c.z21 + c.z23);
    if (inclm < 5.2359877e-2 || inclm > kPi - 5.2359877e-2) shll = 0.0;
    domdt = sgs + sghl;
    dnodt = shs;
    if (c.sinim != 0.0) {
        domdt = domdt - c.cosim / c.sinim * shll;
        dnodt = dnodt + shll / c.sinim;
    }
    // Resonance terms.
    double dndt = 0.0;
    double theta = std::fmod(gsto + tc * rptim, kTwoPi);
    em = em + dedt * t;
    inclm = inclm + didt * t;
    argpm = argpm + domdt * t;
    nodem = nodem + dnodt * t;
    mm = mm + dmdt * t;
    if (irez != 0) {
        double aonv = std::pow(nm / g_.xke, kX2o3);
        if (irez == 2) {
            // Half-day resonance (Molniya-type orbits).
            double cosisq = c.cosim * c.cosim;
            double emo = em;
            em = e.ecco;
            double emsqo = emsq;
            emsq = eccsq;
            double eoc = em * emsq;
            double g201 = -0.306 - (em - 0.64) * 0.440;
            double g211, g310, g322, g410, g422, g520, g521, g532, g533;
            if (em <= 0.65) {
                g211 = 3.616 - 13.2470 * em + 16.2900 * emsq;
                g310 = -19.302 + 117.3900 * em - 228.4190 * emsq + 156.5910 * eoc;
                g322 = -18.9068 + 109.7927 * em - 214.6334 * emsq + 146.5816 * eoc;
                g410 = -41.122 + 242.6940 * em - 471.0940 * emsq + 313.9530 * eoc;
                g422 = -146.407 + 841.8800 * em - 1629.014 * emsq + 1083.4350 * eoc;
                g520 = -532.114 + 3017.977 * em - 5740.032 * emsq + 3708.2760 * eoc;
            } else {
                g211 = -72.099 + 331.819 * em - 508.738 * emsq + 266.724 * eoc;
                g310 = -346.844 + 1582.851 * em - 2415.925 * emsq + 1246.113 * eoc;
                g322 = -342.585 + 1554.908 * em - 2366.899 * emsq + 1215.972 * eoc;
                g410 = -1052.797 + 4758.686 * em - 7193.992 * emsq + 3651.957 * eoc;
                g422 = -3581.690 + 16178.110 * em - 24462.770 * emsq + 12422.520 * eoc;
                if (em > 0.715)
                    g520 = -5149.66 + 29936.92 * em - 54087.36 * emsq + 31324.56 * eoc;
                else
                    g520 = 1464.74 - 4664.75 * em + 3763.64 * emsq;
            }
            if (em < 0.7) {
                g533 = -919.22770 + 4988.6100 * em - 9064.7700 * emsq + 5542.21 * eoc;
                g521 = -822.71072 + 4568.6173 * em - 8491.4146 * emsq + 5337.524 * eoc;
                g532 = -853.66600 + 4690.2500 * em - 8624.7700 * emsq + 5341.4 * eoc;
            } else {
                g533 = -37995.780 + 161616.52 * em - 229838.20 * emsq + 109377.94 * eoc;
                g521 = -51752.104 + 218913.95 * em - 309468.16 * emsq + 146349.42 * eoc;
                g532 = -40023.880 + 170470.89 * em - 242699.48 * emsq + 115605.82 * eoc;
            }
            double sinim = c.sinim, cosim = c.cosim;
            double sini2 = sinim * sinim;
            double f220 = 0.75 * (1.0 + 2.0 * cosim + cosisq);
            double f221 = 1.5 * sini2;
            double f321 = 1.875 * sinim * (1.0 - 2.0 * cosim - 3.0 * cosisq);
            double f322 = -1.875 * sinim * (1.0 + 2.0 * cosim - 3.0 * cosisq);
            double f441 = 35.0 * sini2 * f220;
            double f442 = 39.3750 * sini2 * sini2;
            double f522 = 9.84375 * sinim * (sini2 * (1.0 - 2.0 * cosim - 5.0 * cosisq) + 0.33333333 * (-2.0 + 4.0 * cosim + 6.0 * cosisq));
            double f523 = sinim * (4.92187512 * sini2 * (-2.0 - 4.0 * cosim + 10.0 * cosisq) + 6.56250012 * (1.0 + 2.0 * cosim - 3.0 * cosisq));
            double f542 = 29.53125 * sinim * (2.0 - 8.0 * cosim + cosisq * (-12.0 + 8.0 * cosim + 10.0 * cosisq));
            double f543 = 29.53125 * sinim * (-2.0 - 8.0 * cosim + cosisq * (12.0 + 8.0 * cosim - 10.0 * cosisq));
            double xno2 = nm * nm;
            double ainv2 = aonv * aonv;
            double temp1 = 3.0 * xno2 * ainv2;
            double temp = temp1 * root22;
            d2201 = temp * f220 * g201;
            d2211 = temp * f221 * g211;
            temp1 = temp1 * aonv;
            temp = temp1 * root32;
            d3210 = temp * f321 * g310;
            d3222 = temp * f322 * g322;
            temp1 = temp1 * aonv;
            temp = 2.0 * temp1 * root44;
            d4410 = temp * f441 * g410;
            d4422 = temp * f442 * g422;
            temp1 = temp1 * aonv;
            temp = temp1 * root52;
            d5220 = temp * f522 * g520;
            d5232 = temp * f523 * g532;
            temp = 2.0 * temp1 * root54;
            d5421 = temp * f542 * g521;
            d5433 = temp * f543 * g533;
            xlamo = std::fmod(e.mo + e.nodeo + e.nodeo - theta - theta, kTwoPi);
            xfact = mdot + dmdt + 2.0 * (nodedot + dnodt - rptim) - no;
            em = emo;
            emsq = emsqo;
        }
        if (irez == 1) {
            // One-day resonance (geosynchronous orbits).
            double g200 = 1.0 + emsq * (-2.5 + 0.8125 * emsq);
            double g310 = 1.0 + 2.0 * emsq;
            double g300 = 1.0 + emsq * (-6.0 + 6.60937 * emsq);
            double f220 = 0.75 * (1.0 + c.cosim) * (1.0 + c.cosim);
            double f311 = 0.9375 * c.sinim * c.sinim * (1.0 + 3.0 * c.cosim) - 0.75 * (1.0 + c.cosim);
            double f330 = 1.0 + c.cosim;
            f330 = 1.875 * f330 * f330 * f330;
            del1 = 3.0 * nm * nm * aonv * aonv;
            del2 = 2.0 * del1 * f220 * g200 * q22;
            del3 = 3.0 * del1 * f330 * g300 * q33 * aonv;
            del1 = del1 * f311 * g310 * q31 * aonv;
            xlamo = std::fmod(e.mo + e.nodeo + e.argpo - theta, kTwoPi);
            xfact = mdot + xpidot - rptim + dmdt + domdt + dnodt - no;
        }
        xli = xlamo;
        xni = no;
        atime = 0.0;
        nm = no + dndt;
    }
}

void Sgp4::dspace(double t, double tc, double& em, double& argpm, double& inclm, double& mm, double& nodem, double& dndt, double& nm) {
    const double fasx2 = 0.13130908, fasx4 = 2.8843198, fasx6 = 0.37448087;
    const double g22 = 5.7686396, g32 = 0.95240898, g44 = 1.8014998, g52 = 1.0508330, g54 = 4.4108898;
    const double rptim = 4.37526908801129966e-3, stepp = 720.0, stepn = -720.0, step2 = 259200.0;
    dndt = 0.0;
    double theta = std::fmod(gsto + tc * rptim, kTwoPi);
    em = em + dedt * t;
    inclm = inclm + didt * t;
    argpm = argpm + domdt * t;
    nodem = nodem + dnodt * t;
    mm = mm + dmdt * t;
    double ft = 0.0;
    if (irez == 0) return;
    // Numerical integration of the resonance terms in 720-minute steps from the epoch.
    if (atime == 0.0 || t * atime <= 0.0 || std::fabs(t) < std::fabs(atime)) {
        atime = 0.0;
        xni = no;
        xli = xlamo;
    }
    double delt = t > 0.0 ? stepp : stepn;
    double xndt = 0, xldot = 0, xnddt = 0;
    for (;;) {
        if (irez != 2) {
            xndt = del1 * std::sin(xli - fasx2) + del2 * std::sin(2.0 * (xli - fasx4)) + del3 * std::sin(3.0 * (xli - fasx6));
            xldot = xni + xfact;
            xnddt = del1 * std::cos(xli - fasx2) + 2.0 * del2 * std::cos(2.0 * (xli - fasx4)) + 3.0 * del3 * std::cos(3.0 * (xli - fasx6));
            xnddt = xnddt * xldot;
        } else {
            double xomi = tle_.argpo + argpdot * atime;
            double x2omi = xomi + xomi;
            double x2li = xli + xli;
            xndt = d2201 * std::sin(x2omi + xli - g22) + d2211 * std::sin(xli - g22) + d3210 * std::sin(xomi + xli - g32) +
                   d3222 * std::sin(-xomi + xli - g32) + d4410 * std::sin(x2omi + x2li - g44) + d4422 * std::sin(x2li - g44) +
                   d5220 * std::sin(xomi + xli - g52) + d5232 * std::sin(-xomi + xli - g52) + d5421 * std::sin(xomi + x2li - g54) +
                   d5433 * std::sin(-xomi + x2li - g54);
            xldot = xni + xfact;
            xnddt = d2201 * std::cos(x2omi + xli - g22) + d2211 * std::cos(xli - g22) + d3210 * std::cos(xomi + xli - g32) +
                    d3222 * std::cos(-xomi + xli - g32) + d5220 * std::cos(xomi + xli - g52) + d5232 * std::cos(-xomi + xli - g52) +
                    2.0 * (d4410 * std::cos(x2omi + x2li - g44) + d4422 * std::cos(x2li - g44) + d5421 * std::cos(xomi + x2li - g54) +
                           d5433 * std::cos(-xomi + x2li - g54));
            xnddt = xnddt * xldot;
        }
        if (std::fabs(t - atime) >= stepp) {
            xli = xli + xldot * delt + xndt * step2;
            xni = xni + xndt * delt + xnddt * step2;
            atime = atime + delt;
        } else {
            ft = t - atime;
            break;
        }
    }
    nm = xni + xndt * ft + xnddt * ft * ft * 0.5;
    double xl = xli + xldot * ft + xndt * ft * ft * 0.5;
    if (irez != 1)
        mm = xl - 2.0 * nodem + 2.0 * theta;
    else
        mm = xl - nodem - argpm + theta;
    dndt = nm - no;
    nm = no + dndt;
}

}  // namespace orbit
