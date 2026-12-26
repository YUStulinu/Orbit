"""sky: when and where to look for a satellite, for an AI agent, in one file with nothing but
Python's standard library (3.10+). A port of Orbit's `sky` command and its SGP4/SDP4 propagator.

    python sky.py find NAME
    python sky.py passes --lat D --lon D [--alt-m M] (--catnr N,M | --sat NAME | --group visual|stations|...)
                         [--hours 24] [--min-el 10] [--tz Europe/Bucharest | --utc-offset +02:00]
                         [--start 2026-12-01T18:00:00Z] [--visible-only]
                         [--ics FILE [--alarm 10]] [--chart FILE] [--force]
    python sky.py tonight --lat D --lon D [--tz ZONE | --utc-offset +02:00] [--top 5] [--group visual]
    python sky.py planets --lat D --lon D [--tz ZONE | --utc-offset +02:00] [--start TIME] [--min-el 10]
    python sky.py where --catnr N [--time 2026-12-01T18:00:00Z]
    python sky.py demo --out DIR

Planets need no network. Element sets come from CelesTrak and are cached for two hours (ORBIT_DATA, or ~/.orbit-sky/tle).
A pass is "worth looking" when the satellite is in sunlight against a dark sky (the sun at least
6 degrees below the horizon) while it is at least --min-el degrees up. Everything is JSON.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import html
import http.client
import io
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone

PI = math.pi
TWO_PI = 2.0 * PI
DEG = PI / 180.0
X2O3 = 2.0 / 3.0

# --- SGP4/SDP4 (Spacetrack Report #3 with Vallado et al. 2006), WGS-72 --------------------------

MU, RADIUS, J2, J3, J4 = 398600.8, 6378.135, 0.001082616, -0.00000253881, -0.00000165597
XKE = 60.0 / math.sqrt(RADIUS ** 3 / MU)
J3OJ2 = J3 / J2


def julian_date(year, month, day, hour=0, minute=0, second=0.0):
    return (367.0 * year - math.floor(7 * (year + math.floor((month + 9) / 12.0)) * 0.25) + math.floor(275 * month / 9.0) + day
            + 1721013.5 + ((second / 60.0 + minute) / 60.0 + hour) / 24.0)


def gmst(jd_ut1):
    t = (jd_ut1 - 2451545.0) / 36525.0
    sec = -6.2e-6 * t * t * t + 0.093104 * t * t + (876600.0 * 3600.0 + 8640184.812866) * t + 67310.54841
    g = math.fmod(sec * DEG / 240.0, TWO_PI)
    return g + TWO_PI if g < 0 else g


def _field(s, a, n):
    t = s[a:a + n].strip()
    return float(t) if t else 0.0


def _implied(s, a, n):
    t = s[a:a + n].lstrip(" ")
    if not t:
        return 0.0
    sign = "+"
    if t[0] in "+-":
        sign, t = t[0], t[1:]
    m = re.search(r"[+-]", t[1:])
    e = m.start() + 1 if m else -1
    mant, expo = (t, "0") if e < 0 else (t[:e], t[e:])
    v = float("0." + mant.rstrip(" ")) * 10.0 ** int(expo)
    return -v if sign == "-" else v


def catalog_number(s):
    """A TLE's five-character number; Alpha-5 puts a letter (no I, no O) first for 100000 to 339999."""
    s = s.strip() or "0"
    if "A" <= s[0] <= "Z":
        return ("ABCDEFGHJKLMNPQRSTUVWXYZ".index(s[0]) + 10) * 10000 + int(s[1:])
    return int(s)


class Tle:
    def __init__(self, l1, l2, name=""):
        if len(l1) < 64 or len(l2) < 63 or l1[0] != "1" or l2[0] != "2":
            raise ValueError("not a two-line element set")
        self.name = name
        self.satnum = catalog_number(l1[2:7])
        yy = int(_field(l1, 18, 2))
        self.epoch_year = 2000 + yy if yy < 57 else 1900 + yy
        self.epoch_days = _field(l1, 20, 12)
        xpdotp = 1440.0 / TWO_PI
        self.ndot = _field(l1, 33, 10) / (xpdotp * 1440.0)
        self.nddot = _implied(l1, 44, 8) / (xpdotp * 1440.0 * 1440.0)
        self.bstar = _implied(l1, 53, 8)
        self.inclo = _field(l2, 8, 8) * DEG
        self.nodeo = _field(l2, 17, 8) * DEG
        self.ecco = float("0." + l2[26:33])
        self.argpo = _field(l2, 34, 8) * DEG
        self.mo = _field(l2, 43, 8) * DEG
        self.no_kozai = _field(l2, 52, 11) / xpdotp
        self.jd_epoch = julian_date(self.epoch_year, 1, 1) + self.epoch_days - 1.0

    @classmethod
    def from_omm(cls, row):
        """The same fields from one CelesTrak CSV row (OMM names); ValueError when a value is missing or impossible."""
        def num(key):
            v = float(row.get(key) or "nan")
            if not math.isfinite(v):
                raise ValueError(f"no {key}")
            return v

        t = cls.__new__(cls)
        t.name = "".join(c for c in row.get("OBJECT_NAME") or "" if c.isprintable()).strip()
        t.satnum = int(row.get("NORAD_CAT_ID") or 0)
        t.epoch = datetime.fromisoformat((row.get("EPOCH") or "").removesuffix("Z")).replace(tzinfo=timezone.utc)
        t.epoch_year = t.epoch.year
        t.epoch_days = (t.epoch - datetime(t.epoch_year, 1, 1, tzinfo=timezone.utc)) / timedelta(days=1) + 1.0
        xpdotp = 1440.0 / TWO_PI
        t.ndot = num("MEAN_MOTION_DOT") / (xpdotp * 1440.0)
        t.nddot = num("MEAN_MOTION_DDOT") / (xpdotp * 1440.0 * 1440.0)
        t.bstar = num("BSTAR")
        t.inclo = num("INCLINATION") * DEG
        t.nodeo = num("RA_OF_ASC_NODE") * DEG
        t.ecco = num("ECCENTRICITY")
        t.argpo = num("ARG_OF_PERICENTER") * DEG
        t.mo = num("MEAN_ANOMALY") * DEG
        t.no_kozai = num("MEAN_MOTION") / xpdotp
        if t.satnum <= 0 or not 0 <= t.ecco < 1 or t.no_kozai <= 0:
            raise ValueError("not an orbit")
        t.jd_epoch = julian_date(t.epoch_year, 1, 1) + t.epoch_days - 1.0
        return t


class Sgp4:
    """Propagates a TLE; propagate(minutes) returns (r, v) in TEME km and km/s, or None (see .error)."""

    def __init__(self, tle: Tle, mode: str = "a"):
        self.tle, self.mode, self.method, self.error = tle, mode, "n", 0
        self.irez = 0
        for k in ("d2201 d2211 d3210 d3222 d4410 d4422 d5220 d5232 d5421 d5433 dedt del1 del2 del3 didt dmdt dnodt domdt "
                  "e3 ee2 peo pgho pho pinco plo se2 se3 sgh2 sgh3 sgh4 sh2 sh3 si2 si3 sl2 sl3 sl4 xfact xgh2 xgh3 xgh4 "
                  "xh2 xh3 xi2 xi3 xl2 xl3 xl4 xlamo zmol zmos atime xli xni d2 d3 d4 t3cof t4cof t5cof").split():
            setattr(self, k, 0.0)
        self._init()

    def period_minutes(self):
        return TWO_PI / self.no

    def _init(self):
        t = self.tle
        ss = 78.0 / RADIUS + 1.0
        qzms2t = ((120.0 - 78.0) / RADIUS) ** 4
        temp4 = 1.5e-12
        epoch = t.jd_epoch - 2433281.5
        ecco, inclo, argpo, mo, nodeo, bstar = t.ecco, t.inclo, t.argpo, t.mo, t.nodeo, t.bstar
        self.eccsq = ecco * ecco
        omeosq = 1.0 - self.eccsq
        rteosq = math.sqrt(omeosq)
        cosio = math.cos(inclo)
        cosio2 = cosio * cosio
        ak = (XKE / t.no_kozai) ** X2O3
        d1 = 0.75 * J2 * (3.0 * cosio2 - 1.0) / (rteosq * omeosq)
        dl = d1 / (ak * ak)
        adel = ak * (1.0 - dl * dl - dl * (1.0 / 3.0 + 134.0 * dl * dl / 81.0))
        dl = d1 / (adel * adel)
        self.no = no = t.no_kozai / (1.0 + dl)
        self.ao = ao = (XKE / no) ** X2O3
        sinio = math.sin(inclo)
        po = ao * omeosq
        self.con42 = 1.0 - 5.0 * cosio2
        self.con41 = -self.con42 - cosio2 - cosio2
        posq = po * po
        rp = ao * (1.0 - ecco)
        if self.mode == "a":
            ts70 = epoch - 7305.0
            ds70 = math.floor(ts70 + 1.0e-8)
            tfrac = ts70 - ds70
            c1, thgr70, fk5r = 1.72027916940703639e-2, 1.7321343856509374, 5.07551419432269442e-15
            self.gsto = math.fmod(thgr70 + c1 * ds70 + (c1 + TWO_PI) * tfrac + ts70 * ts70 * fk5r, TWO_PI)
            if self.gsto < 0.0:
                self.gsto += TWO_PI
        else:
            self.gsto = gmst(epoch + 2433281.5)
        self.error = 0
        if omeosq >= 0.0 or no >= 0.0:
            self.isimp = 1 if rp < 220.0 / RADIUS + 1.0 else 0
            sfour, qzms24 = ss, qzms2t
            perige = (rp - 1.0) * RADIUS
            if perige < 156.0:
                sfour = perige - 78.0
                if perige < 98.0:
                    sfour = 20.0
                qzms24 = ((120.0 - sfour) / RADIUS) ** 4
                sfour = sfour / RADIUS + 1.0
            pinvsq = 1.0 / posq
            tsi = 1.0 / (ao - sfour)
            self.eta = eta = ao * ecco * tsi
            etasq = eta * eta
            eeta = ecco * eta
            psisq = abs(1.0 - etasq)
            coef = qzms24 * tsi ** 4
            coef1 = coef / psisq ** 3.5
            cc2 = coef1 * no * (ao * (1.0 + 1.5 * etasq + eeta * (4.0 + etasq)) + 0.375 * J2 * tsi / psisq * self.con41 * (8.0 + 3.0 * etasq * (8.0 + etasq)))
            self.cc1 = cc1 = bstar * cc2
            cc3 = 0.0
            if ecco > 1.0e-4:
                cc3 = -2.0 * coef * tsi * J3OJ2 * no * sinio / ecco
            self.x1mth2 = 1.0 - cosio2
            self.cc4 = 2.0 * no * coef1 * ao * omeosq * (eta * (2.0 + 0.5 * etasq) + ecco * (0.5 + 2.0 * etasq)
                                                         - J2 * tsi / (ao * psisq) * (-3.0 * self.con41 * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta))
                                                                                     + 0.75 * self.x1mth2 * (2.0 * etasq - eeta * (1.0 + etasq)) * math.cos(2.0 * argpo)))
            self.cc5 = 2.0 * coef1 * ao * omeosq * (1.0 + 2.75 * (etasq + eeta) + eeta * etasq)
            cosio4 = cosio2 * cosio2
            temp1 = 1.5 * J2 * pinvsq * no
            temp2 = 0.5 * temp1 * J2 * pinvsq
            temp3 = -0.46875 * J4 * pinvsq * pinvsq * no
            self.mdot = no + 0.5 * temp1 * rteosq * self.con41 + 0.0625 * temp2 * rteosq * (13.0 - 78.0 * cosio2 + 137.0 * cosio4)
            self.argpdot = -0.5 * temp1 * self.con42 + 0.0625 * temp2 * (7.0 - 114.0 * cosio2 + 395.0 * cosio4) + temp3 * (3.0 - 36.0 * cosio2 + 49.0 * cosio4)
            xhdot1 = -temp1 * cosio
            self.nodedot = xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * cosio2) + 2.0 * temp3 * (3.0 - 7.0 * cosio2)) * cosio
            self.xpidot = self.argpdot + self.nodedot
            self.omgcof = bstar * cc3 * math.cos(argpo)
            self.xmcof = -X2O3 * coef * bstar / eeta if ecco > 1.0e-4 else 0.0
            self.nodecf = 3.5 * omeosq * xhdot1 * cc1
            self.t2cof = 1.5 * cc1
            den = (1.0 + cosio) if abs(cosio + 1.0) > 1.5e-12 else temp4
            self.xlcof = -0.25 * J3OJ2 * sinio * (3.0 + 5.0 * cosio) / den
            self.aycof = -0.5 * J3OJ2 * sinio
            self.delmo = (1.0 + eta * math.cos(mo)) ** 3
            self.sinmao = math.sin(mo)
            self.x7thm1 = 7.0 * cosio2 - 1.0
            if TWO_PI / no >= 225.0:
                self.method = "d"
                self.isimp = 1
                tc = 0.0
                inclm = inclo
                c = self._dscom(epoch, ecco, argpo, tc, inclo, nodeo, no)
                self._dpper(0.0, True, ecco, inclo, nodeo, argpo, mo)
                self._dsinit(c, 0.0, tc, c["em"], 0.0, inclm, 0.0, c["nm"], 0.0)
            if self.isimp != 1:
                cc1sq = cc1 * cc1
                self.d2 = 4.0 * ao * tsi * cc1sq
                temp = self.d2 * tsi * cc1 / 3.0
                self.d3 = (17.0 * ao + sfour) * temp
                self.d4 = 0.5 * temp * ao * tsi * (221.0 * ao + 31.0 * sfour) * cc1
                self.t3cof = self.d2 + 2.0 * cc1sq
                self.t4cof = 0.25 * (3.0 * self.d3 + cc1 * (12.0 * self.d2 + 10.0 * cc1sq))
                self.t5cof = 0.2 * (3.0 * self.d4 + 12.0 * cc1 * self.d3 + 6.0 * self.d2 * self.d2 + 15.0 * cc1sq * (2.0 * self.d2 + cc1sq))
        self.propagate(0.0)

    def propagate(self, t):
        temp4 = 1.5e-12
        vkmpersec = RADIUS * XKE / 60.0
        self.error = 0
        e = self.tle
        xmdf = e.mo + self.mdot * t
        argpdf = e.argpo + self.argpdot * t
        nodedf = e.nodeo + self.nodedot * t
        argpm, mm = argpdf, xmdf
        t2 = t * t
        nodem = nodedf + self.nodecf * t2
        tempa = 1.0 - self.cc1 * t
        tempe = e.bstar * self.cc4 * t
        templ = self.t2cof * t2
        if self.isimp != 1:
            delomg = self.omgcof * t
            delmtemp = 1.0 + self.eta * math.cos(xmdf)
            delm = self.xmcof * (delmtemp ** 3 - self.delmo)
            temp = delomg + delm
            mm = xmdf + temp
            argpm = argpdf - temp
            t3 = t2 * t
            t4 = t3 * t
            tempa = tempa - self.d2 * t2 - self.d3 * t3 - self.d4 * t4
            tempe = tempe + e.bstar * self.cc5 * (math.sin(mm) - self.sinmao)
            templ = templ + self.t3cof * t3 + t4 * (self.t4cof + t * self.t5cof)
        nm, em, inclm = self.no, e.ecco, e.inclo
        if self.method == "d":
            em, argpm, inclm, mm, nodem, nm = self._dspace(t, t, em, argpm, inclm, mm, nodem, nm)
        if nm <= 0.0:
            self.error = 2
            return None
        am = (XKE / nm) ** X2O3 * tempa * tempa
        nm = XKE / am ** 1.5
        em = em - tempe
        if em >= 1.0 or em < -0.001:
            self.error = 1
            return None
        if em < 1.0e-6:
            em = 1.0e-6
        mm = mm + self.no * templ
        xlm = mm + argpm + nodem
        nodem = math.fmod(nodem, TWO_PI)
        argpm = math.fmod(argpm, TWO_PI)
        xlm = math.fmod(xlm, TWO_PI)
        mm = math.fmod(xlm - argpm - nodem, TWO_PI)
        sinim, cosim = math.sin(inclm), math.cos(inclm)
        ep, xincp, argpp, nodep, mp = em, inclm, argpm, nodem, mm
        sinip, cosip = sinim, cosim
        aycof, xlcof = self.aycof, self.xlcof
        if self.method == "d":
            ep, xincp, nodep, argpp, mp = self._dpper(t, False, ep, xincp, nodep, argpp, mp)
            if xincp < 0.0:
                xincp, nodep, argpp = -xincp, nodep + PI, argpp - PI
            if ep < 0.0 or ep > 1.0:
                self.error = 3
                return None
            sinip, cosip = math.sin(xincp), math.cos(xincp)
            aycof = self.aycof = -0.5 * J3OJ2 * sinip
            den = (1.0 + cosip) if abs(cosip + 1.0) > 1.5e-12 else temp4
            xlcof = self.xlcof = -0.25 * J3OJ2 * sinip * (3.0 + 5.0 * cosip) / den
        axnl = ep * math.cos(argpp)
        temp = 1.0 / (am * (1.0 - ep * ep))
        aynl = ep * math.sin(argpp) + temp * aycof
        xl = mp + argpp + nodep + temp * xlcof * axnl
        u = math.fmod(xl - nodep, TWO_PI)
        eo1, tem5, sineo1, coseo1, ktr = u, 9999.9, 0.0, 0.0, 1
        while abs(tem5) >= 1.0e-12 and ktr <= 10:
            sineo1, coseo1 = math.sin(eo1), math.cos(eo1)
            tem5 = 1.0 - coseo1 * axnl - sineo1 * aynl
            tem5 = (u - aynl * coseo1 + axnl * sineo1 - eo1) / tem5
            if abs(tem5) >= 0.95:
                tem5 = 0.95 if tem5 > 0.0 else -0.95
            eo1 += tem5
            ktr += 1
        ecose = axnl * coseo1 + aynl * sineo1
        esine = axnl * sineo1 - aynl * coseo1
        el2 = axnl * axnl + aynl * aynl
        pl = am * (1.0 - el2)
        if pl < 0.0:
            self.error = 4
            return None
        rl = am * (1.0 - ecose)
        rdotl = math.sqrt(am) * esine / rl
        rvdotl = math.sqrt(pl) / rl
        betal = math.sqrt(1.0 - el2)
        temp = esine / (1.0 + betal)
        sinu = am / rl * (sineo1 - aynl - axnl * temp)
        cosu = am / rl * (coseo1 - axnl + aynl * temp)
        su = math.atan2(sinu, cosu)
        sin2u = (cosu + cosu) * sinu
        cos2u = 1.0 - 2.0 * sinu * sinu
        temp = 1.0 / pl
        temp1 = 0.5 * J2 * temp
        temp2 = temp1 * temp
        lcon41, lx1mth2, lx7thm1 = self.con41, self.x1mth2, self.x7thm1
        if self.method == "d":
            cosisq = cosip * cosip
            lcon41, lx1mth2, lx7thm1 = 3.0 * cosisq - 1.0, 1.0 - cosisq, 7.0 * cosisq - 1.0
        mrt = rl * (1.0 - 1.5 * temp2 * betal * lcon41) + 0.5 * temp1 * lx1mth2 * cos2u
        su = su - 0.25 * temp2 * lx7thm1 * sin2u
        xnode = nodep + 1.5 * temp2 * cosip * sin2u
        xinc = xincp + 1.5 * temp2 * cosip * sinip * cos2u
        mvt = rdotl - nm * temp1 * lx1mth2 * sin2u / XKE
        rvdot = rvdotl + nm * temp1 * (lx1mth2 * cos2u + 1.5 * lcon41) / XKE
        sinsu, cossu = math.sin(su), math.cos(su)
        snod, cnod = math.sin(xnode), math.cos(xnode)
        sini, cosi = math.sin(xinc), math.cos(xinc)
        xmx, xmy = -snod * cosi, cnod * cosi
        ux, uy, uz = xmx * sinsu + cnod * cossu, xmy * sinsu + snod * cossu, sini * sinsu
        vx, vy, vz = xmx * cossu - cnod * sinsu, xmy * cossu - snod * sinsu, sini * cossu
        r = (mrt * ux * RADIUS, mrt * uy * RADIUS, mrt * uz * RADIUS)
        v = ((mvt * ux + rvdot * vx) * vkmpersec, (mvt * uy + rvdot * vy) * vkmpersec, (mvt * uz + rvdot * vz) * vkmpersec)
        if mrt < 1.0:
            self.error = 6
            return None
        return r, v

    # --- deep space ---------------------------------------------------------------------------

    def _dscom(self, epoch, ep, argpp, tc, inclp, nodep, np_):
        zes, zel, c1ss, c1l = 0.01675, 0.05490, 2.9864797e-6, 4.7968065e-7
        zsinis, zcosis, zcosgs, zsings = 0.39785416, 0.91744867, 0.1945905, -0.98088458
        c = {"nm": np_, "em": ep, "snodm": math.sin(nodep), "cnodm": math.cos(nodep), "sinomm": math.sin(argpp),
             "cosomm": math.cos(argpp), "sinim": math.sin(inclp), "cosim": math.cos(inclp)}
        c["emsq"] = emsq = ep * ep
        betasq = 1.0 - emsq
        c["rtemsq"] = math.sqrt(betasq)
        self.peo = self.pinco = self.plo = self.pgho = self.pho = 0.0
        c["day"] = day = epoch + 18261.5 + tc / 1440.0
        xnodce = math.fmod(4.5236020 - 9.2422029e-4 * day, TWO_PI)
        stem, ctem = math.sin(xnodce), math.cos(xnodce)
        zcosil = 0.91375164 - 0.03568096 * ctem
        zsinil = math.sqrt(1.0 - zcosil * zcosil)
        zsinhl = 0.089683511 * stem / zsinil
        zcoshl = math.sqrt(1.0 - zsinhl * zsinhl)
        c["gam"] = gam = 5.8351514 + 0.0019443680 * day
        zx = 0.39785416 * stem / zsinil
        zy = zcoshl * ctem + 0.91744867 * zsinhl * stem
        zx = math.atan2(zx, zy)
        zx = gam + zx - xnodce
        zcosgl, zsingl = math.cos(zx), math.sin(zx)
        zcosg, zsing, zcosi, zsini, zcosh, zsinh, cc = zcosgs, zsings, zcosis, zsinis, c["cnodm"], c["snodm"], c1ss
        xnoi = 1.0 / np_
        sinim, cosim, sinomm, cosomm = c["sinim"], c["cosim"], c["sinomm"], c["cosomm"]
        for lsflg in (1, 2):
            a1 = zcosg * zcosh + zsing * zcosi * zsinh
            a3 = -zsing * zcosh + zcosg * zcosi * zsinh
            a7 = -zcosg * zsinh + zsing * zcosi * zcosh
            a8 = zsing * zsini
            a9 = zsing * zsinh + zcosg * zcosi * zcosh
            a10 = zcosg * zsini
            a2 = cosim * a7 + sinim * a8
            a4 = cosim * a9 + sinim * a10
            a5 = -sinim * a7 + cosim * a8
            a6 = -sinim * a9 + cosim * a10
            x1 = a1 * cosomm + a2 * sinomm
            x2 = a3 * cosomm + a4 * sinomm
            x3 = -a1 * sinomm + a2 * cosomm
            x4 = -a3 * sinomm + a4 * cosomm
            x5, x6, x7, x8 = a5 * sinomm, a6 * sinomm, a5 * cosomm, a6 * cosomm
            z31 = 12.0 * x1 * x1 - 3.0 * x3 * x3
            z32 = 24.0 * x1 * x2 - 6.0 * x3 * x4
            z33 = 12.0 * x2 * x2 - 3.0 * x4 * x4
            z1 = 3.0 * (a1 * a1 + a2 * a2) + z31 * emsq
            z2 = 6.0 * (a1 * a3 + a2 * a4) + z32 * emsq
            z3 = 3.0 * (a3 * a3 + a4 * a4) + z33 * emsq
            z11 = -6.0 * a1 * a5 + emsq * (-24.0 * x1 * x7 - 6.0 * x3 * x5)
            z12 = -6.0 * (a1 * a6 + a3 * a5) + emsq * (-24.0 * (x2 * x7 + x1 * x8) - 6.0 * (x3 * x6 + x4 * x5))
            z13 = -6.0 * a3 * a6 + emsq * (-24.0 * x2 * x8 - 6.0 * x4 * x6)
            z21 = 6.0 * a2 * a5 + emsq * (24.0 * x1 * x5 - 6.0 * x3 * x7)
            z22 = 6.0 * (a4 * a5 + a2 * a6) + emsq * (24.0 * (x2 * x5 + x1 * x6) - 6.0 * (x4 * x7 + x3 * x8))
            z23 = 6.0 * a4 * a6 + emsq * (24.0 * x2 * x6 - 6.0 * x4 * x8)
            z1 = z1 + z1 + betasq * z31
            z2 = z2 + z2 + betasq * z32
            z3 = z3 + z3 + betasq * z33
            s3 = cc * xnoi
            s2 = -0.5 * s3 / c["rtemsq"]
            s4 = s3 * c["rtemsq"]
            s1 = -15.0 * ep * s4
            s5 = x1 * x3 + x2 * x4
            s6 = x2 * x3 + x1 * x4
            s7 = x2 * x4 - x1 * x3
            vals = dict(s1=s1, s2=s2, s3=s3, s4=s4, s5=s5, s6=s6, s7=s7, z1=z1, z2=z2, z3=z3, z11=z11, z12=z12, z13=z13,
                        z21=z21, z22=z22, z23=z23, z31=z31, z32=z32, z33=z33)
            if lsflg == 1:
                for k, v in vals.items():
                    c[("ss" if k[0] == "s" else "sz") + k[1:]] = v
                zcosg, zsing, zcosi, zsini = zcosgl, zsingl, zcosil, zsinil
                zcosh = zcoshl * c["cnodm"] + zsinhl * c["snodm"]
                zsinh = c["snodm"] * zcoshl - c["cnodm"] * zsinhl
                cc = c1l
            else:
                c.update(vals)
        self.zmol = math.fmod(4.7199672 + 0.22997150 * day - gam, TWO_PI)
        self.zmos = math.fmod(6.2565837 + 0.017201977 * day, TWO_PI)
        self.se2 = 2.0 * c["ss1"] * c["ss6"]
        self.se3 = 2.0 * c["ss1"] * c["ss7"]
        self.si2 = 2.0 * c["ss2"] * c["sz12"]
        self.si3 = 2.0 * c["ss2"] * (c["sz13"] - c["sz11"])
        self.sl2 = -2.0 * c["ss3"] * c["sz2"]
        self.sl3 = -2.0 * c["ss3"] * (c["sz3"] - c["sz1"])
        self.sl4 = -2.0 * c["ss3"] * (-21.0 - 9.0 * emsq) * zes
        self.sgh2 = 2.0 * c["ss4"] * c["sz32"]
        self.sgh3 = 2.0 * c["ss4"] * (c["sz33"] - c["sz31"])
        self.sgh4 = -18.0 * c["ss4"] * zes
        self.sh2 = -2.0 * c["ss2"] * c["sz22"]
        self.sh3 = -2.0 * c["ss2"] * (c["sz23"] - c["sz21"])
        self.ee2 = 2.0 * c["s1"] * c["s6"]
        self.e3 = 2.0 * c["s1"] * c["s7"]
        self.xi2 = 2.0 * c["s2"] * c["z12"]
        self.xi3 = 2.0 * c["s2"] * (c["z13"] - c["z11"])
        self.xl2 = -2.0 * c["s3"] * c["z2"]
        self.xl3 = -2.0 * c["s3"] * (c["z3"] - c["z1"])
        self.xl4 = -2.0 * c["s3"] * (-21.0 - 9.0 * emsq) * zel
        self.xgh2 = 2.0 * c["s4"] * c["z32"]
        self.xgh3 = 2.0 * c["s4"] * (c["z33"] - c["z31"])
        self.xgh4 = -18.0 * c["s4"] * zel
        self.xh2 = -2.0 * c["s2"] * c["z22"]
        self.xh3 = -2.0 * c["s2"] * (c["z23"] - c["z21"])
        return c

    def _dpper(self, t, init, ep, inclp, nodep, argpp, mp):
        zns, zes, znl, zel = 1.19459e-5, 0.01675, 1.5835218e-4, 0.05490
        zm = self.zmos if init else self.zmos + zns * t
        zf = zm + 2.0 * zes * math.sin(zm)
        sinzf = math.sin(zf)
        f2 = 0.5 * sinzf * sinzf - 0.25
        f3 = -0.5 * sinzf * math.cos(zf)
        ses = self.se2 * f2 + self.se3 * f3
        sis = self.si2 * f2 + self.si3 * f3
        sls = self.sl2 * f2 + self.sl3 * f3 + self.sl4 * sinzf
        sghs = self.sgh2 * f2 + self.sgh3 * f3 + self.sgh4 * sinzf
        shs = self.sh2 * f2 + self.sh3 * f3
        zm = self.zmol if init else self.zmol + znl * t
        zf = zm + 2.0 * zel * math.sin(zm)
        sinzf = math.sin(zf)
        f2 = 0.5 * sinzf * sinzf - 0.25
        f3 = -0.5 * sinzf * math.cos(zf)
        sel = self.ee2 * f2 + self.e3 * f3
        sil = self.xi2 * f2 + self.xi3 * f3
        sll = self.xl2 * f2 + self.xl3 * f3 + self.xl4 * sinzf
        sghl = self.xgh2 * f2 + self.xgh3 * f3 + self.xgh4 * sinzf
        shll = self.xh2 * f2 + self.xh3 * f3
        pe, pinc, pl, pgh, ph = ses + sel, sis + sil, sls + sll, sghs + sghl, shs + shll
        if init:
            return ep, inclp, nodep, argpp, mp
        pe -= self.peo
        pinc -= self.pinco
        pl -= self.plo
        pgh -= self.pgho
        ph -= self.pho
        inclp += pinc
        ep += pe
        sinip, cosip = math.sin(inclp), math.cos(inclp)
        if inclp >= 0.2:
            ph /= sinip
            pgh -= cosip * ph
            argpp += pgh
            nodep += ph
            mp += pl
        else:
            sinop, cosop = math.sin(nodep), math.cos(nodep)
            alfdp, betdp = sinip * sinop, sinip * cosop
            dalf = ph * cosop + pinc * cosip * sinop
            dbet = -ph * sinop + pinc * cosip * cosop
            alfdp += dalf
            betdp += dbet
            nodep = math.fmod(nodep, TWO_PI)
            if nodep < 0.0 and self.mode == "a":
                nodep += TWO_PI
            xls = mp + argpp + cosip * nodep
            dls = pl + pgh - pinc * nodep * sinip
            xls += dls
            xnoh = nodep
            nodep = math.atan2(alfdp, betdp)
            if nodep < 0.0 and self.mode == "a":
                nodep += TWO_PI
            if abs(xnoh - nodep) > PI:
                nodep += TWO_PI if nodep < xnoh else -TWO_PI
            mp += pl
            argpp = xls - mp - cosip * nodep
        return ep, inclp, nodep, argpp, mp

    def _dsinit(self, c, t, tc, em, argpm, inclm, mm, nm, nodem):
        q22, q31, q33 = 1.7891679e-6, 2.1460748e-6, 2.2123015e-7
        root22, root44, root54 = 1.7891679e-6, 7.3636953e-9, 2.1765803e-9
        rptim, root32, root52 = 4.37526908801129966e-3, 3.7393792e-7, 1.1428639e-7
        znl, zns = 1.5835218e-4, 1.19459e-5
        emsq = c["emsq"]
        e = self.tle
        self.irez = 0
        if 0.0034906585 < nm < 0.0052359877:
            self.irez = 1
        if 8.26e-3 <= nm <= 9.24e-3 and em >= 0.5:
            self.irez = 2
        ses = c["ss1"] * zns * c["ss5"]
        sis = c["ss2"] * zns * (c["sz11"] + c["sz13"])
        sls = -zns * c["ss3"] * (c["sz1"] + c["sz3"] - 14.0 - 6.0 * emsq)
        sghs = c["ss4"] * zns * (c["sz31"] + c["sz33"] - 6.0)
        shs = -zns * c["ss2"] * (c["sz21"] + c["sz23"])
        if inclm < 5.2359877e-2 or inclm > PI - 5.2359877e-2:
            shs = 0.0
        if c["sinim"] != 0.0:
            shs = shs / c["sinim"]
        sgs = sghs - c["cosim"] * shs
        self.dedt = ses + c["s1"] * znl * c["s5"]
        self.didt = sis + c["s2"] * znl * (c["z11"] + c["z13"])
        self.dmdt = sls - znl * c["s3"] * (c["z1"] + c["z3"] - 14.0 - 6.0 * emsq)
        sghl = c["s4"] * znl * (c["z31"] + c["z33"] - 6.0)
        shll = -znl * c["s2"] * (c["z21"] + c["z23"])
        if inclm < 5.2359877e-2 or inclm > PI - 5.2359877e-2:
            shll = 0.0
        self.domdt = sgs + sghl
        self.dnodt = shs
        if c["sinim"] != 0.0:
            self.domdt = self.domdt - c["cosim"] / c["sinim"] * shll
            self.dnodt = self.dnodt + shll / c["sinim"]
        dndt = 0.0
        theta = math.fmod(self.gsto + tc * rptim, TWO_PI)
        em = em + self.dedt * t
        if self.irez != 0:
            aonv = (nm / XKE) ** X2O3
            if self.irez == 2:
                cosisq = c["cosim"] * c["cosim"]
                emo = em
                em = e.ecco
                emsqo = emsq
                emsq = self.eccsq
                eoc = em * emsq
                g201 = -0.306 - (em - 0.64) * 0.440
                if em <= 0.65:
                    g211 = 3.616 - 13.2470 * em + 16.2900 * emsq
                    g310 = -19.302 + 117.3900 * em - 228.4190 * emsq + 156.5910 * eoc
                    g322 = -18.9068 + 109.7927 * em - 214.6334 * emsq + 146.5816 * eoc
                    g410 = -41.122 + 242.6940 * em - 471.0940 * emsq + 313.9530 * eoc
                    g422 = -146.407 + 841.8800 * em - 1629.014 * emsq + 1083.4350 * eoc
                    g520 = -532.114 + 3017.977 * em - 5740.032 * emsq + 3708.2760 * eoc
                else:
                    g211 = -72.099 + 331.819 * em - 508.738 * emsq + 266.724 * eoc
                    g310 = -346.844 + 1582.851 * em - 2415.925 * emsq + 1246.113 * eoc
                    g322 = -342.585 + 1554.908 * em - 2366.899 * emsq + 1215.972 * eoc
                    g410 = -1052.797 + 4758.686 * em - 7193.992 * emsq + 3651.957 * eoc
                    g422 = -3581.690 + 16178.110 * em - 24462.770 * emsq + 12422.520 * eoc
                    if em > 0.715:
                        g520 = -5149.66 + 29936.92 * em - 54087.36 * emsq + 31324.56 * eoc
                    else:
                        g520 = 1464.74 - 4664.75 * em + 3763.64 * emsq
                if em < 0.7:
                    g533 = -919.22770 + 4988.6100 * em - 9064.7700 * emsq + 5542.21 * eoc
                    g521 = -822.71072 + 4568.6173 * em - 8491.4146 * emsq + 5337.524 * eoc
                    g532 = -853.66600 + 4690.2500 * em - 8624.7700 * emsq + 5341.4 * eoc
                else:
                    g533 = -37995.780 + 161616.52 * em - 229838.20 * emsq + 109377.94 * eoc
                    g521 = -51752.104 + 218913.95 * em - 309468.16 * emsq + 146349.42 * eoc
                    g532 = -40023.880 + 170470.89 * em - 242699.48 * emsq + 115605.82 * eoc
                sinim, cosim = c["sinim"], c["cosim"]
                sini2 = sinim * sinim
                f220 = 0.75 * (1.0 + 2.0 * cosim + cosisq)
                f221 = 1.5 * sini2
                f321 = 1.875 * sinim * (1.0 - 2.0 * cosim - 3.0 * cosisq)
                f322 = -1.875 * sinim * (1.0 + 2.0 * cosim - 3.0 * cosisq)
                f441 = 35.0 * sini2 * f220
                f442 = 39.3750 * sini2 * sini2
                f522 = 9.84375 * sinim * (sini2 * (1.0 - 2.0 * cosim - 5.0 * cosisq) + 0.33333333 * (-2.0 + 4.0 * cosim + 6.0 * cosisq))
                f523 = sinim * (4.92187512 * sini2 * (-2.0 - 4.0 * cosim + 10.0 * cosisq) + 6.56250012 * (1.0 + 2.0 * cosim - 3.0 * cosisq))
                f542 = 29.53125 * sinim * (2.0 - 8.0 * cosim + cosisq * (-12.0 + 8.0 * cosim + 10.0 * cosisq))
                f543 = 29.53125 * sinim * (-2.0 - 8.0 * cosim + cosisq * (12.0 + 8.0 * cosim - 10.0 * cosisq))
                xno2 = nm * nm
                ainv2 = aonv * aonv
                temp1 = 3.0 * xno2 * ainv2
                temp = temp1 * root22
                self.d2201 = temp * f220 * g201
                self.d2211 = temp * f221 * g211
                temp1 = temp1 * aonv
                temp = temp1 * root32
                self.d3210 = temp * f321 * g310
                self.d3222 = temp * f322 * g322
                temp1 = temp1 * aonv
                temp = 2.0 * temp1 * root44
                self.d4410 = temp * f441 * g410
                self.d4422 = temp * f442 * g422
                temp1 = temp1 * aonv
                temp = temp1 * root52
                self.d5220 = temp * f522 * g520
                self.d5232 = temp * f523 * g532
                temp = 2.0 * temp1 * root54
                self.d5421 = temp * f542 * g521
                self.d5433 = temp * f543 * g533
                self.xlamo = math.fmod(e.mo + e.nodeo + e.nodeo - theta - theta, TWO_PI)
                self.xfact = self.mdot + self.dmdt + 2.0 * (self.nodedot + self.dnodt - rptim) - self.no
                em = emo
                emsq = emsqo
            if self.irez == 1:
                g200 = 1.0 + emsq * (-2.5 + 0.8125 * emsq)
                g310 = 1.0 + 2.0 * emsq
                g300 = 1.0 + emsq * (-6.0 + 6.60937 * emsq)
                f220 = 0.75 * (1.0 + c["cosim"]) * (1.0 + c["cosim"])
                f311 = 0.9375 * c["sinim"] * c["sinim"] * (1.0 + 3.0 * c["cosim"]) - 0.75 * (1.0 + c["cosim"])
                f330 = 1.875 * (1.0 + c["cosim"]) ** 3
                del1 = 3.0 * nm * nm * aonv * aonv
                self.del2 = 2.0 * del1 * f220 * g200 * q22
                self.del3 = 3.0 * del1 * f330 * g300 * q33 * aonv
                self.del1 = del1 * f311 * g310 * q31 * aonv
                self.xlamo = math.fmod(e.mo + e.nodeo + e.argpo - theta, TWO_PI)
                self.xfact = self.mdot + self.xpidot - rptim + self.dmdt + self.domdt + self.dnodt - self.no
            self.xli = self.xlamo
            self.xni = self.no
            self.atime = 0.0

    def _dspace(self, t, tc, em, argpm, inclm, mm, nodem, nm):
        fasx2, fasx4, fasx6 = 0.13130908, 2.8843198, 0.37448087
        g22, g32, g44, g52, g54 = 5.7686396, 0.95240898, 1.8014998, 1.0508330, 4.4108898
        rptim, stepp, stepn, step2 = 4.37526908801129966e-3, 720.0, -720.0, 259200.0
        theta = math.fmod(self.gsto + tc * rptim, TWO_PI)
        em = em + self.dedt * t
        inclm = inclm + self.didt * t
        argpm = argpm + self.domdt * t
        nodem = nodem + self.dnodt * t
        mm = mm + self.dmdt * t
        if self.irez == 0:
            return em, argpm, inclm, mm, nodem, nm
        if self.atime == 0.0 or t * self.atime <= 0.0 or abs(t) < abs(self.atime):
            self.atime, self.xni, self.xli = 0.0, self.no, self.xlamo
        delt = stepp if t > 0.0 else stepn
        while True:
            xli, xni = self.xli, self.xni
            if self.irez != 2:
                xndt = self.del1 * math.sin(xli - fasx2) + self.del2 * math.sin(2.0 * (xli - fasx4)) + self.del3 * math.sin(3.0 * (xli - fasx6))
                xldot = xni + self.xfact
                xnddt = self.del1 * math.cos(xli - fasx2) + 2.0 * self.del2 * math.cos(2.0 * (xli - fasx4)) + 3.0 * self.del3 * math.cos(3.0 * (xli - fasx6))
                xnddt = xnddt * xldot
            else:
                xomi = self.tle.argpo + self.argpdot * self.atime
                x2omi = xomi + xomi
                x2li = xli + xli
                xndt = (self.d2201 * math.sin(x2omi + xli - g22) + self.d2211 * math.sin(xli - g22) + self.d3210 * math.sin(xomi + xli - g32)
                        + self.d3222 * math.sin(-xomi + xli - g32) + self.d4410 * math.sin(x2omi + x2li - g44) + self.d4422 * math.sin(x2li - g44)
                        + self.d5220 * math.sin(xomi + xli - g52) + self.d5232 * math.sin(-xomi + xli - g52) + self.d5421 * math.sin(xomi + x2li - g54)
                        + self.d5433 * math.sin(-xomi + x2li - g54))
                xldot = xni + self.xfact
                xnddt = (self.d2201 * math.cos(x2omi + xli - g22) + self.d2211 * math.cos(xli - g22) + self.d3210 * math.cos(xomi + xli - g32)
                         + self.d3222 * math.cos(-xomi + xli - g32) + self.d5220 * math.cos(xomi + xli - g52) + self.d5232 * math.cos(-xomi + xli - g52)
                         + 2.0 * (self.d4410 * math.cos(x2omi + x2li - g44) + self.d4422 * math.cos(x2li - g44) + self.d5421 * math.cos(xomi + x2li - g54)
                                  + self.d5433 * math.cos(-xomi + x2li - g54)))
                xnddt = xnddt * xldot
            if abs(t - self.atime) >= stepp:
                self.xli = xli + xldot * delt + xndt * step2
                self.xni = xni + xndt * delt + xnddt * step2
                self.atime = self.atime + delt
            else:
                ft = t - self.atime
                break
        nm = self.xni + xndt * ft + xnddt * ft * ft * 0.5
        xl = self.xli + xldot * ft + xndt * ft * ft * 0.5
        mm = xl - 2.0 * nodem + 2.0 * theta if self.irez != 1 else xl - nodem - argpm + theta
        nm = self.no + (nm - self.no)
        return em, argpm, inclm, mm, nodem, nm


# --- frames and the sky -----------------------------------------------------------------------------

OMEGA_EARTH = 7.292115146706979e-5
WGS_A = 6378.137
WGS_F = 1.0 / 298.257223563
WGS_E2 = WGS_F * (2 - WGS_F)


def teme_to_ecef(r, jd):
    th = gmst(jd)
    c, s = math.cos(th), math.sin(th)
    return (c * r[0] + s * r[1], -s * r[0] + c * r[1], r[2])


def ecef_to_geodetic(r):
    lon = math.atan2(r[1], r[0])
    p = math.hypot(r[0], r[1])
    lat = math.atan2(r[2], p * (1 - WGS_E2))
    for _ in range(6):
        s = math.sin(lat)
        n = WGS_A / math.sqrt(1 - WGS_E2 * s * s)
        lat = math.atan2(r[2] + n * WGS_E2 * s, p)
    s = math.sin(lat)
    n = WGS_A / math.sqrt(1 - WGS_E2 * s * s)
    alt = p / math.cos(lat) - n if abs(math.cos(lat)) > 1e-10 else abs(r[2]) - n * (1 - WGS_E2)
    return lat, lon, alt


def geodetic_to_ecef(lat, lon, alt):
    s, c = math.sin(lat), math.cos(lat)
    n = WGS_A / math.sqrt(1 - WGS_E2 * s * s)
    return ((n + alt) * c * math.cos(lon), (n + alt) * c * math.sin(lon), (n * (1 - WGS_E2) + alt) * s)


def look_angles(obs, r):
    lat, lon, alt = obs
    o = geodetic_to_ecef(lat, lon, alt)
    dx, dy, dz = r[0] - o[0], r[1] - o[1], r[2] - o[2]
    sl, cl, so, co = math.sin(lat), math.cos(lat), math.sin(lon), math.cos(lon)
    s = sl * co * dx + sl * so * dy - cl * dz
    e = -so * dx + co * dy
    z = cl * co * dx + cl * so * dy + sl * dz
    rng = math.sqrt(dx * dx + dy * dy + dz * dz)
    az = math.atan2(e, -s)
    return (az + TWO_PI if az < 0 else az), math.asin(z / rng)


def sun_position(jd):
    t = (jd - 2451545.0) / 36525.0
    lmean = math.fmod(280.460 + 36000.77 * t, 360.0)
    m = math.fmod(357.5277233 + 35999.05034 * t, 360.0) * DEG
    lecl = (lmean + 1.914666471 * math.sin(m) + 0.019994643 * math.sin(2 * m)) * DEG
    obl = (23.439291 - 0.0130042 * t) * DEG
    rkm = (1.000140612 - 0.016708617 * math.cos(m) - 0.000139589 * math.cos(2 * m)) * 149597870.7
    return (rkm * math.cos(lecl), rkm * math.cos(obl) * math.sin(lecl), rkm * math.sin(obl) * math.sin(lecl))


def moon_position(jd):
    """The moon in km, equator of date: the Astronomical Almanac's low-precision series, good to about 0.3 degrees."""
    t = (jd - 2451545.0) / 36525.0
    sin = lambda a, b: math.sin(math.fmod(a + b * t, 360.0) * DEG)
    cos = lambda a, b: math.cos(math.fmod(a + b * t, 360.0) * DEG)
    lon = (218.32 + 481267.881 * t + 6.29 * sin(135.0, 477198.87) - 1.27 * sin(259.3, -413335.36) + 0.66 * sin(235.7, 890534.22)
           + 0.21 * sin(269.9, 954397.74) - 0.19 * sin(357.5, 35999.05) - 0.11 * sin(186.5, 966404.03)) * DEG
    lat = (5.13 * sin(93.3, 483202.02) + 0.28 * sin(228.2, 960400.89) - 0.28 * sin(318.3, 6003.15) - 0.17 * sin(217.6, -407332.21)) * DEG
    parallax = (0.9508 + 0.0518 * cos(135.0, 477198.87) + 0.0095 * cos(259.3, -413335.36) + 0.0078 * cos(235.7, 890534.22)
                + 0.0028 * cos(269.9, 954397.74)) * DEG
    obl = (23.439291 - 0.0130042 * t) * DEG
    r = WGS_A / math.sin(parallax)
    x, y, z = math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)
    return (r * x, r * (math.cos(obl) * y - math.sin(obl) * z), r * (math.sin(obl) * y + math.cos(obl) * z))


def phase_cos(at, a, b):
    """The cosine of the angle at one point between two others."""
    u, v = [x - y for x, y in zip(a, at)], [x - y for x, y in zip(b, at)]
    return sum(x * y for x, y in zip(u, v)) / math.hypot(*u) / math.hypot(*v)


def star_position(ra, dec, jd):
    """A catalogue (J2000) star as a far point in the equator of date: IAU 1976 precession, angles in degrees."""
    t = (jd - 2451545.0) / 36525.0
    zeta, z, theta = [x * DEG / 3600.0 for x in ((2306.2181 + 0.30188 * t) * t, (2306.2181 + 1.09468 * t) * t, (2004.3109 - 0.42665 * t) * t)]
    ra, dec = ra * DEG + zeta, dec * DEG
    a = math.cos(dec) * math.sin(ra)
    b = math.cos(theta) * math.cos(dec) * math.cos(ra) - math.sin(theta) * math.sin(dec)
    c = math.sin(theta) * math.cos(dec) * math.cos(ra) + math.cos(theta) * math.sin(dec)
    return tuple(1e13 * x for x in (b * math.cos(z) - a * math.sin(z), a * math.cos(z) + b * math.sin(z), c))


# The planets' orbits: a, e, i, mean longitude, longitude of perihelion, node, and their change in a century.
# JPL's approximate elements (E. M. Standish), for 1800 to 2050. The last number is the brightness at 1 au from the sun and the earth.
PLANETS = {
    "Mercury": ((0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593),
                (0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081), -0.42),
    "Venus": ((0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255),
              (0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418), -4.40),
    "Mars": ((1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891),
             (0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343), -1.52),
    "Jupiter": ((5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
                (-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106), -9.40),
    "Saturn": ((9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448),
               (-0.00125060, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794), -8.88),
}
EARTH = ((1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0),
         (0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0))


def heliocentric(elements, t):
    """Where a planet is, in au from the sun, on the ecliptic of J2000."""
    a, e, i, mean_lon, peri, node = [x + dx * t for x, dx in zip(*elements)]
    m = math.fmod(mean_lon - peri, 360.0) * DEG
    ecc = m + e * math.sin(m)
    for _ in range(12):
        ecc -= (ecc - e * math.sin(ecc) - m) / (1.0 - e * math.cos(ecc))
    x, y = a * (math.cos(ecc) - e), a * math.sqrt(1.0 - e * e) * math.sin(ecc)
    w, n, i = (peri - node) * DEG, node * DEG, i * DEG
    x, y = x * math.cos(w) - y * math.sin(w), x * math.sin(w) + y * math.cos(w)
    return (x * math.cos(n) - y * math.cos(i) * math.sin(n), x * math.sin(n) + y * math.cos(i) * math.cos(n), y * math.sin(i))


def planet_at(name, jd):
    """A planet as a far point in the equator of date, and its magnitude (Astronomical Almanac formulas). Good to about 0.3 degrees and 0.3 magnitudes."""
    t = (jd - 2451545.0) / 36525.0
    now, change, base = PLANETS[name]
    p, earth = heliocentric((now, change), t), heliocentric(EARTH, t)
    x, y, z = [u - v for u, v in zip(p, earth)]
    r, d = math.hypot(*p), math.hypot(x, y, z)
    obl = 23.43928 * DEG
    y, z = y * math.cos(obl) - z * math.sin(obl), y * math.sin(obl) + z * math.cos(obl)
    ra, dec = math.atan2(y, x), math.asin(z / d)
    i = math.acos(max(-1.0, min(1.0, phase_cos(p, (0.0, 0.0, 0.0), earth)))) / DEG
    mag = base + 5.0 * math.log10(r * d) + {"Mercury": 0.0380 * i - 0.000273 * i ** 2 + 0.000002 * i ** 3, "Venus": 0.0009 * i + 0.000239 * i ** 2 - 0.00000065 * i ** 3,
                                            "Mars": 0.016 * i, "Jupiter": 0.005 * i, "Saturn": 0.044 * i}[name]
    if name == "Saturn":  # the rings add light by their tilt towards us
        pole_ra, pole_dec = 40.589 * DEG, 83.537 * DEG
        tilt = abs(math.sin(dec) * math.sin(pole_dec) + math.cos(dec) * math.cos(pole_dec) * math.cos(ra - pole_ra))
        mag += -2.60 * tilt + 1.25 * tilt ** 2
    return star_position(ra / DEG, dec / DEG, jd), mag


def sunlit(r, sun):
    n = math.sqrt(sum(x * x for x in sun))
    u = [x / n for x in sun]
    along = sum(a * b for a, b in zip(r, u))
    if along > 0:
        return True
    return math.sqrt(sum((a - b * along) ** 2 for a, b in zip(r, u))) > WGS_A


def ecef_at(s: Sgp4, jd):
    st = s.propagate((jd - s.tle.jd_epoch) * 1440.0)
    return None if st is None else teme_to_ecef(st[0], jd)


def night(obs, jd0):
    """What is left of this night, or the next one, as two Julian dates (sun 6 degrees down); None without one in 24 hours."""
    dark = lambda jd: look_angles(obs, teme_to_ecef(sun_position(jd), jd))[1] < -6.0 * DEG
    step = 1.0 / 288.0
    a = next((jd0 + k * step for k in range(289) if dark(jd0 + k * step)), None)
    if a is None:
        return None
    b = next((a + k * step for k in range(1, 289) if not dark(a + k * step)), a + 1.0)
    return max(jd0, a - step), b


def find_passes(s: Sgp4, obs, jd0, jd1, min_el):
    step = min(60.0, max(10.0, s.period_minutes() * 60.0 / 200.0)) / 86400.0

    def el(jd):
        r = ecef_at(s, jd)
        return look_angles(obs, r)[1] if r is not None else -10.0

    def crossing(a, b):
        ea = el(a)
        i = 0
        while i < 40 and (b - a) * 86400.0 > 0.05:
            m = 0.5 * (a + b)
            em = el(m)
            if (em > 0) == (ea > 0):
                a, ea = m, em
            else:
                b = m
            i += 1
        return 0.5 * (a + b)

    def golden_max(a, b):
        g = 0.6180339887498949
        c, d = b - g * (b - a), a + g * (b - a)
        fc, fd = el(c), el(d)
        while (b - a) * 86400.0 > 0.1:
            if fc > fd:
                b, d, fd = d, c, fc
                c = b - g * (b - a)
                fc = el(c)
            else:
                a, c, fc = c, d, fd
                d = a + g * (b - a)
                fd = el(d)
        return 0.5 * (a + b)

    out = []
    t = jd0
    prev = el(t)
    if prev > 0:
        while prev > 0 and jd0 - t < 0.1:
            t -= step
            prev = el(t)
    while t < jd1:
        t2 = t + step
        e2 = el(t2)
        if prev <= 0 and e2 > 0:
            p = {"rise": crossing(t, t2), "set": 0.0, "visible": False, "vis_max_el": 0.0, "path": [], "seen": []}
            u = t2
            while u - p["rise"] < 1.0:
                u2 = u + step
                if el(u2) <= 0:
                    p["set"] = crossing(u, u2)
                    break
                u = u2
            if p["set"] == 0:
                p["set"] = u
            t = p["set"]
            prev = el(t + 1e-6)
            p["culminate"] = golden_max(p["rise"], p["set"])
            p["max_el"] = el(p["culminate"])
            if p["max_el"] < min_el:
                continue
            p["rise_az"] = look_angles(obs, ecef_at(s, p["rise"]))[0]
            p["set_az"] = look_angles(obs, ecef_at(s, p["set"]))[0]
            n = min(120, max(2, int((p["set"] - p["rise"]) * 86400.0 / 10.0)))
            for k in range(n + 1):
                jd = p["rise"] + (p["set"] - p["rise"]) * k / n
                r = ecef_at(s, jd)
                if r is None:
                    break
                a = look_angles(obs, r)
                p["path"].append(a)
                if a[1] > 0:
                    sun = teme_to_ecef(sun_position(jd), jd)
                    if sunlit(r, sun) and look_angles(obs, sun)[1] < -6.0 * DEG:
                        if not p["visible"]:
                            p["vis_start"], p["vis_start_at"] = jd, a
                        p["visible"] = True
                        p["vis_end"], p["vis_end_at"] = jd, a
                        p["vis_max_el"] = max(p["vis_max_el"], a[1])
                        p["seen"].append((jd, a, r, sun, k))
            out.append(p)
            continue
        t, prev = t2, e2
    return out


# --- times ------------------------------------------------------------------------------------------

def jd_to_dt(jd):
    """A Julian date as a UTC datetime, rounded to 0.1 s like Orbit's own output."""
    secs = math.floor((jd - 2440587.5) * 86400.0 * 10.0 + 0.5) / 10.0
    return datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(seconds=secs)


def dt_to_jd(dt):
    dt = dt.astimezone(timezone.utc)
    return julian_date(dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second + dt.microsecond / 1e6)


def compass(az):
    dirs = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"]
    return dirs[int(math.floor(math.fmod(az + 11.25 + 360, 360) / 22.5)) % 16]


def go_round(x):
    """Rounds half away from zero, as Orbit's Go code does (Python's round() rounds half to even)."""
    return math.copysign(math.floor(abs(x) + 0.5), x)


def r1(x):
    return go_round(x * 10) / 10 + 0.0


def fmt_local(dt, loc, with_seconds=True):
    d = dt.astimezone(loc)
    name = d.tzname() or ""
    if re.fullmatch(r"UTC[+-]\d\d:\d\d", name):
        name = name[3:]
    return d.strftime("%Y-%m-%d %H:%M:%S" if with_seconds else "%Y-%m-%d %H:%M") + " " + name


def point(dt, loc, el, az):
    dt = dt.replace(microsecond=0)
    return {"utc": dt.strftime("%Y-%m-%dT%H:%M:%SZ"), "local": fmt_local(dt, loc), "elevation_deg": r1(el),
            "azimuth_deg": go_round(az) + 0.0, "direction": compass(az)}


def accuracy(age):
    if age <= 7:
        return "pass times good to about a second"
    if age <= 14:
        return "pass times may be off by several seconds"
    return "stale: pass times may be off by a minute or more; the satellite may have manoeuvred or decayed"


# --- CelesTrak ---------------------------------------------------------------------------------------

GROUPS = ["visual", "stations", "weather", "starlink", "gnss", "science", "amateur"]
MAX_AGE = 2 * 3600


def fail(msg):
    print(f"error: {msg}", file=sys.stderr)
    sys.exit(1)


def data_dir():
    return os.environ.get("ORBIT_DATA") or os.path.join(os.path.expanduser("~"), ".orbit-sky", "tle")


def safe(s):
    return "".join(c if ("a" <= c <= "z" or "0" <= c <= "9") else "_" for c in s.lower())


def elements(file, query):
    """The cached element sets for a query, refreshed when older than two hours; (path, warning)."""
    d = data_dir()
    path = os.path.join(d, file)
    # version 0.2 cached TLEs as .txt: still good to read
    have = max((p for p in (path, path[:-4] + ".txt") if os.path.exists(p)), key=os.path.getmtime, default=None)
    mtime = os.path.getmtime(have) if have else None
    if mtime is not None and time.time() - mtime < MAX_AGE:
        return have, ""
    q = dict(query, FORMAT="csv")  # the TLE format leaves out satellites numbered 100000 and up
    url = "https://celestrak.org/NORAD/elements/gp.php?" + urllib.parse.urlencode(q)
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "orbit-sky"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read(32 << 20).decode("utf-8", "replace")
        err = None
        if data.lstrip().startswith("<") or data.startswith("OBJECT_NAME,") and not data.endswith("\n"):
            err = "the answer was a web page or was cut short"  # a hotel's sign-in page, a broken line: keep the old copy
    except (urllib.error.URLError, http.client.HTTPException, OSError) as e:
        data, err = "", e
    if err is None and data.startswith("OBJECT_NAME,") and "\n" in data.strip():
        try:
            os.makedirs(d, exist_ok=True)
            with open(path, "w", encoding="utf-8", newline="") as f:
                f.write(data)
        except OSError as e:
            raise LookupError(f"cannot write the cache in {d} ({e.strerror or e}): set ORBIT_DATA to a folder that can be written to")
        return path, ""
    if err is None:
        if have:
            os.remove(have)
        raise LookupError(f"CelesTrak has no element sets for {urllib.parse.urlencode(query)}")
    if mtime is not None:
        when = datetime.fromtimestamp(mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        return have, f"could not refresh {os.path.basename(have)} ({err}): using the copy from {when}"
    raise LookupError(f"could not download element sets: {err}")


def read_sets(path, warnings=None):
    """The satellites in a CelesTrak file, CSV or TLE; sets that cannot be read are counted in a warning."""
    out, name, l1, bad = [], "", None, 0
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        text = f.read()
    if text.startswith("OBJECT_NAME,"):
        try:
            for row in csv.DictReader(io.StringIO(text)):
                try:
                    t = Tle.from_omm(row)
                except ValueError:
                    bad += 1
                    continue
                out.append({"catnr": t.satnum, "name": t.name, "epoch": t.epoch, "tle": t})
        except csv.Error:
            bad += 1
    else:
        for line in text.split("\n"):
            line = line.rstrip(" \r")
            if line.startswith("1 ") and len(line) >= 64:
                l1 = line
            elif line.startswith("2 ") and l1:
                try:
                    out.append({"catnr": catalog_number(l1[2:7]), "name": name, "epoch": tle_epoch(l1), "tle": Tle(l1, line, name)})
                except ValueError:
                    bad += 1
                l1 = None
            elif line:
                name = line.strip()
    if bad and warnings is not None:
        warnings.append(f"{bad} element sets in {os.path.basename(path)} could not be read and are left out")
    return out


def tle_epoch(l1):
    yy = int(l1[18:20])
    day = float(l1[20:32].strip())
    year = 1900 + yy if yy >= 57 else 2000 + yy
    return datetime(year, 1, 1, tzinfo=timezone.utc) + timedelta(days=day - 1)


def selection(catnrs, sat, group):
    warnings, sets = [], []

    def add(file, q):
        try:
            p, w = elements(file, q)
        except LookupError as e:
            fail(str(e))
        if w:
            warnings.append(w)
        sets.extend(read_sets(p, warnings))

    if catnrs:
        for c in catnrs.split(","):
            try:
                n = int(c.strip())
            except ValueError:
                n = 0
            if n <= 0:
                fail("--catnr is a comma-separated list of catalog numbers")
            add(f"catnr-{n}.csv", {"CATNR": str(n)})
    elif sat:
        add("name-" + safe(sat) + ".csv", {"NAME": sat})
        if len(sets) > 5:
            names = "; ".join(f"{s['catnr']} {s['name']}" for s in sets[:20])
            fail(f"{len(sets)} satellites match {json.dumps(sat)}; choose with --catnr: {names}")
    elif group:
        if group not in GROUPS:
            fail("--group is one of " + ", ".join(GROUPS))
        if group == "starlink":
            fail("starlink has thousands of satellites: choose some with --catnr")
        add(f"group-{group}.csv", {"GROUP": group})
    else:
        fail("choose satellites with --catnr, --sat or --group")
    return sets, warnings


def parse_time(s):
    if not s:
        return datetime.now(timezone.utc)
    try:
        dt = datetime.fromisoformat(s.replace("Z", "+00:00").replace("z", "+00:00"))
    except ValueError:
        fail("time must be RFC 3339, e.g. 2026-12-01T18:00:00Z")
    if dt.tzinfo is None:
        fail("time must be RFC 3339, e.g. 2026-12-01T18:00:00Z")
    if not 1900 <= dt.year < 3000:
        fail("time must be in the years 1900 to 2999")
    return dt.astimezone(timezone.utc)


def time_zone(tz, offset):
    if offset:
        m = re.fullmatch(r"([+-])(\d{1,2})(?::?(\d\d))?", offset.strip())
        if not m or int(m.group(2)) > 23 or int(m.group(3) or 0) > 59:
            fail("--utc-offset looks like +02:00 or -05:00")
        mins = int(m.group(2)) * 60 + int(m.group(3) or 0)
        return timezone(timedelta(minutes=-mins if m.group(1) == "-" else mins)), offset
    if tz in ("", "UTC", "utc"):
        return timezone.utc, "UTC"
    try:
        from zoneinfo import ZoneInfo
        return ZoneInfo(tz), tz
    except Exception:
        fail(f"--tz {json.dumps(tz)}: this Python has no time-zone database (common on Windows). "
             "Give the zone's UTC offset for those dates instead, e.g. --utc-offset +02:00")


# --- brightness, ranking ------------------------------------------------------------------------------

# Everyday name and standard magnitude (1000 km away, half lit) of the satellites that have a published one.
# Source: Heavens-Above, "Intrinsic brightness" on heavens-above.com/satinfo.aspx?satid=N, read 2026-12-22.
KNOWN = {25544: ("ISS", -1.8), 48274: ("Tiangong", 0.0), 20580: ("Hubble", 2.2)}


def magnitude(std, km, cos_phase):
    """std + 5 log10(km / 1000) - 2.5 log10(1 + cos phase): a sphere, lit in proportion to its phase."""
    return std + 5.0 * math.log10(km / 1000.0) - 2.5 * math.log10(max(1.0 + cos_phase, 1e-6))


def distance(obs, r):
    return math.dist(geodetic_to_ecef(*obs), r)


def magnitude_estimate(catnr, p, obs):
    """The brightest a known satellite gets while it can be seen; None for one without a published value."""
    if catnr not in KNOWN:
        return None
    here = geodetic_to_ecef(*obs)
    return r1(min(magnitude(KNOWN[catnr][1], distance(obs, r), phase_cos(r, here, sun)) for _, _, r, sun, _ in p["seen"]))


SCORE_IS = ("up to 100: half for how high it gets while lit, 30 for how near it is then (all of it within 500 km), 20 for how long "
            "it stays lit (all of it from 5 minutes); satellites with a brightness estimate get 10 more for each magnitude brighter than 3, "
            "so they can pass 100")


def score(top_el, km, lit_minutes, mag):
    return (50.0 * math.sin(top_el) + 30.0 * min(1.0, 500.0 / km) + 20.0 * min(1.0, lit_minutes / 5.0)
            + (10.0 * max(0.0, 3.0 - mag) if mag is not None else 0.0))


# --- passes, tonight ----------------------------------------------------------------------------------

def pass_list(a, loc, obs, jd0, jd1, sets, warnings):
    """Every pass between two times as (record for the JSON, raw pass, element set), in time order."""
    raw = []
    for st in sets:
        try:
            s = Sgp4(st["tle"])
            found = None if s.error else find_passes(s, obs, jd0, jd1, a.min_el * DEG)
        except (ValueError, ZeroDivisionError, OverflowError, TypeError):  # TypeError: it decays in mid-pass
            found = None
        if found is None:
            warnings.append(f"{st['catnr']} {st['name']}: no orbit can be computed from its element set")
            continue
        for p in found:
            raw.append((dict(st, orbit=s), p))
    passes = []
    for st, p in raw:
        rise, cul, set_ = jd_to_dt(p["rise"]), jd_to_dt(p["culminate"]), jd_to_dt(p["set"])
        path = [(round(az / DEG, 1), round(el / DEG, 2)) for az, el in p["path"]]
        best, high_az = -91.0, 0.0
        for az, el in path:
            if el > best:
                best, high_az = el, az
        max_el = round(p["max_el"] / DEG, 3)
        vis_max = round(p["vis_max_el"] / DEG, 2)
        q = {"catnr": st["catnr"], "name": st["name"],
             "rise": point(rise, loc, 0, round(p["rise_az"] / DEG, 1)), "highest": point(cul, loc, max_el, high_az),
             "set": point(set_, loc, 0, round(p["set_az"] / DEG, 1)),
             "duration_s": int((set_ - rise).total_seconds() + 0.5), "worth_looking": False, "why": ""}
        if not p["visible"]:
            q["why"] = "not visible: the sky is not dark, or the satellite is in the earth's shadow"
        elif vis_max < a.min_el:
            q["why"] = f"lit against a dark sky only below {a.min_el:.0f} degrees, too low to see well"
        else:
            q["worth_looking"], q["why"] = True, "in sunlight against a dark sky"
        if p["visible"]:
            q["seen_from"] = point(jd_to_dt(p["vis_start"]), loc, round(p["vis_start_at"][1] / DEG, 2), round(p["vis_start_at"][0] / DEG, 1))
            q["seen_to"] = point(jd_to_dt(p["vis_end"]), loc, round(p["vis_end_at"][1] / DEG, 2), round(p["vis_end_at"][0] / DEG, 1))
            if r1(vis_max):
                q["seen_max_elevation_deg"] = r1(vis_max)
        passes.append((q, p, st))
    passes.sort(key=lambda x: x[0]["rise"]["utc"])
    return passes


def passes_report(a, loc, loc_name, t0, sets, warnings):
    obs = (a.lat * DEG, a.lon * DEG, a.alt_m / 1000.0)
    jd0 = dt_to_jd(t0)
    found = pass_list(a, loc, obs, jd0, jd0 + a.hours / 24.0, sets, warnings)
    els = []
    for st in sets:
        age = (t0 - st["epoch"]).total_seconds() / 86400
        els.append({"catnr": st["catnr"], "name": st["name"], "epoch": st["epoch"].replace(microsecond=0).strftime("%Y-%m-%dT%H:%M:%SZ"),
                    "age_days_at_start": r1(age), "accuracy": accuracy(abs(age))})
    worth = [x for x in found if x[0]["worth_looking"]]
    shown = worth if a.visible_only else found
    res = {"observer": {"lat": a.lat, "lon": a.lon, "alt_m": a.alt_m, "timezone": loc_name},
           "window": {"from": fmt_local(t0, loc, False), "to": fmt_local(t0 + timedelta(hours=a.hours), loc, False)},
           "min_elevation_deg": a.min_el, "element_sets": els, "passes": [q for q, _, _ in shown],
           "summary": {"passes": len(found), "worth_looking": len(worth)}, "warnings": warnings}
    files = write_files(a, worth, shown, obs, loc, loc_name)
    if files:
        res["files"] = files
    return res


def highest_seen(p):
    """(Julian date, azimuth, elevation, position) of the highest sample at which the satellite can be seen."""
    jd, (az, el), r, _, _ = max(p["seen"], key=lambda x: x[1][1])
    return jd, az, el, r


def tonight_report(a, loc, loc_name, t0, sets, warnings):
    """The best passes of the night, best first."""
    obs = (a.lat * DEG, a.lon * DEG, a.alt_m / 1000.0)
    res = {"observer": {"lat": a.lat, "lon": a.lon, "alt_m": a.alt_m, "timezone": loc_name}, "night": None,
           "satellites_checked": len(sets), "worth_looking": 0, "best": [], "score_is": SCORE_IS,
           "note": "clouds are not known; magnitude_estimate is good to about 1 magnitude, lower is brighter, null means no published value",
           "warnings": warnings}
    dark = night(obs, dt_to_jd(t0))
    if not dark:
        res["note"] = "the sky does not get dark here in the next 24 hours, so no satellite can be seen"
        return res
    res["night"] = {"from": fmt_local(jd_to_dt(dark[0]), loc, False), "to": fmt_local(jd_to_dt(dark[1]), loc, False)}
    ranked = []
    for x in pass_list(a, loc, obs, *dark, sets, warnings):
        q, p, st = x
        if q["worth_looking"] and p["vis_end"] >= dark[0]:
            jd, az, el, r = highest_seen(p)
            km, mag = distance(obs, r), magnitude_estimate(st["catnr"], p, obs)
            minutes = (len(p["seen"]) - 1) * (p["set"] - p["rise"]) / (len(p["path"]) - 1) * 1440.0
            ranked.append((score(el, km, minutes, mag), x, {
                "catnr": st["catnr"], "name": st["name"], "seen_from": q["seen_from"],
                "seen_highest": point(jd_to_dt(jd), loc, el / DEG, az / DEG), "seen_to": q["seen_to"],
                "lit_minutes": r1(minutes), "distance_km": int(go_round(km)), "magnitude_estimate": mag,
                "accuracy": accuracy(abs(jd - st["tle"].jd_epoch))}))
    ranked.sort(key=lambda y: (-y[0], y[1][1]["rise"]))
    best = []
    for sc, x, rec in ranked:
        # ships docked to a station fly with it: one line for all of them within 10 km
        at = x[1]["vis_start"]
        host = next((y for y in best if abs(y[0][1]["vis_start"] - at) < 30 / 86400.0
                     and math.dist(ecef_at(y[0][2]["orbit"], at), ecef_at(x[2]["orbit"], at)) < 10.0), None)
        if host:
            host[1].setdefault("flies_with", []).append(f"{rec['catnr']} {rec['name']}")
        else:
            best.append((x, {"rank": len(best) + 1, "score": r1(sc), **rec}))
    res["worth_looking"] = len(best)
    best = best[:a.top]
    res["best"] = [rec for _, rec in best]
    chosen = [x for x, _ in best]
    files = write_files(a, chosen, chosen, obs, loc, loc_name)
    if files:
        res["files"] = files
    return res


def planets_report(a, loc, loc_name, t0):
    """The bright planets and the moon while the sky is dark. No network: they follow from the date."""
    obs = (a.lat * DEG, a.lon * DEG, a.alt_m / 1000.0)
    res = {"observer": {"lat": a.lat, "lon": a.lon, "alt_m": a.alt_m, "timezone": loc_name}, "night": None, "planets": [], "not_seen": [], "moon": None,
           "note": "times are good to a few minutes, directions to about a degree, magnitudes to about 0.3 (lower is brighter); clouds, hills and houses are not known"}
    dark = night(obs, dt_to_jd(t0))
    if not dark:
        res["note"] = "the sky does not get dark here in the next 24 hours"
        return res
    res["night"] = {"from": fmt_local(jd_to_dt(dark[0]), loc, False), "to": fmt_local(jd_to_dt(dark[1]), loc, False)}
    steps = max(1, int((dark[1] - dark[0]) * 288))
    times = [dark[0] + (dark[1] - dark[0]) * k / steps for k in range(steps + 1)]

    def seen(place):
        """From, highest and to, above --min-el in the dark; None if it stays below."""
        up = [(jd, *look_angles(obs, teme_to_ecef(place(jd), jd))[:2]) for jd in times]
        up = [x for x in up if x[2] >= a.min_el * DEG]
        if not up:
            return None
        at = lambda x: point(jd_to_dt(x[0]), loc, x[2] / DEG, x[1] / DEG)
        return {"seen_from": at(up[0]), "seen_highest": at(max(up, key=lambda x: x[2])), "seen_to": at(up[-1])}

    for name in PLANETS:
        when = seen(lambda jd: planet_at(name, jd)[0])
        if when:
            res["planets"].append({"name": name, **when, "magnitude_estimate": r1(planet_at(name, times[len(times) // 2])[1])})
        else:
            res["not_seen"].append({"name": name, "why": f"not {a.min_el:g} degrees up while the sky is dark"})
    res["planets"].sort(key=lambda p: p["magnitude_estimate"])
    when = seen(moon_position)
    res["moon"] = {"lit_percent": int(go_round(100 * moon_at(obs, times[len(times) // 2])[1])), **(when or {"why": f"not {a.min_el:g} degrees up while the sky is dark"})}
    return res


# --- files: calendar and sky chart ----------------------------------------------------------------------

def check_outputs(paths, force):
    paths = [p for p in paths if p]
    if len({os.path.normcase(os.path.abspath(p)) for p in paths}) < len(paths):
        fail("give each output its own file name")
    for p in paths:
        if os.path.exists(p) and not force:
            fail(f"{p} already exists: choose another name, or add --force to replace it")


def save(path, text, force):
    try:
        with open(path, "w" if force else "x", encoding="utf-8", newline="") as f:
            f.write(text)
    except OSError as e:
        fail(f"cannot write {path}: {e.strerror or e}")


def write_files(a, worth, shown, obs, loc, loc_name):
    """Writes --ics and --chart; what was written, for the JSON."""
    files = {}
    if a.ics:
        files["ics"] = {"file": a.ics, "events": len(worth), "alarm_minutes_before": a.alarm or None}
        if worth:
            save(a.ics, calendar(worth, obs, loc, a.alarm), a.force)
    if a.chart:
        files["chart"] = {"file": a.chart, "charts": min(len(shown), MAX_CHARTS)}
        if len(shown) > MAX_CHARTS:
            files["chart"]["left_out"] = len(shown) - MAX_CHARTS
        if shown:
            save(a.chart, chart_page(shown[:MAX_CHARTS], len(shown), obs, loc, loc_name), a.force)
    for f in files.values():
        if not (f.get("events") or f.get("charts")):
            f.update(file=None, note="not written: there is no pass to put in it")
    return files


def title_name(st):
    name = " ".join("".join(c if c.isprintable() else " " for c in st["name"]).split())
    return KNOWN[st["catnr"]][0] if st["catnr"] in KNOWN else name or f"Satellite {st['catnr']}"


def in_words(q, p, st, obs, loc):
    """A visible pass in plain words, and a list of sentences on what the numbers rest on."""
    jd, az, el, _ = highest_seen(p)
    a, b, hi = q["seen_from"], q["seen_to"], point(jd_to_dt(jd), loc, el / DEG, az / DEG)
    clock = lambda pt: pt["local"][11:19]
    top = ("That is its highest. " if hi["utc"] == a["utc"] else
           f"Highest at {clock(hi)} in the {hi['direction']}, {go_round(hi['elevation_deg']):.0f} deg up. ")
    what = (f"Appears at {clock(a)} {a['local'][20:]} in the {a['direction']}, {go_round(a['elevation_deg']):.0f} deg up. {top}"
            f"Gone at {clock(b)} in the {b['direction']}, {go_round(b['elevation_deg']):.0f} deg up.")
    age = jd - st["tle"].jd_epoch
    # for the ISS, a set of 10 December 2026 was 12.5 s off after 11.4 days: too much for "about a second" all week
    good = accuracy(abs(age)).replace("about a second", "a few seconds")
    rests = [f"Orbital data from {st['epoch']:%Y-%m-%d %H:%M} UTC, {r1(abs(age))} days {'before' if age >= 0 else 'after'} the pass: {good}."]
    mag = magnitude_estimate(st["catnr"], p, obs)
    if mag is not None:
        rests.insert(0, f"Estimated magnitude {mag:.1f}, give or take 1 (lower is brighter).")
    return what, rests


def ics_text(s):
    s = "".join(c for c in s if c == "\n" or c.isprintable())
    return s.replace("\\", "\\\\").replace(";", "\\;").replace(",", "\\,").replace("\n", "\\n")


def fold(line):
    """RFC 5545: at most 75 octets a line, never cutting a character."""
    out, n = [], 0
    for ch in line:
        w = len(ch.encode("utf-8"))
        if n + w > 75:
            out.append("\r\n ")
            n = 1
        out.append(ch)
        n += w
    return "".join(out)


def calendar(items, obs, loc, alarm):
    now = datetime.now(timezone.utc)
    utc = lambda dt: dt.strftime("%Y%m%dT%H%M%SZ")
    where = f"{obs[0] / DEG:.1f},{obs[1] / DEG:.1f}"
    lines = ["BEGIN:VCALENDAR", "VERSION:2.0", "PRODID:-//Orbit//sky//EN", "CALSCALE:GREGORIAN"]
    for q, p, st in items:
        what, rests = in_words(q, p, st, obs, loc)
        start, end = (datetime.fromisoformat(q[k]["utc"].replace("Z", "+00:00")) for k in ("seen_from", "seen_to"))
        top = go_round(highest_seen(p)[2] / DEG)
        title = f"{title_name(st)}, up to {top:.0f} deg, {q['seen_from']['direction']} to {q['seen_to']['direction']}"
        # A satellite comes back after 87 minutes at the least, so 80-minute slots keep passes apart, and a pass
        # keeps its UID when newer data moves it by seconds.
        slot = int(p["culminate"] * 18)
        uid = hashlib.sha256(f"{st['catnr']}|{where}|{slot}".encode()).hexdigest()[:24]
        lines += ["BEGIN:VEVENT", f"UID:{uid}@orbit-sky", f"DTSTAMP:{utc(now)}", f"SEQUENCE:{int(now.timestamp()) // 60}",
                  f"DTSTART:{utc(start)}", f"DTEND:{utc(max(end, start + timedelta(seconds=10)))}", "SUMMARY:" + ics_text(title),
                  "DESCRIPTION:" + ics_text("\n".join([what, *rests, "Clouds are not known: check the sky first."])), "TRANSP:TRANSPARENT"]
        if alarm:
            lines += ["BEGIN:VALARM", "ACTION:DISPLAY", f"TRIGGER:-PT{alarm}M", "DESCRIPTION:" + ics_text(title), "END:VALARM"]
        lines.append("END:VEVENT")
    lines.append("END:VCALENDAR")
    return "\r\n".join(fold(x) for x in lines) + "\r\n"


# Name, right ascension and declination in degrees (J2000), magnitude: the brightest stars, and four easy patterns.
STARS = [
    ("Sirius", 101.287, -16.716, -1.46), ("Canopus", 95.988, -52.696, -0.74), ("Alpha Centauri", 219.902, -60.834, -0.27),
    ("Arcturus", 213.915, 19.182, -0.05), ("Vega", 279.235, 38.784, 0.03), ("Capella", 79.172, 45.998, 0.08),
    ("Rigel", 78.634, -8.202, 0.13), ("Procyon", 114.825, 5.225, 0.34), ("Achernar", 24.429, -57.237, 0.46),
    ("Betelgeuse", 88.793, 7.407, 0.5), ("Hadar", 210.956, -60.373, 0.61), ("Altair", 297.696, 8.868, 0.76),
    ("Acrux", 186.650, -63.099, 0.76), ("Aldebaran", 68.980, 16.509, 0.86), ("Antares", 247.352, -26.432, 0.96),
    ("Spica", 201.298, -11.161, 0.97), ("Pollux", 116.329, 28.026, 1.14), ("Fomalhaut", 344.413, -29.622, 1.16),
    ("Deneb", 310.358, 45.280, 1.25), ("Mimosa", 191.930, -59.689, 1.25), ("Regulus", 152.093, 11.967, 1.39),
    ("Castor", 113.650, 31.888, 1.58), ("Gacrux", 187.791, -57.113, 1.64), ("Bellatrix", 81.283, 6.350, 1.64),
    ("Elnath", 81.573, 28.608, 1.65), ("Alnilam", 84.053, -1.202, 1.69), ("Alnitak", 85.190, -1.943, 1.77),
    ("Alioth", 193.507, 55.960, 1.77), ("Dubhe", 165.932, 61.751, 1.79), ("Alkaid", 206.885, 49.313, 1.86),
    ("Peacock", 306.412, -56.735, 1.94), ("Polaris", 37.955, 89.264, 1.98), ("Mizar", 200.981, 54.925, 2.04),
    ("Alpheratz", 2.097, 29.090, 2.06), ("Saiph", 86.939, -9.670, 2.09), ("Mintaka", 83.002, -0.299, 2.23),
    ("Schedar", 10.127, 56.537, 2.24), ("Caph", 2.295, 59.150, 2.27), ("Merak", 165.460, 56.382, 2.37),
    ("Phecda", 178.458, 53.695, 2.44), ("Gamma Cassiopeiae", 14.177, 60.717, 2.47), ("Ruchbah", 21.454, 60.235, 2.68),
    ("Delta Crucis", 183.786, -58.749, 2.79), ("Megrez", 183.857, 57.033, 3.31), ("Segin", 28.599, 63.670, 3.37)]
PATTERNS = {
    "Big Dipper": ["Alkaid Mizar Alioth Megrez Phecda Merak Dubhe Megrez"],
    "Orion": ["Betelgeuse Bellatrix Mintaka Rigel Saiph Alnitak Betelgeuse", "Mintaka Alnilam Alnitak"],
    "Cassiopeia": ["Caph|Schedar|Gamma Cassiopeiae|Ruchbah|Segin"],
    "Southern Cross": ["Acrux Gacrux", "Mimosa|Delta Crucis"]}
MAX_CHARTS = 40
SKY_R = 178.0


def sky_xy(az, el):
    """Where a direction falls on the chart: zenith in the middle, horizon on the circle, north up, east left."""
    d = SKY_R * (1.0 - el / (PI / 2))
    return -d * math.sin(az), -d * math.cos(az)


def stars_at(obs, jd):
    return {name: look_angles(obs, teme_to_ecef(star_position(ra, dec, jd), jd)) for name, ra, dec, _ in STARS}


def moon_at(obs, jd):
    """((azimuth, elevation), lit share) of the moon."""
    moon = moon_position(jd)
    return look_angles(obs, teme_to_ecef(moon, jd)), (1.0 + phase_cos(moon, (0.0, 0.0, 0.0), sun_position(jd))) / 2.0


def sky_svg(q, p, st, obs, loc, label):
    out, taken = [], []
    esc = lambda s: html.escape(s, quote=True)

    def text(x, y, s, cls, anchor="middle", force=False):
        """Writes a label unless it would cover another one; says whether it did."""
        w = len(s) * 5.6 + 2.0
        x0 = x - (w / 2 if anchor == "middle" else w if anchor == "end" else 0.0)
        box = (x0, y - 10.0, x0 + w, y + 3.0)
        if not force and any(box[0] < b[2] and b[0] < box[2] and box[1] < b[3] and b[1] < box[3] for b in taken):
            return False
        taken.append(box)
        out.append(f'<text x="{x:.1f}" y="{y:.1f}" class="{cls}" text-anchor="{anchor}">{esc(s)}</text>')
        return True

    out.append(f'<circle r="{SKY_R:.0f}" class="sky"/>')
    for el in (30, 60):
        out.append(f'<circle r="{SKY_R * (1 - el / 90):.1f}" class="grid"/>')
    out.append(f'<path class="grid" d="M0 {-SKY_R:.0f}V{SKY_R:.0f}M{-SKY_R:.0f} 0H{SKY_R:.0f}"/>')
    for k, name in enumerate(["N", "NE", "E", "SE", "S", "SW", "W", "NW"]):
        x, y = sky_xy(k * PI / 4, 0.0)
        text(x * 1.075, y * 1.075 + 4, name, "dir" if k % 2 == 0 else "dir minor", force=True)

    # stars and moon at the middle of the visible part; labels keep clear of the moon and the bright stars
    mid = (p["vis_start"] + p["vis_end"]) / 2 if p["seen"] else p["culminate"]
    where = {n: a for n, a in stars_at(obs, mid).items() if a[1] > 0}
    (az, el), share = moon_at(obs, mid)
    for d, spots in ((8.0, [(az, el)]), (3.0, [where[n] for n, _, _, mag in STARS if n in where and mag < 1.5])):
        taken += [(x - d, y - d, x + d, y + d) for x, y in (sky_xy(*a) for a in spots)]

    # the satellite's path: consecutive computed samples, solid only between two samples at which it can be seen
    lit = {x[4] for x in p["seen"]}
    pts = [sky_xy(az, max(el, 0.0)) for az, el in p["path"]]
    track, k = [], 0
    while k < len(pts) - 1:
        on = k in lit and k + 1 in lit
        m = k + 1
        while m < len(pts) - 1 and (m in lit and m + 1 in lit) == on:
            m += 1
        track.append(f'<polyline class="{"lit" if on else "shadow"}" points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in pts[k:m + 1])}"/>')
        k = m

    def beside(jd):
        """A point on the path at a moment, and the unit vector across the path, away from the middle of the chart."""
        a, b = (sky_xy(*look_angles(obs, ecef_at(st["orbit"], t))) for t in (jd, jd - 5 / 86400.0))  # back: a decaying one has no later
        dx, dy = a[0] - b[0], a[1] - b[1]
        n = math.hypot(dx, dy) or 1.0
        nx, ny = -dy / n, dx / n
        if nx * a[0] + ny * a[1] < 0:
            nx, ny = -nx, -ny
        return a, (nx, ny), (dx / n, dy / n)

    marks, written = [], set()

    def mark(jd, cls, size):
        (x, y), (nx, ny), _ = beside(jd)
        marks.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{size}" class="{cls}"/>')
        clock = jd_to_dt(jd).astimezone(loc).strftime("%H:%M")
        if clock not in written:
            for nx, ny in ((nx, ny), (-nx, -ny)):
                anchor = "start" if nx > 0.35 else "end" if nx < -0.35 else "middle"
                if text(x + nx * 8, y + ny * 8 + (4 + 4 * ny), clock, "time" if cls == "tick on" else "time off", anchor):
                    written.add(clock)
                    break

    if p["seen"]:
        mark(p["vis_start"], "tick on", 3.6)
        mark(p["vis_end"], "tick on", 3.6)
    minutes = (p["set"] - p["rise"]) * 1440.0
    step = next((m for m in (1, 2, 5, 10, 15, 30, 60, 120, 240) if minutes / m <= 15), 480)
    first = jd_to_dt(p["rise"]).replace(second=0, microsecond=0) + timedelta(minutes=1)
    first += timedelta(minutes=-(first.hour * 60 + first.minute) % step)
    jd = dt_to_jd(first)
    while jd < p["set"]:
        near = round((jd - p["rise"]) / (p["set"] - p["rise"]) * (len(pts) - 1))
        mark(jd, "tick on" if near in lit else "tick", 2.2)
        jd += step / 1440.0
    taken += [(x - 1.5, y - 1.5, x + 1.5, y + 1.5) for x, y in pts]

    sky = []
    for name, lines in PATTERNS.items():
        used = []
        for line in lines:
            stars = line.split("|") if "|" in line else line.split()
            for u, v in zip(stars, stars[1:]):
                if u in where and v in where:
                    used += [sky_xy(*where[u]), sky_xy(*where[v])]
                    sky.append('<line class="pattern" x1="{:.1f}" y1="{:.1f}" x2="{:.1f}" y2="{:.1f}"/>'.format(*used[-2], *used[-1]))
        if len(used) > 3:
            x = sum(x for x, _ in used) / len(used)
            text(x, max(y for _, y in used) + 13, name, "name") or text(x, min(y for _, y in used) - 6, name, "name")
    if el > 0:
        x, y = sky_xy(az, el)
        sky.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" class="moon"/>')
        text(x, y + 20, f"Moon, {share * 100:.0f}% lit", "name") or text(x, y - 13, f"Moon, {share * 100:.0f}% lit", "name")
    for name, _, _, mag in STARS:
        if name in where:
            x, y = sky_xy(*where[name])
            sky.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{max(1.0, 3.0 - 0.75 * mag):.1f}" class="star"/>')
            if mag < 1.5 or name == "Polaris":
                text(x, y + 14, name, "name") or text(x, y - 7, name, "name")

    arrow = ""
    if p["seen"] and math.dist(beside(p["vis_start"])[0], beside(p["vis_end"])[0]) > 50:
        jd = p["vis_start"] + 0.45 * (p["vis_end"] - p["vis_start"])
        (x, y), _, (dx, dy) = beside(jd)
        arrow = f'<path class="arrow" transform="translate({x:.1f} {y:.1f}) rotate({math.degrees(math.atan2(dy, dx)):.0f})" d="M8 0L-4 5V-5Z"/>'
    grid = next(i for i, x in enumerate(out) if "<text" in x)
    return (f'<svg viewBox="-205 -205 410 410" role="img" aria-label="{esc(label)}">' + "".join(out[:grid] + sky + track + marks) + arrow
            + "".join(out[grid:]) + "</svg>"), mid


CHART_CSS = """
:root{color-scheme:light dark;--bg:#fff;--ink:#16202e;--soft:#566176;--line:#cfd7e3;--sky:#edf2fa;--grid:#c3cede;--star:#1f2c44;--path:#b3261e;--off:#6b778c;--moon:#e0b23c}
@media screen and (prefers-color-scheme:dark){:root{--bg:#0d1117;--ink:#e8edf5;--soft:#a3aec0;--line:#2c3646;--sky:#111c33;--grid:#33425e;--star:#f1f5ff;--path:#ffb454;--off:#8e9bb3;--moon:#f3dc92}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
main{max-width:720px;margin:0 auto;padding:20px 16px 40px}
h1{font-size:1.5rem;line-height:1.25;margin:0 0 4px}
h2{font-size:1.3rem;line-height:1.3;margin:0;overflow-wrap:anywhere}
p{margin:6px 0}
.soft{color:var(--soft);font-size:.9rem}
a{color:inherit}
nav ol{padding-left:1.4em;margin:12px 0}
section{border-top:1px solid var(--line);margin-top:24px;padding-top:20px}
svg{display:block;width:100%;max-width:620px;margin:8px auto;font-family:inherit}
table{width:100%;border-collapse:collapse;margin:8px 0}
th,td{text-align:left;padding:6px 8px 6px 0;border-bottom:1px solid var(--line);font-variant-numeric:tabular-nums}
th{font-weight:600}
.sky{fill:var(--sky);stroke:var(--off);stroke-width:1.2}
.grid{fill:none;stroke:var(--grid);stroke-width:.7}
.pattern{stroke:var(--off);stroke-width:.7;opacity:.75}
.star{fill:var(--star)}
.moon{fill:var(--moon);stroke:var(--off);stroke-width:.8}
.lit{fill:none;stroke:var(--path);stroke-width:3;stroke-linecap:round;stroke-linejoin:round}
.shadow{fill:none;stroke:var(--off);stroke-width:1.8;stroke-dasharray:5 4}
.tick{fill:var(--off)}
.tick.on,.arrow{fill:var(--path)}
.tick.on{stroke:var(--sky);stroke-width:1}
svg text{font-size:10.5px;fill:var(--ink);paint-order:stroke;stroke:var(--sky);stroke-width:2.5px;stroke-linejoin:round}
svg text.dir{font-size:14px;font-weight:700;stroke:none}
svg text.minor{font-size:10.5px;font-weight:400;fill:var(--soft)}
svg text.time{font-weight:700}
svg text.off{font-weight:400;fill:var(--soft)}
svg text.name{font-size:9.5px;fill:var(--soft)}
.key{display:flex;flex-wrap:wrap;gap:4px 20px;padding:0;margin:8px 0;list-style:none;font-size:.9rem}
.key svg{display:inline-block;width:34px;height:10px;margin:0 6px 0 0;vertical-align:middle}
@media print{main{max-width:none;padding:0}nav{display:none}section{border:0;margin:0;padding:0;break-inside:avoid}section+section{break-before:page}svg{max-width:150mm}body{font-size:11pt}*{print-color-adjust:exact;-webkit-print-color-adjust:exact}}
"""


def chart_page(items, total, obs, loc, loc_name):
    esc = lambda s: html.escape("".join(c for c in str(s) if c.isprintable()), quote=True)
    links, parts = [], []
    for i, (q, p, st) in enumerate(items, 1):
        name = title_name(st)
        if p["seen"]:
            what, rests = in_words(q, p, st, obs, loc)
            jd, az, el, _ = highest_seen(p)
            rows = [("Appears", q["seen_from"]), ("Highest", point(jd_to_dt(jd), loc, el / DEG, az / DEG)), ("Gone", q["seen_to"])]
        else:
            what, rests = "It cannot be seen: " + q["why"].removeprefix("not visible: ") + ".", []
            rows = [("Rises", q["rise"]), ("Highest", q["highest"]), ("Sets", q["set"])]
        day = f"{datetime.strptime(rows[0][1]['local'][:10], '%Y-%m-%d'):%A} {rows[0][1]['local'][:10]}"
        svg, mid = sky_svg(q, p, st, obs, loc, f"Sky chart of {name}. {what}")
        table = "".join(f"<tr><th scope=\"row\">{a}</th><td>{b['local'][11:19]}</td><td>{b['direction']}</td><td>{go_round(b['elevation_deg']):.0f}&deg;</td></tr>"
                        for a, b in rows)
        links.append(f'<li><a href="#pass-{i}">{esc(name)}, {esc(rows[0][1]["local"][:16])}, up to {go_round(rows[1][1]["elevation_deg"]):.0f}&deg;</a></li>')
        parts.append(f'''<section id="pass-{i}">
<h2>{esc(name)}, {day}</h2>
<p>{esc(what)}</p>
{svg}
<ul class="key"><li><svg viewBox="0 0 34 10" aria-hidden="true"><path class="lit" d="M2 5H32"/></svg>you can see it</li><li><svg viewBox="0 0 34 10" aria-hidden="true"><path class="shadow" d="M2 5H32"/></svg>you cannot: in the earth's shadow, or the sky is too bright</li></ul>
<table><thead><tr><th scope="col">What</th><th scope="col">Time</th><th scope="col">Look</th><th scope="col">Height</th></tr></thead><tbody>{table}</tbody></table>
<p class="soft">Stars and Moon as at {jd_to_dt(mid).astimezone(loc):%H:%M}. {esc(" ".join(rests))}</p>
</section>''')
    lat, lon = obs[0] / DEG, obs[1] / DEG
    place = f"{abs(lat):.2f}&deg; {'N' if lat >= 0 else 'S'}, {abs(lon):.2f}&deg; {'E' if lon >= 0 else 'W'}"
    nav = f'<nav aria-label="Passes"><ol>{"".join(links)}</ol></nav>' if len(items) > 1 else ""
    more = f"<p>Only the first {len(items)} of {total} passes are drawn. Ask for fewer satellites or hours to see the others.</p>" if total > len(items) else ""
    return f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Sky chart: {esc(title_name(items[0][2])) if len(items) == 1 else f"{len(items)} satellite passes"}</title>
<style>{CHART_CSS}</style>
</head>
<body>
<main>
<h1>Where to look</h1>
<p class="soft">Seen from {place}. Times: {esc(loc_name)}.</p>
<p>The circle is the whole sky: its edge is the horizon and its middle is straight overhead. Face the direction where the satellite appears and turn the page until that letter is at the bottom.</p>
{nav}{more}
{"".join(parts)}
<p class="soft">Star positions are good to a fraction of a degree. Clouds, trees, buildings, city lights and planets are not shown: a bright "star" that is not on the chart is often a planet.</p>
</main>
</body>
</html>
'''


# --- demo -----------------------------------------------------------------------------------------------

DEMO_SETS = """OBJECT_NAME,OBJECT_ID,EPOCH,MEAN_MOTION,ECCENTRICITY,INCLINATION,RA_OF_ASC_NODE,ARG_OF_PERICENTER,MEAN_ANOMALY,EPHEMERIS_TYPE,CLASSIFICATION_TYPE,NORAD_CAT_ID,ELEMENT_SET_NO,REV_AT_EPOCH,BSTAR,MEAN_MOTION_DOT,MEAN_MOTION_DDOT
DEMO STATION (invented),2026-000A,2026-12-01T12:00:00.000000,15.50000000,.0006,51.6000,260.0000,90.0000,185.0000,0,U,999001,999,1,.1E-3,.5E-4,0
DEMO ROCKET BODY (invented),2026-000B,2026-12-01T12:00:00.000000,14.30000000,.0030,82.5000,165.0000,120.0000,10.0000,0,U,999002,999,1,.5E-4,.1E-5,0
DEMO TELESCOPE (invented),2026-000C,2026-12-01T12:00:00.000000,15.10000000,.0002,60.0000,195.0000,80.0000,250.0000,0,U,999003,999,1,.5E-4,.1E-4,0
"""


def demo(ap, out, force):
    """Writes an invented sample and runs passes and tonight on it, without the network."""
    names = ["sample-elements.csv", "passes.json", "passes.ics", "chart.html", "tonight.json"]
    sample, passes, ics, chart, best = paths = [os.path.join(out, n) for n in names]
    check_outputs(paths, force)
    try:
        os.makedirs(out, exist_ok=True)
    except OSError as e:
        fail(f"cannot create {out}: {e.strerror or e}")
    save(sample, DEMO_SETS, force)
    place = ["--lat", "51.5", "--lon", "-0.13", "--start", "2026-12-01T15:00:00Z"] + (["--force"] if force else [])
    t0 = parse_time("2026-12-01T15:00:00Z")
    a = ap.parse_args(["passes", *place, "--hours", "24", "--visible-only", "--ics", ics, "--chart", chart])
    found = passes_report(a, timezone.utc, "UTC", t0, read_sets(sample), [])
    save(passes, json.dumps(found, indent=1, ensure_ascii=False) + "\n", force)
    top = tonight_report(ap.parse_args(["tonight", *place]), timezone.utc, "UTC", t0, read_sets(sample), [])
    save(best, json.dumps(top, indent=1, ensure_ascii=False) + "\n", force)
    return {"demo": "INVENTED SAMPLE: these three satellites do not exist. Do not go out to look for them.",
            "observer": found["observer"], "satellites": [s["name"] for s in found["element_sets"]],
            "worth_looking": found["summary"]["worth_looking"],
            "best_tonight": [f"{b['name']}, {b['seen_from']['local']}, up to {b['seen_highest']['elevation_deg']} deg, score {b['score']}" for b in top["best"]],
            "files": paths, "next": "for real satellites: python sky.py tonight --lat LAT --lon LON --tz ZONE"}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python sky.py", description="When and where to look for a satellite or a planet.")
    ap.add_argument("command", choices=["find", "passes", "tonight", "planets", "where", "demo"])
    ap.add_argument("name", nargs="?")
    ap.add_argument("--lat", type=float)
    ap.add_argument("--lon", type=float)
    ap.add_argument("--alt-m", type=float, default=0.0)
    ap.add_argument("--catnr", default="")
    ap.add_argument("--sat", default="")
    ap.add_argument("--group", default="")
    ap.add_argument("--hours", type=float, default=24.0)
    ap.add_argument("--min-el", type=float, default=10.0)
    ap.add_argument("--tz", default="UTC")
    ap.add_argument("--utc-offset", default="")
    ap.add_argument("--start", default="")
    ap.add_argument("--time", default="")
    ap.add_argument("--visible-only", action="store_true")
    ap.add_argument("--ics", default="", metavar="FILE")
    ap.add_argument("--alarm", type=int, default=10, metavar="MINUTES")
    ap.add_argument("--chart", default="", metavar="FILE")
    ap.add_argument("--top", type=int, default=5)
    ap.add_argument("--out", default="", metavar="DIR")
    ap.add_argument("--force", action="store_true")
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--utc-offset" in argv[:-1]:  # before Python 3.14, argparse takes "-05:00" for an option
        i = argv.index("--utc-offset")
        argv[i:i + 2] = ["--utc-offset=" + argv[i + 1]]
    a = ap.parse_args(argv)
    sys.stdout.reconfigure(encoding="utf-8")
    now = datetime.now(timezone.utc)
    emit = lambda o: print(json.dumps(o, indent=1, ensure_ascii=False))

    if a.command == "find":
        if not a.name or len(a.name.strip()) < 2:
            fail("usage: python sky.py find NAME (at least 2 characters)")
        try:
            p, w = elements("name-" + safe(a.name) + ".csv", {"NAME": a.name})
        except LookupError as e:
            emit({"query": a.name, "satellites": [], "note": str(e)})
            return 0
        problems = []
        res = {"query": a.name, "satellites": [{"catnr": s["catnr"], "name": s["name"],
                                                 "element_set_age_days": r1((now - s["epoch"]).total_seconds() / 86400)} for s in read_sets(p, problems)]}
        if w or problems:
            res["warning"] = "; ".join(filter(None, [w, *problems]))
        emit(res)
        return 0

    if a.command in ("passes", "tonight", "planets"):
        if a.lat is None or a.lon is None or not -90 <= a.lat <= 90 or not -180 <= a.lon <= 180:
            fail("--lat (-90..90) and --lon (-180..180) are required")
        if not 1 <= a.hours <= 240 or not 0 <= a.min_el <= 90 or not -500 <= a.alt_m <= 9000:
            fail("--hours 1..240, --min-el 0..90, --alt-m -500..9000")
        if not 0 <= a.alarm <= 1440 or not 1 <= a.top <= 50:
            fail("--alarm 0..1440 minutes, --top 1..50")
        if a.command == "planets":
            emit(planets_report(a, *time_zone(a.tz, a.utc_offset), parse_time(a.start).replace(microsecond=0)))
            return 0
        if a.command == "tonight" and not (a.catnr or a.sat or a.group):
            a.group = "visual"
        check_outputs([a.ics, a.chart], a.force)
        loc, loc_name = time_zone(a.tz, a.utc_offset)
        t0 = parse_time(a.start).replace(microsecond=0)
        sets, warnings = selection(a.catnr, a.sat, a.group)
        emit((passes_report if a.command == "passes" else tonight_report)(a, loc, loc_name, t0, sets, warnings))
        return 0

    if a.command == "demo":
        if not a.out:
            fail("usage: python sky.py demo --out DIR")
        emit(demo(ap, a.out, a.force))
        return 0

    if not a.catnr or "," in a.catnr:
        fail("usage: python sky.py where --catnr N [--time RFC3339]")
    sets, warnings = selection(a.catnr, "", "")
    t = parse_time(a.time).replace(microsecond=0)
    jd = dt_to_jd(t)
    for st in sets:
        try:
            r = ecef_at(Sgp4(st["tle"]), jd)
        except (ValueError, ZeroDivisionError, OverflowError):
            r = None
        if r is None:
            continue
        lat, lon, alt = ecef_to_geodetic(r)
        emit({"catnr": st["catnr"], "name": st["name"], "time": t.strftime("%Y-%m-%dT%H:%M:%SZ"), "lat": round(lat / DEG, 4),
              "lon": round(lon / DEG, 4), "alt_km": round(alt, 2), "element_set_age_days": r1((t - sets[0]["epoch"]).total_seconds() / 86400),
              "warnings": warnings})
        return 0
    fail("no position: the element set may be decayed")


if __name__ == "__main__":
    sys.exit(main())
