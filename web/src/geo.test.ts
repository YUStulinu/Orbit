import { describe, expect, it } from "vitest";
import {
  EARTH_RADIUS, ecefToScene, extrapolate, geodeticToEcef, gmst, julianDate, latLonToScene, lookAngles, skyXY, subsolarPoint,
} from "./geo";

describe("time", () => {
  it("julian date of J2000", () => {
    expect(julianDate(new Date(Date.UTC(2000, 0, 1, 12)))).toBeCloseTo(2451545.0, 9);
  });
  it("GMST matches Vallado example 3-5 (1992-08-20 12:14 UT1: 152.578788810 deg)", () => {
    const jd = julianDate(new Date(Date.UTC(1992, 7, 20, 12, 14)));
    expect((gmst(jd) * 180) / Math.PI).toBeCloseTo(152.578788810, 4);
  });
});

describe("coordinates", () => {
  it("equator and pole", () => {
    expect(geodeticToEcef(0, 0)[0]).toBeCloseTo(EARTH_RADIUS, 6);
    expect(geodeticToEcef(90, 0)[2]).toBeCloseTo(6356.752, 3);
  });
  it("a point straight up is at the zenith, one to the north at azimuth 0", () => {
    const up = geodeticToEcef(44.43, 26.1, 400);
    const l = lookAngles(44.43, 26.1, 0, up);
    expect(l.el).toBeCloseTo(90, 6);
    expect(l.range).toBeCloseTo(400, 6);
    const north = lookAngles(44.43, 26.1, 0, geodeticToEcef(50, 26.1, 400));
    expect(north.az).toBeCloseTo(0, 6);
    const east = lookAngles(0, 0, 0, geodeticToEcef(0, 5, 400));
    expect(east.az).toBeCloseTo(90, 6);
    expect(east.el).toBeGreaterThan(0);
  });
  it("the scene puts the north pole up and agrees for both inputs", () => {
    const a = latLonToScene(45, 30);
    const p = geodeticToEcef(45, 30);
    const b = ecefToScene(p);
    const n = Math.hypot(...b);
    for (let i = 0; i < 3; i++) expect(b[i] / n).toBeCloseTo(a[i], 2);
    expect(latLonToScene(90, 0)[1]).toBeCloseTo(1, 12);
  });
});

describe("sun", () => {
  it("is over the equator at the equinox and over the tropic at the solstice", () => {
    expect(Math.abs(subsolarPoint(new Date(Date.UTC(2026, 2, 20, 14, 46))).lat)).toBeLessThan(0.05);
    expect(subsolarPoint(new Date(Date.UTC(2026, 5, 21, 8, 25))).lat).toBeCloseTo(23.44, 1);
  });
  it("is near the Greenwich meridian at noon UTC (equation of time < 17 minutes)", () => {
    const lon = subsolarPoint(new Date(Date.UTC(2026, 10, 10, 12))).lon;
    // 10 November: apparent noon at Greenwich is 11:44 UTC, so at 12:00 the sun is 4 degrees west.
    expect(lon).toBeGreaterThan(-5);
    expect(lon).toBeLessThan(-3);
  });
});

describe("sky map and motion", () => {
  it("zenith in the centre, north up, east right", () => {
    expect(skyXY(0, 90, 100)).toEqual([0, -0]);
    const [nx, ny] = skyXY(0, 0, 100);
    expect(nx).toBeCloseTo(0, 9);
    expect(ny).toBeCloseTo(-100, 9);
    const [ex, ey] = skyXY(90, 45, 100);
    expect(ex).toBeCloseTo(50, 9);
    expect(ey).toBeCloseTo(0, 9);
  });
  it("extrapolates along the velocity", () => {
    expect(extrapolate([7000, 0, 0], [0, 7.5, 0], 10)).toEqual([7000, 75, 0]);
  });
});
