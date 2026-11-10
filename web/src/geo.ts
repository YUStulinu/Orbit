// Geometry for the globe and the sky map. Positions are earth-fixed (ECEF, km) as the API returns them.

export type Vec3 = [number, number, number];

export const EARTH_RADIUS = 6378.137; // WGS-84 equatorial radius, km
const F = 1 / 298.257223563;
const E2 = F * (2 - F);
const DEG = Math.PI / 180;

export function julianDate(date: Date): number {
  return date.getTime() / 86400000 + 2440587.5;
}

/** Greenwich mean sidereal time (IAU-82), radians. */
export function gmst(jd: number): number {
  const t = (jd - 2451545.0) / 36525;
  const sec = 67310.54841 + (876600 * 3600 + 8640184.812866) * t + 0.093104 * t * t - 6.2e-6 * t * t * t;
  const r = ((sec % 86400) / 240) * DEG;
  return r < 0 ? r + 2 * Math.PI : r;
}

export function geodeticToEcef(latDeg: number, lonDeg: number, altKm = 0): Vec3 {
  const lat = latDeg * DEG, lon = lonDeg * DEG;
  const n = EARTH_RADIUS / Math.sqrt(1 - E2 * Math.sin(lat) ** 2);
  return [(n + altKm) * Math.cos(lat) * Math.cos(lon), (n + altKm) * Math.cos(lat) * Math.sin(lon), (n * (1 - E2) + altKm) * Math.sin(lat)];
}

export interface Look {
  az: number; // degrees, from north through east
  el: number; // degrees
  range: number; // km
}

/** Azimuth, elevation and range of an earth-fixed point seen from an observer (topocentric SEZ). */
export function lookAngles(latDeg: number, lonDeg: number, altKm: number, target: Vec3): Look {
  const o = geodeticToEcef(latDeg, lonDeg, altKm);
  const d = [target[0] - o[0], target[1] - o[1], target[2] - o[2]];
  const lat = latDeg * DEG, lon = lonDeg * DEG;
  const sl = Math.sin(lat), cl = Math.cos(lat), so = Math.sin(lon), co = Math.cos(lon);
  const s = sl * co * d[0] + sl * so * d[1] - cl * d[2];
  const e = -so * d[0] + co * d[1];
  const z = cl * co * d[0] + cl * so * d[1] + sl * d[2];
  const range = Math.hypot(s, e, z);
  let az = Math.atan2(e, -s) / DEG;
  if (az < 0) az += 360;
  return { az, el: Math.asin(z / range) / DEG, range };
}

/** Unit vector to the sun in the earth-fixed frame (low-precision solar coordinates, ~0.01 deg). */
export function sunDirectionEcef(date: Date): Vec3 {
  const jd = julianDate(date);
  const n = jd - 2451545.0;
  const L = (280.46 + 0.9856474 * n) * DEG;
  const g = (357.528 + 0.9856003 * n) * DEG;
  const lambda = L + (1.915 * Math.sin(g) + 0.02 * Math.sin(2 * g)) * DEG;
  const eps = (23.439 - 4e-7 * n) * DEG;
  const x = Math.cos(lambda), y = Math.cos(eps) * Math.sin(lambda), z = Math.sin(eps) * Math.sin(lambda);
  const th = gmst(jd);
  return [Math.cos(th) * x + Math.sin(th) * y, -Math.sin(th) * x + Math.cos(th) * y, z];
}

/** Latitude and longitude (degrees) of the point directly below the sun. */
export function subsolarPoint(date: Date): { lat: number; lon: number } {
  const s = sunDirectionEcef(date);
  return { lat: Math.asin(s[2]) / DEG, lon: Math.atan2(s[1], s[0]) / DEG };
}

/** Earth-fixed km to the scene: Y up (the north pole), one unit = the earth's radius. */
export function ecefToScene(p: Vec3): Vec3 {
  return [p[0] / EARTH_RADIUS, p[2] / EARTH_RADIUS, -p[1] / EARTH_RADIUS];
}

export function latLonToScene(latDeg: number, lonDeg: number, altKm = 0): Vec3 {
  const lat = latDeg * DEG, lon = lonDeg * DEG, r = 1 + altKm / EARTH_RADIUS;
  return [r * Math.cos(lat) * Math.cos(lon), r * Math.sin(lat), -r * Math.cos(lat) * Math.sin(lon)];
}

/** A position moved along its velocity (km/s) for dt seconds: the globe animates between API refreshes. */
export function extrapolate(p: Vec3, v: Vec3, dt: number): Vec3 {
  return [p[0] + v[0] * dt, p[1] + v[1] * dt, p[2] + v[2] * dt];
}

/** Sky map: north up, east to the right, zenith in the centre, the horizon at `radius`. */
export function skyXY(azDeg: number, elDeg: number, radius: number): [number, number] {
  const r = ((90 - elDeg) / 90) * radius;
  const a = azDeg * DEG;
  return [r * Math.sin(a), -r * Math.cos(a)];
}

/** Speed in km/s. */
export function speed(v: Vec3): number {
  return Math.hypot(v[0], v[1], v[2]);
}
