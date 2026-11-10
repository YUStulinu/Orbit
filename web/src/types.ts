import type { Vec3 } from "./geo";

export interface Position {
  catnr: number;
  name: string;
  ecef: Vec3; // km
  vel: Vec3; // km/s, earth-fixed
  lat: number;
  lon: number;
  alt: number;
}

export interface Track {
  catnr: number;
  name: string;
  points: [number, number, number, number][]; // minutes, lat, lon, alt km
}

export interface Pass {
  catnr: number;
  name: string;
  rise: string;
  culminate: string;
  set: string;
  rise_jd: number;
  set_jd: number;
  max_el: number;
  rise_az: number;
  set_az: number;
  visible: boolean;
  path: [number, number][]; // azimuth, elevation (degrees)
}

export interface Observer {
  lat: number;
  lon: number;
  alt: number; // metres
}
