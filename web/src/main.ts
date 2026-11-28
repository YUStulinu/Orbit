import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { ecefToScene, extrapolate, latLonToScene, lookAngles, skyXY, speed, sunDirectionEcef, type Vec3 } from "./geo";
import { worthLooking, type Observer, type Pass, type Position, type Track } from "./types";
import "./style.css";

const GROUPS = ["stations", "weather", "starlink"] as const;
type Group = (typeof GROUPS)[number];
const REFRESH_MS = 20000;

const $ = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;

function load<T>(key: string, def: T): T {
  try {
    const v = localStorage.getItem(key);
    return v ? (JSON.parse(v) as T) : def;
  } catch {
    return def;
  }
}
function save(key: string, v: unknown) {
  try {
    localStorage.setItem(key, JSON.stringify(v));
  } catch {
    /* storage unavailable */
  }
}

async function api<T>(path: string): Promise<T> {
  const r = await fetch(path);
  const body = await r.json();
  if (!r.ok) throw new Error(body.error ?? r.statusText);
  return body as T;
}

const state = {
  group: load<Group>("orbit.group", "stations"),
  observer: load<Observer>("orbit.observer", { lat: 44.43, lon: 26.1, alt: 80 }),
  sats: [] as Position[],
  fetchedAt: 0, // ms since epoch of the positions
  selected: null as number | null,
  passes: [] as Pass[],
  pass: null as Pass | null,
  search: "",
};

// ---------- globe ----------
const container = $("globe");
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
container.prepend(renderer.domElement);
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(40, 1, 0.01, 100);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
controls.minDistance = 1.3;
controls.maxDistance = 20;

const earth = new THREE.Mesh(new THREE.SphereGeometry(1, 96, 64), new THREE.MeshPhongMaterial({ color: 0x1a3d66, shininess: 8 }));
scene.add(earth);
scene.add(new THREE.AmbientLight(0xffffff, 0.35));
const sun = new THREE.DirectionalLight(0xffffff, 1.6);
scene.add(sun);

function lineFromLatLon(points: [number, number][], r: number): THREE.BufferGeometry {
  const pos: number[] = [];
  for (let i = 0; i + 1 < points.length; i++) {
    const a = latLonToScene(points[i][1], points[i][0]), b = latLonToScene(points[i + 1][1], points[i + 1][0]);
    pos.push(a[0] * r, a[1] * r, a[2] * r, b[0] * r, b[1] * r, b[2] * r);
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3));
  return g;
}

// Graticule every 30 degrees.
{
  const segs: [number, number][][] = [];
  for (let lat = -60; lat <= 60; lat += 30) segs.push(Array.from({ length: 73 }, (_, i) => [i * 5 - 180, lat] as [number, number]));
  for (let lon = -180; lon < 180; lon += 30) segs.push(Array.from({ length: 37 }, (_, i) => [lon, i * 5 - 90] as [number, number]));
  const mat = new THREE.LineBasicMaterial({ color: 0x3a5a85, transparent: true, opacity: 0.35 });
  for (const s of segs) scene.add(new THREE.LineSegments(lineFromLatLon(s, 1.001), mat));
}
// Coastlines (Natural Earth 1:110m).
fetch("coastline.json")
  .then((r) => (r.ok ? r.json() : []))
  .then((lines: [number, number][][]) => {
    const mat = new THREE.LineBasicMaterial({ color: 0xa9c6e8 });
    for (const l of lines) scene.add(new THREE.LineSegments(lineFromLatLon(l, 1.002), mat));
  })
  .catch(() => {});

const observerMarker = new THREE.Mesh(new THREE.SphereGeometry(0.012, 12, 8), new THREE.MeshBasicMaterial({ color: 0xffcc4d }));
scene.add(observerMarker);

const satGeom = new THREE.BufferGeometry();
const satMat = new THREE.PointsMaterial({ color: 0x7fc4ff, size: 4, sizeAttenuation: false });
const satPoints = new THREE.Points(satGeom, satMat);
scene.add(satPoints);
const selMarker = new THREE.Mesh(new THREE.SphereGeometry(0.016, 16, 12), new THREE.MeshBasicMaterial({ color: 0xffcc4d }));
selMarker.visible = false;
scene.add(selMarker);
let trackLine: THREE.Line | null = null;

function placeObserver() {
  const p = latLonToScene(state.observer.lat, state.observer.lon, 0.002 * 6378);
  observerMarker.position.set(...p);
}

function resize() {
  const w = container.clientWidth, h = container.clientHeight;
  renderer.setSize(w, h);
  camera.aspect = w / h;
  camera.updateProjectionMatrix();
}
addEventListener("resize", resize);

// The camera starts above the observer.
{
  const p = latLonToScene(state.observer.lat, state.observer.lon, 3.2 * 6378);
  camera.position.set(...p);
}

/** Current earth-fixed position of satellite i, moved along its velocity since the last refresh. */
function now(i: number): Vec3 {
  const s = state.sats[i];
  return extrapolate(s.ecef, s.vel, (Date.now() - state.fetchedAt) / 1000);
}

function updateSatPoints() {
  const n = state.sats.length;
  let attr = satGeom.getAttribute("position") as THREE.BufferAttribute | undefined;
  if (!attr || attr.count !== n) {
    attr = new THREE.BufferAttribute(new Float32Array(n * 3), 3);
    satGeom.setAttribute("position", attr);
  }
  for (let i = 0; i < n; i++) attr.setXYZ(i, ...ecefToScene(now(i)));
  attr.needsUpdate = true;
  satGeom.computeBoundingSphere();
  const k = state.sats.findIndex((s) => s.catnr === state.selected);
  selMarker.visible = k >= 0;
  if (k >= 0) selMarker.position.set(...ecefToScene(now(k)));
}

// Click a satellite to select it.
const ray = new THREE.Raycaster();
ray.params.Points = { threshold: 0.02 };
let down: [number, number] = [0, 0];
renderer.domElement.addEventListener("pointerdown", (e) => (down = [e.clientX, e.clientY]));
renderer.domElement.addEventListener("pointerup", (e) => {
  if (Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) return; // a drag, not a click
  const r = renderer.domElement.getBoundingClientRect();
  ray.setFromCamera(new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1), camera);
  const hit = ray.intersectObject(satPoints)[0];
  if (hit?.index !== undefined) select(state.sats[hit.index].catnr);
});

let lastSky = 0;
function frame() {
  requestAnimationFrame(frame);
  const s = sunDirectionEcef(new Date());
  sun.position.set(...ecefToScene([s[0] * 6378 * 50, s[1] * 6378 * 50, s[2] * 6378 * 50]));
  if (state.sats.length) updateSatPoints();
  controls.update();
  renderer.render(scene, camera);
  $("clock").textContent = new Date().toISOString().slice(0, 19).replace("T", " ") + " UTC";
  if (Date.now() - lastSky > 1000) {
    lastSky = Date.now();
    drawSky();
    renderInfo();
  }
}

// ---------- data ----------
async function refreshPositions() {
  try {
    const t = new Date();
    const sats = await api<Position[]>(`/api/positions?group=${state.group}&time=${t.toISOString().slice(0, 19)}Z`);
    state.sats = sats;
    state.fetchedAt = t.getTime();
    satMat.size = state.group === "starlink" ? 2.5 : 5;
    $("status").textContent = `${sats.length} satellites (${state.group}), positions refreshed every ${REFRESH_MS / 1000} s and moved along their velocity in between`;
    renderList();
  } catch (e) {
    $("status").textContent = `API unavailable: ${(e as Error).message}`;
  }
}

async function loadTrack() {
  if (trackLine) {
    scene.remove(trackLine);
    trackLine.geometry.dispose();
    trackLine = null;
  }
  const s = state.sats.find((x) => x.catnr === state.selected);
  if (!s) return;
  // One revolution ahead (a full day for high orbits), earth-fixed: the path drifts west as the earth turns.
  const minutes = s.alt > 5000 ? 1440 : 100;
  const t = new Date().toISOString().slice(0, 19) + "Z";
  try {
    const tr = await api<Track[]>(`/api/track?group=${state.group}&catnr=${s.catnr}&minutes=${minutes}&time=${t}`);
    if (!tr.length || tr[0].catnr !== state.selected) return;
    const pts = tr[0].points.map(([, lat, lon, alt]) => new THREE.Vector3(...latLonToScene(lat, lon, alt)));
    trackLine = new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), new THREE.LineBasicMaterial({ color: 0xffcc4d, transparent: true, opacity: 0.8 }));
    scene.add(trackLine);
  } catch {
    /* the track is optional */
  }
}

async function loadPasses() {
  const o = state.observer;
  const box = $("passes");
  if (state.group === "starlink" && state.selected === null) {
    state.passes = [];
    box.innerHTML = `<p class="note">Select a Starlink satellite to see its passes (the group has thousands).</p>`;
    drawSky();
    return;
  }
  box.innerHTML = `<p class="note">Computing...</p>`;
  const cat = state.group === "starlink" ? `&catnr=${state.selected}` : "";
  try {
    const t = new Date().toISOString().slice(0, 19) + "Z";
    const ps = await api<Pass[]>(`/api/passes?group=${state.group}&lat=${o.lat}&lon=${o.lon}&alt=${o.alt}&hours=24&min_el=10&time=${t}${cat}`);
    ps.sort((a, b) => a.rise_jd - b.rise_jd);
    state.passes = ps;
    state.pass = null;
    renderPasses();
  } catch (e) {
    box.innerHTML = `<p class="note">${(e as Error).message}</p>`;
  }
}

// ---------- side panel ----------
function renderGroups(counts: Record<string, number> = {}) {
  const box = $("groups");
  box.innerHTML = "";
  for (const g of GROUPS) {
    const b = document.createElement("button");
    b.textContent = counts[g] ? `${g} (${counts[g]})` : g;
    b.className = g === state.group ? "on" : "";
    b.onclick = () => setGroup(g);
    box.append(b);
  }
}

async function setGroup(g: Group) {
  state.group = g;
  state.selected = null;
  state.sats = [];
  save("orbit.group", g);
  renderGroups(lastCounts);
  await refreshPositions();
  loadTrack();
  loadPasses();
}

function renderList() {
  const q = state.search.trim().toLowerCase();
  const items = state.sats.filter((s) => !q || s.name.toLowerCase().includes(q) || String(s.catnr) === q).slice(0, 200);
  const ul = $("list");
  ul.innerHTML = "";
  for (const s of items) {
    const li = document.createElement("li");
    li.className = s.catnr === state.selected ? "on" : "";
    li.innerHTML = `<span></span><span>${s.catnr}</span>`;
    (li.firstChild as HTMLElement).textContent = s.name || String(s.catnr);
    li.onclick = () => select(s.catnr);
    ul.append(li);
  }
}

function select(catnr: number) {
  state.selected = state.selected === catnr ? null : catnr;
  renderList();
  renderInfo();
  loadTrack();
  if (state.group === "starlink") loadPasses();
  else renderPasses();
}

function renderInfo() {
  const box = $("info");
  const k = state.sats.findIndex((s) => s.catnr === state.selected);
  if (k < 0) {
    box.hidden = true;
    return;
  }
  const s = state.sats[k];
  const p = now(k);
  const o = state.observer;
  const look = lookAngles(o.lat, o.lon, o.alt / 1000, p);
  const g = state.passes.find((x) => x.catnr === s.catnr && x.set_jd > Date.now() / 86400000 + 2440587.5);
  box.hidden = false;
  box.innerHTML = `<h3></h3><dl>
    <dt>Catalog</dt><dd>${s.catnr}</dd>
    <dt>Altitude</dt><dd>${s.alt.toFixed(0)} km</dd>
    <dt>Below</dt><dd>${s.lat.toFixed(2)}&deg;, ${s.lon.toFixed(2)}&deg;</dd>
    <dt>Speed</dt><dd>${speed(s.vel).toFixed(2)} km/s (earth-fixed)</dd>
    <dt>From you</dt><dd>az ${look.az.toFixed(1)}&deg;, el ${look.el.toFixed(1)}&deg;, ${look.range.toFixed(0)} km</dd>
    <dt>Next pass</dt><dd>${g ? `${localTime(g.rise)}, max ${g.max_el.toFixed(0)}&deg;${worthLooking(g) ? " (visible)" : ""}` : "none in 24 h"}</dd>
  </dl>`;
  (box.querySelector("h3") as HTMLElement).textContent = s.name;
}

function localTime(iso: string): string {
  return new Date(iso).toLocaleString(undefined, { weekday: "short", hour: "2-digit", minute: "2-digit", second: "2-digit" });
}

function renderPasses() {
  const box = $("passes");
  const ps = state.selected !== null && state.group !== "starlink" ? state.passes.filter((p) => p.catnr === state.selected) : state.passes;
  if (!ps.length) {
    box.innerHTML = `<p class="note">No passes above 10&deg; in the next 24 hours.</p>`;
    drawSky();
    return;
  }
  const t = document.createElement("table");
  t.innerHTML = `<thead><tr><th>Satellite</th><th>Rise</th><th>Max</th><th>Min</th><th></th></tr></thead>`;
  const tb = document.createElement("tbody");
  for (const p of ps.slice(0, 60)) {
    const tr = document.createElement("tr");
    tr.className = "pass" + (p === state.pass ? " on" : "");
    const dur = (p.set_jd - p.rise_jd) * 1440;
    tr.innerHTML = `<td></td><td>${localTime(p.rise)}</td><td>${p.max_el.toFixed(0)}&deg;</td><td>${dur.toFixed(1)}</td><td class="vis" title="sunlit against a dark sky, at least 10&deg; up">${worthLooking(p) ? "visible" : ""}</td>`;
    (tr.firstChild as HTMLElement).textContent = p.name;
    tr.onclick = () => {
      state.pass = state.pass === p ? null : p;
      renderPasses();
    };
    tb.append(tr);
  }
  t.append(tb);
  box.innerHTML = "";
  box.append(t);
  if (ps.length > 60) box.insertAdjacentHTML("beforeend", `<p class="note">and ${ps.length - 60} more</p>`);
  drawSky();
}

// ---------- sky map ----------
function drawSky() {
  const c = $<HTMLCanvasElement>("sky");
  const dpr = Math.min(devicePixelRatio, 2);
  const size = c.clientWidth || 320;
  if (c.width !== size * dpr) {
    c.width = c.height = size * dpr;
  }
  const g = c.getContext("2d")!;
  g.setTransform(dpr, 0, 0, dpr, size / 2 * dpr, size / 2 * dpr);
  g.clearRect(-size / 2, -size / 2, size, size);
  const R = size / 2 - 18;
  g.fillStyle = "#070b16";
  g.beginPath();
  g.arc(0, 0, R, 0, 2 * Math.PI);
  g.fill();
  g.strokeStyle = "#24314d";
  g.lineWidth = 1;
  for (const el of [0, 30, 60]) {
    g.beginPath();
    g.arc(0, 0, ((90 - el) / 90) * R, 0, 2 * Math.PI);
    g.stroke();
  }
  g.beginPath();
  g.moveTo(-R, 0); g.lineTo(R, 0); g.moveTo(0, -R); g.lineTo(0, R);
  g.stroke();
  g.fillStyle = "#8a95ab";
  g.font = "11px system-ui";
  g.textAlign = "center";
  g.textBaseline = "middle";
  for (const [label, az] of [["N", 0], ["E", 90], ["S", 180], ["W", 270]] as const) {
    const [x, y] = skyXY(az, 0, R + 10);
    g.fillText(label, x, y);
  }
  // The chosen pass (or the selected satellite's next one).
  const pass = state.pass ?? state.passes.find((p) => p.catnr === state.selected);
  if (pass) {
    g.strokeStyle = worthLooking(pass) ? "#ffcc4d" : "#c08a3e";
    g.lineWidth = 2;
    g.beginPath();
    pass.path.forEach(([az, el], i) => {
      const [x, y] = skyXY(az, el, R);
      if (i) g.lineTo(x, y); else g.moveTo(x, y);
    });
    g.stroke();
    const [sx, sy] = skyXY(pass.path[0][0], pass.path[0][1], R);
    g.fillStyle = g.strokeStyle;
    g.beginPath();
    g.arc(sx, sy, 3.5, 0, 2 * Math.PI);
    g.fill();
  }
  // Satellites above the horizon now.
  const o = state.observer;
  let up = 0;
  for (let i = 0; i < state.sats.length; i++) {
    const l = lookAngles(o.lat, o.lon, o.alt / 1000, now(i));
    if (l.el < 0) continue;
    up++;
    const [x, y] = skyXY(l.az, l.el, R);
    const sel = state.sats[i].catnr === state.selected;
    g.fillStyle = sel ? "#ffcc4d" : "#7fc4ff";
    g.beginPath();
    g.arc(x, y, sel ? 4.5 : state.group === "starlink" ? 1.6 : 3, 0, 2 * Math.PI);
    g.fill();
    if (sel || (state.group !== "starlink" && up <= 12)) {
      g.fillStyle = "#e6ebf5";
      g.textAlign = "left";
      g.fillText(state.sats[i].name.slice(0, 18), x + 6, y);
    }
  }
  $("skynote").textContent = `(${up} above the horizon)`;
}

// ---------- location ----------
function setObserver(o: Observer) {
  state.observer = o;
  save("orbit.observer", o);
  $<HTMLInputElement>("lat").value = o.lat.toFixed(2);
  $<HTMLInputElement>("lon").value = o.lon.toFixed(2);
  placeObserver();
  loadPasses();
}
for (const id of ["lat", "lon"]) {
  $<HTMLInputElement>(id).addEventListener("change", () => {
    const lat = Number($<HTMLInputElement>("lat").value), lon = Number($<HTMLInputElement>("lon").value);
    if (Math.abs(lat) <= 90 && Math.abs(lon) <= 180) setObserver({ ...state.observer, lat, lon });
  });
}
$("here").onclick = () =>
  navigator.geolocation?.getCurrentPosition(
    (p) => setObserver({ lat: p.coords.latitude, lon: p.coords.longitude, alt: p.coords.altitude ?? 0 }),
    () => ($("status").textContent = "The browser did not share a location; type it instead."),
  );
$<HTMLInputElement>("search").addEventListener("input", (e) => {
  state.search = (e.target as HTMLInputElement).value;
  renderList();
});

// ---------- start ----------
let lastCounts: Record<string, number> = {};
resize();
setObserver(state.observer);
renderGroups();
api<Record<string, number>>("/api/groups").then((c) => renderGroups((lastCounts = c))).catch(() => {});
refreshPositions();
setInterval(refreshPositions, REFRESH_MS);
frame();
