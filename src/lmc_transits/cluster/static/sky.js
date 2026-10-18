// 3D sky and galaxy views for the dashboard (three.js).
//
//   Globe       the celestial sphere seen from outside (like a desk globe: east/west mirrored)
//   Planetarium the same sphere from the inside, as the sky looks from Earth
//   Galaxy      Galactocentric 3D: a schematic Milky Way, the Sun, our stars at their real
//               positions (all within 2 kpc), nearby dwarf galaxies, and Galactic orbits
//
// Data comes from /api/sky/<job> (one row per halo target) and /api/sky/<job>/live.
// Gaia source ids are strings throughout: they exceed 2**53.
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

const R = 100;                         // celestial sphere radius (scene units)
const R0 = 8.122, ZSUN = 0.0208;       // kpc, astropy Galactocentric defaults
const DEG = Math.PI / 180;

// ICRS -> Galactic rotation (Hipparcos convention; same matrix astropy uses).
const ICRS2GAL = [
  [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
  [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
  [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669],
];

// Context markers: Track B targets and other landmarks. (l, b in deg; d in kpc.)
export const LANDMARKS = [
  { name: "LMC", l: 280.47, b: -32.89, d: 49.6, kind: "galaxy" },
  { name: "SMC", l: 302.80, b: -44.30, d: 62.0, kind: "galaxy" },
  { name: "Sagittarius dSph", l: 5.57, b: -14.17, d: 26.5, kind: "galaxy" },
  { name: "ω Cen", l: 309.10, b: 14.97, d: 5.43, kind: "cluster" },
  { name: "Tucana III", l: 315.38, b: -56.18, d: 25.0, kind: "galaxy" },
  { name: "Reticulum II", l: 266.30, b: -49.73, d: 32.0, kind: "galaxy" },
  { name: "Galactic centre", l: 0, b: 0, d: R0, kind: "gc" },
];
// Ecliptic poles: the TESS continuous viewing zones (equatorial ra/dec).
const CVZ = [{ name: "TESS north CVZ", ra: 270, dec: 66.56 }, { name: "TESS south CVZ", ra: 90, dec: -66.56 }];

// ---------------------------------------------------------------- colours
const C = {
  none: [0.22, 0.25, 0.32], pending: [0.32, 0.40, 0.58], done: [0.42, 0.47, 0.58],
  leased: [0.30, 0.95, 1.00], failed: [0.85, 0.25, 0.25],
  candidate: [0.25, 1.00, 0.55], likely_eb: [1.00, 0.70, 0.15], insufficient_events: [0.62, 0.45, 0.95],
  accreted: [1.00, 0.58, 0.30], unclassified: [0.62, 0.68, 0.80], in_situ: [0.40, 0.65, 1.00], disc: [0.5, 0.5, 0.5],
  thin_disc: [0.55, 0.85, 0.55], thick_disc: [0.85, 0.80, 0.40],
  calib_planet: [0.35, 0.90, 0.60], calib_fp: [0.95, 0.40, 0.40], calib_fa: [0.70, 0.70, 0.70],
  new: [0.25, 1.00, 0.55], known_planet: [1.00, 0.95, 0.55], toi: [0.95, 0.85, 0.35], known_fp: [0.85, 0.35, 0.35],
  known_eb: [1.00, 0.55, 0.15], contaminated: [1.00, 0.35, 0.55], known_host: [0.35, 0.85, 1.00],
  known_variable: [0.75, 0.55, 1.00], systematic: [0.45, 0.55, 0.50], known_pc: [0.30, 0.85, 0.85], known_binary: [0.85, 0.45, 0.65], unchecked: [0.75, 0.80, 0.85],
};
export const COLORS = C;
const css = (c) => `rgb(${c.map((x) => Math.round(x * 255)).join(",")})`;
export const cssColor = (k) => css(C[k] || C.none);

// ---------------------------------------------------------------- data
const cache = new Map();
export async function loadSky(job) {
  if (!cache.has(job)) {
    cache.set(job, fetch(`/api/sky/${encodeURIComponent(job)}`).then((r) => {
      if (!r.ok) throw new Error(`${r.status}`);
      return r.json();
    }).then(prepare).catch((e) => { cache.delete(job); throw e; }));
  }
  return cache.get(job);
}
export function forgetSky(job) { cache.delete(job); }

function prepare(d) {
  if (!d.supported) return d;
  d.index = new Map(d.sid.map((s, i) => [s, i]));
  const V = d.vocab;
  d.statusName = (i) => V.status[d.status[i]];
  d.dispName = (i) => V.disposition[d.disp[i]];
  d.knownName = (i) => V.known[d.known[i]];
  d.popName = (i) => V.population[d.pop[i]];
  return d;
}

// ---------------------------------------------------------------- geometry helpers
// Scene axes: y is "up" (north pole / Galactic north); lon increases counter-clockwise
// seen from above. astro(x,y,z) <-> three(x, z, -y).
const toScene = (lon, lat, r = R) => {
  const cl = Math.cos(lat * DEG);
  return new THREE.Vector3(r * cl * Math.cos(lon * DEG), r * Math.sin(lat * DEG), -r * cl * Math.sin(lon * DEG));
};
const galToScene = (x, y, z) => new THREE.Vector3(x, z, -y);
function radecToLb(ra, dec) {
  const v = [Math.cos(dec * DEG) * Math.cos(ra * DEG), Math.cos(dec * DEG) * Math.sin(ra * DEG), Math.sin(dec * DEG)];
  const g = ICRS2GAL.map((row) => row[0] * v[0] + row[1] * v[1] + row[2] * v[2]);
  return [((Math.atan2(g[1], g[0]) / DEG) + 360) % 360, Math.asin(Math.max(-1, Math.min(1, g[2]))) / DEG];
}
function lbToRadec(l, b) {
  const v = [Math.cos(b * DEG) * Math.cos(l * DEG), Math.cos(b * DEG) * Math.sin(l * DEG), Math.sin(b * DEG)];
  const e = [0, 1, 2].map((j) => ICRS2GAL[0][j] * v[0] + ICRS2GAL[1][j] * v[1] + ICRS2GAL[2][j] * v[2]);
  return [((Math.atan2(e[1], e[0]) / DEG) + 360) % 360, Math.asin(Math.max(-1, Math.min(1, e[2]))) / DEG];
}
function lbdToGal(l, b, d) {
  return [d * Math.cos(b * DEG) * Math.cos(l * DEG) - R0, d * Math.cos(b * DEG) * Math.sin(l * DEG), d * Math.sin(b * DEG) + ZSUN];
}

// ---------------------------------------------------------------- shaders
const POINT_VS = `
attribute float size; attribute vec3 color; attribute float pulse; attribute float alpha;
uniform float uTime; uniform float uScale; uniform float uMin;
varying vec3 vColor; varying float vAlpha;
void main() {
  vColor = color; vAlpha = alpha;
  vec4 mv = modelViewMatrix * vec4(position, 1.0);
  float s = size * (1.0 + pulse * 0.9 * (0.5 + 0.5 * sin(uTime * 5.0 + position.x * 1.7 + position.z)));
  gl_PointSize = clamp(s * uScale / -mv.z, uMin, 80.0);
  gl_Position = projectionMatrix * mv;
}`;
const POINT_FS = `
varying vec3 vColor; varying float vAlpha;
void main() {
  vec2 c = gl_PointCoord - 0.5; float d = length(c);
  if (d > 0.5) discard;
  float core = smoothstep(0.5, 0.0, d);
  gl_FragColor = vec4(vColor * (0.55 + 0.9 * pow(core, 3.0)), pow(core, 1.5) * vAlpha);
}`;
// Milky Way glow on the celestial sphere: brightness from Galactic latitude/longitude.
const GLOW_VS = `
varying vec3 vDir;
void main() { vDir = normalize(position); gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`;
const GLOW_FS = `
uniform mat3 uToGal; uniform float uOpacity;
varying vec3 vDir;
float hash(vec3 p) { return fract(sin(dot(p, vec3(12.9898, 78.233, 37.719))) * 43758.5453); }
float noise(vec3 p) {
  vec3 i = floor(p), f = fract(p); f = f * f * (3.0 - 2.0 * f);
  return mix(mix(mix(hash(i), hash(i + vec3(1,0,0)), f.x), mix(hash(i + vec3(0,1,0)), hash(i + vec3(1,1,0)), f.x), f.y),
             mix(mix(hash(i + vec3(0,0,1)), hash(i + vec3(1,0,1)), f.x), mix(hash(i + vec3(0,1,1)), hash(i + vec3(1,1,1)), f.x), f.y), f.z);
}
void main() {
  vec3 a = vec3(vDir.x, -vDir.z, vDir.y);          // scene -> astro axes
  vec3 g = uToGal * a;
  float b = asin(clamp(g.z, -1.0, 1.0)), l = atan(g.y, g.x);
  float n = 0.55 + 0.45 * noise(g * 9.0) * noise(g * 23.0 + 3.0);
  float band = exp(-pow(b / 0.13, 2.0)) * (0.45 + 0.55 * exp(-pow(l / 0.9, 2.0)));
  float bulge = exp(-(l * l + b * b) / 0.06);
  float dust = 1.0 - 0.55 * exp(-pow(b / 0.025, 2.0)) * smoothstep(1.4, 0.0, abs(l));
  float I = (band * n * dust + 0.8 * bulge) * uOpacity;
  vec3 col = mix(vec3(0.55, 0.65, 1.0), vec3(1.0, 0.85, 0.65), clamp(bulge * 2.0 + 0.2, 0.0, 1.0));
  gl_FragColor = vec4(col * I, I);
}`;
// Schematic Milky Way disc (face-on in the Galactocentric x-y plane, kpc).
const DISC_VS = `
varying vec2 vP;
void main() { vP = position.xy; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`;
const DISC_FS = `
varying vec2 vP;
uniform float uOpacity;
float hash(vec2 p) { return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
float noise(vec2 p) { vec2 i = floor(p), f = fract(p); f = f * f * (3.0 - 2.0 * f);
  return mix(mix(hash(i), hash(i + vec2(1,0)), f.x), mix(hash(i + vec2(0,1)), hash(i + vec2(1,1)), f.x), f.y); }
void main() {
  vec2 p = vP; float r = length(p); float th = atan(p.y, p.x);
  float pitch = 19.0 * 3.14159 / 180.0;   // looser than the real ~12 deg so the arms read as spirals
  float phase = th + log(max(r, 0.4)) / tan(pitch);
  float arms = pow(0.5 + 0.5 * cos(2.0 * phase), 5.0) * 0.8 + pow(0.5 + 0.5 * cos(2.0 * phase + 3.14159 * 0.5), 9.0) * 0.4;
  float disc = exp(-r / 4.2) * smoothstep(19.0, 12.0, r);
  vec2 bd = vec2(-cos(0.47), sin(0.47));                 // bar, ~27 deg from the Sun-centre line
  float along = dot(p, bd), across = dot(p, vec2(-bd.y, bd.x));
  float bar = exp(-pow(along / 3.6, 2.0) - pow(across / 1.1, 2.0));
  float bulge = exp(-r * r / 1.4);
  float n = 0.6 + 0.4 * noise(p * 1.7) * noise(p * 5.3 + 2.0);
  float I = (disc * (0.35 + 1.6 * arms * smoothstep(1.5, 4.0, r)) * n * 4.0 + bar * 0.9 + bulge * 1.6) * uOpacity;
  vec3 col = mix(vec3(0.55, 0.68, 1.0), vec3(1.0, 0.82, 0.55), clamp(bulge + bar * 0.7, 0.0, 1.0));
  gl_FragColor = vec4(col * I, clamp(I, 0.0, 1.0));
}`;

function pointMaterial(scale, min = 1.5) {
  return new THREE.ShaderMaterial({
    vertexShader: POINT_VS, fragmentShader: POINT_FS, transparent: true, depthWrite: false,
    blending: THREE.AdditiveBlending,
    uniforms: { uTime: { value: 0 }, uScale: { value: scale }, uMin: { value: min } },
  });
}

function circleLine(fn, n, color, opacity) {
  const pts = [];
  for (let i = 0; i <= n; i++) pts.push(fn(i / n));
  const g = new THREE.BufferGeometry().setFromPoints(pts);
  return new THREE.Line(g, new THREE.LineBasicMaterial({ color, transparent: true, opacity, depthWrite: false }));
}

// ---------------------------------------------------------------- the view
export class SkyView {
  /**
   * el: container element. opts: { mode: "globe"|"inside"|"galaxy", frame: "equatorial"|"galactic",
   *   colorBy: "status"|"population"|"known", compact, onSelect(sid), onHover(sid|null) }
   */
  constructor(el, opts = {}) {
    this.el = el;
    this.opts = { mode: "globe", frame: "galactic", colorBy: "status", labels: true, grid: true, milkyway: true,
      onlyResults: false, ...opts };
    this.data = null;
    this.live = new Map();       // sid -> { worker, started }
    this.flashes = [];
    this.replayT = null;
    this.focusSid = null;

    el.classList.add("sky-host");
    this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    this.renderer.setClearColor(0x04060c, 1);
    el.appendChild(this.renderer.domElement);
    this.labelLayer = document.createElement("div");
    this.labelLayer.className = "sky-labels";
    el.appendChild(this.labelLayer);
    this.tip = document.createElement("div");
    this.tip.className = "sky-tip hidden";
    el.appendChild(this.tip);

    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(45, 1, 0.01, 5000);
    this.controls = new OrbitControls(this.camera, this.renderer.domElement);
    this.controls.enableDamping = true;
    this.controls.dampingFactor = 0.08;
    this.controls.autoRotateSpeed = 0.25;
    this.controls.addEventListener("start", () => { this.controls.autoRotate = false; this.flight = null; });
    this.raycaster = new THREE.Raycaster();
    this.mouse = new THREE.Vector2();
    this.clock = new THREE.Clock();
    this.labels = [];

    this.background = this._starfield();
    this.scene.add(this.background);
    this.root = new THREE.Group();
    this.scene.add(this.root);

    this._onResize = () => this.resize();
    this.ro = new ResizeObserver(this._onResize);
    this.ro.observe(el);
    this._bindPointer();
    this.resize();
    this.build();
    this._loop = this._loop.bind(this);
    this.raf = requestAnimationFrame(this._loop);
  }

  dispose() {
    cancelAnimationFrame(this.raf);
    this.ro.disconnect();
    this.controls.dispose();
    this.renderer.dispose();
    this.el.innerHTML = "";
  }

  resize() {
    const w = this.el.clientWidth || 300, h = this.el.clientHeight || 300;
    this.renderer.setSize(w, h, false);
    this.renderer.domElement.style.width = w + "px";
    this.renderer.domElement.style.height = h + "px";
    this.camera.aspect = w / h;
    this.camera.updateProjectionMatrix();
  }

  set(k, v) { this.opts[k] = v; if (["mode", "frame", "grid", "milkyway", "labels"].includes(k)) this.build(); else this.recolor(); }

  setData(d) { this.data = d; this.build(); }

  // -------------------------------------------------------------- scene building
  build() {
    this.root.clear();
    this.labelLayer.innerHTML = "";
    this.labels = [];
    this.points = null;
    this.beams = null;
    this.orbitObj = null;
    this.marker = null;
    const m = this.opts.mode;
    const pr = this.renderer.getPixelRatio();
    if (m === "galaxy") this._buildGalaxy(pr); else this._buildSphere(pr, m === "inside");
    if (this.data?.supported) this._buildStars(pr);
    if (this.focusSid) this._placeMarker(this.focusSid);
    if (this._orbitData) this.showOrbit(this._orbitData, this.focusSid, false);
  }

  _starfield() {
    const n = 4000, pos = new Float32Array(n * 3), col = new Float32Array(n * 3), size = new Float32Array(n),
      pulse = new Float32Array(n), alpha = new Float32Array(n);
    for (let i = 0; i < n; i++) {
      const u = Math.random() * 2 - 1, t = Math.random() * Math.PI * 2, r = 1800;
      const s = Math.sqrt(1 - u * u);
      pos.set([r * s * Math.cos(t), r * u, r * s * Math.sin(t)], i * 3);
      const w = 0.6 + Math.random() * 0.4;
      col.set([w * 0.8, w * 0.85, w], i * 3);
      size[i] = 1 + Math.random() * 2.2; alpha[i] = 0.25 + Math.random() * 0.45;
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    g.setAttribute("color", new THREE.BufferAttribute(col, 3));
    g.setAttribute("size", new THREE.BufferAttribute(size, 1));
    g.setAttribute("pulse", new THREE.BufferAttribute(pulse, 1));
    g.setAttribute("alpha", new THREE.BufferAttribute(alpha, 1));
    const p = new THREE.Points(g, pointMaterial(1800 * this.renderer.getPixelRatio(), 1));
    p.renderOrder = -2;
    return p;
  }

  // lon/lat of star i in the chosen frame
  _lonlat(i) {
    const d = this.data;
    return this.opts.frame === "galactic" ? [d.l[i], d.b[i]] : [d.ra[i], d.dec[i]];
  }
  // a sky direction given in (ra, dec) -> current frame
  _frameFromRadec(ra, dec) { return this.opts.frame === "galactic" ? radecToLb(ra, dec) : [ra, dec]; }
  _frameFromLb(l, b) { return this.opts.frame === "galactic" ? [l, b] : lbToRadec(l, b); }

  _buildSphere(pr, inside) {
    this.background.material.uniforms.uScale.value = 1800 * pr;
    // Occluding globe (outside view only), so the far hemisphere is hidden like on a real globe.
    if (!inside) {
      const occ = new THREE.Mesh(new THREE.SphereGeometry(R * 0.985, 64, 48),
        new THREE.MeshBasicMaterial({ color: 0x070b16, transparent: true, opacity: 0.92 }));
      occ.renderOrder = -1;
      this.root.add(occ);
    }
    if (this.opts.milkyway) {
      // Matrix taking scene-axis directions in the current frame to Galactic.
      const M = this.opts.frame === "galactic" ? new THREE.Matrix3().identity()
        : new THREE.Matrix3().set(...ICRS2GAL.flat());
      const glow = new THREE.Mesh(new THREE.SphereGeometry(R * (inside ? 1.02 : 0.995), 128, 96),
        new THREE.ShaderMaterial({ vertexShader: GLOW_VS, fragmentShader: GLOW_FS, transparent: true, depthWrite: false,
          blending: THREE.AdditiveBlending, side: inside ? THREE.BackSide : THREE.FrontSide,
          uniforms: { uToGal: { value: M }, uOpacity: { value: inside ? 0.55 : 0.32 } } }));
      this.root.add(glow);
    }
    if (this.opts.grid) {
      const gcol = 0x3a4a6a, r = R * 1.001;
      for (let lat = -60; lat <= 60; lat += 30) {
        this.root.add(circleLine((t) => toScene(t * 360, lat, r), 180, gcol, lat === 0 ? 0.55 : 0.22));
      }
      for (let lon = 0; lon < 360; lon += 30) {
        this.root.add(circleLine((t) => toScene(lon, -90 + t * 180, r), 90, gcol, lon === 0 ? 0.45 : 0.18));
      }
      // The other frame's equator: the Galactic plane in equatorial view, and vice versa.
      if (this.opts.frame === "equatorial") {
        this.root.add(circleLine((t) => { const [ra, dec] = lbToRadec(t * 360, 0); return toScene(ra, dec, r); }, 360, 0x8a7bd6, 0.6));
      } else {
        this.root.add(circleLine((t) => { const [l, b] = radecToLb(t * 360, 0); return toScene(l, b, r); }, 360, 0x4f8a9a, 0.5));
      }
    }
    if (this.opts.labels) {
      for (const lm of LANDMARKS) {
        const [lon, lat] = this._frameFromLb(lm.l, lm.b);
        this._label(toScene(lon, lat, R * 1.003), lm.name, `lm ${lm.kind}`);
      }
      for (const c of CVZ) {
        const [lon, lat] = this._frameFromRadec(c.ra, c.dec);
        this._label(toScene(lon, lat, R * 1.003), c.name, "lm cvz");
      }
      const f = this.opts.frame === "galactic";
      this._label(toScene(0, 90, R * 1.02), f ? "NGP" : "NCP", "axis");
      this._label(toScene(0, -90, R * 1.02), f ? "SGP" : "SCP", "axis");
      for (let lon = 0; lon < 360; lon += 60) this._label(toScene(lon, 0, R * 1.01), f ? `l ${lon}°` : `${lon / 15}h`, "axis");
    }
    if (inside) {
      this.controls.enableZoom = false;   // zoom = field of view (wheel handler)
      this.controls.rotateSpeed = -0.35;
      this.controls.target.set(0, 0, 0);
      if (this.camera.position.length() > 1) this.camera.position.set(0.001, 0, 0.01);
      this.camera.fov = this._fov || 70;
    } else {
      this.controls.enableZoom = true;
      this.controls.rotateSpeed = 0.6;
      this.controls.minDistance = R * 1.15;
      this.controls.maxDistance = R * 6;
      this.controls.target.set(0, 0, 0);
      if (this.camera.position.length() < R * 1.1 || this.camera.position.length() > R * 7) this.camera.position.set(R * 1.6, R * 0.9, R * 2.2);
      this.camera.fov = 45;
      this.controls.autoRotate = !this.opts.compact && !this.focusSid;
    }
    this.camera.near = 0.01; this.camera.far = 5000;
    this.camera.updateProjectionMatrix();
  }

  _buildGalaxy(pr) {
    this.background.material.uniforms.uScale.value = 1800 * pr;
    if (this.opts.milkyway) {
      const disc = new THREE.Mesh(new THREE.PlaneGeometry(44, 44, 1, 1),
        new THREE.ShaderMaterial({ vertexShader: DISC_VS, fragmentShader: DISC_FS, transparent: true, depthWrite: false,
          blending: THREE.AdditiveBlending, side: THREE.DoubleSide, uniforms: { uOpacity: { value: 0.75 } } }));
      disc.rotation.x = -Math.PI / 2;         // plane's xy -> Galactocentric x, y (scene x, -z)
      this.root.add(disc);
      // faint stellar halo
      const halo = new THREE.Mesh(new THREE.SphereGeometry(30, 48, 32), new THREE.MeshBasicMaterial({
        color: 0x223355, transparent: true, opacity: 0.06, depthWrite: false, side: THREE.BackSide }));
      this.root.add(halo);
    }
    if (this.opts.grid) {
      for (const r of [5, 10, 15, 20]) {
        this.root.add(circleLine((t) => galToScene(r * Math.cos(t * 2 * Math.PI), r * Math.sin(t * 2 * Math.PI), 0), 128, 0x2c3a58, 0.35));
      }
      // the target volume: parallax > 0.5 mas, i.e. within 2 kpc of the Sun
      const sunPos = galToScene(-R0, 0, ZSUN);
      const bubble = new THREE.Group();
      for (const ax of [[0, 0], [Math.PI / 2, 0], [0, Math.PI / 2]]) {
        const ring = circleLine((t) => new THREE.Vector3(2 * Math.cos(t * 2 * Math.PI), 0, 2 * Math.sin(t * 2 * Math.PI)), 96, 0x6fa8ff, 0.28);
        ring.rotation.set(ax[0], 0, ax[1]);
        bubble.add(ring);
      }
      bubble.position.copy(sunPos);
      this.root.add(bubble);
      this._label(sunPos.clone().add(new THREE.Vector3(0, 2.05, 0)), "target volume (2 kpc)", "axis");
    }
    const sun = galToScene(-R0, 0, ZSUN);
    this._dot(sun, [1.0, 0.85, 0.3], 18, "Sun");
    this._dot(galToScene(0, 0, 0), [1.0, 0.7, 0.4], 14, this.opts.labels ? "Galactic centre" : null);
    if (this.opts.labels) {
      for (const lm of LANDMARKS) {
        if (lm.kind === "gc") continue;
        const [x, y, z] = lbdToGal(lm.l, lm.b, lm.d);
        this._dot(galToScene(x, y, z), lm.kind === "galaxy" ? [0.7, 0.8, 1.0] : [1, 0.9, 0.7], 12, lm.name);
      }
    }
    this.controls.enableZoom = true;
    this.controls.rotateSpeed = 0.6;
    this.controls.minDistance = 0.3;
    this.controls.maxDistance = 400;
    if (!this._galaxyCam) {
      this.controls.target.copy(sun);
      this.camera.position.copy(sun).add(new THREE.Vector3(3.5, 3.2, 4.5));
      this._galaxyCam = true;
    }
    this.camera.fov = 50;
    this.camera.near = 0.005; this.camera.far = 5000;
    this.camera.updateProjectionMatrix();
    this.controls.autoRotate = false;
  }

  _dot(pos, color, size, label) {
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(new Float32Array(pos.toArray()), 3));
    g.setAttribute("color", new THREE.BufferAttribute(new Float32Array(color), 3));
    g.setAttribute("size", new THREE.BufferAttribute(new Float32Array([size]), 1));
    g.setAttribute("pulse", new THREE.BufferAttribute(new Float32Array([0]), 1));
    g.setAttribute("alpha", new THREE.BufferAttribute(new Float32Array([1]), 1));
    const p = new THREE.Points(g, pointMaterial(this.opts.mode === "galaxy" ? 6 * this.renderer.getPixelRatio() : 160, 5));
    this.root.add(p);
    if (label) this._label(pos, label, "lm");
    return p;
  }

  _label(pos, text, cls) {
    const el = document.createElement("div");
    el.className = `sky-label ${cls || ""}`;
    el.textContent = text;
    this.labelLayer.appendChild(el);
    this.labels.push({ pos: pos.clone(), el });
    return el;
  }

  _starPos(i) {
    const d = this.data;
    if (this.opts.mode === "galaxy") return galToScene(d.x[i] ?? 0, d.y[i] ?? 0, d.z[i] ?? 0);
    const [lon, lat] = this._lonlat(i);
    return toScene(lon, lat, R);
  }

  _buildStars(pr) {
    const d = this.data, n = d.n;
    const pos = new Float32Array(n * 3);
    for (let i = 0; i < n; i++) {
      const p = this._starPos(i);
      pos[i * 3] = p.x; pos[i * 3 + 1] = p.y; pos[i * 3 + 2] = p.z;
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    g.setAttribute("color", new THREE.BufferAttribute(new Float32Array(n * 3), 3));
    g.setAttribute("size", new THREE.BufferAttribute(new Float32Array(n), 1));
    g.setAttribute("pulse", new THREE.BufferAttribute(new Float32Array(n), 1));
    g.setAttribute("alpha", new THREE.BufferAttribute(new Float32Array(n), 1));
    const galaxy = this.opts.mode === "galaxy";
    const inside = this.opts.mode === "inside";
    this.points = new THREE.Points(g, pointMaterial((galaxy ? 4 : inside ? 100 : 230) * pr, galaxy ? 1.2 : 1.5));
    this.root.add(this.points);
    this.raycaster.params.Points.threshold = galaxy ? 0.03 : inside ? 0.5 : 0.9;
    // Radial "scan beams" for stars being searched right now (sphere views only).
    if (!galaxy) {
      this.beams = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({
        color: 0x4de8ff, transparent: true, opacity: 0.8, blending: THREE.AdditiveBlending, depthWrite: false }));
      this.root.add(this.beams);
    }
    this.recolor();
  }

  // state of star i, honouring live updates and replay time
  state(i) {
    const d = this.data;
    let st = d.statusName(i), disp = d.dispName(i);
    const sid = d.sid[i];
    if (this.replayT != null) {
      const s = d.started[i], f = d.finished[i];
      if (st === "none") return { st, disp: "" };
      if (f != null && f <= this.replayT) st = "done";
      else if (s != null && s <= this.replayT) { st = "leased"; disp = ""; }
      else { st = "pending"; disp = ""; }
      return { st, disp: st === "done" ? disp : "" };
    }
    if (this.live.has(sid)) st = "leased";
    return { st, disp };
  }

  recolor() {
    if (!this.points) return;
    const d = this.data, n = d.n, by = this.opts.colorBy;
    const col = this.points.geometry.attributes.color, size = this.points.geometry.attributes.size,
      pulse = this.points.geometry.attributes.pulse, alpha = this.points.geometry.attributes.alpha;
    const galaxy = this.opts.mode === "galaxy";
    const counts = {};
    const beamPts = [];
    for (let i = 0; i < n; i++) {
      const { st, disp } = this.state(i);
      let c, s = 1.0, a = 0.55, p = 0;
      const isRes = disp !== "";
      if (st === "leased") { c = C.leased; s = 4.2; a = 1; p = 1; if (!galaxy) beamPts.push(i); }
      else if (by === "population") {
        c = C[d.popName(i)] || C.unclassified;
        s = isRes ? 2.2 : 1.1; a = st === "none" ? 0.25 : 0.6;
      } else if (by === "known") {
        if (disp === "candidate") { const k = d.knownName(i) || "unchecked"; c = C[k] || C.unchecked; s = 3.4; a = 1; }
        else if (isRes) { c = C[disp]; s = 1.4; a = 0.35; }
        else { c = st === "none" ? C.none : C.done; s = 0.9; a = 0.25; }
      } else {
        if (isRes) { c = C[disp] || C.done; s = disp === "candidate" ? 3.4 : disp === "likely_eb" ? 1.7 : 1.5; a = disp === "candidate" ? 1 : 0.75; }
        else { c = C[st] || C.none; s = st === "done" ? 1.0 : 0.9; a = st === "none" ? 0.3 : st === "pending" ? 0.55 : 0.5; }
      }
      if (this.opts.onlyResults && !isRes && st !== "leased") a = 0;
      if (galaxy) s *= 0.8;
      col.setXYZ(i, c[0], c[1], c[2]); size.setX(i, s * 2.4); pulse.setX(i, p); alpha.setX(i, a);
      const key = st === "leased" ? "running" : isRes ? disp : st;
      counts[key] = (counts[key] || 0) + 1;
    }
    col.needsUpdate = size.needsUpdate = pulse.needsUpdate = alpha.needsUpdate = true;
    this.counts = counts;
    if (this.beams) {
      const arr = new Float32Array(beamPts.length * 6);
      beamPts.forEach((i, k) => {
        const p = this._starPos(i);
        const q = p.clone().multiplyScalar(this.opts.mode === "inside" ? 0.86 : 1.14);
        arr.set([p.x, p.y, p.z, q.x, q.y, q.z], k * 6);
      });
      this.beams.geometry.setAttribute("position", new THREE.BufferAttribute(arr, 3));
      this.beams.geometry.computeBoundingSphere();
    }
  }

  // -------------------------------------------------------------- live updates
  applyLive(live) {
    if (!this.data?.supported) return;
    const next = new Map(live.running.map((r) => [r.sid, r]));
    const V = this.data.vocab;
    for (const f of live.finished || []) {
      const i = this.data.index.get(f.sid);
      if (i === undefined) continue;
      this.data.status[i] = V.status.indexOf(f.status);
      if (f.disposition) this.data.disp[i] = Math.max(0, V.disposition.indexOf(f.disposition));
      if (f.snr != null) this.data.snr[i] = f.snr;
      this.data.finished[i] = f.finished - this.data.t0;
      if (this.replayT == null) this._flash(i, f.disposition || "done");
    }
    this.live = next;
    this.recolor();
  }

  _flash(i, kind) {
    const pos = this._starPos(i);
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(new Float32Array(pos.toArray()), 3));
    g.setAttribute("color", new THREE.BufferAttribute(new Float32Array(C[kind] || C.done), 3));
    g.setAttribute("size", new THREE.BufferAttribute(new Float32Array([4]), 1));
    g.setAttribute("pulse", new THREE.BufferAttribute(new Float32Array([0]), 1));
    g.setAttribute("alpha", new THREE.BufferAttribute(new Float32Array([1]), 1));
    const p = new THREE.Points(g, pointMaterial(this.points.material.uniforms.uScale.value, 2));
    this.root.add(p);
    this.flashes.push({ p, t0: this.clock.elapsedTime, big: kind === "candidate" });
  }

  setReplay(t) { this.replayT = t; this.recolor(); }

  // -------------------------------------------------------------- focus / orbit
  indexOf(sid) { return this.data?.index?.get(String(sid)); }

  focus(sid, { fly = true } = {}) {
    this.focusSid = sid == null ? null : String(sid);
    if (this.marker) { this.root.remove(this.marker.obj); this.marker.el.remove(); this.marker = null; }
    if (this.focusSid == null) return;
    const i = this._placeMarker(this.focusSid);
    if (i === undefined || !fly) return;
    const p = this._starPos(i);
    this.controls.autoRotate = false;
    if (this.opts.mode === "inside") {
      const dir = p.clone().normalize();
      this.flight = { kind: "look", from: this.camera.position.clone(), to: dir.multiplyScalar(-0.01), t: 0 };
      this._fov = 25;
    } else if (this.opts.mode === "galaxy") {
      const off = this.camera.position.clone().sub(this.controls.target).normalize().multiplyScalar(1.2);
      this.flight = { kind: "orbit", fromT: this.controls.target.clone(), toT: p.clone(), from: this.camera.position.clone(), to: p.clone().add(off), t: 0 };
    } else {
      const dist = this.opts.compact ? R * 1.6 : R * 1.45;
      this.flight = { kind: "orbit", fromT: this.controls.target.clone(), toT: new THREE.Vector3(), from: this.camera.position.clone(),
        to: p.clone().normalize().multiplyScalar(dist), t: 0 };
    }
  }

  _placeMarker(sid) {
    const i = this.indexOf(sid);
    if (i === undefined) return undefined;
    const p = this._starPos(i);
    const galaxy = this.opts.mode === "galaxy";
    const r = galaxy ? 0.08 : 2.2;
    const ring = new THREE.Group();
    const mat = new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.95, depthWrite: false });
    const circ = (rad) => { const pts = []; for (let k = 0; k <= 64; k++) { const t = (k / 64) * Math.PI * 2; pts.push(new THREE.Vector3(Math.cos(t) * rad, Math.sin(t) * rad, 0)); } return new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), mat); };
    ring.add(circ(r), circ(r * 1.7));
    for (const a of [0, 1, 2, 3]) {
      const t = (a * Math.PI) / 2, d1 = r * 1.9, d2 = r * 3.0;
      ring.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(Math.cos(t) * d1, Math.sin(t) * d1, 0), new THREE.Vector3(Math.cos(t) * d2, Math.sin(t) * d2, 0)]), mat));
    }
    ring.position.copy(p);
    ring.userData.billboard = true;
    this.root.add(ring);
    const tic = this.data.tic[i];
    const el = this._label(p, tic ? `TIC ${tic}` : `Gaia ${sid}`, "focus");
    this.marker = { obj: ring, el, i };
    return i;
  }

  showOrbit(o, sid, frame = true) {
    this._orbitData = o;
    if (this.orbitObj) { this.root.remove(this.orbitObj); this.orbitObj = null; }
    if (!o || this.opts.mode !== "galaxy") return;
    const n = o.x.length, pos = new Float32Array(n * 3), col = new Float32Array(n * 3);
    for (let k = 0; k < n; k++) {
      const p = galToScene(o.x[k], o.y[k], o.z[k]);
      pos.set([p.x, p.y, p.z], k * 3);
      const f = 1 - k / n;
      col.set([0.25 + 0.75 * f, 0.9 * f + 0.25, 1.0], k * 3);
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    g.setAttribute("color", new THREE.BufferAttribute(col, 3));
    const line = new THREE.Line(g, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.85,
      blending: THREE.AdditiveBlending, depthWrite: false }));
    const group = new THREE.Group();
    group.add(line);
    // a bright "comet" that runs along the orbit
    const cg = new THREE.BufferGeometry();
    cg.setAttribute("position", new THREE.BufferAttribute(new Float32Array(3), 3));
    cg.setAttribute("color", new THREE.BufferAttribute(new Float32Array([0.6, 1, 1]), 3));
    cg.setAttribute("size", new THREE.BufferAttribute(new Float32Array([9]), 1));
    cg.setAttribute("pulse", new THREE.BufferAttribute(new Float32Array([0]), 1));
    cg.setAttribute("alpha", new THREE.BufferAttribute(new Float32Array([1]), 1));
    const comet = new THREE.Points(cg, pointMaterial(6 * this.renderer.getPixelRatio(), 4));
    group.add(comet);
    group.userData = { comet, pos, n };
    this.orbitObj = group;
    this.root.add(group);
    if (frame) {
      let maxr = 0;
      for (let k = 0; k < n; k++) maxr = Math.max(maxr, Math.hypot(o.x[k], o.y[k], o.z[k]));
      const target = new THREE.Vector3(0, 0, 0);
      const dist = Math.max(12, maxr * 2.1);
      const dir = new THREE.Vector3(0.55, 0.62, 0.9).normalize();
      this.flight = { kind: "orbit", fromT: this.controls.target.clone(), toT: target, from: this.camera.position.clone(),
        to: dir.multiplyScalar(dist), t: 0 };
    }
  }

  viewWholeGalaxy() {
    this.flight = { kind: "orbit", fromT: this.controls.target.clone(), toT: new THREE.Vector3(), from: this.camera.position.clone(),
      to: new THREE.Vector3(26, 30, 40), t: 0 };
  }
  viewSolarNeighbourhood() {
    const sun = galToScene(-R0, 0, ZSUN);
    this.flight = { kind: "orbit", fromT: this.controls.target.clone(), toT: sun, from: this.camera.position.clone(),
      to: sun.clone().add(new THREE.Vector3(3.5, 3.2, 4.5)), t: 0 };
  }

  // -------------------------------------------------------------- interaction
  _bindPointer() {
    const dom = this.renderer.domElement;
    let down = null;
    dom.addEventListener("pointerdown", (e) => { down = [e.clientX, e.clientY]; });
    dom.addEventListener("pointerup", (e) => {
      if (!down || Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 5) return;
      const i = this._pick(e);
      if (i !== undefined && this.opts.onSelect) this.opts.onSelect(this.data.sid[i], i);
    });
    let pending = false;
    dom.addEventListener("pointermove", (e) => {
      if (pending || e.buttons) return;
      pending = true;
      requestAnimationFrame(() => { pending = false; this._hover(e); });
    });
    dom.addEventListener("pointerleave", () => this.tip.classList.add("hidden"));
    dom.addEventListener("wheel", (e) => {
      if (this.opts.mode !== "inside") return;
      e.preventDefault();
      this._fov = Math.max(10, Math.min(100, (this._fov || this.camera.fov) * (e.deltaY > 0 ? 1.08 : 0.92)));
    }, { passive: false });
  }

  _pick(e) {
    if (!this.points) return undefined;
    const rect = this.renderer.domElement.getBoundingClientRect();
    this.mouse.set(((e.clientX - rect.left) / rect.width) * 2 - 1, -((e.clientY - rect.top) / rect.height) * 2 + 1);
    this.raycaster.setFromCamera(this.mouse, this.camera);
    const hits = this.raycaster.intersectObject(this.points);
    const alpha = this.points.geometry.attributes.alpha;
    const camDist = this.camera.position.length();
    let best;
    for (const h of hits) {
      if (alpha.getX(h.index) <= 0.01) continue;
      // outside globe: ignore stars on the far hemisphere
      if (this.opts.mode === "globe" && h.point.dot(this.camera.position) < R * R * 0.98 && camDist > R) continue;
      // prefer results / candidates over background stars when several are under the cursor
      const score = h.distanceToRay - (this.data.disp[h.index] ? 0.6 : 0) - (this.data.disp[h.index] === 1 ? 0.6 : 0);
      if (!best || score < best.score) best = { i: h.index, score };
    }
    return best?.i;
  }

  _hover(e) {
    const i = this._pick(e);
    if (i === undefined) { this.tip.classList.add("hidden"); this.el.style.cursor = ""; return; }
    const d = this.data, { st, disp } = this.state(i);
    const rect = this.el.getBoundingClientRect();
    const k = d.knownName(i);
    this.tip.innerHTML = `<b>${d.tic[i] ? "TIC " + d.tic[i] : "Gaia DR3 " + d.sid[i]}</b>
      <div>${d.popName(i)} · G ${d.g[i] ?? "–"}</div>
      <div>${st === "leased" ? "being searched now" : st === "none" ? "not in this search" : st}${disp ? ` · <b style="color:${cssColor(disp)}">${disp}</b>` : ""}</div>
      ${disp ? `<div>SNR ${d.snr[i] ?? "–"} · P ${d.period[i] ?? "–"} d</div>` : ""}
      ${k ? `<div>known check: <b style="color:${cssColor(k)}">${k}</b></div>` : ""}`;
    this.tip.style.left = `${e.clientX - rect.left + 14}px`;
    this.tip.style.top = `${e.clientY - rect.top + 14}px`;
    this.tip.classList.remove("hidden");
    this.el.style.cursor = "pointer";
  }

  // -------------------------------------------------------------- frame loop
  _loop() {
    this.raf = requestAnimationFrame(this._loop);
    if (!this.el.isConnected) { this.dispose(); return; }
    const t = this.clock.getElapsedTime();
    for (const o of [this.points, this.background, this.orbitObj?.userData?.comet].filter(Boolean)) {
      if (o.material.uniforms) o.material.uniforms.uTime.value = t;
    }
    if (this.flight) {
      const f = this.flight;
      if (f.start == null) f.start = t;
      f.t = Math.min(1, (t - f.start) / 1.6);
      const e = f.t < 0.5 ? 4 * f.t ** 3 : 1 - (-2 * f.t + 2) ** 3 / 2;
      if (f.kind === "look") {
        this.camera.position.lerpVectors(f.from, f.to, e);
      } else {
        this.controls.target.lerpVectors(f.fromT, f.toT, e);
        // travel on a sphere for sphere views so we don't cut through the globe
        if (this.opts.mode === "globe") {
          const a = f.from.clone(), b = f.to.clone(), la = a.length(), lb = b.length();
          const q = new THREE.Quaternion().setFromUnitVectors(a.clone().normalize(), b.clone().normalize());
          const qe = new THREE.Quaternion().slerp(q, e);
          this.camera.position.copy(a.normalize().applyQuaternion(qe).multiplyScalar(la + (lb - la) * e));
        } else {
          this.camera.position.lerpVectors(f.from, f.to, e);
        }
      }
      if (f.t >= 1) this.flight = null;
    }
    if (this.opts.mode === "inside" && this._fov && Math.abs(this.camera.fov - this._fov) > 0.05) {
      this.camera.fov += (this._fov - this.camera.fov) * 0.15;
      this.camera.updateProjectionMatrix();
    }
    this.controls.update();
    // markers face the camera
    if (this.marker) {
      this.marker.obj.quaternion.copy(this.camera.quaternion);
      const s = this.opts.mode === "galaxy" ? Math.max(0.3, this.camera.position.distanceTo(this.marker.obj.position) / 7) : (this.opts.mode === "inside" ? this.camera.fov / 60 : 1);
      this.marker.obj.scale.setScalar(s * (1 + 0.08 * Math.sin(t * 3)));
    }
    if (this.orbitObj) {
      const { comet, pos, n } = this.orbitObj.userData;
      const k = Math.floor(((t * 120) % n));
      comet.geometry.attributes.position.array.set(pos.subarray(k * 3, k * 3 + 3));
      comet.geometry.attributes.position.needsUpdate = true;
    }
    // completion flashes
    this.flashes = this.flashes.filter((f) => {
      const age = t - f.t0, life = f.big ? 2.5 : 1.2;
      if (age > life) { this.root.remove(f.p); f.p.geometry.dispose(); return false; }
      const x = age / life;
      f.p.geometry.attributes.size.setX(0, (f.big ? 26 : 10) * (0.3 + x));
      f.p.geometry.attributes.alpha.setX(0, 1 - x);
      f.p.geometry.attributes.size.needsUpdate = f.p.geometry.attributes.alpha.needsUpdate = true;
      return true;
    });
    if (this.beams) this.beams.material.opacity = 0.45 + 0.35 * Math.sin(t * 6);
    this.renderer.render(this.scene, this.camera);
    this._placeLabels();
  }

  _placeLabels() {
    const w = this.el.clientWidth, h = this.el.clientHeight;
    const cam = this.camera.position;
    for (const L of this.labels) {
      const v = L.pos.clone().project(this.camera);
      let vis = v.z < 1 && Math.abs(v.x) < 1.1 && Math.abs(v.y) < 1.1;
      if (vis && this.opts.mode === "globe" && L.pos.dot(cam) < R * R * 0.99) vis = false;
      L.el.style.display = vis ? "" : "none";
      if (vis) L.el.style.transform = `translate(${((v.x + 1) / 2) * w}px, ${((1 - v.y) / 2) * h}px)`;
    }
  }
}

// ---------------------------------------------------------------- real-sky imagery (Aladin Lite)
const ALADIN_URL = "https://cdn.jsdelivr.net/npm/aladin-lite@3.8.2/dist/aladin.js";
let aladinLoad = null;
function loadAladin() {
  // The npm build is an ES module whose default export is the `A` API object.
  if (!aladinLoad) {
    aladinLoad = import(ALADIN_URL).then(async (m) => { const A = m.default || window.A; await A.init; return A; })
      .catch((e) => { aladinLoad = null; throw new Error(`could not load Aladin Lite (${e.message})`); });
  }
  return aladinLoad;
}

/**
 * Real survey imagery around a star, with the TESS pixel scale and catalogue matches.
 * star: { ra, dec, pmra, pmdec } (Gaia DR3, epoch 2016.0); matches: known-check matches.
 */
export async function mountAladin(el, star, matches = [], { radiusArcsec = 150 } = {}) {
  const A = await loadAladin();
  el.innerHTML = "";
  const al = A.aladin(el, { survey: "P/DSS2/color", fov: (radiusArcsec * 2.6) / 3600, target: `${star.ra} ${star.dec}`,
    showReticle: false, showCooGrid: false, showFullscreenControl: true, showLayersControl: true, showGotoControl: false,
    showShareControl: false, showFrame: false, showZoomControl: true, showProjectionControl: false, showStatusBar: false });
  const ov = A.graphicOverlay({ color: "#4de8ff", lineWidth: 1.5 });
  al.addOverlay(ov);
  const pxDeg = 21 / 3600;
  ov.add(A.circle(star.ra, star.dec, pxDeg, { color: "#4de8ff" }));                       // one TESS pixel
  ov.add(A.circle(star.ra, star.dec, radiusArcsec / 3600, { color: "#8a7bd6", lineWidth: 1 }));  // neighbour radius
  // proper motion: where the star was at the DSS epoch (~1990) -> 2016
  if (star.pmra != null && star.pmdec != null) {
    const dt = -26, dec0 = star.dec + (star.pmdec * dt) / 3.6e6, ra0 = star.ra + (star.pmra * dt) / 3.6e6 / Math.cos(star.dec * DEG);
    ov.add(A.polyline([[ra0, dec0], [star.ra, star.dec]], { color: "#ffd166", lineWidth: 2 }));
  }
  const cat = A.catalog({ name: "Known objects", sourceSize: 14, color: "#ff5c8a", shape: "circle" });
  al.addCatalog(cat);
  cat.addSources(matches.filter((m) => m.ra != null && m.dec != null).map((m) =>
    A.marker(m.ra, m.dec, { popupTitle: `${m.catalog}: ${m.name}`,
      popupDesc: `${m.relation} · ${m.disposition || ""}<br>P = ${m.period != null ? (+m.period).toFixed(5) : "–"} d${m.ratio ? ` (ratio ${m.ratio})` : ""}<br>${(+m.sep_arcsec).toFixed(1)}″ away` })));
  return al;
}

window.Sky = { SkyView, loadSky, forgetSky, mountAladin, COLORS, cssColor, LANDMARKS };
window.dispatchEvent(new Event("sky-ready"));
