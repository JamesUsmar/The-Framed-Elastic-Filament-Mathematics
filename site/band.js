/* The band in three dimensions: a loop of string, its sideways arrows, and the two-faced band that joins them.
   Every shape comes in as points and arrows; this file draws them and knows no number of the paper. */
import * as T from './vendor/three.bundle.js';

const SIDES = 14, ARROWS = 32;
export const COLOURS = { string: '#2f86ea', edge: '#f0703a', front: '#2461ad', back: '#e79a72', arrow: '#f0703a', mark: '#ffffff' };

const material = (colour, more = {}) => new T.MeshPhysicalMaterial({ color: colour, roughness: 0.34, metalness: 0, clearcoat: 0.6, clearcoatRoughness: 0.18, ...more });

/* Dark to bright, for a quantity from its least (0) to its greatest (1) along the loop. */
const RAMP = ['#24354f', '#8a4a5e', '#f0703a', '#ffd9a0'].map(c => new T.Color(c));
export const shade = (x, out = new T.Color()) => { const p = Math.max(0, Math.min(1, x)) * (RAMP.length - 1), k = Math.min(RAMP.length - 2, Math.floor(p)); return out.lerpColors(RAMP[k], RAMP[k + 1], p - k); };

/* A tube whose centre line can be changed, closed into a loop unless it is told not to be. */
class Tube {
  constructor(n, colour, closed = true) {
    this.n = n; this.closed = closed;
    const index = [];
    for (let i = 0; i < (closed ? n : n - 1); i++) for (let j = 0; j < SIDES; j++) {
      const k = (i + 1) % n, l = (j + 1) % SIDES;
      index.push(i * SIDES + j, k * SIDES + j, k * SIDES + l, i * SIDES + j, k * SIDES + l, i * SIDES + l);
    }
    this.g = new T.BufferGeometry();
    this.p = new T.BufferAttribute(new Float32Array(n * SIDES * 3), 3).setUsage(T.DynamicDrawUsage);
    this.m = new T.BufferAttribute(new Float32Array(n * SIDES * 3), 3).setUsage(T.DynamicDrawUsage);
    this.g.setAttribute('position', this.p); this.g.setAttribute('normal', this.m); this.g.setIndex(index);
    this.mesh = new T.Mesh(this.g, material(colour)); this.mesh.frustumCulled = false;
  }
  /* Paint each place along the tube by a number from 0 to 1. */
  paint(values) {
    if (!this.c) { this.c = new T.BufferAttribute(new Float32Array(this.n * SIDES * 3), 3); this.g.setAttribute('color', this.c); Object.assign(this.mesh.material, { vertexColors: true, needsUpdate: true }).color.set('#ffffff'); }
    const colour = new T.Color(); values.forEach((x, i) => { shade(x, colour); for (let j = 0; j < SIDES; j++) this.c.setXYZ(i * SIDES + j, colour.r, colour.g, colour.b); }); this.c.needsUpdate = true;
  }
  set(points, radius) {
    const { n, closed } = this, t = new T.Vector3(), a = new T.Vector3(), b = new T.Vector3(), up = new T.Vector3(0, 0, 1);
    for (let i = 0; i < n; i++) {
      const o = points[closed ? (i + n - 1) % n : Math.max(0, i - 1)], q = points[closed ? (i + 1) % n : Math.min(n - 1, i + 1)], c = points[i];
      t.set(q[0] - o[0], q[1] - o[1], q[2] - o[2]).normalize();
      a.crossVectors(t, up).normalize(); b.crossVectors(a, t);
      for (let j = 0; j < SIDES; j++) {
        const w = 2 * Math.PI * j / SIDES, x = Math.cos(w), y = Math.sin(w), at = i * SIDES + j;
        const nx = x * a.x + y * b.x, ny = x * a.y + y * b.y, nz = x * a.z + y * b.z;
        this.m.setXYZ(at, nx, ny, nz); this.p.setXYZ(at, c[0] + radius * nx, c[1] + radius * ny, c[2] + radius * nz);
      }
    }
    this.p.needsUpdate = this.m.needsUpdate = true;
  }
}

/* One loop: `set(points, arrows)` redraws it, and `show` chooses the band, the arrows, both, or the string alone. An arrow of length zero closes the band to a point there. */
export class Loop {
  constructor(n, thickness = 0.045) {
    this.n = n; this.thickness = thickness; this.group = new T.Group();
    this.string = new Tube(n, COLOURS.string); this.edge = new Tube(n, COLOURS.edge);
    const g = this.sheet = new T.BufferGeometry(), index = [];
    this.p = new T.BufferAttribute(new Float32Array(n * 6), 3).setUsage(T.DynamicDrawUsage);
    for (let i = 0; i < n; i++) { const k = (i + 1) % n; index.push(2 * i, 2 * k, 2 * k + 1, 2 * i, 2 * k + 1, 2 * i + 1); }
    g.setAttribute('position', this.p); g.setIndex(index);
    this.faces = [[COLOURS.front, T.FrontSide], [COLOURS.back, T.BackSide]].map(([c, side]) => {
      const m = new T.Mesh(g, material(c, { side, clearcoat: 0.25, roughness: 0.5 })); m.frustumCulled = false; return m;
    });
    const shaft = new T.CylinderGeometry(0.016, 0.016, 1, 12).translate(0, 0.5, 0), head = new T.ConeGeometry(0.045, 1, 16).translate(0, 0.5, 0);
    this.shafts = new T.InstancedMesh(shaft, material(COLOURS.arrow), ARROWS); this.heads = new T.InstancedMesh(head, material(COLOURS.arrow), ARROWS);
    this.shafts.frustumCulled = this.heads.frustumCulled = false;
    this.group.add(this.string.mesh, this.edge.mesh, ...this.faces, this.shafts, this.heads);
    this.show('band');
  }
  show(what) {
    const band = what === 'band' || what === 'both';
    this.edge.mesh.visible = band; this.faces.forEach(f => f.visible = band);
    this.shafts.visible = this.heads.visible = what === 'arrows' || what === 'both';
  }
  set(points, arrows) {
    const { n } = this, tips = points.map((c, i) => [c[0] + arrows[i][0], c[1] + arrows[i][1], c[2] + arrows[i][2]]);
    this.string.set(points, this.thickness); this.edge.set(tips, this.thickness * 0.62);
    points.forEach((c, i) => { this.p.setXYZ(2 * i, ...c); this.p.setXYZ(2 * i + 1, ...tips[i]); });
    this.p.needsUpdate = true; this.sheet.computeVertexNormals();
    for (let k = 0; k < ARROWS; k++) { const i = Math.round(k * n / ARROWS) % n; place(this.shafts, this.heads, k, points[i], arrows[i], 1); }
    this.shafts.instanceMatrix.needsUpdate = this.heads.instanceMatrix.needsUpdate = true;
  }
}

/* A bundle of separate strands with two ends, each of its own colour, for the twisted cages. */
export class Strands {
  constructor(lines, thickness, colours) {
    this.group = new T.Group();
    lines.forEach((points, k) => {
      const tube = new Tube(points.length, colours[k], false); tube.set(points, thickness); this.group.add(tube.mesh);
      for (const end of [points[0], points.at(-1)]) { const ball = new T.Mesh(new T.SphereGeometry(thickness * 1.5, 24, 16), material(colours[k])); ball.position.set(...end); this.group.add(ball); }
    });
  }
}

const Y = new T.Vector3(0, 1, 0), d = new T.Vector3(), q = new T.Quaternion(), o = new T.Vector3(), s = new T.Vector3(), M = new T.Matrix4();
/* Put one arrow in its place. A short arrow is a small arrow, so one that shrinks to nothing vanishes. */
function place(shafts, heads, k, from, v, thick) {
  d.set(...v); const L = Math.max(d.length(), 1e-6), w = thick * Math.min(1, L / 0.35), tip = Math.min(0.14 * w, 0.5 * L);
  q.setFromUnitVectors(Y, d.normalize());
  shafts.setMatrixAt(k, M.compose(o.set(...from), q, s.set(w, L - tip, w)));
  heads.setMatrixAt(k, M.compose(o.addScaledVector(d, L - tip), q, s.set(w, tip, w)));
}

/* The white arrow that travels round a ring. */
export class Marker {
  constructor() {
    this.group = new T.Group();
    const glow = new T.MeshBasicMaterial({ color: COLOURS.mark });
    this.ball = new T.Mesh(new T.SphereGeometry(0.1, 24, 16), glow);
    this.shaft = new T.InstancedMesh(new T.CylinderGeometry(0.016, 0.016, 1, 12).translate(0, 0.5, 0), glow, 1);
    this.head = new T.InstancedMesh(new T.ConeGeometry(0.045, 1, 16).translate(0, 0.5, 0), glow, 1);
    this.shaft.frustumCulled = this.head.frustumCulled = false;
    this.group.add(this.ball, this.shaft, this.head);
  }
  set(from, v, size) {
    this.ball.scale.setScalar(size); this.ball.position.set(...from); place(this.shaft, this.head, 0, from, v, 2);
    this.shaft.instanceMatrix.needsUpdate = this.head.instanceMatrix.needsUpdate = true;
  }
}

/* The dark stage: soft lights, a camera that eases to where it is asked to be, and a reader who may turn it. */
export class Stage {
  constructor(canvas) {
    this.canvas = canvas;
    const r = this.renderer = new T.WebGLRenderer({ canvas, antialias: true, powerPreference: 'low-power' });
    r.outputColorSpace = T.SRGBColorSpace; r.toneMapping = T.ACESFilmicToneMapping; r.toneMappingExposure = 1.05; r.setClearColor('#030508');
    this.scene = new T.Scene(); this.camera = new T.PerspectiveCamera(30, 1, 0.1, 200); this.camera.up.set(0, 0, 1);
    const key = new T.DirectionalLight('#fff4e6', 2.4), rim = new T.DirectionalLight('#a9c8ff', 1.5); key.position.set(-4, -5, 7); rim.position.set(5, 6, 2);
    this.scene.add(key, rim, new T.HemisphereLight('#8fa6c4', '#1a1410', 0.55)); this.softboxes();
    this.now = null; this.want = null; this.turn = { az: 0, el: 0 }; this.room = { x: 0, y: 0, w: 1, h: 1 }; this.still = false; this.dirty = true;
    this.drag(); this.resize();
  }
  /* Three bright panels in a dark room, seen only as reflections. */
  softboxes() {
    const room = new T.Scene(), make = new T.PMREMGenerator(this.renderer);
    for (const [x, y, z, w, h, power] of [[-6, -5, 7, 5, 3, 9], [7, 3, 4, 2, 7, 5], [0, 0, 10, 8, 8, 1.4]]) {
      const m = new T.Mesh(new T.PlaneGeometry(w, h), new T.MeshBasicMaterial({ color: new T.Color(power, power, power), side: T.DoubleSide }));
      m.position.set(x, y, z); m.lookAt(0, 0, 0); room.add(m);
    }
    this.scene.environment = make.fromScene(room, 0.03).texture; this.scene.environmentIntensity = 0.5;
  }
  resize() {
    const { clientWidth: w, clientHeight: h } = this.canvas; if (!w || !h) return;
    this.renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 2)); this.renderer.setSize(w, h, false); this.w = w; this.h = h; this.dirty = true;
  }
  /* Look at a point from a direction in degrees, near enough for a box of the given half sizes to fill the clear part of the picture. */
  look(az, el, at, halfWidth, halfHeight) {
    this.want = { az, el, x: at[0], y: at[1], z: at[2], hw: halfWidth, hh: halfHeight }; if (!this.now || this.still) this.now = { ...this.want }; this.dirty = true;
  }
  frame(seconds) {
    if (!this.want || !this.w) return false;
    let moving = false; const k = 1 - Math.exp(-seconds * 5);
    for (const key in this.want) { const gap = this.want[key] - this.now[key]; if (Math.abs(gap) > 1e-3) { this.now[key] += gap * k; moving = true; } else this.now[key] = this.want[key]; }
    if (!moving && !this.dirty) return false;
    const { az, el, x, y, z, hw, hh } = this.now, { room, camera } = this, a = (az + this.turn.az) * Math.PI / 180, e = Math.max(-85, Math.min(85, el + this.turn.el)) * Math.PI / 180;
    const tan = Math.tan(camera.fov * Math.PI / 360), aspect = this.w / this.h, far = Math.max(hw / (tan * aspect * room.w), hh / (tan * room.h)) + 0.6 * hw;
    camera.aspect = aspect; camera.position.set(x + far * Math.cos(e) * Math.sin(a), y - far * Math.cos(e) * Math.cos(a), z + far * Math.sin(e)); camera.lookAt(x, y, z);
    camera.setViewOffset(this.w, this.h, -room.x * this.w, -room.y * this.h, this.w, this.h);
    this.renderer.render(this.scene, camera); this.dirty = false; return moving;
  }
  by(az, el) { this.turn.az += az; this.turn.el = Math.max(-80, Math.min(80, this.turn.el + el)); this.dirty = true; this.onturn?.(); }
  reset() { this.turn = { az: 0, el: 0 }; this.dirty = true; this.onturn?.(); }
  drag() {
    let last = null; const c = this.canvas;
    c.addEventListener('pointerdown', e => { last = [e.clientX, e.clientY]; c.setPointerCapture(e.pointerId); });
    c.addEventListener('pointermove', e => { if (!last) return; this.by((last[0] - e.clientX) * 0.4, e.pointerType === 'touch' ? 0 : (e.clientY - last[1]) * 0.3); last = [e.clientX, e.clientY]; });
    for (const name of ['pointerup', 'pointercancel']) c.addEventListener(name, () => last = null);
    c.addEventListener('keydown', e => { const by = { ArrowLeft: [-8, 0], ArrowRight: [8, 0], ArrowUp: [0, 6], ArrowDown: [0, -6] }[e.key]; if (by) { e.preventDefault(); this.by(...by); } });
  }
}
