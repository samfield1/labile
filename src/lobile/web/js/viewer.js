// Viewer: Three.js scene, camera navigation, picking, and drawing of atoms, float-order bonds,
// selections, measurements, isosurfaces and normal-mode animation.
import * as THREE from 'three';
import { elementInfo, v } from './core.js';

const PARTIAL_COLOR = 0xb8bec8;  // dotted partial bonds: neutral grey, like a drawn TS
const FRAC_COLOR = 0xffd27a;
const SELECT_COLOR = 0x33ccff;
const HOVER_COLOR = 0xffff66;

export class Viewer {
  constructor(container, core) {
    this.core = core;
    this.container = container;
    this.style = 'ballstick'; // ballstick | licorice | spacefill | wire
    this.showLabels = { orders: true, indices: false, elements: false, wbo: false, charges: false };
    this.renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
    this.renderer.setPixelRatio(window.devicePixelRatio);
    this.renderer.setClearColor(0x1b1e24);
    container.appendChild(this.renderer.domElement);
    this.canvas = this.renderer.domElement;

    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(35, 1, 0.1, 2000);
    this.camera.position.set(0, 0, 25);
    this.target = new THREE.Vector3();
    this.scene.add(new THREE.AmbientLight(0xffffff, 0.55));
    this.headlight = new THREE.DirectionalLight(0xffffff, 1.6);
    this.camera.add(this.headlight);
    this.headlight.position.set(3, 4, 5);
    this.scene.add(this.camera);

    this.molGroup = new THREE.Group();
    this.overlayGroup = new THREE.Group();
    this.surfaceGroup = new THREE.Group();
    this.scene.add(this.molGroup, this.overlayGroup, this.surfaceGroup);

    this.sphereGeo = new THREE.SphereGeometry(1, 28, 20);
    this.cylGeo = new THREE.CylinderGeometry(1, 1, 1, 14, 1, false);
    this.cylGeo.translate(0, 0.5, 0);
    this.cylGeo.rotateX(Math.PI / 2); // along +z, from 0 to 1
    this.matCache = new Map();
    this.atomMeshes = [];
    this.bondPickMeshes = [];
    this.labels = [];
    this.raycaster = new THREE.Raycaster();
    this.hover = null; // {type:'atom'|'bond', index, i, j}
    this.displayOverride = null; // coords for animation
    this.mode = null; // normal mode animation {vec, amp, t}

    this.labelLayer = document.createElement('div');
    this.labelLayer.className = 'label-layer';
    container.appendChild(this.labelLayer);

    this.rubber = new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]),
      new THREE.LineDashedMaterial({ color: 0xffffff, dashSize: 0.15, gapSize: 0.1 }));
    this.rubber.visible = false;
    this.scene.add(this.rubber);
    this.box = document.createElement('div');
    this.box.className = 'select-box';
    container.appendChild(this.box);

    new ResizeObserver(() => this.resize()).observe(container);
    this.resize();
    core.on('change', () => this.rebuild());
    core.on('select', () => this.rebuild());
    core.on('restraints', () => this.rebuild());
    this._loop = this._loop.bind(this);
    requestAnimationFrame(this._loop);
  }

  resize() {
    const w = this.container.clientWidth, h = this.container.clientHeight;
    this.renderer.setSize(w, h);
    this.camera.aspect = w / Math.max(h, 1);
    this.camera.updateProjectionMatrix();
  }

  mat(color, opts = {}) {
    const key = color + JSON.stringify(opts);
    if (!this.matCache.has(key)) {
      this.matCache.set(key, new THREE.MeshPhongMaterial({ color, shininess: 60, specular: 0x333333, ...opts }));
    }
    return this.matCache.get(key);
  }

  // ---- camera ---------------------------------------------------------------------------
  rotate(dx, dy) {
    // trackball: rotate camera about target; dx, dy in pixels
    const s = 0.008;
    const off = this.camera.position.clone().sub(this.target);
    const up = this.camera.up.clone().normalize();
    const right = new THREE.Vector3().crossVectors(up, off).normalize();
    const q1 = new THREE.Quaternion().setFromAxisAngle(up, -dx * s);
    const q2 = new THREE.Quaternion().setFromAxisAngle(right, -dy * s);
    const q = q2.multiply(q1);
    off.applyQuaternion(q);
    this.camera.up.applyQuaternion(q);
    this.camera.position.copy(this.target).add(off);
    this.camera.lookAt(this.target);
  }
  roll(d) {
    const axis = this.camera.position.clone().sub(this.target).normalize();
    this.camera.up.applyAxisAngle(axis, d * 0.01);
    this.camera.lookAt(this.target);
  }
  pan(dx, dy) {
    const dist = this.camera.position.distanceTo(this.target);
    const scale = (2 * dist * Math.tan((this.camera.fov * Math.PI) / 360)) / this.container.clientHeight;
    const off = this.camera.position.clone().sub(this.target);
    const right = new THREE.Vector3().crossVectors(this.camera.up, off).normalize();
    const up = this.camera.up.clone().normalize();
    const d = right.multiplyScalar(-dx * scale).add(up.multiplyScalar(dy * scale));
    this.camera.position.add(d);
    this.target.add(d);
  }
  zoom(factor) {
    const off = this.camera.position.clone().sub(this.target);
    const len = Math.max(2, Math.min(500, off.length() * factor));
    this.camera.position.copy(this.target).add(off.setLength(len));
  }
  fit() {
    const atoms = this.core.mol.atoms;
    if (!atoms.length) return;
    const c = this.core.centroid();
    let r = 2;
    for (const a of atoms) r = Math.max(r, Math.hypot(a.x - c[0], a.y - c[1], a.z - c[2]) + 1.5);
    const off = this.camera.position.clone().sub(this.target).normalize();
    this.target.set(...c);
    const dist = r / Math.sin((this.camera.fov * Math.PI) / 360);
    this.camera.position.copy(this.target).add(off.multiplyScalar(dist));
    this.camera.lookAt(this.target);
  }
  viewAlong(axis) {
    const c = this.core.centroid();
    const dist = this.camera.position.distanceTo(this.target);
    this.target.set(...c);
    const d = { x: [1, 0, 0], y: [0, 1, 0], z: [0, 0, 1] }[axis];
    this.camera.position.set(c[0] + d[0] * dist, c[1] + d[1] * dist, c[2] + d[2] * dist);
    this.camera.up.set(axis === 'y' ? 0 : 0, axis === 'y' ? 0 : 1, axis === 'y' ? -1 : 0);
    this.camera.lookAt(this.target);
  }
  // Newman projection: look from `from` toward `to` (arrays), centred on the bond midpoint.
  // The camera keeps its current up vector where it can, so the projection does not spin.
  viewDown(from, to) {
    const a = new THREE.Vector3(...from), b = new THREE.Vector3(...to);
    const dir = b.clone().sub(a);
    if (dir.lengthSq() < 1e-12) return;
    dir.normalize();
    const mid = a.clone().add(b).multiplyScalar(0.5);
    const dist = this.camera.position.distanceTo(this.target);
    this.target.copy(mid);
    this.camera.position.copy(mid).sub(dir.clone().multiplyScalar(dist));
    let up = this.camera.up.clone().sub(dir.clone().multiplyScalar(this.camera.up.dot(dir)));
    if (up.lengthSq() < 1e-6) up = new THREE.Vector3(1, 0, 0).sub(dir.clone().multiplyScalar(dir.x));
    this.camera.up.copy(up.normalize());
    this.camera.lookAt(this.target);
  }

  // ---- coordinate helpers ------------------------------------------------------------------
  ndc(ev) {
    const r = this.canvas.getBoundingClientRect();
    return new THREE.Vector2(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
  }
  // world point under the cursor at the depth of `ref` (array) or the target
  worldAt(ev, ref = null) {
    const n = this.ndc(ev);
    const p = ref ? new THREE.Vector3(...ref) : this.target.clone();
    const depth = p.project(this.camera).z;
    const w = new THREE.Vector3(n.x, n.y, depth).unproject(this.camera);
    return [w.x, w.y, w.z];
  }
  screenOf(p) {
    const q = new THREE.Vector3(...p).project(this.camera);
    const r = this.canvas.getBoundingClientRect();
    return [((q.x + 1) / 2) * r.width, ((1 - q.y) / 2) * r.height, q.z];
  }
  viewAxes() {
    const off = this.camera.position.clone().sub(this.target).normalize();
    const up = this.camera.up.clone().normalize();
    const right = new THREE.Vector3().crossVectors(up, off).normalize();
    return { right: right.toArray(), up: up.toArray(), out: off.toArray() };
  }
  // vector in world for a screen drag of (dx,dy) pixels at depth of ref
  screenDelta(dx, dy, ref) {
    const dist = this.camera.position.distanceTo(new THREE.Vector3(...ref));
    const scale = (2 * dist * Math.tan((this.camera.fov * Math.PI) / 360)) / this.container.clientHeight;
    const { right, up } = this.viewAxes();
    return v.add(v.scale(right, dx * scale), v.scale(up, -dy * scale));
  }

  pick(ev) {
    // meshes rebuilt since the last frame (e.g. by a hover change) still carry identity
    // world matrices until rendered; update them or a fast click picks the wrong object
    this.scene.updateMatrixWorld();
    this.raycaster.setFromCamera(this.ndc(ev), this.camera);
    const hits = this.raycaster.intersectObjects([...this.atomMeshes, ...this.bondPickMeshes], false);
    if (!hits.length) return null;
    // prefer atoms when an atom and bond are both hit closely
    const atomHit = hits.find((h) => h.object.userData.type === 'atom');
    const first = hits[0];
    if (atomHit && atomHit.distance - first.distance < 0.6) return { type: 'atom', index: atomHit.object.userData.index };
    const u = first.object.userData;
    return u.type === 'atom' ? { type: 'atom', index: u.index } : { type: 'bond', i: u.i, j: u.j };
  }
  atomsInRect(x0, y0, x1, y1) {
    const [ax, bx] = [Math.min(x0, x1), Math.max(x0, x1)];
    const [ay, by] = [Math.min(y0, y1), Math.max(y0, y1)];
    return this.core.mol.atoms
      .map((a, i) => [i, this.screenOf([a.x, a.y, a.z])])
      .filter(([, s]) => s[0] >= ax && s[0] <= bx && s[1] >= ay && s[1] <= by && s[2] < 1)
      .map(([i]) => i);
  }
  showBox(x0, y0, x1, y1) {
    Object.assign(this.box.style, {
      display: 'block', left: Math.min(x0, x1) + 'px', top: Math.min(y0, y1) + 'px',
      width: Math.abs(x1 - x0) + 'px', height: Math.abs(y1 - y0) + 'px',
    });
  }
  hideBox() { this.box.style.display = 'none'; }
  showRubber(a, b) {
    this.rubber.geometry.setFromPoints([new THREE.Vector3(...a), new THREE.Vector3(...b)]);
    this.rubber.computeLineDistances();
    this.rubber.visible = true;
  }
  hideRubber() { this.rubber.visible = false; }

  // ---- drawing --------------------------------------------------------------------------
  atomRadius(el) {
    const e = elementInfo(el);
    if (this.style === 'spacefill') return e.vdw;
    if (this.style === 'licorice') return 0.15;
    if (this.style === 'wire') return 0.06;
    return 0.18 + 0.22 * e.vdw * 0.5;
  }
  bondRadius() { return this.style === 'licorice' ? 0.15 : this.style === 'wire' ? 0.03 : 0.085; }

  clearGroup(g) {
    for (const ch of [...g.children]) {
      g.remove(ch);
      if (ch.geometry && ch.geometry !== this.sphereGeo && ch.geometry !== this.cylGeo) ch.geometry.dispose();
    }
  }

  coordsForDisplay() {
    return this.displayOverride || this.core.coords();
  }

  rebuild() {
    this.clearGroup(this.molGroup);
    this.clearGroup(this.overlayGroup);
    this.atomMeshes = [];
    this.bondPickMeshes = [];
    this.labels = [];
    const mol = this.core.mol;
    const X = this.coordsForDisplay();
    mol.atoms.forEach((a, i) => {
      const r = this.atomRadius(a.el);
      const m = new THREE.Mesh(this.sphereGeo, this.mat(elementInfo(a.el).color));
      m.position.set(...X[i]);
      m.scale.setScalar(r);
      m.userData = { type: 'atom', index: i };
      this.molGroup.add(m);
      this.atomMeshes.push(m);
      const sel = this.core.selection.has(i);
      const hov = this.hover && this.hover.type === 'atom' && this.hover.index === i;
      if (sel || hov) {
        const h = new THREE.Mesh(this.sphereGeo, this.mat(sel ? SELECT_COLOR : HOVER_COLOR, { transparent: true, opacity: 0.35, depthWrite: false }));
        h.position.copy(m.position);
        h.scale.setScalar(r + 0.18);
        this.overlayGroup.add(h);
      }
      if (this.showLabels.indices || this.showLabels.elements || this.showLabels.charges) {
        let t = '';
        if (this.showLabels.elements) t += a.el;
        if (this.showLabels.indices) t += (t ? '' : '') + (i + 1);
        if (this.showLabels.charges && this.charges) t += ` ${this.charges[i] >= 0 ? '+' : ''}${this.charges[i].toFixed(2)}`;
        this.labels.push({ p: X[i], text: t, cls: 'lbl-atom' });
      }
    });
    if (this.style !== 'spacefill') for (const b of mol.bonds) this.drawBond(b, X);
    this.drawRestraints(X);
    this.drawSelectionMeasure(X);
    if (this.arrowLabels) this.labels.push(...this.arrowLabels);
    if (this.onRebuild) this.onRebuild();
  }

  drawBond(b, X) {
    const pa = X[b.i], pb = X[b.j];
    if (!pa || !pb) return;
    const d = v.sub(pb, pa);
    const len = v.norm(d);
    if (len < 1e-3) return;
    const o = b.order;
    const R = this.bondRadius();
    // offset direction for multiple lines: perpendicular to bond, in plane of a neighbour
    const nb = this.core.neighbors(b.i).filter((k) => k !== b.j).concat(this.core.neighbors(b.j).filter((k) => k !== b.i));
    let perp;
    if (nb.length) {
      const ref = v.sub(X[nb[0]], pa);
      perp = v.sub(ref, v.scale(v.unit(d), v.dot(ref, v.unit(d))));
      if (v.norm(perp) < 1e-3) perp = v.cross(d, [0, 0, 1]);
    } else {
      const { out } = this.viewAxes();
      perp = v.cross(d, out);
      if (v.norm(perp) < 1e-3) perp = v.cross(d, [1, 0, 0]);
    }
    perp = v.unit(perp);
    const whole = Math.floor(o + 1e-3);
    const frac = o - whole;
    const lines = [];
    for (let k = 0; k < Math.min(whole, 3); k++) lines.push({ kind: 'solid' });
    if (frac > 0.02) lines.push({ kind: o < 1 ? 'partial' : 'frac', frac });
    const n = lines.length;
    const gap = this.style === 'wire' ? 0.12 : 0.2;
    lines.forEach((ln, k) => {
      const shift = v.scale(perp, (k - (n - 1) / 2) * gap);
      const a = v.add(pa, shift), c = v.add(pb, shift);
      const r = n > 1 ? R * 0.6 : R;
      if (ln.kind === 'solid') {
        // two-colour bond
        const mid = v.scale(v.add(a, c), 0.5);
        this.cyl(a, mid, r, elementInfo(this.core.mol.atoms[b.i].el).color);
        this.cyl(mid, c, r, elementInfo(this.core.mol.atoms[b.j].el).color);
      } else if (ln.kind === 'partial') {
        // partial (forming/breaking) bond: a dotted line, as in a drawn TS
        this.dots(a, c, Math.max(0.07, R * 0.85), PARTIAL_COLOR, 0.17);
      } else {
        // fractional part above 1 (e.g. 1.5): one thin plain stick, thickness follows the fraction
        const rr = Math.max(0.03, r * (0.25 + 0.35 * ln.frac));
        this.cyl(a, c, rr, FRAC_COLOR);
      }
    });
    // invisible pick cylinder
    const pick = this.cyl(pa, pb, Math.max(0.22, R * 2), 0xffffff, true);
    pick.userData = { type: 'bond', i: b.i, j: b.j };
    this.bondPickMeshes.push(pick);
    const hov = this.hover && this.hover.type === 'bond' && ((this.hover.i === b.i && this.hover.j === b.j) || (this.hover.i === b.j && this.hover.j === b.i));
    if (hov) this.cyl(pa, pb, R * 2.2, HOVER_COLOR, false, { transparent: true, opacity: 0.35, depthWrite: false });
    // small order label on partial bonds (< 1) only, or on the hovered bond
    if ((this.showLabels.orders && o < 0.995) || hov) {
      let t = o.toFixed(2);
      if (this.showLabels.wbo && this.core.wbo) {
        const w = this.core.wbo.get(`${Math.min(b.i, b.j)}-${Math.max(b.i, b.j)}`);
        if (w !== undefined) t += ` · W${w.toFixed(2)}`;
      }
      this.labels.push({ p: v.scale(v.add(pa, pb), 0.5), text: t, cls: o < 1 ? 'lbl-partial' : 'lbl-bond' });
    }
  }

  dots(a, b, r, color, spacing = 0.2) {
    const d = v.sub(b, a);
    const len = v.norm(d);
    const n = Math.max(2, Math.round(len / spacing));
    const mat = this.mat(color);
    for (let k = 1; k < n; k++) {
      const m = new THREE.Mesh(this.sphereGeo, mat);
      m.position.set(...v.add(a, v.scale(d, k / n)));
      m.scale.set(r, r, r);
      this.molGroup.add(m);
    }
  }

  cyl(a, b, r, color, invisible = false, opts = {}) {
    const d = v.sub(b, a);
    const len = v.norm(d);
    const m = new THREE.Mesh(this.cylGeo, invisible ? this.mat(0, { visible: false }) : this.mat(color, opts));
    m.position.set(...a);
    m.scale.set(r, r, len);
    m.lookAt(new THREE.Vector3(...b));
    (invisible ? this.overlayGroup : (opts.transparent ? this.overlayGroup : this.molGroup)).add(m);
    return m;
  }

  drawRestraints(X) {
    for (const r of this.core.restraints) {
      if (r.atoms.some((i) => !X[i])) continue;
      const pts = r.atoms.map((i) => new THREE.Vector3(...X[i]));
      const g = new THREE.BufferGeometry().setFromPoints(pts);
      const line = new THREE.Line(g, new THREE.LineDashedMaterial({ color: 0xff55ff, dashSize: 0.12, gapSize: 0.08 }));
      line.computeLineDistances();
      this.overlayGroup.add(line);
      const mid = r.atoms.reduce((s, i) => v.add(s, X[i]), [0, 0, 0]).map((x) => x / r.atoms.length);
      const unit = r.kind === 'distance' ? 'Å' : '°';
      this.labels.push({ p: mid, text: `⚓ ${r.target.toFixed(r.kind === 'distance' ? 2 : 1)}${unit}`, cls: 'lbl-restraint' });
    }
  }

  drawSelectionMeasure(X) {
    const ids = this.core.selectionOrdered();
    if (ids.length < 2 || ids.length > 4) return;
    const pts = ids.map((i) => new THREE.Vector3(...X[i]));
    const line = new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts),
      new THREE.LineBasicMaterial({ color: SELECT_COLOR }));
    this.overlayGroup.add(line);
    const m = this.core.measure(ids);
    if (m) {
      const mid = ids.reduce((s, i) => v.add(s, X[i]), [0, 0, 0]).map((x) => x / ids.length);
      this.labels.push({ p: mid, text: `${m.value.toFixed(m.kind === 'distance' ? 3 : 1)} ${m.unit}`, cls: 'lbl-measure' });
    }
  }

  // ---- surfaces -------------------------------------------------------------------------
  clearSurfaces() { this.clearGroup(this.surfaceGroup); }
  // keep: add to what is shown (a second orbital, e.g. donor + acceptor) instead of replacing it
  setSurface(data, { posColor = 0x2f6bff, negColor = 0xff3b30, opacity = 0.75, wire = false, keep = false } = {}) {
    if (!keep) this.clearSurfaces();
    for (const [key, color] of [['positive', posColor], ['negative', negColor]]) {
      const s = data[key];
      if (!s) continue;
      const g = new THREE.BufferGeometry();
      const raw = (b) => { const t = atob(b), u = new Uint8Array(t.length); for (let i = 0; i < t.length; i++) u[i] = t.charCodeAt(i); return u.buffer; };
      const enc = typeof s.vertices === 'string'; // server sends base64 little-endian typed arrays
      g.setAttribute('position', new THREE.BufferAttribute(enc ? new Float32Array(raw(s.vertices)) : new Float32Array(s.vertices), 3));
      g.setAttribute('normal', new THREE.BufferAttribute(enc ? new Float32Array(raw(s.normals)) : new Float32Array(s.normals), 3));
      g.setIndex(new THREE.BufferAttribute(enc ? new Uint32Array(raw(s.faces)) : new Uint32Array(s.faces), 1));
      const m = new THREE.Mesh(g, new THREE.MeshPhongMaterial({
        color, transparent: opacity < 1, opacity, side: THREE.DoubleSide, shininess: 80,
        depthWrite: opacity >= 1, wireframe: wire,
      }));
      m.renderOrder = 2;
      this.surfaceGroup.add(m);
    }
  }

  // ---- electron-flow arrows (IBO centroid moves) --------------------------------------------
  setArrows(list) {
    if (this.arrowGroup) { this.clearGroup(this.arrowGroup); this.scene.remove(this.arrowGroup); }
    this.arrowGroup = new THREE.Group();
    this.scene.add(this.arrowGroup);
    this.arrowLabels = [];
    for (const a of list || []) {
      const p0 = new THREE.Vector3(...a.from), p2 = new THREE.Vector3(...a.to);
      const mid = p0.clone().add(p2).multiplyScalar(0.5);
      const { out } = this.viewAxes();
      const bend = Math.max(0.4, p0.distanceTo(p2) * 0.45);
      const p1 = mid.add(new THREE.Vector3(...out).multiplyScalar(bend));
      const curve = new THREE.QuadraticBezierCurve3(p0, p1, p2);
      const color = a.color ?? 0x00e5a0;
      const tube = new THREE.Mesh(new THREE.TubeGeometry(curve, 24, 0.045 + 0.05 * Math.min(1, a.moved), 8, false),
        new THREE.MeshPhongMaterial({ color, emissive: 0x003322 }));
      tube.renderOrder = 3;
      this.arrowGroup.add(tube);
      const tan = curve.getTangent(1).normalize();
      const cone = new THREE.Mesh(new THREE.ConeGeometry(0.16, 0.4, 14), new THREE.MeshPhongMaterial({ color }));
      cone.position.copy(p2);
      cone.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), tan);
      this.arrowGroup.add(cone);
      if (a.text) this.arrowLabels.push({ p: curve.getPoint(0.5).toArray(), text: a.text, cls: 'lbl-flow' });
    }
    this.rebuild();
  }

  // ---- normal modes ----------------------------------------------------------------------
  animateMode(vec, amp = 0.6) {
    this.mode = vec ? { vec, amp, t0: performance.now(), base: this.core.coords() } : null;
    if (!vec) { this.displayOverride = null; this.rebuild(); }
  }

  // ---- loop -------------------------------------------------------------------------------
  _loop() {
    if (this.mode) {
      const t = (performance.now() - this.mode.t0) / 1000;
      const s = Math.sin(t * 2 * Math.PI * 0.8) * this.mode.amp;
      this.displayOverride = this.mode.base.map((p, i) => v.add(p, v.scale(this.mode.vec[i], s)));
      this.rebuild();
    }
    this.renderer.render(this.scene, this.camera);
    this.drawLabels();
    requestAnimationFrame(this._loop);
  }

  drawLabels() {
    const html = [];
    for (const l of this.labels) {
      const [x, y, z] = this.screenOf(l.p);
      if (z > 1) continue;
      html.push(`<span class="${l.cls}" style="transform:translate(${x.toFixed(1)}px,${y.toFixed(1)}px)">${l.text}</span>`);
    }
    const s = html.join('');
    if (s !== this._lastLabels) { this.labelLayer.innerHTML = s; this._lastLabels = s; }
  }

  screenshot() { return this.canvas.toDataURL('image/png'); }
}
