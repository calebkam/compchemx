/* viewer.js: three.js viewer for CCX Print. Two scenes in one canvas: the ligand in its pose (Angstrom, with optional protein) and the print preview (mm, on the bed). */
(function (root) {
'use strict';
const RC = { H: 0.31, C: 0.76, N: 0.71, O: 0.66, S: 1.05, P: 1.07 };
function create(host, THREE, Ligand, PDB, Cartoon) {
  const T = THREE, scene = new T.Scene(), cam = new T.PerspectiveCamera(38, 1, 0.5, 4000);
  const ren = new T.WebGLRenderer({ antialias: true, alpha: true, preserveDrawingBuffer: true }); ren.setPixelRatio(Math.min(2, window.devicePixelRatio || 1)); host.appendChild(ren.domElement); ren.domElement.style.display = 'block';
  scene.add(new T.AmbientLight(0xffffff, 0.62)); const dl = new T.DirectionalLight(0xffffff, 0.85); dl.position.set(0.4, 0.8, 1); scene.add(dl); const dl2 = new T.DirectionalLight(0xffffff, 0.25); dl2.position.set(-1, -0.4, -0.6); scene.add(dl2);
  const grp = new T.Group(), inner = new T.Group(); grp.add(inner); scene.add(grp);
  const st = { az: -0.5, el: 0.45, dist: 60, rad: 10, pan: [0, 0], dirty: true, spin: false, mode: 'pose' };
  let objs = [];
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  const free = o => o.traverse(x => { if (x.geometry) x.geometry.dispose(); if (x.material) { if (x.material.map) x.material.map.dispose(); x.material.dispose(); } });
  const need = () => { st.dirty = true; };
  const clear = () => { for (const o of objs) { inner.remove(o); free(o); } objs = []; };
  const add = o => { inner.add(o); objs.push(o); };
  const up = new T.Vector3(0, 1, 0);
  const col = c => new T.Color(c[0] / 255, c[1] / 255, c[2] / 255);
  function cyl(g, a, b, r, color, geo) { const A = new T.Vector3(...a), B = new T.Vector3(...b), d = B.clone().sub(A), m = new T.Mesh(geo, new T.MeshPhongMaterial({ color })); m.position.copy(A.clone().add(B).multiplyScalar(0.5)); m.scale.set(r, d.length(), r); m.quaternion.setFromUnitVectors(up, d.normalize()); g.add(m); }
  function labelSprite(text, size, bg) { const c = document.createElement('canvas'), x = c.getContext('2d'); c.width = 192; c.height = 96; x.font = '700 54px IBM Plex Sans, system-ui, sans-serif'; x.textAlign = 'center'; x.textBaseline = 'middle'; x.lineWidth = 10; x.lineJoin = 'round'; x.strokeStyle = '#111'; x.fillStyle = '#fff'; x.strokeText(text, 96, 50); x.fillText(text, 96, 50);
    const sp = new T.Sprite(new T.SpriteMaterial({ map: new T.CanvasTexture(c), depthTest: false, transparent: true })); sp.scale.set(size * 2, size, 1); sp.renderOrder = 10; return sp; }
  function addLabels(list, size) { if (!list || !list.length) return; const g = new T.Group(); for (const l of list) { const sp = labelSprite(l.t, l.size || size); sp.position.set(l.p[0], l.p[1], l.p[2]); g.add(sp); } add(g); }
  /* ---------- pose view, Angstrom ---------- */
  function ballStick(g, atoms, bonds, rScale, stickR, colorOf) {
    const cf = el => new T.Color(colorOf ? colorOf(el) : Ligand.info(el)[3]);
    const sph = new T.SphereGeometry(1, 20, 14), cg = new T.CylinderGeometry(1, 1, 1, 12, 1, true);
    for (const [i, j] of bonds) { const a = atoms[i], b = atoms[j], mid = [(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2]; cyl(g, [a.x, a.y, a.z], mid, stickR, cf(a.el), cg); cyl(g, mid, [b.x, b.y, b.z], stickR, cf(b.el), cg); }
    for (const a of atoms) { const m = new T.Mesh(sph, new T.MeshPhongMaterial({ color: cf(a.el), shininess: 60 })); m.position.set(a.x, a.y, a.z); m.scale.setScalar(Ligand.info(a.el)[2] * rScale); g.add(m); }
  }
  function showPose(lig, ctx, opt) {
    clear(); st.mode = 'pose'; opt = opt || {}; inner.rotation.set(0, 0, 0);
    const c = lig.centre; inner.position.set(-c[0], -c[1], -c[2]);
    const atoms = opt.hydrogens ? lig.atoms : lig.atoms.filter(a => a.el !== 'H'), idx = new Map(); lig.atoms.forEach((a, i) => { if (opt.hydrogens || a.el !== 'H') idx.set(i, atoms.indexOf(a)); });
    const bonds = lig.bonds.filter(([i, j]) => idx.has(i) && idx.has(j)).map(([i, j]) => [idx.get(i), idx.get(j)]);
    const g = new T.Group(); ballStick(g, atoms, bonds, opt.ballFrac || 0.3, 0.14, opt.colorOf); add(g);
    if (ctx && ctx.model && opt.protein !== false) {
      const near = [], r2 = (opt.pocket || 5) ** 2;
      for (const ch of ctx.model.chains) for (const r of ch.residues) { let hit = false; for (const a of r.atoms) { for (const l of lig.atoms) { const dx = a.x - l.x, dy = a.y - l.y, dz = a.z - l.z; if (dx * dx + dy * dy + dz * dz < r2) { hit = true; break; } } if (hit) break; } if (hit) near.push(r); }
      if (opt.cartoon !== false) { const cg = Cartoon.build(ctx.model, () => [0.55, 0.57, 0.62]), geo = new T.BufferGeometry(); geo.setAttribute('position', new T.BufferAttribute(cg.pos, 3)); geo.setAttribute('normal', new T.BufferAttribute(cg.nor, 3)); geo.setAttribute('color', new T.BufferAttribute(cg.col, 3)); geo.setIndex(new T.BufferAttribute(cg.idx, 1));
        add(new T.Mesh(geo, new T.MeshPhongMaterial({ vertexColors: true, shininess: 30, side: T.DoubleSide, transparent: true, opacity: 0.35, depthWrite: false }))); }
      const pg = new T.Group(), pa = [], pb = []; for (const r of near) { const base = pa.length; r.atoms.forEach(a => { if (a.el !== 'H') pa.push({ x: a.x, y: a.y, z: a.z, el: a.el }); }); const sub = pa.slice(base); for (let i = 0; i < sub.length; i++) for (let j = i + 1; j < sub.length; j++) { const d = Math.hypot(sub[i].x - sub[j].x, sub[i].y - sub[j].y, sub[i].z - sub[j].z); if (d < (RC[sub[i].el] || 0.8) + (RC[sub[j].el] || 0.8) + 0.4) pb.push([base + i, base + j]); } }
      const cg2 = new T.CylinderGeometry(1, 1, 1, 6, 1, true); for (const [i, j] of pb) cyl(pg, [pa[i].x, pa[i].y, pa[i].z], [pa[j].x, pa[j].y, pa[j].z], 0.07, 0x9aa0aa, cg2); add(pg);
      st.nearRes = near.length;
    }
    if (opt.labels) addLabels(lig.atoms.map((a, i) => ({ t: String(i + 1), p: [a.x, a.y, a.z + 0.0] })).filter((l, i) => opt.hydrogens || lig.atoms[i].el !== 'H'), 0.8);
    let rad = 0; for (const a of lig.atoms) rad = Math.max(rad, Math.hypot(a.x - c[0], a.y - c[1], a.z - c[2])); st.rad = Math.max(5, rad + 2); fit();
  }
  /* ---------- print preview, mm, z up ---------- */
  function showPrint(L, mesh, bedSize, labels) {
    clear(); st.mode = 'print'; inner.rotation.set(-Math.PI / 2, 0, 0);
    const lo = mesh.stats.lo, hi = mesh.stats.hi, cx = (lo[0] + hi[0]) / 2, cy = (lo[1] + hi[1]) / 2, sz = Math.max(hi[0] - lo[0], hi[1] - lo[1]);
    const geo = new T.BufferGeometry();
    if (mesh.stats && mesh.stats.kit) { const cn = root.PrintMesh.creaseNormals(mesh, 40), cf2 = new Float32Array(cn.col.length); for (let i = 0; i < cf2.length; i++) cf2[i] = cn.col[i] / 255; geo.setAttribute('position', new T.BufferAttribute(cn.pos, 3)); geo.setAttribute('normal', new T.BufferAttribute(cn.nor, 3)); geo.setAttribute('color', new T.BufferAttribute(cf2, 3)); }
    else { geo.setAttribute('position', new T.BufferAttribute(mesh.pos, 3)); geo.setAttribute('normal', new T.BufferAttribute(root.PrintMesh.normals(mesh), 3)); const cf = new Float32Array(mesh.col.length); for (let i = 0; i < cf.length; i++) cf[i] = mesh.col[i] / 255; geo.setAttribute('color', new T.BufferAttribute(cf, 3)); geo.setIndex(new T.BufferAttribute(mesh.idx, 1)); }
    add(new T.Mesh(geo, new T.MeshPhongMaterial({ vertexColors: true, shininess: 35 })));
    if (labels) addLabels(labels.map(l => ({ t: l.t, p: l.p, size: l.size })), 3);
    const half = Math.min(bedSize ? Math.min(bedSize[0], bedSize[1]) / 2 : 1e9, Math.max(40, sz * 0.85 + 12)), n = 10, gl = [];
    for (let k = -n; k <= n; k++) { const t = half * k / n; gl.push(cx - half, cy + t, 0, cx + half, cy + t, 0, cx + t, cy - half, 0, cx + t, cy + half, 0); }
    const gg = new T.BufferGeometry(); gg.setAttribute('position', new T.Float32BufferAttribute(gl, 3)); add(new T.LineSegments(gg, new T.LineBasicMaterial({ color: new T.Color(css('--line') || '#3A3835'), transparent: true, opacity: 0.9 })));
    const q = new T.Mesh(new T.PlaneGeometry(half * 2, half * 2), new T.MeshBasicMaterial({ color: new T.Color(css('--paper') || '#2B2926'), transparent: true, opacity: 0.55, side: T.DoubleSide, depthWrite: false })); q.position.set(cx, cy, -0.05); add(q);
    inner.position.set(-cx, -(hi[2] + 0) / 2 + 0, cy); /* after the -90 degree turn: x stays, mm z becomes up, mm y becomes depth */
    inner.position.set(-cx, -(hi[2]) / 2, cy);
    st.rad = Math.max(10, Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) / 2 + 6); fit(); turn(-0.5, 0.45); need();
  }
  /* ---------- camera and interaction ---------- */
  const place = () => { cam.position.set(st.pan[0], st.pan[1], st.dist); cam.lookAt(st.pan[0], st.pan[1], 0); cam.near = Math.max(0.5, st.dist - st.rad * 3); cam.far = st.dist + st.rad * 20; cam.updateProjectionMatrix(); };
  function resize() { const w = host.clientWidth, h = host.clientHeight; if (!w || !h) return; ren.setSize(w, h, false); ren.domElement.style.width = w + 'px'; ren.domElement.style.height = h + 'px'; cam.aspect = w / h; place(); need(); }
  /* print preview uses a turntable: spin about the plate's vertical axis and tilt, never roll, so the plate always stays level */
  function turn(az, el) { st.az = az; st.el = Math.max(0, Math.min(Math.PI / 2, el)); grp.quaternion.setFromEuler(new T.Euler(st.el, st.az, 0, 'XYZ')); need(); }
  function fit() { st.pan = [0, 0]; const fov = cam.fov * Math.PI / 180, a = Math.min(cam.aspect, 1.6); st.dist = Math.max(8, st.rad * 1.15 / Math.tan(fov / 2) / Math.min(1, a)); if (st.mode === 'print') turn(-0.5, 0.45); else grp.quaternion.setFromEuler(new T.Euler(0.25, -0.5, 0)); place(); need(); }
  function view(name) { const e = { front: [0, 0, 0], top: [Math.PI / 2, 0, 0], side: [0, -Math.PI / 2, 0], iso: [0.45, -0.5, 0] }[name]; if (!e) return; if (st.mode === 'print') { const p = { front: [0, 0], top: [Math.PI / 2, 0], side: [0, -Math.PI / 2], iso: [0.45, -0.5] }[name]; turn(p[1], p[0]); } else grp.quaternion.setFromEuler(new T.Euler(e[0], e[1], e[2])); st.pan = [0, 0]; place(); need(); }
  const el = ren.domElement; let down = null;
  el.addEventListener('pointerdown', e => { down = { bx: e.clientX, by: e.clientY, pan: e.button === 2 || e.button === 1 || e.shiftKey || e.ctrlKey || e.metaKey || e.altKey }; el.setPointerCapture(e.pointerId); });
  el.addEventListener('pointermove', e => { if (!down) return; const dx = e.clientX - down.bx, dy = e.clientY - down.by; down.bx = e.clientX; down.by = e.clientY;
    if (down.pan) { const k = 2 * st.dist * Math.tan(cam.fov * Math.PI / 360) / host.clientHeight; st.pan[0] -= dx * k; st.pan[1] += dy * k; place(); }
    else if (st.mode === 'print') turn(st.az + dx * 0.008, st.el + dy * 0.008);
    else grp.quaternion.premultiply(new T.Quaternion().setFromEuler(new T.Euler(dy * 0.008, dx * 0.008, 0, 'YXZ'))).normalize(); need(); });
  el.addEventListener('pointerup', () => { down = null; }); el.addEventListener('contextmenu', e => e.preventDefault());
  el.addEventListener('wheel', e => { e.preventDefault(); st.dist = Math.max(4, Math.min(st.rad * 20, st.dist * Math.exp(e.deltaY * 0.0012))); place(); need(); }, { passive: false });
  el.addEventListener('dblclick', () => fit());
  function frame() { requestAnimationFrame(frame); if (st.spin && !down) { grp.rotateY(0.004); st.dirty = true; } if (!st.dirty) return; st.dirty = false; ren.render(scene, cam); }
  new ResizeObserver(resize).observe(host); resize(); frame();
  return { st, showPose, showPrint, fit, view, resize, need, clear, spin(v) { st.spin = v; }, png() { ren.render(scene, cam); return ren.domElement.toDataURL('image/png'); } };
}
root.PrintViewer = { create };
})(window);
