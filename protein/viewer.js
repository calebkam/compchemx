/* viewer.js: three.js viewer for CCX Protein (cartoon, backbone, lines, ligands, surface, residue picking). */
(function (root) {
'use strict';
const CPK = { C: 0x909090, N: 0x3050f8, O: 0xff2a2a, S: 0xffe030, P: 0xff8000, H: 0xffffff, Zn: 0x7d80b0, Fe: 0xe06633, Mg: 0x8aff00, Ca: 0x3dff00, Cl: 0x1ff01f, F: 0x90e050, Br: 0xa62929, I: 0x940094, Se: 0xffa100 };
const RC = { H: 0.31, C: 0.76, N: 0.71, O: 0.66, S: 1.05, P: 1.07, Se: 1.2, F: 0.57, Cl: 1.02, Br: 1.2, I: 1.39 };
const CHAIN = [[0.85, 0.47, 0.34], [0.35, 0.62, 0.9], [0.42, 0.8, 0.54], [0.93, 0.76, 0.3], [0.7, 0.5, 0.86], [0.35, 0.78, 0.8], [0.92, 0.5, 0.65], [0.62, 0.62, 0.62]];
const SSC = { H: [0.91, 0.4, 0.33], E: [0.95, 0.75, 0.25], C: [0.66, 0.67, 0.72] };
function create(host, THREE, PDB, Cartoon, Surface) {
  const T = THREE, scene = new T.Scene(), cam = new T.PerspectiveCamera(38, 1, 1, 2000);
  const ren = new T.WebGLRenderer({ antialias: true, alpha: true, preserveDrawingBuffer: true }); ren.setPixelRatio(Math.min(2, window.devicePixelRatio || 1)); host.appendChild(ren.domElement); ren.domElement.style.display = 'block';
  scene.add(new T.AmbientLight(0xffffff, 0.62)); const dl = new T.DirectionalLight(0xffffff, 0.85); dl.position.set(0.4, 0.8, 1); scene.add(dl); const dl2 = new T.DirectionalLight(0xffffff, 0.25); dl2.position.set(-1, -0.4, -0.6); scene.add(dl2);
  const grp = new T.Group(), inner = new T.Group(); grp.add(inner); scene.add(grp);
  const st = { model: null, rep: 'cartoon', color: 'ss', lig: true, surf: null, surfMode: 'hydro', surfOn: false, opacity: 0.9, sel: null, dist: 100, rad: 30, pan: [0, 0], center: [0, 0, 0], spin: false, dirty: true, onPick: null };
  let objs = [], dockObj = null, ovObj = null, surfObj = null, selObj = null, lblObj = null, labels = true;
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  const free = o => { o.traverse(x => { if (x.geometry) x.geometry.dispose(); if (x.material) { if (x.material.map) x.material.map.dispose(); x.material.dispose(); } }); };
  const need = () => { st.dirty = true; };
  /* ---------- colours ---------- */
  const confCol = b => b > 90 ? [0.05, 0.33, 0.8] : b > 70 ? [0.4, 0.75, 0.95] : b > 50 ? [0.98, 0.85, 0.22] : [0.98, 0.5, 0.2];
  const MOD = { same: [0.3, 0.55, 0.95], sim: [0.3, 0.8, 0.5], diff: [0.98, 0.6, 0.18], loop: [0.9, 0.3, 0.75] };
  const modelCol = q => MOD[q];
  const devCol = d => d === undefined ? [0.6, 0.6, 0.62] : d < 1 ? [0.2, 0.45, 0.95] : d < 2 ? [0.4, 0.75, 0.95] : d < 4 ? [0.95, 0.85, 0.25] : d < 8 ? [0.98, 0.55, 0.2] : [0.85, 0.2, 0.2];
  function colorOf(r) {
    const m = st.model, c = m.chains.find(x => x.residues.includes(r)) || m.chains[0];
    switch (st.color) {
      case 'chain': return CHAIN[Math.max(0, st.chainIds ? st.chainIds.indexOf(c.id) : m.chains.indexOf(c)) % CHAIN.length];
      case 'rainbow': { const i = c.residues.indexOf(r), t = i / Math.max(1, c.residues.length - 1), col = new T.Color().setHSL(0.66 * (1 - t), 0.75, 0.55); return [col.r, col.g, col.b]; }
      case 'hydro': return Surface.ramp(Surface.HYDRO, Math.max(-1, Math.min(1, (PDB.KD[r.aa] || 0) / 4.5)));
      case 'charge': return 'KR'.includes(r.aa) ? [0.25, 0.4, 0.92] : 'DE'.includes(r.aa) ? [0.9, 0.25, 0.25] : r.aa === 'H' ? [0.6, 0.72, 0.95] : [0.72, 0.72, 0.72];
      case 'model': return r.loop ? MOD.loop : r.same ? MOD.same : r.sim ? MOD.sim : r.same === undefined ? SSC[r.ss] || SSC.C : MOD.diff;
      case 'dev': return devCol(r.dev);
      case 'conf': return confCol(r.conf !== undefined ? r.conf : (r.at.CA.b || 0));
      case 'bfac': { const b = r.at.CA.b || 0, t = Math.max(0, Math.min(1, (b - 10) / 70)), col = new T.Color().setHSL(0.66 * (1 - t), 0.8, 0.5); return [col.r, col.g, col.b]; }
      default: return SSC[r.ss] || SSC.C;
    }
  }
  /* ---------- bonds ---------- */
  function bonds(atoms) {
    const cell = 2.2, H = new Map(), out = []; atoms.forEach((a, i) => { const k = Math.floor(a.x / cell) + ',' + Math.floor(a.y / cell) + ',' + Math.floor(a.z / cell); (H.get(k) || H.set(k, []).get(k)).push(i); });
    atoms.forEach((a, i) => { const cx = Math.floor(a.x / cell), cy = Math.floor(a.y / cell), cz = Math.floor(a.z / cell);
      for (let x = -1; x <= 1; x++) for (let y = -1; y <= 1; y++) for (let z = -1; z <= 1; z++) { const l = H.get((cx + x) + ',' + (cy + y) + ',' + (cz + z)); if (!l) continue;
        for (const j of l) { if (j <= i) continue; const b = atoms[j], lim = (RC[a.el] || 0.8) + (RC[b.el] || 0.8) + 0.4, d = Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z); if (d < lim && d > 0.4) { if (a.res && b.res && a.res !== b.res && !((a.n === 'C' && b.n === 'N') || (a.n === 'N' && b.n === 'C') || (a.n === 'SG' && b.n === 'SG'))) continue; out.push([i, j]); } } } });
    return out;
  }
  function stickMesh(atoms, colorFn, r) {
    const g = new T.Group(), bd = bonds(atoms), mat = new T.MeshPhongMaterial({ color: 0xffffff, vertexColors: false }), up = new T.Vector3(0, 1, 0);
    const geo = new T.CylinderGeometry(r, r, 1, 8, 1, true), sph = new T.SphereGeometry(r * 1.25, 10, 8);
    for (const [i, j] of bd) { const a = atoms[i], b = atoms[j], A = new T.Vector3(a.x, a.y, a.z), B = new T.Vector3(b.x, b.y, b.z), mid = A.clone().add(B).multiplyScalar(0.5);
      for (const [p, q, at] of [[A, mid, a], [mid, B, b]]) { const m = new T.Mesh(geo, new T.MeshPhongMaterial({ color: colorFn(at) })), d = q.clone().sub(p); m.position.copy(p.clone().add(q).multiplyScalar(0.5)); m.scale.set(1, d.length(), 1); m.quaternion.setFromUnitVectors(up, d.normalize()); g.add(m); } }
    for (const a of atoms) { if (a.cnt) continue; const m = new T.Mesh(sph, new T.MeshPhongMaterial({ color: colorFn(a) })); m.position.set(a.x, a.y, a.z); g.add(m); }
    return g;
  }
  const atomCol = (a, carbon) => a.el === 'C' ? carbon : (CPK[a.el] || 0xcc66cc);
  /* ---------- scene build ---------- */
  function clear() { for (const o of objs) { inner.remove(o); free(o); } objs = []; }
  function rebuild() {
    clear(); const m = st.model; if (!m) { need(); return; }
    const c = st.center, off = new T.Vector3(-c[0], -c[1], -c[2]); inner.position.copy(off);
    const add = o => { inner.add(o); objs.push(o); };
    if (st.rep === 'cartoon') {
      const g = Cartoon.build(m, colorOf), geo = new T.BufferGeometry(); geo.setAttribute('position', new T.BufferAttribute(g.pos, 3)); geo.setAttribute('normal', new T.BufferAttribute(g.nor, 3)); geo.setAttribute('color', new T.BufferAttribute(g.col, 3)); geo.setIndex(new T.BufferAttribute(g.idx, 1));
      add(new T.Mesh(geo, new T.MeshPhongMaterial({ vertexColors: true, shininess: 40, side: T.DoubleSide })));
    } else if (st.rep === 'trace') {
      const pts = [], cols = []; for (const run of Cartoon.runs(m)) for (let i = 0; i < run.length - 1; i++) { const a = run[i].at.CA, b = run[i + 1].at.CA, ca = colorOf(run[i]), cb = colorOf(run[i + 1]); pts.push(a.x, a.y, a.z, b.x, b.y, b.z); cols.push(...ca, ...cb); }
      const geo = new T.BufferGeometry(); geo.setAttribute('position', new T.Float32BufferAttribute(pts, 3)); geo.setAttribute('color', new T.Float32BufferAttribute(cols, 3)); add(new T.LineSegments(geo, new T.LineBasicMaterial({ vertexColors: true })));
      const sph = new T.SphereGeometry(0.28, 8, 6); for (const run of Cartoon.runs(m)) for (const r of run) { const mm = new T.Mesh(sph, new T.MeshPhongMaterial({ color: new T.Color(...colorOf(r)) })); mm.position.set(r.at.CA.x, r.at.CA.y, r.at.CA.z); add(mm); }
    } else if (st.rep === 'lines') {
      const atoms = []; m.chains.forEach(ch => ch.residues.forEach(r => { const col = colorOf(r); r.atoms.forEach(a => { if (a.el !== 'H') atoms.push({ x: a.x, y: a.y, z: a.z, el: a.el, n: a.n, res: r, col }); }); }));
      const bd = bonds(atoms), pts = [], cols = []; for (const [i, j] of bd) { const a = atoms[i], b = atoms[j]; pts.push(a.x, a.y, a.z, b.x, b.y, b.z); for (const q of [a, b]) { const cc = q.el === 'C' ? q.col : new T.Color(CPK[q.el] || 0xcc66cc).toArray(); cols.push(...cc); } }
      const geo = new T.BufferGeometry(); geo.setAttribute('position', new T.Float32BufferAttribute(pts, 3)); geo.setAttribute('color', new T.Float32BufferAttribute(cols, 3)); add(new T.LineSegments(geo, new T.LineBasicMaterial({ vertexColors: true })));
    }
    if (st.lig && m.hets && m.hets.length) for (const h of m.hets) { const atoms = h.atoms.filter(a => a.el !== 'H').map(a => ({ x: a.x, y: a.y, z: a.z, el: a.el, n: a.n })); if (!atoms.length) continue; add(stickMesh(atoms, a => atomCol(a, 0x4fd2c8), 0.17)); }
    /* disulfides */
    if (st.rep !== 'lines') for (const [a, b] of (st.ss || [])) { const A = a.at.SG, B = b.at.SG, g = stickMesh([{ x: A.x, y: A.y, z: A.z, el: 'S' }, { x: B.x, y: B.y, z: B.z, el: 'S' }], () => 0xffe030, 0.14); add(g); }
    updateSel(); applySurface(); need();
  }
  function updateSel() {
    if (selObj) { inner.remove(selObj); free(selObj); selObj = null; } if (lblObj) { inner.remove(lblObj); free(lblObj); lblObj = null; }
    const r = st.sel; if (!r || !st.model) return;
    const atoms = r.atoms.filter(a => a.el !== 'H').map(a => ({ x: a.x, y: a.y, z: a.z, el: a.el, n: a.n, res: r })); selObj = stickMesh(atoms, a => atomCol(a, new T.Color(css('--accent') || '#D97757').getHex()), 0.2); inner.add(selObj);
    if (labels) { const c = document.createElement('canvas'), x = c.getContext('2d'); c.width = 256; c.height = 80; x.font = '600 38px IBM Plex Sans, system-ui, sans-serif'; x.textAlign = 'center'; x.lineWidth = 8; x.strokeStyle = '#111'; x.fillStyle = '#fff'; const t = r.name + ' ' + r.num + (r.chain ? ' ' + r.chain : ''); x.strokeText(t, 128, 52); x.fillText(t, 128, 52);
      lblObj = new T.Sprite(new T.SpriteMaterial({ map: new T.CanvasTexture(c), depthTest: false, transparent: true })); lblObj.scale.set(10, 3.1, 1); lblObj.position.set(r.at.CA.x, r.at.CA.y + 2.4, r.at.CA.z); lblObj.renderOrder = 10; inner.add(lblObj); }
    need();
  }
  function applySurface() {
    if (surfObj) { inner.remove(surfObj); free(surfObj); surfObj = null; } if (!st.surfOn || !st.surf) { need(); return; }
    const s = st.surf, col = st.surfMode === 'elec' ? s.elec : st.surfMode === 'hydro' ? s.hydro : null, geo = new T.BufferGeometry();
    geo.setAttribute('position', new T.BufferAttribute(s.pos, 3)); geo.setAttribute('normal', new T.BufferAttribute(s.nor, 3));
    const plain = new Float32Array(s.nV * 3).fill(0.78); geo.setAttribute('color', new T.BufferAttribute(col || plain, 3)); geo.setIndex(new T.BufferAttribute(s.idx, 1));
    surfObj = new T.Mesh(geo, new T.MeshPhongMaterial({ vertexColors: true, shininess: 25, transparent: st.opacity < 0.99, opacity: st.opacity, side: T.DoubleSide, depthWrite: st.opacity > 0.6 })); inner.add(surfObj); need();
  }
  /* ---------- camera and interaction ---------- */
  const place = () => { cam.position.set(st.pan[0], st.pan[1], st.dist); cam.lookAt(st.pan[0], st.pan[1], 0); cam.near = Math.max(1, st.dist - st.rad * 2); cam.far = st.dist + st.rad * 3; cam.updateProjectionMatrix(); };
  function resize() { const w = host.clientWidth, h = host.clientHeight; if (!w || !h) return; ren.setSize(w, h, false); ren.domElement.style.width = w + 'px'; ren.domElement.style.height = h + 'px'; cam.aspect = w / h; place(); need(); }
  function fit() { st.pan = [0, 0]; const fov = cam.fov * Math.PI / 180, a = Math.min(cam.aspect, 1.6); st.dist = Math.max(30, st.rad * 1.05 / Math.tan(fov / 2) / Math.min(1, a)); grp.quaternion.set(0, 0, 0, 1); grp.quaternion.setFromEuler(new T.Euler(0.25, -0.5, 0)); place(); need(); }
  function load(model, geom) {
    st.model = model; st.sel = null; st.surf = null; st.ss = geom ? geom.ss : []; st.center = geom ? geom.center : [0, 0, 0]; st.rad = geom ? Math.max(10, geom.dmax / 2 + 3) : 30; rebuild(); fit();
  }
  const el = ren.domElement; let down = null;
  el.addEventListener('pointerdown', e => { down = { x: e.clientX, y: e.clientY, bx: e.clientX, by: e.clientY, pan: e.button === 2 || e.button === 1 || e.shiftKey, moved: 0 }; el.setPointerCapture(e.pointerId); });
  el.addEventListener('pointermove', e => { if (!down) return; const dx = e.clientX - down.bx, dy = e.clientY - down.by; down.bx = e.clientX; down.by = e.clientY; down.moved += Math.abs(dx) + Math.abs(dy);
    if (down.pan) { const k = 2 * st.dist * Math.tan(cam.fov * Math.PI / 360) / host.clientHeight; st.pan[0] -= dx * k; st.pan[1] += dy * k; place(); }
    else { const q = new T.Quaternion().setFromEuler(new T.Euler(dy * 0.008, dx * 0.008, 0, 'YXZ')); grp.quaternion.premultiply(q).normalize(); } need(); });
  el.addEventListener('pointerup', e => { const d = down; down = null; if (d && d.moved < 4 && !d.pan) pick(e); });
  el.addEventListener('contextmenu', e => e.preventDefault());
  el.addEventListener('wheel', e => { e.preventDefault(); st.dist = Math.max(8, Math.min(st.rad * 14, st.dist * Math.exp(e.deltaY * 0.0012))); place(); need(); }, { passive: false });
  el.addEventListener('dblclick', () => fit());
  function pick(e) {
    if (!st.model) return; const rc = el.getBoundingClientRect(), x = e.clientX - rc.left, y = e.clientY - rc.top; let best = null, bd = 16 * 16;
    grp.updateMatrixWorld(true); inner.updateMatrixWorld(true); cam.updateMatrixWorld(true); const v = new T.Vector3();
    for (const c of st.model.chains) for (const r of c.residues) { const a = r.at.CA; v.set(a.x, a.y, a.z).applyMatrix4(inner.matrixWorld).project(cam); if (v.z > 1) continue; const sx = (v.x + 1) / 2 * rc.width, sy = (1 - v.y) / 2 * rc.height, d = (sx - x) ** 2 + (sy - y) ** 2; if (d < bd) { bd = d; best = r; } }
    st.sel = best === st.sel ? null : best; updateSel(); if (st.onPick) st.onPick(st.sel);
  }
  function frame() { requestAnimationFrame(frame); if (st.spin && !down) { grp.rotateY(0.004); st.dirty = true; } if (!st.dirty) return; st.dirty = false; ren.render(scene, cam); }
  new ResizeObserver(resize).observe(host); resize(); frame();
  return {
    st, load, rebuild, fit, resize, need, updateSel, applySurface,
    set(k, v) { st[k] = v; if (k === 'surfOn' || k === 'surfMode' || k === 'opacity') { if (k === 'opacity' && surfObj) { surfObj.material.opacity = v; surfObj.material.transparent = v < 0.99; surfObj.material.needsUpdate = true; need(); } else applySurface(); } else rebuild(); },
    select(r) { st.sel = r; updateSel(); if (r) { const a = r.at.CA; /* centre on the residue */ const c = st.center, p = new T.Vector3(a.x - c[0], a.y - c[1], a.z - c[2]).applyQuaternion(grp.quaternion); st.pan = [p.x, p.y]; place(); } need(); },
    setDocked(items) { if (dockObj) { inner.remove(dockObj); free(dockObj); dockObj = null; } const vis = (items || []).filter(i => i.show);
      if (vis.length) { const g = new T.Group(); for (const it of vis) g.add(stickMesh(it.atoms.filter(a => a.el !== 'H'), a => atomCol(a, it.color), 0.21)); dockObj = g; const c = st.center; inner.position.set(-c[0], -c[1], -c[2]); inner.add(g); } need(); },
    setSurface(s) { st.surf = s; applySurface(); }, spin(v) { st.spin = v; },
    modelCol, confCol, devCol,
    setOverlay(runs) { if (ovObj) { inner.remove(ovObj); free(ovObj); ovObj = null; } if (runs && runs.length) { const g = new T.Group(), geo = new T.CylinderGeometry(0.2, 0.2, 1, 6, 1, true), sph = new T.SphereGeometry(0.2, 6, 5), mat = new T.MeshPhongMaterial({ color: 0xe8e8e8, shininess: 20 }), up = new T.Vector3(0, 1, 0);
        for (const run of runs) for (let i = 0; i < run.length - 1; i++) { const A = new T.Vector3(...run[i]), B = new T.Vector3(...run[i + 1]), d = B.clone().sub(A), m = new T.Mesh(geo, mat); m.position.copy(A.clone().add(B).multiplyScalar(0.5)); m.scale.set(1, d.length(), 1); m.quaternion.setFromUnitVectors(up, d.normalize()); g.add(m); const s2 = new T.Mesh(sph, mat); s2.position.copy(A); g.add(s2); }
        ovObj = g; inner.add(g); } need(); },
    png() { ren.render(scene, cam); return ren.domElement.toDataURL('image/png'); }, colorOf,
  };
}
root.ProteinViewer = { create };
})(window);
