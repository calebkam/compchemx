/* model.js: turn a ligand (any pose) into a to-scale, printable ball-and-stick model.
   Positions are only ever scaled, translated and rigidly rotated, so the pose is kept exactly:
   x_print = R * s * (x - centre) + t, and that transform is reported. Units after layout are millimetres (scale = mm per Angstrom). */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(require('./ligand.js')); else root.PrintModel = factory(root.Ligand); })(typeof self !== 'undefined' ? self : this, function (Ligand) {
'use strict';
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]], add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], len = a => Math.hypot(a[0], a[1], a[2]);
const norm = a => { const l = len(a) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
const mv = (R, p) => [R[0][0] * p[0] + R[0][1] * p[1] + R[0][2] * p[2], R[1][0] * p[0] + R[1][1] * p[1] + R[1][2] * p[2], R[2][0] * p[0] + R[2][1] * p[1] + R[2][2] * p[2]];
const I3 = () => [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const mm3 = (A, B) => A.map((r, i) => [0, 1, 2].map(j => r[0] * B[0][j] + r[1] * B[1][j] + r[2] * B[2][j]));
/* printer profiles (millimetres) */
const PROFILES = {
  fdm04: { name: 'FDM printer, 0.4 mm nozzle', minStick: 2.0, minBall: 1.5, overhang: 45, bed: [220, 220, 250], supportD: 2.0, plate: 1.2, flat: 0.8, clear: 0.2 },
  fdm06: { name: 'FDM printer, 0.6 mm nozzle', minStick: 3.0, minBall: 2.0, overhang: 45, bed: [250, 250, 300], supportD: 2.4, plate: 1.8, flat: 1.0, clear: 0.25 },
  resin: { name: 'Resin printer (SLA, MSLA)', minStick: 1.0, minBall: 0.8, overhang: 30, bed: [120, 68, 150], supportD: 0.8, plate: 1.0, flat: 0.5, clear: 0.1 },
  sls: { name: 'Powder printer (SLS, MJF)', minStick: 1.5, minBall: 1.0, overhang: 90, bed: [200, 200, 250], supportD: 1.0, plate: 1.0, flat: 0.0, clear: 0.25 }
};
const DEFAULTS = { scale: 10, ballFrac: 0.3, stickD: null, hydrogens: false, bridge: true, orient: 'pose', up: null, plate: false, supports: true, flat: true, fillet: 0.4, profile: 'fdm04', style: 'single', scheme: 'molymod', custom: {}, singleCol: 0x9a9a9a, stickCol: null, clearance: null, kitLayout: 'assembled' };
/* colour schemes: element -> 0xRRGGBB. 'molymod' is the classic model-kit palette, 'jmol' the usual CPK/Jmol colours, 'single' one colour for everything. Per-element overrides go in opt.custom. */
const MOLYMOD = { H: 0xf4f4f4, C: 0x2a2a2a, N: 0x2f5fd0, O: 0xd62828, F: 0x7ddc7d, Cl: 0x2fa84f, Br: 0x8b2f1f, I: 0x7a2fb5, S: 0xf2d21b, P: 0xf28c1b, B: 0xe8b090, Si: 0xb8a070, Na: 0xab5cf2, K: 0x8f40d4, Mg: 0x2e8b3a, Ca: 0x3d9a3d, Fe: 0xb85a28, Zn: 0x7d80b0, Cu: 0xc88033, Se: 0xe89b30 };
const SCHEMES = { molymod: 'Classic kit: black C, white H, red O, blue N', jmol: 'Jmol / CPK: grey C', single: 'One colour' };
function colorFor(el, o) { o = o || {}; if (o.custom && o.custom[el] !== undefined && o.custom[el] !== null) return o.custom[el]; const sc = o.scheme || 'molymod'; if (sc === 'single') return o.singleCol !== undefined ? o.singleCol : 0x9a9a9a; if (sc === 'jmol') return Ligand.info(el)[3]; return MOLYMOD[el] !== undefined ? MOLYMOD[el] : Ligand.info(el)[3]; }
/* ---------- layout: atoms to balls, bonds to sticks ---------- */
function layout(lig, opt) {
  const o = Object.assign({}, DEFAULTS, opt), P = Object.assign({}, PROFILES[o.profile] || PROFILES.fdm04, o.custom || {});
  const keep = []; lig.atoms.forEach((a, i) => { if (o.hydrogens || a.el !== 'H') keep.push(i); });
  const idx = new Map(keep.map((i, k) => [i, k])), origin = o.origin || [0, 0, 0], s = o.scale;
  const atoms = keep.map(i => { const a = lig.atoms[i], inf = Ligand.info(a.el); return { src: i, el: a.el, name: a.name || '', p: [(a.x - origin[0]) * s, (a.y - origin[1]) * s, (a.z - origin[2]) * s], r: Math.max(0.05, inf[2] * o.ballFrac * s), col: colorFor(a.el, o) }; });
  let bonds = []; for (const [i, j] of lig.bonds) if (idx.has(i) && idx.has(j)) bonds.push([idx.get(i), idx.get(j)]);
  const comps = Ligand.components(atoms.length, bonds); let bridges = [];
  if (comps.length > 1 && o.bridge) bridges = bridgeFragments(atoms, comps);
  const stickD = o.stickD || Math.max(P.minStick, 0.3 * s), rs = stickD / 2;
  const sticks = bonds.map(([a, b]) => ({ a, b, r: rs, bridge: false })).concat(bridges.map(([a, b]) => ({ a, b, r: rs, bridge: true })));
  /* a stick can never be fatter than its smaller ball: clamp (reported in the checks) */
  let clamped = 0; for (const st of sticks) { const lim = 0.8 * Math.min(atoms[st.a].r, atoms[st.b].r); if (st.r > lim) { st.r = lim; clamped++; } }
  return { atoms, sticks, bonds, bridges, fragments: comps, o, P, scale: s, origin, stickD, clamped, up: [0, 0, 1] };
}
function bridgeFragments(atoms, comps) {
  const edges = []; for (let i = 0; i < comps.length; i++) for (let j = i + 1; j < comps.length; j++) { let best = null; for (const a of comps[i]) for (const b of comps[j]) { const d = len(sub(atoms[a].p, atoms[b].p)); if (!best || d < best.d) best = { d, a, b, i, j }; } edges.push(best); }
  edges.sort((x, y) => x.d - y.d); const par = comps.map((_, i) => i), find = x => par[x] === x ? x : (par[x] = find(par[x])), out = [];
  for (const e of edges) { const a = find(e.i), b = find(e.j); if (a !== b) { par[a] = b; out.push([e.a, e.b]); } }
  return out;
}
/* ---------- orientation: a rigid rotation only ---------- */
function rotFromTo(u, v) { /* rotation taking unit vector u to unit vector v */
  u = norm(u); v = norm(v); const c = dot(u, v); if (c > 1 - 1e-12) return I3();
  if (c < -1 + 1e-12) { const ax = Math.abs(u[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0], w = norm(cross(u, ax)); return [[2 * w[0] * w[0] - 1, 2 * w[0] * w[1], 2 * w[0] * w[2]], [2 * w[1] * w[0], 2 * w[1] * w[1] - 1, 2 * w[1] * w[2]], [2 * w[2] * w[0], 2 * w[2] * w[1], 2 * w[2] * w[2] - 1]]; }
  const k = cross(u, v), f = 1 / (1 + c);
  return [[c + f * k[0] * k[0], f * k[0] * k[1] - k[2], f * k[0] * k[2] + k[1]], [f * k[0] * k[1] + k[2], c + f * k[1] * k[1], f * k[1] * k[2] - k[0]], [f * k[0] * k[2] - k[1], f * k[1] * k[2] + k[0], c + f * k[2] * k[2]]];
}
const fib = n => { const out = [], g = Math.PI * (3 - Math.sqrt(5)); for (let i = 0; i < n; i++) { const y = 1 - 2 * (i + 0.5) / n, r = Math.sqrt(1 - y * y), t = g * i; out.push([Math.cos(t) * r, y, Math.sin(t) * r]); } return out; };
/* surface samples (point, outward normal, area) of balls and sticks that are not buried inside other balls */
function samples(L) {
  const out = [], A = L.atoms, N = 48, dirs = fib(N);
  A.forEach((a, i) => { const w = 4 * Math.PI * a.r * a.r / N; for (const d of dirs) { const p = [a.p[0] + d[0] * a.r, a.p[1] + d[1] * a.r, a.p[2] + d[2] * a.r]; let buried = false; for (let j = 0; j < A.length && !buried; j++) { if (j !== i && len(sub(p, A[j].p)) < A[j].r - 1e-6) buried = true; } if (!buried) { for (const st of L.sticks) { if (st.a !== i && st.b !== i) continue; const o = A[st.a === i ? st.b : st.a], ax = norm(sub(o.p, a.p)); if (dot(d, ax) > Math.sqrt(Math.max(0, 1 - (st.r / a.r) ** 2))) { buried = true; break; } } } if (!buried) out.push({ p, n: d, w, atom: i }); } });
  for (const st of L.sticks) { const a = A[st.a], b = A[st.b], ax = sub(b.p, a.p), l = len(ax); if (l < 1e-6) continue; const u = norm(ax), t = Math.abs(u[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0], e1 = norm(cross(u, t)), e2 = cross(u, e1), nL = Math.max(2, Math.round(l / (st.r * 2))), nR = 8;
    for (let k = 0; k < nL; k++) { const f = (k + 0.5) / nL, c = add(a.p, mul(ax, f)); if (len(sub(c, a.p)) < a.r || len(sub(c, b.p)) < b.r) continue; for (let m = 0; m < nR; m++) { const ang = m / nR * 2 * Math.PI, n = add(mul(e1, Math.cos(ang)), mul(e2, Math.sin(ang))); out.push({ p: add(c, mul(n, st.r)), n, w: 2 * Math.PI * st.r * (l / nL) / nR, atom: -1 }); } } }
  return out;
}
function lowest(L, u) { let z = Infinity; for (const a of L.atoms) z = Math.min(z, dot(a.p, u) - a.r); return z; }
function scoreUp(L, S, u, ov, zmin) {
  /* overhang area (faces that point down more steeply than the printer allows) and bed contact stability */
  const lim = -Math.sin((90 - Math.min(89, ov)) * Math.PI / 180) * 0 - Math.cos((ov) * Math.PI / 180) * 0; void lim;
  const th = -Math.sin(ov * Math.PI / 180); let area = 0;
  if (ov < 89) for (const s of S) { if (dot(s.n, u) < th && dot(s.p, u) - zmin > 0.5) area += s.w; }
  const con = []; let com = [0, 0], mass = 0;
  L.atoms.forEach(a => { const m = a.r ** 3; com[0] += m * (a.p[0]); mass += m; });
  /* centre of mass in the plane perpendicular to u */
  const e1 = Math.abs(u[0]) < 0.9 ? norm(cross(u, [1, 0, 0])) : norm(cross(u, [0, 1, 0])), e2 = cross(u, e1); com = [0, 0]; mass = 0;
  for (const a of L.atoms) { const m = a.r ** 3; com[0] += m * dot(a.p, e1); com[1] += m * dot(a.p, e2); mass += m; } com = [com[0] / mass, com[1] / mass];
  for (const a of L.atoms) if (dot(a.p, u) - a.r - zmin < 0.6) con.push([dot(a.p, e1), dot(a.p, e2)]);
  return { area, stable: insideHull(con, com), nContact: con.length };
}
function insideHull(pts, c) {
  if (pts.length < 3) return false; const h = hull2(pts); if (h.length < 3) return false;
  for (let i = 0; i < h.length; i++) { const a = h[i], b = h[(i + 1) % h.length]; if ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) < -1e-9) return false; } return true;
}
function hull2(P) {
  const p = P.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]), cr = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]), lo = [], up = [];
  for (const q of p) { while (lo.length >= 2 && cr(lo[lo.length - 2], lo[lo.length - 1], q) <= 1e-12) lo.pop(); lo.push(q); }
  for (const q of p.slice().reverse()) { while (up.length >= 2 && cr(up[up.length - 2], up[up.length - 1], q) <= 1e-12) up.pop(); up.push(q); }
  lo.pop(); up.pop(); return lo.concat(up);
}
/* Every stable way to stand the model on a flat bed is a tangent plane that touches three balls with all the others above it
   (a facet of the convex hull of the balls) and has the centre of mass above the triangle those three balls make. */
function facets(L) {
  const A = L.atoms, n = A.length, out = [], seen = new Set(); if (n < 3) return out;
  let com = [0, 0, 0], mass = 0; for (const a of A) { const m = a.r ** 3; com = add(com, mul(a.p, m)); mass += m; } com = mul(com, 1 / mass);
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = j + 1; k < n; k++) {
    const ci = A[i].p, a = sub(ci, A[j].p), b = sub(ci, A[k].p), p = A[i].r - A[j].r, q = A[i].r - A[k].r, aa = dot(a, a), ab = dot(a, b), bb = dot(b, b), det = aa * bb - ab * ab; if (Math.abs(det) < 1e-9) continue;
    const al = (p * bb - q * ab) / det, be = (q * aa - p * ab) / det, u0 = add(mul(a, al), mul(b, be)), l0 = dot(u0, u0); if (l0 > 1) continue;
    const m = norm(cross(a, b)), lam = Math.sqrt(Math.max(0, 1 - l0));
    for (const sg of [1, -1]) {
      const u = add(u0, mul(m, sg * lam)), d = dot(u, ci) - A[i].r; let ok = true;
      for (let t = 0; t < n && ok; t++) if (dot(u, A[t].p) - A[t].r < d - 1e-6) ok = false; if (!ok) continue;
      const key = u.map(v => Math.round(v * 1e4)).join(','); if (seen.has(key)) continue; seen.add(key);
      /* centre of mass above the contact triangle */
      const e1 = Math.abs(u[0]) < 0.9 ? norm(cross(u, [1, 0, 0])) : norm(cross(u, [0, 1, 0])), e2 = cross(u, e1), pr = v => [dot(v, e1), dot(v, e2)], tri = [pr(A[i].p), pr(A[j].p), pr(A[k].p)], c2 = pr(com);
      const cr = (o, p1, p2) => (p1[0] - o[0]) * (p2[1] - o[1]) - (p1[1] - o[1]) * (p2[0] - o[0]), d1 = cr(tri[0], tri[1], c2), d2 = cr(tri[1], tri[2], c2), d3 = cr(tri[2], tri[0], c2);
      out.push({ u, stable: (d1 >= 0 && d2 >= 0 && d3 >= 0) || (d1 <= 0 && d2 <= 0 && d3 <= 0) });
    }
  }
  return out;
}
function chooseOrientation(L, mode, up) {
  const ov = L.P.overhang;
  if (mode === 'pose') return { R: I3(), mode, why: 'The pose is printed as it sits in the structure (z up).' };
  if (mode === 'up' && up) return { R: rotFromTo(up, [0, 0, 1]), mode, why: 'Your chosen up direction.' };
  const S = samples(L), fc = facets(L), plate = !!L.o.plate;
  const cands = fc.filter(f => f.stable || plate).map(f => ({ u: f.u, stable: true, facet: true })); if (plate || !cands.length) fib(300).forEach(u => cands.push({ u, stable: plate, facet: false }));
  let best = null, ref = null;
  for (const c of cands) { const sc = scoreUp(L, S, c.u, ov, lowest(L, c.u)), ang = Math.acos(Math.max(-1, Math.min(1, c.u[2]))), cost = (c.stable ? 0 : 1e6) + sc.area + 0.02 * ang; if (!best || cost < best.cost) best = { u: c.u, sc, cost, stable: c.stable }; }
  const poseSc = scoreUp(L, S, [0, 0, 1], ov, lowest(L, [0, 0, 1]));
  return { R: rotFromTo(best.u, [0, 0, 1]), mode, up: best.u, why: best.stable ? (plate ? 'Orientation with the least overhanging surface (the base plate holds it).' : 'Rests on three balls with the least overhanging surface.') : 'No stable resting orientation was found, so a base plate is advised.', stable: best.stable, overhangArea: best.sc.area, poseOverhang: poseSc.area, facets: fc.filter(f => f.stable).length };
}
function applyRotation(L, R) { for (const a of L.atoms) a.p = mv(R, a.p); L.R = R; }
/* ---------- supports and base ---------- */
function bedPlacement(L) {
  const o = L.o, P = L.P; let zmin = Infinity, xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
  for (const a of L.atoms) { zmin = Math.min(zmin, a.p[2] - a.r); xmin = Math.min(xmin, a.p[0] - a.r); xmax = Math.max(xmax, a.p[0] + a.r); ymin = Math.min(ymin, a.p[1] - a.r); ymax = Math.max(ymax, a.p[1] + a.r); }
  const cx = (xmin + xmax) / 2, cy = (ymin + ymax) / 2, plate = o.plate ? P.plate : 0, sink = !o.plate && o.flat ? P.flat : 0, lift = plate ? plate - 0.3 : -sink;
  const t = [-cx, -cy, -zmin + lift];
  for (const a of L.atoms) a.p = add(a.p, t); L.t = t; L.bedZ = plate; L.sink = sink;
  return t;
}
function planSupports(L) {
  const o = L.o, P = L.P, out = []; if (!o.supports || P.overhang >= 89) return out;
  const A = L.atoms, S = samples(L), up = [0, 0, 1], floor = L.bedZ || 0, th = -Math.sin(P.overhang * Math.PI / 180), rp = P.supportD / 2, tip = Math.max(0.5, rp * 0.4);
  /* a ball is already carried by its own stick when it is bonded to a lower atom along a steep enough bond */
  const nb = A.map(() => []); for (const st of L.sticks) { nb[st.a].push(st.b); nb[st.b].push(st.a); }
  const carried = A.map((a, i) => nb[i].some(j => { const d = sub(a.p, A[j].p), l = len(d); return l > 1e-6 && d[2] > 0.3 * a.r && Math.acos(Math.min(1, d[2] / l)) * 180 / Math.PI <= P.overhang + 1e-6; }));
  const per = new Map(); for (const s of S) { if (s.atom < 0 || carried[s.atom]) continue; if (dot(s.n, up) >= th) continue; if (s.p[2] - floor < 0.8) continue; const c = per.get(s.atom); if (!c || s.p[2] < c.p[2]) per.set(s.atom, s); }
  for (const s of per.values()) {
    /* drop straight down from the contact point until something solid is hit */
    let hitZ = floor, p = s.p;
    for (let z = p[2] - 0.3; z > floor; z -= 0.4) { const q = [p[0], p[1], z]; let hit = false; for (let j = 0; j < A.length && !hit; j++) if (len(sub(q, A[j].p)) < A[j].r + 0.2 && j !== s.atom) hit = true; if (!hit) for (const st of L.sticks) { const a = A[st.a].p, b = A[st.b].p, ab = sub(b, a), t = Math.max(0, Math.min(1, dot(sub(q, a), ab) / (dot(ab, ab) || 1))); if (len(sub(q, add(a, mul(ab, t)))) < st.r + 0.2) { hit = true; break; } } if (hit) { hitZ = z; break; } }
    const top = p[2] - 0.05, bottom = hitZ + (hitZ > floor ? 0.2 : 0); if (top - bottom < (hitZ > floor ? 4 : 1.5)) continue;
    out.push({ x: p[0], y: p[1], top, bottom, rp, tip, onSolid: hitZ > floor });
  }
  return out;
}
/* ---------- checks ---------- */
function runChecks(L, orientInfo, supports) {
  const P = L.P, o = L.o, list = [], add_ = (id, level, title, detail, fix) => list.push({ id, level, title, detail, fix: fix || null });
  const dims = bbox(L), n = L.atoms.length;
  if (!n) { add_('empty', 'fail', 'No atoms to print', 'Every atom was hidden. Turn hydrogens on or choose a different ligand.'); return list; }
  if (L.fragments.length > 1) add_('frag', o.bridge ? 'warn' : 'fail', L.fragments.length + ' separate pieces', o.bridge ? 'The ligand has ' + L.fragments.length + ' unconnected fragments (for example a bond missing from the file). ' + L.bridges.length + ' thin bridge stick(s) were added so it prints as one piece. They are drawn grey and are not bonds.' : 'The ligand has ' + L.fragments.length + ' unconnected fragments, which would print as loose parts. Turn on "Join separate pieces with bridges".', o.bridge ? null : 'bridge'); else add_('frag', 'ok', 'One connected piece', 'Every atom is joined to the rest by a stick, so it prints as one part.');
  const sd = L.stickD, minS = P.minStick;
  if (L.stickD < minS - 1e-9) add_('stick', 'fail', 'Sticks too thin', 'Stick diameter is ' + sd.toFixed(2) + ' mm; this printer needs at least ' + minS + ' mm.', 'stick'); else add_('stick', 'ok', 'Stick diameter ' + sd.toFixed(1) + ' mm', 'At least the ' + minS + ' mm this printer can hold.');
  const rsMin = Math.min(...L.sticks.map(s => s.r), Infinity), eff = rsMin * 2;
  if (L.sticks.length && eff < minS - 1e-9) add_('stickEff', 'fail', 'Sticks thinner than the printer allows', 'A stick is limited to 80% of its smaller ball, so the thinnest printed stick is ' + eff.toFixed(2) + ' mm (limit ' + minS + ' mm). Increase the scale or the ball size.', 'scale');
  else if (L.clamped) add_('clamp', 'warn', L.clamped + ' stick(s) narrowed to fit their ball', 'The stick diameter was reduced so no stick is fatter than the ball it joins.');
  const smallest = L.atoms.reduce((m, a) => a.r < m.r ? a : m, L.atoms[0]);
  if (smallest.r * 2 < P.minBall) add_('ball', 'fail', 'Smallest ball too small', smallest.el + ' ball is ' + (smallest.r * 2).toFixed(2) + ' mm across (needs ' + P.minBall + ' mm or more). Increase the scale or ball size.', 'scale'); else add_('ball', 'ok', 'Smallest ball ' + (smallest.r * 2).toFixed(1) + ' mm', smallest.el + ' is the smallest atom, comfortably above the ' + P.minBall + ' mm minimum.');
  let overl = 0, worst = 0, longest = 0; for (const s of L.sticks) { if (s.bridge) continue; const a = L.atoms[s.a], b = L.atoms[s.b], d = len(sub(a.p, b.p)), vis = d - a.r - b.r; if (vis < 0) { overl++; worst = Math.max(worst, -vis / Math.min(a.r, b.r)); } longest = Math.max(longest, vis / (s.r * 2)); }
  if (overl && worst > 0.9) add_('overlap', 'warn', overl + ' bond(s) with merged balls', 'Neighbouring balls overlap deeply, so the stick is hidden and detail is lost. Lower the ball size.', 'ball'); else if (overl) add_('overlap', 'ok', 'Balls touch at ' + overl + ' bond(s)', 'Shallow overlap: the ball joins are solid.');
  if (longest > 8) add_('slender', 'warn', 'Long thin sticks', 'The longest visible stick is ' + longest.toFixed(0) + ' times its diameter and may snap when handled. Use a thicker stick or a smaller scale.', 'stick'); 
  const bed = P.bed, fits = dims.x <= bed[0] && dims.y <= bed[1] && dims.z <= bed[2];
  if (!fits) add_('size', 'fail', 'Larger than the build volume', 'Model is ' + dims.x.toFixed(0) + ' x ' + dims.y.toFixed(0) + ' x ' + dims.z.toFixed(0) + ' mm; the build volume is ' + bed.join(' x ') + ' mm. Reduce the scale.', 'fit'); else add_('size', 'ok', 'Fits the build volume', dims.x.toFixed(0) + ' x ' + dims.y.toFixed(0) + ' x ' + dims.z.toFixed(0) + ' mm (x, y, z).');
  if (P.overhang < 89) {
    const S = samples(L), th = -Math.sin(P.overhang * Math.PI / 180); let ar = 0, tot = 0; for (const s of S) { tot += s.w; if (dot(s.n, [0, 0, 1]) < th && s.p[2] - (L.bedZ || 0) > 0.8) ar += s.w; }
    const pc = tot ? 100 * ar / tot : 0, ns = (supports || []).length;
    if (ns) add_('support', 'warn', ns + ' break-away support pillar' + (ns > 1 ? 's' : '') + ' added', Math.round(pc) + '% of the surface overhangs more than ' + P.overhang + ' degrees. Thin tapered pillars (grey) hold it up and snap off; their tips touch the model.');
    else if (pc > 3) add_('support', o.supports ? 'ok' : 'warn', Math.round(pc) + '% overhang', o.supports ? 'Overhangs rest on other atoms, so no extra pillars are needed.' : 'Turn on built-in supports or enable supports in your slicer.', o.supports ? null : 'supports'); else add_('support', 'ok', 'Almost no overhang', 'Little of the surface faces downward, so supports are not needed.');
  }
  if (orientInfo && orientInfo.stable === false && !o.plate) add_('stable', 'fail', 'Unstable on the bed', 'The centre of mass is outside the contact points, so it can tip. Add a base plate.', 'plate');
  else if (!o.plate && !(o.flat && P.flat > 0) && P.overhang < 89) add_('flat', 'warn', 'Ball touches the bed at a point', 'Balls only touch the bed at a point, which can lift off. Turn on the flat bottom or a base plate.', 'flat');
  else add_('stable', 'ok', o.plate ? 'Base plate holds it flat' : 'Flat bottom on the bed', o.plate ? 'The plate is ' + P.plate + ' mm thick and the model is fused to it. Cut it off after printing.' : 'The lowest balls are cut flat (' + P.flat + ' mm) to give a real contact patch.');
  return list;
}
function bbox(L) {
  let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const a of L.atoms) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], a.p[k] - a.r); hi[k] = Math.max(hi[k], a.p[k] + a.r); }
  if (L.plateBox) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], L.plateBox.lo[k]); hi[k] = Math.max(hi[k], L.plateBox.hi[k]); }
  return { lo, hi, x: hi[0] - lo[0], y: hi[1] - lo[1], z: hi[2] - lo[2] };
}
function grade(checks) { const f = checks.filter(c => c.level === 'fail').length, w = checks.filter(c => c.level === 'warn').length; return f ? { level: 'poor', label: 'Not printable as set', text: f + ' problem' + (f > 1 ? 's' : '') + ' to fix (red) before printing.' } : w >= 3 ? { level: 'fair', label: 'Printable, with care', text: w + ' points to check (orange).' } : w ? { level: 'good', label: 'Good to print', text: w + ' point' + (w > 1 ? 's' : '') + ' to note (orange).' } : { level: 'excellent', label: 'Ready to print', text: 'All checks pass.' }; }
/* smallest scale at which sticks and balls meet the printer's minimums, and the largest that fits the build volume */
function suggest(lig, opt) {
  const o = Object.assign({}, DEFAULTS, opt), P = Object.assign({}, PROFILES[o.profile] || PROFILES.fdm04, o.custom || {});
  const atoms = lig.atoms.filter(a => o.hydrogens || a.el !== 'H'); if (!atoms.length) return { minScale: 1, maxScale: 100 };
  const rmin = Math.min(...atoms.map(a => Ligand.info(a.el)[2] * o.ballFrac)), need = Math.max(P.minStick / (2 * 0.8 * rmin), P.minBall / (2 * rmin));
  let ext = [0, 0, 0]; { let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity]; for (const a of atoms) { const r = Ligand.info(a.el)[2] * o.ballFrac; [a.x, a.y, a.z].forEach((v, k) => { lo[k] = Math.min(lo[k], v - r); hi[k] = Math.max(hi[k], v + r); }); } ext = hi.map((h, k) => h - lo[k]); }
  const diag = Math.max(...ext) , minBed = Math.min(...P.bed); void diag;
  return { minScale: Math.ceil(need * 20) / 20, maxScale: Math.floor(Math.min(...P.bed.map((b, k) => b / Math.max(ext[k], 1e-6))) * 20) / 20, maxSide: minBed };
}
/* ---------- the whole model ---------- */
function build(lig, opt) {
  const o = Object.assign({}, DEFAULTS, opt), c = Ligand.centroid(lig.atoms.filter(a => o.hydrogens || a.el !== 'H').length ? lig.atoms.filter(a => o.hydrogens || a.el !== 'H') : lig.atoms);
  const L = layout(lig, Object.assign({}, o, { origin: c }, o.style === 'kit' ? { bridge: false } : {})); L.centre = c;
  const orient = chooseOrientation(L, o.orient, o.up); applyRotation(L, orient.R);
  const t = bedPlacement(L);
  if (o.plate) { const b = bbox(L), m = 3; L.plateBox = { lo: [b.lo[0] - m, b.lo[1] - m, 0], hi: [b.hi[0] + m, b.hi[1] + m, L.P.plate], r: Math.min(3, (b.hi[0] - b.lo[0]) / 4) }; }
  L.supportsPlan = planSupports(L);
  L.orient = orient; L.checks = runChecks(L, orient, L.supportsPlan); L.grade = grade(L.checks); L.bbox = bbox(L);
  /* the pose transform: x_print = R * s * (x - centre) + t */
  L.transform = { scale: L.scale, centre: c, R: L.R, t, note: 'x_print_mm = R * scale * (x_input_A - centre) + t  (rigid rotation, so the pose is preserved)' };
  return L;
}

/* ---------- kit of parts (Molymod style) ----------
   Every atom becomes a ball with a round socket for each bond, and every bond becomes a separate peg that plugs into two sockets.
   The assembled kit has exactly the same atom positions as the single-piece model, so the pose is the same. Parts are laid out on the bed. */
function kit(L) {
  const P = L.P, o = L.o, clr = o.clearance !== null && o.clearance !== undefined ? o.clearance : P.clear, parts = [], checks = [];
  const nb = L.atoms.map(() => []);
  L.sticks.forEach((st, k) => { if (st.bridge) return; nb[st.a].push({ k, o: st.b }); nb[st.b].push({ k, o: st.a }); });
  const depth = (r, rs) => Math.min(0.72 * r, Math.max(3, 3 * rs));
  const rot = (R, v) => mv(R, v), flatOf = r => Math.min(P.flat, 0.4 * r);
  const thin = [];
  L.atoms.forEach((a, i) => {
    const sk = nb[i].map(n => { const st = L.sticks[n.k], dir = norm(sub(L.atoms[n.o].p, a.p)); return { dir, rs: st.r, sd: depth(a.r, st.r), ch: Math.min(0.9, 0.4 * st.r) }; });
    let R = I3(); if (sk.length) { let best = null; for (const d of fib(240)) { let m = 4; for (const s of sk) m = Math.min(m, Math.acos(Math.max(-1, Math.min(1, dot(s.dir, d))))); if (!best || m > best.m) best = { m, d }; } R = rotFromTo(best.d, [0, 0, -1]); }
    const fl = flatOf(a.r), c = [0, 0, a.r - fl], holes = sk.map(s => { const d = rot(R, s.dir); return { a: [c[0] + d[0] * (a.r - s.sd), c[1] + d[1] * (a.r - s.sd), c[2] + d[2] * (a.r - s.sd)], b: [c[0] + d[0] * (a.r + 3), c[1] + d[1] * (a.r + 3), c[2] + d[2] * (a.r + 3)], r: s.rs + clr, ch: s.ch, ts: s.sd, k: Math.min(0.9, 0.45 * s.rs + 0.1) }; });
    parts.push({ kind: 'ball', ai: i, name: a.el + ' atom ' + (a.src + 1), el: a.el, key: 'b' + i, L: { atoms: [{ p: c, r: a.r, col: a.col, el: a.el }], sticks: [], supportsPlan: [], bedZ: 0, plateBox: null, holes, o: { fillet: 0, stickCol: o.stickCol }, stickD: L.stickD, bbox: { lo: [-a.r, -a.r, -fl], hi: [a.r, a.r, 2 * a.r - fl], x: 2 * a.r, y: 2 * a.r, z: 2 * a.r } }, w: 2 * a.r, h: 2 * a.r });
    const minNeck = sk.reduce((m, s) => Math.min(m, a.r - s.sd), 9); if (sk.length && minNeck < 1.2) thin.push(minNeck);
  });
  if (thin.length) checks.push({ id: 'neck', level: 'warn', title: thin.length + ' balls have thin walls', detail: 'Around the sockets only ' + Math.min(...thin).toFixed(1) + ' mm of ball is left in the thinnest place. Increase the scale or the ball size so they do not snap.' });
  const sticks = L.sticks.filter(s => !s.bridge), seen = new Map(); let minVis = 1e9;
  sticks.forEach((st, k) => {
    const A = L.atoms[st.a], B = L.atoms[st.b], D = len(sub(A.p, B.p)), vis = D - A.r - B.r, sdA = depth(A.r, st.r), sdB = depth(B.r, st.r); minVis = Math.min(minVis, vis);
    const Lc = Math.max(1.5, vis) + sdA + sdB - 0.1, r = st.r, fl = Math.min(P.flat, 0.4 * r), cz = r - fl, ex = Math.max(r, 0.01);
    const key = [A.el, B.el, Lc.toFixed(2), r.toFixed(2)].join('|');
    parts.push({ kind: 'stick', ia: st.a, ib: st.b, name: 'Bond ' + A.el + '-' + B.el + ' ' + (k + 1), el: A.el + B.el, key, len: Lc, rad: r, L: { atoms: [{ p: [Lc / 2, 0, cz], r: 0.02, col: A.col }, { p: [Lc / 2, 0, cz], r: 0.02, col: B.col }], sticks: [], pegs: [{ a: [0, 0, cz], b: [Lc, 0, cz], r, ch: Math.min(0.9, 0.4 * r), ia: 0, ib: 1 }], supportsPlan: [], bedZ: 0, plateBox: null, o: { fillet: 0, stickCol: o.stickCol }, stickD: 2 * r, bbox: { lo: [0, -r, -fl], hi: [Lc, r, 2 * r - fl], x: Lc, y: 2 * r, z: 2 * r - fl } }, w: Lc, h: 2 * r });
  });
  if (minVis < 1.0) checks.push({ id: 'gap', level: 'warn', title: 'Balls nearly touch', detail: 'The visible bond is only ' + Math.max(0, minVis).toFixed(1) + ' mm in the shortest place. Use a bigger scale or smaller balls.' });
  const thinMin = P.minStick; if (L.stickD < thinMin - 1e-9) checks.push({ id: 'pegthin', level: 'fail', title: 'Pegs too thin', detail: 'Peg diameter ' + L.stickD.toFixed(2) + ' mm; this printer needs at least ' + thinMin + ' mm.' }); else checks.push({ id: 'pegok', level: 'ok', title: 'Peg diameter ' + L.stickD.toFixed(2) + ' mm', detail: 'Sockets are ' + (2 * clr).toFixed(2) + ' mm wider than the pegs (clearance ' + clr + ' mm each side). Increase it if pegs are tight after printing.' });
  const rmin = Math.min(...L.atoms.map(a => a.r)); if (rmin * 2 < P.minBall) checks.push({ id: 'ballsmall', level: 'fail', title: 'Smallest ball too small', detail: 'A ball is ' + (rmin * 2).toFixed(1) + ' mm across; needs ' + P.minBall + ' mm or more.' }); else checks.push({ id: 'ballok', level: 'ok', title: 'Smallest ball ' + (rmin * 2).toFixed(1) + ' mm', detail: 'Large enough for the sockets.' });
  const gap = 3, nA = L.atoms.length; let plate;
  if (o.kitLayout === 'packed') {
    /* shelf layout on the bed, to save space */
    const rowW = Math.min(P.bed[0], 220) - 2 * gap, order = parts.map((p, i) => i).sort((a, b) => parts[b].h - parts[a].h || parts[b].w - parts[a].w); let x = gap, y = gap, rowH = 0, maxX = 0;
    for (const i of order) { const p = parts[i]; if (x + p.w > rowW && x > gap) { x = gap; y += rowH + gap; rowH = 0; } const b = p.L.bbox; p.place = { x: x - b.lo[0], y: y - b.lo[1], cx: 0, cy: 0, ang: 0 }; x += p.w + gap; rowH = Math.max(rowH, p.h); maxX = Math.max(maxX, x); }
    plate = { x: maxX, y: y + rowH + gap, z: Math.max(...parts.map(p => p.L.bbox.hi[2])) };
  } else {
    /* assembled layout: flatten the pose onto its best plane and spread it out until every ball, peg and gap has room, so each part sits where it goes */
    const c = [0, 0, 0]; for (const a of L.atoms) for (let k = 0; k < 3; k++) c[k] += a.p[k] / nA; const cov = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; for (const a of L.atoms) { const d = sub(a.p, c); for (let r = 0; r < 3; r++) for (let q = 0; q < 3; q++) cov[r][q] += d[r] * d[q]; }
    const pw = M0 => { let v = norm([0.577, 0.61, 0.54]); for (let it = 0; it < 80; it++) { v = norm(mv(M0, v)); } const lam = dot(v, mv(M0, v)); return { v, lam }; };
    const e1 = pw(cov), c2 = cov.map((row, r) => row.map((x, q) => x - e1.lam * e1.v[r] * e1.v[q])), e2 = pw(c2); let u2 = sub(e2.v, mul(e1.v, dot(e2.v, e1.v))); u2 = norm(u2);
    const pos = L.atoms.map(a => { const d = sub(a.p, c); return [dot(d, e1.v) * 1.6, dot(d, u2) * 1.6]; });
    const need = k => { const p = parts[nA + k]; return L.atoms[p.ia].r + L.atoms[p.ib].r + p.len + 2 * gap; }, bondsP = parts.slice(nA);
    for (let it = 0; it < 600; it++) { let moved = 0;
      const push = (i, j, want) => { let dx = pos[j][0] - pos[i][0], dy = pos[j][1] - pos[i][1], d = Math.hypot(dx, dy); if (d >= want) return; if (d < 1e-6) { dx = 1; dy = 0.3; d = Math.hypot(dx, dy); } const s = (want - d) / 2 / d; pos[i][0] -= dx * s; pos[i][1] -= dy * s; pos[j][0] += dx * s; pos[j][1] += dy * s; moved += want - d; };
      bondsP.forEach((p, k) => push(p.ia, p.ib, need(k)));
      for (let i = 0; i < nA; i++) for (let j = i + 1; j < nA; j++) push(i, j, L.atoms[i].r + L.atoms[j].r + gap);
      bondsP.forEach(p => { const A = pos[p.ia], B = pos[p.ib], mx = (A[0] + B[0]) / 2, my = (A[1] + B[1]) / 2, dx = B[0] - A[0], dy = B[1] - A[1], dl = Math.hypot(dx, dy) || 1, ux = dx / dl, uy = dy / dl, hl = p.len / 2;
        for (let k = 0; k < nA; k++) { if (k === p.ia || k === p.ib) continue; const rx = pos[k][0] - mx, ry = pos[k][1] - my, t = Math.max(-hl, Math.min(hl, rx * ux + ry * uy)), qx = rx - ux * t, qy = ry - uy * t, d = Math.hypot(qx, qy), want = L.atoms[k].r + p.rad + gap; if (d < want) { const s = (want - d) / Math.max(d, 1e-6); pos[k][0] += qx * s; pos[k][1] += qy * s; moved += want - d; } } });
      if (moved < 0.01) break; }
    let lo = [1e9, 1e9], hi = [-1e9, -1e9]; const grow = (x, y, r) => { lo[0] = Math.min(lo[0], x - r); lo[1] = Math.min(lo[1], y - r); hi[0] = Math.max(hi[0], x + r); hi[1] = Math.max(hi[1], y + r); };
    pos.forEach((q, i) => grow(q[0], q[1], L.atoms[i].r)); bondsP.forEach(p => { const A = pos[p.ia], B = pos[p.ib], dx = B[0] - A[0], dy = B[1] - A[1], dl = Math.hypot(dx, dy) || 1, mx = (A[0] + B[0]) / 2, my = (A[1] + B[1]) / 2; for (const s of [-1, 1]) grow(mx + dx / dl * p.len / 2 * s, my + dy / dl * p.len / 2 * s, p.rad); });
    const sx = gap - lo[0], sy = gap - lo[1];
    for (let i = 0; i < nA; i++) parts[i].place = { x: pos[i][0] + sx, y: pos[i][1] + sy, cx: 0, cy: 0, ang: 0 };
    bondsP.forEach(p => { const A = pos[p.ia], B = pos[p.ib]; p.place = { x: (A[0] + B[0]) / 2 + sx, y: (A[1] + B[1]) / 2 + sy, cx: p.len / 2, cy: 0, ang: Math.atan2(B[1] - A[1], B[0] - A[0]) }; });
    plate = { x: hi[0] - lo[0] + 2 * gap, y: hi[1] - lo[1] + 2 * gap, z: Math.max(...parts.map(p => p.L.bbox.hi[2])) };
  }
  for (const p of parts) { const b = p.L.bbox; p.labelAt = [p.place.x, p.place.y, b.hi[2] + 0.6]; p.label = p.kind === 'ball' ? String(L.atoms[p.ai].src + 1) : (L.atoms[p.ia].src + 1) + '-' + (L.atoms[p.ib].src + 1); }
  if (plate.x > P.bed[0] || plate.y > P.bed[1]) checks.push({ id: 'platefit', level: 'fail', title: 'Parts do not fit one build plate', detail: 'The layout needs ' + plate.x.toFixed(0) + ' x ' + plate.y.toFixed(0) + ' mm; the bed is ' + P.bed[0] + ' x ' + P.bed[1] + ' mm. Reduce the scale, or switch the part layout to Packed.', fix: 'packed' }); else checks.push({ id: 'platefit', level: 'ok', title: 'All parts fit one plate', detail: plate.x.toFixed(0) + ' x ' + plate.y.toFixed(0) + ' mm.' });
  const balls = {}, pegs = {}; for (const p of parts) { if (p.kind === 'ball') balls[p.el] = (balls[p.el] || 0) + 1; else { const k = p.len.toFixed(1) + ' mm'; pegs[k] = (pegs[k] || 0) + 1; } }
  const f = checks.filter(c => c.level === 'fail').length, w = checks.filter(c => c.level === 'warn').length;
  const grade = f ? { level: 'poor', label: 'Not printable as set', text: f + ' problem' + (f > 1 ? 's' : '') + ' to fix (red).' } : w ? { level: 'good', label: 'Good to print', text: w + ' point' + (w > 1 ? 's' : '') + ' to note (orange).' } : { level: 'excellent', label: 'Ready to print', text: 'All checks pass.' };
  return { parts, plate, checks, grade, clearance: clr, balls, pegs, count: parts.length };
}
/* 4x4 row-major matrix from input Angstrom coordinates to print millimetres */
function matrix(L) { const R = L.R, s = L.scale, c = L.centre, t = L.t; const m = []; for (let i = 0; i < 3; i++) { m.push([R[i][0] * s, R[i][1] * s, R[i][2] * s, t[i] - s * (R[i][0] * c[0] + R[i][1] * c[1] + R[i][2] * c[2])]); } m.push([0, 0, 0, 1]); return m; }
return { SCHEMES, MOLYMOD, colorFor, kit, PROFILES, DEFAULTS, layout, build, suggest, matrix, bbox, grade, rotFromTo, samples, chooseOrientation, hull2, insideHull, planSupports };
});
