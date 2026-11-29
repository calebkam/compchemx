/* cartoon.js: ribbon / cartoon mesh from C-alpha positions and carbonyl directions (pure geometry, no three.js).
   Helices are flat ribbons, strands are flat arrows, coil is a tube. */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(); else root.Cartoon = factory(); })(typeof self !== 'undefined' ? self : this, function () {
'use strict';
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]], add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = a => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
const xyz = a => [a.x, a.y, a.z], smooth = t => t * t * (3 - 2 * t);
const SEC = { C: { w: 0.26, h: 0.26, e: 2 }, H: { w: 1.25, h: 0.2, e: 2 }, E: { w: 1.1, h: 0.2, e: 5 } };
/* split every chain into continuous runs (CA to CA below 4.6 A) */
function runs(model) {
  const out = []; for (const c of model.chains) { let cur = []; c.residues.forEach((r, i) => { if (i && (c.residues[i - 1].at.CA && Math.hypot(r.at.CA.x - c.residues[i - 1].at.CA.x, r.at.CA.y - c.residues[i - 1].at.CA.y, r.at.CA.z - c.residues[i - 1].at.CA.z) > 4.6)) { if (cur.length) out.push(cur); cur = []; } cur.push(r); }); if (cur.length) out.push(cur); }
  return out;
}
function build(model, colorOf, opt) {
  opt = opt || {}; const S = opt.sub || 7, M = opt.sides || 14, pos = [], nor = [], col = [], idx = [], resOf = [];
  for (const run of runs(model)) {
    const n = run.length; if (n < 2) continue;
    const P = run.map(r => xyz(r.at.CA));
    /* carbonyl direction per residue; fall back to the curvature normal where there is no oxygen (loop placeholders) */
    let D = run.map((r, i) => { if (r.at.O && r.at.C) return sub(xyz(r.at.O), xyz(r.at.C)); const a = P[Math.max(0, i - 1)], b = P[i], c = P[Math.min(n - 1, i + 1)]; const k = cross(sub(b, a), sub(c, b)); return Math.hypot(...k) > 1e-3 ? k : [0, 0, 1]; }).map(norm);
    for (let i = 1; i < n; i++) if (dot(D[i], D[i - 1]) < 0) D[i] = mul(D[i], -1);
    for (let pass = 0; pass < 2; pass++) D = D.map((d, i) => norm(add(add(mul(D[Math.max(0, i - 1)], 0.25), mul(d, 0.5)), mul(D[Math.min(n - 1, i + 1)], 0.25))));
    const cr = (p0, p1, p2, p3, t) => { const t2 = t * t, t3 = t2 * t; return [0, 1, 2].map(k => 0.5 * ((2 * p1[k]) + (-p0[k] + p2[k]) * t + (2 * p0[k] - 5 * p1[k] + 4 * p2[k] - p3[k]) * t2 + (-p0[k] + 3 * p1[k] - 3 * p2[k] + p3[k]) * t3)); };
    const dcr = (p0, p1, p2, p3, t) => { const t2 = t * t; return [0, 1, 2].map(k => 0.5 * ((-p0[k] + p2[k]) + 2 * (2 * p0[k] - 5 * p1[k] + 4 * p2[k] - p3[k]) * t + 3 * (-p0[k] + 3 * p1[k] - 3 * p2[k] + p3[k]) * t2)); };
    const ring0 = pos.length / 3; let rings = 0; const ssAt = i => (run[i].ss === 'H' || run[i].ss === 'E') ? run[i].ss : 'C';
    for (let i = 0; i < n - 1; i++) for (let s = 0; s < S; s++) {
      if (i === n - 2 && s === S - 1 + 1) break; const t = s / S, p0 = P[Math.max(0, i - 1)], p1 = P[i], p2 = P[i + 1], p3 = P[Math.min(n - 1, i + 2)];
      const C = cr(p0, p1, p2, p3, t), T = norm(dcr(p0, p1, p2, p3, t)), d = norm(add(mul(D[i], 1 - t), mul(D[i + 1], t)));
      let Bv = sub(d, mul(T, dot(d, T))); Bv = norm(Bv); const Nv = norm(cross(T, Bv));
      const a = SEC[ssAt(i)], b = SEC[ssAt(i + 1)], k = smooth(t); let w = a.w + (b.w - a.w) * k, h = a.h + (b.h - a.h) * k, e = a.e + (b.e - a.e) * k;
      if (ssAt(i) === 'E' && ssAt(i + 1) !== 'E') { w = 1.9 * (1 - t) + 0.12 * t; h = 0.2; e = 5; } /* arrow head */
      const c = colorOf(run[t < 0.5 ? i : i + 1]);
      for (let m = 0; m < M; m++) { const th = 2 * Math.PI * m / M, cs = Math.cos(th), sn = Math.sin(th), ex = 2 / e, x = Math.sign(cs) * Math.pow(Math.abs(cs), ex), y = Math.sign(sn) * Math.pow(Math.abs(sn), ex);
        const p = add(add(C, mul(Bv, w * x)), mul(Nv, h * y)); let nn = add(mul(Bv, x / Math.max(w, 0.05)), mul(Nv, y / Math.max(h, 0.05))); nn = norm(nn);
        pos.push(p[0], p[1], p[2]); nor.push(nn[0] * 1, nn[1], nn[2]); col.push(c[0], c[1], c[2]); resOf.push(t < 0.5 ? i : i + 1); }
      rings++;
    }
    /* final ring at the last residue */
    { const C = P[n - 1], T = norm(sub(P[n - 1], P[n - 2])), d = D[n - 1]; let Bv = norm(sub(d, mul(T, dot(d, T)))); const Nv = norm(cross(T, Bv)), a = SEC[ssAt(n - 1)], c = colorOf(run[n - 1]), w = ssAt(n - 1) === 'E' ? 0.12 : a.w, h = a.h;
      for (let m = 0; m < M; m++) { const th = 2 * Math.PI * m / M, cs = Math.cos(th), sn = Math.sin(th), ex = 2 / a.e, x = Math.sign(cs) * Math.pow(Math.abs(cs), ex), y = Math.sign(sn) * Math.pow(Math.abs(sn), ex), p = add(add(C, mul(Bv, w * x)), mul(Nv, h * y)), nn = norm(add(mul(Bv, x / Math.max(w, 0.05)), mul(Nv, y / Math.max(h, 0.05)))); pos.push(p[0], p[1], p[2]); nor.push(nn[0], nn[1], nn[2]); col.push(c[0], c[1], c[2]); resOf.push(n - 1); }
      rings++; }
    for (let r = 0; r < rings - 1; r++) for (let m = 0; m < M; m++) { const a = ring0 + r * M + m, b = ring0 + r * M + (m + 1) % M, c = ring0 + (r + 1) * M + m, d = ring0 + (r + 1) * M + (m + 1) % M; idx.push(a, c, b, b, c, d); }
    /* end caps */
    for (const [r, flip] of [[0, true], [rings - 1, false]]) { const base = ring0 + r * M; let cx = 0, cy = 0, cz = 0; for (let m = 0; m < M; m++) { cx += pos[3 * (base + m)]; cy += pos[3 * (base + m) + 1]; cz += pos[3 * (base + m) + 2]; } cx /= M; cy /= M; cz /= M;
      const nxt = r === 0 ? ring0 + M : base - M, ctr = pos.length / 3, tx = pos[3 * base] - pos[3 * nxt], ty = pos[3 * base + 1] - pos[3 * nxt + 1], tz = pos[3 * base + 2] - pos[3 * nxt + 2], tl = Math.hypot(tx, ty, tz) || 1;
      const c0 = col.slice(3 * base, 3 * base + 3), vs = []; for (let m = 0; m < M; m++) { vs.push(pos.length / 3); pos.push(pos[3 * (base + m)], pos[3 * (base + m) + 1], pos[3 * (base + m) + 2]); nor.push(tx / tl, ty / tl, tz / tl); col.push(...c0); resOf.push(resOf[base + m]); }
      pos.push(cx, cy, cz); nor.push(tx / tl, ty / tl, tz / tl); col.push(...c0); resOf.push(resOf[base]);
      for (let m = 0; m < M; m++) { const a = vs[m], b = vs[(m + 1) % M]; if (flip) idx.push(ctr, a, b); else idx.push(ctr, b, a); } }
  }
  return { pos: new Float32Array(pos), nor: new Float32Array(nor), col: new Float32Array(col), idx: new Uint32Array(idx) };
}
return { build, runs };
});
