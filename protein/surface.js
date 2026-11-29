/* surface.js: Gaussian molecular surface (surface nets on a density grid) and per-vertex hydrophobicity and electrostatic colouring.
   The electrostatic term is a screened Coulomb sum over the formal charges of ionisable groups, a quick qualitative map and not a Poisson-Boltzmann solution. */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(require('./pdb.js')); else root.Surface = factory(root.PDB); })(typeof self !== 'undefined' ? self : this, function (PDB) {
'use strict';
const VDW = { H: 1.1, C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8, Se: 1.9, F: 1.47, Cl: 1.75, Br: 1.85, I: 1.98, Zn: 1.39, Fe: 1.3, Mg: 1.73, Ca: 1.7 };
function atomsOf(model, opt) {
  opt = opt || {}; const out = [];
  model.chains.forEach(c => c.residues.forEach(r => r.atoms.forEach(a => { if (a.el === 'H') return; out.push({ x: a.x, y: a.y, z: a.z, r: VDW[a.el] || 1.7, aa: r.aa, rn: r.num, ch: c.id, n: a.n }); })));
  if (opt.ligands) for (const h of model.hets || []) for (const a of h.atoms) if (a.el !== 'H') out.push({ x: a.x, y: a.y, z: a.z, r: VDW[a.el] || 1.7, aa: null, het: true });
  return out;
}
/* density(x) = sum exp(-B (d^2 / R^2 - 1)); the surface is density = 1, R = vdW + pad. */
function build(atoms, opt) {
  opt = opt || {}; const B = opt.B || 2.0, pad = opt.pad === undefined ? 0.6 : opt.pad;
  let h = opt.res || (atoms.length > 25000 ? 1.5 : atoms.length > 9000 ? 1.2 : 1.0);
  if (!atoms.length) return null;
  let lo = [1e9, 1e9, 1e9], hi = [-1e9, -1e9, -1e9]; for (const a of atoms) { lo = [Math.min(lo[0], a.x), Math.min(lo[1], a.y), Math.min(lo[2], a.z)]; hi = [Math.max(hi[0], a.x), Math.max(hi[1], a.y), Math.max(hi[2], a.z)]; }
  const m = 5.5; let nx, ny, nz;
  for (;;) { nx = Math.ceil((hi[0] - lo[0] + 2 * m) / h) + 1; ny = Math.ceil((hi[1] - lo[1] + 2 * m) / h) + 1; nz = Math.ceil((hi[2] - lo[2] + 2 * m) / h) + 1; if (nx * ny * nz <= 14e6) break; h *= 1.25; }
  const ox = lo[0] - m, oy = lo[1] - m, oz = lo[2] - m, f = new Float32Array(nx * ny * nz), iso = 1;
  for (const a of atoms) {
    const R = a.r + pad, cut = R * 1.85, R2 = R * R, i0 = Math.max(0, Math.floor((a.x - cut - ox) / h)), i1 = Math.min(nx - 1, Math.ceil((a.x + cut - ox) / h)),
      j0 = Math.max(0, Math.floor((a.y - cut - oy) / h)), j1 = Math.min(ny - 1, Math.ceil((a.y + cut - oy) / h)), k0 = Math.max(0, Math.floor((a.z - cut - oz) / h)), k1 = Math.min(nz - 1, Math.ceil((a.z + cut - oz) / h));
    for (let k = k0; k <= k1; k++) { const dz = oz + k * h - a.z; for (let j = j0; j <= j1; j++) { const dy = oy + j * h - a.y, base = nx * (j + ny * k);
      for (let i = i0; i <= i1; i++) { const dx = ox + i * h - a.x, d2 = dx * dx + dy * dy + dz * dz; if (d2 < cut * cut) f[base + i] += Math.exp(-B * (d2 / R2 - 1)); } } }
  }
  /* surface nets */
  const sx = 1, sy = nx, sz = nx * ny, cx = nx - 1, cy = ny - 1, cz = nz - 1, vid = new Int32Array(cx * cy * cz).fill(-1), pos = [], nor = [], idx = [];
  const corner = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]], edges = [];
  for (let i = 0; i < 8; i++) for (const b of [1, 2, 4]) { const p = i ^ b; if (i <= p) edges.push([i, p]); }
  const g = new Float32Array(8), cid = (x, y, z) => x + cx * (y + cy * z); const masks = new Uint8Array(cx * cy * cz);
  for (let z = 0; z < cz; z++) for (let y = 0; y < cy; y++) for (let x = 0; x < cx; x++) {
    let mask = 0; const b0 = x + nx * (y + ny * z);
    for (let c = 0; c < 8; c++) { const v = f[b0 + corner[c][0] * sx + corner[c][1] * sy + corner[c][2] * sz] - iso; g[c] = v; if (v > 0) mask |= 1 << c; }
    if (mask === 0 || mask === 255) continue; masks[cid(x, y, z)] = 1;
    let n = 0, px = 0, py = 0, pz = 0;
    for (const [a, b] of edges) { const ina = (mask >> a) & 1, inb = (mask >> b) & 1; if (ina === inb) continue; const t = g[a] / (g[a] - g[b]); n++;
      px += corner[a][0] + t * (corner[b][0] - corner[a][0]); py += corner[a][1] + t * (corner[b][1] - corner[a][1]); pz += corner[a][2] + t * (corner[b][2] - corner[a][2]); }
    px /= n; py /= n; pz /= n; vid[cid(x, y, z)] = pos.length / 3; pos.push(ox + (x + px) * h, oy + (y + py) * h, oz + (z + pz) * h);
    const gx = (g[1] + g[3] + g[5] + g[7] - g[0] - g[2] - g[4] - g[6]), gy = (g[2] + g[3] + g[6] + g[7] - g[0] - g[1] - g[4] - g[5]), gz = (g[4] + g[5] + g[6] + g[7] - g[0] - g[1] - g[2] - g[3]), gl = Math.hypot(gx, gy, gz) || 1;
    nor.push(-gx / gl, -gy / gl, -gz / gl);
    const em = [(g[0] > 0) !== (g[1] > 0), (g[0] > 0) !== (g[2] > 0), (g[0] > 0) !== (g[4] > 0)], at = [x, y, z], inside = g[0] > 0;
    for (let ax = 0; ax < 3; ax++) { if (!em[ax]) continue; const u = (ax + 1) % 3, v = (ax + 2) % 3; if (at[u] === 0 || at[v] === 0) continue;
      const off = (d, e) => { const q = at.slice(); q[d] -= e; return q; }, du = [0, 0, 0], dv = [0, 0, 0]; du[u] = 1; dv[v] = 1;
      const c0 = vid[cid(x, y, z)], c1 = vid[cid(x - du[0], y - du[1], z - du[2])], c2 = vid[cid(x - du[0] - dv[0], y - du[1] - dv[1], z - du[2] - dv[2])], c3 = vid[cid(x - dv[0], y - dv[1], z - dv[2])];
      if (c1 < 0 || c2 < 0 || c3 < 0) continue;
      if (inside) idx.push(c0, c1, c2, c0, c2, c3); else idx.push(c0, c2, c1, c0, c3, c2); }
  }
  /* smooth vertices very slightly (Laplacian, 2 passes) to remove grid stair-stepping */
  const P = new Float32Array(pos), nV = P.length / 3;
  if (opt.smooth !== 0 && nV) { const nb = new Array(nV); for (let i = 0; i < nV; i++) nb[i] = [];
    for (let t = 0; t < idx.length; t += 3) for (let e = 0; e < 3; e++) { const a = idx[t + e], b = idx[t + (e + 1) % 3]; nb[a].push(b); nb[b].push(a); }
    for (let pass = 0; pass < (opt.smooth || 2); pass++) { const Q = new Float32Array(P); for (let i = 0; i < nV; i++) { const l = nb[i]; if (!l.length) continue; let sx2 = 0, sy2 = 0, sz2 = 0; for (const j of l) { sx2 += P[3 * j]; sy2 += P[3 * j + 1]; sz2 += P[3 * j + 2]; } Q[3 * i] = P[3 * i] * 0.5 + 0.5 * sx2 / l.length; Q[3 * i + 1] = P[3 * i + 1] * 0.5 + 0.5 * sy2 / l.length; Q[3 * i + 2] = P[3 * i + 2] * 0.5 + 0.5 * sz2 / l.length; } P.set(Q); } }
  return { pos: P, nor: new Float32Array(nor), idx: new Uint32Array(idx), nV, h, grid: [nx, ny, nz] };
}
/* spatial hash for neighbour queries */
function hash(points, cell) { const m = new Map(); points.forEach((p, i) => { const k = Math.floor(p.x / cell) + ',' + Math.floor(p.y / cell) + ',' + Math.floor(p.z / cell); (m.get(k) || m.set(k, []).get(k)).push(i); }); return { m, cell }; }
function near(H, x, y, z, rad, fn) { const c = H.cell, r = Math.ceil(rad / c), cx = Math.floor(x / c), cy = Math.floor(y / c), cz = Math.floor(z / c);
  for (let i = -r; i <= r; i++) for (let j = -r; j <= r; j++) for (let k = -r; k <= r; k++) { const l = H.m.get((cx + i) + ',' + (cy + j) + ',' + (cz + k)); if (l) for (const q of l) fn(q); } }
const mix = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
/* diverging colour maps; t in [-1,1] */
const HYDRO = { neg: [0.18, 0.44, 0.86], mid: [0.96, 0.95, 0.92], pos: [0.85, 0.42, 0.12] }, ELEC = { neg: [0.87, 0.2, 0.2], mid: [0.96, 0.95, 0.92], pos: [0.2, 0.38, 0.9] };
const ramp = (m, t) => t < 0 ? mix(m.mid, m.neg, Math.min(1, -t)) : mix(m.mid, m.pos, Math.min(1, t));
/* hydrophobicity: Gaussian weighted mean of Kyte-Doolittle values of atoms around each vertex; hydrophobic is orange, polar is blue */
function hydrophobicColors(surf, atoms) {
  const A = atoms.filter(a => a.aa), H = hash(A, 4), col = new Float32Array(surf.nV * 3), val = new Float32Array(surf.nV);
  for (let v = 0; v < surf.nV; v++) { const x = surf.pos[3 * v], y = surf.pos[3 * v + 1], z = surf.pos[3 * v + 2]; let s = 0, w = 0;
    near(H, x, y, z, 6, i => { const a = A[i], d2 = (a.x - x) ** 2 + (a.y - y) ** 2 + (a.z - z) ** 2; if (d2 > 36) return; const ww = Math.exp(-d2 / 8); s += ww * PDB.KD[a.aa]; w += ww; });
    const q = w ? s / w : 0; val[v] = q; const c = ramp(HYDRO, Math.max(-1, Math.min(1, q / 2.8))); col.set(c, 3 * v); }
  return { col, val };
}
/* formal charge sites at the given pH */
function chargeSites(model, pH) {
  pH = pH === undefined ? 7.4 : pH; const out = [], his = 1 / (1 + Math.pow(10, pH - 6.5));
  for (const c of model.chains) c.residues.forEach((r, i) => {
    const add = (n, q) => { const a = r.at[n]; if (a) out.push({ x: a.x, y: a.y, z: a.z, q }); };
    if (r.aa === 'K') add('NZ', 1); else if (r.aa === 'R') { add('NH1', 0.5); add('NH2', 0.5); if (!r.at.NH1) add('CZ', 1); }
    else if (r.aa === 'D') { add('OD1', -0.5); add('OD2', -0.5); } else if (r.aa === 'E') { add('OE1', -0.5); add('OE2', -0.5); }
    else if (r.aa === 'H') { add('ND1', his / 2); add('NE2', his / 2); }
    if (i === 0) add('N', 1); if (i === c.residues.length - 1) { if (r.at.OXT) { add('O', -0.5); add('OXT', -0.5); } else add('O', -1); }
  });
  return out;
}
function electrostaticColors(surf, sites, opt) {
  opt = opt || {}; const kappa = opt.kappa === undefined ? 0.126 : opt.kappa, eps = opt.eps || 20, val = new Float32Array(surf.nV), H = hash(sites, 8);
  for (let v = 0; v < surf.nV; v++) { const x = surf.pos[3 * v], y = surf.pos[3 * v + 1], z = surf.pos[3 * v + 2]; let p = 0;
    near(H, x, y, z, 24, i => { const s = sites[i], r = Math.max(1.5, Math.hypot(s.x - x, s.y - y, s.z - z)); if (r > 24) return; p += 332 * s.q * Math.exp(-kappa * r) / (eps * r); }); val[v] = p; }
  const abs = Array.from(val, Math.abs).sort((a, b) => a - b), sc = abs.length ? Math.max(abs[Math.floor(abs.length * 0.92)], 1e-6) : 1, col = new Float32Array(surf.nV * 3);
  for (let v = 0; v < surf.nV; v++) col.set(ramp(ELEC, Math.max(-1, Math.min(1, val[v] / sc))), 3 * v);
  return { col, val, scale: sc };
}
function area(surf) { let A = 0; const P = surf.pos, I = surf.idx; for (let t = 0; t < I.length; t += 3) { const a = I[t] * 3, b = I[t + 1] * 3, c = I[t + 2] * 3, ux = P[b] - P[a], uy = P[b + 1] - P[a + 1], uz = P[b + 2] - P[a + 2], vx = P[c] - P[a], vy = P[c + 1] - P[a + 1], vz = P[c + 2] - P[a + 2]; A += 0.5 * Math.hypot(uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx); } return A; }
return { atomsOf, build, hydrophobicColors, chargeSites, electrostaticColors, area, ramp, HYDRO, ELEC, VDW };
});
