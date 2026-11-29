/* pdb.js: PDB parsing and writing, sequence properties, and a DSSP-style secondary structure assignment (Kabsch and Sander 1983). */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(); else root.PDB = factory(); })(typeof self !== 'undefined' ? self : this, function () {
'use strict';
const T2O = { ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V',
  MSE: 'M', HID: 'H', HIE: 'H', HIP: 'H', HSD: 'H', HSE: 'H', HSP: 'H', CYX: 'C', CYM: 'C', ASH: 'D', GLH: 'E', LYN: 'K', SEC: 'C' };
const O2T = {}; for (const k of ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']) O2T[T2O[k]] = k;
const KD = { A: 1.8, R: -4.5, N: -3.5, D: -3.5, C: 2.5, Q: -3.5, E: -3.5, G: -0.4, H: -3.2, I: 4.5, L: 3.8, K: -3.9, M: 1.9, F: 2.8, P: -1.6, S: -0.8, T: -0.7, W: -0.9, Y: -1.3, V: 4.2 };
const MASS = { A: 71.0788, R: 156.1875, N: 114.1038, D: 115.0886, C: 103.1388, E: 129.1155, Q: 128.1307, G: 57.0519, H: 137.1411, I: 113.1594, L: 113.1594, K: 128.1741, M: 131.1926, F: 147.1766, P: 97.1167, S: 87.0782, T: 101.1051, W: 186.2132, Y: 163.176, V: 99.1326 };
const PKA = { Nt: 8.6, Ct: 3.6, K: 10.8, R: 12.5, H: 6.5, D: 3.9, E: 4.1, C: 8.5, Y: 10.1 };
const SIDE = { A: 'CB', R: 'CB CG CD NE CZ NH1 NH2', N: 'CB CG OD1 ND2', D: 'CB CG OD1 OD2', C: 'CB SG', Q: 'CB CG CD OE1 NE2', E: 'CB CG CD OE1 OE2', G: '', H: 'CB CG ND1 CD2 CE1 NE2', I: 'CB CG1 CG2 CD1',
  L: 'CB CG CD1 CD2', K: 'CB CG CD CE NZ', M: 'CB CG SD CE', F: 'CB CG CD1 CD2 CE1 CE2 CZ', P: 'CB CG CD', S: 'CB OG', T: 'CB OG1 CG2', W: 'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2', Y: 'CB CG CD1 CD2 CE1 CE2 CZ OH', V: 'CB CG1 CG2' };
for (const k in SIDE) SIDE[k] = SIDE[k] ? SIDE[k].split(' ') : [];
const dist = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
const WATER = new Set(['HOH', 'WAT', 'DOD', 'H2O', 'TIP', 'SOL']);

function parse(text) {
  const lines = text.split(/\r?\n/), chains = new Map(), hets = new Map(), M = { title: '', header: '', helix: [], sheet: [], waters: 0, atoms: 0, id: '' };
  const seenAlt = new Map(); let model = 0, rk = new Map();
  for (const l of lines) {
    const rec = l.slice(0, 6);
    if (rec === 'HEADER') { M.header = l.slice(10, 50).trim(); M.id = l.slice(62, 66).trim(); }
    else if (rec === 'TITLE ') M.title += (M.title ? ' ' : '') + l.slice(10).trim();
    else if (rec === 'HELIX ') M.helix.push({ ch: l[19], a: parseInt(l.slice(21, 25)), b: parseInt(l.slice(33, 37)) });
    else if (rec === 'SHEET ') M.sheet.push({ ch: l[21], a: parseInt(l.slice(22, 26)), b: parseInt(l.slice(33, 37)) });
    else if (rec.startsWith('MODEL')) { model++; if (model > 1) break; }
    else if (rec.startsWith('ENDMDL')) break;
    else if (rec === 'ATOM  ' || rec === 'HETATM') {
      const alt = l[16], rn = l.slice(17, 20).trim(), ch = l[21] === ' ' ? 'A' : l[21], num = parseInt(l.slice(22, 26)), ic = l[26].trim(), nm = l.slice(12, 16).trim();
      const key = ch + '|' + num + '|' + ic;
      if (alt !== ' ' && alt !== 'A' && alt !== '1') continue;
      const x = parseFloat(l.slice(30, 38)), y = parseFloat(l.slice(38, 46)), z = parseFloat(l.slice(46, 54)); if (isNaN(x + y + z)) continue;
      let el = l.slice(76, 78).trim(); if (!el) el = nm.replace(/[0-9]/g, '')[0] || 'C'; el = el[0].toUpperCase() + el.slice(1).toLowerCase();
      if (el === 'D') el = 'H';
      const at = { n: nm, el, x, y, z, b: parseFloat(l.slice(60, 66)) || 0, occ: parseFloat(l.slice(54, 60)) || 1 }; M.atoms++;
      if (WATER.has(rn)) { M.waters++; continue; }
      const poly = (rec === 'ATOM  ' && T2O[rn]) || (rn === 'MSE' && T2O[rn]);
      if (poly) {
        let c = chains.get(ch); if (!c) { c = { id: ch, residues: [] }; chains.set(ch, c); }
        let r = rk.get(key); if (!r) { r = { name: O2T[T2O[rn]] || rn, aa: T2O[rn], num, ic, chain: ch, atoms: [], at: {}, ss: 'C' }; rk.set(key, r); c.residues.push(r); }
        if (!r.at[nm]) { r.atoms.push(at); r.at[nm] = at; }
      } else {
        const hk = ch + '|' + rn + '|' + num + '|' + ic; let h = hets.get(hk); if (!h) { h = { name: rn, chain: ch, num, atoms: [] }; hets.set(hk, h); }
        h.atoms.push(at);
      }
    }
  }
  const out = [...chains.values()].map(c => { c.residues = c.residues.filter(r => r.at.CA); return c; }).filter(c => c.residues.length);
  M.chains = out; M.hets = [...hets.values()].filter(h => h.atoms.length > 0);
  for (const c of out) for (const r of c.residues) r.ss = 'C';
  /* annotations from the file (used for comparison and as a fallback) */
  for (const c of out) for (const r of c.residues) { r.ssFile = 'C'; for (const h of M.helix) if (h.ch === c.id && r.num >= h.a && r.num <= h.b) r.ssFile = 'H'; for (const s of M.sheet) if (s.ch === c.id && r.num >= s.a && r.num <= s.b) r.ssFile = 'E'; }
  return M;
}
function write(model, opt) {
  opt = opt || {}; const out = []; let n = 1, ser = 1;
  if (opt.header) out.push(...opt.header);
  const pad = (s, w) => (s + ' '.repeat(w)).slice(0, w), num = (v, w, d) => (' '.repeat(w) + v.toFixed(d)).slice(-w);
  for (const c of model.chains) {
    for (const r of c.residues) for (const a of r.atoms) {
      const nm = a.n.length < 4 ? ' ' + pad(a.n, 3) : a.n;
      out.push('ATOM  ' + (' '.repeat(5) + n++).slice(-5) + ' ' + nm + ' ' + pad(r.name, 3) + ' ' + c.id + (' '.repeat(4) + r.num).slice(-4) + (r.ic || ' ') + '   ' + num(a.x, 8, 3) + num(a.y, 8, 3) + num(a.z, 8, 3) + num(a.occ === undefined ? 1 : a.occ, 6, 2) + num(a.b || 0, 6, 2) + '          ' + (' ' + a.el).slice(-2));
    }
    out.push('TER');
  }
  for (const h of model.hets || []) for (const a of h.atoms) out.push('HETATM' + (' '.repeat(5) + n++).slice(-5) + ' ' + (a.n.length < 4 ? ' ' + pad(a.n, 3) : a.n) + ' ' + pad(h.name, 3) + ' ' + h.chain + (' '.repeat(4) + h.num).slice(-4) + '    ' + num(a.x, 8, 3) + num(a.y, 8, 3) + num(a.z, 8, 3) + num(a.occ === undefined ? 1 : a.occ, 6, 2) + num(a.b || 0, 6, 2) + '          ' + (' ' + a.el).slice(-2));
  out.push('END'); return out.join('\n') + '\n';
}
const seq = chain => chain.residues.map(r => r.aa).join('');
const mw = s => { let m = 18.01524; for (const c of s) m += MASS[c] || 110; return m; };
const gravy = s => { let t = 0, n = 0; for (const c of s) if (KD[c] !== undefined) { t += KD[c]; n++; } return n ? t / n : 0; };
function pI(s) {
  const cnt = {}; for (const c of s) cnt[c] = (cnt[c] || 0) + 1;
  const q = pH => { let z = 1 / (1 + Math.pow(10, pH - PKA.Nt)) - 1 / (1 + Math.pow(10, PKA.Ct - pH));
    for (const k of ['K', 'R', 'H']) z += (cnt[k] || 0) / (1 + Math.pow(10, pH - PKA[k]));
    for (const k of ['D', 'E', 'C', 'Y']) z -= (cnt[k] || 0) / (1 + Math.pow(10, PKA[k] - pH)); return z; };
  let lo = 0, hi = 14; for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (q(m) > 0) lo = m; else hi = m; } return (lo + hi) / 2;
}
function composition(s) { const c = {}; for (const k in KD) c[k] = 0; for (const x of s) if (c[x] !== undefined) c[x]++; return c; }

/* DSSP-style assignment over all polymer chains. Returns the number of residues assigned. */
function dssp(model) {
  const R = []; for (const c of model.chains) for (const r of c.residues) R.push(r);
  const n = R.length; if (n < 5 || n > 6000) return 0;
  const ok = R.map(r => r.at.N && r.at.CA && r.at.C && r.at.O);
  const link = new Uint8Array(n); /* link[i]=1 when residue i-1 and i are covalently connected */
  for (let i = 1; i < n; i++) link[i] = R[i].chain === R[i - 1].chain && R[i - 1].at.C && R[i].at.N && dist(R[i - 1].at.C, R[i].at.N) < 2.0 ? 1 : 0;
  const H = new Array(n).fill(null);
  for (let i = 1; i < n; i++) if (ok[i] && link[i] && R[i].aa !== 'P' && ok[i - 1]) {
    const C = R[i - 1].at.C, O = R[i - 1].at.O, N = R[i].at.N, d = Math.hypot(C.x - O.x, C.y - O.y, C.z - O.z) || 1;
    H[i] = { x: N.x + (C.x - O.x) / d, y: N.y + (C.y - O.y) / d, z: N.z + (C.z - O.z) / d };
  }
  const hb = new Uint8Array(n * n); /* hb[i*n+j]: NH of i bonded to CO of j */
  for (let i = 0; i < n; i++) { if (!H[i]) continue; const N = R[i].at.N, ca = R[i].at.CA;
    for (let j = 0; j < n; j++) { if (j === i || j === i - 1 || !ok[j]) continue; const cj = R[j].at.CA; if (Math.abs(ca.x - cj.x) > 9 || Math.abs(ca.y - cj.y) > 9 || Math.abs(ca.z - cj.z) > 9) continue;
      const O = R[j].at.O, C = R[j].at.C, rON = dist(O, N), rCH = dist(C, H[i]), rOH = dist(O, H[i]), rCN = dist(C, N);
      if (rON < 0.5 || rOH < 0.5) continue; const E = 27.888 * (1 / rON + 1 / rCH - 1 / rOH - 1 / rCN); if (E < -0.5) hb[i * n + j] = 1; } }
  const h = (a, b) => a >= 0 && b >= 0 && a < n && b < n && hb[a * n + b] === 1;
  const same = (a, b) => { if (a < 0 || b >= n) return false; for (let k = a + 1; k <= b; k++) if (!link[k]) return false; return true; };
  const ss = new Array(n).fill('C'), bridge = new Uint8Array(n);
  for (const len of [4, 3]) for (let i = 1; i + len < n; i++) if (h(i + len, i) && h(i - 1 + len, i - 1) && same(i - 1, i + len)) for (let k = i; k < i + len; k++) if (ss[k] === 'C') ss[k] = 'H';
  for (let i = 1; i < n - 1; i++) for (let j = i + 3; j < n - 1; j++) {
    if (!ok[i] || !ok[j]) continue; const a = R[i].at.CA, b = R[j].at.CA; if (Math.abs(a.x - b.x) > 9 || Math.abs(a.y - b.y) > 9 || Math.abs(a.z - b.z) > 9) continue;
    /* Kabsch-Sander Hbond(a,b) is CO(a) to NH(b); h(x,y) here is NH(x) to CO(y), so the arguments swap */
    const par = (h(j, i - 1) && h(i + 1, j)) || (h(i, j - 1) && h(j + 1, i)), anti = (h(j, i) && h(i, j)) || (h(j + 1, i - 1) && h(i + 1, j - 1));
    if (par || anti) { bridge[i] = 1; bridge[j] = 1; }
  }
  for (let i = 0; i < n; i++) if (bridge[i] && ss[i] === 'C' && ((i > 0 && bridge[i - 1] && link[i]) || (i < n - 1 && bridge[i + 1] && link[i + 1]))) ss[i] = 'E';
  /* close one-residue gaps inside strands and drop one-residue helices */
  for (let i = 1; i < n - 1; i++) if (ss[i] === 'C' && ss[i - 1] === 'E' && ss[i + 1] === 'E' && link[i] && link[i + 1]) ss[i] = 'E';
  for (let i = 0; i < n; i++) R[i].ss = ss[i];
  return n;
}
function segments(model) {
  const out = []; for (const c of model.chains) { let cur = null;
    c.residues.forEach((r, i) => { if (r.ss === 'H' || r.ss === 'E') { if (cur && cur.t === r.ss && c.residues[i - 1] === cur.last && dist(c.residues[i - 1].at.CA, r.at.CA) < 4.5) { cur.b = r.num; cur.n++; cur.last = r; } else { cur = { t: r.ss, chain: c.id, a: r.num, b: r.num, n: 1, last: r }; out.push(cur); } } else cur = null; }); }
  return out.map(s => ({ type: s.t, chain: s.chain, a: s.a, b: s.b, n: s.n }));
}
function geometry(model) {
  const P = []; for (const c of model.chains) for (const r of c.residues) P.push(r.at.CA); if (!P.length) return null;
  let cx = 0, cy = 0, cz = 0; P.forEach(p => { cx += p.x; cy += p.y; cz += p.z; }); cx /= P.length; cy /= P.length; cz /= P.length;
  let rg = 0, lo = [1e9, 1e9, 1e9], hi = [-1e9, -1e9, -1e9]; for (const p of P) { rg += (p.x - cx) ** 2 + (p.y - cy) ** 2 + (p.z - cz) ** 2; lo = [Math.min(lo[0], p.x), Math.min(lo[1], p.y), Math.min(lo[2], p.z)]; hi = [Math.max(hi[0], p.x), Math.max(hi[1], p.y), Math.max(hi[2], p.z)]; }
  let dmax = 0; const st = Math.max(1, Math.floor(P.length / 400)); for (let i = 0; i < P.length; i += st) for (let j = i + st; j < P.length; j += st) dmax = Math.max(dmax, dist(P[i], P[j]));
  const ss = []; for (const c of model.chains) for (const r of c.residues) if (r.at.SG && r.name === 'CYS') ss.push(r);
  const bonds = []; for (let i = 0; i < ss.length; i++) for (let j = i + 1; j < ss.length; j++) if (dist(ss[i].at.SG, ss[j].at.SG) < 2.4) bonds.push([ss[i], ss[j]]);
  return { center: [cx, cy, cz], rg: Math.sqrt(rg / P.length), dmax, box: [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]], disulfides: bonds.map(([a, b]) => ({ a: a.chain + ':' + a.name + a.num, b: b.chain + ':' + b.name + b.num })) };
}
return { parse, write, seq, mw, gravy, pI, composition, dssp, segments, geometry, T2O, O2T, KD, SIDE, MASS, dist };
});
