/* ligand.js: read a ligand out of a PDB / PDBQT / SDF / MOL / MOL2 / XYZ file without touching its coordinates.
   The pose is whatever the file says: nothing is re-centred, rotated or re-embedded here.
   Pure functions, no DOM; runs in browsers and node. */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(); else root.Ligand = factory(); })(typeof self !== 'undefined' ? self : this, function () {
'use strict';
/* sym: [atomic number, covalent radius (A), van der Waals radius (A), CPK colour, mass] */
const EL = {
  H: [1, 0.31, 1.10, 0xffffff, 1.008], B: [5, 0.84, 1.92, 0xffb5b5, 10.81], C: [6, 0.76, 1.70, 0x909090, 12.011], N: [7, 0.71, 1.55, 0x3050f8, 14.007], O: [8, 0.66, 1.52, 0xff2a2a, 15.999], F: [9, 0.57, 1.47, 0x90e050, 18.998],
  Na: [11, 1.66, 2.27, 0xab5cf2, 22.99], Mg: [12, 1.41, 1.73, 0x8aff00, 24.305], Si: [14, 1.11, 2.10, 0xf0c8a0, 28.086], P: [15, 1.07, 1.80, 0xff8000, 30.974], S: [16, 1.05, 1.80, 0xffe030, 32.06], Cl: [17, 1.02, 1.75, 0x1ff01f, 35.45],
  K: [19, 2.03, 2.75, 0x8f40d4, 39.098], Ca: [20, 1.76, 2.31, 0x3dff00, 40.078], Mn: [25, 1.39, 2.05, 0x9c7ac7, 54.938], Fe: [26, 1.32, 2.05, 0xe06633, 55.845], Co: [27, 1.26, 2.00, 0xf090a0, 58.933], Ni: [28, 1.24, 1.63, 0x50d050, 58.693],
  Cu: [29, 1.32, 1.40, 0xc88033, 63.546], Zn: [30, 1.22, 1.39, 0x7d80b0, 65.38], Se: [34, 1.20, 1.90, 0xffa100, 78.971], Br: [35, 1.20, 1.85, 0xa62929, 79.904], I: [53, 1.39, 1.98, 0x940094, 126.904], Pt: [78, 1.36, 1.75, 0xd0d0e0, 195.084]
};
const DEF = [0, 1.2, 1.8, 0xff1493, 0];
const info = el => EL[el] || DEF;
/* PDBQT / AutoDock atom types and odd element fields map to real elements */
const AD = { A: 'C', OA: 'O', NA: 'N', SA: 'S', HD: 'H', HS: 'H', NS: 'N', CL: 'Cl', BR: 'Br', FE: 'Fe', ZN: 'Zn', MG: 'Mg', MN: 'Mn', CA: 'Ca' };
const cap = s => s ? s[0].toUpperCase() + s.slice(1).toLowerCase() : s;
function elOf(field, name) {
  let f = (field || '').trim(); if (AD[f.toUpperCase()] && !(f.length === 2 && EL[cap(f)] && !AD[f.toUpperCase()])) f = AD[f.toUpperCase()];
  f = cap(f); if (f === 'D') f = 'H'; if (EL[f]) return f;
  const n = (name || '').replace(/[^A-Za-z]/g, ''); const two = cap(n.slice(0, 2)); if (EL[two] && n.length > 1 && /^[A-Z][a-z]/.test(two) && ['Cl', 'Br', 'Zn', 'Fe', 'Mg', 'Mn', 'Ca', 'Na', 'Se', 'Cu', 'Co', 'Ni', 'Si', 'Pt'].includes(two)) return two;
  const one = cap(n.slice(0, 1)); return EL[one] ? one : (one || 'C');
}
/* ---------- bonds from geometry ---------- */
function perceiveBonds(atoms) {
  const bonds = [], n = atoms.length;
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    const a = atoms[i], b = atoms[j], d = Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z); if (d < 0.4) continue;
    const ca = info(a.el)[1], cb = info(b.el)[1]; let lim = ca + cb + 0.45;
    if (a.el === 'H' || b.el === 'H') { if (a.el === 'H' && b.el === 'H') continue; lim = ca + cb + 0.25; }
    const metal = !['C', 'N', 'O', 'S', 'P', 'F', 'Cl', 'Br', 'I', 'H', 'B', 'Si', 'Se'].includes(a.el) || !['C', 'N', 'O', 'S', 'P', 'F', 'Cl', 'Br', 'I', 'H', 'B', 'Si', 'Se'].includes(b.el);
    if (metal) lim = ca + cb + 0.35;
    if (d <= lim) bonds.push([i, j]);
  }
  /* a hydrogen belongs to one heavy atom only: keep the closest */
  const keep = new Set(), bestH = new Map();
  bonds.forEach(([i, j], k) => { const h = atoms[i].el === 'H' ? i : atoms[j].el === 'H' ? j : -1; if (h < 0) { keep.add(k); return; } const o = h === i ? j : i, d = Math.hypot(atoms[h].x - atoms[o].x, atoms[h].y - atoms[o].y, atoms[h].z - atoms[o].z), cur = bestH.get(h); if (!cur || d < cur.d) bestH.set(h, { k, d }); });
  for (const v of bestH.values()) keep.add(v.k);
  return bonds.filter((_, k) => keep.has(k));
}
/* ---------- PDB / PDBQT ---------- */
const WATER = new Set(['HOH', 'WAT', 'H2O', 'DOD', 'TIP', 'TIP3', 'SOL']);
/* Common crystallisation additives and ions, listed last and flagged so the real ligand comes first. */
const ADDITIVE = new Set(['SO4', 'PO4', 'GOL', 'EDO', 'PEG', 'PGE', 'PG4', 'ACT', 'ACE', 'FMT', 'DMS', 'MPD', 'TRS', 'EPE', 'MES', 'CIT', 'TLA', 'BME', 'IMD', 'NO3', 'SCN', 'CL', 'NA', 'K', 'MG', 'CA', 'ZN', 'MN', 'CD', 'NI', 'CO', 'CU', 'BR', 'IOD', 'IPA', 'NH4', 'PE4', '1PE', 'P6G', 'PGO']);
const POLY = new Set(['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL', 'MSE', 'SEC', 'PYL', 'ASH', 'GLH', 'HID', 'HIE', 'HIP', 'CYX', 'CYM', 'LYN']);
const NUC = new Set(['A', 'C', 'G', 'U', 'T', 'DA', 'DC', 'DG', 'DT', 'DU', 'ADE', 'CYT', 'GUA', 'URA', 'THY']);
function parsePDB(text) {
  const hets = new Map(), conect = new Map(), serial = new Map(); let inModel = 0, done = false, nProtein = 0;
  for (const l of String(text).split(/\r?\n/)) {
    const rec = l.slice(0, 6);
    if (rec === 'MODEL ') { inModel++; if (inModel > 1) done = true; continue; }
    if (rec === 'ENDMDL') { if (inModel >= 1) done = true; continue; }
    if (done) { if (rec === 'CONECT') {} else continue; }
    if (rec === 'CONECT') { const a = parseInt(l.slice(6, 11)); if (isNaN(a)) continue; const list = conect.get(a) || []; for (let p = 11; p + 5 <= l.length + 0 && p < 31; p += 5) { const b = parseInt(l.slice(p, p + 5)); if (!isNaN(b)) list.push(b); } conect.set(a, list); continue; }
    if (rec !== 'ATOM  ' && rec !== 'HETATM') continue;
    const alt = l[16] || ' '; if (alt !== ' ' && alt !== 'A' && alt !== '1') continue;
    const rn = l.slice(17, 20).trim(), ch = (l[21] || ' ').trim() || 'A', num = parseInt(l.slice(22, 26)), ic = (l[26] || ' ').trim(), nm = l.slice(12, 16).trim();
    const x = parseFloat(l.slice(30, 38)), y = parseFloat(l.slice(38, 46)), z = parseFloat(l.slice(46, 54)); if (isNaN(x + y + z)) continue;
    if (WATER.has(rn)) continue;
    const isPoly = (rec === 'ATOM  ' && (POLY.has(rn) || NUC.has(rn))) || (rec === 'HETATM' && rn === 'MSE');
    if (isPoly) { nProtein++; continue; }
    const key = ch + '|' + rn + '|' + num + '|' + ic; let h = hets.get(key); if (!h) { h = { key, resn: rn, chain: ch, num, ic, atoms: [], rec }; hets.set(key, h); }
    const el = elOf(l.slice(76, 78), nm), at = { serial: parseInt(l.slice(6, 11)), name: nm, el, x, y, z, occ: parseFloat(l.slice(54, 60)) || 1 };
    h.atoms.push(at); serial.set(at.serial, { h, at });
  }
  const list = [];
  for (const h of hets.values()) {
    if (h.rec === 'ATOM  ' && h.atoms.length > 60) continue;
    const ser = new Map(h.atoms.map((a, i) => [a.serial, i])), bonds = [], seen = new Map();
    for (const a of h.atoms) for (const s of conect.get(a.serial) || []) { if (!ser.has(s)) continue; const i = ser.get(a.serial), j = ser.get(s); if (i === j) continue; const k = i < j ? i + '_' + j : j + '_' + i; seen.set(k, (seen.get(k) || 0) + 1); }
    for (const k of seen.keys()) { const [i, j] = k.split('_').map(Number); bonds.push([i, j]); }
    const hasConect = bonds.length > 0, b2 = hasConect ? bonds : perceiveBonds(h.atoms);
    list.push(make({ id: h.chain + ':' + h.resn + ':' + h.num + (h.ic || ''), name: h.resn, chain: h.chain, num: h.num, atoms: h.atoms.map(a => ({ el: a.el, x: a.x, y: a.y, z: a.z, name: a.name })), bonds: b2, source: 'pdb', bondSource: hasConect ? 'CONECT' : 'distance' }));
  }
  list.sort((a, b) => (a.additive - b.additive) || (b.nHeavy - a.nHeavy));
  return { ligands: list, proteinAtoms: nProtein };
}
/* ---------- SDF / MOL ---------- */
function parseSDF(text) {
  const out = [];
  for (const rec of String(text).split(/\$\$\$\$\s*\r?\n?/)) {
    const L = rec.split(/\r?\n/); if (L.length < 5) continue; let c = L.findIndex((l, i) => i >= 3 && /V2000|V3000/.test(l)); if (c < 0) continue;
    if (/V3000/.test(L[c])) continue;
    const na = parseInt(L[c].slice(0, 3)), nb = parseInt(L[c].slice(3, 6)); if (isNaN(na) || na < 1) continue;
    const atoms = [], bonds = [];
    for (let i = 0; i < na; i++) { const l = L[c + 1 + i]; atoms.push({ x: parseFloat(l.slice(0, 10)), y: parseFloat(l.slice(10, 20)), z: parseFloat(l.slice(20, 30)), el: elOf(l.slice(31, 34), ''), name: '' }); }
    for (let i = 0; i < nb; i++) { const l = L[c + 1 + na + i]; const a = parseInt(l.slice(0, 3)) - 1, b = parseInt(l.slice(3, 6)) - 1, o = parseInt(l.slice(6, 9)); if (a >= 0 && b >= 0 && a < na && b < na) bonds.push([a, b]); void o; }
    const zs = atoms.every(a => Math.abs(a.z) < 1e-6);
    out.push(make({ id: 'sdf' + (out.length + 1), name: (L[0] || '').trim() || 'Molecule ' + (out.length + 1), atoms, bonds, source: 'sdf', flat: zs, bondSource: 'file' }));
  }
  return { ligands: out, proteinAtoms: 0 };
}
function parseMOL2(text) {
  const out = []; let cur = null, sec = '';
  for (const l of String(text).split(/\r?\n/)) {
    if (l.startsWith('@<TRIPOS>')) { sec = l.slice(9).trim().toUpperCase(); if (sec === 'MOLECULE') { cur = { name: '', atoms: [], bonds: [] }; out.push(cur); cur.expectName = true; } continue; }
    if (!cur) continue;
    if (sec === 'MOLECULE' && cur.expectName && l.trim()) { cur.name = l.trim(); cur.expectName = false; }
    else if (sec === 'ATOM') { const t = l.trim().split(/\s+/); if (t.length < 6) continue; cur.atoms.push({ name: t[1], x: +t[2], y: +t[3], z: +t[4], el: elOf(t[5].split('.')[0], t[1]) }); }
    else if (sec === 'BOND') { const t = l.trim().split(/\s+/); if (t.length < 4) continue; cur.bonds.push([+t[1] - 1, +t[2] - 1]); }
  }
  return { ligands: out.filter(m => m.atoms.length).map((m, i) => make({ id: 'mol2_' + (i + 1), name: m.name || 'Molecule ' + (i + 1), atoms: m.atoms, bonds: m.bonds.length ? m.bonds : perceiveBonds(m.atoms), source: 'mol2', bondSource: m.bonds.length ? 'file' : 'distance' })), proteinAtoms: 0 };
}
function parseXYZ(text) {
  const L = String(text).split(/\r?\n/), n = parseInt(L[0]); if (!(n > 0)) return { ligands: [], proteinAtoms: 0 };
  const atoms = []; for (let i = 0; i < n; i++) { const t = (L[2 + i] || '').trim().split(/\s+/); if (t.length < 4) continue; atoms.push({ el: elOf(t[0], t[0]), x: +t[1], y: +t[2], z: +t[3], name: '' }); }
  return { ligands: [make({ id: 'xyz1', name: (L[1] || '').trim() || 'Molecule', atoms, bonds: perceiveBonds(atoms), source: 'xyz', bondSource: 'distance' })], proteinAtoms: 0 };
}
/* guess the format from the text and parse it */
function parse(text, filename) {
  const t = String(text), f = (filename || '').toLowerCase();
  if (/\.(sdf|mol)$/.test(f) || /V2000/.test(t.slice(0, 4000)) && !/^(ATOM  |HETATM)/m.test(t)) return parseSDF(t);
  if (/\.mol2$/.test(f) || /@<TRIPOS>MOLECULE/.test(t)) return parseMOL2(t);
  if (/\.xyz$/.test(f) || /^\s*\d+\s*\r?\n.*\r?\n\s*[A-Z][a-z]?\s+-?\d/.test(t.slice(0, 400)) && !/^(ATOM  |HETATM)/m.test(t)) return parseXYZ(t);
  return parsePDB(t);
}
/* ---------- the ligand object ---------- */
function make(o) {
  const atoms = o.atoms, bonds = o.bonds || [], counts = {}; let mw = 0, nHeavy = 0;
  for (const a of atoms) { counts[a.el] = (counts[a.el] || 0) + 1; mw += info(a.el)[4]; if (a.el !== 'H') nHeavy++; }
  const rest = Object.keys(counts).filter(e => e !== 'C' && e !== 'H').sort(), order = counts.C ? ['C'].concat(counts.H ? ['H'] : [], rest) : Object.keys(counts).sort();
  const formula = order.map(e => e + (counts[e] > 1 ? counts[e] : '')).join('');
  const comps = components(atoms.length, bonds);
  return Object.assign({ chain: '', num: 0 }, o, { counts, mw, nHeavy, formula, atoms, bonds, fragments: comps.length, additive: (o.source === 'pdb' && (ADDITIVE.has(o.name) || nHeavy <= 1)) ? 1 : 0, centre: centroid(atoms) });
}
function components(n, bonds) {
  const adj = Array.from({ length: n }, () => []); for (const [a, b] of bonds) { adj[a].push(b); adj[b].push(a); }
  const seen = new Array(n).fill(-1), out = [];
  for (let i = 0; i < n; i++) { if (seen[i] >= 0) continue; const id = out.length, st = [i], mem = []; seen[i] = id; while (st.length) { const v = st.pop(); mem.push(v); for (const w of adj[v]) if (seen[w] < 0) { seen[w] = id; st.push(w); } } out.push(mem); }
  return out;
}
function centroid(atoms) { const c = [0, 0, 0]; for (const a of atoms) { c[0] += a.x; c[1] += a.y; c[2] += a.z; } const n = Math.max(1, atoms.length); return [c[0] / n, c[1] / n, c[2] / n]; }
/* write the ligand back out exactly as read (original frame) */
function toPDB(lig) {
  const pad = (s, n) => (s + '        ').slice(0, n), f = v => ('        ' + v.toFixed(3)).slice(-8); let k = 1;
  const lines = lig.atoms.map((a, i) => { const nm = a.name || (a.el + (i + 1)); return 'HETATM' + ('     ' + (k++)).slice(-5) + ' ' + (nm.length < 4 ? ' ' + pad(nm, 3) : nm.slice(0, 4)) + ' ' + pad(lig.name || 'LIG', 3).slice(0, 3) + ' ' + (lig.chain || 'A').slice(0, 1) + ('    ' + (lig.num || 1)).slice(-4) + '    ' + f(a.x) + f(a.y) + f(a.z) + '  1.00  0.00          ' + ('  ' + a.el.toUpperCase()).slice(-2); });
  const con = lig.bonds.map(([i, j]) => 'CONECT' + ('     ' + (i + 1)).slice(-5) + ('     ' + (j + 1)).slice(-5)).concat(lig.bonds.map(([i, j]) => 'CONECT' + ('     ' + (j + 1)).slice(-5) + ('     ' + (i + 1)).slice(-5)));
  return lines.join('\n') + '\n' + con.join('\n') + '\nEND\n';
}
function toSDF(lig) {
  const f = v => ('          ' + v.toFixed(4)).slice(-10), i3 = v => ('   ' + v).slice(-3);
  return (lig.name || 'ligand') + '\n  CCX Print\n\n' + i3(lig.atoms.length) + i3(lig.bonds.length) + '  0  0  0  0  0  0  0  0999 V2000\n' +
    lig.atoms.map(a => f(a.x) + f(a.y) + f(a.z) + ' ' + (a.el + '   ').slice(0, 3) + ' 0  0  0  0  0  0  0  0  0  0  0  0\n').join('') + lig.bonds.map(([a, b]) => i3(a + 1) + i3(b + 1) + '  1  0\n').join('') + 'M  END\n$$$$\n';
}
return { EL, info, elOf, parse, parsePDB, parseSDF, parseMOL2, parseXYZ, perceiveBonds, components, centroid, toPDB, toSDF, make };
});
