/* ligands.js: docked-ligand SDF reading and pose RMSD for CCX Protein. UMD. */
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(); else root.Lig = f(); })(typeof self !== 'undefined' ? self : this, function () {
'use strict';
const RC = { H: 0.31, C: 0.76, N: 0.71, O: 0.66, S: 1.05, P: 1.07, Se: 1.2, F: 0.57, Cl: 1.02, Br: 1.2, I: 1.39 };
const fixEl = s => { s = String(s).trim(); return s ? s[0].toUpperCase() + s.slice(1).toLowerCase() : 'C'; };
/* V2000 SDF or MOL with one or more records. Returns [{name, atoms:[{el,x,y,z}], bonds:[[i,j,order]], props}] */
function parseSDF(text) {
  const out = [], recs = String(text).replace(/\r/g, '').split(/^\$\$\$\$\s*$/m);
  for (const rec of recs) {
    const ln = rec.replace(/^\n+(?=.*\n.*\n.*V2000)/, '').split('\n'); let k = ln.findIndex((l, i) => i < 6 && /V2000/.test(l)); if (k < 0) continue;
    while (k < 3) { ln.unshift(''); k++; }
    const na = parseInt(ln[k].substr(0, 3)), nb = parseInt(ln[k].substr(3, 3)); if (!(na > 0)) continue;
    const atoms = [], bonds = [];
    for (let i = 0; i < na; i++) { const l = ln[k + 1 + i] || ''; atoms.push({ x: parseFloat(l.substr(0, 10)), y: parseFloat(l.substr(10, 10)), z: parseFloat(l.substr(20, 10)), el: fixEl(l.substr(31, 3)) }); }
    for (let i = 0; i < nb; i++) { const l = ln[k + 1 + na + i] || ''; bonds.push([parseInt(l.substr(0, 3)) - 1, parseInt(l.substr(3, 3)) - 1, parseInt(l.substr(6, 3)) || 1]); }
    if (atoms.some(a => !isFinite(a.x + a.y + a.z))) continue;
    const props = {}; for (let i = k + 1 + na + nb; i < ln.length; i++) { const m = /^>\s*<([^>]+)>/.exec(ln[i]); if (m) props[m[1].trim()] = (ln[i + 1] || '').trim(); }
    out.push({ name: (ln[0] || '').trim(), atoms, bonds, props });
  }
  return out;
}
/* A number to show beside a pose: the first property that looks like a docking score. */
function scoreOf(props) {
  for (const k of Object.keys(props)) if (/score|energy|affinity|kj|kcal|dg/i.test(k)) { const v = parseFloat(props[k]); if (isFinite(v)) return { key: k, v }; }
  return null;
}
const heavy = m => { const idx = [], map = {}; m.atoms.forEach((a, i) => { if (a.el !== 'H') { map[i] = idx.length; idx.push(i); } });
  const adj = idx.map(() => []); for (const [a, b] of m.bonds) if (map[a] !== undefined && map[b] !== undefined) { adj[map[a]].push(map[b]); adj[map[b]].push(map[a]); }
  return { atoms: idx.map(i => m.atoms[i]), adj }; };
/* Bonds from distances, for a ligand taken from a PDB file. */
function perceive(atoms) {
  const bonds = []; for (let i = 0; i < atoms.length; i++) for (let j = i + 1; j < atoms.length; j++) { const a = atoms[i], b = atoms[j], d = Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z); if (d > 0.4 && d < (RC[a.el] || 0.8) + (RC[b.el] || 0.8) + 0.3) bonds.push([i, j, 1]); }
  return bonds; }
/* RMSD in place (no superposition, as docking convention) over heavy atoms. If atom order already matches, that mapping is used when it is the best found;
   otherwise the minimum over graph-equivalent mappings (symmetry) is taken. Returns { rmsd, n, how } or { error }. */
function rmsd(A, B, cap) {
  const a = heavy(A), b = heavy(B), n = a.atoms.length; cap = cap || 50000;
  if (!n || n !== b.atoms.length) return { error: 'The two ligands have different numbers of heavy atoms (' + n + ' and ' + b.atoms.length + '), so they are not the same compound.' };
  const ce = {}; a.atoms.forEach(x => ce[x.el] = (ce[x.el] || 0) + 1); b.atoms.forEach(x => ce[x.el] = (ce[x.el] || 0) - 1);
  if (Object.values(ce).some(v => v)) return { error: 'The two ligands have different elements, so they are not the same compound.' };
  const sq = (i, j) => { const p = a.atoms[i], q = b.atoms[j]; return (p.x - q.x) ** 2 + (p.y - q.y) ** 2 + (p.z - q.z) ** 2; };
  const order = [], seen = new Array(n).fill(false);
  for (let s = 0; s < n; s++) { if (seen[s]) continue; seen[s] = true; const q = [s]; while (q.length) { const u = q.shift(); order.push(u); for (const v of a.adj[u]) if (!seen[v]) { seen[v] = true; q.push(v); } } }
  const map = new Array(n).fill(-1), used = new Array(n).fill(false); let best = Infinity, nodes = 0, bestMap = null;
  const ok = (i, j) => a.atoms[i].el === b.atoms[j].el && a.adj[i].length === b.adj[j].length && a.adj[i].every(v => map[v] < 0 || b.adj[j].includes(map[v]));
  (function go(d, acc) {
    if (nodes++ > cap || acc >= best) return; if (d === n) { best = acc; bestMap = map.slice(); return; }
    const i = order[d], nb = a.adj[i].find(v => map[v] >= 0), cands = nb !== undefined ? b.adj[map[nb]] : b.atoms.map((_, j) => j);
    const cl = cands.filter(j => !used[j] && ok(i, j)).sort((x, y) => sq(i, x) - sq(i, y));
    for (const j of cl) { map[i] = j; used[j] = true; go(d + 1, acc + sq(i, j)); map[i] = -1; used[j] = false; }
  })(0, 0);
  if (!isFinite(best)) return { error: 'The two ligands have the same formula but different bonding, so they are not the same compound.' };
  return { rmsd: Math.sqrt(best / n), n, capped: nodes > cap, perAtom: bestMap.map((j, i) => Math.sqrt(sq(i, j))) };
}
const grade = r => r <= 1.8 ? 'good' : r <= 2.2 ? 'fair' : 'poor';
return { parseSDF, scoreOf, perceive, rmsd, grade, heavy };
});
