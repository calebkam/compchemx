/* homology.js: comparative (template based) model building in the browser.
   Backbone and conserved side chains are copied from the template through a pairwise alignment. Substituted side chains keep
   only the atoms they share with the template residue. Insertions become straight-ish CA-only loop placeholders.
   This is a starting model for inspection, not a refined structure. */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory(require('./pdb.js'), require('./align.js'));
  else root.Homology = factory(root.PDB, root.Align);
})(typeof self !== 'undefined' ? self : this, function (PDB, Align) {
'use strict';
const BB = new Set(['N', 'CA', 'C', 'O']), d3 = PDB.dist;
const cleanSeq = t => { const lines = String(t || '').split(/\r?\n/).filter(l => !l.startsWith('>')); return lines.join('').toUpperCase().replace(/[^A-Z]/g, '').replace(/[BJOUXZ]/g, 'A'); };
function idealCB(r) {
  const N = r.at.N, CA = r.at.CA, C = r.at.C, b = [CA.x - N.x, CA.y - N.y, CA.z - N.z], c = [C.x - CA.x, C.y - CA.y, C.z - CA.z];
  const a = [b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0]];
  return { n: 'CB', el: 'C', x: -0.58273431 * a[0] + 0.56802827 * b[0] - 0.54067466 * c[0] + CA.x, y: -0.58273431 * a[1] + 0.56802827 * b[1] - 0.54067466 * c[1] + CA.y, z: -0.58273431 * a[2] + 0.56802827 * b[2] - 0.54067466 * c[2] + CA.z, b: 0, occ: 1 };
}
function build(targetSeq, chain, opt) {
  opt = opt || {}; const target = cleanSeq(targetSeq), tseq = PDB.seq(chain), res = chain.residues;
  if (target.length < 5) throw new Error('Enter a target sequence of at least 5 residues.');
  const al = Align.align(target, tseq), pairs = al.pairs;
  const first = pairs.findIndex(p => p[0] >= 0 && p[1] >= 0), last = pairs.length - 1 - [...pairs].reverse().findIndex(p => p[0] >= 0 && p[1] >= 0);
  if (first < 0) throw new Error('The target and the template do not align.');
  const out = [], notes = []; let overN = 0, overC = 0, sideHave = 0, sideNeed = 0, subs = 0;
  /* pass 1: residues */
  for (let k = 0; k < pairs.length; k++) {
    const [ti, pi] = pairs[k]; if (ti < 0) continue;
    if (k < first) { overN++; continue; } if (k > last) { overC++; continue; }
    const aa = target[ti];
    if (pi < 0) { out.push({ name: PDB.O2T[aa] || 'ALA', aa, num: ti + 1, ic: '', chain: 'A', atoms: [], at: {}, ss: 'C', loop: true, ti }); continue; }
    const tr = res[pi], atoms = [], at = {}, same = tr.aa === aa;
    for (const nm of ['N', 'CA', 'C', 'O']) if (tr.at[nm]) { const a = Object.assign({}, tr.at[nm]); atoms.push(a); at[nm] = a; }
    const want = PDB.SIDE[aa] || [], have = [];
    for (const nm of want) { let a = tr.at[nm]; if (!a && nm === 'CB' && tr.at.N && tr.at.CA && tr.at.C) a = idealCB(tr); if (a) { a = Object.assign({}, a); atoms.push(a); at[nm] = a; have.push(nm); } }
    if (!same) subs++;
    sideNeed += want.length; sideHave += have.length;
    out.push({ name: PDB.O2T[aa] || 'ALA', aa, num: ti + 1, ic: '', chain: 'A', atoms, at, ss: tr.ss, loop: false, ti, tmpl: tr, same, sim: Align.score(aa, tr.aa) > 0, sideFull: have.length === want.length });
  }
  /* pass 2: loop placeholders between aligned anchors */
  const cen = PDB.geometry({ chains: [chain] }).center; let loops = 0, strained = 0, loopRes = 0;
  for (let i = 0; i < out.length; i++) {
    if (!out[i].loop) continue; let j = i; while (j < out.length && out[j].loop) j++;
    const A = out[i - 1], Bn = out[j]; if (!A || !Bn || !A.at.CA || !Bn.at.CA) { i = j; continue; }
    const a = A.at.CA, b = Bn.at.CA, L = j - i + 1, d = d3(a, b), Lc = 3.8 * L; loops++; loopRes += j - i; if (d > Lc) strained++;
    const u = [(b.x - a.x) / (d || 1), (b.y - a.y) / (d || 1), (b.z - a.z) / (d || 1)], mid = [(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2];
    let p = [mid[0] - cen[0], mid[1] - cen[1], mid[2] - cen[2]]; const dot = p[0] * u[0] + p[1] * u[1] + p[2] * u[2]; p = [p[0] - dot * u[0], p[1] - dot * u[1], p[2] - dot * u[2]];
    let pl = Math.hypot(...p); if (pl < 1e-3) { p = Math.abs(u[0]) < 0.9 ? [1 - u[0] * u[0], -u[0] * u[1], -u[0] * u[2]] : [-u[1] * u[0], 1 - u[1] * u[1], -u[1] * u[2]]; pl = Math.hypot(...p); }
    p = p.map(v => v / pl); const sag = d < Lc ? Math.sqrt(3 * d * (Lc - d) / 8) : 0;
    for (let k = i; k < j; k++) { const t = (k - i + 1) / L, h = 4 * sag * t * (1 - t); out[k].atoms = [{ n: 'CA', el: 'C', x: a.x + (b.x - a.x) * t + p[0] * h, y: a.y + (b.y - a.y) * t + p[1] * h, z: a.z + (b.z - a.z) * t + p[2] * h, b: 0, occ: 1 }]; out[k].at = { CA: out[k].atoms[0] }; }
    i = j;
  }
  const kept = out.filter(r => r.atoms.length);
  /* confidence (0 to 100, stored in the B-factor column) */
  const raw = kept.map(r => r.loop ? 25 : r.same ? 90 : r.sim ? 75 : 55);
  kept.forEach((r, i) => { let s = 0, c = 0; for (let k = -2; k <= 2; k++) if (raw[i + k] !== undefined) { s += raw[i + k]; c++; } let v = 0.6 * raw[i] + 0.4 * s / c;
    const near = (k) => kept[i + k] && kept[i + k].ti !== r.ti + k; if (!r.loop && (near(-1) || near(1) || near(-2) || near(2))) v -= 10;
    r.conf = Math.max(5, Math.min(99, v)); for (const a of r.atoms) a.b = r.conf; });
  let breaks = 0; for (let i = 1; i < kept.length; i++) if (d3(kept[i].at.CA, kept[i - 1].at.CA) > 4.5) { kept[i].breakBefore = true; breaks++; }
  /* steric clashes between non adjacent residues */
  const cell = 2.4, grid = new Map(), key = (x, y, z) => x + ',' + y + ',' + z; let clashes = 0;
  kept.forEach((r, ri) => r.atoms.forEach(a => { const k = key(Math.floor(a.x / cell), Math.floor(a.y / cell), Math.floor(a.z / cell)); (grid.get(k) || grid.set(k, []).get(k)).push([ri, a]); }));
  for (const [k, list] of grid) { const [cx, cy, cz] = k.split(',').map(Number);
    for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) { const o = grid.get(key(cx + dx, cy + dy, cz + dz)); if (!o) continue;
      for (const [ri, a] of list) for (const [rj, b] of o) if (rj > ri + 1 && d3(a, b) < 2.2) clashes++; } }
  const n = kept.length, alignedN = kept.filter(r => !r.loop).length, mean = n ? kept.reduce((s, r) => s + r.conf, 0) / n : 0;
  const q = al.identity >= 0.6 ? 'High: close homologue, the backbone is likely reliable' : al.identity >= 0.35 ? 'Medium: usable core, check loops and substituted side chains' : al.identity >= 0.2 ? 'Low: twilight-zone similarity, treat the fold as a hypothesis' : 'Very low: unlikely to be a reliable model';
  if (overN || overC) notes.push((overN + overC) + ' target residue' + (overN + overC > 1 ? 's' : '') + ' at the ends have no template and are not modelled (' + overN + ' N-terminal, ' + overC + ' C-terminal).');
  if (loops) notes.push(loopRes + ' inserted residue' + (loopRes > 1 ? 's' : '') + ' in ' + loops + ' loop' + (loops > 1 ? 's' : '') + ' are Cα-only placeholders on an arc between their neighbours' + (strained ? ' (' + strained + ' span a gap that is longer than a chain of that length can reach)' : '') + '.');
  if (breaks) notes.push(breaks + ' chain break' + (breaks > 1 ? 's' : '') + ' where template residues have no counterpart in the target.');
  if (sideNeed > sideHave) notes.push('Substituted side chains keep only the atoms shared with the template residue (' + Math.round(100 * sideHave / sideNeed) + '% of side-chain atoms present). Complete and refine them with a side-chain packer or energy minimisation before using the model quantitatively.');
  const model = { chains: [{ id: 'A', residues: kept }], hets: opt.ligands === false ? [] : (opt.hets || []), title: 'Homology model', header: 'COMPARATIVE MODEL' };
  return { model, alignment: al, target, stats: { identity: al.identity, similarity: al.similarity, alignedColumns: al.aligned, modelled: n, targetLength: target.length, coverage: n / target.length, aligned: alignedN, loops, loopResidues: loopRes, breaks, clashes, substituted: subs, sideChainCompleteness: sideNeed ? sideHave / sideNeed : 1, meanConfidence: mean, quality: q }, notes };
}
/* a reproducible divergent target for trying the tool: substitutions (mostly conservative), one deletion and one insertion */
function testTarget(seq, o) {
  o = o || {}; let s = (o.seed || 7) >>> 0; const rnd = () => (s = (s * 1664525 + 1013904223) >>> 0) / 4294967296, G = ['ILVM', 'FYW', 'KRH', 'DE', 'NQ', 'ST', 'AG'], all = 'ACDEFGHIKLMNPQRSTVWY';
  let out = ''; for (const c of seq) { if (rnd() < (o.sub === undefined ? 0.3 : o.sub)) { const g = G.find(x => x.includes(c)); out += rnd() < 0.7 && g ? g[Math.floor(rnd() * g.length)] : all[Math.floor(rnd() * 20)]; } else out += c; }
  const at = Math.floor(out.length * 0.4); out = out.slice(0, at) + out.slice(at + 4) ; const ins = Math.floor(out.length * 0.7); return out.slice(0, ins) + 'GSGSG' + out.slice(ins);
}
return { build, cleanSeq, testTarget };
});
