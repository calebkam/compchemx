const fs = require('fs'), path = require('path'), PDB = require('../pdb.js');
let pass = 0, fail = 0; const ok = (c, m) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };
const text = fs.readFileSync(path.join(__dirname, '../../dock/data/1iep.pdb'), 'utf8');
{ const M = PDB.parse(text);
  ok(M.chains.length >= 1 && M.chains[0].residues.length > 200, 'parses chains (' + M.chains.map(c => c.id + ':' + c.residues.length) + ')');
  const s = PDB.seq(M.chains[0]); ok(/^[ACDEFGHIKLMNPQRSTVWY]+$/.test(s), 'sequence letters');
  ok(PDB.mw(s) > 25000 && PDB.mw(s) < 45000, 'MW plausible ' + PDB.mw(s).toFixed(0));
  ok(PDB.pI(s) > 4 && PDB.pI(s) < 11, 'pI plausible ' + PDB.pI(s).toFixed(2));
  const n = PDB.dssp(M); ok(n > 200, 'dssp ran');
  let h = 0, e = 0, t = 0; for (const c of M.chains) for (const r of c.residues) { t++; if (r.ss === 'H') h++; if (r.ss === 'E') e++; }
  ok(h / t > 0.25 && h / t < 0.55 && e / t > 0.08 && e / t < 0.25, 'Abl kinase 1IEP: helix ' + h + ', strand ' + e + ' of ' + t + ' residues is plausible');
  for (const f of ['1A8O', '2BEG']) { /* compare with the HELIX / SHEET records written by the depositors */
    const X = PDB.parse(fs.readFileSync(path.join(__dirname, 'fixtures', f + '.pdb'), 'utf8')); PDB.dssp(X);
    let a = 0, tot = 0; for (const c of X.chains) for (const r of c.residues) { tot++; if (r.ss === r.ssFile) a++; }
    ok(a / tot > 0.9, f + ': DSSP matches file records (' + (100 * a / tot).toFixed(1) + '%)'); }
  const g = PDB.geometry(M); ok(g.rg > 12 && g.rg < 30, 'Rg plausible ' + g.rg.toFixed(1));
  const back = PDB.parse(PDB.write(M)); ok(back.chains[0].residues.length === M.chains[0].residues.length, 'write/parse round trip');
}
{ /* homology */
  const PDB2 = PDB, H = require('../homology.js'), M = PDB2.parse(text), ch = M.chains[0], tseq = PDB2.seq(ch);
  let tb = 0; for (let i = 1; i < ch.residues.length; i++) if (PDB.dist(ch.residues[i].at.CA, ch.residues[i - 1].at.CA) > 4.5) tb++;
  const self = H.build(tseq, ch);
  ok(self.stats.identity === 1 && self.stats.coverage === 1 && self.stats.loops === 0 && self.stats.breaks === tb, 'self model: identity 100%, full coverage, no loops, only the template\'s own chain breaks');
  let maxd = 0; self.model.chains[0].residues.forEach((r, i) => { const o = ch.residues[i]; maxd = Math.max(maxd, PDB.dist(r.at.CA, o.at.CA)); }); ok(maxd < 1e-6, 'self model reproduces the template Calpha positions');
  ok(self.stats.sideChainCompleteness > 0.99, 'self model keeps all side-chain atoms');
  const tgt = H.testTarget(tseq), r = H.build(tgt, ch);
  ok(r.stats.identity > 0.6 && r.stats.identity < 0.9, 'divergent target identity ' + (100 * r.stats.identity).toFixed(0) + '%');
  ok(r.stats.loops >= 1 && r.stats.loopResidues === 5, 'inserted GSGSG becomes a 5-residue loop placeholder');
  ok(r.stats.breaks > tb, 'deleted stretch adds a chain break');
  ok(r.stats.substituted > 20 && r.stats.sideChainCompleteness < 1, 'substitutions truncate side chains');
  const back = PDB.parse(PDB.write(r.model)); ok(back.chains[0].residues.length === r.stats.modelled, 'model writes to PDB and reads back');
  console.log('  model: ' + JSON.stringify(Object.assign({}, r.stats, { quality: undefined })));
  let thrown = false; try { H.build('MKV', ch); } catch (e) { thrown = true; } ok(thrown, 'short target rejected');
}
{ /* surface */
  const Sf = require('../surface.js'), M = PDB.parse(text), at = Sf.atomsOf(M), t0 = Date.now(), sf = Sf.build(at);
  ok(sf && sf.nV > 5000 && sf.idx.length > 3 * 10000, 'surface has vertices and triangles (' + sf.nV + ' v, ' + sf.idx.length / 3 + ' t, ' + (Date.now() - t0) + ' ms)');
  const A = Sf.area(sf); ok(A > 8000 && A < 20000, 'Abl kinase surface area plausible (' + A.toFixed(0) + ' A^2)');
  /* every vertex lies near the atoms: between 0.5 and 3.5 A from the nearest atom surface */
  let bad = 0; const step = Math.max(1, Math.floor(sf.nV / 400)); for (let v = 0; v < sf.nV; v += step) { let md = 1e9; for (const a of at) { const d = Math.hypot(a.x - sf.pos[3 * v], a.y - sf.pos[3 * v + 1], a.z - sf.pos[3 * v + 2]) - a.r; if (d < md) md = d; } if (md < -0.3 || md > 2.6) bad++; }
  ok(bad < 8, 'surface vertices sit close to the atom surface (' + bad + ' outliers)');
  let nz = 0; for (let v = 0; v < sf.nV; v++) { const l = Math.hypot(sf.nor[3 * v], sf.nor[3 * v + 1], sf.nor[3 * v + 2]); if (Math.abs(l - 1) < 1e-3) nz++; } ok(nz > 0.99 * sf.nV, 'unit normals');
  /* outward normals: moving a little along the normal increases the distance from the centroid for most vertices of a compact protein */
  const gm = PDB.geometry(M).center; let out = 0; for (let v = 0; v < sf.nV; v++) { const x = sf.pos[3 * v] - gm[0], y = sf.pos[3 * v + 1] - gm[1], z = sf.pos[3 * v + 2] - gm[2]; if (x * sf.nor[3 * v] + y * sf.nor[3 * v + 1] + z * sf.nor[3 * v + 2] > 0) out++; } ok(out > 0.7 * sf.nV, 'normals point outward (' + (100 * out / sf.nV).toFixed(0) + '%)');
  const hc = Sf.hydrophobicColors(sf, at), mn = Math.min(...hc.val), mx = Math.max(...hc.val); ok(mn < -1 && mx > 0.5, 'hydrophobicity spans polar and apolar patches (' + mn.toFixed(1) + ' to ' + mx.toFixed(1) + ')');
  const sites = Sf.chargeSites(M, 7.4), net = sites.reduce((s, x) => s + x.q, 0); ok(sites.length > 50 && Math.abs(net) < 30, 'charge sites found (' + sites.length + ', net ' + net.toFixed(1) + ')');
  const ec = Sf.electrostaticColors(sf, sites); ok(Math.min(...ec.val) < 0 && Math.max(...ec.val) > 0, 'electrostatic map has positive and negative regions');
}
{ /* cartoon */
  const C = require('../cartoon.js'), M = PDB.parse(text); PDB.dssp(M); const g = C.build(M, () => [1, 0, 0]);
  ok(g.pos.length > 3 * 20000 && g.idx.length % 3 === 0, 'cartoon mesh built (' + g.pos.length / 3 + ' vertices)');
  let bad = 0; for (const v of g.pos) if (!isFinite(v)) bad++; for (const v of g.nor) if (!isFinite(v)) bad++; ok(bad === 0, 'cartoon has no NaN values');
  let mx = 0; for (const i of g.idx) mx = Math.max(mx, i); ok(mx < g.pos.length / 3, 'cartoon indices in range');
  const gm = PDB.geometry(M).center; let far = 0; for (let i = 0; i < g.pos.length; i += 3) if (Math.hypot(g.pos[i] - gm[0], g.pos[i + 1] - gm[1], g.pos[i + 2] - gm[2]) > 60) far++; ok(far === 0, 'cartoon stays near the protein');
}
console.log(pass + ' passed, ' + fail + ' failed'); process.exit(fail ? 1 : 0);
