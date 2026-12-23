/* Score breakdown, pose clusters and ranking robustness. */
const fs = require('fs'), C = require('../chem.js'), D = require('../dock.js');
let pass = 0, fail = 0; const ok = (c, m) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };
(async () => {
  const rec = D.prepareReceptor(D.parsePDB(fs.readFileSync(__dirname + '/../data/1iep.pdb', 'utf8')), {});
  const mol = C.prepare(C.parseMol(fs.readFileSync(__dirname + '/../data/imatinib.sdf', 'utf8'))), lig = D.prepareLigand(mol);
  const box = { c: D.centroid(lig.heavy.map(i => mol.atoms[i])), s: [24, 24, 24] }, G = await D.buildGrids(rec, box, [...new Set(lig.types.filter(Boolean))], { spacing: 0.5 });
  const r = await D.dockLigand(lig, G, { runs: 4, seed: 5, modes: 6, range: 6 }, {}), W = D.W;
  ok(r.modes.length >= 2, 'poses returned');
  for (const m of r.modes) {
    const u = m.bd.u, inter = W.g1 * u.g1 + W.g2 * u.g2 + W.rep * u.rep + W.hyd * u.hyd + W.hb * u.hb;
    ok(Math.abs(inter - m.bd.inter) < 1e-6 * (1 + Math.abs(inter)), 'term sum equals inter energy (' + inter.toFixed(4) + ' vs ' + m.bd.inter.toFixed(4) + ')');
    ok(Math.abs((m.bd.inter + m.bd.intra - m.bd.intraRef) / m.bd.div - m.kcal) < 1e-9, 'reported score = (inter+intra-ref)/divisor');
    ok(m.bd.div === 1 + W.rot * lig.nt, 'divisor uses the rotor count');
    ok(m.cluster >= 1, 'cluster assigned');
  }
  ok(r.modes[0].cluster === 1, 'best pose is in cluster 1');
  const rb = D.rescoreRobust(r.modes, lig.nt, { n: 100 });
  ok(rb && rb.length === r.modes.length && rb.every(x => x.meanRank >= 1 && x.top1 >= 0 && x.top1 <= 1), 'robustness result shape');
  ok(Math.abs(rb.reduce((s, x) => s + x.top1, 0) - 1) < 1e-9, 'top-1 fractions sum to 1');
  const r0 = D.rescoreRobust(r.modes, lig.nt, { n: 50, frac: 0 }); ok(r0[0].top1 === 1, 'no perturbation keeps the best pose first');
  console.log(pass + ' passed, ' + fail + ' failed'); process.exit(fail ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
