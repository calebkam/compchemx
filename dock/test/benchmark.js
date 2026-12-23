#!/usr/bin/env node
/* CCX Dock benchmark: redock the crystal ligand of each complex and report pose success and score-versus-experiment correlation.
 *
 *   node dock/test/benchmark.js [manifest.csv] [--runs 32] [--effort 1] [--seeds 1] [--out results.csv]
 *
 * manifest.csv has a header row and these columns (extra columns are ignored):
 *   pdb      path to the PDB file (relative to the manifest)
 *   ligand   residue name of the bound ligand, for example STI, or the path to an SDF/MOL file holding the ligand in its crystal pose
 *   chain    optional chain ID, when the residue name occurs more than once
 *   exp_dG   optional experimental binding free energy in kcal/mol (negative), or
 *   pK       optional pKd, pKi or pIC50 (converted with dG = -1.364 x pK at 25 C)
 *   name     optional label
 * Pose success: the top-ranked pose is within 2 A of the crystal pose (symmetry-aware heavy-atom RMSD).
 * Scoring power: Pearson and Spearman correlation of score against experiment, over rows that have it. */
const fs = require('fs'), path = require('path'), C = require('../chem.js'), D = require('../dock.js');
const args = process.argv.slice(2), opt = { runs: 32, effort: 1, seeds: 1, out: '' }, files = [];
for (let i = 0; i < args.length; i++) { const a = args[i]; if (a === '--runs') opt.runs = +args[++i]; else if (a === '--effort') opt.effort = +args[++i]; else if (a === '--seeds') opt.seeds = +args[++i]; else if (a === '--out') opt.out = args[++i]; else files.push(a); }
const manifest = files[0] || path.join(__dirname, 'benchmark.example.csv');
const split = l => { const o = []; let c = '', q = false; for (const ch of l) { if (ch === '"') q = !q; else if (ch === ',' && !q) { o.push(c); c = ''; } else c += ch; } o.push(c); return o.map(s => s.trim()); };
const rows = fs.readFileSync(manifest, 'utf8').split(/\r?\n/).filter(l => l.trim() && !l.startsWith('#')).map(split), head = rows.shift().map(s => s.toLowerCase());
const col = n => head.indexOf(n);
const pearson = (x, y) => { const n = x.length, mx = x.reduce((a, b) => a + b, 0) / n, my = y.reduce((a, b) => a + b, 0) / n; let sxy = 0, sxx = 0, syy = 0; for (let i = 0; i < n; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; syy += (y[i] - my) ** 2; } return sxy / Math.sqrt(sxx * syy); };
const rank = v => { const o = v.map((x, i) => i).sort((a, b) => v[a] - v[b]), r = []; o.forEach((i, k) => r[i] = k + 1); return r; };
(async () => {
  const out = [['name', 'pdb', 'ligand', 'heavy_atoms', 'rotors', 'top_score_kcal', 'top_rmsd_A', 'best_rmsd_A', 'crystal_like_rank', 'exp_dG_kcal', 'seconds']];
  for (const r of rows) {
    const get = n => col(n) >= 0 ? r[col(n)] : '', pdbPath = path.resolve(path.dirname(manifest), get('pdb')), res = get('ligand'), chain = get('chain'), name = get('name') || path.basename(pdbPath) + ' ' + res;
    let dG = get('exp_dg') !== '' ? parseFloat(get('exp_dg')) : (get('pk') !== '' ? -1.364 * parseFloat(get('pk')) : NaN);
    try {
      const atoms = D.parsePDB(fs.readFileSync(pdbPath, 'utf8')); let mol;
      if (/\.(sdf|mol)$/i.test(res)) mol = C.prepare(C.parseMol(fs.readFileSync(path.resolve(path.dirname(manifest), res), 'utf8')));
      else { const g = D.hetGroups(atoms).find(h => h.res === res && (!chain || h.chain === chain)); if (!g) throw new Error('ligand ' + res + (chain ? ' chain ' + chain : '') + ' not found'); mol = C.prepare(C.fromHet(g.atoms)); }
      const lig = D.prepareLigand(mol), rec = D.prepareReceptor(atoms, {});
      const hv = lig.heavy.map(i => [mol.atoms[i].x, mol.atoms[i].y, mol.atoms[i].z]), box = D.boxFromPoints(hv, 12, 20), ref = mol.atoms.map(a => [a.x, a.y, a.z]);
      const G = await D.buildGrids(rec, box, [...new Set(lig.types.filter(Boolean))], { spacing: 0.375 }), t0 = Date.now(); let best = null;
      for (let s = 0; s < opt.seeds; s++) { const res1 = await D.dockLigand(lig, G, { runs: opt.runs, effort: opt.effort, modes: 9, range: 3, seed: 1 + s * 1000 }, {}); if (!best || res1.modes[0].kcal < best.modes[0].kcal) best = res1; }
      const rm = best.modes.map(m => D.symRmsd(lig, m.pos, ref)), bi = rm.indexOf(Math.min(...rm));
      out.push([name, path.basename(pdbPath), res, lig.heavy.length, lig.nt, best.modes[0].kcal.toFixed(2), rm[0].toFixed(2), rm[bi].toFixed(2), bi + 1, isFinite(dG) ? dG.toFixed(2) : '', ((Date.now() - t0) / 1000).toFixed(1)]);
      console.log(name.padEnd(28), 'score', best.modes[0].kcal.toFixed(2), ' top RMSD', rm[0].toFixed(2), ' best-pose RMSD', rm[bi].toFixed(2), '(pose ' + (bi + 1) + ')', isFinite(dG) ? ' exp ' + dG.toFixed(2) : '');
    } catch (e) { console.log(name.padEnd(28), 'skipped: ' + e.message); out.push([name, path.basename(pdbPath), res, '', '', '', '', '', '', '', 'skipped: ' + e.message]); }
  }
  const ok = out.slice(1).filter(r => r[6] !== ''), n = ok.length; if (!n) { console.log('No complexes were docked.'); process.exit(1); }
  const top = ok.filter(r => +r[6] <= 2).length, bst = ok.filter(r => +r[7] <= 2).length;
  console.log('\nComplexes docked: ' + n + ' | runs ' + opt.runs + ', effort ' + opt.effort + ', seeds ' + opt.seeds);
  console.log('Top-ranked pose within 2 A of crystal: ' + top + '/' + n + ' (' + Math.round(100 * top / n) + '%)');
  console.log('Any kept pose within 2 A of crystal:   ' + bst + '/' + n + ' (' + Math.round(100 * bst / n) + '%)');
  console.log('Mean top-pose RMSD: ' + (ok.reduce((s, r) => s + +r[6], 0) / n).toFixed(2) + ' A');
  const ex = ok.filter(r => r[9] !== '');
  if (ex.length >= 3) { const x = ex.map(r => +r[5]), y = ex.map(r => +r[9]); console.log('Scoring power over ' + ex.length + ' complexes with experimental data: Pearson R ' + pearson(x, y).toFixed(2) + ', Spearman rho ' + pearson(rank(x), rank(y)).toFixed(2) + ', RMSE ' + Math.sqrt(x.reduce((s, v, i) => s + (v - y[i]) ** 2, 0) / x.length).toFixed(2) + ' kcal/mol'); }
  else console.log('Scoring power: needs at least 3 complexes with exp_dG or pK in the manifest.');
  if (opt.out) { fs.writeFileSync(opt.out, out.map(r => r.join(',')).join('\n')); console.log('Wrote ' + opt.out); }
})().catch(e => { console.error(e); process.exit(1); });
