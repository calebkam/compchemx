/* compare.js: check a model against a known (experimental) structure.
   Aligns the model chain to the best matching reference chain, superposes the alpha carbons (Horn's quaternion method, with
   TM-score and GDT style searches) and reports RMSD, GDT_TS, TM-score, per-residue deviation, side-chain RMSD and secondary
   structure agreement. */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(require('./pdb.js'), require('./align.js')); else root.Compare = factory(root.PDB, root.Align); })(typeof self !== 'undefined' ? self : this, function (PDB, Align) {
'use strict';
/* Jacobi eigen decomposition of a symmetric 4x4 matrix: returns the eigenvector of the largest eigenvalue */
function topEigen4(M) {
  const A = M.map(r => r.slice()), V = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0; for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) off += A[i][j] * A[i][j]; if (off < 1e-22) break;
    for (let p = 0; p < 3; p++) for (let q = p + 1; q < 4; q++) {
      if (Math.abs(A[p][q]) < 1e-30) continue;
      const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 4; k++) { const akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq; }
      for (let k = 0; k < 4; k++) { const apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk; }
      for (let k = 0; k < 4; k++) { const vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq; }
    }
  }
  let b = 0; for (let i = 1; i < 4; i++) if (A[i][i] > A[b][b]) b = i;
  return { val: A[b][b], vec: [V[0][b], V[1][b], V[2][b], V[3][b]] };
}
/* least-squares fit of A[idx] onto B[idx]: x' = R (x - ca) + cb */
function fit(A, B, idx) {
  const n = idx.length; if (n < 3) return null;
  const ca = [0, 0, 0], cb = [0, 0, 0]; for (const i of idx) for (let k = 0; k < 3; k++) { ca[k] += A[i][k]; cb[k] += B[i][k]; } for (let k = 0; k < 3; k++) { ca[k] /= n; cb[k] /= n; }
  let Sxx = 0, Sxy = 0, Sxz = 0, Syx = 0, Syy = 0, Syz = 0, Szx = 0, Szy = 0, Szz = 0, ga = 0, gb = 0;
  for (const i of idx) { const x = A[i][0] - ca[0], y = A[i][1] - ca[1], z = A[i][2] - ca[2], u = B[i][0] - cb[0], v = B[i][1] - cb[1], w = B[i][2] - cb[2];
    Sxx += x * u; Sxy += x * v; Sxz += x * w; Syx += y * u; Syy += y * v; Syz += y * w; Szx += z * u; Szy += z * v; Szz += z * w; ga += x * x + y * y + z * z; gb += u * u + v * v + w * w; }
  const N = [[Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx], [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz], [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy], [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz]];
  const e = topEigen4(N), [q0, q1, q2, q3] = e.vec;
  const R = [[q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)], [2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)], [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3]];
  return { R, ca, cb, rmsd: Math.sqrt(Math.max(0, (ga + gb - 2 * e.val) / n)) };
}
const apply = (f, p) => { const x = p[0] - f.ca[0], y = p[1] - f.ca[1], z = p[2] - f.ca[2]; return [f.R[0][0] * x + f.R[0][1] * y + f.R[0][2] * z + f.cb[0], f.R[1][0] * x + f.R[1][1] * y + f.R[1][2] * z + f.cb[1], f.R[2][0] * x + f.R[2][1] * y + f.R[2][2] * z + f.cb[2]]; };
/* inverse: reference coordinates into the model frame */
const applyInv = (f, p) => { const x = p[0] - f.cb[0], y = p[1] - f.cb[1], z = p[2] - f.cb[2]; return [f.R[0][0] * x + f.R[1][0] * y + f.R[2][0] * z + f.ca[0], f.R[0][1] * x + f.R[1][1] * y + f.R[2][1] * z + f.ca[1], f.R[0][2] * x + f.R[1][2] * y + f.R[2][2] * z + f.ca[2]]; };
const dists = (A, B, f) => A.map((a, i) => { const p = apply(f, a), b = B[i]; return Math.hypot(p[0] - b[0], p[1] - b[1], p[2] - b[2]); });
/* iterative seed search (as in TM-score and LGA): superpose a seed set, keep pairs within cut, repeat; return the best score */
function search(A, B, cut, score) {
  const n = A.length; let best = null; const seen = new Set();
  const lens = [n, n >> 1, n >> 2, 8].filter((l, i, a) => l >= 4 && l <= n && a.indexOf(l) === i);
  for (const L of lens) { const step = Math.max(1, L >> 1);
    for (let s = 0; s + L <= n; s += step) {
      let idx = []; for (let i = s; i < s + L; i++) idx.push(i);
      for (let it = 0; it < 20; it++) {
        const f = fit(A, B, idx); if (!f) break; const d = dists(A, B, f), val = score(d); if (!best || val > best.val) best = { f, val, d };
        let nx = []; for (let i = 0; i < n; i++) if (d[i] < cut) nx.push(i);
        if (nx.length < 3) { nx = d.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]).slice(0, 3).map(x => x[1]); }
        const key = nx.join(','); if (key === idx.join(',') || seen.has(key + '|' + cut)) break; seen.add(key + '|' + cut); idx = nx;
      }
    } }
  return best;
}
const caOf = r => [r.at.CA.x, r.at.CA.y, r.at.CA.z];
function verdict(s) {
  if (s.tm < 0.5) return 'Different fold: the model does not match the reference (TM-score below 0.5).';
  if (s.gdt >= 90 && s.rmsdCore <= 1.5) return 'Very close to the reference: the backbone is essentially correct.';
  if (s.gdt >= 70) return 'Good: the overall fold and most of the backbone agree with the reference. Check the red and orange regions.';
  if (s.gdt >= 50) return 'Fair: the fold is right but parts of the backbone are displaced. Loops and termini are the usual cause.';
  return 'Poor: the fold is recognisable (TM-score above 0.5) but much of the backbone is displaced.';
}
/* rank a score: 0 excellent, 1 good, 2 fair, 3 poor */
const RANK = ['excellent', 'good', 'fair', 'poor'], LABEL = ['Excellent match', 'Good match', 'Fair match', 'Poor match'];
const rankHi = (v, a, b, c) => v >= a ? 0 : v >= b ? 1 : v >= c ? 2 : 3, rankLo = (v, a, b, c) => v <= a ? 0 : v <= b ? 1 : v <= c ? 2 : 3;
function grade(s) {
  const g = rankHi(s.gdt, 90, 70, 50), t = rankHi(s.tm, 0.9, 0.7, 0.5), r = rankLo(s.rmsdAll, 1.5, 3, 5), o = Math.max(g, t);
  return { overall: RANK[o], label: s.tm < 0.5 ? 'No match: different fold' : LABEL[o], gdt: RANK[g], tm: RANK[t], rmsd: RANK[r], level: o };
}
/* model: a parsed structure (its first chain, or opt.modelChain index); ref: a parsed experimental structure. Sets r.dev on the model residues. */
function compare(model, ref, opt) {
  opt = opt || {};
  const mch = model.chains[opt.modelChain || 0]; if (!mch) throw new Error('The model has no chains.');
  if (!ref || !ref.chains || !ref.chains.length) throw new Error('No protein chains found in the reference structure.');
  const mseq = PDB.seq(mch); let pick = null;
  ref.chains.forEach((rc, i) => { if (opt.chain && rc.id !== opt.chain) return; const al = Align.align(mseq, PDB.seq(rc)); const sc = al.matches * 4 + al.similarity * al.aligned; if (!pick || sc > pick.sc) pick = { rc, al, sc, i }; });
  if (!pick) throw new Error('Chain ' + opt.chain + ' is not in the reference structure.');
  const rch = pick.rc, al = pick.al, P = [], Q = [], mr = [], rr = [];
  for (const [ti, pi] of al.pairs) { if (ti < 0 || pi < 0) continue; const a = mch.residues[ti], b = rch.residues[pi]; if (!a.at.CA || !b.at.CA) continue; P.push(caOf(a)); Q.push(caOf(b)); mr.push(a); rr.push(b); }
  if (P.length < 8) throw new Error('Only ' + P.length + ' residues could be aligned to the reference, too few to compare. Check that the reference is the same protein.');
  const Lref = rch.residues.length, d0 = Math.max(0.5, 1.24 * Math.cbrt(Math.max(Lref, 19) - 15) - 1.8);
  const all = fit(P, Q, P.map((_, i) => i)), rmsdAll = all.rmsd;
  const tmS = search(P, Q, Math.max(d0, 4.5), d => d.reduce((s, x) => s + 1 / (1 + (x / d0) * (x / d0)), 0) / Lref);
  const fr = [1, 2, 4, 8].map(c => search(P, Q, c, d => d.reduce((s, x) => s + (x <= c ? 1 : 0), 0)));
  const gdt = 100 * fr.reduce((s, b) => s + b.val / Lref, 0) / 4, within = [1, 2, 4, 8].map((c, i) => fr[i].val / P.length);
  const core = fr[2], coreIdx = []; core.d.forEach((x, i) => { if (x <= 4) coreIdx.push(i); });
  const rmsdCore = Math.sqrt(coreIdx.reduce((s, i) => s + core.d[i] * core.d[i], 0) / Math.max(1, coreIdx.length));
  const f = tmS.f, d = tmS.d;
  for (const r of mch.residues) delete r.dev; mr.forEach((r, i) => { r.dev = d[i]; });
  /* side chains of identical residues under the same superposition, and secondary structure agreement */
  let sc2 = 0, scN = 0, scRes = 0; mr.forEach((a, i) => { const b = rr[i]; if (a.aa !== b.aa || a.loop) return; let used = false; for (const nm of (PDB.SIDE[a.aa] || [])) { const x = a.at[nm], y = b.at[nm]; if (!x || !y) continue; const p = apply(f, [x.x, x.y, x.z]); sc2 += (p[0] - y.x) ** 2 + (p[1] - y.y) ** 2 + (p[2] - y.z) ** 2; scN++; used = true; } if (used) scRes++; });
  if (!rch.residues.some(r => r.ss && r.ss !== 'C')) PDB.dssp(ref);
  let ssOk = 0, ssN = 0; mr.forEach((a, i) => { if (a.loop) return; ssN++; if ((a.ss || 'C') === (rr[i].ss || 'C')) ssOk++; });
  const loopDev = mr.filter(r => r.loop).map(r => r.dev), nonLoop = mr.filter(r => !r.loop).map(r => r.dev);
  const mean = a => a.length ? a.reduce((s, x) => s + x, 0) / a.length : null;
  const out = { chain: rch.id, refResidues: Lref, aligned: P.length, coverage: P.length / Lref, identity: al.identity, rmsdAll, rmsdCore, coreN: coreIdx.length, tm: tmS.val, gdt, within, scRmsd: scN ? Math.sqrt(sc2 / scN) : null, scResidues: scRes, ssAgree: ssN ? ssOk / ssN : null,
    meanDev: mean(d), loopDev: mean(loopDev), coreDev: mean(nonLoop), fit: f, pairs: mr.map((a, i) => ({ m: a, r: rr[i], d: d[i] })), refChain: rch };
  out.verdict = verdict({ tm: out.tm, gdt, rmsdCore }); out.grade = grade(out);
  out.refToModel = p => applyInv(f, p);
  return out;
}
return { compare, fit, apply, applyInv, search, verdict, grade };
});
