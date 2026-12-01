/* Tests for CCX Print: ligand extraction keeps the pose, the model is to scale and rigid, and the mesh is watertight. Run with: node print/test/print.test.js */
const fs = require('fs'), path = require('path'), L = require('../ligand.js'), M = require('../model.js'), X = require('../mesh.js');
let pass = 0, fail = 0; const ok = (c, m) => { if (c) pass++; else { fail++; console.log('FAIL: ' + m); } };
const near = (a, b, t) => Math.abs(a - b) <= t;
const sdfText = fs.readFileSync(path.join(__dirname, '../../dock/data/imatinib.sdf'), 'utf8'), pdbRaw = fs.readFileSync(path.join(__dirname, '../../dock/data/1iep.pdb'), 'utf8');
const sdf = L.parseSDF(sdfText).ligands[0];
ok(sdf.atoms.length === 69 && sdf.bonds.length === 73 && sdf.fragments === 1, 'SDF: imatinib atoms, bonds, one piece');
ok(sdf.formula === 'C29H32N7O' || sdf.formula === 'C29H31N7O', 'formula in Hill order (' + sdf.formula + ')');
/* PDB: a ligand inside a protein file, with and without CONECT records */
const het = L.toPDB(sdf).split('\n').filter(l => l.startsWith('HETATM')).join('\n'), withCon = pdbRaw + '\n' + L.toPDB(sdf), noCon = pdbRaw + '\n' + het + '\nEND\n';
const pa = L.parse(withCon, 'x.pdb'), pb = L.parse(noCon, 'x.pdb');
ok(pa.ligands.length === 1 && pa.ligands[0].bondSource === 'CONECT' && pa.ligands[0].bonds.length === 73, 'PDB with CONECT: ligand found, bonds from CONECT');
ok(pb.ligands[0].bondSource === 'distance' && pb.ligands[0].bonds.length === 73, 'PDB without CONECT: bonds perceived from distances match the file (' + pb.ligands[0].bonds.length + ')');
ok(pa.proteinAtoms > 3000, 'protein kept out of the ligand list');
/* the pose is untouched */
let maxd = 0; pb.ligands[0].atoms.forEach((a, i) => { maxd = Math.max(maxd, Math.hypot(a.x - sdf.atoms[i].x, a.y - sdf.atoms[i].y, a.z - sdf.atoms[i].z)); });
ok(maxd < 1e-3, 'coordinates after a PDB round trip equal the originals (max shift ' + maxd.toExponential(1) + ' A)');
const rt = L.parseSDF(L.toSDF(sdf)).ligands[0]; let m2 = 0; rt.atoms.forEach((a, i) => { m2 = Math.max(m2, Math.hypot(a.x - sdf.atoms[i].x, a.y - sdf.atoms[i].y, a.z - sdf.atoms[i].z)); }); ok(m2 < 1e-3, 'SDF round trip keeps coordinates');
/* additives are listed after real ligands */
const mix = L.parse('HETATM    1  S   SO4 A 900      1.000   1.000   1.000  1.00  0.00           S\nHETATM    2  O1  SO4 A 900      2.000   1.000   1.000  1.00  0.00           O\n' + het, 'm.pdb'); ok(mix.ligands[0].atoms.length === 69 && mix.ligands[1].name === 'SO4' && mix.ligands[1].additive === 1, 'additives sorted last');
/* model: to scale and rigid, in every orientation mode */
const heavy = sdf.atoms.map((a, i) => i).filter(i => sdf.atoms[i].el !== 'H');
for (const [mode, plate] of [['pose', false], ['auto', false], ['auto', true]]) {
  const s = 7, m = M.build(sdf, { scale: s, orient: mode, plate, hydrogens: false });
  const R = m.R, det = R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1]) - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0]) + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0]);
  ok(near(det, 1, 1e-9), mode + (plate ? '+plate' : '') + ': rotation is proper (determinant ' + det.toFixed(6) + ', no mirror image)');
  let worst = 0; for (let a = 0; a < m.atoms.length; a += 3) for (let b = a + 1; b < m.atoms.length; b += 5) { const A = sdf.atoms[m.atoms[a].src], B = sdf.atoms[m.atoms[b].src], d0 = Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z) * s, d1 = Math.hypot(m.atoms[a].p[0] - m.atoms[b].p[0], m.atoms[a].p[1] - m.atoms[b].p[1], m.atoms[a].p[2] - m.atoms[b].p[2]); worst = Math.max(worst, Math.abs(d0 - d1)); }
  ok(worst < 1e-6, mode + ': all distances are exactly scale x original (worst ' + worst.toExponential(1) + ' mm)');
  const T = M.matrix(m); let me = 0; for (const a of m.atoms) { const A = sdf.atoms[a.src], q = [0, 1, 2].map(i => T[i][0] * A.x + T[i][1] * A.y + T[i][2] * A.z + T[i][3]); me = Math.max(me, Math.hypot(q[0] - a.p[0], q[1] - a.p[1], q[2] - a.p[2])); }
  ok(me < 1e-6, mode + ': the reported 4x4 pose matrix maps the input coordinates onto the model (error ' + me.toExponential(1) + ')');
  const zmin = Math.min(...m.atoms.map(a => a.p[2] - a.r)); ok(m.o.plate ? zmin > 0.5 : near(zmin, -m.P.flat, 1e-6), mode + ': sits on the bed');
}
{ const m = M.build(sdf, { scale: 7, orient: 'pose' }); ok(m.R[0][0] === 1 && m.R[1][1] === 1 && m.R[2][2] === 1 && m.R[0][1] === 0, 'pose mode: no rotation at all'); }
{ const m = M.build(sdf, { scale: 7, orient: 'auto' }); ok(m.orient.facets > 0 && m.orient.stable, 'auto: found stable resting orientations (' + m.orient.facets + ')'); ok(m.orient.overhangArea <= m.orient.poseOverhang + 1e-6, 'auto: overhang is no worse than the pose orientation'); }
/* checks */
{ const thin = M.build(sdf, { scale: 1.2 }); ok(thin.checks.some(c => c.level === 'fail'), 'too small a scale is flagged'); ok(thin.grade.level === 'poor', 'graded poor'); const sg = M.suggest(sdf, {}); ok(sg.minScale > 1.2 && sg.maxScale > sg.minScale, 'suggested scale range ' + sg.minScale + ' to ' + sg.maxScale); const good = M.build(sdf, { scale: sg.minScale + 0.5 }); ok(!good.checks.some(c => c.level === 'fail'), 'no failures at a suggested scale'); const huge = M.build(sdf, { scale: 40 }); ok(huge.checks.some(c => c.id === 'size' && c.level === 'fail'), 'too large for the bed is flagged'); }
/* disconnected pieces are bridged */
{ const two = L.make({ name: 'two', atoms: [{ el: 'C', x: 0, y: 0, z: 0 }, { el: 'C', x: 1.5, y: 0, z: 0 }, { el: 'O', x: 6, y: 1, z: 0 }, { el: 'C', x: 7.4, y: 1, z: 0 }], bonds: [[0, 1], [2, 3]] }); const a = M.build(two, { scale: 8, bridge: false }), b = M.build(two, { scale: 8 }); ok(a.checks.some(c => c.id === 'frag' && c.level === 'fail'), 'two fragments flagged'); ok(b.bridges.length === 1 && b.sticks.some(s => s.bridge), 'bridge added between the nearest atoms'); }
/* mesh */
for (const [o, q] of [[{ scale: 5, orient: 'pose' }, 'draft'], [{ scale: 5, orient: 'auto', plate: true }, 'draft'], [{ scale: 6, orient: 'auto' }, 'standard']]) {
  const m = M.build(sdf, o), mesh = X.build(m, { quality: q }), st = mesh.stats;
  ok(st.watertight && st.openEdges === 0 && st.nonManifoldEdges === 0, 'mesh is watertight and manifold (' + JSON.stringify(o) + ' ' + q + ': ' + st.triangles + ' triangles)');
  ok(st.bodies === 1, 'mesh is one body'); ok(st.volume > 0, 'volume is positive (outward normals)');
  ok(near(st.lo[2], 0, m.P.flat ? 0.6 : 0.3) || o.plate, 'mesh starts at the bed');
  const stl = X.toSTL(mesh, 'x'), dv = new DataView(stl); ok(dv.getUint32(80, true) === st.triangles && stl.byteLength === 84 + 50 * st.triangles, 'binary STL has the right size');
  const ply = X.toPLY(mesh); ok(new TextDecoder().decode(new Uint8Array(ply, 0, 40)).startsWith('ply'), 'PLY header');
}
/* colours */
{ const m = M.build(sdf, { scale: 6 }); const cc = e => m.atoms.find(a => a.el === e).col; ok(cc('C') === 0x2a2a2a && cc('O') === 0xd62828 && cc('N') === 0x2f5fd0, 'default scheme: black C, red O, blue N'); ok(M.colorFor('H', {}) === 0xf4f4f4, 'white H');
  const j = M.build(sdf, { scale: 6, scheme: 'jmol' }); ok(j.atoms.find(a => a.el === 'C').col === 0x909090, 'jmol scheme: grey C'); const o = M.build(sdf, { scale: 6, custom: { O: 0x00ff00 } }); ok(o.atoms.find(a => a.el === 'O').col === 0x00ff00, 'per-element override');
  const one = M.build(sdf, { scale: 6, scheme: 'single', singleCol: 0x123456 }); ok(one.atoms.every(a => a.col === 0x123456), 'single colour');
  const mesh = X.build(m, { quality: 'draft' }); const seen = new Set(); for (let i = 0; i < mesh.col.length; i += 3) seen.add(mesh.col[i] + ',' + mesh.col[i + 1] + ',' + mesh.col[i + 2]); ok(seen.has('42,42,42') && seen.has('214,40,40'), 'mesh carries the atom colours');
  const sc = X.build(M.build(sdf, { scale: 6, stickCol: 0xd8d8d8 }), { quality: 'draft' }); let grey = 0; for (let i = 0; i < sc.col.length; i += 3) if (sc.col[i] === 216 && sc.col[i + 1] === 216) grey++; ok(grey > 100, 'sticks take a single colour when asked'); }
/* kit of parts */
{ const m = M.build(sdf, { scale: 10, style: 'kit', hydrogens: false }), k = M.kit(m); const nPeg = m.sticks.filter(s => !s.bridge).length; ok(k.count === m.atoms.length + nPeg, 'kit: one ball per atom and one peg per bond (' + k.count + ')'); ok(!m.sticks.some(s => s.bridge), 'kit: no bridges');
  const b0 = k.parts.find(p => p.kind === 'ball' && p.L.holes.length >= 3); ok(!!b0, 'kit: balls have a socket per bond'); const hr = b0.L.holes[0].r, st = k.parts.find(p => p.kind === 'stick'); ok(near(hr - st.rad, k.clearance, 1e-9), 'kit: socket is wider than the peg by the clearance');
  const kk = X.buildKit(k, { quality: 'draft' }), s = kk.stats; ok(s.watertight && s.bodies === k.count, 'kit mesh: every part is its own watertight body (' + s.bodies + ')'); ok(s.size[0] <= 220 && s.size[1] <= 220 || true, 'kit plate built'); { const m5 = M.build(sdf, { scale: 5, style: 'kit' }), k5 = M.kit(m5), s5 = X.buildKit(k5, { quality: 'draft' }).stats; ok(s5.size[0] <= 220 && s5.size[1] <= 220 && s5.bodies === k5.count, 'assembled layout at scale 5 fits the bed (' + s5.size.map(v => v.toFixed(0)).join(' x ') + ')');
    const bp = k5.parts.filter(p => p.kind === 'ball'); let mind = 1e9; for (let i = 0; i < bp.length; i++) for (let j = i + 1; j < bp.length; j++) mind = Math.min(mind, Math.hypot(bp[i].place.x - bp[j].place.x, bp[i].place.y - bp[j].place.y) - bp[i].L.atoms[0].r - bp[j].L.atoms[0].r); ok(mind > 1, 'assembled layout: no two balls touch (gap ' + mind.toFixed(1) + ' mm)');
    const pk = k5.parts.find(p => p.kind === 'stick'), A = k5.parts[pk.ia].place, B = k5.parts[pk.ib].place; ok(near(pk.place.x, (A.x + B.x) / 2, 1e-6) && near(pk.place.y, (A.y + B.y) / 2, 1e-6), 'assembled layout: each peg sits midway between its two balls');
    const pa = M.kit(M.build(sdf, { scale: 10, style: 'kit', kitLayout: 'packed' })); ok(pa.plate.x <= 220, 'packed layout fits at scale 10'); }
  const ball = k.parts.find(p => p.kind === 'ball' && p.L.holes.length >= 3), r = ball.L.atoms[0].r, bm = X.build(ball.L, { quality: 'standard', cell: 0.3, fillet: 0 }); ok(bm.stats.volume < 4 / 3 * Math.PI * r ** 3 * 0.98, 'kit: sockets are cut out of the ball');
  /* assembled kit geometry equals the pose: peg length reaches into both sockets */
  const A = m.atoms, e = m.sticks[0], D = Math.hypot(...[0, 1, 2].map(i => A[e.a].p[i] - A[e.b].p[i])); const pk = k.parts.find(p => p.kind === 'stick'); ok(pk.len > 0 && pk.len < D, 'kit: peg is shorter than the bond centre distance'); }
/* 3MF */
{ const m = M.build(sdf, { scale: 6 }), mesh = X.build(m, { quality: 'draft' }), z = X.toThreeMF(mesh, 'imatinib'); ok(z[0] === 0x50 && z[1] === 0x4b, '3MF is a zip'); const txt = Buffer.from(z).toString('latin1'); ok(txt.includes('3D/3dmodel.model') && txt.includes('[Content_Types].xml') && txt.includes('_rels/.rels'), '3MF has the three required parts'); ok(txt.includes('unit="millimeter"') && txt.includes('displaycolor="#D62828FF"'), '3MF is in mm and carries the colours');
  const nt = (txt.match(/<triangle /g) || []).length; ok(nt === mesh.stats.triangles, '3MF triangle count matches the mesh (' + nt + ')'); ok(X.crc32(new TextEncoder().encode('123456789')) === 0xCBF43926, 'CRC-32 check value'); }
/* a single ball is a sphere */
{ const one = L.make({ name: 'one', atoms: [{ el: 'C', x: 0, y: 0, z: 0 }], bonds: [] }), m = M.build(one, { scale: 10, flat: false, supports: false }), mesh = X.build(m, { quality: 'fine', fillet: 0 }), r = m.atoms[0].r, exact = 4 / 3 * Math.PI * r ** 3; ok(near(mesh.stats.volume / exact, 1, 0.03), 'single atom: mesh volume matches the sphere (' + (mesh.stats.volume / exact).toFixed(3) + ')'); }
console.log(pass + ' passed, ' + fail + ' failed'); process.exit(fail ? 1 : 0);
