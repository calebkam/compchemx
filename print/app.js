/* app.js: CCX Print. Open a PDB / SDF, lift out the ligand with its pose untouched, build a to-scale ball-and-stick model, check printability, export STL. */
(function () {
'use strict';
const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];
const toast = (m, ms) => { const t = $('#toast'); t.textContent = m; t.hidden = false; clearTimeout(toast.t); toast.t = setTimeout(() => t.hidden = true, ms || 2800); };
const M = PrintModel, X = PrintMesh;
let K = null, viewer = null, parsed = null, ctx = null, lig = null, L = null, mesh = null, meshKey = '', mode = 'pose', srcName = '', timer = null, scaleTouched = false;
const O = { scale: 10, ballFrac: 0.3, stickD: null, hydrogens: false, bridge: true, orient: 'pose', plate: false, supports: true, flat: true, profile: 'fdm04', quality: 'standard', style: 'single', scheme: 'molymod', custom: {}, singleCol: 0x9a9a9a, stickCol: null, clearance: null };

/* ---------- loading ---------- */
if (window.CCXDrop) CCXDrop.attach(function (f, t) { loadText(t, f.name); }, 'Drop a PDB, SDF, MOL, MOL2 or XYZ file');
function loadText(text, name) {
  let p; try { p = Ligand.parse(text, name); } catch (e) { toast('Could not read that: ' + e.message, 6000); return; }
  if (!p.ligands.length) { toast('No ligand found. A PDB needs HETATM records for the ligand; otherwise open an SDF, MOL2 or XYZ.', 7000); return; }
  parsed = p; srcName = name || 'ligand'; ctx = null;
  if (p.proteinAtoms > 0 && /^(ATOM  )/m.test(text)) { try { const m = PDB.parse(text); try { PDB.dssp(m); } catch (e) {} ctx = { model: m }; } catch (e) { ctx = null; } }
  $('#vmsg').hidden = true; $('#g-ctx').hidden = !ctx; $('#o-cart').closest('.f').hidden = !ctx; $('#o-pocket').closest('.f').hidden = !ctx;
  listLigands(); pick(0, true);
}
async function fetchId(id) {
  id = String(id || '').trim(); if (!id) { toast('Type a 4-character PDB ID first, for example 1IEP.'); return; }
  const b = $('#e-fetch'); b.disabled = true; b.textContent = 'Fetching...';
  try { loadText(await CCXFetch.pdb(id), id.toUpperCase()); } catch (e) { toast(e.message, 7000); }
  b.disabled = false; b.textContent = 'Fetch PDB ID';
}
async function example() {
  try { const [a, b] = await Promise.all([fetch('../dock/data/1iep.pdb'), fetch('../dock/data/imatinib.sdf')]); if (!a.ok || !b.ok) throw new Error('HTTP ' + (a.ok ? b.status : a.status));
    const l = Ligand.parseSDF(await b.text()).ligands[0]; loadText((await a.text()).replace(/^END\s*$/m, '') + '\n' + Ligand.toPDB(l), '1IEP + docked imatinib'); }
  catch (e) { toast('Could not load the example: ' + e.message); }
}
function listLigands() {
  const box = $('#liglist'); box.innerHTML = '';
  parsed.ligands.forEach((l, i) => { const b = document.createElement('button'); b.innerHTML = '<span></span><small></small>'; b.children[0].textContent = l.name + (l.chain ? ' ' + l.chain : '') + (l.num ? ' ' + l.num : ''); b.children[1].textContent = l.nHeavy + ' heavy atoms' + (l.additive ? ' · additive' : ''); b.onclick = () => pick(i); box.append(b); });
  $('#ligno').textContent = parsed.ligands.length > 1 ? 'Additives such as sulfate, glycerol and ions are listed last.' : '';
}
function pick(i, first) {
  lig = parsed.ligands[i]; $$('#liglist button').forEach((b, k) => b.classList.toggle('on', k === i));
  const sg = M.suggest(lig, O); if (!scaleTouched || first) { O.scale = Math.min(Math.max(10, sg.minScale + 0.5), sg.maxScale); setScale(O.scale, true); }
  const f = lig.formula; $('#liginfo').innerHTML = '<dl><dt>Formula</dt><dd>' + f + '</dd><dt>Mass</dt><dd>' + lig.mw.toFixed(1) + '</dd><dt>Atoms</dt><dd>' + lig.atoms.length + ' (' + lig.nHeavy + ' heavy)</dd><dt>Bonds</dt><dd>' + lig.bonds.length + ' (' + (lig.bondSource === 'distance' ? 'from distances' : lig.bondSource) + ')</dd><dt>Pieces</dt><dd>' + lig.fragments + '</dd><dt>Source</dt><dd>' + srcName + '</dd></dl>';
  elementPickers(); mesh = null; meshKey = ''; recompute(); showMode(mode === 'print' ? 'print' : 'pose');
}
/* ---------- model ---------- */
function opts() { return Object.assign({}, O); }
const hexOf = v => '#' + ('000000' + v.toString(16)).slice(-6);
const colorOf = el => M.colorFor(el, O);
function elementPickers() {
  const box = $('#elcols'); box.innerHTML = ''; if (!lig) return; const els = [...new Set(lig.atoms.filter(a => O.hydrogens || a.el !== 'H').map(a => a.el))];
  for (const el of els) { const w = document.createElement('label'); w.className = 'chk'; w.style.gap = '3px'; w.innerHTML = '<input type="color"><b></b>'; w.querySelector('b').textContent = el; const i = w.querySelector('input'); i.value = hexOf(colorOf(el)); i.dataset.el = el;
    i.oninput = () => { O.custom[el] = parseInt(i.value.slice(1), 16); colourChanged(); }; box.append(w); }
  const r = document.createElement('button'); r.className = 'btn sm'; r.textContent = 'Reset'; r.onclick = () => { O.custom = {}; elementPickers(); colourChanged(); }; box.append(r);
}
function colourChanged() { mesh = null; meshKey = ''; recompute(); if (mode === 'pose') showMode('pose'); }
function recompute() {
  if (!lig) return; L = M.build(lig, opts()); K = O.style === 'kit' ? M.kit(L) : null; const bb = M.bbox(L), sg = M.suggest(lig, O);
  $('#modinfo').innerHTML = '<dl><dt>Size</dt><dd>' + bb.x.toFixed(1) + ' × ' + bb.y.toFixed(1) + ' × ' + bb.z.toFixed(1) + ' mm</dd><dt>Ball radius</dt><dd>' + Math.min(...L.atoms.map(a => a.r)).toFixed(1) + '–' + Math.max(...L.atoms.map(a => a.r)).toFixed(1) + ' mm</dd><dt>Stick width</dt><dd>' + L.stickD.toFixed(2) + ' mm</dd><dt>Atoms / sticks</dt><dd>' + L.atoms.length + ' / ' + L.sticks.length + '</dd>' + (K ? '<dt>Kit</dt><dd>' + K.count + ' parts (' + Object.entries(K.balls).map(([e, n]) => n + ' ' + e).join(', ') + ' balls, ' + (K.count - L.atoms.length) + ' pegs)</dd><dt>Plate</dt><dd>' + K.plate.x.toFixed(0) + ' × ' + K.plate.y.toFixed(0) + ' mm</dd>' : '<dt>Supports</dt><dd>' + L.supportsPlan.length + '</dd>') + '</dl>';
  $('#scalenote').textContent = 'At this printer, a scale from ' + sg.minScale + ' to ' + sg.maxScale + ' mm per Å works (smaller breaks sticks, larger exceeds the build volume).';
  $('#g-single').hidden = !!K; $('#g-kit').hidden = !K; $('#stylenote').textContent = K ? 'Balls with a socket for every bond, and separate pegs that plug in, like a Molymod kit. Assembled, the atoms sit exactly where they do in the pose. Parts are laid out on one build plate.' : 'One solid model of the ligand, ready to print as it is.'; $$('#o-style button').forEach(b => b.classList.toggle('on', b.dataset.st === O.style)); $$('#o-lay button').forEach(b => b.classList.toggle('on', b.dataset.l === O.kitLayout));
  renderChecks(); if (mode === 'print') schedule(); else info();
}
function renderChecks() {
  const g = K ? K.grade : L.grade, cl = K ? K.checks : L.checks; $('#grade').innerHTML = '<div class="grade g-' + g.level + '"><b></b><span></span></div>'; $('#grade b').textContent = g.label; $('#grade span').textContent = g.text;
  const box = $('#checks'); box.innerHTML = '';
  for (const c of cl) { const d = document.createElement('div'); d.className = 'chk-i'; d.innerHTML = '<i class="dot ' + c.level + '"></i><b></b><p></p>'; d.querySelector('b').textContent = c.title; d.querySelector('p').textContent = c.detail;
    if (c.fix && c.level !== 'ok') { const f = FIX[c.fix]; if (f) { const b = document.createElement('button'); b.className = 'btn sm fix'; b.textContent = f[0]; b.onclick = f[1]; d.append(b); } } box.append(d); }
}
const FIX = {
  fit: ['Fit to the build volume', () => { const sg = M.suggest(lig, O); setScale(sg.maxScale); }],
  scale: ['Use the smallest working scale', () => { setScale(M.suggest(lig, O).minScale + 0.2); }],
  packed: ['Use the packed layout', () => { O.kitLayout = 'packed'; recompute(); }],
  plate: ['Add a base plate', () => { $('#o-plate').checked = true; O.plate = true; recompute(); }],
  flat: ['Turn on the flat bottom', () => { $('#o-flat').checked = true; O.flat = true; recompute(); }],
  bridge: ['Bridge the pieces', () => { $('#o-bridge').checked = true; O.bridge = true; recompute(); }],
  supports: ['Turn on supports', () => { $('#o-sup').checked = true; O.supports = true; recompute(); }]
};
function setScale(v, quiet) { v = Math.max(0.5, Math.min(60, Math.round(v * 20) / 20)); O.scale = v; $('#o-scale').value = Math.min(30, v); $('#o-scale-n').value = v; if (!quiet) { scaleTouched = true; recompute(); } }
function info() {
  const v = $('#vinfo'); if (!lig) { v.textContent = ''; return; }
  if (mode === 'pose') v.innerHTML = '<b></b> in its bound pose · Å' + (ctx && viewer && viewer.st.nearRes ? ' · ' + viewer.st.nearRes + ' pocket residues within ' + $('#o-pocket').value + ' Å' : ''); else if (K) v.innerHTML = '<b></b> kit plate · ' + K.count + ' parts · ' + K.plate.x.toFixed(0) + ' × ' + K.plate.y.toFixed(0) + ' mm · scale ' + O.scale + ' mm/Å'; else { const bb = M.bbox(L); v.innerHTML = '<b></b> print preview · ' + bb.x.toFixed(0) + ' × ' + bb.y.toFixed(0) + ' × ' + bb.z.toFixed(0) + ' mm · scale ' + O.scale + ' mm/Å'; }
  v.querySelector('b').textContent = lig.name;
}
/* ---------- views ---------- */
function showMode(m) {
  mode = m; $$('#mode button').forEach(b => b.classList.toggle('on', b.dataset.m === m)); if (!lig || !viewer) return;
  if (m === 'pose') { viewer.showPose(lig, ctx, { labels: $('#c-num').checked, colorOf, hydrogens: O.hydrogens, ballFrac: O.ballFrac, protein: $('#c-prot').checked, cartoon: $('#o-cart').checked, pocket: +$('#o-pocket').value }); info(); }
  else buildPreview();
}
function key() { return JSON.stringify([lig.id, O, L.t]); }
function buildMesh(quality) {
  const k = key() + quality; if (mesh && meshKey === k) return mesh; const t = $('#busy'); t.hidden = false;
  mesh = K ? X.buildKit(K, { quality }) : X.build(L, { quality, fillet: 0.4 }); meshKey = k; t.hidden = true; return mesh;
}
function buildPreview() {
  $('#busy').hidden = false;
  setTimeout(() => { if (mode !== 'print') { $('#busy').hidden = true; return; } const m = buildMesh(K ? 'standard' : 'draft'); viewer.showPrint(L, m, M.PROFILES[O.profile].bed, K && $('#c-num').checked ? K.parts.map(p => ({ t: p.label, p: p.labelAt, size: p.kind === 'ball' ? Math.max(2.2, L.atoms[p.ai].r * 0.9) : 1.8 })) : null); showMeshInfo(m, K ? 'standard' : 'draft'); info(); $('#busy').hidden = true; }, 20);
}
function schedule() { clearTimeout(timer); timer = setTimeout(buildPreview, 350); }
function showMeshInfo(m, q) { const s = m.stats, c = $('#meshinfo'); c.hidden = false; c.innerHTML = '<dl><dt>Mesh (' + q + ')</dt><dd>' + s.triangles.toLocaleString() + ' triangles</dd><dt>Volume</dt><dd>' + (s.volume / 1000).toFixed(2) + ' cm³</dd><dt>Watertight</dt><dd>' + (s.watertight && s.bodies === (s.expectedBodies || 1) ? (s.kit ? 'yes, ' + s.bodies + ' separate parts' : 'yes, one body') : 'no (' + s.openEdges + ' open edges, ' + s.bodies + ' bodies)') + '</dd><dt>Built in</dt><dd>' + s.ms + ' ms</dd></dl>' + (s.coarse ? '<p class="note">The grid is coarse for these sticks; choose Fine quality for the final file.</p>' : ''); }
/* ---------- export ---------- */
function save(name, data, type) { const b = data instanceof Blob ? data : new Blob([data], { type: type || 'application/octet-stream' }), a = document.createElement('a'); a.href = URL.createObjectURL(b); a.download = name; document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); }
const base = () => (srcName.replace(/[^\w.-]+/g, '_') + '_' + lig.name).replace(/\s+/g, '_') + '_' + O.scale + 'mmA';
function needLig() { if (!lig) { toast('Open a structure first.'); return false; } return true; }
function exportMesh(kind) {
  if (!needLig()) return; const b = $('#x-' + kind); b.disabled = true; toast('Building the ' + O.quality + ' mesh...', 8000);
  setTimeout(() => { try { const m = buildMesh(O.quality), s = m.stats; showMeshInfo(m, O.quality);
      if (!(s.watertight && s.bodies === (s.expectedBodies || 1))) toast('Mesh built, but it is not a clean single body. Check the Print check tab.', 6000); else toast('Saved ' + s.triangles.toLocaleString() + ' triangles.');
      const fn = base() + (K ? '_kit' : ''); if (kind === 'stl') save(fn + '.stl', X.toSTL(m, lig.name)); else if (kind === '3mf') save(fn + '.3mf', X.toThreeMF(m, lig.name + (K ? ' kit' : '')), 'model/3mf'); else save(fn + '.ply', X.toPLY(m)); } catch (e) { toast('Mesh failed: ' + e.message, 7000); } b.disabled = false; }, 30);
}
function report() {
  const bb = M.bbox(L), T = M.matrix(L), P = M.PROFILES[O.profile];
  return ['CCX Print report', 'Source: ' + srcName + ', ligand ' + lig.name + (lig.chain ? ' chain ' + lig.chain : '') + (lig.num ? ' ' + lig.num : ''), 'Formula: ' + lig.formula + ', ' + lig.atoms.length + ' atoms, ' + lig.bonds.length + ' bonds (' + lig.bondSource + ')', '',
    'Scale: ' + O.scale + ' mm per angstrom', 'Ball radius: ' + (O.ballFrac * 100).toFixed(0) + '% of van der Waals', 'Stick width: ' + L.stickD.toFixed(2) + ' mm', 'Size: ' + bb.x.toFixed(1) + ' x ' + bb.y.toFixed(1) + ' x ' + bb.z.toFixed(1) + ' mm',
    'Build style: ' + (K ? 'kit of parts (Molymod style)' : 'single piece'), 'Colours: ' + M.SCHEMES[O.scheme] + (Object.keys(O.custom).length ? ' (with overrides)' : ''), 'Printer: ' + P.name, 'Orientation: ' + (O.orient === 'pose' ? 'as in the bound pose' : 'best for printing'), 'Supports: ' + L.supportsPlan.length + ' pillars; base plate ' + (O.plate ? 'yes' : 'no') + '; flat bottom ' + (O.flat ? 'yes' : 'no'), '',
    ...(K ? ['Kit: ' + K.count + ' parts, layout ' + O.kitLayout + ', peg-to-socket gap ' + K.clearance + ' mm each side', ' Balls: ' + Object.entries(K.balls).map(([e, n]) => n + ' x ' + e).join(', '), ' Pegs: ' + Object.entries(K.pegs).map(([l, n]) => n + ' x ' + l).join(', '), ''] : []), 'Grade: ' + (K ? K.grade : L.grade).label, ...(K ? K.checks : L.checks).map(c => ' [' + c.level + '] ' + c.title + ': ' + c.detail), '', 'Pose matrix (input angstrom -> print mm):', ...T.map(r => r.map(v => v.toFixed(6)).join('  ')), ''].join('\n');
}
/* ---------- wiring ---------- */
function bind() {
  viewer = PrintViewer.create($('#v3'), THREE, Ligand, PDB, Cartoon);
  $('#e-fetch').onclick = () => fetchId($('#e-id').value); $('#e-id').onkeydown = e => { if (e.key === 'Enter') fetchId(e.target.value); };
  $('#e-open').onclick = $('#b-new').onclick = () => $('#file').click(); $('#e-ex').onclick = example;
  $('#e-load').onclick = () => { const t = $('#e-paste').value; if (t.trim()) loadText(t, 'pasted'); else toast('Paste some text first.'); };
  $('#file').onchange = e => { const f = e.target.files[0]; if (!f) return; const r = new FileReader(); r.onload = () => loadText(String(r.result), f.name); r.readAsText(f); e.target.value = ''; };
  $$('#tabs button').forEach(b => b.onclick = () => { $$('#tabs button').forEach(x => x.classList.toggle('on', x === b)); ['lig', 'mod', 'chk', 'exp'].forEach(t => $('#p-' + t).hidden = t !== b.dataset.t); });
  $$('#mode button').forEach(b => b.onclick = () => showMode(b.dataset.m)); $$('#views button').forEach(b => b.onclick = () => viewer.view(b.dataset.v));
  $('#c-spin').onchange = e => viewer.spin(e.target.checked); $('#b-png').onclick = () => { if (needLig()) fetch(viewer.png()).then(r => r.blob()).then(b => save(base() + '.png', b)); };
  const poseRefresh = () => { if (mode === 'pose') showMode('pose'); };
  $('#c-prot').onchange = poseRefresh; $('#o-cart').onchange = poseRefresh; $('#o-pocket').oninput = e => { $('#o-pocket-v').textContent = e.target.value + ' Å'; poseRefresh(); };
  $('#o-h').onchange = e => { O.hydrogens = e.target.checked; elementPickers(); recompute(); poseRefresh(); };
  $('#o-scale').oninput = e => setScale(+e.target.value); $('#o-scale-n').onchange = e => setScale(+e.target.value || 10);
  $$('#presets button').forEach(b => b.onclick = () => setScale(+b.dataset.s));
  $('#b-fit').onclick = () => { const mm = +$('#o-fit').value; if (!lig || !(mm > 0)) { toast('Type a size in mm first.'); return; } const bb = M.bbox(M.build(lig, Object.assign(opts(), { scale: 1, plate: false, supports: false }))), side = Math.max(bb.x, bb.y, bb.z); setScale(mm / side); };
  $('#o-ball').oninput = e => { O.ballFrac = e.target.value / 100; $('#o-ball-v').textContent = e.target.value + '%'; recompute(); poseRefresh(); };
  $('#o-sauto').onchange = e => { $('#o-stick').disabled = e.target.checked; O.stickD = e.target.checked ? null : +$('#o-stick').value; recompute(); }; $('#o-stick').onchange = e => { O.stickD = +e.target.value; recompute(); };
  const sel = $('#o-prof'); for (const k in M.PROFILES) { const o = document.createElement('option'); o.value = k; o.textContent = M.PROFILES[k].name; sel.append(o); } sel.onchange = e => { O.profile = e.target.value; recompute(); };
  $$('#o-orient button').forEach(b => b.onclick = () => { O.orient = b.dataset.o; $$('#o-orient button').forEach(x => x.classList.toggle('on', x === b)); recompute(); });
  [['#o-sup', 'supports'], ['#o-flat', 'flat'], ['#o-plate', 'plate'], ['#o-bridge', 'bridge']].forEach(([s, k]) => $(s).onchange = e => { O[k] = e.target.checked; recompute(); });
  $$('#o-lay button').forEach(b => b.onclick = () => { O.kitLayout = b.dataset.l; mesh = null; meshKey = ''; recompute(); });
  $('#c-num').onchange = () => { if (mode === 'pose') showMode('pose'); else buildPreview(); };
  $$('#o-style button').forEach(b => b.onclick = () => { O.style = b.dataset.st; mesh = null; meshKey = ''; recompute(); });
  const ss = $('#o-scheme'); for (const k in M.SCHEMES) { const o = document.createElement('option'); o.value = k; o.textContent = M.SCHEMES[k]; ss.append(o); }
  ss.onchange = e => { O.scheme = e.target.value; O.custom = {}; $('#o-single').hidden = O.scheme !== 'single'; elementPickers(); colourChanged(); };
  $('#o-single').oninput = e => { O.singleCol = parseInt(e.target.value.slice(1), 16); elementPickers(); colourChanged(); };
  const sc = $('#o-stickcol'); const setStick = () => { const v = sc.value; $('#o-stickpick').hidden = v !== 'custom'; O.stickCol = v === 'atoms' ? null : v === 'custom' ? parseInt($('#o-stickpick').value.slice(1), 16) : parseInt(v, 16); colourChanged(); };
  sc.onchange = setStick; $('#o-stickpick').oninput = setStick;
  $('#o-clr').onchange = e => { O.clearance = e.target.value === '' ? null : Math.max(0, +e.target.value); recompute(); };
  $('#o-q').onchange = e => { O.quality = e.target.value; };
  $('#x-3mf').onclick = () => exportMesh('3mf'); $('#x-stl').onclick = () => exportMesh('stl'); $('#x-ply').onclick = () => exportMesh('ply');
  $('#x-pdb').onclick = () => needLig() && save(base() + '.pdb', Ligand.toPDB(lig), 'text/plain'); $('#x-sdf').onclick = () => needLig() && save(base() + '.sdf', Ligand.toSDF(lig), 'text/plain');
  $('#x-json').onclick = () => needLig() && save(base() + '_pose.json', JSON.stringify({ tool: 'CCX Print', source: srcName, ligand: lig.name, scaleMmPerAngstrom: O.scale, matrixInputAngstromToPrintMm: M.matrix(L), orientation: O.orient, style: O.style, scheme: O.scheme }, null, 2), 'application/json');
  $('#x-txt').onclick = () => needLig() && save(base() + '_report.txt', report(), 'text/plain');
  /* hand-off from CCX Dock */
  try { const raw = localStorage.getItem('ccx.print.payload'); if (raw) { localStorage.removeItem('ccx.print.payload'); const p = JSON.parse(raw); if (p && p.text && Date.now() - (p.t || 0) < 3600e3) loadText(p.text, p.name || 'from Dock'); } } catch (e) {}
}
document.addEventListener('DOMContentLoaded', bind); if (document.readyState !== 'loading') bind();
})();
