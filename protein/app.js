/* CCX Protein page logic. */
(function () {
'use strict';
const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];
const toast = m => { const t = $('#toast'); t.textContent = m; t.hidden = false; clearTimeout(toast.t); toast.t = setTimeout(() => t.hidden = true, 2600); };
const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const S = { slots: {}, key: null, chain: 0, tab: 'str' }; /* slots: template / model -> { model, name, geom, surf } */
const V = ProteinViewer.create($('#v3'), THREE, PDB, Cartoon, Surface);
const cur = () => S.slots[S.key];
const CLASSES = [['Hydrophobic', 'AVILMFWC', '#d9742b'], ['Polar', 'STNQGPY', '#8c8c99'], ['Positive', 'KRH', '#4a6fe0'], ['Negative', 'DE', '#d94a4a']];

/* ---------- loading ---------- */
function setStructure(key, model, name, extra) {
  if (!model.chains.length) { toast('No protein chains found in that file.'); return false; }
  PDB.dssp(model); const geom = PDB.geometry(model); geom.ss = [];
  const all = []; model.chains.forEach(c => c.residues.forEach(r => all.push(r)));
  geom.ss = []; for (const x of all) if (x.name === 'CYS' && x.at.SG) for (const y of all) if (y !== x && y.name === 'CYS' && y.at.SG && all.indexOf(y) > all.indexOf(x) && PDB.dist(x.at.SG, y.at.SG) < 2.4) geom.ss.push([x, y]);
  S.slots[key] = Object.assign({ model, name, geom, surf: null }, extra || {}); show(key); return true;
}
/* chains shown in the viewer (and used for the surface), as in Dock */
function view(s) { const all = s.model.chains; if (!s.vis) s.vis = new Set(all.map(c => c.id)); if (s.vis.size === all.length) return s.model; const m = Object.assign({}, s.model); m.chains = all.filter(c => s.vis.has(c.id)); m.hets = (s.model.hets || []).filter(h => !all.some(c => c.id === h.chain) || s.vis.has(h.chain)); return m; }
const visSS = s => (s.geom.ss || []).filter(([a, b]) => s.vis.has(a.chain) && s.vis.has(b.chain));
function fillVis() {
  const s = cur(), all = s.model.chains, g = $('#chgrp'); g.hidden = all.length < 2; if (all.length < 2) return; view(s);
  const CH = ['#D97757', '#5A9EE6', '#6BCC8A', '#EDC24D', '#B280DB', '#59C7CC', '#EB80A6', '#9E9E9E'];
  $('#chboxes').innerHTML = all.map((c, i) => '<label title="Show chain ' + esc(c.id) + '"><input type="checkbox" data-c="' + esc(c.id) + '"' + (s.vis.has(c.id) ? ' checked' : '') + '><i style="background:' + CH[i % CH.length] + '"></i>' + esc(c.id) + '</label>').join('');
  $('#chboxes').querySelectorAll('input').forEach(x => x.onchange = () => { if (x.checked) s.vis.add(x.dataset.c); else s.vis.delete(x.dataset.c); if (!s.vis.size) { s.vis.add(x.dataset.c); x.checked = true; toast('At least one chain stays shown.'); return; } applyVis(); });
}
function applyVis() {
  const s = cur(); V.st.model = view(s); V.st.ss = visSS(s); V.st.sel = null; s.surf = null; V.setSurface(null); V.rebuild(); if ($('#s-on').checked) computeSurface(); else if (S.tab === 'surf') $('#s-stat').textContent = '';
  const n = s.vis.size, t = s.model.chains.length; $('#vinfo').innerHTML = '<b>' + esc(s.name) + '</b>' + (n < t ? ' · ' + n + ' of ' + t + ' chains shown' : '');
}
function show(key) {
  S.key = key; const s = cur(); S.chain = 0; $('#vmsg').hidden = true; $('#b-ex2').hidden = true; $('#seqbox').hidden = false;
  const bf = !!s.isModel, co = $('#col'); ['bfac', 'model', 'conf', 'dev'].forEach(v => { const o = co.querySelector('option[value="' + v + '"]'); o.hidden = v === 'bfac' ? bf : v === 'dev' ? !(bf && s.cmp) : !bf; });
  if (bf && S.lastKey !== 'model') co.value = 'model'; else if (!bf && ['model', 'conf', 'dev'].includes(co.value)) co.value = 'ss'; else if (co.value === 'dev' && !(bf && s.cmp)) co.value = 'model'; else if (bf && co.value === 'bfac') co.value = 'model';
  S.lastKey = key; V.st.color = co.value; colKey(); applyOverlay();
  V.st.chainIds = s.model.chains.map(c => c.id); V.load(view(s), s.geom); V.st.ss = visSS(s); if (s.vis.size !== s.model.chains.length) V.rebuild(); V.st.surfOn = false; $('#s-on').checked = false; if (s.surf) { V.st.surf = s.surf; }
  fillChains(); fillVis(); renderSeq(); renderStructure(); fillTemplate(); $('#vinfo').innerHTML = '<b>' + esc(s.name) + '</b>';
  if (S.tab === 'surf') surfLegend();
}
async function loadText(text, name) { try { S.docked = []; S.ref = ''; V.setDocked([]); const m = PDB.parse(text); m.title = m.title || name; setStructure('template', m, name); } catch (e) { toast('Could not read that file: ' + e.message); } }
async function fetchId(id) {
  id = String(id || '').trim(); if (!id) { toast('Type a 4-character PDB ID first, for example 1IEP.'); return; }
  const btns = ['#b-fetch', '#e-fetch'].map($); btns.forEach(b => { b.disabled = true; b.dataset.t = b.textContent; b.textContent = 'Fetching...'; });
  try { loadText(await CCXFetch.pdb(id), id.toUpperCase()); } catch (e) { toast(e.message, 7000); }
  btns.forEach(b => { b.disabled = false; b.textContent = b.dataset.t; });
}
async function example() { try { const r = await fetch('../dock/data/1iep.pdb'); if (!r.ok) throw new Error('HTTP ' + r.status); loadText(await r.text(), '1IEP (Abl kinase)'); } catch (e) { toast('Could not load the example: ' + e.message); } }

/* ---------- sequence strip ---------- */
const chainOf = () => cur() && cur().model.chains[S.chain];
function fillChains() { const m = cur().model; $('#chsel').innerHTML = m.chains.map((c, i) => '<option value="' + i + '">' + esc(c.id) + ' (' + c.residues.length + ')</option>').join(''); $('#chsel').value = S.chain; }
function renderSeq() {
  const c = chainOf(); if (!c) return; let h = ''; const R = c.residues;
  for (let i = 0; i < R.length; i += 50) {
    h += '<div class="row"><span class="rn">' + R[i].num + '</span><span class="rs">';
    for (let j = i; j < Math.min(R.length, i + 50); j += 10) { h += '<span class="blk">'; for (let k = j; k < Math.min(R.length, j + 10, i + 50); k++) { const r = R[k]; h += '<span class="aa ' + (r.loop ? 'L' : r.ss) + '" data-i="' + k + '" title="' + r.name + ' ' + r.num + '">' + r.aa + '</span>'; } h += '</span>'; }
    h += '</span></div>';
  }
  $('#seq').innerHTML = h;
}
$('#seq').addEventListener('click', e => { const a = e.target.closest('.aa'); if (!a) return; const r = chainOf().residues[+a.dataset.i]; select(r, true); });
function select(r, fromSeq) {
  V.select(r); $$('.aa.sel').forEach(x => x.classList.remove('sel')); const c = chainOf();
  if (r && c) { const i = c.residues.indexOf(r); if (i >= 0) { const el = $('.aa[data-i="' + i + '"]'); if (el) { el.classList.add('sel'); if (!fromSeq) el.scrollIntoView({ block: 'nearest' }); } } }
  const s = cur(); $('#vinfo').innerHTML = '<b>' + esc(s.name) + '</b>' + (r ? ' · ' + r.name + ' ' + r.num + ' chain ' + r.chain + ' · ' + (r.loop ? 'modelled loop' : ({ H: 'helix', E: 'strand', C: 'coil' })[r.ss]) + ' · Kyte-Doolittle ' + (PDB.KD[r.aa] > 0 ? '+' : '') + PDB.KD[r.aa] + (s.isModel ? ' · confidence ' + Math.round(r.conf) : ' · B ' + (r.at.CA.b || 0).toFixed(1)) : '');
}
V.st.onPick = r => { if (r) { const m = cur().model, ci = m.chains.findIndex(c => c.residues.includes(r)); if (ci >= 0 && ci !== S.chain) { S.chain = ci; $('#chsel').value = ci; renderSeq(); } } select(r, false); };
$('#chsel').onchange = e => { S.chain = +e.target.value; renderSeq(); };
$('#b-fasta').onclick = async () => { const c = chainOf(); const t = '>' + cur().name.replace(/\s.*/, '') + '_' + c.id + '\n' + PDB.seq(c).replace(/(.{60})/g, '$1\n').trim() + '\n'; try { await navigator.clipboard.writeText(t); toast('FASTA copied.'); } catch (e) { toast('Copy failed.'); } };

/* ---------- Structure pane ---------- */
function renderStructure() {
  const s = cur(), m = s.model, g = s.geom; let h = '';
  /* primary */
  h += '<div class="sec"><h3>Primary structure <em>sequence</em></h3><table><thead><tr><th>Chain</th><th class="n">Residues</th><th class="n">MW (kDa)</th><th class="n">pI</th><th class="n">GRAVY</th></tr></thead><tbody>';
  m.chains.forEach(c => { const q = PDB.seq(c); h += '<tr><td>' + esc(c.id) + '</td><td class="n">' + q.length + '</td><td class="n">' + (PDB.mw(q) / 1000).toFixed(1) + '</td><td class="n">' + PDB.pI(q).toFixed(2) + '</td><td class="n">' + PDB.gravy(q).toFixed(2) + '</td></tr>'; });
  h += '</tbody></table>';
  const q = PDB.seq(chainOf()), comp = PDB.composition(q), tot = q.length || 1;
  h += '<div class="bar" title="Composition of chain ' + esc(chainOf().id) + '">' + CLASSES.map(([n, set, col]) => { let k = 0; for (const a of set) k += comp[a] || 0; return '<i style="width:' + (100 * k / tot) + '%;background:' + col + '"></i>'; }).join('') + '</div>';
  h += '<div class="leg">' + CLASSES.map(([n, set, col]) => { let k = 0; for (const a of set) k += comp[a] || 0; return '<span><i style="background:' + col + '"></i>' + n + ' ' + (100 * k / tot).toFixed(0) + '%</span>'; }).join('') + '</div>';
  h += '<p class="note">GRAVY is the mean Kyte-Doolittle hydropathy (positive means more hydrophobic). pI and MW are computed from the sequence of the residues present in the file, so missing residues are not counted.</p></div>';
  /* secondary */
  let H = 0, E = 0, N = 0; m.chains.forEach(c => c.residues.forEach(r => { N++; if (r.ss === 'H') H++; else if (r.ss === 'E') E++; }));
  const seg = PDB.segments(m), nh = seg.filter(x => x.type === 'H').length, ne = seg.filter(x => x.type === 'E').length;
  h += '<div class="sec"><h3>Secondary structure <em>DSSP-style</em></h3><div class="bar"><i style="width:' + 100 * H / N + '%;background:var(--helix)"></i><i style="width:' + 100 * E / N + '%;background:var(--sheet)"></i><i style="flex:1;background:var(--coil);opacity:.6"></i></div>';
  h += '<div class="kv"><span>Helix</span><span>' + (100 * H / N).toFixed(0) + '% · ' + nh + ' segments</span><span>Strand</span><span>' + (100 * E / N).toFixed(0) + '% · ' + ne + ' strands</span><span>Coil and turns</span><span>' + (100 * (N - H - E) / N).toFixed(0) + '%</span></div>';
  h += '<details style="margin-top:6px"><summary style="cursor:pointer;color:var(--muted)">Segment list</summary><table><thead><tr><th>Type</th><th>Chain</th><th class="n">From</th><th class="n">To</th><th class="n">Length</th></tr></thead><tbody>' + seg.map(x => '<tr><td>' + (x.type === 'H' ? 'Helix' : 'Strand') + '</td><td>' + esc(x.chain) + '</td><td class="n">' + x.a + '</td><td class="n">' + x.b + '</td><td class="n">' + x.n + '</td></tr>').join('') + '</tbody></table></details>';
  h += '<p class="note">Assigned from the coordinates with the Kabsch and Sander hydrogen-bond energy rules (3-10 helices are shown as helix, isolated bridges as coil), not read from the file.</p></div>';
  /* tertiary */
  const lig = (m.hets || []).filter(x => x.atoms.length > 1 || true).map(x => x.name); const uniq = [...new Set(lig)];
  h += '<div class="sec"><h3>Tertiary structure <em>fold</em></h3><div class="kv"><span>Chains</span><span>' + m.chains.length + '</span><span>Residues</span><span>' + N + '</span><span>Radius of gyration</span><span>' + g.rg.toFixed(1) + ' Å</span><span>Longest dimension</span><span>' + g.dmax.toFixed(0) + ' Å</span><span>Box (Cα)</span><span>' + g.box.map(v => v.toFixed(0)).join(' × ') + ' Å</span><span>Disulfide bonds</span><span>' + g.disulfides.length + '</span><span>Ligands and ions</span><span>' + (uniq.length ? esc(uniq.join(', ')) : 'none') + '</span></div>';
  if (g.disulfides.length) h += '<p class="note">' + g.disulfides.map(d => esc(d.a + ' – ' + d.b)).join('; ') + '</p>';
  h += '<p class="note">Colour by hydrophobicity or charge above to see how the core and surface are built; the Surface tab shows the molecular surface.</p></div>';
  if (s.isModel) h += '<div class="sec"><h3>Homology model</h3><p class="note w">This is a comparative model built in the browser from a template. See the Homology tab for its limits.</p></div>';
  $('#p-str').innerHTML = '<div id="dockbox" class="sec"></div>' + h; renderDock();
}

/* ---------- docked ligands (SDF) ---------- */
S.docked = []; S.ref = '';
const POSE_COL = [0xe8a33d, 0xd9528a, 0x8f6be0, 0x4fb3e8, 0x7ccf5a, 0xe86b3d];
const hex = c => '#' + c.toString(16).padStart(6, '0');
const ION = new Set(['HOH', 'WAT', 'NA', 'CL', 'K', 'MG', 'ZN', 'CA', 'SO4', 'PO4', 'GOL', 'EDO']);
function pdbLigs() { const m = cur() && cur().model; return (m && m.hets || []).filter(h => !ION.has(h.name) && h.atoms.filter(a => a.el !== 'H').length >= 6).map(h => ({ name: h.name + ' ' + h.chain + h.num, atoms: h.atoms.filter(a => a.el !== 'H') })); }
function refList() { const L = [];
  pdbLigs().forEach((h, i) => L.push({ key: 'pdb:' + i, label: h.name + ' (in the loaded structure)', mol: { atoms: h.atoms, bonds: Lig.perceive(h.atoms) } }));
  S.docked.forEach((d, i) => L.push({ key: 'pose:' + i, label: d.name, mol: d })); return L; }
function showDocked() { V.setDocked(S.docked.map(d => ({ atoms: d.atoms, color: d.color, show: d.show }))); }
function addDocked(text, fname) {
  if (!cur()) { toast('Load a protein first, then add the docked ligand.'); return; }
  let rec; try { rec = Lig.parseSDF(text); } catch (e) { rec = []; }
  if (!rec.length) { toast('No molecule found in ' + fname + '. Use an SDF or MOL file (V2000).'); return; }
  const base = fname.replace(/\.[^.]+$/, '');
  rec.forEach((r, i) => { const n = S.docked.length, sc = Lig.scoreOf(r.props); S.docked.push(Object.assign(r, { name: (r.name && r.name !== base ? r.name : base) + (rec.length > 1 ? ' #' + (i + 1) : ''), color: POSE_COL[n % POSE_COL.length], show: true, score: sc })); });
  if (!S.ref) { const L = refList(); S.ref = (L.find(x => x.key.startsWith('pdb:')) || L[0] || {}).key || ''; }
  showDocked(); renderDock(); toast('Added ' + rec.length + ' docked pose' + (rec.length > 1 ? 's' : '') + ' from ' + fname + '.');
}
function renderDock() {
  const b = $('#dockbox'); if (!b) return;
  let h = '<h3>Docked ligands <em>SDF</em></h3><div class="rowb"><button class="btn sm pri" id="d-add">Load docked ligand (SDF)</button>' + (S.docked.length ? '<button class="btn sm" id="d-clear">Remove all</button>' : '') + '<input type="file" id="d-file" accept=".sdf,.mol" multiple hidden></div>';
  if (!S.docked.length) h += '<p class="note">Load the SDF written by Dock (or any docking program) to see the pose in the protein and compare it with a reference ligand. You can also drop the file onto the page.</p>';
  else {
    const L = refList(), ref = L.find(x => x.key === S.ref) || L[0];
    h += '<div class="field"><label for="d-ref">Compare with (RMSD in the shared frame, no fitting)</label><select id="d-ref">' + L.map(x => '<option value="' + x.key + '"' + (ref && x.key === ref.key ? ' selected' : '') + '>' + esc(x.label) + '</option>').join('') + '</select></div>';
    h += '<table><thead><tr><th></th><th>Pose</th><th class="n">Score</th><th class="n">RMSD (Å)</th></tr></thead><tbody>';
    S.docked.forEach((d, i) => { let cell = '';
      if (ref && ref.key === 'pose:' + i) cell = '<span style="color:var(--muted)">reference</span>';
      else if (ref) { const r = Lig.rmsd(d, ref.mol); if (r.error) cell = '<span title="' + esc(r.error) + '" style="color:var(--muted)">n/a</span>'; else { const g = Lig.grade(r.rmsd); cell = '<b style="color:' + (g === 'good' ? '#3fb36b' : g === 'fair' ? '#e3b341' : '#e5534b') + '" title="' + r.n + ' heavy atoms' + (r.capped ? ', symmetry search capped' : '') + '">' + r.rmsd.toFixed(2) + '</b>'; } }
      h += '<tr><td><label class="chk" style="gap:4px"><input type="checkbox" data-i="' + i + '"' + (d.show ? ' checked' : '') + '><i style="display:inline-block;width:10px;height:10px;border-radius:50%;background:' + hex(d.color) + '"></i></label></td><td>' + esc(d.name) + '</td><td class="n">' + (d.score ? d.score.v : '') + '</td><td class="n">' + cell + '</td></tr>'; });
    h += '</tbody></table><p class="note">RMSD is over heavy atoms, in place, with symmetry-equivalent atoms matched to give the lowest value. Green up to 1.8 Å, yellow 1.81 to 2.2 Å, red above 2.2 Å. Compounds that differ in atoms or bonding show n/a.</p>';
  }
  b.innerHTML = h;
  $('#d-add').onclick = () => $('#d-file').click();
  $('#d-file').onchange = async e => { for (const f of e.target.files) addDocked(await f.text(), f.name); e.target.value = ''; };
  const c = $('#d-clear'); if (c) c.onclick = () => { S.docked = []; S.ref = ''; showDocked(); renderDock(); };
  const r = $('#d-ref'); if (r) r.onchange = () => { S.ref = r.value; renderDock(); };
  b.querySelectorAll('input[data-i]').forEach(x => x.onchange = () => { S.docked[+x.dataset.i].show = x.checked; showDocked(); });
}

/* ---------- tabs ---------- */
$$('#tabs button').forEach(b => b.onclick = () => { S.tab = b.dataset.t; $$('#tabs button').forEach(x => x.classList.toggle('on', x === b)); $('#p-str').hidden = S.tab !== 'str'; $('#p-surf').hidden = S.tab !== 'surf'; $('#p-hom').hidden = S.tab !== 'hom'; if (S.tab === 'surf') surfLegend(); });

/* ---------- Surface pane ---------- */
function surfLegend() {
  const m = $('#s-mode .on').dataset.v, R = Surface.ramp, css = c => 'rgb(' + c.map(v => Math.round(v * 255)).join(',') + ')';
  if (m === 'plain') { $('#s-legend').innerHTML = ''; return; }
  const M = m === 'hydro' ? Surface.HYDRO : Surface.ELEC, grad = 'linear-gradient(90deg,' + css(R(M, -1)) + ',' + css(R(M, 0)) + ',' + css(R(M, 1)) + ')';
  $('#s-legend').innerHTML = '<div class="ramp" style="background:' + grad + '"></div><div class="rampl">' + (m === 'hydro' ? '<span>polar</span><span>hydrophobic</span>' : '<span>negative</span><span>neutral</span><span>positive</span>') + '</div>';
}
function computeSurface() {
  const s = cur(); if (!s) { toast('Load a structure first.'); return; } $('#s-stat').innerHTML = '<span class="spin"></span> computing…';
  setTimeout(() => {
    try {
      const t0 = performance.now(), vm = view(s), at = Surface.atomsOf(vm, { ligands: $('#s-lig').checked }), sf = Surface.build(at); if (!sf) throw new Error('no atoms');
      sf.hydro = Surface.hydrophobicColors(sf, at).col; sf.elec = Surface.electrostaticColors(sf, Surface.chargeSites(vm, +$('#s-ph').value)).col; sf.area = Surface.area(sf);
      s.surf = sf; V.setSurface(sf); $('#s-stat').textContent = at.length + ' atoms · ' + (sf.area / 100).toFixed(0) + ' nm² · ' + ((performance.now() - t0) / 1000).toFixed(1) + ' s';
    } catch (e) { $('#s-stat').textContent = ''; toast('Surface failed: ' + e.message); }
  }, 20);
}
$('#s-on').onchange = e => { if (!cur()) { e.target.checked = false; toast('Load a structure first.'); return; } V.st.surfOn = e.target.checked; if (e.target.checked && !cur().surf) computeSurface(); else { V.setSurface(cur().surf); } };
$$('#s-mode button').forEach(b => b.onclick = () => { $$('#s-mode button').forEach(x => x.classList.toggle('on', x === b)); V.set('surfMode', b.dataset.v); surfLegend(); });
$('#s-op').oninput = e => V.set('opacity', +e.target.value / 100);
$('#s-ph').oninput = e => { $('#s-phv').textContent = (+e.target.value).toFixed(1); };
$('#s-ph').onchange = () => { if (cur() && cur().surf) computeSurface(); };
$('#s-lig').onchange = () => { if (cur() && cur().surf) computeSurface(); };
$('#s-calc').onclick = computeSurface;

/* ---------- Homology pane ---------- */
function fillTemplate() {
  const t = S.slots.template; const sel = $('#h-chain');
  if (!t) { sel.innerHTML = ''; $('#h-tinfo').textContent = 'Load a structure first.'; return; }
  sel.innerHTML = t.model.chains.map((c, i) => '<option value="' + i + '">' + esc(c.id) + ' · ' + c.residues.length + ' residues</option>').join(''); tinfo();
}
function tinfo() { const t = S.slots.template; if (!t) return; const c = t.model.chains[+$('#h-chain').value || 0]; $('#h-tinfo').textContent = t.name + ', chain ' + c.id + ': ' + c.residues.length + ' residues. The model is built from this chain\'s backbone.'; }
$('#h-chain').onchange = tinfo;
$('#h-demo').onclick = () => { const t = S.slots.template; if (!t) { toast('Load a template first.'); return; } const c = t.model.chains[+$('#h-chain').value || 0]; $('#h-seq').value = '>demo_target\n' + Homology.testTarget(PDB.seq(c)).replace(/(.{60})/g, '$1\n').trim(); };
$('#h-build').onclick = () => {
  const t = S.slots.template; if (!t) { toast('Load a template structure first.'); return; }
  try {
    const c = t.model.chains[+$('#h-chain').value || 0], r = Homology.build($('#h-seq').value, c, { hets: t.model.hets, ligands: $('#h-lig').checked }); r.model.title = 'Homology model of the target on ' + t.name;
    setStructure('model', r.model, 'Homology model', { isModel: true, result: r, templateName: t.name }); S.tab = 'hom'; renderHom(r);
  } catch (e) { toast(e.message); }
};
/* ---------- check against a known structure ---------- */
function applyOverlay() { const s = cur(); if (!s || !s.cmp || S.key !== 'model' || !S.showRef) { V.setOverlay(null); return; } const c = s.cmp.c, runs = []; let run = [], prev = null;
  for (const r of c.refChain.residues) { const p = [r.at.CA.x, r.at.CA.y, r.at.CA.z]; if (prev && Math.hypot(p[0] - prev[0], p[1] - prev[1], p[2] - prev[2]) > 4.6) { if (run.length > 1) runs.push(run); run = []; } run.push(c.refToModel(p)); prev = p; } if (run.length > 1) runs.push(run); V.setOverlay(runs); }
async function compareFetch() {
  const id = $('#c-id').value.trim(); if (!id) { toast('Type the PDB ID of the known structure first, for example 1IEP.'); return; }
  const b = $('#c-fetch'); b.disabled = true; const t0 = b.textContent; b.textContent = 'Fetching...';
  try { const m = PDB.parse(await CCXFetch.pdb(id)); PDB.dssp(m); runCompare(m, id.toUpperCase()); } catch (e) { toast(e.message, 8000); }
  b.disabled = false; b.textContent = t0;
}
function runCompare(ref, name) {
  const s = S.slots.model; if (!s) { toast('Build a model first.'); return; }
  if (!ref.chains.length) { toast('No protein chains found in that reference.'); return; }
  try { const c = Compare.compare(s.model, ref); s.cmp = { c, name }; S.showRef = true; const co = $('#col'); co.querySelector('option[value="dev"]').hidden = false; co.value = 'dev'; V.set('color', 'dev'); colKey(); renderCmp(); applyOverlay(); }
  catch (e) { toast(e.message, 9000); }
}
function renderCmp() {
  const s = S.slots.model, o = $('#c-out'); if (!s || !s.cmp) { o.innerHTML = ''; return; } const { c, name } = s.cmp, f1 = v => v.toFixed(1), pc = v => (100 * v).toFixed(0) + '%';
  const gr = c.grade;
  o.innerHTML = '<div class="grade g-' + gr.overall + '"><b>' + esc(gr.label) + '</b><span>' + esc(c.verdict) + '</span></div>' +
    '<div class="rowb"><span class="pill g g-' + gr.gdt + '" title="Share of residues within 1, 2, 4 and 8 Å of the reference, averaged">GDT_TS ' + f1(c.gdt) + '</span><span class="pill g g-' + gr.tm + '" title="Above 0.5 means the same fold">TM-score ' + c.tm.toFixed(2) + '</span><span class="pill g g-' + gr.rmsd + '" title="Cα RMSD over all compared residues">RMSD ' + c.rmsdAll.toFixed(2) + ' Å</span></div>' +
    '<div class="gscale"><span><i style="background:var(--g-ex)"></i>Excellent: GDT 90+, TM 0.9+, RMSD up to 1.5 Å</span><span><i style="background:var(--g-good)"></i>Good: 70+, 0.7+, up to 3 Å</span><span><i style="background:var(--g-fair)"></i>Fair: 50+, 0.5+, up to 5 Å</span><span><i style="background:var(--g-poor)"></i>Poor: below</span></div>' +
    '<div class="kv"><span>Reference</span><span>' + esc(name) + ', chain ' + esc(c.chain) + '</span><span>Residues compared</span><span>' + c.aligned + ' of ' + c.refResidues + ' (' + pc(c.coverage) + ')</span><span>Cα RMSD, within 4 Å (' + c.coreN + ' residues)</span><span>' + c.rmsdCore.toFixed(2) + ' Å</span>' +
    '<span>Cα within 1 / 2 / 4 / 8 Å</span><span>' + c.within.map(pc).join(' / ') + '</span><span>Mean Cα deviation</span><span>' + c.meanDev.toFixed(2) + ' Å</span>' + (c.loopDev !== null ? '<span>Modelled loops, mean</span><span>' + c.loopDev.toFixed(2) + ' Å</span>' : '') +
    (c.scRmsd !== null ? '<span>Side chains, identical residues</span><span>' + c.scRmsd.toFixed(2) + ' Å (' + c.scResidues + ' residues)</span>' : '') + (c.ssAgree !== null ? '<span>Secondary structure agreement</span><span>' + pc(c.ssAgree) + '</span>' : '') + '</div>' +
    '<canvas class="devplot" id="c-plot" aria-label="Deviation of each residue from the reference"></canvas><p class="note">Each bar is one model residue (N to C). Height is the Cα distance from the reference after superposition (capped at 10 Å); magenta bars are modelled loops.</p>' +
    '<div class="rowb"><label class="chk"><input type="checkbox" id="c-ov" ' + (S.showRef ? 'checked' : '') + '> Show reference trace in the viewer</label></div>';
  $('#c-ov').onchange = e => { S.showRef = e.target.checked; applyOverlay(); };
  const cv = $('#c-plot'), w = cv.clientWidth || 320, h = 64, dpr = window.devicePixelRatio || 1; cv.width = w * dpr; cv.height = h * dpr; const g = cv.getContext('2d'); g.scale(dpr, dpr);
  const res = s.model.chains[0].residues, n = res.length, bw = w / n, rgb = a => 'rgb(' + a.map(x => Math.round(x * 255)).join(',') + ')';
  res.forEach((r, i) => { if (r.dev === undefined) return; const hh = Math.min(10, r.dev) / 10 * (h - 4); g.fillStyle = r.loop ? 'rgb(230,77,191)' : rgb(V.devCol(r.dev)); g.fillRect(i * bw, h - 2 - hh, Math.max(1, bw - 0.3), Math.max(1, hh)); });
}
$('#c-fetch').onclick = compareFetch; $('#c-id').onkeydown = e => { if (e.key === 'Enter') compareFetch(); };
$('#c-open').onclick = () => $('#c-file').click();
$('#c-file').onchange = e => { const f = e.target.files[0]; e.target.value = ''; if (!f) return; const rd = new FileReader(); rd.onload = () => { try { const m = PDB.parse(String(rd.result)); PDB.dssp(m); runCompare(m, f.name); } catch (err) { toast('Could not read that file: ' + err.message); } }; rd.readAsText(f); };
$('#c-tmpl').onclick = () => { const t = S.slots.template; if (!t) { toast('No template is loaded.'); return; } runCompare(t.model, t.name); };
function renderHom(r) {
  const st = r.stats, al = r.alignment; let mid = ''; for (let i = 0; i < al.a.length; i++) { const a = al.a[i], b = al.b[i]; mid += a === '-' || b === '-' ? ' ' : a === b ? '|' : Align.score(a, b) > 0 ? ':' : '.'; }
  let txt = ''; for (let i = 0; i < al.a.length; i += 60) txt += 'target   ' + al.a.slice(i, i + 60) + '\n         ' + mid.slice(i, i + 60) + '\ntemplate ' + al.b.slice(i, i + 60) + '\n\n';
  const pct = v => (100 * v).toFixed(0) + '%';
  $('#h-out').innerHTML = '<div class="rowb"><span class="pill">' + pct(st.identity) + ' identity</span><span class="pill">' + pct(st.similarity) + ' similarity</span><span class="pill">' + pct(st.coverage) + ' of the target modelled</span></div>' +
    '<div class="kv"><span>Quality guide</span><span style="font-family:var(--ui);text-align:right">' + esc(st.quality.split(':')[0]) + '</span><span>Aligned residues</span><span>' + st.aligned + ' of ' + st.targetLength + '</span><span>Loop residues (Cα only)</span><span>' + st.loopResidues + '</span><span>Chain breaks</span><span>' + st.breaks + '</span><span>Side-chain atoms kept</span><span>' + pct(st.sideChainCompleteness) + '</span><span>Close contacts (&lt; 2.2 Å)</span><span>' + st.clashes + '</span><span>Mean confidence</span><span>' + st.meanConfidence.toFixed(0) + '</span></div>' +
    '<p class="note">' + esc(st.quality) + '.</p>' + r.notes.map(n => '<p class="note w">' + esc(n) + '</p>').join('') +
    '<div class="rowb"><button class="btn sm" id="h-dl">Download model (PDB)</button><button class="btn sm" id="h-tm">Show template</button><button class="btn sm" id="h-md">Show model</button></div>' +
    '<div class="aln">' + esc(txt.trimEnd()) + '</div>' +
    '<p class="note">The model is drawn in its own colours so it is not confused with the template: blue residues are identical to the template, green are conservative substitutions, orange are other substitutions and magenta are modelled loops (see the key in the viewer). Choose "Model confidence" in the Colour list for the per-residue estimate (blue is higher). Confidence reflects identity to the template and distance from gaps; it is a heuristic, not a measured accuracy. The B-factor column of the downloaded file holds it. Run the model through a side-chain packer, energy minimisation and a quality check (for example MolProbity) before using it.</p>';
  $('#h-cmp').hidden = false; renderCmp(); if (!$('#c-id').value && S.slots.template && /^[0-9][A-Za-z0-9]{3}$/.test(S.slots.template.name)) $('#c-id').value = S.slots.template.name.toUpperCase();
  $('#h-dl').onclick = () => { const s = S.slots.model; const hdr = ['REMARK   Comparative model built with ' + (window.cpName ? cpName('protein') : 'CCX Protein'), 'REMARK   Template: ' + s.templateName, 'REMARK   Identity ' + pct(st.identity) + ', coverage ' + pct(st.coverage), 'REMARK   B-factor column holds the per-residue confidence (0-100)']; const blob = new Blob([PDB.write(s.model, { header: hdr })], { type: 'chemical/x-pdb' }); const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = 'homology-model.pdb'; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); };
  $('#h-tm').onclick = () => { if (S.slots.template) show('template'); }; $('#h-md').onclick = () => { if (S.slots.model) show('model'); };
}

/* ---------- controls ---------- */
$$('#rep button').forEach(b => b.onclick = () => { $$('#rep button').forEach(x => x.classList.toggle('on', x === b)); V.set('rep', b.dataset.v); });
function colKey() {
  const v = $('#col').value, k = $('#vkey'), sw = (c, t) => '<div><i style="background:' + c + '"></i>' + t + '</div>';
  const rgb = a => 'rgb(' + a.map(x => Math.round(x * 255)).join(',') + ')';
  if (v === 'model') k.innerHTML = '<b>Homology model</b>' + [['same', 'Identical to template'], ['sim', 'Conservative substitution'], ['diff', 'Other substitution'], ['loop', 'Modelled loop (Cα only)']].map(([q, t]) => sw(rgb(V.modelCol(q)), t)).join('');
  else if (v === 'conf') k.innerHTML = '<b>Model confidence</b>' + [[95, 'Above 90'], [80, '70 to 90'], [60, '50 to 70'], [30, 'Below 50']].map(([b, t]) => sw(rgb(V.confCol(b)), t)).join('');
  else if (v === 'dev') k.innerHTML = '<b>Distance from reference (Å)</b>' + [[0.5, 'Under 1'], [1.5, '1 to 2'], [3, '2 to 4'], [6, '4 to 8'], [12, 'Over 8']].map(([d, t]) => sw(rgb(V.devCol(d)), t)).join('') + '<div style="margin-top:2px"><span style="display:inline-block;width:11px;height:3px;background:#e8e8e8;margin-right:6px;vertical-align:2px"></span>Reference trace</div>';
  else { k.hidden = true; return; } k.hidden = false;
}
$('#col').onchange = e => { V.set('color', e.target.value); colKey(); };
$('#b-fetch').onclick = () => fetchId($('#f-id').value); $('#e-fetch').onclick = () => fetchId($('#e-id').value);
$('#f-id').onkeydown = e => { if (e.key === 'Enter') fetchId(e.target.value); }; $('#e-id').onkeydown = e => { if (e.key === 'Enter') fetchId(e.target.value); };
$('#lig').onchange = e => V.set('lig', e.target.checked);
$('#b-spin').onclick = e => { V.st.spin = !V.st.spin; e.currentTarget.classList.toggle('on', V.st.spin); };
$('#b-reset').onclick = () => V.fit();
$('#b-png').onclick = () => { const a = document.createElement('a'); a.href = V.png(); a.download = 'protein.png'; document.body.appendChild(a); a.click(); a.remove(); };
$('#b-open').onclick = () => $('#f-open').click(); $('#f-open').onchange = async e => { const f = e.target.files[0]; if (f) loadText(await f.text(), f.name.replace(/\.[^.]+$/, '')); e.target.value = ''; };
$('#b-ex2').onclick = example;
const entry = open => { $('#vmsg').hidden = !open; $('#b-pclose').hidden = !(open && cur()); if (open) $('#pastebox').focus(); };
$('#b-paste').onclick = () => entry(true); $('#b-pclose').onclick = () => entry(false);
$('#b-load').onclick = () => { const t = $('#pastebox').value; if (!t.trim()) { toast('Paste the PDB text into the box first.'); return; } loadText(t, 'pasted structure'); $('#pastebox').value = ''; };
document.addEventListener('dragover', e => e.preventDefault()); document.addEventListener('drop', async e => { e.preventDefault(); const f = e.dataTransfer.files[0]; if (f && /\.(sdf|mol)$/i.test(f.name)) { addDocked(await f.text(), f.name); return; } if (f) loadText(await f.text(), f.name.replace(/\.[^.]+$/, '')); });
new MutationObserver(() => { if (cur()) { V.rebuild(); } }).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
window.__protein = { S, V, setStructure, example, loadText, computeSurface };
})();
