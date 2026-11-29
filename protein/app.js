/* CCX Protein Builder page logic. */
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
  for (const [a, b] of geom.disulfides.map(d => d)) { /* strings only; resolve to residues */ }
  const all = []; model.chains.forEach(c => c.residues.forEach(r => all.push(r)));
  geom.ss = []; for (const x of all) if (x.name === 'CYS' && x.at.SG) for (const y of all) if (y !== x && y.name === 'CYS' && y.at.SG && all.indexOf(y) > all.indexOf(x) && PDB.dist(x.at.SG, y.at.SG) < 2.4) geom.ss.push([x, y]);
  S.slots[key] = Object.assign({ model, name, geom, surf: null }, extra || {}); show(key); return true;
}
function show(key) {
  S.key = key; const s = cur(); S.chain = 0; $('#vmsg').hidden = true; $('#seqbox').hidden = false;
  const bf = s.isModel; const opt = $('#col').querySelector('option[value="bfac"]'); opt.value = bf ? 'conf' : 'bfac'; opt.textContent = bf ? 'Model confidence' : 'B-factor'; if ($('#col').value === 'bfac' || $('#col').value === 'conf') $('#col').value = opt.value; V.st.color = $('#col').value;
  V.load(s.model, s.geom); V.st.surfOn = false; $('#s-on').checked = false; if (s.surf) { V.st.surf = s.surf; }
  fillChains(); renderSeq(); renderStructure(); fillTemplate(); $('#vinfo').innerHTML = '<b>' + esc(s.name) + '</b>';
  if (S.tab === 'surf') surfLegend();
}
async function loadText(text, name) { try { const m = PDB.parse(text); m.title = m.title || name; setStructure('template', m, name); } catch (e) { toast('Could not read that file: ' + e.message); } }
async function fetchId(id) {
  id = (id || '').trim().toUpperCase(); if (!/^[0-9][A-Z0-9]{3}$/.test(id)) { toast('A PDB ID is four characters, for example 1IEP.'); return; }
  toast('Fetching ' + id + '…');
  try { const r = await fetch('https://files.rcsb.org/download/' + id + '.pdb'); if (!r.ok) throw new Error('HTTP ' + r.status); loadText(await r.text(), id); }
  catch (e) { toast('Could not fetch ' + id + ' (' + e.message + '). Check the ID and your connection, or open a downloaded file.'); }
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
  $('#p-str').innerHTML = h;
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
      const t0 = performance.now(), at = Surface.atomsOf(s.model, { ligands: $('#s-lig').checked }), sf = Surface.build(at); if (!sf) throw new Error('no atoms');
      sf.hydro = Surface.hydrophobicColors(sf, at).col; sf.elec = Surface.electrostaticColors(sf, Surface.chargeSites(s.model, +$('#s-ph').value)).col; sf.area = Surface.area(sf);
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
$('#h-find').onclick = async () => {
  const seq = Homology.cleanSeq($('#h-seq').value); if (seq.length < 20) { toast('Enter a target sequence of at least 20 residues.'); return; }
  $('#h-hits').innerHTML = '<span class="spin"></span> searching RCSB…';
  try {
    const q = { query: { type: 'terminal', service: 'sequence', parameters: { evalue_cutoff: 1, identity_cutoff: 0.25, sequence_type: 'protein', value: seq } }, request_options: { scoring_strategy: 'sequence', paginate: { start: 0, rows: 8 } }, return_type: 'polymer_entity' };
    const r = await fetch('https://search.rcsb.org/rcsbsearch/v2/query', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(q) }); if (r.status === 204) { $('#h-hits').textContent = 'No templates found above 25% identity.'; return; } if (!r.ok) throw new Error('HTTP ' + r.status);
    const j = await r.json(), hits = (j.result_set || []).map(x => ({ id: x.identifier.split('_')[0], score: x.score }));
    $('#h-hits').innerHTML = hits.length ? hits.map(x => '<div class="hit"><span>' + esc(x.id) + '</span><button class="btn sm" data-id="' + esc(x.id) + '">Load as template</button></div>').join('') : 'No templates found.';
  } catch (e) { $('#h-hits').textContent = 'Template search failed (' + e.message + '). Check your connection, or search at rcsb.org and enter the PDB ID above.'; }
};
$('#h-hits').addEventListener('click', e => { const b = e.target.closest('button[data-id]'); if (b) { $('#pdbid').value = b.dataset.id; fetchId(b.dataset.id); } });
$('#h-build').onclick = () => {
  const t = S.slots.template; if (!t) { toast('Load a template structure first.'); return; }
  try {
    const c = t.model.chains[+$('#h-chain').value || 0], r = Homology.build($('#h-seq').value, c, { hets: t.model.hets, ligands: $('#h-lig').checked }); r.model.title = 'Homology model of the target on ' + t.name;
    setStructure('model', r.model, 'Homology model', { isModel: true, result: r, templateName: t.name }); S.tab = 'hom'; renderHom(r);
  } catch (e) { toast(e.message); }
};
function renderHom(r) {
  const st = r.stats, al = r.alignment; let mid = ''; for (let i = 0; i < al.a.length; i++) { const a = al.a[i], b = al.b[i]; mid += a === '-' || b === '-' ? ' ' : a === b ? '|' : Align.score(a, b) > 0 ? ':' : '.'; }
  let txt = ''; for (let i = 0; i < al.a.length; i += 60) txt += 'target   ' + al.a.slice(i, i + 60) + '\n         ' + mid.slice(i, i + 60) + '\ntemplate ' + al.b.slice(i, i + 60) + '\n\n';
  const pct = v => (100 * v).toFixed(0) + '%';
  $('#h-out').innerHTML = '<div class="rowb"><span class="pill">' + pct(st.identity) + ' identity</span><span class="pill">' + pct(st.similarity) + ' similarity</span><span class="pill">' + pct(st.coverage) + ' of the target modelled</span></div>' +
    '<div class="kv"><span>Quality guide</span><span style="font-family:var(--ui);text-align:right">' + esc(st.quality.split(':')[0]) + '</span><span>Aligned residues</span><span>' + st.aligned + ' of ' + st.targetLength + '</span><span>Loop residues (Cα only)</span><span>' + st.loopResidues + '</span><span>Chain breaks</span><span>' + st.breaks + '</span><span>Side-chain atoms kept</span><span>' + pct(st.sideChainCompleteness) + '</span><span>Close contacts (&lt; 2.2 Å)</span><span>' + st.clashes + '</span><span>Mean confidence</span><span>' + st.meanConfidence.toFixed(0) + '</span></div>' +
    '<p class="note">' + esc(st.quality) + '.</p>' + r.notes.map(n => '<p class="note w">' + esc(n) + '</p>').join('') +
    '<div class="rowb"><button class="btn sm" id="h-dl">Download model (PDB)</button><button class="btn sm" id="h-tm">Show template</button><button class="btn sm" id="h-md">Show model</button></div>' +
    '<div class="aln">' + esc(txt.trimEnd()) + '</div>' +
    '<p class="note">Colour by "Model confidence" to see the per-residue estimate (blue is higher). Confidence reflects identity to the template and distance from gaps; it is a heuristic, not a measured accuracy. The B-factor column of the downloaded file holds it. Run the model through a side-chain packer, energy minimisation and a quality check (for example MolProbity) before using it.</p>';
  $('#h-dl').onclick = () => { const s = S.slots.model; const hdr = ['REMARK   Comparative model built with ' + (window.cpName ? cpName('protein') : 'CCX Protein Builder'), 'REMARK   Template: ' + s.templateName, 'REMARK   Identity ' + pct(st.identity) + ', coverage ' + pct(st.coverage), 'REMARK   B-factor column holds the per-residue confidence (0-100)']; const blob = new Blob([PDB.write(s.model, { header: hdr })], { type: 'chemical/x-pdb' }); const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = 'homology-model.pdb'; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); };
  $('#h-tm').onclick = () => { if (S.slots.template) show('template'); }; $('#h-md').onclick = () => { if (S.slots.model) show('model'); };
}

/* ---------- controls ---------- */
$$('#rep button').forEach(b => b.onclick = () => { $$('#rep button').forEach(x => x.classList.toggle('on', x === b)); V.set('rep', b.dataset.v); });
$('#col').onchange = e => V.set('color', e.target.value);
$('#lig').onchange = e => V.set('lig', e.target.checked);
$('#b-spin').onclick = e => { V.st.spin = !V.st.spin; e.currentTarget.classList.toggle('on', V.st.spin); };
$('#b-reset').onclick = () => V.fit();
$('#b-png').onclick = () => { const a = document.createElement('a'); a.href = V.png(); a.download = 'protein.png'; document.body.appendChild(a); a.click(); a.remove(); };
$('#b-fetch').onclick = () => fetchId($('#pdbid').value); $('#pdbid').onkeydown = e => { if (e.key === 'Enter') fetchId($('#pdbid').value); };
$('#b-open').onclick = () => $('#f-open').click(); $('#f-open').onchange = async e => { const f = e.target.files[0]; if (f) loadText(await f.text(), f.name.replace(/\.[^.]+$/, '')); e.target.value = ''; };
$('#b-ex').onclick = example; $('#b-ex2').onclick = example;
document.addEventListener('dragover', e => e.preventDefault()); document.addEventListener('drop', async e => { e.preventDefault(); const f = e.dataTransfer.files[0]; if (f) loadText(await f.text(), f.name.replace(/\.[^.]+$/, '')); });
new MutationObserver(() => { if (cur()) { V.rebuild(); } }).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
window.__protein = { S, V, setStructure, example, loadText, computeSurface };
})();
