/* CCX NMR Sim 2D view: COSY, HSQC and HMBC predicted from the same structure and shift model as the 1D spectra. */
(function () {
'use strict';
const A = window.__nmr; if (!A) return;
const S = A.S, NMR = A.NMR, $ = s => document.querySelector(s);
const MODES = ['COSY', 'HSQC', 'HMBC'];
const Q = { d2: null, o: { minor: true, edit: true, one: false }, t: null, view: null, hover: null, drag: null, sel: -1 };
const box = $('#specbox'), cv = document.createElement('canvas'); cv.id = 'spec2'; cv.hidden = true; box.insertBefore(cv, $('#msg')); const ctx = cv.getContext('2d');
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const niceStep = A.niceStep || ((range, target) => { const raw = range / target, p = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / p; return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p; });
const PAD = { l: 58, r: 14, t: 66, b: 52 }, PROJ = 46;
const nm = a => a.map(i => i + 1).join(',');
const peaks = () => !Q.t ? [] : Q.d2 === 'COSY' ? Q.t.cosy.filter(p => Q.o.minor || p.kind === 'diag' || p.J >= 3) : Q.d2 === 'HSQC' ? Q.t.hsqc : Q.t.hmbc.filter(p => Q.o.one || p.kind !== 'oneBond');
const yIsC = () => Q.d2 !== 'COSY';
const hSigs = () => S.res.h.signals.filter(s => !s.exch);

function compute() {
  Q.t = null;
  if (S.res && Q.d2) { try { Q.t = NMR.predict2D(S.res, { minorJ: true, oneBond: true }); } catch (e) { Q.t = null; } }
  Q.view = null; Q.hover = null; Q.sel = -1;
}
function fit() {
  const P = peaks(); const full = (a, b) => [a, b];
  if (!P.length) return Q.view = { x: yIsC() ? [-0.5, 12] : [-0.5, 12], y: yIsC() ? [-10, 220] : [-0.5, 12] };
  const ext = (v, pad, lo, hi) => { let a = Math.min(...v), b = Math.max(...v); const m = Math.max(pad, (b - a) * 0.12); return [Math.max(lo, a - m), Math.min(hi, b + m)]; };
  Q.view = { x: ext(P.map(p => p.x), 0.5, -1, 15), y: yIsC() ? ext(P.map(p => p.y), 8, -10, 230) : ext(P.map(p => p.y), 0.5, -1, 15) };
}
const geo = () => { const w = cv.clientWidth, h = cv.clientHeight; return { w, h, x0: PAD.l, x1: w - PAD.r, y0: PAD.t, y1: h - PAD.b }; };
const px = (v, g) => g.x1 - (v - Q.view.x[0]) / (Q.view.x[1] - Q.view.x[0]) * (g.x1 - g.x0);
/* the vertical axis starts at the top with its lowest ppm and rises downward */
const py = (v, g) => g.y0 + (v - Q.view.y[0]) / (Q.view.y[1] - Q.view.y[0]) * (g.y1 - g.y0);
const vx = (x, g) => Q.view.x[0] + (g.x1 - x) / (g.x1 - g.x0) * (Q.view.x[1] - Q.view.x[0]);
const vy = (y, g) => Q.view.y[0] + (y - g.y0) / (g.y1 - g.y0) * (Q.view.y[1] - Q.view.y[0]);

/* half-extent in ppm of a signal's multiplet along 1H, plus the line width */
function hHalf(id) { const sg = hSigs().find(q => q.id === id), lw = Math.max(S.lw, 0.8) / S.mhz; if (!sg || !sg.lines || !sg.lines.length) return lw; return Math.max(lw, (sg.lines[sg.lines.length - 1].d - sg.lines[0].d) / 2 / S.mhz + lw); }
function extent(p) { /* [F2, F1] half-widths in ppm */
  const hx = hHalf(p.a);
  if (Q.d2 === 'COSY') return [hx, p.kind === 'diag' ? hx : hHalf(p.b)];
  return [hx, Q.d2 === 'HSQC' ? 0.35 : 0.5];
}
function colorOf(p) {
  if (Q.d2 === 'HSQC') return Q.o.edit && p.type === 'CH2' ? '#5B8DEF' : css('--accent');
  if (Q.d2 === 'COSY') return p.kind === 'diag' ? css('--muted') : css('--accent');
  return p.kind === 'oneBond' ? css('--muted') : css('--accent');
}
function proj(g, color) {
  /* 1H projection: every multiplet line as a narrow Gaussian, weighted by the signal's proton count */
  const N = Math.max(400, Math.round(g.x1 - g.x0) * 2), v = Q.view.x, sg = Math.max(Math.max(S.lw, 0.8) / S.mhz / 2.355 * 1.5, (v[1] - v[0]) / N), y = new Float32Array(N); let mx = 0;
  const lines = []; for (const sig of hSigs()) for (const l of sig.lines || [{ d: 0, w: 1 }]) lines.push([sig.shift + l.d / S.mhz, sig.n * l.w]);
  for (let k = 0; k < N; k++) { const p = v[0] + (v[1] - v[0]) * k / (N - 1); let t = 0; for (const [d, a] of lines) { const z = (p - d) / sg; if (Math.abs(z) < 6) t += a * Math.exp(-z * z / 2); } y[k] = t; mx = Math.max(mx, t); }
  if (!mx) return; ctx.strokeStyle = color; ctx.lineWidth = 1.2; ctx.beginPath();
  for (let k = 0; k < N; k++) { const p = v[0] + (v[1] - v[0]) * k / (N - 1), X = px(p, g), Y = g.y0 - 6 - y[k] / mx * (PROJ - 8); k ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y); }
  ctx.stroke();
}
function draw() {
  if (!Q.d2) return;
  const d = Math.min(2, window.devicePixelRatio || 1), w = box.clientWidth, h = box.clientHeight;
  if (cv.width !== w * d || cv.height !== h * d) { cv.width = w * d; cv.height = h * d; } ctx.setTransform(d, 0, 0, d, 0, 0); ctx.clearRect(0, 0, w, h);
  const msg = $('#msg'); if (!S.res || !Q.t) { msg.hidden = false; msg.textContent = S.err || 'Draw a structure to begin.'; return; } msg.hidden = true;
  if (!Q.view) fit();
  const g = geo(), fg = css('--fg'), muted = css('--muted'), line = css('--line'), accent = css('--accent'), mono = css('--mono');
  /* grid + axes */
  ctx.save(); ctx.beginPath(); ctx.rect(g.x0, g.y0, g.x1 - g.x0, g.y1 - g.y0); ctx.clip();
  ctx.strokeStyle = line; ctx.lineWidth = 1; ctx.globalAlpha = 0.5;
  const sx = niceStep(Q.view.x[1] - Q.view.x[0], 8), sy = niceStep(Q.view.y[1] - Q.view.y[0], 7);
  for (let t = Math.ceil(Q.view.x[0] / sx) * sx; t <= Q.view.x[1]; t += sx) { const X = Math.round(px(t, g)) + 0.5; ctx.beginPath(); ctx.moveTo(X, g.y0); ctx.lineTo(X, g.y1); ctx.stroke(); }
  for (let t = Math.ceil(Q.view.y[0] / sy) * sy; t <= Q.view.y[1]; t += sy) { const Y = Math.round(py(t, g)) + 0.5; ctx.beginPath(); ctx.moveTo(g.x0, Y); ctx.lineTo(g.x1, Y); ctx.stroke(); }
  ctx.globalAlpha = 1;
  if (Q.d2 === 'COSY') { ctx.setLineDash([4, 4]); ctx.strokeStyle = muted; ctx.globalAlpha = 0.5; ctx.beginPath(); ctx.moveTo(px(Q.view.x[0], g), py(Q.view.x[0], g)); ctx.lineTo(px(Q.view.x[1], g), py(Q.view.x[1], g)); ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1; }
  /* peaks */
  const P = peaks();
  P.forEach((p, i) => {
    const X = px(p.x, g), Y = py(p.y, g), e = extent(p), rx = Math.max(2.5, e[0] / (Q.view.x[1] - Q.view.x[0]) * (g.x1 - g.x0)), ry = Math.max(2.5, e[1] / (Q.view.y[1] - Q.view.y[0]) * (g.y1 - g.y0)), c = colorOf(p), hov = Q.hover === p, sel = Q.sel === i;
    ctx.save(); ctx.translate(X, Y); ctx.scale(rx, ry);
    const gr = ctx.createRadialGradient(0, 0, 0, 0, 0, 1.4); gr.addColorStop(0, c); gr.addColorStop(1, 'transparent');
    ctx.globalAlpha = (0.3 + 0.55 * p.w) * (p.kind === 'oneBond' ? 0.6 : 1); ctx.fillStyle = gr; ctx.beginPath(); ctx.arc(0, 0, 1.4, 0, 7); ctx.fill();
    ctx.globalAlpha = 0.9; ctx.strokeStyle = c; ctx.lineWidth = 1 / Math.min(rx, ry); for (const f of [1, 0.55]) { ctx.beginPath(); ctx.arc(0, 0, f, 0, 7); ctx.stroke(); }
    ctx.restore();
    if (hov || sel) { const r = Math.max(rx, ry) + 3; ctx.globalAlpha = 1; ctx.strokeStyle = fg; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.ellipse(X, Y, rx + 3, ry + 3, 0, 0, 7); ctx.stroke(); ctx.setLineDash([2, 3]); ctx.globalAlpha = 0.4; ctx.beginPath(); ctx.moveTo(X, g.y0); ctx.lineTo(X, g.y1); ctx.moveTo(g.x0, Y); ctx.lineTo(g.x1, Y); ctx.stroke(); ctx.setLineDash([]); }
  });
  ctx.restore();
  /* frame, ticks, labels */
  ctx.strokeStyle = line; ctx.lineWidth = 1; ctx.strokeRect(g.x0 + 0.5, g.y0 + 0.5, g.x1 - g.x0, g.y1 - g.y0);
  ctx.fillStyle = muted; ctx.font = '11px ' + mono; ctx.textAlign = 'center';
  const fmt = (t, st) => st >= 1 ? t.toFixed(0) : t.toFixed(st >= 0.1 ? 1 : 2);
  for (let t = Math.ceil(Q.view.x[0] / sx) * sx; t <= Q.view.x[1]; t += sx) ctx.fillText(fmt(t, sx), px(t, g), g.y1 + 14);
  ctx.textAlign = 'right';
  for (let t = Math.ceil(Q.view.y[0] / sy) * sy; t <= Q.view.y[1]; t += sy) ctx.fillText(fmt(t, sy), g.x0 - 6, py(t, g) + 4);
  ctx.textAlign = 'center'; ctx.fillStyle = fg; ctx.fillText('δ ¹H (ppm)', (g.x0 + g.x1) / 2, g.y1 + 32);
  ctx.save(); ctx.translate(14, (g.y0 + g.y1) / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(yIsC() ? 'δ ¹³C (ppm)' : 'δ ¹H (ppm)', 0, 0); ctx.restore();
  /* top projection (1H) and side projection */
  proj(g, muted);
  if (yIsC()) { /* carbon projection drawn on the left margin as a thin trace */
    const cv2 = S.res.c.signals.map(s => [s.shift, s.n]); ctx.save(); ctx.strokeStyle = muted; ctx.lineWidth = 1.2; ctx.globalAlpha = 0.9;
    for (const [d] of cv2) { const Y = py(d, g); if (Y < g.y0 || Y > g.y1) continue; ctx.beginPath(); ctx.moveTo(g.x0 - 5, Y); ctx.lineTo(g.x0, Y); ctx.stroke(); } ctx.restore();
  }
  ctx.fillStyle = muted; ctx.textAlign = 'left'; ctx.font = '11px ' + mono;
  ctx.fillText(Q.d2 + ' · ¹H ' + S.mhz + ' MHz' + (yIsC() ? ' / ¹³C ' + (S.mhz * 0.2515).toFixed(0) + ' MHz' : '') + ' · ' + S.solv + ' · simulated', g.x0, 14);
  if (Q.d2 === 'HSQC' && Q.o.edit) { ctx.fillStyle = accent; ctx.fillText('● CH / CH₃', g.x0, 30); ctx.fillStyle = '#5B8DEF'; ctx.fillText('● CH₂', g.x0 + 86, 30); }
  if (Q.d2 === 'HMBC') { ctx.fillStyle = accent; ctx.fillText('● ²J / ³J', g.x0, 30); if (Q.o.one) { ctx.fillStyle = muted; ctx.fillText('● one-bond leakage', g.x0 + 76, 30); } }
  if (Q.d2 === 'COSY') { ctx.fillStyle = muted; ctx.fillText('● diagonal', g.x0, 30); ctx.fillStyle = accent; ctx.fillText('● cross peak', g.x0 + 76, 30); }
}
/* ---------- tables ---------- */
function desc(p) {
  if (Q.d2 === 'COSY') return p.kind === 'diag' ? 'diagonal' : (p.J >= 3 ? '³J' : 'long-range') + ' H–H';
  if (Q.d2 === 'HSQC') return p.type + ' ¹J';
  return p.kind === 'oneBond' ? '¹J leakage' : p.bonds + 'J';
}
function table() {
  const th = $('#th'), tb = $('#tb'), note = $('#note'); tb.innerHTML = '';
  if (!Q.t) { th.innerHTML = ''; note.textContent = ''; return; }
  const P = peaks(), c = yIsC();
  th.innerHTML = '<tr><th class="n">δH (F2)</th><th class="n">' + (c ? 'δC (F1)' : 'δH (F1)') + '</th><th>Type</th><th>Atoms</th></tr>';
  P.forEach((p, i) => {
    if (Q.d2 === 'COSY' && p.kind === 'cross' && p.x < p.y) { /* list each cross pair once */ }
    const tr = document.createElement('tr'); tr.className = 'row'; tr.dataset.i = i;
    const at = Q.d2 === 'COSY' ? nm(p.atoms) : Q.d2 === 'HSQC' ? nm(p.atoms) + ' (H–C)' : p.pairs.map(q => (q[0] + 1) + '→' + (q[1] + 1)).filter((v, k, a) => a.indexOf(v) === k).join(', ');
    tr.innerHTML = '<td class="n">' + p.x.toFixed(2) + '</td><td class="n">' + p.y.toFixed(c ? 1 : 2) + '</td><td>' + desc(p) + '</td><td class="n">' + at + '</td>';
    tr.onclick = () => { Q.sel = Q.sel === i ? -1 : i; mark(); draw(); }; tb.appendChild(tr);
  });
  note.textContent = S.res.formula + ' · ' + P.length + ' predicted ' + Q.d2 + ' correlations. ' + (Q.d2 === 'COSY' ? 'Cross peaks follow the predicted H–H coupling network (³J, plus weak allylic / meta couplings when long-range is on). ' : Q.d2 === 'HSQC' ? 'One peak per directly bonded H–C pair; CH₂ is drawn with opposite phase in the edited view. ' : '²J are drawn weaker than ³J; aromatic ²J weakest. ') + 'Empirical estimate: ¹H typically within 0.3 ppm, ¹³C within 5 ppm.';
  mark();
}
function mark() { document.querySelectorAll('#tb tr').forEach(t => t.classList.toggle('sel', +t.dataset.i === Q.sel)); const t = document.querySelector('#tb tr.sel'); if (t) t.scrollIntoView({ block: 'nearest' }); }
/* ---------- mode switching ---------- */
function setMode(m) {
  Q.d2 = m; document.body.dataset.d2 = m || '';
  cv.hidden = !m; $('#spec').style.visibility = m ? 'hidden' : '';
  ['#exwrap', '#intwrap'].forEach(s => { const e = $(s); if (e) e.hidden = !!m || (S.nuc !== '1H'); });
  $('#lw').closest('.grp').hidden = !!m; $('#d2wrap').hidden = !m; $('#hint').textContent = m ? 'Drag: zoom · Double-click: reset · Hover: peak details · Click: mark' : 'Drag: zoom · Wheel: peak height · Middle-drag: pan · Alt+drag: expansion · Double-click: reset';
  $('#b-exp').hidden = !!m; if (m) $('#b-expclr').hidden = true; else $('#b-expclr').hidden = !S.exps.length;
  document.querySelectorAll('#nuc button').forEach(b => b.classList.toggle('on', m ? b.dataset.v === m : b.dataset.v === S.nuc));
  if (m) { compute(); fit(); table(); draw(); } else { $('#msg').hidden = !!S.res; A.update && S.last && A.update(); }
}
document.querySelectorAll('#nuc button').forEach(b => {
  b.addEventListener('click', e => {
    if (MODES.includes(b.dataset.v)) { e.stopImmediatePropagation(); setMode(b.dataset.v); }
    else if (Q.d2) { Q.d2 = null; setMode(null); }
  }, true);
});
/* ---------- refresh hooks ---------- */
window.NMR2DHook = () => { if (Q.d2) { compute(); fit(); table(); draw(); } };
$('#mhz').addEventListener('change', () => { if (Q.d2) draw(); });
new ResizeObserver(() => { if (Q.d2) draw(); }).observe(box);
new MutationObserver(() => { if (Q.d2) draw(); }).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
$('#o-minor').onchange = e => { Q.o.minor = e.target.checked; Q.view = null; table(); draw(); };
$('#o-edit').onchange = e => { Q.o.edit = e.target.checked; draw(); };
$('#o-one').onchange = e => { Q.o.one = e.target.checked; Q.view = null; table(); draw(); };
/* ---------- pointer ---------- */
const hit = (x, y) => { const g = geo(); let best = null, bd = 1e9; peaks().forEach(p => { const d = Math.hypot(px(p.x, g) - x, py(p.y, g) - y); if (d < 12 + 5 * p.w && d < bd) { bd = d; best = p; } }); return best; };
cv.addEventListener('mousedown', e => { if (e.button === 0 && Q.view) Q.drag = { x0: e.offsetX, y0: e.offsetY, x1: e.offsetX, y1: e.offsetY, moved: false }; });
cv.addEventListener('mousemove', e => {
  const tip = $('#tip');
  if (Q.drag) { Q.drag.x1 = e.offsetX; Q.drag.y1 = e.offsetY; if (Math.hypot(Q.drag.x1 - Q.drag.x0, Q.drag.y1 - Q.drag.y0) > 4) Q.drag.moved = true; draw(); if (Q.drag.moved) { ctx.strokeStyle = css('--accent'); ctx.setLineDash([4, 3]); ctx.strokeRect(Q.drag.x0, Q.drag.y0, Q.drag.x1 - Q.drag.x0, Q.drag.y1 - Q.drag.y0); ctx.setLineDash([]); } tip.hidden = true; return; }
  const p = hit(e.offsetX, e.offsetY); if (p !== Q.hover) { Q.hover = p; draw(); }
  if (p) { tip.hidden = false; tip.style.left = Math.min(e.offsetX + 14, cv.clientWidth - 230) + 'px'; tip.style.top = (e.offsetY + 14) + 'px'; tip.textContent = 'δH ' + p.x.toFixed(2) + ' / δ' + (yIsC() ? 'C ' + p.y.toFixed(1) : 'H ' + p.y.toFixed(2)) + ' · ' + desc(p) + ' · atoms ' + (Q.d2 === 'HMBC' ? p.pairs.map(q => (q[0] + 1) + '→' + (q[1] + 1)).join(', ') : nm(p.atoms)); }
  else tip.hidden = true;
});
cv.addEventListener('mouseleave', () => { $('#tip').hidden = true; if (Q.hover) { Q.hover = null; draw(); } });
window.addEventListener('mouseup', e => {
  const d = Q.drag; Q.drag = null; if (!d || !Q.d2) return; const g = geo();
  if (d.moved && Math.abs(d.x1 - d.x0) > 8 && Math.abs(d.y1 - d.y0) > 8) { const xa = vx(d.x0, g), xb = vx(d.x1, g), ya = vy(d.y0, g), yb = vy(d.y1, g); Q.view = { x: [Math.min(xa, xb), Math.max(xa, xb)], y: [Math.min(ya, yb), Math.max(ya, yb)] }; draw(); }
  else if (!d.moved) { const p = hit(d.x0, d.y0), i = p ? peaks().indexOf(p) : -1; Q.sel = i === Q.sel ? -1 : i; mark(); draw(); }
  else draw();
});
cv.addEventListener('dblclick', () => { fit(); draw(); });
/* ---------- buttons: report / csv / png / reset ---------- */
const take = (id, fn) => $(id).addEventListener('click', e => { if (!Q.d2) return; e.stopImmediatePropagation(); fn(); }, true);
const save = (name, blob) => { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); };
take('#b-reset', () => { fit(); draw(); });
take('#b-copy', async () => {
  if (!Q.t) return A.toast('Nothing to copy yet.');
  const c = yIsC(), t = Q.d2 + ' (' + S.mhz + ' MHz, ' + S.solv + ', predicted) δH/δ' + (c ? 'C' : 'H') + ': ' + peaks().filter(p => Q.d2 !== 'COSY' || p.kind === 'cross' && p.x > p.y).map(p => p.x.toFixed(2) + '/' + p.y.toFixed(c ? 1 : 2)).join('; ') + '.';
  try { await navigator.clipboard.writeText(t); A.toast('Copied.'); } catch (e) { A.toast('Copy failed.'); }
});
take('#b-csv', () => {
  if (!Q.t) return A.toast('Draw a structure first.'); const c = yIsC();
  const t = 'F2_1H_ppm,F1_' + (c ? '13C' : '1H') + '_ppm,type,relative_intensity,atoms\n' + peaks().map(p => [p.x.toFixed(3), p.y.toFixed(c ? 2 : 3), '"' + desc(p) + '"', p.w.toFixed(2), '"' + (Q.d2 === 'HMBC' ? p.pairs.map(q => (q[0] + 1) + '->' + (q[1] + 1)).join(' ') : nm(p.atoms).replace(/,/g, ' ')) + '"'].join(',')).join('\n');
  save('compchemx-nmr-' + Q.d2 + '.csv', new Blob([t + '\n'], { type: 'text/csv' }));
});
take('#b-png', () => {
  if (!Q.t) return A.toast('Draw a structure first.');
  const c2 = document.createElement('canvas'); c2.width = cv.width; c2.height = cv.height; const g = c2.getContext('2d'); g.fillStyle = css('--stage'); g.fillRect(0, 0, c2.width, c2.height); g.drawImage(cv, 0, 0);
  c2.toBlob(b => save('compchemx-nmr-' + Q.d2 + '.png', b), 'image/png');
});
window.__nmr2d = { Q, setMode, compute, peaks };
})();
