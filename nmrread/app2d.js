/* CCX NMR Read - 2D viewer: processing controls, contour drawing, peak list. Used by app.js when a ser file is open. */
(function () {
  'use strict';
  const A = window.NMRReadApp, R = window.NMRRead, SC = window.NMRScene, S = A.S, $ = A.$, stage = $('stage'), toast = A.toast, css = A.css, mw = A.mw;
  let sel = null, drag = null, lay = null, raf = 0, ser = null;
  const D = { view: null, noise: 1, peaks: [] };
  const NEG = '#C0392B';

  /* ---------- processing ---------- */
  function opts() {
    return {
      win2: $('d-win2').value, ssb2: +$('d-ssb2').value, win1: $('d-win1').value, ssb1: +$('d-ssb1').value, zf1: +$('d-zf1').value,
      auto2: $('d-auto').checked, auto1: $('d-auto').checked, p02: +$('d-p02').value, p01: +$('d-p01').value, p12: 0, p11: 0,
      flip2: $('d-fl2').checked, flip1: $('d-fl1').checked, ref2: +$('d-ref2').value || 0, ref1: +$('d-ref1').value || 0
    };
  }
  function open(raw, p2, p1, fresh) {
    if (!p2.TD) throw new Error('Enter the number of points in the direct dimension (TD).');
    ser = R.brukerSer(raw.buf, p2, p1);
    if (ser.rows < 4) throw new Error('Too few increments found. Check TD and the number of increments.');
    S.ser = ser; S.dim = 2;
    if (fresh) {
      const sens = [1, 2].indexOf(ser.fnmode) < 0;
      $('d-win2').value = sens ? 'qsine' : 'sine'; $('d-win1').value = sens ? 'qsine' : 'sine';
      $('d-ssb2').value = sens ? 2 : 0; $('d-ssb1').value = sens ? 2 : 0;
      $('d-auto').checked = true; $('d-fl1').checked = false; $('d-fl2').checked = false; $('d-inv').checked = false; $('d-ref1').value = 0; $('d-ref2').value = 0;
    }
    reprocess(fresh);
    $('msg').hidden = true;
    $('info').textContent = [S.title, ser.nuc2 + ' × ' + ser.nuc1 + ' · ' + Math.round(ser.bf2) + ' MHz', ser.rows + ' increments × ' + ser.n2 + ' complex points', 'SW ' + (ser.sw2 / ser.sf2).toFixed(2) + ' ppm (F2), ' + (ser.sw1 / ser.sf1).toFixed(2) + ' ppm (F1)', ser.pulprog ? 'Pulse programme ' + ser.pulprog : '', ser.grpdly ? 'Digital filter removed (' + ser.grpdly.toFixed(1) + ' points)' : ''].filter(Boolean).join('\n');
  }
  function reprocess(fresh) {
    if (!ser) return;
    const sp = R.process2D(ser, opts());
    S.sp = sp;
    if (sp.sens) {
      /* edited HSQC convention: CH and CH3 positive. sp2 CH carbons (110-160 ppm) tell which way round the phase came out */
      let neg = $('d-inv').checked;
      if (sp.nuc1 === '13C' && /hsqc/i.test(ser.pulprog) && /ed/i.test(ser.pulprog)) {
        let sum = 0; for (let i = 0; i < sp.si1; i++) if (sp.ppm1[i] > 110 && sp.ppm1[i] < 160) for (let j = 0; j < sp.si2; j++) sum += sp.mat[i * sp.si2 + j];
        if (sum < 0) neg = !neg;
      }
      if (neg) for (let i = 0; i < sp.mat.length; i++) sp.mat[i] = -sp.mat[i];
    }
    if (sp.sens && $('d-auto').checked) { $('d-p02').value = Math.round(sp.p02); $('d-p01').value = Math.round(sp.p01); }
    $('d-p02v').textContent = Math.round(+$('d-p02').value) + '°'; $('d-p01v').textContent = Math.round(+$('d-p01').value) + '°';
    /* noise from a sample of the matrix */
    const n = sp.mat.length, step = Math.max(1, Math.floor(n / 20000)), v = [];
    for (let i = 0; i < n; i += step) v.push(Math.abs(sp.mat[i]));
    v.sort((a, b) => a - b); D.noise = Math.max(1e-9, v[Math.floor(v.length / 2)] * 1.4826);
    if (fresh || !D.view) D.view = fullView(sp);
    recontour();
  }
  function fullView(sp) {
    const th = D.noise * 10, { mat, si1, si2 } = sp;
    let i0 = si1, i1 = -1, j0 = si2, j1 = -1;
    for (let i = 0; i < si1; i++) for (let j = 0; j < si2; j++) if (Math.abs(mat[i * si2 + j]) > th) { if (i < i0) i0 = i; if (i > i1) i1 = i; if (j < j0) j0 = j; if (j > j1) j1 = j; }
    const dflt = [sp.ppm2[0], sp.ppm2[si2 - 1], sp.ppm1[0], sp.ppm1[si1 - 1]];
    if (i1 < 0) return dflt;
    const p2 = Math.max(4, (j1 - j0) * 0.06), p1 = Math.max(4, (i1 - i0) * 0.06);
    return [sp.ppm2[Math.max(0, j0 - p2 | 0)], sp.ppm2[Math.min(si2 - 1, j1 + p2 | 0)], sp.ppm1[Math.max(0, i0 - p1 | 0)], sp.ppm1[Math.min(si1 - 1, i1 + p1 | 0)]];
  }
  const thrLevel = () => D.noise * (+$('d-thr').value);
  function recontour() {
    D.peaks = R.pick2D(S.sp, thrLevel()).slice(0, 300);
    $('d-thrv').textContent = $('d-thr').value + '×'; $('d-nlv').textContent = $('d-nl').value;
    renderPeaks(); draw();
  }

  /* ---------- contours ---------- */
  function ppmIdx(ppm, a) { /* float index of ppm in axis a (descending, linear) */
    return (a[0] - ppm) / (a[0] - a[a.length - 1]) * (a.length - 1);
  }
  function contourSegs(view, X, Y, maxCols, maxRows) {
    const sp = S.sp, { mat, si1, si2 } = sp;
    const ja = Math.max(0, Math.floor(ppmIdx(view[0], sp.ppm2))), jb = Math.min(si2 - 1, Math.ceil(ppmIdx(view[1], sp.ppm2)));
    const ia = Math.max(0, Math.floor(ppmIdx(view[2], sp.ppm1))), ib = Math.min(si1 - 1, Math.ceil(ppmIdx(view[3], sp.ppm1)));
    const fj = Math.max(1, Math.floor((jb - ja + 1) / maxCols)), fi = Math.max(1, Math.floor((ib - ia + 1) / maxRows));
    const nc = Math.floor((jb - ja + 1) / fj), nr = Math.floor((ib - ia + 1) / fi);
    if (nc < 2 || nr < 2) return { pos: [], neg: [] };
    const G = new Float32Array(nr * nc);
    for (let r = 0; r < nr; r++) for (let c = 0; c < nc; c++) {
      let best = 0;
      for (let di = 0; di < fi; di++) { const row = (ia + r * fi + di) * si2 + ja + c * fj; for (let dj = 0; dj < fj; dj++) { const v = mat[row + dj]; if (Math.abs(v) > Math.abs(best)) best = v; } }
      G[r * nc + c] = best;
    }
    const base = thrLevel(), nl = +$('d-nl').value, levels = []; for (let k = 0; k < nl; k++) levels.push(base * Math.pow(1.6, k));
    const d2 = (sp.ppm2[0] - sp.ppm2[si2 - 1]) / (si2 - 1), d1 = (sp.ppm1[0] - sp.ppm1[si1 - 1]) / (si1 - 1);
    const px = c => X(sp.ppm2[0] - d2 * (ja + (c + 0.5) * fj - 0.5)), py = r => Y(sp.ppm1[0] - d1 * (ia + (r + 0.5) * fi - 0.5));
    const out = { pos: [], neg: [] };
    const run = (sign, dest) => {
      let gmax = 0; for (let i = 0; i < G.length; i++) if (sign * G[i] > gmax) gmax = sign * G[i];
      for (const L of levels) {
        if (L > gmax) break;
        for (let i = 0; i < nr - 1; i++) for (let j = 0; j < nc - 1; j++) {
          const a = sign * G[i * nc + j], b = sign * G[i * nc + j + 1], c = sign * G[(i + 1) * nc + j + 1], d = sign * G[(i + 1) * nc + j];
          const cs = (a >= L ? 1 : 0) | (b >= L ? 2 : 0) | (c >= L ? 4 : 0) | (d >= L ? 8 : 0);
          if (cs === 0 || cs === 15) continue;
          const T = () => [j + (L - a) / (b - a), i], Rt = () => [j + 1, i + (L - b) / (c - b)], B = () => [j + (L - d) / (c - d), i + 1], Lf = () => [j, i + (L - a) / (d - a)];
          const seg = (p, q) => dest.push([px(p[0]), py(p[1]), px(q[0]), py(q[1])]);
          switch (cs) {
            case 1: case 14: seg(Lf(), T()); break;
            case 2: case 13: seg(T(), Rt()); break;
            case 3: case 12: seg(Lf(), Rt()); break;
            case 4: case 11: seg(Rt(), B()); break;
            case 5: seg(Lf(), T()); seg(Rt(), B()); break;
            case 6: case 9: seg(T(), B()); break;
            case 7: case 8: seg(Lf(), B()); break;
            case 10: seg(T(), Rt()); seg(Lf(), B()); break;
          }
        }
      }
    };
    run(1, out.pos); if (sp.sens) run(-1, out.neg);
    return out;
  }

  /* ---------- scene ---------- */
  const nucRich = n => (n || '1H').replace(/^(\d+)/, '{^$1}');
  function label2d() { const p = (ser && ser.pulprog || '').toLowerCase(); return /cosy/.test(p) ? 'COSY' : /hsqc/.test(p) ? 'HSQC' : /hmbc/.test(p) ? 'HMBC' : /noesy/.test(p) ? 'NOESY' : /tocsy|mlev/.test(p) ? 'TOCSY' : /roesy/.test(p) ? 'ROESY' : '2D'; }
  function tickList(lo, hi, target) {
    const raw = (hi - lo) / target, pw = Math.pow(10, Math.floor(Math.log10(raw))), m = raw / pw, step = (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * pw, out = [];
    for (let t = Math.ceil(lo / step - 1e-9) * step; t <= hi + 1e-9; t += step) out.push(t);
    return { ticks: out, dec: Math.max(0, -Math.floor(Math.log10(step) + 1e-9)) };
  }
  function build(W, H, o) {
    const sp = S.sp, v = D.view, fs = o.fs, lw = o.lw, prims = [], projOn = $('d-proj').checked;
    const hi2 = v[0], lo2 = v[1], hi1 = v[2], lo1 = v[3];
    const top0 = (o.title ? fs * 2.2 : fs * 0.8) + (o.info ? fs * 1.3 : 0);
    const bottom = fs * 3.4, right = fs * 4.9, projT = projOn ? Math.min(H * 0.14, fs * 9) : 0, projL = projOn ? Math.min(W * 0.08, fs * 9) : 0;
    const xl = fs * 1.2 + projL + (projOn ? fs * 0.4 : 0), xr = W - right, yt = top0 + projT + (projOn ? fs * 0.4 : 0), yb = H - bottom;
    const X = p => xl + (hi2 - p) / (hi2 - lo2) * (xr - xl), Y = p => yt + (p - lo1) / (hi1 - lo1) * (yb - yt); /* F1 runs from the lowest ppm at the top to the highest at the bottom */
    const seg = contourSegs(v, X, Y, Math.max(40, Math.floor(xr - xl)), Math.max(40, Math.floor(yb - yt)));
    const cpos = o.exportMode ? o.col : css('--accent'), cneg = o.exportMode ? NEG : css('--danger');
    if (seg.pos.length) prims.push({ t: 'segs', segs: seg.pos, lw: lw * 0.8, c: cpos });
    if (seg.neg.length) prims.push({ t: 'segs', segs: seg.neg, lw: lw * 0.8, c: cneg });
    /* frame, ticks */
    const fg = o.fg;
    prims.push({ t: 'rect', x: xl, y: yt, w: xr - xl, h: yb - yt, stroke: fg, lw });
    const t2 = tickList(lo2, hi2, Math.max(3, Math.min(10, (xr - xl) / (fs * 5))));
    for (const t of t2.ticks) { const x = X(t); prims.push({ t: 'line', x1: x, y1: yb, x2: x, y2: yb + fs * 0.5, lw, c: fg }); prims.push({ t: 'text', x, y: yb + fs * 1.6, size: fs, anchor: 'middle', runs: [{ s: (Math.abs(t) < 1e-9 ? 0 : t).toFixed(t2.dec), k: 'n' }], c: fg }); }
    const t1 = tickList(lo1, hi1, Math.max(3, Math.min(10, (yb - yt) / (fs * 3.2))));
    for (const t of t1.ticks) { const y = Y(t); prims.push({ t: 'line', x1: xr, y1: y, x2: xr + fs * 0.5, y2: y, lw, c: fg }); prims.push({ t: 'text', x: xr + fs * 0.8, y: y + fs * 0.35, size: fs, anchor: 'start', runs: [{ s: (Math.abs(t) < 1e-9 ? 0 : t).toFixed(t1.dec), k: 'n' }], c: fg }); }
    prims.push({ t: 'text', x: (xl + xr) / 2, y: H - fs * 0.5, size: fs * 1.05, anchor: 'middle', runs: SC.rich('δ ' + nucRich(sp.nuc2) + ' (ppm)'), c: fg });
    prims.push({ t: 'text', x: W - fs * 0.4, y: (yt + yb) / 2, size: fs * 1.05, anchor: 'middle', rot: -90, runs: SC.rich('δ ' + nucRich(sp.nuc1) + ' (ppm)'), c: fg });
    /* diagonal */
    if ($('d-diag').checked) {
      const a = Math.max(lo2, lo1), b = Math.min(hi2, hi1);
      if (b > a) prims.push({ t: 'line', x1: X(a), y1: Y(a), x2: X(b), y2: Y(b), lw: lw * 0.7, c: fg, dash: [4, 3] });
    }
    /* projections (largest value in the window) */
    if (projOn) {
      const { mat, si1, si2 } = sp, ja = Math.max(0, Math.floor(ppmIdx(hi2, sp.ppm2))), jb = Math.min(si2 - 1, Math.ceil(ppmIdx(lo2, sp.ppm2))), ia = Math.max(0, Math.floor(ppmIdx(hi1, sp.ppm1))), ib = Math.min(si1 - 1, Math.ceil(ppmIdx(lo1, sp.ppm1)));
      const colMax = [], rowMax = []; let cm = 0, rm = 0;
      for (let j = ja; j <= jb; j++) { let m = 0; for (let i = ia; i <= ib; i++) { const q = Math.abs(mat[i * si2 + j]); if (q > m) m = q; } colMax.push(m); if (m > cm) cm = m; }
      for (let i = ia; i <= ib; i++) { let m = 0; for (let j = ja; j <= jb; j++) { const q = Math.abs(mat[i * si2 + j]); if (q > m) m = q; } rowMax.push(m); if (m > rm) rm = m; }
      const d2 = (sp.ppm2[0] - sp.ppm2[si2 - 1]) / (si2 - 1), d1 = (sp.ppm1[0] - sp.ppm1[si1 - 1]) / (si1 - 1), cols = Math.max(2, Math.floor(xr - xl)), rowsPx = Math.max(2, Math.floor(yb - yt));
      const topPts = [], leftPts = [], bl = yt - fs * 0.3;
      const nC = colMax.length, stepC = Math.max(1, Math.floor(nC / cols));
      for (let k = 0; k < nC; k += stepC) { let m = 0; for (let q = k; q < Math.min(nC, k + stepC); q++) if (colMax[q] > m) m = colMax[q]; topPts.push([X(sp.ppm2[0] - d2 * (ja + k)), bl - (cm ? m / cm : 0) * (projT - fs * 0.3)]); }
      const nR = rowMax.length, stepR = Math.max(1, Math.floor(nR / rowsPx)), bx = xl - fs * 0.3;
      for (let k = 0; k < nR; k += stepR) { let m = 0; for (let q = k; q < Math.min(nR, k + stepR); q++) if (rowMax[q] > m) m = rowMax[q]; leftPts.push([bx - (rm ? m / rm : 0) * (projL - fs * 0.3), Y(sp.ppm1[0] - d1 * (ia + k))]); }
      prims.push({ t: 'path', pts: topPts, lw, c: o.exportMode ? o.col : css('--trace') });
      prims.push({ t: 'path', pts: leftPts, lw, c: o.exportMode ? o.col : css('--trace') });
    }
    /* marked peaks */
    if ($('d-mark').checked) for (const p of D.peaks) {
      if (p.f2 > hi2 || p.f2 < lo2 || p.f1 > hi1 || p.f1 < lo1) continue;
      const x = X(p.f2), y = Y(p.f1), r = fs * 0.35;
      prims.push({ t: 'line', x1: x - r, y1: y, x2: x + r, y2: y, lw: lw * 0.8, c: fg }); prims.push({ t: 'line', x1: x, y1: y - r, x2: x, y2: y + r, lw: lw * 0.8, c: fg });
    }
    let ty = fs * 1.3;
    if (o.title) { prims.push({ t: 'text', x: W / 2, y: ty, size: fs * 1.15, bold: true, anchor: 'middle', runs: SC.rich(o.title), c: fg }); ty += fs * 1.4; }
    if (o.info) {
      const m = Math.round(ser.bf2), sol = (ser.solvent || '').replace(/(\D)(\d+)/g, '$1{_$2}');
      prims.push({ t: 'text', x: xr, y: ty, size: fs, anchor: 'end', runs: SC.rich(label2d() + ' (' + m + ' MHz' + (sol ? ', ' + sol : '') + ')'), c: fg });
    }
    return { prims, lay: { xl, xr, yt, yb, hi2, lo2, hi1, lo1, X, Y, W, H } };
  }
  function draw() {
    if (!S.sp) return;
    const W = stage.clientWidth, H = stage.clientHeight - 22; if (W < 50 || H < 50) return;
    const small = W < 520, font = css('--ui'); mw.font = font;
    const b = build(W, H, { fs: small ? 10 : 11.5, lw: 1.1, col: css('--trace'), fg: css('--muted'), info: $('e-info').checked, title: $('etitle').value });
    lay = b.lay;
    stage.querySelectorAll('svg').forEach(e => e.remove());
    const t = document.createElement('div'); t.innerHTML = SC.toSVG(b.prims, W, H, { font });
    const el = t.firstChild; el.setAttribute('preserveAspectRatio', 'none'); el.style.height = H + 'px'; el.style.top = '0';
    stage.insertBefore(el, stage.firstChild);
  }
  const redraw = () => { cancelAnimationFrame(raf); raf = requestAnimationFrame(draw); };

  /* ---------- peak list ---------- */
  const f2 = (p, d) => p.toFixed(d);
  function renderPeaks() {
    const sp = S.sp, homo = sp.nuc1 === sp.nuc2;
    const mx = D.peaks.reduce((m, p) => Math.max(m, Math.abs(p.h)), 0);
    let list = D.peaks.filter(p => Math.abs(p.h) > mx * 0.04);
    $('inone').hidden = list.length > 0;
    $('inone').textContent = 'No peaks above the lowest contour.';
    $('itb').innerHTML = list.slice(0, 120).map(p => '<tr><td class="n">' + p.f2.toFixed(sp.nuc2 === '1H' ? 3 : 2) + '</td><td class="n">' + p.f1.toFixed(sp.nuc1 === '1H' ? 3 : 2) + '</td><td class="n">' + (p.h < 0 ? '−' : '+') + '</td></tr>').join('');
    /* report */
    const dec = n => n === '1H' ? 2 : 1, items = [];
    const seen = [];
    for (const p of list) {
      if (homo && Math.abs(p.f2 - p.f1) < 0.06) continue;                       /* diagonal */
      if (homo && p.f1 > p.f2) continue;                                       /* mirror image */
      if (seen.some(q => Math.abs(q.f2 - p.f2) < 0.04 && Math.abs(q.f1 - p.f1) < (sp.nuc1 === '1H' ? 0.04 : 0.6))) continue;
      seen.push(p); items.push(p);
    }
    items.sort((a, b) => b.f2 - a.f2 || b.f1 - a.f1);
    const m = Math.round(ser.bf2), sol = ser.solvent || '';
    const head = label2d() + ' (' + m + ' MHz' + (sol ? ', ' + sol : '') + ') δ' + (homo ? 'H/δH ' : sp.nuc2.replace(/^\d+/, '') + '/δ' + sp.nuc1.replace(/^\d+/, '') + ' ');
    S.report = head + items.map(p => p.f2.toFixed(dec(sp.nuc2)) + '/' + p.f1.toFixed(dec(sp.nuc1)) + (sp.sens && p.h < 0 ? ' (−)' : '')).join(', ') + '.';
    $('acs').textContent = items.length ? S.report : '—';
  }

  /* ---------- interaction ---------- */
  const q = e => { const r = stage.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  const ppmAt = (x, y) => [lay.hi2 - (x - lay.xl) / (lay.xr - lay.xl) * (lay.hi2 - lay.lo2), lay.lo1 + (y - lay.yt) / (lay.yb - lay.yt) * (lay.hi1 - lay.lo1)];
  function box(x0, y0, x1, y1) {
    if (!sel) { sel = document.createElement('div'); sel.style.cssText = 'position:absolute;pointer-events:none;border:1px solid var(--accent);background:var(--accent-soft)'; stage.appendChild(sel); }
    sel.style.left = Math.min(x0, x1) + 'px'; sel.style.top = Math.min(y0, y1) + 'px'; sel.style.width = Math.abs(x1 - x0) + 'px'; sel.style.height = Math.abs(y1 - y0) + 'px'; sel.hidden = false;
  }
  stage.addEventListener('pointerdown', e => {
    if (S.dim !== 2 || !lay || e.button !== 0) return;
    e.preventDefault(); getSelection().removeAllRanges();
    const [x, y] = q(e); if (x < lay.xl || x > lay.xr || y < lay.yt || y > lay.yb) return;
    drag = { x, y, moved: false }; stage.setPointerCapture(e.pointerId);
  });
  stage.addEventListener('pointermove', e => {
    if (S.dim !== 2 || !lay) return;
    const [x, y] = q(e);
    if (drag) { if (Math.abs(x - drag.x) > 3 || Math.abs(y - drag.y) > 3) drag.moved = true; if (drag.moved) box(drag.x, drag.y, Math.max(lay.xl, Math.min(lay.xr, x)), Math.max(lay.yt, Math.min(lay.yb, y))); return; }
    const tip = $('tip');
    if (x > lay.xl && x < lay.xr && y > lay.yt && y < lay.yb) {
      const [p2, p1] = ppmAt(x, y), sp = S.sp, j = Math.round(ppmIdx(p2, sp.ppm2)), i = Math.round(ppmIdx(p1, sp.ppm1)), val = sp.mat[i * sp.si2 + j];
      tip.hidden = false; tip.textContent = 'F2 ' + p2.toFixed(3) + ' · F1 ' + p1.toFixed(2) + (val !== undefined ? ' · ' + (val / D.noise).toFixed(0) + '×' : '');
      tip.style.left = Math.min(x + 12, stage.clientWidth - 260) + 'px'; tip.style.top = Math.max(4, y - 26) + 'px';
    } else tip.hidden = true;
  });
  stage.addEventListener('pointerup', e => {
    if (S.dim !== 2 || !drag || !lay) return;
    const [x, y] = q(e), d = drag; drag = null; if (sel) sel.hidden = true;
    if (!d.moved) return;
    const cx = v => Math.max(lay.xl, Math.min(lay.xr, v)), cy = v => Math.max(lay.yt, Math.min(lay.yb, v));
    const a = ppmAt(cx(d.x), cy(d.y)), b = ppmAt(cx(x), cy(y));
    if (Math.abs(a[0] - b[0]) < 1e-3 || Math.abs(a[1] - b[1]) < 1e-2) return;
    D.view = [Math.max(a[0], b[0]), Math.min(a[0], b[0]), Math.max(a[1], b[1]), Math.min(a[1], b[1])]; draw();
  });
  stage.addEventListener('dblclick', () => { if (S.dim === 2 && S.sp) { D.view = fullView(S.sp); draw(); } });
  stage.addEventListener('wheel', e => {
    if (S.dim !== 2 || !S.sp) return; e.preventDefault();
    const t = $('d-thr'); t.value = Math.max(+t.min, Math.min(+t.max, Math.round(+t.value * Math.exp(e.deltaY * 0.0015)))); recontourLazy();
  }, { passive: false });
  let lz = 0; const recontourLazy = () => { cancelAnimationFrame(lz); lz = requestAnimationFrame(recontour); };
  const reLazy = () => { cancelAnimationFrame(lz); lz = requestAnimationFrame(() => reprocess(false)); };
  for (const id of ['d-win2', 'd-ssb2', 'd-win1', 'd-ssb1', 'd-zf1', 'd-inv', 'd-fl2', 'd-fl1', 'd-ref2', 'd-ref1', 'd-auto']) $(id).addEventListener('change', reLazy);
  for (const id of ['d-p02', 'd-p01']) $(id).addEventListener('input', () => { $('d-auto').checked = false; reLazy(); });
  for (const id of ['d-thr', 'd-nl']) $(id).addEventListener('input', recontourLazy);
  for (const id of ['d-proj', 'd-diag', 'd-mark']) $(id).addEventListener('change', () => { if (id === 'd-mark') recontour(); else draw(); });
  new ResizeObserver(() => { if (S.dim === 2) redraw(); }).observe(stage);
  for (const id of ['e-info']) $(id).addEventListener('change', () => { if (S.dim === 2) draw(); });
  $('etitle').addEventListener('input', () => { if (S.dim === 2) draw(); });

  window.NMRRead2D = { open, draw, build, reprocess, state: D };
})();
