/* align.js: BLOSUM62 and a Gotoh affine-gap aligner (global, free end gaps) for target to template alignment. */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(); else root.Align = factory(); })(typeof self !== 'undefined' ? self : this, function () {
'use strict';
const ORD = 'ARNDCQEGHILKMFPSTWYV', ROWS = `4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4`;
const B = ROWS.split('\n').map(r => r.trim().split(/\s+/).map(Number));
const sc = (a, b) => { const i = ORD.indexOf(a), j = ORD.indexOf(b); return i < 0 || j < 0 ? -1 : B[i][j]; };
const NEG = -1e9;
/* returns { pairs:[[ti,pi]], a, b, identity, similarity, score }; ti or pi is -1 for a gap */
function align(target, template, opt) {
  opt = opt || {}; const go = opt.open === undefined ? -11 : opt.open, ge = opt.ext === undefined ? -1 : opt.ext;
  const n = target.length, m = template.length, W = m + 1, S = (n + 1) * W;
  const M = new Int32Array(S).fill(NEG), X = new Int32Array(S).fill(NEG), Y = new Int32Array(S).fill(NEG), tb = new Uint8Array(S * 3);
  const id = (i, j) => i * W + j; M[0] = 0;
  for (let i = 1; i <= n; i++) X[id(i, 0)] = 0; for (let j = 1; j <= m; j++) Y[id(0, j)] = 0;
  for (let i = 1; i <= n; i++) for (let j = 1; j <= m; j++) {
    const k = id(i, j), d = id(i - 1, j - 1), u = id(i - 1, j), l = id(i, j - 1);
    let b = M[d], bs = 0; if (X[d] > b) { b = X[d]; bs = 1; } if (Y[d] > b) { b = Y[d]; bs = 2; } M[k] = b + sc(target[i - 1], template[j - 1]); tb[k * 3] = bs;
    let x = M[u] + go, xs = 0; if (X[u] + ge > x) { x = X[u] + ge; xs = 1; } if (Y[u] + go > x) { x = Y[u] + go; xs = 2; } X[k] = x; tb[k * 3 + 1] = xs;
    let y = M[l] + go, ys = 0; if (Y[l] + ge > y) { y = Y[l] + ge; ys = 2; } if (X[l] + go > y) { y = X[l] + go; ys = 1; } Y[k] = y; tb[k * 3 + 2] = ys;
  }
  /* free end gaps: best cell in the last row or last column */
  let best = NEG, bi = n, bj = m, bst = 0;
  const tryC = (i, j) => { const k = id(i, j); [M[k], X[k], Y[k]].forEach((v, s) => { if (v > best) { best = v; bi = i; bj = j; bst = s; } }); };
  for (let j = 0; j <= m; j++) tryC(n, j); for (let i = 0; i <= n; i++) tryC(i, m);
  const pairs = []; for (let i = n; i > bi; i--) pairs.push([i - 1, -1]); for (let j = m; j > bj; j--) pairs.push([-1, j - 1]);
  let i = bi, j = bj, s = bst;
  while (i > 0 || j > 0) {
    if (i === 0) { pairs.push([-1, j - 1]); j--; continue; } if (j === 0) { pairs.push([i - 1, -1]); i--; continue; }
    const k = id(i, j), prev = tb[k * 3 + s];
    if (s === 0) { pairs.push([i - 1, j - 1]); i--; j--; } else if (s === 1) { pairs.push([i - 1, -1]); i--; } else { pairs.push([-1, j - 1]); j--; }
    s = prev;
  }
  pairs.reverse();
  let a = '', b = '', ident = 0, sim = 0, cols = 0;
  for (const [ti, pi] of pairs) { a += ti < 0 ? '-' : target[ti]; b += pi < 0 ? '-' : template[pi]; if (ti >= 0 && pi >= 0) { cols++; if (target[ti] === template[pi]) ident++; if (sc(target[ti], template[pi]) > 0) sim++; } }
  return { pairs, a, b, score: best, identity: cols ? ident / cols : 0, similarity: cols ? sim / cols : 0, aligned: cols, matches: ident };
}
return { align, score: sc };
});
