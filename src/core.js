var TopoCore = (function () {
  'use strict';

  var PRESETS = {
    table:  { label: 'Table',  aspect: 2.0, widthMm: 1500, deck: 2, sym: true,  vol: 0.30 },
    bench:  { label: 'Bench',  aspect: 2.4, widthMm: 1100, deck: 2, sym: true,  vol: 0.30 },
    shelf:  { label: 'Wall shelf', aspect: 2.0, widthMm: 700, deck: 2, sym: false, vol: 0.30 }
  };

  // support pad spans (in node columns) along the bottom edge, or the wall for the shelf
  function padSpans(preset, nelx) {
    var fw = Math.max(2, Math.round(0.05 * nelx));
    if (preset === 'shelf') return { wall: true, spans: [] };
    if (preset === 'bench') {
      var c1 = Math.round(0.2 * nelx), c2 = nelx - c1;
      return { wall: false, spans: [[c1 - fw, c1 + fw], [c2 - fw, c2 + fw]] };
    }
    return { wall: false, spans: [[0, fw], [nelx - fw, nelx]] };
  }

  function createSolver(cfg) {
    var nelx = cfg.nelx, nely = cfg.nely, nel = nelx * nely;
    var nny = nely + 1, nnx = nelx + 1, ndof = 2 * nnx * nny;
    var penal = 3, Emin = 1e-6, nu = 0.3;
    var volfrac = cfg.volfrac, rmin = Math.max(1.2, cfg.rmin);
    var sym = !!cfg.symmetric;

    // element stiffness (Andreassen et al. 2011)
    var k = [1/2 - nu/6, 1/8 + nu/8, -1/4 - nu/12, -1/8 + 3*nu/8, -1/4 + nu/12, -1/8 - nu/8, nu/6, 1/8 - 3*nu/8];
    var idx = [[0,1,2,3,4,5,6,7],[1,0,7,6,5,4,3,2],[2,7,0,5,6,3,4,1],[3,6,5,0,7,2,1,4],
               [4,5,6,7,0,1,2,3],[5,4,3,2,1,0,7,6],[6,3,4,1,2,7,0,5],[7,2,1,4,3,6,5,0]];
    var KE = new Float64Array(64), r, c;
    for (r = 0; r < 8; r++) for (c = 0; c < 8; c++) KE[r*8+c] = k[idx[r][c]] / (1 - nu*nu);
    var kdiag = KE[0];

    var edof = new Int32Array(nel * 8), ex, ey, e;
    for (ex = 0; ex < nelx; ex++) for (ey = 0; ey < nely; ey++) {
      e = ex * nely + ey;
      var TL = nny * ex + ey, BL = TL + 1, TR = nny * (ex + 1) + ey, BR = TR + 1;
      edof[e*8] = 2*BL; edof[e*8+1] = 2*BL+1; edof[e*8+2] = 2*BR; edof[e*8+3] = 2*BR+1;
      edof[e*8+4] = 2*TR; edof[e*8+5] = 2*TR+1; edof[e*8+6] = 2*TL; edof[e*8+7] = 2*TL+1;
    }

    // boundary conditions, loads, passive deck
    var free = new Uint8Array(ndof).fill(1), F = new Float64Array(ndof), passive = new Uint8Array(nel);
    var deck = cfg.deck | 0, i, j;
    for (ex = 0; ex < nelx; ex++) for (ey = 0; ey < deck; ey++) passive[ex * nely + ey] = 1;
    function node(i, j) { return nny * i + j; }
    function fixY(i, j) { free[2 * node(i, j) + 1] = 0; }
    function fixX(i, j) { free[2 * node(i, j)] = 0; }
    var fw = Math.max(2, Math.round(0.05 * nelx));
    if (cfg.preset === 'shelf') {
      for (j = 0; j <= nely; j++) { fixX(0, j); fixY(0, j); }
    } else if (cfg.preset === 'bench') {
      var c1 = Math.round(0.2 * nelx), c2 = nelx - c1;
      for (i = c1 - fw; i <= c1 + fw; i++) fixY(i, nely);
      for (i = c2 - fw; i <= c2 + fw; i++) fixY(i, nely);
      fixX(c1, nely); fixX(c2, nely);
    } else {
      for (i = 0; i <= fw; i++) { fixY(i, nely); fixY(nelx - i, nely); }
      fixX(0, nely); fixX(nelx, nely);
    }
    for (i = 0; i <= nelx; i++) F[2 * node(i, 0) + 1] = -1 / nnx;   // downward, spread over the top edge
    for (i = 0; i < ndof; i++) if (!free[i]) F[i] = 0;
    var fnorm = 0; for (i = 0; i < ndof; i++) fnorm += F[i] * F[i]; fnorm = Math.sqrt(fnorm);

    // density filter (hat kernel)
    var R = Math.ceil(rmin) - 1, starts = new Int32Array(nel + 1), nbr = [], wts = [];
    for (ex = 0; ex < nelx; ex++) for (ey = 0; ey < nely; ey++) {
      e = ex * nely + ey; starts[e] = nbr.length;
      for (i = Math.max(ex - R, 0); i <= Math.min(ex + R, nelx - 1); i++)
        for (j = Math.max(ey - R, 0); j <= Math.min(ey + R, nely - 1); j++) {
          var w = rmin - Math.sqrt((ex - i) * (ex - i) + (ey - j) * (ey - j));
          if (w > 0) { nbr.push(i * nely + j); wts.push(w); }
        }
    }
    starts[nel] = nbr.length;
    nbr = Int32Array.from(nbr); wts = Float64Array.from(wts);
    var Hs = new Float64Array(nel), dv = new Float64Array(nel), p;
    for (e = 0; e < nel; e++) { var s = 0; for (p = starts[e]; p < starts[e+1]; p++) s += wts[p]; Hs[e] = s; }
    for (e = 0; e < nel; e++) { var s2 = 0; for (p = starts[e]; p < starts[e+1]; p++) s2 += wts[p] / Hs[nbr[p]]; dv[e] = s2; }

    var mirror = new Int32Array(nel);
    for (ex = 0; ex < nelx; ex++) for (ey = 0; ey < nely; ey++) mirror[ex * nely + ey] = (nelx - 1 - ex) * nely + ey;

    var x = new Float64Array(nel).fill(volfrac), xPhys = new Float64Array(nel), xnew = new Float64Array(nel);
    var xTilde = new Float64Array(nel), tmpT = new Float64Array(nel), dproj = new Float64Array(nel), beta = 1, eta = 0.5;
    var Ee = new Float64Array(nel), ce = new Float64Array(nel), dc0 = new Float64Array(nel), dc = new Float64Array(nel);
    var u = new Float64Array(ndof), rr = new Float64Array(ndof), z = new Float64Array(ndof), pp = new Float64Array(ndof),
        Kp = new Float64Array(ndof), invd = new Float64Array(ndof);
    for (e = 0; e < nel; e++) if (passive[e]) x[e] = 1;

    function filterInto(src, dst) {
      for (var a = 0; a < nel; a++) {
        var s = 0;
        for (var q = starts[a]; q < starts[a+1]; q++) s += wts[q] * src[nbr[q]];
        dst[a] = s / Hs[a];
      }
    }
    function project() {
      var tb = Math.tanh(beta * eta), den = tb + Math.tanh(beta * (1 - eta));
      for (var a = 0; a < nel; a++) {
        if (passive[a]) { xPhys[a] = 1; dproj[a] = 0; continue; }
        var th = Math.tanh(beta * (xTilde[a] - eta));
        xPhys[a] = (tb + th) / den; dproj[a] = beta * (1 - th * th) / den;
      }
    }
    function volOf(xn) {
      filterInto(xn, tmpT);
      var tb = Math.tanh(beta * eta), den = tb + Math.tanh(beta * (1 - eta)), sum = 0;
      for (var a = 0; a < nel; a++) sum += passive[a] ? 1 : (tb + Math.tanh(beta * (tmpT[a] - eta))) / den;
      return sum;
    }
    filterInto(x, xTilde); project();

    function matvec(v, out) {
      out.fill(0);
      for (var a = 0; a < nel; a++) {
        var o = a * 8, d0 = edof[o], d1 = edof[o+1], d2 = edof[o+2], d3 = edof[o+3],
            d4 = edof[o+4], d5 = edof[o+5], d6 = edof[o+6], d7 = edof[o+7];
        var v0 = v[d0], v1 = v[d1], v2 = v[d2], v3 = v[d3], v4 = v[d4], v5 = v[d5], v6 = v[d6], v7 = v[d7];
        var E = Ee[a];
        for (var m = 0; m < 8; m++) {
          var b = m * 8;
          var t = (KE[b] * v0 + KE[b+1] * v1 + KE[b+2] * v2 + KE[b+3] * v3 +
                   KE[b+4] * v4 + KE[b+5] * v5 + KE[b+6] * v6 + KE[b+7] * v7) * E;
          out[edof[o+m]] += t;
        }
      }
      for (var q = 0; q < ndof; q++) if (!free[q]) out[q] = 0;
    }

    // banded Cholesky (direct solve, exact)
    var hb = 2 * nny + 3, bw = hb + 1;
    var Ab = new Float64Array(ndof * bw), yv = new Float64Array(ndof);
    var lastCg = 0;
    function solve() {
      var a, r8, c8, q, i, j, k;
      Ab.fill(0);
      for (a = 0; a < nel; a++) {
        var o = a * 8, E = Ee[a];
        for (r8 = 0; r8 < 8; r8++) {
          var dr = edof[o + r8]; if (!free[dr]) continue;
          for (c8 = 0; c8 < 8; c8++) {
            var dcol = edof[o + c8];
            if (dcol > dr || !free[dcol]) continue;
            Ab[dr * bw + (dcol - dr + hb)] += E * KE[r8 * 8 + c8];
          }
        }
      }
      for (q = 0; q < ndof; q++) if (!free[q]) Ab[q * bw + hb] = 1;
      for (i = 0; i < ndof; i++) {
        var jlo = i > hb ? i - hb : 0, pi = i * bw + hb - i;
        for (j = jlo; j <= i; j++) {
          var pj = j * bw + hb - j, klo = j > hb ? j - hb : 0; if (klo < jlo) klo = jlo;
          var s = Ab[pi + j];
          for (k = klo; k < j; k++) s -= Ab[pi + k] * Ab[pj + k];
          if (j < i) Ab[pi + j] = s / Ab[pj + j]; else Ab[pi + i] = Math.sqrt(s);
        }
      }
      for (i = 0; i < ndof; i++) {
        var jl = i > hb ? i - hb : 0, pi2 = i * bw + hb - i, s2 = free[i] ? F[i] : 0;
        for (k = jl; k < i; k++) s2 -= Ab[pi2 + k] * yv[k];
        yv[i] = s2 / Ab[pi2 + i];
      }
      for (i = ndof - 1; i >= 0; i--) {
        var s3 = yv[i], kh = i + hb < ndof - 1 ? i + hb : ndof - 1;
        for (k = i + 1; k <= kh; k++) s3 -= Ab[k * bw + hb - k + i] * u[k];
        u[i] = s3 / Ab[i * bw + hb];
      }
      for (q = 0; q < ndof; q++) if (!free[q]) u[q] = 0;
    }

    var state = { iter: 0, change: 1, compliance: 0, volume: volfrac, cg: 0, beta: 1 };
    function betaFor(it) { return it < 20 ? 1 : it < 40 ? 2 : it < 60 ? 4 : it < 85 ? 8 : 16; }

    function step() {
      var a, q, m;
      var nb = betaFor(state.iter); if (nb !== beta) { beta = nb; project(); }
      for (a = 0; a < nel; a++) Ee[a] = Emin + Math.pow(xPhys[a], penal) * (1 - Emin);
      solve();
      var comp = 0;
      for (a = 0; a < nel; a++) {
        var o = a * 8, s = 0;
        for (r = 0; r < 8; r++) {
          var t = 0, ur = u[edof[o + r]];
          for (c = 0; c < 8; c++) t += KE[r*8+c] * u[edof[o + c]];
          s += ur * t;
        }
        ce[a] = s; comp += Ee[a] * s;
        dc0[a] = -penal * (1 - Emin) * Math.pow(xPhys[a], penal - 1) * s * dproj[a] / Hs[a];
      }
      for (a = 0; a < nel; a++) {
        var sum = 0;
        for (q = starts[a]; q < starts[a+1]; q++) sum += wts[q] * dc0[nbr[q]];
        dc[a] = sum;
      }
      if (sym) for (a = 0; a < nel; a++) { var mi = mirror[a]; if (mi > a) { var av = 0.5 * (dc[a] + dc[mi]); dc[a] = av; dc[mi] = av; } }

      for (a = 0; a < nel; a++) {
        var sv = 0;
        for (q = starts[a]; q < starts[a+1]; q++) sv += wts[q] * dproj[nbr[q]] / Hs[nbr[q]];
        dv[a] = Math.max(sv, 1e-12);
      }
      var l1 = 0, l2 = 1e9, move = beta >= 16 ? 0.05 : beta >= 8 ? 0.1 : 0.2, target = volfrac * nel, lmid;
      for (var bis = 0; bis < 60 && (l2 - l1) / (l1 + l2) > 1e-4; bis++) {
        lmid = 0.5 * (l1 + l2);
        for (a = 0; a < nel; a++) {
          var xv;
          if (passive[a]) xv = 1;
          else {
            var ratio = Math.sqrt(Math.max(0, -dc[a]) / dv[a] / lmid);
            xv = Math.max(0.001, Math.max(x[a] - move, Math.min(1, Math.min(x[a] + move, x[a] * ratio))));
          }
          xnew[a] = xv;
        }
        if (volOf(xnew) > target) l1 = lmid; else l2 = lmid;
      }
      if (sym) for (a = 0; a < nel; a++) { var mj = mirror[a]; if (mj > a) { var avx = 0.5 * (xnew[a] + xnew[mj]); xnew[a] = avx; xnew[mj] = avx; } }
      var change = 0;
      for (a = 0; a < nel; a++) { var df = Math.abs(xnew[a] - x[a]); if (df > change) change = df; x[a] = xnew[a]; }
      filterInto(x, xTilde); project();
      var act = 0; for (a = 0; a < nel; a++) act += xPhys[a];
      state.iter++; state.change = change; state.compliance = comp; state.volume = act / nel; state.cg = lastCg; state.beta = beta;
      return state;
    }

    return { step: step, state: state, xPhys: xPhys, nelx: nelx, nely: nely, passive: passive,
             free: free, F: F, preset: cfg.preset, fw: fw };
  }

  // Marching squares on element densities, returns closed polylines in cell units (x right, y down)
  function contours(field, nelx, nely, thr, smooth) {
    var W = nelx + 2, H = nely + 2;
    function val(i, j) { return (i >= 1 && i <= nely && j >= 1 && j <= nelx) ? field[(j - 1) * nely + (i - 1)] : 0; }
    var segs = [], adj = {};
    function addSeg(ka, pa, kb, pb) {
      var s = segs.length; segs.push([ka, pa, kb, pb]);
      (adj[ka] = adj[ka] || []).push(s); (adj[kb] = adj[kb] || []).push(s);
    }
    for (var i = 0; i <= nely; i++) for (var j = 0; j <= nelx; j++) {
      var va = val(i, j), vb = val(i, j + 1), vc = val(i + 1, j + 1), vd = val(i + 1, j);
      var cs = (va >= thr ? 1 : 0) | (vb >= thr ? 2 : 0) | (vc >= thr ? 4 : 0) | (vd >= thr ? 8 : 0);
      if (cs === 0 || cs === 15) continue;
      var tt = (thr - va) / (vb - va), tb = (thr - vd) / (vc - vd), tl = (thr - va) / (vd - va), tr = (thr - vb) / (vc - vb);
      var T = ['h' + i + ',' + j, [j + tt - 0.5, i - 0.5]];
      var B = ['h' + (i + 1) + ',' + j, [j + tb - 0.5, i + 0.5]];
      var L = ['v' + i + ',' + j, [j - 0.5, i + tl - 0.5]];
      var Rg = ['v' + i + ',' + (j + 1), [j + 0.5, i + tr - 0.5]];
      function S(p, q) { addSeg(p[0], p[1], q[0], q[1]); }
      switch (cs) {
        case 1: case 14: S(L, T); break;
        case 2: case 13: S(T, Rg); break;
        case 3: case 12: S(L, Rg); break;
        case 4: case 11: S(Rg, B); break;
        case 6: case 9: S(T, B); break;
        case 7: case 8: S(L, B); break;
        case 5: case 10: {
          var center = (va + vb + vc + vd) / 4 >= thr;
          var joined = (cs === 5) ? center : !center;
          if (joined) { S(T, Rg); S(B, L); } else { S(L, T); S(Rg, B); }
        }
      }
    }
    var used = new Array(segs.length), loops = [];
    for (var s0 = 0; s0 < segs.length; s0++) {
      if (used[s0]) continue;
      var pts = [], cur = s0, key = segs[s0][0], guard = 0;
      // walk from key A through the loop
      pts.push(segs[s0][1]);
      used[s0] = true; key = segs[s0][2]; pts.push(segs[s0][3]);
      while (guard++ < 1e6) {
        var list = adj[key], nxt = -1;
        for (var q = 0; q < list.length; q++) if (!used[list[q]]) { nxt = list[q]; break; }
        if (nxt < 0) break;
        used[nxt] = true;
        var sg = segs[nxt];
        if (sg[0] === key) { key = sg[2]; pts.push(sg[3]); } else { key = sg[0]; pts.push(sg[1]); }
      }
      pts.pop(); // last point duplicates the first
      if (pts.length > 2) loops.push(pts);
    }
    if (smooth) {
      for (var it = 0; it < smooth; it++) loops = loops.map(function (pts) {
        var out = [], n = pts.length;
        for (var a = 0; a < n; a++) {
          var P = pts[a], Q = pts[(a + 1) % n];
          out.push([0.75 * P[0] + 0.25 * Q[0], 0.75 * P[1] + 0.25 * Q[1]]);
          out.push([0.25 * P[0] + 0.75 * Q[0], 0.25 * P[1] + 0.75 * Q[1]]);
        }
        return out;
      });
    }
    return loops;
  }

  function toSvg(loops, cellMm, widthMm, heightMm, note) {
    function f(v) { return (Math.round(v * cellMm * 100) / 100).toString(); }
    var d = loops.map(function (pts) {
      return 'M' + pts.map(function (p) { return f(p[0] + 0.0) + ' ' + f(p[1] + 0.0); }).join('L') + 'Z';
    }).join(' ');
    return '<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="' + widthMm + 'mm" height="' + heightMm +
      'mm" viewBox="0 0 ' + widthMm + ' ' + heightMm + '">\n<!-- ' + note + ' -->\n<path d="' + d +
      '" fill="none" stroke="#000" stroke-width="0.3" fill-rule="evenodd"/>\n</svg>\n';
  }

  return { createSolver: createSolver, contours: contours, toSvg: toSvg, padSpans: padSpans, PRESETS: PRESETS };
})();
if (typeof module !== 'undefined') module.exports = TopoCore;
