/* 3D SIMP topology optimization on a quarter model (mirror symmetry in x and z), plus meshing helpers.
   Units: one voxel is a unit cube. y is up, y index 0 is the bottom. */
var Topo3D = (function () {
  'use strict';
  var NU = 0.3, PENAL = 3, EMIN = 1e-4;
  var CORNER = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];

  function hexKE(nu) {
    var lam = nu / ((1 + nu) * (1 - 2 * nu)), mu = 1 / (2 * (1 + nu));
    var D = new Float64Array(36);
    D[0] = D[7] = D[14] = lam + 2 * mu;
    D[1] = D[2] = D[6] = D[8] = D[12] = D[13] = lam;
    D[21] = D[28] = D[35] = mu;
    var S = [[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]];
    var g = 1 / Math.sqrt(3), KE = new Float64Array(576), B = new Float64Array(144), DB = new Float64Array(144);
    for (var gx = -1; gx <= 1; gx += 2) for (var gy = -1; gy <= 1; gy += 2) for (var gz = -1; gz <= 1; gz += 2) {
      var xi = gx * g, eta = gy * g, ze = gz * g, a, r, c, k;
      B.fill(0);
      for (a = 0; a < 8; a++) {
        var sx = S[a][0], sy = S[a][1], sz = S[a][2];
        var bx = sx * (1 + sy * eta) * (1 + sz * ze) / 8 * 2;
        var by = sy * (1 + sx * xi) * (1 + sz * ze) / 8 * 2;
        var bz = sz * (1 + sx * xi) * (1 + sy * eta) / 8 * 2;
        B[3 * a] = bx; B[24 + 3 * a + 1] = by; B[48 + 3 * a + 2] = bz;
        B[72 + 3 * a] = by; B[72 + 3 * a + 1] = bx;
        B[96 + 3 * a + 1] = bz; B[96 + 3 * a + 2] = by;
        B[120 + 3 * a] = bz; B[120 + 3 * a + 2] = bx;
      }
      for (r = 0; r < 6; r++) for (c = 0; c < 24; c++) {
        var s = 0; for (k = 0; k < 6; k++) s += D[r * 6 + k] * B[k * 24 + c];
        DB[r * 24 + c] = s;
      }
      for (r = 0; r < 24; r++) for (c = 0; c < 24; c++) {
        var t = 0; for (k = 0; k < 6; k++) t += B[k * 24 + r] * DB[k * 24 + c];
        KE[r * 24 + c] += t / 8;
      }
    }
    return KE;
  }

  function even(n) { n = Math.round(n); return n % 2 ? n + 1 : n; }
  function inB(b, i, j, k) { return i >= b[0] && i <= b[1] && j >= b[2] && j <= b[3] && k >= b[4] && k <= b[5]; }
  function inE(b, i, j, k) { return i >= b[0] && i < b[1] && j >= b[2] && j < b[3] && k >= b[4] && k < b[5]; }

  /* ---------- pieces ----------
     s: width (x), depth (z), height (y), seat (chair seat height), deck (top or seat thickness), foot, leg (share of free space, percent),
        feat (mm), detail (target number of elements in the solved model). y is up. */
  var KINDS = {
    table: { symX: true, symZ: true }, bench: { symX: true, symZ: true }, pedestal: { symX: true, symZ: true }, lounge: { symX: true, symZ: false }, stool: { symX: true, symZ: true },
    chair: { symX: true, symZ: false }, shelf: { symX: true, symZ: false }
  };
  function buildProblem(kind, s, mult) {
    mult = mult || 1;
    var K = KINDS[kind], symX = K.symX, symZ = K.symZ;
    var modelVol = s.width * s.height * s.depth / ((symX ? 2 : 1) * (symZ ? 2 : 1)), h0 = Math.cbrt(modelVol / s.detail);
    var nx0 = Math.max(8, even(s.width / h0)), nx = nx0, h = s.width / nx0, ny, nz, best = 1e9, cx;
    for (cx = Math.max(8, even(nx0 * 0.8)); cx <= even(nx0 * 1.25); cx += 2) {
      var hh = s.width / cx, nzc = symZ ? Math.max(4, even(s.depth / hh)) : Math.max(4, Math.round(s.depth / hh)), nyc = Math.max(6, Math.round(s.height / hh));
      var sc = Math.abs(nzc * hh - s.depth) / s.depth + Math.abs(nyc * hh - s.height) / s.height + 0.15 * Math.abs(cx / nx0 - 1);
      if (sc < best) { best = sc; nx = cx; h = hh; nz = nzc; ny = nyc; }
    }
    if (mult > 1) { nx *= mult; ny *= mult; nz *= mult; h /= mult; }
    var deck = Math.min(Math.max(1, Math.round(s.deck / h)), Math.max(1, Math.floor(ny / 4)));
    var foot = Math.min(Math.max(1, Math.round(s.foot / h)), Math.max(1, Math.min(nx >> 1, symZ ? nz >> 1 : nz) - 2));
    var solid = [], voids = [], supports = [], loads = [], info = {};
    function feet(f) { return [[0, f, 0, 0, 0, f], [nx - f, nx, 0, 0, 0, f], [0, f, 0, 0, nz - f, nz], [nx - f, nx, 0, 0, nz - f, nz]]; }
    if (kind === 'table' || kind === 'stool' || kind === 'bench' || kind === 'pedestal') {
      solid.push([0, nx, ny - deck, ny, 0, nz]);
      if (kind === 'pedestal') { var pf = Math.max(1, Math.min(Math.round(foot / 2), (nx >> 1) - 2, (nz >> 1) - 2)); supports = [[(nx >> 1) - pf, (nx >> 1) + pf, 0, 0, (nz >> 1) - pf, (nz >> 1) + pf]]; }
      else supports = feet(foot);
      loads.push({ box: [0, nx, ny, ny, 0, nz], f: [0, -1, 0] });
      info = { planBelow: ny - deck, loadY: ny };
    } else if (kind === 'shelf') {
      solid.push([0, nx, ny - deck, ny, 0, nz]);
      supports.push([0, nx, 0, ny, 0, 0]);
      loads.push({ box: [0, nx, ny, ny, 0, nz], f: [0, -1, 0] });
      info = { planBelow: ny - deck, loadY: ny };
    } else { // chair: z = 0 is the back, z grows to the front. Seat is dished and the back wraps around the sitter; both are optimized slabs under thin skins.
      var seatTop = Math.min(ny - 4, Math.max(5, Math.round(s.seat / h))), skin = Math.max(0, Math.round(s.deck / h));
      var curve = s.curve || 0, dishC = Math.round(curve / h), wrapC = Math.round(curve * 0.9 / h);
      var T = Math.max(3, Math.round(110 / h)), TAN = 0;
      var shiftAt = function (ey) { return 0; }, shiftMax = 0;
      while (shiftMax + T + skin + wrapC > nz - 4 && T > 2) T--;
      dishC = Math.min(dishC, seatTop - skin - 2);
      var uA = function (ex) { var u = (ex + 0.5 - nx / 2) / (nx / 2); return u * u; }; // 0 at the centre, 1 at the edges
      var zfSeat = shiftMax + T + skin + wrapC, rows = ny - seatTop, ex, ey, ez, nFront = nz - zfSeat, mid = (zfSeat + nz) / 2, hw = nFront / 2;
      var seatLoadF = -1 / (nx * nFront), pushF = -0.35 / (nx * rows);
      solid.push([0, nx, seatTop - skin, seatTop, 0, zfSeat]); // flat seat under the back
      for (ex = 0; ex < nx; ex++) {
        for (ez = zfSeat; ez < nz; ez++) {
          var w = (ez + 0.5 - mid) / hw, dish = Math.round(dishC * (1 - uA(ex)) * (1 - w * w)), yTop = seatTop - dish;
          if (skin) solid.push([ex, ex + 1, yTop - skin, yTop, ez, ez + 1]);
          if (dish) voids.push([ex, ex + 1, yTop, seatTop, ez, ez + 1]);
          loads.push({ box: [ex, ex + 1, yTop, yTop, ez, ez + 1], f: [0, seatLoadF, 0] });
        }
        for (ey = seatTop; ey < ny; ey++) {
          var zb = shiftMax - shiftAt(ey), zf = zb + T + skin + Math.round(wrapC * uA(ex));
          if (skin) solid.push([ex, ex + 1, ey, ey + 1, zf - skin, zf]);
          if (zb > 0) voids.push([ex, ex + 1, ey, ey + 1, 0, zb]);
          voids.push([ex, ex + 1, ey, ey + 1, zf, nz]);
          loads.push({ box: [ex, ex + 1, ey, ey + 1, zf, zf], f: [0, 0, pushF] });
        }
      }
      supports = feet(foot);
      info = { planBelow: seatTop - skin - dishC, loadY: seatTop, seatTop: seatTop, zfSeat: zfSeat, zfTop: skin + T, skin: skin };
    }
    var cfg = { nx: nx, ny: ny, nz: nz, symX: symX, symZ: symZ, solid: solid, voids: voids, supports: supports, loads: loads,
      cscale: 1 / mult, share: s.leg / 100, rmin: Math.min(4.5, Math.max(2, s.feat / h)) };
    var mxq = symX ? nx >> 1 : nx, mzq = symZ ? nz >> 1 : nz, nfr = 0, ii, jj, kk, bb, fixedKind;
    for (kk = 0; kk < mzq; kk++) for (jj = 0; jj < ny; jj++) for (ii = 0; ii < mxq; ii++) {
      fixedKind = false;
      for (bb = 0; bb < solid.length; bb++) if (inE(solid[bb], ii, jj, kk)) fixedKind = true;
      for (bb = 0; bb < voids.length; bb++) if (inE(voids[bb], ii, jj, kk)) fixedKind = true;
      if (!fixedKind) nfr++;
    }
    info.nfree = nfr; info.ne = mxq * ny * mzq;
    return { kind: kind, cfg: cfg, cell: h, nx: nx, ny: ny, nz: nz, symX: symX, symZ: symZ, deck: deck, foot: foot, info: info };
  }

  function createSolver(cfg, init) {
    var nx = cfg.nx, ny = cfg.ny, nz = cfg.nz, symX = !!cfg.symX, symZ = !!cfg.symZ, mx = symX ? nx >> 1 : nx, mz = symZ ? nz >> 1 : nz, ne = mx * ny * mz;
    var share = cfg.share, rmin = cfg.rmin;
    var nnx = mx + 1, nny = ny + 1, nnz = mz + 1, nn = nnx * nny * nnz, ndof = 3 * nn;
    var KE = hexKE(NU), kdiag = new Float64Array(24), i, j, k, a, c, e, b;
    for (i = 0; i < 24; i++) kdiag[i] = KE[i * 25];

    var edof = new Int32Array(ne * 24), kind = new Uint8Array(ne), nfree = 0; // 0 free, 1 solid, 2 void
    for (k = 0; k < mz; k++) for (j = 0; j < ny; j++) for (i = 0; i < mx; i++) {
      e = i + mx * (j + ny * k);
      for (a = 0; a < 8; a++) {
        var nd = (i + CORNER[a][0]) + nnx * ((j + CORNER[a][1]) + nny * (k + CORNER[a][2]));
        for (c = 0; c < 3; c++) edof[e * 24 + 3 * a + c] = 3 * nd + c;
      }
      for (b = 0; b < cfg.solid.length; b++) if (inE(cfg.solid[b], i, j, k)) kind[e] = 1;
      for (b = 0; b < cfg.voids.length; b++) if (inE(cfg.voids[b], i, j, k)) kind[e] = 2;
      if (!kind[e]) nfree++;
    }
    var fixed = new Uint8Array(ndof), f = new Float64Array(ndof);
    var nodeIn = function (list, ni, nj, nk) { for (var q = 0; q < list.length; q++) if (inB(list[q], ni, nj, nk)) return true; return false; };
    for (k = 0; k < nnz; k++) for (j = 0; j < nny; j++) for (i = 0; i < nnx; i++) {
      var nd2 = i + nnx * (j + nny * k);
      if (nodeIn(cfg.supports, i, j, k)) { fixed[3 * nd2] = 1; fixed[3 * nd2 + 1] = 1; fixed[3 * nd2 + 2] = 1; }
      if (symX && i === mx) fixed[3 * nd2] = 1;
      if (symZ && k === mz) fixed[3 * nd2 + 2] = 1;
    }
    cfg.loads.forEach(function (L) {
      var bx = L.box, nfull = (bx[1] - bx[0] + 1) * (bx[3] - bx[2] + 1) * (bx[5] - bx[4] + 1);
      for (var kk = 0; kk < nnz; kk++) for (var jj = 0; jj < nny; jj++) for (var ii = 0; ii < nnx; ii++) {
        if (!inB(bx, ii, jj, kk)) continue;
        var wgt = (symX && ii === mx ? 0.5 : 1) * (symZ && kk === mz ? 0.5 : 1), nd3 = ii + nnx * (jj + nny * kk);
        for (var cc = 0; cc < 3; cc++) f[3 * nd3 + cc] += L.f[cc] / nfull * wgt;
      }
    });
    var fnorm = 0; for (i = 0; i < ndof; i++) fnorm += f[i] * f[i]; fnorm = Math.sqrt(fnorm) || 1;

    // density filter as CSR, reflecting at symmetry planes
    var rowPtr = new Int32Array(ne + 1), cols = [], vals = [], rr = Math.ceil(rmin) - 1, ix, iy, iz, dx, dy, dz, w, x2, y2, z2;
    for (iz = 0; iz < mz; iz++) for (iy = 0; iy < ny; iy++) for (ix = 0; ix < mx; ix++) {
      e = ix + mx * (iy + ny * iz); var start = cols.length, sum = 0;
      for (dz = -rr; dz <= rr; dz++) for (dy = -rr; dy <= rr; dy++) for (dx = -rr; dx <= rr; dx++) {
        w = rmin - Math.sqrt(dx * dx + dy * dy + dz * dz); if (w <= 0) continue;
        x2 = ix + dx; y2 = iy + dy; z2 = iz + dz;
        if (y2 < 0 || y2 >= ny) continue;
        if (x2 < 0) continue; if (x2 >= mx) { if (!symX) continue; x2 = 2 * mx - 1 - x2; if (x2 < 0) continue; }
        if (z2 < 0) continue; if (z2 >= mz) { if (!symZ) continue; z2 = 2 * mz - 1 - z2; if (z2 < 0) continue; }
        cols.push(x2 + mx * (y2 + ny * z2)); vals.push(w); sum += w;
      }
      for (var m = start; m < cols.length; m++) vals[m] /= sum;
      rowPtr[e + 1] = cols.length;
    }
    var col = Int32Array.from(cols), val = Float32Array.from(vals);

    var x = new Float64Array(ne), xt = new Float64Array(ne), xPhys = new Float64Array(ne), tmp = new Float64Array(ne);
    var dproj = new Float64Array(ne), Ee = new Float64Array(ne), ce = new Float64Array(ne);
    var dcx = new Float64Array(ne), dvx = new Float64Array(ne), xnew = new Float64Array(ne);
    var u = new Float64Array(ndof), r = new Float64Array(ndof), z = new Float64Array(ndof), p = new Float64Array(ndof), Ap = new Float64Array(ndof), invd = new Float64Array(ndof);
    for (e = 0; e < ne; e++) x[e] = kind[e] === 1 ? 1 : kind[e] === 2 ? 0 : share;
    var beta = 1, eta = 0.5, iter = 0, c0 = 0, cscale = cfg.cscale || 1;
    if (init) { for (e = 0; e < ne; e++) if (!kind[e]) x[e] = init.x[e]; iter = init.iter; c0 = init.c0; }

    function filt(src, dst) {
      for (var e1 = 0; e1 < ne; e1++) { var s = 0; for (var m1 = rowPtr[e1]; m1 < rowPtr[e1 + 1]; m1++) s += val[m1] * src[col[m1]]; dst[e1] = s; }
    }
    function filtT(src, dst) {
      dst.fill(0);
      for (var e1 = 0; e1 < ne; e1++) { var s = src[e1]; for (var m1 = rowPtr[e1]; m1 < rowPtr[e1 + 1]; m1++) dst[col[m1]] += val[m1] * s; }
    }
    function project(src, dst, dd) {
      var t0 = Math.tanh(beta * eta), t1 = Math.tanh(beta * (1 - eta)), den = t0 + t1;
      for (var e1 = 0; e1 < ne; e1++) {
        if (kind[e1]) { dst[e1] = kind[e1] === 1 ? 1 : 0; if (dd) dd[e1] = 0; continue; }
        var th = Math.tanh(beta * (src[e1] - eta));
        dst[e1] = (t0 + th) / den;
        if (dd) dd[e1] = beta * (1 - th * th) / den;
      }
    }
    var ue0 = new Float64Array(24);
    function matvec(v, y) {
      y.fill(0);
      var e1, a1, b1, ed, s, E;
      for (e1 = 0; e1 < ne; e1++) {
        E = Ee[e1]; ed = e1 * 24;
        for (a1 = 0; a1 < 24; a1++) ue0[a1] = v[edof[ed + a1]];
        for (a1 = 0; a1 < 24; a1++) {
          s = 0; var row = a1 * 24;
          for (b1 = 0; b1 < 24; b1++) s += KE[row + b1] * ue0[b1];
          y[edof[ed + a1]] += E * s;
        }
      }
      for (var d = 0; d < ndof; d++) if (fixed[d]) y[d] = 0;
    }
    function solve(tol, maxIt) {
      var d, e1, a1;
      for (d = 0; d < ndof; d++) invd[d] = 0;
      for (e1 = 0; e1 < ne; e1++) for (a1 = 0; a1 < 24; a1++) invd[edof[e1 * 24 + a1]] += Ee[e1] * kdiag[a1];
      for (d = 0; d < ndof; d++) invd[d] = fixed[d] || invd[d] === 0 ? 0 : 1 / invd[d];
      for (d = 0; d < ndof; d++) if (fixed[d]) u[d] = 0;
      matvec(u, Ap);
      var rz = 0, rn = 0;
      for (d = 0; d < ndof; d++) { r[d] = fixed[d] ? 0 : f[d] - Ap[d]; z[d] = invd[d] * r[d]; p[d] = z[d]; rz += r[d] * z[d]; rn += r[d] * r[d]; }
      var it = 0;
      while (Math.sqrt(rn) > tol * fnorm && it < maxIt) {
        matvec(p, Ap);
        var pAp = 0; for (d = 0; d < ndof; d++) pAp += p[d] * Ap[d];
        var al = rz / pAp, rz2 = 0; rn = 0;
        for (d = 0; d < ndof; d++) { u[d] += al * p[d]; r[d] -= al * Ap[d]; z[d] = invd[d] * r[d]; rz2 += r[d] * z[d]; rn += r[d] * r[d]; }
        var bt = rz2 / rz; rz = rz2;
        for (d = 0; d < ndof; d++) p[d] = z[d] + bt * p[d];
        it++;
      }
      return it;
    }

    function step() {
      iter++;
      beta = iter <= 15 ? 1 : iter <= 30 ? 2 : iter <= 45 ? 4 : iter <= 60 ? 8 : 16;
      var move = beta >= 16 ? 0.05 : beta >= 8 ? 0.1 : 0.2, e1, a1, b1;
      filt(x, xt); project(xt, xPhys, dproj);
      for (e1 = 0; e1 < ne; e1++) Ee[e1] = EMIN + Math.pow(xPhys[e1], PENAL) * (1 - EMIN);
      var cgIt = solve(iter <= 3 ? 1e-4 : (cfg.cgTol || 5e-3), cfg.cgMax || 150);
      var comp = 0, ue = new Float64Array(24);
      for (e1 = 0; e1 < ne; e1++) {
        for (a1 = 0; a1 < 24; a1++) ue[a1] = u[edof[e1 * 24 + a1]];
        var s = 0;
        for (a1 = 0; a1 < 24; a1++) { var t = 0, row = a1 * 24; for (b1 = 0; b1 < 24; b1++) t += KE[row + b1] * ue[b1]; s += ue[a1] * t; }
        ce[e1] = s; comp += Ee[e1] * s;
        tmp[e1] = -PENAL * Math.pow(xPhys[e1], PENAL - 1) * (1 - EMIN) * s * dproj[e1];
      }
      comp *= cscale;
      if (iter === 1) c0 = comp;
      filtT(tmp, dcx);
      for (e1 = 0; e1 < ne; e1++) tmp[e1] = dproj[e1];
      filtT(tmp, dvx);
      var smax = 0;
      for (e1 = 0; e1 < ne; e1++) { if (kind[e1]) continue; var sv = -dcx[e1] / Math.max(dvx[e1], 1e-12); if (sv > smax) smax = sv; }
      var l1 = 0, l2 = smax * 1e3 + 1e-30, guard = 0, xt2 = new Float64Array(ne), xp2 = new Float64Array(ne);
      while ((l2 - l1) / (l1 + l2) > 1e-5 && guard++ < 90) {
        var lm = 0.5 * (l1 + l2);
        for (e1 = 0; e1 < ne; e1++) {
          if (kind[e1]) { xnew[e1] = kind[e1] === 1 ? 1 : 0; continue; }
          var sv2 = Math.max(0, -dcx[e1]) / Math.max(dvx[e1], 1e-12);
          var xn = x[e1] * Math.sqrt(sv2 / lm);
          var lo = Math.max(0, x[e1] - move), hi = Math.min(1, x[e1] + move);
          xnew[e1] = xn < lo ? lo : xn > hi ? hi : xn;
        }
        filt(xnew, xt2); project(xt2, xp2, null);
        var vs = 0; for (e1 = 0; e1 < ne; e1++) if (!kind[e1]) vs += xp2[e1];
        if (vs / nfree > share) l1 = lm; else l2 = lm;
      }
      var change = 0;
      for (e1 = 0; e1 < ne; e1++) { var df = Math.abs(xnew[e1] - x[e1]); if (df > change) change = df; x[e1] = xnew[e1]; }
      var vol = 0; for (e1 = 0; e1 < ne; e1++) if (!kind[e1]) vol += xPhys[e1];
      var totalVol = 0; for (e1 = 0; e1 < ne; e1++) totalVol += xPhys[e1];
      var umax = 0; for (var q = 0; q < ndof; q += 3) { var um = u[q] * u[q] + u[q + 1] * u[q + 1] + u[q + 2] * u[q + 2]; if (um > umax) umax = um; }
      return { iter: iter, change: change, compliance: comp, c0: c0, volume: vol / nfree, cg: cgIt, beta: beta, umax: Math.sqrt(umax), totalVol: totalVol };
    }
    return { step: step, x: x, xPhys: xPhys, mx: mx, ny: ny, mz: mz, ne: ne, nfree: nfree, kind: kind, ndof: ndof };
  }


  /* stop rule shared by the page and the tests: sharp projection reached and compliance has stopped moving */
  function shouldStop(hist, st) {
    hist.push(st.compliance);
    if (st.iter >= 100) return true;
    if (st.beta < 16 || st.iter < 64 || hist.length < 6) return false;
    var c5 = hist[hist.length - 6];
    return Math.abs(c5 - st.compliance) / st.compliance < 0.004;
  }

  /* does a solid path run from the feet (or wall) to the loaded surface? 6-connected, density above one half */
  function connected(xq, cfg) {
    var nx = cfg.nx, ny = cfg.ny, nz = cfg.nz, mx = cfg.symX ? nx >> 1 : nx, mz = cfg.symZ ? nz >> 1 : nz, seen = new Uint8Array(mx * ny * mz), stack = [], i, j, k, e, q;
    var touches = function (list, ei, ej, ek) {
      for (var c = 0; c < 8; c++) { var ni = ei + CORNER[c][0], nj = ej + CORNER[c][1], nk = ek + CORNER[c][2]; for (var b = 0; b < list.length; b++) if (inB(list[b], ni, nj, nk)) return true; }
      return false;
    };
    var targets = cfg.loads.map(function (L) { return L.box; });
    for (k = 0; k < mz; k++) for (j = 0; j < ny; j++) for (i = 0; i < mx; i++) {
      e = i + mx * (j + ny * k);
      if (xq[e] > 0.5 && touches(cfg.supports, i, j, k)) { seen[e] = 1; stack.push(e); }
    }
    while (stack.length) {
      e = stack.pop(); i = e % mx; j = Math.floor(e / mx) % ny; k = Math.floor(e / (mx * ny));
      if (touches(targets, i, j, k)) return true;
      var nb = [[i - 1, j, k], [i + 1, j, k], [i, j - 1, k], [i, j + 1, k], [i, j, k - 1], [i, j, k + 1]];
      for (q = 0; q < 6; q++) {
        var a = nb[q][0], b = nb[q][1], d = nb[q][2];
        if (a < 0 || a >= mx || b < 0 || b >= ny || d < 0 || d >= mz) continue;
        var f2 = a + mx * (b + ny * d);
        if (!seen[f2] && xq[f2] > 0.5) { seen[f2] = 1; stack.push(f2); }
      }
    }
    return false;
  }

  /* ---------- meshing: quarter field -> full padded field -> trilinear x up -> surface nets ---------- */
  function fullPadded(xq, nx, ny, nz, symX, symZ) {
    var hx = symX ? nx >> 1 : nx, hz = symZ ? nz >> 1 : nz, X = nx + 2, Y = ny + 2, Z = nz + 2, P = new Float32Array(X * Y * Z), ix, iy, iz;
    for (iz = 0; iz < nz; iz++) for (iy = 0; iy < ny; iy++) for (ix = 0; ix < nx; ix++) {
      var qx = ix < hx ? ix : nx - 1 - ix, qz = iz < hz ? iz : nz - 1 - iz;
      P[(ix + 1) + X * ((iy + 1) + Y * (iz + 1))] = xq[qx + hx * (iy + ny * qz)];
    }
    return { P: P, X: X, Y: Y, Z: Z };
  }
  function axisMap(nf, up) {
    var i0 = new Int32Array(nf), w = new Float32Array(nf);
    for (var i = 0; i < nf; i++) { var u = i / up, f0 = Math.floor(u); if (f0 > (nf - 1) / up - 1) f0 = Math.floor((nf - 1) / up) - 1; i0[i] = f0; w[i] = u - f0; }
    return { i0: i0, w: w };
  }
  function upsample(pad, up) {
    var X = pad.X, Y = pad.Y, Z = pad.Z, FX = (X - 1) * up + 1, FY = (Y - 1) * up + 1, FZ = (Z - 1) * up + 1;
    var F = new Float32Array(FX * FY * FZ), mx = axisMap(FX, up), my = axisMap(FY, up), mz = axisMap(FZ, up), P = pad.P, i, j, k;
    for (k = 0; k < FZ; k++) {
      var z0 = mz.i0[k], wz = mz.w[k];
      for (j = 0; j < FY; j++) {
        var y0 = my.i0[j], wy = my.w[j];
        for (i = 0; i < FX; i++) {
          var x0 = mx.i0[i], wx = mx.w[i], o = x0 + X * (y0 + Y * z0);
          var c00 = P[o] * (1 - wx) + P[o + 1] * wx, c10 = P[o + X] * (1 - wx) + P[o + X + 1] * wx;
          var c01 = P[o + X * Y] * (1 - wx) + P[o + X * Y + 1] * wx, c11 = P[o + X * Y + X] * (1 - wx) + P[o + X * Y + X + 1] * wx;
          F[i + FX * (j + FY * k)] = (c00 * (1 - wy) + c10 * wy) * (1 - wz) + (c01 * (1 - wy) + c11 * wy) * wz;
        }
      }
    }
    return { F: F, FX: FX, FY: FY, FZ: FZ };
  }
  /* surface nets; returns grid-space positions and triangle indices */
  function surfaceNets(V, dx, dy, dz, thr) {
    var cellId = new Int32Array(dx * dy * dz).fill(-1), pos = [], idx = [], x, y, z, a, b;
    var EDGES = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];
    var cv = new Float64Array(8);
    for (z = 0; z < dz - 1; z++) for (y = 0; y < dy - 1; y++) for (x = 0; x < dx - 1; x++) {
      var mask = 0;
      for (a = 0; a < 8; a++) {
        var vv = V[(x + (a & 1)) + dx * ((y + ((a >> 1) & 1)) + dy * (z + ((a >> 2) & 1)))]; cv[a] = vv;
        if (vv >= thr) mask |= 1 << a;
      }
      if (mask === 0 || mask === 255) continue;
      var sx = 0, sy = 0, sz = 0, n = 0;
      for (var q = 0; q < 12; q++) {
        a = EDGES[q][0]; b = EDGES[q][1];
        if (((mask >> a) & 1) === ((mask >> b) & 1)) continue;
        var t = (thr - cv[a]) / (cv[b] - cv[a]);
        sx += (a & 1) + t * ((b & 1) - (a & 1)); sy += ((a >> 1) & 1) + t * (((b >> 1) & 1) - ((a >> 1) & 1)); sz += ((a >> 2) & 1) + t * (((b >> 2) & 1) - ((a >> 2) & 1)); n++;
      }
      cellId[x + dx * (y + dy * z)] = pos.length / 3;
      pos.push(x + sx / n, y + sy / n, z + sz / n);
    }
    var dims = [dx, dy, dz], p = [0, 0, 0];
    for (z = 0; z < dz; z++) for (y = 0; y < dy; y++) for (x = 0; x < dx; x++) {
      p[0] = x; p[1] = y; p[2] = z;
      var v0 = V[x + dx * (y + dy * z)] >= thr;
      for (var ax = 0; ax < 3; ax++) {
        var u = (ax + 1) % 3, w = (ax + 2) % 3;
        if (p[ax] + 1 >= dims[ax] || p[u] < 1 || p[w] < 1 || p[u] >= dims[u] - 1 || p[w] >= dims[w] - 1) continue;
        var q2 = [x, y, z]; q2[ax]++;
        var v1 = V[q2[0] + dx * (q2[1] + dy * q2[2])] >= thr;
        if (v0 === v1) continue;
        function cid(du, dw) { var c = [x, y, z]; c[u] += du; c[w] += dw; return cellId[c[0] + dx * (c[1] + dy * c[2])]; }
        var c00 = cid(-1, -1), c10 = cid(0, -1), c11 = cid(0, 0), c01 = cid(-1, 0);
        if (c00 < 0 || c10 < 0 || c11 < 0 || c01 < 0) continue;
        if (v0) { idx.push(c00, c10, c11, c00, c11, c01); } else { idx.push(c00, c11, c10, c00, c01, c11); }
      }
    }
    return { pos: Float32Array.from(pos), idx: Uint32Array.from(idx) };
  }
  /* remove tiny floating islands: keep triangle groups with at least 4% of the largest group's triangles */
  function dropSpecks(idx, n) {
    var par = new Int32Array(n), i, t;
    for (i = 0; i < n; i++) par[i] = i;
    function find(a) { while (par[a] !== a) { par[a] = par[par[a]]; a = par[a]; } return a; }
    for (t = 0; t < idx.length; t += 3) { var a = find(idx[t]), b = find(idx[t + 1]); par[b] = a; par[find(idx[t + 2])] = a; }
    var cnt = new Map(), mx = 0, r;
    for (t = 0; t < idx.length; t += 3) { r = find(idx[t]); cnt.set(r, (cnt.get(r) || 0) + 1); }
    cnt.forEach(function (v) { if (v > mx) mx = v; });
    var keep = [];
    for (t = 0; t < idx.length; t += 3) if (cnt.get(find(idx[t])) >= 0.04 * mx) keep.push(idx[t], idx[t + 1], idx[t + 2]);
    return Uint32Array.from(keep);
  }
  /* mesh in millimetres: x centred, y up from 0, z centred */
  function buildMesh(xq, nx, ny, nz, symX, symZ, cellMm, up, smoothIters) {
    var pad = fullPadded(xq, nx, ny, nz, symX, symZ), U = upsample(pad, up || 2);
    var m = surfaceNets(U.F, U.FX, U.FY, U.FZ, 0.5), pos = m.pos, n = pos.length / 3, i;
    for (i = 0; i < n; i++) {
      pos[3 * i] = ((pos[3 * i] / up) - 1 + 0.5 - nx / 2) * cellMm;
      pos[3 * i + 1] = ((pos[3 * i + 1] / up) - 1 + 0.5) * cellMm;
      pos[3 * i + 2] = ((pos[3 * i + 2] / up) - 1 + 0.5 - nz / 2) * cellMm;
    }
    var idx = dropSpecks(m.idx, n);
    if (smoothIters) {
      var acc = new Float32Array(pos.length), cnt = new Float32Array(n), it, t, a, b, c;
      for (it = 0; it < smoothIters; it++) {
        acc.fill(0); cnt.fill(0);
        for (t = 0; t < idx.length; t += 3) {
          a = idx[t]; b = idx[t + 1]; c = idx[t + 2];
          [[a, b, c], [b, c, a], [c, a, b]].forEach(function (tr) {
            for (var d = 0; d < 3; d++) acc[3 * tr[0] + d] += pos[3 * tr[1] + d] + pos[3 * tr[2] + d];
            cnt[tr[0]] += 2;
          });
        }
        for (i = 0; i < n; i++) if (cnt[i]) for (var d2 = 0; d2 < 3; d2++) pos[3 * i + d2] = 0.5 * pos[3 * i + d2] + 0.5 * acc[3 * i + d2] / cnt[i];
      }
    }
    return { pos: pos, idx: idx };
  }
  /* silhouettes (max along one axis) in the 2D layout the drawing code uses: array[col * rows + row], row 0 at the top */
  function silhouettes(xq, nx, ny, nz, symX, symZ, planBelow) {
    var hx = symX ? nx >> 1 : nx, hz = symZ ? nz >> 1 : nz, front = new Float32Array(nx * ny), plan = new Float32Array(nx * nz), side = new Float32Array(nz * ny), ix, iy, iz;
    for (iz = 0; iz < nz; iz++) for (iy = 0; iy < ny; iy++) for (ix = 0; ix < nx; ix++) {
      var qx = ix < hx ? ix : nx - 1 - ix, qz = iz < hz ? iz : nz - 1 - iz, v = xq[qx + hx * (iy + ny * qz)];
      var fi = ix * ny + (ny - 1 - iy); if (v > front[fi]) front[fi] = v;
      if (iy < planBelow) { var pi = ix * nz + (nz - 1 - iz); if (v > plan[pi]) plan[pi] = v; }
      var si = iz * ny + (ny - 1 - iy); if (v > side[si]) side[si] = v;
    }
    return { front: front, plan: plan, side: side };
  }
  function toStl(mesh, name) {
    var pos = mesh.pos, idx = mesh.idx, nt = idx.length / 3, buf = new ArrayBuffer(84 + 50 * nt), dv = new DataView(buf), t, o = 84, d;
    var hdr = (name || 'topology3d'); for (d = 0; d < Math.min(80, hdr.length); d++) dv.setUint8(d, hdr.charCodeAt(d));
    dv.setUint32(80, nt, true);
    for (t = 0; t < nt; t++) {
      var a = idx[3 * t] * 3, b = idx[3 * t + 1] * 3, c = idx[3 * t + 2] * 3;
      var ux = pos[b] - pos[a], uy = pos[b + 1] - pos[a + 1], uz = pos[b + 2] - pos[a + 2], vx = pos[c] - pos[a], vy = pos[c + 1] - pos[a + 1], vz = pos[c + 2] - pos[a + 2];
      var nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx, l = Math.sqrt(nx * nx + ny * ny + nz * nz) || 1;
      dv.setFloat32(o, nx / l, true); dv.setFloat32(o + 4, ny / l, true); dv.setFloat32(o + 8, nz / l, true);
      [a, b, c].forEach(function (vi, k) { for (var q = 0; q < 3; q++) dv.setFloat32(o + 12 + 12 * k + 4 * q, pos[vi + q], true); });
      o += 50;
    }
    return buf;
  }

  return { createSolver: createSolver, shouldStop: shouldStop, buildProblem: buildProblem, connected: connected, buildMesh: buildMesh, silhouettes: silhouettes, toStl: toStl, hexKE: hexKE };
})();
if (typeof module !== 'undefined') module.exports = Topo3D;
