// scipy.integrate.solve_ivp(method="RK45") 的移植：Dormand–Prince 5(4)、
// 相同的初始步長選擇、步長控制（safety 0.9、factor 0.2–10）與 4 次密集輸出插值。
(function (root) {
  "use strict";
  const C = [0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1];
  const A = [
    [],
    [1 / 5],
    [3 / 40, 9 / 40],
    [44 / 45, -56 / 15, 32 / 9],
    [19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
    [9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656],
  ];
  const B = [35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84];
  const E = [-71 / 57600, 0, 71 / 16695, -71 / 1920, 17253 / 339200, -22 / 525, 1 / 40];
  const P = [
    [1, -8048581381 / 2820520608, 8663915743 / 2820520608, -12715105075 / 11282082432],
    [0, 0, 0, 0],
    [0, 131558114200 / 32700410799, -68118460800 / 10900136933, 87487479700 / 32700410799],
    [0, -1754552775 / 470086768, 14199869525 / 1410260304, -10690763975 / 1880347072],
    [0, 127303824393 / 49829197408, -318862633887 / 49829197408, 701980252875 / 199316789632],
    [0, -282668133 / 205662961, 2019193451 / 616988883, -1453857185 / 822651844],
    [0, 40617522 / 29380423, -110615467 / 29380423, 69997945 / 29380423],
  ];
  const SAFETY = 0.9, MIN_FACTOR = 0.2, MAX_FACTOR = 10, ORDER = 4, ERR_EXP = -1 / (ORDER + 1);

  const norm = v => Math.sqrt(v.reduce((s, x) => s + x * x, 0) / v.length);

  function selectInitialStep(fun, t0, y0, f0, dir, rtol, atol, tBound) {
    const n = y0.length;
    if (n === 0) return Infinity;
    const interval = Math.abs(tBound - t0);
    if (interval === 0) return 0;
    const scale = y0.map(y => atol + Math.abs(y) * rtol);
    const d0 = norm(y0.map((y, i) => y / scale[i])), d1 = norm(f0.map((f, i) => f / scale[i]));
    const h0 = Math.min((d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1, interval);
    const y1 = y0.map((y, i) => y + h0 * dir * f0[i]);
    const f1 = fun(t0 + h0 * dir, y1);
    const d2 = norm(f1.map((f, i) => (f - f0[i]) / scale[i])) / h0;
    const h1 = (d1 <= 1e-15 && d2 <= 1e-15) ? Math.max(1e-6, h0 * 1e-3) : Math.pow(0.01 / Math.max(d1, d2), 1 / (ORDER + 1));
    return Math.min(100 * h0, h1, interval);
  }

  // 回傳 {t: t_eval, y: [每個分量的陣列]}
  function solveIVP(fun, tSpan, y0, tEval, opts = {}) {
    const rtol = opts.rtol ?? 1e-3, atol = opts.atol ?? 1e-6;
    const [t0, tBound] = tSpan, dir = Math.sign(tBound - t0) || 1, n = y0.length;
    let t = t0, y = y0.slice(), f = fun(t, y);
    let hAbs = selectInitialStep(fun, t, y, f, dir, rtol, atol, tBound);
    const out = Array.from({ length: n }, () => []);
    let ei = 0;
    const eps = 2.220446049250313e-16;
    while (dir * (t - tBound) < 0) {
      const minStep = 10 * Math.abs(nextAfter(t) - t);
      if (hAbs < minStep) hAbs = minStep;
      let accepted = false, rejected = false, yNew, fNew, h, tNew, K;
      while (!accepted) {
        if (hAbs < minStep) throw new Error("step size too small");
        h = hAbs * dir; tNew = t + h;
        if (dir * (tNew - tBound) > 0) tNew = tBound;
        h = tNew - t; hAbs = Math.abs(h);
        K = [f.slice()];
        for (let s = 1; s < 6; s++) {
          const ys = y.map((yi, i) => { let dy = 0; for (let j = 0; j < s; j++) dy += A[s][j] * K[j][i]; return yi + h * dy; });
          K.push(fun(t + C[s] * h, ys));
        }
        yNew = y.map((yi, i) => { let d = 0; for (let j = 0; j < 6; j++) d += B[j] * K[j][i]; return yi + h * d; });
        fNew = fun(t + h, yNew);
        K.push(fNew);
        const scale = y.map((yi, i) => atol + Math.max(Math.abs(yi), Math.abs(yNew[i])) * rtol);
        const errVec = y.map((_, i) => { let e = 0; for (let j = 0; j < 7; j++) e += K[j][i] * E[j]; return (e * h) / scale[i]; });
        const errNorm = norm(errVec);
        if (errNorm < 1) {
          let factor = errNorm === 0 ? MAX_FACTOR : Math.min(MAX_FACTOR, SAFETY * Math.pow(errNorm, ERR_EXP));
          if (rejected) factor = Math.min(1, factor);
          hAbs *= factor; accepted = true;
        } else {
          hAbs *= Math.max(MIN_FACTOR, SAFETY * Math.pow(errNorm, ERR_EXP)); rejected = true;
        }
      }
      // 密集輸出：Q = K^T P，y(t+θh) = y + h Σ Q_k θ^(k+1)
      const Q = Array.from({ length: n }, (_, i) => [0, 1, 2, 3].map(k => { let s = 0; for (let j = 0; j < 7; j++) s += K[j][i] * P[j][k]; return s; }));
      const tOld = t, hStep = tNew - tOld;
      while (ei < tEval.length && dir * (tEval[ei] - tNew) <= 0 && dir * (tEval[ei] - tOld) >= 0) {
        const x = (tEval[ei] - tOld) / hStep;
        for (let i = 0; i < n; i++) {
          const q = Q[i]; const p = x * (q[0] + x * (q[1] + x * (q[2] + x * q[3])));
          out[i].push(y[i] + hStep * p);
        }
        ei++;
      }
      t = tNew; y = yNew; f = fNew;
    }
    return { t: tEval.slice(0, ei), y: out };
  }
  function nextAfter(x) { if (x === 0) return Number.MIN_VALUE; const b = new Float64Array([Math.abs(x)]); const u = new BigUint64Array(b.buffer); u[0] += 1n; return b[0]; }

  const api = { solveIVP };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.RK45 = api;
})(typeof window !== "undefined" ? window : globalThis);
