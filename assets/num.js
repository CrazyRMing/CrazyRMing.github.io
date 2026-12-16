// 共用數值工具：與 numpy / scipy 行為對齊（polyfit cov、curve_fit absolute_sigma）
(function (root) {
  "use strict";

  // 標準常態亂數（Box–Muller）
  function randn() {
    let u = 0, v = 0;
    while (u === 0) u = Math.random();
    while (v === 0) v = Math.random();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }

  function linspace(a, b, n) {
    const out = new Array(n);
    if (n === 1) { out[0] = a; return out; }
    const step = (b - a) / (n - 1);
    for (let i = 0; i < n; i++) out[i] = a + step * i;
    out[n - 1] = b;
    return out;
  }

  // 小矩陣反矩陣（Gauss–Jordan，部分樞紐）
  function inv(M) {
    const n = M.length;
    const A = M.map((r, i) => r.concat(Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))));
    for (let c = 0; c < n; c++) {
      let p = c;
      for (let r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
      if (Math.abs(A[p][c]) < 1e-300) throw new Error("singular matrix");
      [A[c], A[p]] = [A[p], A[c]];
      const d = A[c][c];
      for (let j = 0; j < 2 * n; j++) A[c][j] /= d;
      for (let r = 0; r < n; r++) {
        if (r === c) continue;
        const f = A[r][c];
        if (f !== 0) for (let j = 0; j < 2 * n; j++) A[r][j] -= f * A[c][j];
      }
    }
    return A.map(r => r.slice(n));
  }

  // numpy.polyfit(x, y, deg, w=w, cov=True) 的對應實作。
  // 回傳 {p: 由高次到低次的係數, cov: 共變異矩陣}
  // numpy 2.x 的 cov 縮放：fac = sum((w*(y-yfit))^2) / (n - (deg+1))
  function polyfit(x, y, deg, w) {
    const n = x.length, m = deg + 1;
    // 為數值穩定，與 numpy 相同先縮放欄位
    const rows = x.map((xi, i) => {
      const wi = w ? w[i] : 1;
      const r = new Array(m);
      for (let j = 0; j < m; j++) r[j] = Math.pow(xi, deg - j) * wi;
      return r;
    });
    const yw = y.map((yi, i) => yi * (w ? w[i] : 1));
    const scale = new Array(m).fill(0);
    for (let j = 0; j < m; j++) {
      let s = 0;
      for (let i = 0; i < n; i++) s += rows[i][j] * rows[i][j];
      scale[j] = Math.sqrt(s) || 1;
    }
    const As = rows.map(r => r.map((v, j) => v / scale[j]));
    const ATA = Array.from({ length: m }, () => new Array(m).fill(0));
    const ATy = new Array(m).fill(0);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < m; j++) {
        ATy[j] += As[i][j] * yw[i];
        for (let k = 0; k < m; k++) ATA[j][k] += As[i][j] * As[i][k];
      }
    }
    const ATAi = inv(ATA);
    const cs = ATAi.map(r => r.reduce((s, v, k) => s + v * ATy[k], 0));
    const p = cs.map((c, j) => c / scale[j]);
    let resid = 0;
    for (let i = 0; i < n; i++) {
      let fit = 0;
      for (let j = 0; j < m; j++) fit += As[i][j] * cs[j];
      resid += (yw[i] - fit) ** 2;
    }
    const fac = resid / (n - m);
    const cov = ATAi.map((r, j) => r.map((v, k) => (v / (scale[j] * scale[k])) * fac));
    return { p, cov };
  }

  // scipy.optimize.curve_fit(lambda x,a,b: a*x**b, x, y, sigma=s, absolute_sigma=True)
  // Levenberg–Marquardt；初值與 scipy 相同為 (1, 1)，若失敗改用對數線性估計初值
  function powerFit(x, y, sigma) {
    const n = x.length;
    const chi2 = (a, b) => x.reduce((s, xi, i) => s + ((y[i] - a * Math.pow(xi, b)) / sigma[i]) ** 2, 0);
    function lm(a, b) {
      let lam = 1e-3, cur = chi2(a, b);
      for (let it = 0; it < 2000; it++) {
        let JTJ = [[0, 0], [0, 0]], JTr = [0, 0];
        for (let i = 0; i < n; i++) {
          const xb = Math.pow(x[i], b);
          const ja = xb / sigma[i], jb = (a * xb * Math.log(x[i])) / sigma[i];
          const r = (y[i] - a * xb) / sigma[i];
          JTJ[0][0] += ja * ja; JTJ[0][1] += ja * jb; JTJ[1][1] += jb * jb;
          JTr[0] += ja * r; JTr[1] += jb * r;
        }
        JTJ[1][0] = JTJ[0][1];
        let improved = false;
        for (let k = 0; k < 50; k++) {
          const M = [[JTJ[0][0] * (1 + lam), JTJ[0][1]], [JTJ[1][0], JTJ[1][1] * (1 + lam)]];
          let d;
          try { const Mi = inv(M); d = [Mi[0][0] * JTr[0] + Mi[0][1] * JTr[1], Mi[1][0] * JTr[0] + Mi[1][1] * JTr[1]]; }
          catch (e) { lam *= 10; continue; }
          const na = a + d[0], nb = b + d[1];
          const nc = chi2(na, nb);
          if (isFinite(nc) && nc < cur) {
            const rel = (cur - nc) / (cur || 1);
            a = na; b = nb; cur = nc; lam = Math.max(lam / 10, 1e-12); improved = true;
            if (rel < 1e-15 && Math.abs(d[0]) <= 1e-12 * Math.abs(a) && Math.abs(d[1]) <= 1e-12 * Math.abs(b)) it = Infinity;
            break;
          }
          lam *= 10;
        }
        if (!improved) break;
      }
      return { a, b, chi2: cur };
    }
    let best = lm(1, 1);
    // 對數線性估計初值，避免 (1,1) 陷入局部極小
    const lx = x.map(Math.log), ly = y.map(Math.log);
    const g = polyfit(lx, ly, 1);
    const alt = lm(Math.exp(g.p[1]), g.p[0]);
    if (alt.chi2 < best.chi2) best = alt;
    const { a, b } = best;
    // absolute_sigma=True：pcov = inv(J^T J)（J 已除以 sigma）
    let JTJ = [[0, 0], [0, 0]];
    for (let i = 0; i < n; i++) {
      const xb = Math.pow(x[i], b);
      const ja = xb / sigma[i], jb = (a * xb * Math.log(x[i])) / sigma[i];
      JTJ[0][0] += ja * ja; JTJ[0][1] += ja * jb; JTJ[1][1] += jb * jb;
    }
    JTJ[1][0] = JTJ[0][1];
    const pcov = inv(JTJ);
    return { a, b, pcov };
  }

  // ---------- 數字格式（對應 Python 版） ----------
  const SUP = { "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹", "-": "⁻" };
  const toSup = n => String(n).split("").map(c => SUP[c]).join("");

  // Python 的 f"{x:.3g}"
  function g3(x, sig = 3) {
    if (x === 0) return "0";
    const e = Math.floor(Math.log10(Math.abs(x)));
    if (e < -4 || e >= sig) {
      let s = x.toExponential(sig - 1);
      let [m, ex] = s.split("e");
      if (m.includes(".")) m = m.replace(/0+$/, "").replace(/\.$/, "");
      const en = parseInt(ex, 10);
      return `${m}e${en < 0 ? "-" : "+"}${String(Math.abs(en)).padStart(2, "0")}`;
    }
    let s = x.toFixed(Math.max(0, sig - 1 - e));
    if (s.includes(".")) s = s.replace(/0+$/, "").replace(/\.$/, "");
    return s;
  }

  function sci3(x) {
    if (x === 0) return "0";
    let e = Math.floor(Math.log10(Math.abs(x)));
    let m = x / 10 ** e;
    return `${g3(m)}×10${toSup(e)}`;
  }

  // 一般顯示：|x|<0.01 或 >=1e4 用科學記號，否則 3 位有效數字
  function fmt(x) {
    if (x === 0) return "0";
    const ax = Math.abs(x);
    return (ax < 0.01 || ax >= 1e4) ? sci3(x) : g3(x);
  }

  function fmtTable(x) {
    const ax = Math.abs(x);
    if (ax < 0.01 && ax !== 0) return sci3(x);
    if (ax < 1) return x.toFixed(2);
    return x.toFixed(1);
  }

  function unifyDecimals(vals, th = 0.01) {
    const cand = vals.filter(v => Math.abs(v) >= th);
    let maxDec = 0;
    for (const v of cand) {
      const s = v.toFixed(8).replace(/0+$/, "").replace(/\.$/, "");
      maxDec = Math.max(maxDec, s.includes(".") ? s.split(".")[1].length : 0);
    }
    return vals.map(v => (Math.abs(v) < th && v !== 0) ? sci3(v) : v.toFixed(maxDec));
  }

  const api = { randn, linspace, inv, polyfit, powerFit, g3, sci3, fmt, fmtTable, unifyDecimals, toSup };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.Num = api;
})(typeof window !== "undefined" ? window : globalThis);
