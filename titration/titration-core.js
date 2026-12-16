// 滴定計算核心（對應 titration.py 的 TitrationCalculator）
(function (root) {
  "use strict";
  const Kw = 1e-14;

  // scipy.optimize.brentq 的移植（Brent 1973），xtol=1e-18、rtol=4*eps
  function brentq(f, xa, xb, xtol = 1e-18, rtol = 8.881784197001252e-16, maxiter = 100) {
    let xpre = xa, xcur = xb, xblk = 0, fpre = f(xpre), fcur = f(xcur), fblk = 0, spre = 0, scur = 0;
    if (fpre * fcur > 0) throw new Error("f(a) and f(b) must have different signs");
    if (fpre === 0) return xpre;
    if (fcur === 0) return xcur;
    for (let i = 0; i < maxiter; i++) {
      if (fpre !== 0 && fcur !== 0 && Math.sign(fpre) !== Math.sign(fcur)) {
        xblk = xpre; fblk = fpre; spre = scur = xcur - xpre;
      }
      if (Math.abs(fblk) < Math.abs(fcur)) {
        xpre = xcur; xcur = xblk; xblk = xpre;
        fpre = fcur; fcur = fblk; fblk = fpre;
      }
      const delta = (xtol + rtol * Math.abs(xcur)) / 2;
      const sbis = (xblk - xcur) / 2;
      if (fcur === 0 || Math.abs(sbis) < delta) return xcur;
      if (Math.abs(spre) > delta && Math.abs(fcur) < Math.abs(fpre)) {
        let stry;
        if (xpre === xblk) {
          stry = -fcur * (xcur - xpre) / (fcur - fpre);
        } else {
          const dpre = (fpre - fcur) / (xpre - xcur);
          const dblk = (fblk - fcur) / (xblk - xcur);
          stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre));
        }
        if (2 * Math.abs(stry) < Math.min(Math.abs(spre), 3 * Math.abs(sbis) - delta)) {
          spre = scur; scur = stry;
        } else {
          spre = sbis; scur = sbis;
        }
      } else {
        spre = sbis; scur = sbis;
      }
      xpre = xcur; fpre = fcur;
      if (Math.abs(scur) > delta) xcur += scur;
      else xcur += (sbis > 0 ? delta : -delta);
      fcur = f(xcur);
    }
    return xcur; // scipy 在 maxiter 用盡時以 RuntimeError 結束；此處回傳目前值
  }

  function computePHAcid(V, V0, C0, Ct, Ka) {
    const Vt = V0 + V;
    if (Vt <= 0) return NaN;
    const CT = (C0 * V0) / Vt, tit = (Ct * V) / Vt, n = Ka.length;
    const f = H => {
      let D = 1, prod = 1, sum = 0;
      for (let j = 0; j < n; j++) {
        prod *= Ka[j];
        D += prod / Math.pow(H, j + 1);
        sum += (j + 1) * prod * CT / Math.pow(H, j + 1);
      }
      return (H + tit) - (sum / D + Kw / H);
    };
    try { return -Math.log10(brentq(f, 1e-18, 1e4)); } catch (e) { return NaN; }
  }

  function computePHBase(V, V0, C0, Ct, Kb) {
    const Vt = V0 + V;
    if (Vt <= 0) return NaN;
    const CB = (C0 * V0) / Vt, cH = (Ct * V) / Vt, n = Kb.length;
    const f = OH => {
      const H = Kw / OH;
      let D = 1, prod = 1;
      for (let i = 0; i < n; i++) { prod *= Kb[i]; D += prod / Math.pow(OH, i + 1); }
      const B = CB / D;
      let pos = 0;
      for (let k = 1; k <= n; k++) {
        let pk = 1;
        for (let j = 0; j < k; j++) pk *= Kb[j];
        pos += k * B * (pk / Math.pow(OH, k));
      }
      return (H + pos) - (OH + cH);
    };
    try { return 14 + Math.log10(brentq(f, 1e-18, 1e4)); } catch (e) { return NaN; }
  }

  const api = { brentq, computePHAcid, computePHBase };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.Titration = api;
})(typeof window !== "undefined" ? window : globalThis);
