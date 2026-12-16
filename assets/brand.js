// 品牌區塊：頁首、關於與版權、頁尾（對應 crazyrm_license.py）
(function () {
  const AUTHOR = "超狂阿明 (CrazyRM)";
  const EMAIL = "crazyrm01@gmail.com";
  const LINE = "https://bit.ly/crazyrmline";
  const SUPPORT = "https://portaly.cc/CrazyRM/support";
  const YEAR = new Date().getFullYear();
  const base = document.currentScript.src.replace(/assets\/brand\.js.*$/, "");

  window.Brand = {
    header(appName) {
      const h = document.createElement("div");
      h.className = "top";
      h.innerHTML = `<img src="${base}logo.png" alt="超狂阿明 LOGO"><h1></h1><a class="home" href="${base}">← 全部模擬</a>`;
      h.querySelector("h1").textContent = appName;
      return h;
    },
    about(appName, desc) {
      const d = document.createElement("details");
      d.className = "panel";
      d.innerHTML = `<summary>關於 <span class="n"></span>、版權與使用限制</summary>
<div class="legal">
<p><strong class="n"></strong> 由 <strong>${AUTHOR}</strong> 開發與維護。${desc ? "<br>" + desc : ""}</p>
<p>© ${YEAR} ${AUTHOR}。本應用程式、介面設計、程式邏輯、教學內容與產出格式，除另有明確標示外，均保留所有權利。</p>
<p>本工具提供教學、展示、研究與個人學習用途。未經作者書面同意，請勿重製、散布、改作、反向工程、移除作者資訊，或將本工具及其衍生內容用於商業服務、收費課程、出版品、機構部署或其他營利用途（<strong>禁止商業使用</strong>）。</p>
<p>若需商業授權、客製化開發、校園或機構導入，請先聯絡作者取得授權。</p>
<p>Line 社群：<a href="${LINE}" target="_blank" rel="noopener">${LINE}</a><br>
Portaly 支持作者：<a href="${SUPPORT}" target="_blank" rel="noopener">${SUPPORT}</a><br>
Email：<a href="mailto:${EMAIL}">${EMAIL}</a></p>
</div>`;
      d.querySelectorAll(".n").forEach(e => (e.textContent = appName));
      return d;
    },
    footer(appName) {
      const f = document.createElement("footer");
      f.innerHTML = `© ${YEAR} <strong>${AUTHOR}</strong>。<span class="n"></span> 僅供授權範圍內使用；未經同意請勿重製、散布、改作、商用或移除作者資訊。<br>
聯絡與支持：<a href="${LINE}" target="_blank" rel="noopener">Line 社群</a>｜<a href="${SUPPORT}" target="_blank" rel="noopener">Portaly</a>｜<a href="mailto:${EMAIL}">${EMAIL}</a><br>
本頁使用開源套件：<a href="https://github.com/plotly/plotly.js" target="_blank" rel="noopener">Plotly.js</a>（MIT）、<a href="https://github.com/SheetJS/sheetjs" target="_blank" rel="noopener">SheetJS</a>（Apache-2.0），版權屬各自作者。`;
      f.querySelector(".n").textContent = appName;
      return f;
    },
    // Plotly 版面：跟隨深淺色
    layout(extra) {
      const cs = getComputedStyle(document.documentElement);
      const ink = cs.getPropertyValue("--ink").trim(), grid = cs.getPropertyValue("--grid").trim();
      const L = {
        paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
        font: { color: ink, family: '-apple-system,"PingFang TC","Noto Sans TC","Microsoft JhengHei",sans-serif' },
        margin: { l: 70, r: 20, t: 46, b: 56 },
        xaxis: { gridcolor: grid, zeroline: false, griddash: "dash", exponentformat: "power" },
        yaxis: { gridcolor: grid, zeroline: false, griddash: "dash", exponentformat: "power" },
        legend: { bgcolor: "rgba(0,0,0,0)" },
      };
      const out = Object.assign(L, extra || {}, {
        xaxis: Object.assign(L.xaxis, (extra || {}).xaxis || {}),
        yaxis: Object.assign(L.yaxis, (extra || {}).yaxis || {}),
      });
      // 窄螢幕：圖例移到圖下方，避免蓋住曲線
      if (window.innerWidth < 640) {
        out.legend = { bgcolor: "rgba(0,0,0,0)", orientation: "h", x: 0, xanchor: "left", y: -0.28, yanchor: "top", font: { size: 11 } };
        out.margin = { l: 60, r: 12, t: 44, b: 40 };
        out.title = Object.assign({}, out.title, { font: { size: 14 } });
      }
      return out;
    },
    // 主色：淺色模式用普魯士藍（與 Python 版相同），深色模式改用亮藍以保持可讀
    dark() { return getComputedStyle(document.documentElement).getPropertyValue("--bg").trim().toLowerCase() === "#111418"; },
    prussian() { return this.dark() ? "#7fb2e5" : "#003153"; },
    config: { responsive: true, displaylogo: false, modeBarButtonsToRemove: ["select2d", "lasso2d"] },
  };
})();
