// EPIquence distance matrices for the run report and the surveillance pages: heatmap, label switches,
// colour legend, downloads and the SNP matrix view. Needs d3.
(function () {
  if (window.EpiqMatrix) return;
  const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const el = (html) => { const t = document.createElement("template"); t.innerHTML = html.trim(); return t.content.firstChild; };
  const fmtNum = (v, d) => (v == null || Number.isNaN(v) ? null : Number(v).toLocaleString("en-US", { minimumFractionDigits: d || 0, maximumFractionDigits: d || 0 }));
  function download(name, content, type) {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([content], { type }));
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }
  const GREEN = [26, 122, 46], YELLOW = [230, 199, 0], YELLOW_SNP = [230, 180, 0], RED = [180, 30, 30];
  const ramp = (t, lo, hi) => { t = Math.min(1, Math.max(0, t)); return lo.map((v, i) => Math.trunc(v + t * (hi[i] - v))); };
  // same colours as the outbreak and HGT reports
  function dualScale(v, max, breakAt, yellowHi = YELLOW, minSpan = null) {
    if (breakAt <= 0) breakAt = max > 0 ? max : 1;
    let rgb, ink;
    if (v <= breakAt) { const t = breakAt ? v / breakAt : 0; rgb = ramp(t, GREEN, YELLOW); ink = t < 0.5 ? "#fff" : "#333"; }
    else {
      let span = max - breakAt; span = minSpan != null ? Math.max(span, minSpan) : Math.max(span, 1e-12);
      const t = Math.min(1, (v - breakAt) / span); rgb = ramp(t, yellowHi, RED); ink = t > 0.3 ? "#fff" : "#333";
    }
    return [`rgb(${rgb.join(",")})`, ink];
  }
  const measure = (() => { const c = document.createElement("canvas").getContext("2d"); return (s, font) => { c.font = font; return c.measureText(s).width; }; })();
  const offDiag = (m) => m.flatMap((r, i) => r.filter((_, j) => j !== i));

  function heatmap({ labels, subs, matrix, color, fmt, unit, allValues }) {
    const n = labels.length;
    const fam = getComputedStyle(document.body).fontFamily;
    const font = `11px ${fam}`;
    let cell = n <= 10 ? 36 : n <= 20 ? 28 : n <= 40 ? 18 : n <= 80 ? 11 : 7;
    let valSize = 10;
    if (allValues) {
      // every value shown: the same cell size for every matrix, wider only if a value needs it
      const widest = Math.max(...matrix.flat().map((v) => measure(fmt(v), `${valSize}px ${fam}`)));
      cell = Math.max(36, Math.ceil(widest) + 8);
    }
    const showText = allValues || cell >= 26;
    // subs: text, or a list of parts shown with separators; smaller than the labels
    const subFont = `9.5px ${fam}`, SEP = "  |  ";
    const parts = (i) => (!subs || !subs[i] ? [] : Array.isArray(subs[i]) ? subs[i].filter(Boolean) : [subs[i]]);
    // room for the longest label with all its parts, so nothing is cut off at the left
    const left = Math.ceil(Math.max(...labels.map((l, i) => measure(l, font) +
      (parts(i).length ? measure(`   ${parts(i).join(SEP)}`, subFont) : 0)))) + 16;
    const colW = Math.min(260, Math.max(...labels.map((l) => measure(l, font))));
    const top = Math.ceil(colW * Math.sin(Math.PI / 3)) + 12;
    const W = left + n * cell + Math.ceil(colW * 0.5) + 4, H = top + n * cell + 2;
    const max = Math.max(0, ...offDiag(matrix));
    const svg = d3.create("svg").attr("xmlns", "http://www.w3.org/2000/svg").attr("width", W).attr("height", H).attr("viewBox", `0 0 ${W} ${H}`);
    svg.append("rect").attr("width", W).attr("height", H).attr("fill", "#fff");
    // scoped: an inline <style> would otherwise apply to the whole page
    svg.attr("class", "eq-hm");
    svg.append("style").text(`.eq-hm text{font:11px ${fam};fill:#1f2328;white-space:pre}.eq-hm .sub{font-size:9.5px;fill:#6b7280}.eq-hm .sep{font-size:9.5px;fill:#c3c7cd}`);
    const g = svg.append("g").attr("transform", `translate(${left},${top})`);
    labels.forEach((l, j) => g.append("text").attr("transform", `translate(${j * cell + cell / 2 + 3},-6) rotate(-60)`).text(l));
    labels.forEach((l, i) => {
      const t = g.append("text").attr("x", -8).attr("y", i * cell + cell / 2).attr("dy", "0.35em").attr("text-anchor", "end").text(l);
      parts(i).forEach((part, k) => {
        if (k) t.append("tspan").attr("class", "sep").attr("xml:space", "preserve").text(SEP);
        t.append("tspan").attr("class", "sub").attr("xml:space", "preserve").text(k ? part : `   ${part}`);
      });
    });
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
      const v = matrix[i][j];
      const [bg, ink] = i === j ? ["#ececec", "#9aa0a6"] : color(v, max);
      const c = g.append("g").attr("transform", `translate(${j * cell},${i * cell})`);
      c.append("rect").attr("width", cell - 1).attr("height", cell - 1).attr("fill", bg)
        .append("title").text(`${labels[i]} vs ${labels[j]}: ${fmt(v)}${unit ? " " + unit : ""}`);
      if (showText) c.append("text").attr("x", (cell - 1) / 2).attr("y", (cell - 1) / 2).attr("dy", "0.35em").attr("text-anchor", "middle")
        .style("font-size", `${valSize}px`).style("fill", ink).style("pointer-events", "none").text(fmt(v));
    }
    return { svg: svg.node(), max };
  }
  const svgText = (node) => '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(node);

  // Each view's panel can go full screen (Esc or the button to leave).
  function toggleFullscreen(elm) {
    if (document.fullscreenElement || document.webkitFullscreenElement) (document.exitFullscreen || document.webkitExitFullscreen).call(document);
    else (elm.requestFullscreen || elm.webkitRequestFullscreen).call(elm);
  }
  function viewHead(host, acts, note) {
    const h = el(`<div class="view-head">${note ? `<span class="view-note">${note}</span>` : ""}<span class="acts"></span></div>`);
    acts.forEach(([label, fn]) => { const b = el(`<button type="button" class="act">${esc(label)}</button>`); b.addEventListener("click", fn); h.querySelector(".acts").append(b); });
    if (document.fullscreenEnabled || document.webkitFullscreenEnabled) {
      host.classList.add("fs-host");
      const fs = el(`<button type="button" class="act fs-btn">Full screen</button>`);
      fs.addEventListener("click", () => toggleFullscreen(host));
      h.querySelector(".acts").append(fs);
    }
    host.append(h);
    return h;
  }
  const labelChips = (items, onChange) => {
    const bar = el(`<div class="labels" role="group" aria-label="Labels"><span>Labels</span></div>`);
    items.forEach(([key, name, checked = true]) => {
      const t = el(`<label class="chip${checked ? "" : " off"}"><input type="checkbox"${checked ? " checked" : ""}> ${esc(name)}</label>`);
      t.querySelector("input").addEventListener("change", (e) => { t.classList.toggle("off", !e.target.checked); onChange(key, e.target.checked); });
      bar.append(t);
    });
    return bar;
  };
  ["fullscreenchange", "webkitfullscreenchange"].forEach((ev) => document.addEventListener(ev, () => {
    const on = document.fullscreenElement || document.webkitFullscreenElement;
    document.querySelectorAll(".fs-btn").forEach((b) => (b.textContent = on && on.contains(b) ? "Exit full screen" : "Full screen"));
  }));
  const legendRamp = (stops, lo, hi, note) => el(`<div class="legend-ramp"><span>${esc(lo)}</span><i style="background:linear-gradient(90deg,${stops})"></i><span>${esc(hi)}</span>${note ? `<span class="ln">${esc(note)}</span>` : ""}</div>`);

  // Row annotations from the matrix TSV: the columns before Sample_ID (MLST, genes, metadata)
  function snpAnnotations(snp) {
    const lines = (snp.tsv || "").split("\n").filter(Boolean);
    if (lines.length < 2) return [];
    const hdr = lines[0].split("\t"), sid = hdr.indexOf("Sample_ID");
    if (sid < 0) return [];
    const rows = {};
    lines.slice(1).forEach((l) => { const f = l.split("\t"); rows[f[sid]] = f; });
    const names = { MLST: "MLST", Resistance_Genes: "AMR genes", Chromosomal_AMR_Genes: "AMR genes" };
    return hdr.slice(0, sid).map((h, k) => ({ h, k })).filter(({ h }) => h !== "Isolate_ID" && h !== "Species").map(({ h, k }) => {
      const vals = snp.samples.map((s) => {
        const v = ((rows[s] || [])[k] || "").trim();
        if (!v || v === "-") return "";
        if (h === "MLST") return /^\d+$/.test(v) ? `ST${v}` : v;
        if (h === "Resistance_Genes" || h === "Chromosomal_AMR_Genes") return `(${v.replace(/;\s*/g, ", ")})`;
        return v;
      });
      return { key: h, name: names[h] || h.replace(/_/g, " "), vals };
    }).filter((a) => a.vals.some(Boolean));
  }

  // opts: fileName(s) -> download name
  function snpView(host, snp, id, opts = {}) {
    const fileName = opts.fileName || ((s) => s);
    const breakAt = opts.breakAt || 100;
    const col = (v, max) => dualScale(v, max, breakAt, YELLOW_SNP, 1);
    const annots = snpAnnotations(snp);
    // AMR gene lists are long: off at first so the matrix itself is in view
    const AMR = new Set(["Resistance_Genes", "Chromosomal_AMR_Genes"]);
    const on = new Set(annots.filter((a) => !AMR.has(a.key)).map((a) => a.key));
    const subs = () => snp.samples.map((_, i) => annots.filter((a) => on.has(a.key) && a.vals[i]).map((a) => a.vals[i]));
    const draw = () => heatmap({ labels: snp.samples, subs: on.size ? subs() : null, matrix: snp.matrix, unit: "SNPs", fmt: (v) => String(v), color: col, allValues: true });
    let hm = draw();
    const top = Math.max(hm.max, breakAt + 1);
    const head = viewHead(host, [["Download TSV", () => download(fileName(`${id}_snp_matrix.tsv`), snp.tsv, "text/tab-separated-values")],
      ["Download SVG", () => download(fileName(`${id}_snp_matrix.svg`), svgText(hm.svg), "image/svg+xml")]],
      `${snp.samples.length} isolates, pairwise SNP distances`);
    const v = el(`<div class="view heat"></div>`); v.append(hm.svg); host.append(v);
    if (annots.length) head.prepend(labelChips(annots.map((a) => [a.key, a.name, on.has(a.key)]), (k, checked) => {
      checked ? on.add(k) : on.delete(k);
      hm = draw();
      v.replaceChildren(hm.svg);
    }));
    host.append(legendRamp(`${col(0, top)[0]},${col(breakAt, top)[0]} 60%,${col(top, top)[0]}`, "0", `${breakAt}+ SNPs`, `max ${fmtNum(hm.max, 0)}`));
  }


  window.EpiqMatrix = { GREEN, YELLOW, YELLOW_SNP, RED, dualScale, measure, offDiag, heatmap, svgText, download,
                        toggleFullscreen, viewHead, labelChips, legendRamp, snpAnnotations, snpView };
})();
