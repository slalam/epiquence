/* EPIquence run report */
(function () {
  "use strict";
  const D = JSON.parse(document.getElementById("report-data").textContent);
  const $ = (id) => document.getElementById(id);
  const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const el = (html) => { const t = document.createElement("template"); t.innerHTML = html.trim(); return t.content.firstChild; };
  const fmtNum = (v, d) => (v == null || Number.isNaN(v) ? null : Number(v).toLocaleString("en-US", { minimumFractionDigits: d || 0, maximumFractionDigits: d || 0 }));
  const main = $("main");
  const run = D.run;
  const nav = [];

  const download = window.EpiqMatrix.download;
  const fileName = (s) => `${run.id ? run.id + "_" : ""}${s}`.replace(/[^\w.-]+/g, "_");
  const guard = (name, fn) => { try { fn(); } catch (e) { console.error(name, e); } };

  /* ── Header ── */
  $("run-title").textContent = run.id || "Run report";
  const meta = [run.description, run.group_id && `Group ${run.group_id}${run.group_description ? `, ${run.group_description}` : ""}`,
    `${run.isolates} isolate${run.isolates === 1 ? "" : "s"}`, run.timestamp].filter(Boolean);
  $("run-meta").innerHTML = meta.map((m) => `<span>${esc(m)}</span>`).join("");

  function addSection(id, title, navTitle, desc, note) {
    const s = el(`<section class="sec" id="${id}"><h2>${esc(title)}</h2></section>`);
    if (desc) s.append(el(`<p class="desc">${esc(desc)}</p>`));
    if (note) s.append(el(`<p class="note">${esc(note)}</p>`));
    main.append(s);
    nav.push({ id, title: navTitle || title });
    return s;
  }

  /* Tabs; each view is built when first shown */
  function tabs(host, items, { cls = "" } = {}) {
    const bar = el(`<div class="tabs ${cls}" role="tablist"></div>`);
    const body = el(`<div class="tab-body"></div>`);
    host.append(bar, body);
    const panes = [];
    const show = (i) => {
      [...bar.children].forEach((b, j) => { b.classList.toggle("on", j === i); b.setAttribute("aria-selected", j === i); });
      panes.forEach((p) => p && (p.hidden = true));
      if (!panes[i]) { panes[i] = el(`<div role="tabpanel"></div>`); body.append(panes[i]); guard("tab", () => items[i].build(panes[i])); }
      panes[i].hidden = false;
    };
    items.forEach((it, i) => {
      const b = el(`<button type="button" role="tab">${esc(it.label)}${it.hint ? `<small>${esc(it.hint)}</small>` : ""}</button>`);
      b.addEventListener("click", () => show(i));
      bar.append(b);
    });
    if (items.length) show(0);
    return { show };
  }

  /* Cluster list beside the selected cluster */
  function masterDetail(host, items, renderItem, { label }) {
    const wrap = el(`<div class="md"><div class="md-list" role="listbox" aria-label="${esc(label)}"></div><div class="md-detail"></div></div>`);
    host.append(wrap);
    const list = wrap.firstChild, detail = wrap.lastChild;
    const built = [];
    const pick = (i) => {
      [...list.children].forEach((b, j) => { b.classList.toggle("on", j === i); b.setAttribute("aria-selected", j === i); });
      built.forEach((b) => b && (b.hidden = true));
      if (!built[i]) { built[i] = el(`<div></div>`); detail.append(built[i]); guard("item", () => renderItem(items[i], built[i])); }
      built[i].hidden = false;
    };
    items.forEach((it, i) => {
      const b = el(`<button type="button" role="option"><span class="t">${it.titleHtml}</span><span class="m">${esc(it.meta || "")}</span></button>`);
      b.addEventListener("click", () => pick(i));
      list.append(b);
    });
    list.addEventListener("keydown", (e) => {
      const btns = [...list.children]; const i = btns.indexOf(document.activeElement);
      if (i < 0) return;
      const n = e.key === "ArrowDown" ? i + 1 : e.key === "ArrowUp" ? i - 1 : -1;
      if (n >= 0 && n < btns.length) { e.preventDefault(); btns[n].focus(); btns[n].click(); }
    });
    if (items.length) pick(0);
  }

  /* ── Colour tags: same value, same colour in every table ── */
  const NO_TAG = /^(|-|\?|unknown|none|novel|na|n\/a|nd)$/i;
  const tagKey = (c, v, row) => `${c.tag_by && row && row[c.tag_by] ? row[c.tag_by] + ":" : ""}${v}`;
  const tagHue = (() => {
    const counts = {};
    D.sections.forEach((sec) => sec.columns.filter((c) => c.tag).forEach((c) => {
      const dom = (counts[c.tag] = counts[c.tag] || new Map());
      sec.rows.forEach((r) => {
        const v = r[c.key];
        const vals = c.kind === "clusters" ? (v || []).map((e) => e.cluster) : Array.isArray(v) ? v : [v];
        vals.filter((x) => x != null && !NO_TAG.test(String(x).trim())).forEach((x) => {
          const k = tagKey(c, x, r); dom.set(k, (dom.get(k) || 0) + 1);
        });
      });
    }));
    // most frequent first, hues spread by the golden angle
    const hue = {};
    Object.entries(counts).forEach(([tag, dom], t) => {
      const keys = [...dom.keys()].sort((a, b) => dom.get(b) - dom.get(a) || a.localeCompare(b, undefined, { numeric: true }));
      hue[tag] = new Map(keys.map((k, i) => [k, Math.round((i * 137.508 + t * 47 + 210) % 360)]));
    });
    return (c, v, row) => (hue[c.tag] && hue[c.tag].get(tagKey(c, v, row)));
  })();
  const chip = (c, v, row) => {
    const h = c.tag && v != null && !NO_TAG.test(String(v).trim()) ? tagHue(c, v, row) : undefined;
    return h == null ? esc(v) : `<span class="tagc" style="--h:${h}">${esc(v)}</span>`;
  };

  /* ── Tables ── */
  // default cut-off widths; a column edge can be dragged wider
  const DEFAULT_W = { list: 260, clusters: 380, segments: 420, text: 240 };
  function cellFormat(c, ci) {
    const dash = () => el(`<span class="dash">–</span>`);
    const clip = (html, title) => el(`<span class="clip c${ci}" title="${esc(title)}">${html}</span>`);
    switch (c.kind) {
      // sorting stays numeric
      case "num": return (v) => { const f = fmtNum(v, c.fmt); return f == null ? dash() : f + (c.suffix || ""); };
      case "list": return (v, i, data) => {
        if (!v || !v.length) return dash();
        // one link per value
        if (c.link) return clip(v.map((x) => (NO_TAG.test(String(x).trim()) ? esc(x)
          : `<a href="${esc(c.link.replace("{}", encodeURIComponent(x)))}" target="_blank" rel="noopener">${esc(x)}</a>`)).join("; "), v.join("; "));
        return clip(c.tag ? v.map((x) => chip(c, x, data && data[i])).join(" ") : esc(v.join("; ")), v.join("; "));
      };
      case "clusters": return (v) => {
        if (!v || !v.length) return dash();
        const plain = v.map((e) => `${e.cluster}: ${e.genes.join("; ")}`).join(" | ");
        return clip(v.map((e) => `${c.tag ? chip(c, e.cluster) : `<span class="pc">${esc(e.cluster)}</span>`}: ${esc(e.genes.join("; "))}`).join(`<span class="sep">|</span>`), plain);
      };
      case "segments": return (v) => (v && v.length ? clip(v.map(esc).join(`<span class="sep">|</span>`), v.join(" | ")) : dash());
      case "link": return (v) => (v ? el(`<a class="clip c${ci}" href="${esc(c.link.replace("{}", encodeURIComponent(v)))}" target="_blank" rel="noopener">${esc(v)}</a>`) : dash());
      default:
        if (c.key === "species") return (v) => (v ? clip(`<i>${esc(v)}</i>`, v) : dash());
        return (v, i, data) => (v === "" || v == null ? dash() : clip(c.tag ? chip(c, v, data && data[i]) : esc(v), String(v)));
    }
  }
  const asText = (c, v) => {
    if (v == null) return "";
    if (c.kind === "clusters") return v.map((e) => `${e.cluster}: ${e.genes.join("; ")}`).join(" | ");
    if (c.kind === "segments") return v.join(" | ");
    if (Array.isArray(v)) return v.join("; ");
    return String(v);
  };

  /* ── Search: AND / OR / NOT, brackets, "phrases", column:value, column>number ── */
  const normName = (x) => String(x).toLowerCase().replace(/[^a-z0-9%]/g, "");
  function tokenize(q) {
    // split on spaces outside quotes
    const chunks = [];
    let cur = "", inq = false;
    for (const ch of q) {
      if (ch === '"') inq = !inq;
      if (/\s/.test(ch) && !inq) { if (cur) chunks.push(cur); cur = ""; } else cur += ch;
    }
    if (cur) chunks.push(cur);
    const out = [];
    for (let t of chunks) {
      // grouping brackets only; balanced ones stay (aac(6')-Ib-cr5)
      const opens = [], closes = [];
      while (t.startsWith("(") && (t.split("(").length > t.split(")").length || t === "(")) { opens.push("("); t = t.slice(1); }
      while (t.endsWith(")") && (t.split(")").length > t.split("(").length || t === ")")) { closes.push(")"); t = t.slice(0, -1); }
      out.push(...opens);
      if (t) out.push(t);
      out.push(...closes);
    }
    return out;
  }
  function compileQuery(q, sec) {
    const toks = tokenize(q);
    if (!toks.length) return { test: () => true, notes: [] };
    const notes = [];
    const unq = (x) => x.replace(/^"|"$/g, "");
    // number columns first for > <, text columns for : =
    const resolve = (name, op) => {
      const n = normName(name);
      if (!n) return null;
      const wantNum = !(op === ":" || op === "=" || op === "!=");
      const pick = (cols) => cols.find((c) => normName(c.key) === n || normName(c.title) === n)
        || cols.find((c) => normName(c.title).startsWith(n) || normName(c.key).startsWith(n))
        || cols.find((c) => normName(c.title).includes(n));
      return pick(sec.columns.filter((c) => (c.kind === "num") === wantNum)) || pick(sec.columns);
    };
    const textOf = (c, r) => asText(c, r[c.key]).toLowerCase();
    const term = (tok) => {
      const fm = /^("[^"]+"|[^:<>=!"]+?)(:|>=|<=|!=|>|<|=)(.*)$/.exec(tok);
      if (fm && fm[3] !== "") {
        fm[1] = unq(fm[1]);
        const c = resolve(fm[1], fm[2]);
        if (c) {
          const op = fm[2], raw = unq(fm[3]), val = raw.toLowerCase(), numVal = Number(raw.replace(/[x,%]/gi, ""));
          if (!notes.includes(`${fm[1]} → ${c.title}`) && normName(fm[1]) !== normName(c.title)) notes.push(`${fm[1]} → ${c.title}`);
          if (op === ":") return (r) => textOf(c, r).includes(val);
          const items = (r) => { const v = r[c.key]; return c.kind === "clusters" ? (v || []).map((e) => e.cluster) : Array.isArray(v) ? v : [v]; };
          if (!Number.isNaN(numVal) && op !== "=" && op !== "!=" || (c.kind === "num" && !Number.isNaN(numVal))) {
            const cmp = { ">": (a) => a > numVal, ">=": (a) => a >= numVal, "<": (a) => a < numVal, "<=": (a) => a <= numVal,
              "=": (a) => a === numVal, "!=": (a) => a !== numVal }[op];
            return (r) => items(r).some((x) => x != null && x !== "" && !Number.isNaN(Number(x)) && cmp(Number(x)));
          }
          const eq = (r) => items(r).some((x) => String(x ?? "").toLowerCase() === val);
          return op === "!=" ? (r) => !eq(r) : eq;
        }
        notes.push(`no column "${fm[1]}"`);
      }
      const val = unq(tok).toLowerCase();
      return (r, i) => rowText[i].includes(val);
    };
    let pos = 0;
    const peek = () => toks[pos], kw = (t, w) => t && t.toUpperCase() === w && !t.startsWith('"');
    const parseOr = () => { let a = parseAnd(); while (kw(peek(), "OR") || peek() === "||") { pos++; const b = parseAnd(); const x = a; a = (r, i) => x(r, i) || b(r, i); } return a; };
    const parseAnd = () => {
      let a = parseNot();
      while (pos < toks.length && peek() !== ")" && !kw(peek(), "OR") && peek() !== "||") {
        if (kw(peek(), "AND") || peek() === "&&") pos++;
        const b = parseNot(); const x = a; a = (r, i) => x(r, i) && b(r, i);
      }
      return a;
    };
    const parseNot = () => {
      const t = peek();
      if (kw(t, "NOT")) { pos++; const a = parseNot(); return (r, i) => !a(r, i); }
      if (t && t.length > 1 && t.startsWith("-") && !/^-\d/.test(t)) { toks[pos] = t.slice(1); const a = parseNot(); return (r, i) => !a(r, i); }
      return parsePrimary();
    };
    const parsePrimary = () => {
      const t = toks[pos++];
      if (t === undefined) throw new Error("the query ends too early");
      if (t === "(") { const a = parseOr(); if (toks[pos++] !== ")") throw new Error("a bracket is not closed"); return a; }
      if (t === ")") throw new Error("a closing bracket has no opening one");
      if (kw(t, "AND") || kw(t, "OR")) throw new Error(`${t.toUpperCase()} needs a term on both sides`);
      return term(t);
    };
    const rowText = sec._rowText;
    const fn = parseOr();
    if (pos < toks.length) throw new Error("a closing bracket has no opening one");
    return { test: fn, notes };
  }

  function searchHelp() {
    const h = el(`<details class="qhelp"><summary aria-label="Search help">?</summary><div class="pop">
      <p class="qh-t">Search</p>
      <table>
        <tr><td><code>blaKPC</code></td><td>rows containing the text, anywhere</td></tr>
        <tr><td><code>blaKPC blaTEM</code></td><td>both (same as <code>blaKPC AND blaTEM</code>)</td></tr>
        <tr><td><code>blaKPC OR blaNDM</code></td><td>either</td></tr>
        <tr><td><code>NOT blaTEM</code> or <code>-blaTEM</code></td><td>rows without it</td></tr>
        <tr><td><code>(blaKPC OR blaNDM) AND sample:_HL</code></td><td>brackets group terms</td></tr>
        <tr><td><code>"Klebsiella pneumoniae"</code></td><td>an exact phrase</td></tr>
        <tr><td><code>mlst=258</code></td><td>a column equals a value</td></tr>
        <tr><td><code>species:coli</code> &nbsp;<code>sample:_S</code></td><td>a column contains text (plain words search every column)</td></tr>
        <tr><td><code>"median cov">30</code> &nbsp;<code>n50&lt;=50</code></td><td>compare numbers (&gt; &gt;= &lt; &lt;= = !=)</td></tr>
      </table>
    </div></details>`);
    document.addEventListener("click", (e) => { if (h.open && !h.contains(e.target)) h.open = false; });
    return h;
  }

  function renderTable(host, sec) {
    if (!sec.rows.length) { host.append(el(`<p class="empty">${esc(sec.empty || "Nothing to show.")}</p>`)); return; }
    const tools = el(`<div class="tools"></div>`);
    const search = el(`<input class="search" type="search" placeholder="Search, e.g. blaKPC OR blaNDM" aria-label="Search ${esc(sec.title)}" spellcheck="false">`);
    const qmsg = el(`<span class="qmsg" aria-live="polite"></span>`);
    const dl = el(`<button type="button" class="act">Download TSV</button>`);
    const count = el(`<span class="count"></span>`);
    const visible = new Set(sec.columns.filter((c) => !c.hidden).map((c) => c.key));
    const pick = el(`<details class="colpick"><summary>Columns <span class="n"></span></summary><div class="pop" role="group" aria-label="Columns">
      <div class="pop-acts"><button type="button" class="act" data-a="all">Show all</button><button type="button" class="act" data-a="default">Default</button></div>
      <div class="pop-list"></div></div></details>`);
    const list = pick.querySelector(".pop-list");
    sec.columns.forEach((c, i) => {
      const locked = i === 0;
      const it = el(`<label><input type="checkbox" ${visible.has(c.key) ? "checked" : ""} ${locked ? "disabled" : ""}> ${esc(c.title)}</label>`);
      it.querySelector("input").addEventListener("change", (e) => { e.target.checked ? visible.add(c.key) : visible.delete(c.key); draw(); });
      list.append(it);
    });
    const setAll = (keys) => {
      visible.clear(); keys.forEach((k) => visible.add(k));
      list.querySelectorAll("input").forEach((x, i) => (x.checked = visible.has(sec.columns[i].key)));
      draw();
    };
    pick.querySelector('[data-a="all"]').addEventListener("click", () => setAll(sec.columns.map((c) => c.key)));
    pick.querySelector('[data-a="default"]').addEventListener("click", () => setAll(sec.columns.filter((c) => !c.hidden).map((c) => c.key)));
    document.addEventListener("click", (e) => { if (pick.open && !pick.contains(e.target)) pick.open = false; });
    tools.append(el(`<span class="qbox"></span>`), ...(sec.columns.length > 2 ? [pick] : []), dl, count, qmsg);
    tools.firstChild.append(search, searchHelp());
    host.append(tools);
    const holder = el(`<div class="table-host"></div>`);
    host.append(holder);

    const index = new Map(sec.columns.map((c, i) => [c.key, i]));
    sec.columns.forEach((c, i) => {
      const w = c.width || (c.kind === "num" ? null : DEFAULT_W[c.kind] || DEFAULT_W.text);
      if (w) holder.style.setProperty(`--w${i}`, `${w}px`);
    });
    sec._rowText = sec.rows.map((r) => sec.columns.map((c) => asText(c, r[c.key])).join(" ").toLowerCase());
    let shown = sec.rows;
    const draw = () => {
      const q = search.value.trim();
      qmsg.textContent = ""; qmsg.classList.remove("err"); search.classList.remove("bad");
      shown = sec.rows;
      if (q) {
        try {
          const cq = compileQuery(q, sec);
          shown = sec.rows.filter((r, i) => cq.test(r, i));
          if (cq.notes.length) qmsg.textContent = cq.notes.join(", ");
        } catch (e) {
          qmsg.textContent = `Cannot read the search: ${e.message}`; qmsg.classList.add("err"); search.classList.add("bad");
        }
      }
      const cols = sec.columns.filter((c) => visible.has(c.key));
      pick.querySelector(".n").textContent = `(${cols.length} of ${sec.columns.length})`;
      count.textContent = q ? `${shown.length} of ${sec.rows.length} rows` : `${sec.rows.length} rows`;
      const header = {}, format = {}, align = {};
      cols.forEach((c) => {
        const ci = index.get(c.key);
        header[c.key] = el(`<span class="h c${ci}" data-ci="${ci}" title="${esc(c.desc || c.title)}">${esc(c.title)}</span>`);
        format[c.key] = cellFormat(c, ci);
        if (c.kind === "num") align[c.key] = "right";
      });
      const table = Inputs.table(shown, {
        columns: cols.map((c) => c.key), header, format, align,
        rows: Math.min(20, shown.length) + 0.5, maxHeight: 580, select: false, layout: "auto",
      });
      holder.replaceChildren(table);
      addResizers(holder, table);
    };
    search.addEventListener("input", draw);
    dl.addEventListener("click", () => {
      const cols = sec.columns;
      const lines = [cols.map((c) => c.title).join("\t")].concat(shown.map((r) => cols.map((c) => asText(c, r[c.key]).replace(/\t/g, " ")).join("\t")));
      download(fileName(`${sec.id}.tsv`), lines.join("\n") + "\n", "text/tab-separated-values");
    });
    draw();
  }

  function addResizers(holder, table) {
    table.querySelectorAll("thead th").forEach((th) => {
      const h = th.querySelector(".h");
      if (!h) return;
      const ci = h.dataset.ci;
      const grip = el(`<span class="grip" title="Drag to resize, double-click to fit"></span>`);
      th.append(grip);
      const stop = (e) => { e.stopPropagation(); e.preventDefault(); };
      grip.addEventListener("click", stop);
      grip.addEventListener("dblclick", (e) => {
        stop(e);
        holder.style.setProperty(`--w${ci}`, "none");
        holder.style.setProperty(`--m${ci}`, "0px");
      });
      grip.addEventListener("mousedown", (e) => {
        stop(e);
        const start = e.clientX, w0 = th.getBoundingClientRect().width - 16;
        document.body.classList.add("resizing");
        const move = (ev) => {
          const w = Math.max(36, Math.round(w0 + ev.clientX - start));
          holder.style.setProperty(`--w${ci}`, `${w}px`);
          holder.style.setProperty(`--m${ci}`, `${w}px`);
        };
        const up = () => { document.removeEventListener("mousemove", move); document.removeEventListener("mouseup", up); document.body.classList.remove("resizing"); };
        document.addEventListener("mousemove", move);
        document.addEventListener("mouseup", up);
      });
    });
    if (!holder.querySelector(":scope > style.cw")) {
      const n = Math.max(...[...table.querySelectorAll(".h")].map((h) => +h.dataset.ci)) + 60;
      let css = "";
      for (let i = 0; i < n; i++) css += `.c${i}{max-width:var(--w${i},none);min-width:var(--m${i},0)}`;
      holder.prepend(el(`<style class="cw">${css}</style>`));
    }
  }

  /* ── Heatmaps ── */
  const { GREEN, YELLOW, YELLOW_SNP, RED, dualScale, measure, offDiag, heatmap, svgText, toggleFullscreen, viewHead,
          labelChips, legendRamp } = window.EpiqMatrix;
  const snpView = (host, snp, id) => window.EpiqMatrix.snpView(host, snp, id, { fileName });

  function mashView(host, d) {
    const th = d.mash_threshold || 0.005;
    const fmt = (v) => (v ? v.toFixed(4).replace(/^0/, "") : "0");
    const col = (v, max) => dualScale(v, max, th);
    const labels = d.mash.plasmids.map((p) => p.name);
    const genes = d.mash.plasmids.map((p) => (p.genes ? `(${p.genes.replace(/;/g, ", ")})` : ""));
    const draw = (withGenes) => heatmap({ labels, subs: withGenes ? genes : null, matrix: d.mash.matrix, fmt, unit: "Mash distance", color: col });
    let hm = draw(false);   // AMR genes start off so the matrix is in view
    viewHead(host, [["Download TSV", () => download(fileName(`${d.asm_type}_amr_mash_matrix.tsv`), d.mash.tsv, "text/tab-separated-values")],
      ["Download SVG", () => download(fileName(`${d.asm_type}_amr_mash_matrix.svg`), svgText(hm.svg), "image/svg+xml")]],
      `${d.mash.plasmids.length} AMR-carrying plasmids`);
    const head = host.lastElementChild;
    const v = el(`<div class="view heat"></div>`); v.append(hm.svg);
    if (genes.some(Boolean)) {
      const bar = el(`<div class="labels" role="group" aria-label="Row labels"><span>Labels</span><label class="chip off"><input type="checkbox"> AMR genes</label></div>`);
      const chipEl = bar.querySelector(".chip");
      chipEl.querySelector("input").addEventListener("change", (e) => {
        chipEl.classList.toggle("off", !e.target.checked);
        hm = draw(e.target.checked);
        v.replaceChildren(hm.svg);
      });
      head.prepend(bar);
    }
    host.append(v);
    host.append(legendRamp(`${col(0, hm.max)[0]},${col(th, hm.max)[0]} 50%,${col(hm.max, hm.max)[0]}`, "0", `max ${fmt(hm.max)}`, `yellow at the clustering threshold (${th})`));
  }

  /* Trees */
  const BADGE_NAMES = { species: "Species", mlst: "MLST", amr: "AMR genes", meta: "Metadata" };
  function treeView(host, svg, name, note) {
    const view = el(`<div class="view tree"><div class="scale">${svg}</div></div>`);
    const inner = view.firstChild;
    const node = inner.querySelector("svg");
    // opens zoomed out so the whole tree fits the box; Reset returns to that view
    const vb = node.viewBox.baseVal, W = vb && vb.width ? vb.width : node.getBBox().width, H = vb && vb.height ? vb.height : node.getBBox().height;
    let k = 1, userZoomed = false;
    const fitK = () => {
      const mh = parseFloat(getComputedStyle(view).maxHeight);
      return Math.min(1, (view.clientWidth - 8) / W, ((mh || view.clientHeight) - 8) / H);
    };
    const setK = (v) => { k = v; node.style.width = `${W * k}px`; node.style.height = `${H * k}px`; };
    const zoom = (f) => { userZoomed = !!f; setK(f ? Math.min(4, Math.max(Math.min(0.3, fitK()), k * f)) : fitK()); };
    const current = () => {
      const c = node.cloneNode(true);
      c.style.removeProperty("width"); c.style.removeProperty("height");
      return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(c);
    };
    viewHead(host, [["Zoom in", () => zoom(1.25)], ["Zoom out", () => zoom(0.8)], ["Reset", () => zoom(0)],
      ["Download SVG", () => download(fileName(`${name}.svg`), current(), "image/svg+xml")]], note);
    const head = host.lastElementChild;
    const cats = [...new Set([...node.querySelectorAll(".eq-badge")].map((b) => b.dataset.cat))];
    if (cats.length) {
      const bar = el(`<div class="labels" role="group" aria-label="Tip labels"><span>Labels</span></div>`);
      const hidden = new Set();
      const layout = () => node.querySelectorAll(".eq-badges").forEach((g) => {
        let x = 0;
        g.querySelectorAll(":scope > .eq-badge").forEach((b) => {
          const off = hidden.has(b.dataset.cat);
          b.style.display = off ? "none" : "";
          if (!off) { b.setAttribute("transform", `translate(${x.toFixed(1)},0)`); x += +b.dataset.w + 4; }
        });
      });
      cats.forEach((c) => {
        const name = BADGE_NAMES[c] || (c.startsWith("meta:") ? c.slice(5).replace(/_/g, " ") : c);
        const t = el(`<label class="chip"><input type="checkbox" checked> ${esc(name)}</label>`);
        t.querySelector("input").addEventListener("change", (e) => { e.target.checked ? hidden.delete(c) : hidden.add(c); t.classList.toggle("off", !e.target.checked); layout(); });
        bar.append(t);
      });
      head.prepend(bar);
    }
    host.append(view);
    new ResizeObserver(() => { if (!userZoomed && view.clientWidth) setK(fitK()); }).observe(view);
    let drag = null;
    view.addEventListener("mousedown", (e) => { drag = { x: e.pageX, y: e.pageY, l: view.scrollLeft, t: view.scrollTop }; view.classList.add("dragging"); });
    window.addEventListener("mouseup", () => { drag = null; view.classList.remove("dragging"); });
    view.addEventListener("mousemove", (e) => { if (!drag) return; e.preventDefault(); view.scrollLeft = drag.l - (e.pageX - drag.x); view.scrollTop = drag.t - (e.pageY - drag.y); });
  }

  /* Transmission network (the outbreak report's widget) */
  function networkView(host, html) {
    viewHead(host, [], "");
    const box = el(`<div class="net"></div>`);
    host.append(box);
    box.innerHTML = html;
    box.querySelectorAll("script").forEach((old) => {
      if (old.src) { old.remove(); return; }          // d3 is already on the page
      const s = document.createElement("script");
      s.textContent = old.textContent;
      old.replaceWith(s);
    });
  }

  /* ── Clonal outbreak detection ── */
  function analysisTabs(host, a, id, prefix) {
    const items = [];
    if (a.snp) items.push({ label: `${prefix}SNP Distance Matrix`, build: (p) => snpView(p, a.snp, id) });
    if (a.network_html) items.push({ label: `${prefix}Likely Transmission Network`, build: (p) => networkView(p, a.network_html) });
    if (a.tree_svg) items.push({ label: `${prefix}Maximum Likelihood Tree`, build: (p) => treeView(p, a.tree_svg, `${id}_tree`, "") });
    else items.push({ label: `${prefix}Maximum Likelihood Tree`, hint: "", build: (p) => p.append(el(`<p class="empty">No tree: a tree needs 3 or more isolates.</p>`)) });
    if (!a.snp) items.unshift({ label: `${prefix}SNP Distance Matrix`, build: (p) => p.append(el(`<p class="empty">SNP distance matrix not available for this cluster (the alignment may have failed).</p>`)) });
    tabs(host, items);
  }

  function renderOutbreak(clusters) {
    const s = addSection("outbreak", "Clonal Outbreak Detection", null,
      "Clusters of closely related isolates of the same species. For each cluster: the SNP distance matrix, the likely transmission network and the maximum likelihood tree.");
    if (!clusters.length) { s.append(el(`<p class="empty">No outbreak clusters were found.</p>`)); return; }
    clusters = [...clusters].sort((a, b) => b.samples.length - a.samples.length || a.species.localeCompare(b.species) || String(a.number).localeCompare(String(b.number), undefined, { numeric: true }));
    const items = clusters.map((c) => {
      const m = (c.snp && c.snp.matrix) || [];
      const pairs = m.flatMap((r, i) => r.filter((_, j) => j > i));
      const lo = pairs.length ? Math.min(...pairs) : null, hi = pairs.length ? Math.max(...pairs) : null;
      const range = pairs.length ? (lo === hi ? `${lo} SNPs` : `${lo}–${hi} SNPs`) : "";
      const sts = c.mlst && c.mlst.length ? ` (${c.mlst.join(", ")})` : "";
      return { c, range, titleHtml: `<i>${esc(c.species)}</i> cluster ${esc(c.number)}`,
        meta: [`${c.samples.length} isolates${sts}`, range].filter(Boolean).join(", ") };
    });
    masterDetail(s, items, (it, pane) => {
      const c = it.c;
      pane.append(el(`<div class="detail-head"><h3><i>${esc(c.species)}</i> cluster ${esc(c.number)}</h3><p class="desc">${esc(it.meta)}</p></div>`));
      const hasCga = c.cga && (c.cga.snp || c.cga.tree_svg || c.cga.network_html);
      if (!hasCga) { analysisTabs(pane, c, c.id, ""); return; }
      const seg = el(`<div class="seg" role="group" aria-label="Genome"><button type="button" class="on">Whole genome</button><button type="button">Core genome</button></div>`);
      pane.append(seg);
      const whole = el(`<div></div>`), core = el(`<div hidden></div>`);
      pane.append(whole, core);
      analysisTabs(whole, c, c.id, "");
      let coreBuilt = false;
      seg.querySelectorAll("button").forEach((b, i) => b.addEventListener("click", () => {
        seg.querySelectorAll("button").forEach((x, j) => x.classList.toggle("on", i === j));
        whole.hidden = i !== 0; core.hidden = i !== 1;
        if (i === 1 && !coreBuilt) { coreBuilt = true; analysisTabs(core, c.cga, `${c.id}_cga`, ""); }
      }));
    }, { label: "Outbreak clusters" });
  }

  /* ── Plasmid HGT Detection ── */
  function mapDoc(html) {
    const lib = (id) => ($(id) ? $(id).textContent : "");
    // use the bundled libraries instead of the CDN
    return html
      .replace(/<link[^>]*cgview[^>]*\.css[^>]*>/i, () => `<style>${lib("lib-cgview-css")}</style>`)
      .replace(/<script[^>]*src="[^"]*\/d3[@/][^"]*"[^>]*><\/script>/i, () => `<script>${lib("lib-d3")}<\/script>`)
      .replace(/<script[^>]*src="[^"]*cgview[^"]*\.js"[^>]*><\/script>/i, () => `<script>${lib("lib-cgview")}<\/script>`)
      // label switches live in the report: hide the map's own and follow the report's
      .replace(/<\/body>/i, () => `<style>#anno-toggle,#amr-toggle{display:none}</style><script>
window.addEventListener("message", function (e) {
  var s = e.data && e.data.eqLabels; if (!s) return;
  if (typeof annoLabelsOn !== "undefined" && annoLabelsOn !== s.anno) toggleAnno();
  if (typeof amrLabelsOn !== "undefined" && amrLabelsOn !== s.amr) toggleAMR();
});<\/script></body>`);
  }
  function mapFrame(host, m) {
    const f = document.createElement("iframe");
    f.className = "map-frame";
    f.setAttribute("sandbox", "allow-scripts allow-downloads");
    f.setAttribute("title", m.title || "Plasmid comparison map");
    f.srcdoc = mapDoc(m.html);
    const state = { anno: true, amr: true };
    const send = () => f.contentWindow && f.contentWindow.postMessage({ eqLabels: state }, "*");
    const head = viewHead(host, [], "");
    head.prepend(labelChips([["anno", "Annotations"], ["amr", "AMR genes"]], (k, on) => { state[k] = on; send(); }));
    f.addEventListener("load", () => setTimeout(send, 400));
    host.append(f);
  }

  function mapsView(host, d) {
    const withMaps = (d.clusters || []).filter((c) => c.maps && c.maps.length);
    if (!withMaps.length) {
      host.append(el(`<p class="empty">${(d.clusters || []).length ? "No comparison maps were drawn for these clusters." : "No plasmid was shared between isolates."}</p>`));
      return;
    }
    const items = withMaps.map((c) => ({ c, titleHtml: esc(c.id), meta: [c.mob_ids.join(", "), `${c.samples.length} isolates`].filter(Boolean).join(", ") }));
    masterDetail(host, items, (it, pane) => {
      const c = it.c;
      pane.append(el(`<div class="detail-head"><h3>${esc(c.id)}</h3><p class="desc">${esc([c.mob_ids.join(", "), c.species.join(", ")].filter(Boolean).join(", "))}</p>${c.genes.length ? `<p class="genes">${esc(c.genes.join(", "))}</p>` : ""}<p class="members">${esc(c.samples.join("; "))}</p></div>`));
      if (c.maps.length === 1) { mapFrame(pane, c.maps[0]); return; }
      tabs(pane, c.maps.map((m, i) => ({ label: `Map ${m.group || i + 1}`, hint: m.detail, build: (p) => mapFrame(p, m) })), { cls: "small" });
    }, { label: "HGT clusters" });
  }

  function renderHgt(sets) {
    const s = addSection("hgt", "Plasmid HGT Detection", null,
      "AMR-carrying plasmids across isolates: the Mash distance matrix and AMR plasmid tree, and comparison maps for groups of near-identical plasmids found in more than one isolate, a sign of horizontal gene transfer.");
    if (!sets.length) { s.append(el(`<p class="empty">No plasmid HGT results.</p>`)); return; }
    const one = (host, d) => tabs(host, [
      { label: "AMR Plasmid Mash Distance Matrix", build: (p) => (d.mash && d.mash.plasmids.length >= 2 ? mashView(p, d)
        : p.append(el(`<p class="empty">Fewer than two AMR-carrying plasmids; no distance matrix.</p>`))) },
      { label: "AMR Plasmid Tree", build: (p) => (d.amr_tree_svg ? treeView(p, d.amr_tree_svg, `${d.asm_type}_amr_plasmids_tree`, "")
        : p.append(el(`<p class="empty">No AMR plasmid tree.</p>`))) },
      { label: "AMR Plasmid Comparison Maps", build: (p) => mapsView(p, d) },
    ]);
    if (sets.length === 1) { one(s, sets[0]); return; }
    const seg = el(`<div class="seg" role="group" aria-label="Assembly type"></div>`);
    s.append(seg);
    const panes = sets.map(() => el(`<div hidden></div>`));
    const built = [];
    sets.forEach((d, i) => {
      const b = el(`<button type="button">${esc(d.asm_label || d.asm_type)}</button>`);
      b.addEventListener("click", () => {
        seg.querySelectorAll("button").forEach((x, j) => x.classList.toggle("on", i === j));
        panes.forEach((p, j) => (p.hidden = i !== j));
        if (!built[i]) { built[i] = true; one(panes[i], d); }
      });
      seg.append(b);
    });
    s.append(...panes);
    seg.firstChild.click();
  }

  /* ── Phenotypic AMR profile: drug calls and the genes behind them, linked ── */
  const AMR_COL = { plasmid: "#D85A30", chromosome: "#7F77DD", none: "#9aa0a6", empty: "#f1f1f1" };
  function amrMatrix(a, kind, hl, onCell) {
    const fam = getComputedStyle(document.body).fontFamily;
    const font = `11px ${fam}`, small = `10px ${fam}`;
    const NS = "http://www.w3.org/2000/svg";
    const mk = (t, at, p) => { const e = document.createElementNS(NS, t); for (const k in at) e.setAttribute(k, at[k]); if (p) p.append(e); return e; };
    const txt = (p, x, y, s, at) => { const t = mk("text", Object.assign({ x, y }, at || {}), p); t.textContent = s; return t; };
    const items = kind === "drug" ? a.drugs : a.genes;
    const groupOf = (it) => (kind === "drug" ? it.cls || "other" : it.sub || it.cls || "other");
    const groups = [];
    items.forEach((it, i) => { const g = groupOf(it); if (!groups.length || groups[groups.length - 1].name !== g) groups.push({ name: g, idx: [] }); groups[groups.length - 1].idx.push(i); });
    const cells = new Map();
    (kind === "drug" ? a.calls : a.hits).forEach(([si, j, v]) => cells.set(`${si}:${j}`, v));
    const CW = 20, RH = 20, GAP = 6, SUBH = 20;
    const labW = Math.max(...a.samples.map((s) => measure(s.s, font))) + 10;
    const stW = Math.max(0, ...a.samples.map((s) => measure(s.st ? `ST${s.st}` : "", small))) + 14;
    const colTextW = Math.max(...items.map((it) => measure(it.n, font)));
    const cut = (s) => (s.length > 30 ? s.slice(0, 29) + "…" : s);
    const grpW = Math.max(...groups.map((g) => measure(cut(g.name), small)));
    const ANG = 35 * Math.PI / 180;
    const top = colTextW + 14 + Math.ceil(grpW * Math.sin(ANG)) + 16;
    const x0 = labW + stW;
    let x = x0;
    const colX = [];
    groups.forEach((g) => { g.x0 = x; g.idx.forEach((i) => { colX[i] = x; x += CW; }); g.x1 = x; x += GAP; });
    let rowsH = 0, last = "";
    a.samples.forEach((s) => { if (s.sp !== last) { rowsH += SUBH; last = s.sp; } rowsH += RH; });
    const W = Math.ceil(x + grpW * Math.cos(ANG) + 10), H = top + rowsH + 6;
    const svg = mk("svg", { xmlns: NS, width: W, height: H, viewBox: `0 0 ${W} ${H}`, class: "eq-amr", "font-family": fam });
    mk("rect", { width: W, height: H, fill: "#fff" }, svg);
    const yb = top - colTextW - 14;
    groups.forEach((g) => {
      mk("line", { x1: g.x0 + 1, x2: g.x1 - 1, y1: yb, y2: yb, stroke: "#9aa0a6", "stroke-width": 1 }, svg);
      const t = txt(svg, g.x0 + 2, yb - 5, cut(g.name), { "font-size": 10, fill: "#6b7280", transform: `rotate(-35 ${g.x0 + 2} ${yb - 5})` });
      mk("title", {}, t).textContent = kind === "drug" ? g.name : `${g.name} (${items[g.idx[0]].cls})`;
    });
    items.forEach((it, i) => {
      const cx = colX[i] + CW / 2 + 4, cy = top - 6;
      txt(svg, cx, cy, it.n, { "font-size": 11, fill: "#1f2328", transform: `rotate(-90 ${cx} ${cy})`, "font-style": kind === "gene" && !it.mut ? "italic" : "normal" });
    });
    let y = top; last = "";
    a.samples.forEach((s, si) => {
      if (s.sp !== last) { txt(svg, 0, y + 14, s.sp, { "font-size": 11, fill: "#6b7280", "font-style": "italic" }); y += SUBH; last = s.sp; }
      txt(svg, 0, y + 14, s.s, { "font-size": 11, fill: "#1f2328" });
      if (s.st) txt(svg, x0 - 8, y + 14, `ST${s.st}`, { "font-size": 10, fill: "#6b7280", "text-anchor": "end" });
      const mark = hl && hl.si === si ? new Set(hl.ids) : null;
      items.forEach((it, j) => {
        const v = cells.get(`${si}:${j}`);
        const cx = colX[j], g = mk("g", { transform: `translate(${cx + 1},${y + 1})`, class: "amr-cell" }, svg);
        const w = CW - 2, h = RH - 2;
        let locs = [], mut = false;
        if (v) {
          if (kind === "drug") { v.forEach((c) => { locs.push(c.loc || (c.mut ? "chromosome" : "none")); mut = mut || !!c.mut; }); }
          else { locs.push(v.loc || "none"); mut = it.mut; }
          locs = [...new Set(locs)].sort((p, q) => ["plasmid", "chromosome", "none"].indexOf(p) - ["plasmid", "chromosome", "none"].indexOf(q));
        }
        const dim = hl && v && !(mark && mark.has(j));
        const op = dim ? 0.25 : 1;
        if (!v) mk("rect", { width: w, height: h, rx: 3, fill: AMR_COL.empty }, g);
        else if (locs.length === 1) mk("rect", { width: w, height: h, rx: 3, fill: AMR_COL[locs[0]], opacity: op }, g);
        else {
          mk("path", { d: `M0 0H${w}L0 ${h}Z`, fill: AMR_COL[locs[0]], opacity: op }, g);
          mk("path", { d: `M${w} 0V${h}H0Z`, fill: AMR_COL[locs[1]], opacity: op }, g);
        }
        if (v && mut) mk("circle", { cx: w / 2, cy: h / 2, r: 3.2, fill: "#fff", opacity: op }, g);
        if (mark && mark.has(j)) mk("rect", { x: -1, y: -1, width: w + 2, height: h + 2, rx: 4, fill: "none", stroke: "#1f2328", "stroke-width": 2 }, g);
        if (v) { g.style.cursor = "pointer"; g.addEventListener("click", () => onCell("click", si, j, v)); }
        g.addEventListener("mouseenter", (e) => onCell("over", si, j, v, e.currentTarget));
        g.addEventListener("mouseleave", () => onCell("out"));
      });
      y += RH;
    });
    return svg;
  }

  function renderAmr(a) {
    const s = addSection("amr", "Phenotypic AMR Profile", "AMR Profile",
      "Predicted antimicrobial resistance from acquired genes and chromosomal point mutations. Predicted resistance does not necessarily correspond to actual phenotypic resistance, laboratory confirmation through AST might be needed.");
    if (!a.drugs.length && !a.genes.length) { s.append(el(`<p class="empty">No resistance determinants detected.</p>`)); return; }
    const hl = { drug: null, gene: null };
    const redraw = {};
    const locText = (o) => (o.loc === "plasmid" ? `plasmid${o.cl ? " " + o.cl : ""}` : o.loc || "");
    const tipFor = (kind, si, j, v) => {
      const smp = a.samples[si];
      if (kind === "drug") {
        const d = a.drugs[j];
        let h = `<b>${esc(smp.s)} · ${esc(d.n)}</b><div class="mut">${esc(d.cls || "")}</div>`;
        if (!v) return h + `<div class="mut">Not predicted resistant</div>`;
        h += `<div>Predicted resistant</div>`;
        v.forEach((c) => { h += `<div><code>${esc(c.n)}</code> <span class="mut">${c.mut ? "point mutation" : "acquired gene"}${locText(c) ? ", " + esc(locText(c)) : ""}</span></div>`; });
        return h;
      }
      const g = a.genes[j];
      let h = `<b>${esc(smp.s)} · <code>${esc(g.n)}</code></b><div class="mut">${esc(g.cls)}${g.sub && g.sub !== g.cls ? " / " + esc(g.sub) : ""}</div>`;
      if (!v) return h + `<div class="mut">Not detected</div>`;
      h += `<div>${g.mut ? "Point mutation" : "Gene"}${locText(v) ? " on " + esc(locText(v)) : ""}</div>`;
      const q = [v.id != null && `${fmtNum(v.id, 2)}% identity`, v.cov != null && `${fmtNum(v.cov, 1)}% coverage`, v.method].filter(Boolean);
      if (q.length) h += `<div class="mut">${esc(q.join(", "))}</div>`;
      h += v.d ? `<div class="mut">Linked to ${esc(v.d.map((k) => a.drugs[k].n).join(", "))}</div>` : `<div class="mut">No matching drug prediction</div>`;
      return h;
    };
    let ctl = null;
    const pane = (kind) => (p) => {
      const n = kind === "drug" ? a.drugs.length : a.genes.length;
      viewHead(p, [["Download SVG", () => download(fileName(`amr_${kind === "drug" ? "predicted_resistance" : "resistance_genes"}.svg`), svgText(p.querySelector("svg.eq-amr")), "image/svg+xml")]],
        kind === "drug" ? `${n} antimicrobials predicted resistant in at least one isolate` : `${n} genes and mutations`);
      p.style.position = "relative";
      const view = el(`<div class="view heat"></div>`);
      const tip = el(`<div class="amr-tip" hidden></div>`);
      const legend = el(`<div class="amr-legend"></div>`);
      p.append(view, legend, tip);
      const onCell = (ev, si, j, v, node) => {
        if (ev === "out") { tip.hidden = true; return; }
        if (ev === "over") {
          tip.innerHTML = tipFor(kind, si, j, v);
          tip.hidden = false;
          const r = node.getBoundingClientRect(), b = p.getBoundingClientRect();
          let left = r.right - b.left + 8;
          if (left + 300 > b.width) left = r.left - b.left - 308;
          tip.style.left = `${Math.max(0, left)}px`;
          tip.style.top = `${r.top - b.top}px`;
          return;
        }
        tip.hidden = true;
        const ids = kind === "drug" ? [...new Set(v.map((c) => c.g).filter((g) => g != null))] : v.d || [];
        if (!ids.length) return;
        const other = kind === "drug" ? "gene" : "drug";
        hl[other] = { si, ids };
        hl[kind] = null;
        redraw[kind] && redraw[kind]();
        ctl.show(other === "drug" ? 0 : 1);
        redraw[other] && redraw[other]();
      };
      redraw[kind] = () => {
        view.replaceChildren(amrMatrix(a, kind, hl[kind], onCell));
        legend.innerHTML = `<span><i style="background:${AMR_COL.plasmid}"></i>Plasmid</span><span><i style="background:${AMR_COL.chromosome}"></i>Chromosome</span>` +
          `<span><i class="dot" style="background:${AMR_COL.chromosome}"></i>Point mutation</span><span><i style="background:${AMR_COL.none}"></i>Location unknown</span>` +
          `<span class="hint">${kind === "drug" ? "Click a cell to see the genes behind it." : "Click a cell to see the antimicrobials it is linked to."}</span>` +
          (hl[kind] ? `<button type="button" class="act clear">Clear highlight</button>` : "");
        const c = legend.querySelector(".clear");
        if (c) c.addEventListener("click", () => { hl[kind] = null; redraw[kind](); });
      };
      redraw[kind]();
    };
    ctl = tabs(s, [
      { label: "Predicted Resistance", build: a.drugs.length ? pane("drug") : (p) => p.append(el(`<p class="empty">No resistance predicted.</p>`)) },
      { label: "Resistance Genes", build: a.genes.length ? pane("gene") : (p) => p.append(el(`<p class="empty">No resistance genes or mutations detected.</p>`)) },
    ]);
  }

  /* ── Page ── */
  const byId = new Map(D.sections.map((s) => [s.id, s]));

  if (D.ai && D.ai.html) {
    const s = el(`<section class="sec ai" id="ai"></section>`);
    main.append(s);
    nav.push({ id: "ai", title: "AI Interpretation" });
    s.innerHTML = `<div class="ai-head"><h2>AI Interpretation of Results</h2><span class="model">${esc(D.ai.model)}</span></div>
      <div class="disclaimer">For research and surveillance use only, not for clinical diagnosis. This interpretation is AI-generated and may be incomplete or inaccurate.</div>
      <div class="body">${D.ai.html}</div>`;
  }

  guard("isolate-summary", () => {
    const sec = byId.get("isolate-summary");
    renderTable(addSection(sec.id, sec.title, "Isolate Summary", sec.desc), sec);
  });
  guard("plasmids", () => {
    const sec = byId.get("plasmids");
    renderTable(addSection(sec.id, sec.title, "Plasmids", sec.desc), sec);
  });
  if (D.amr) guard("amr", () => renderAmr(D.amr));
  guard("typing", () => {
    const typing = D.sections.filter((s) => s.typing);
    const s = addSection("typing", "Typing", null, "");
    typing.forEach((sec) => {
      s.append(el(`<h3 id="${sec.id}">${esc(sec.title)}</h3>`));
      if (sec.desc) s.append(el(`<p class="desc">${esc(sec.desc)}</p>`));
      renderTable(s, sec);
    });
  });
  if (D.outbreak) guard("outbreak", () => renderOutbreak(D.outbreak));
  if (D.hgt) guard("hgt", () => renderHgt(D.hgt));

  main.append(el(`<p class="foot">Generated ${esc(run.generated)} by EPIquence${run.pipeline_version ? " " + esc(run.pipeline_version) : ""}.</p>`));

  /* ── Section links ── */
  $("jump").innerHTML = nav.map((t) => `<a href="#${t.id}" data-sec="${t.id}">${esc(t.title)}</a>`).join("");
  const links = [...document.querySelectorAll(".jump a")];
  const spy = new IntersectionObserver((entries) => entries.forEach((en) => {
    if (en.isIntersecting) links.forEach((a) => a.classList.toggle("active", a.dataset.sec === en.target.id));
  }), { rootMargin: "-50px 0px -70% 0px" });
  main.querySelectorAll("section.sec").forEach((s) => spy.observe(s));
})();
