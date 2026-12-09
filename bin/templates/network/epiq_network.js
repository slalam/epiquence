// EPIquence transmission network for the run report and the surveillance trees: a minimum spanning
// tree in which isolates within the collapse threshold merge into one node. Called from epiquence_lib/network.py.
(function () {
  if (window.EpiqNetwork) return;

  var PALETTE = ['#4e79a7', '#f28e2b', '#e15759', '#76b7b2', '#59a14f',
                 '#edc948', '#b07aa1', '#ff9da7', '#9c755f', '#bab0ac'];
  var GREY = '#8e8e8e';
  var FONT = 'Inter, Arial, sans-serif';

  var BTN = 'display:inline-flex;align-items:center;justify-content:center;width:26px;height:26px;border-radius:4px;' +
            'background:#f0f0f0;color:#555;border:1px solid #ddd;cursor:pointer;padding:0;';
  var PILL = 'display:flex;align-items:center;gap:6px;background:#fff;border:1px solid #ccc;border-radius:6px;padding:3px 10px;';

  function toolbar(id, o) {
    return '' +
      '<div style="position:absolute;top:8px;left:8px;z-index:10;display:flex;align-items:center;gap:10px;flex-wrap:wrap;">' +
        '<select id="' + id + '_colorby" style="font-size:11px;font-family:Inter,sans-serif;padding:4px 10px;border-radius:6px;' +
          'border:1px solid #ccc;background:#fff;color:#555;cursor:pointer;outline:none;"></select>' +
        '<div style="' + PILL + '">' +
          '<span style="font-size:10px;font-family:Inter,sans-serif;color:#888;white-space:nowrap;">Collapse Threshold</span>' +
          '<input id="' + id + '_threshold" type="range" min="0" max="' + o.thresholdMax + '" value="' + o.threshold + '" ' +
            'style="width:90px;height:4px;cursor:pointer;accent-color:#4e79a7;">' +
          '<span id="' + id + '_tval" style="font-size:11px;font-weight:600;color:#4e79a7;min-width:20px;font-family:Inter,sans-serif;">' + o.threshold + '</span>' +
          '<span style="font-size:10px;color:#888;font-family:Inter,sans-serif;">SNPs</span>' +
        '</div>' +
        '<div style="' + PILL + '">' +
          '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="#888" stroke-width="2.5" stroke-linecap="round" style="flex:none;">' +
            '<circle cx="11" cy="11" r="7"/><path d="M20 20l-4.3-4.3"/></svg>' +
          '<input id="' + id + '_search" type="text" placeholder="Find isolate" autocomplete="off" ' +
            'style="width:130px;font-size:11px;font-family:Inter,sans-serif;border:none;outline:none;color:#333;background:transparent;">' +
          '<span id="' + id + '_searchstat" style="font-size:10px;font-family:Inter,sans-serif;color:#888;white-space:nowrap;"></span>' +
        '</div>' +
        '<button id="' + id + '_openall" title="Open or close every merged node" style="' + PILL +
          'font-size:11px;font-family:Inter,sans-serif;color:#4e79a7;font-weight:600;cursor:pointer;">Expand all</button>' +
      '</div>' +
      '<div style="position:absolute;top:8px;right:8px;z-index:10;display:flex;gap:4px;">' +
        '<button id="' + id + '_zin" title="Zoom in" style="' + BTN + 'font-size:16px;font-weight:700;line-height:1;">+</button>' +
        '<button id="' + id + '_zout" title="Zoom out" style="' + BTN + 'font-size:16px;font-weight:700;line-height:1;">&minus;</button>' +
        '<button id="' + id + '_zreset" title="Reset view" style="' + BTN + '"><svg width="14" height="14" viewBox="0 0 24 24" fill="none" ' +
          'stroke="currentColor" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"><path d="M3 12a9 9 0 1 1 3 7"/>' +
          '<polyline points="3 22 3 16 9 16"/></svg></button>' +
        '<button id="' + id + '_dl" title="Download as SVG" style="' + BTN + '"><svg width="14" height="14" viewBox="0 0 24 24" fill="none" ' +
          'stroke="currentColor" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"><path d="M21 15v4a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2v-4"/>' +
          '<polyline points="7 10 12 15 17 10"/><line x1="12" y1="15" x2="12" y2="3"/></svg></button>' +
      '</div>';
  }

  window.EpiqNetwork = function (o) {
    var id = o.el;
    var allSamples = o.samples, mstEdges = o.edges || [];
    var N = allSamples.length;
    var cap = o.cap;
    o.threshold = o.threshold == null ? 20 : o.threshold;
    o.thresholdMax = o.thresholdMax == null ? 100 : o.thresholdMax;

    var root = document.getElementById(id);
    root.insertAdjacentHTML('afterbegin', toolbar(id, o));
    var container = d3.select(root);
    var width = root.getBoundingClientRect().width || 700;
    var height = root.getBoundingClientRect().height || 600;

    // ── Distances: a full matrix, or every pair at or below cap (missing = above cap) ──
    var pairMap = null;
    if (!o.distFlat) {
      pairMap = new Map();
      for (var p = 0; p < o.pairs.length; p += 3) pairMap.set(o.pairs[p] * N + o.pairs[p + 1], o.pairs[p + 2]);
    }
    function dist(i, j) {
      if (i === j) return 0;
      if (o.distFlat) return o.distFlat[i * N + j];
      var v = pairMap.get(i < j ? i * N + j : j * N + i);
      return v === undefined ? Infinity : v;
    }
    function forEachPair(fn) {
      if (o.distFlat) {
        for (var i = 0; i < N; i++) for (var j = i + 1; j < N; j++) fn(i, j, o.distFlat[i * N + j]);
      } else {
        for (var q = 0; q < o.pairs.length; q += 3) fn(o.pairs[q], o.pairs[q + 1], o.pairs[q + 2]);
      }
    }
    function fmtDist(v) { return isFinite(v) ? String(Math.round(v)) : 'more than ' + cap; }

    // ── Colours ──
    var currentField = 'MLST';
    var selectEl = document.getElementById(id + '_colorby');
    (o.colorFields || ['MLST']).forEach(function (f) {
      var opt = document.createElement('option');
      opt.value = f; opt.text = 'Color by: ' + f;
      selectEl.appendChild(opt);
    });
    function colorValue(m, field) {
      if (field === 'MLST') return m.st || '';
      if (field === 'Chromosomal AMR') return m.amr || '';
      return (m.metaFields || {})[field] || '';
    }
    function buildColorMap(field) {
      var vals = {};
      allSamples.forEach(function (m) { var v = colorValue(m, field); if (v) vals[v] = true; });
      var cmap = {};
      Object.keys(vals).sort().forEach(function (v, i) { cmap[v] = PALETTE[i % PALETTE.length]; });
      cmap[''] = GREY;
      return cmap;
    }
    var colorMap = buildColorMap(currentField);
    function capitalize(s) { return s.charAt(0).toUpperCase() + s.slice(1); }

    // ── Merge isolates within the threshold (single linkage) ──
    function buildGroups(threshold) {
      var parent = [];
      for (var i = 0; i < N; i++) parent.push(i);
      function find(x) { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; }
      forEachPair(function (a, b, d) { if (d <= threshold) { var ra = find(a), rb = find(b); if (ra !== rb) parent[ra] = rb; } });
      var groupMap = {};
      for (var k = 0; k < N; k++) { var r = find(k); (groupMap[r] = groupMap[r] || []).push(k); }
      return Object.values(groupMap);
    }

    // Groups joined by their closest pair, as a spanning tree (a forest if some groups share no pair)
    function buildSuperGraph(groups) {
      var ng = groups.length, sampleToGroup = {};
      groups.forEach(function (g, gi) { g.forEach(function (idx) { sampleToGroup[idx] = gi; }); });
      var groupEdgeMin = {}, groupEdgePair = {};
      function offer(a, b, d) {
        var gi = sampleToGroup[a], gj = sampleToGroup[b];
        if (gi === gj || !isFinite(d)) return;
        var key = Math.min(gi, gj) + '_' + Math.max(gi, gj);
        if (!(key in groupEdgeMin) || d < groupEdgeMin[key]) { groupEdgeMin[key] = d; groupEdgePair[key] = [a, b]; }
      }
      mstEdges.forEach(function (e) { offer(e.source, e.target, e.snps); });
      forEachPair(offer);
      var nodes = buildSuperNodes(groups);
      if (ng <= 1) return { nodes: nodes, edges: [] };
      var inTree = groups.map(function () { return false; }), gEdges = [];
      for (var start = 0; start < ng; start++) {
        if (inTree[start]) continue;
        inTree[start] = true;
        for (;;) {
          var best = null, bestD = Infinity;
          for (var gi = 0; gi < ng; gi++) {
            if (!inTree[gi]) continue;
            for (var gj = 0; gj < ng; gj++) {
              if (inTree[gj]) continue;
              var key = Math.min(gi, gj) + '_' + Math.max(gi, gj), d = groupEdgeMin[key];
              if (d !== undefined && d < bestD) {
                bestD = d;
                var pair = groupEdgePair[key];
                best = { source: gi, target: gj, snps: Math.round(d),
                         bridgeFrom: allSamples[pair[0]].name, bridgeTo: allSamples[pair[1]].name };
              }
            }
          }
          if (!best) break;
          inTree[best.target] = true;
          gEdges.push(best);
        }
      }
      return { nodes: nodes, edges: gEdges };
    }

    function buildSuperNodes(groups) {
      return groups.map(function (group, gi) {
        var members = group.map(function (idx) { return allSamples[idx]; });
        return { id: gi, count: group.length, idx: group, st: members[0].st, amr: members[0].amr,
                 members: members, label: members[0].name,
                 countLabel: group.length > 1 ? '[+' + (group.length - 1) + ' samples]' : '' };
      });
    }

    // ── Layout: radial tree per connected part, parts side by side ──
    function computeLayout(sg) {
      var nodes = sg.nodes, edges = sg.edges;
      if (!nodes.length) return;
      var adj = {};
      nodes.forEach(function (n) { adj[n.id] = []; });
      edges.forEach(function (e) {
        adj[e.source].push({ to: e.target, snps: e.snps });
        adj[e.target].push({ to: e.source, snps: e.snps });
      });
      function edgeLen(snps) { return snps === 0 ? 40 : Math.max(60, 50 + Math.log(snps + 1) * 40); }
      var seen = new Set(), parts = [];
      var bySize = nodes.slice().sort(function (a, b) { return b.count - a.count; });
      bySize.forEach(function (start) {
        if (seen.has(start.id)) return;
        var children = {}, edgeDist = {}, queue = [start.id], order = [start.id];
        seen.add(start.id);
        while (queue.length) {
          var nd = queue.shift();
          children[nd] = [];
          adj[nd].forEach(function (nb) {
            if (seen.has(nb.to)) return;
            seen.add(nb.to); children[nd].push(nb.to); edgeDist[nd + '_' + nb.to] = nb.snps;
            queue.push(nb.to); order.push(nb.to);
          });
        }
        var subSize = {};
        for (var i = order.length - 1; i >= 0; i--) {
          subSize[order[i]] = 1;
          children[order[i]].forEach(function (c) { subSize[order[i]] += subSize[c]; });
        }
        var pos = {};
        (function layoutSub(nd, a0, a1, radius) {
          var mid = (a0 + a1) / 2;
          pos[nd] = [radius * Math.cos(mid), radius * Math.sin(mid)];
          var kids = children[nd], total = 0;
          kids.forEach(function (c) { total += subSize[c]; });
          kids.sort(function (a, b) { return (edgeDist[nd + '_' + a] || 0) - (edgeDist[nd + '_' + b] || 0) || subSize[b] - subSize[a]; });
          var cur = a0;
          kids.forEach(function (c) {
            var span = (a1 - a0) * subSize[c] / total;
            layoutSub(c, cur, cur + span, radius + edgeLen(edgeDist[nd + '_' + c] || 0));
            cur += span;
          });
        })(start.id, 0, 2 * Math.PI, 0);
        var xs = Object.values(pos).map(function (q) { return q[0]; }), ys = Object.values(pos).map(function (q) { return q[1]; });
        parts.push({ pos: pos, x0: Math.min.apply(null, xs), x1: Math.max.apply(null, xs),
                     y0: Math.min.apply(null, ys), y1: Math.max.apply(null, ys) });
      });
      // parts in rows, roughly square overall
      var cols = Math.ceil(Math.sqrt(parts.length)), gap = 120, x = 0, y = 0, rowH = 0, all = {};
      parts.forEach(function (pt, i) {
        if (i && i % cols === 0) { x = 0; y += rowH + gap; rowH = 0; }
        Object.keys(pt.pos).forEach(function (k) { all[k] = [pt.pos[k][0] - pt.x0 + x, pt.pos[k][1] - pt.y0 + y]; });
        x += pt.x1 - pt.x0 + gap;
        rowH = Math.max(rowH, pt.y1 - pt.y0);
      });
      var axs = Object.values(all).map(function (q) { return q[0]; }), ays = Object.values(all).map(function (q) { return q[1]; });
      var cx = (Math.max.apply(null, axs) + Math.min.apply(null, axs)) / 2, cy = (Math.max.apply(null, ays) + Math.min.apply(null, ays)) / 2;
      nodes.forEach(function (n) { n.x = all[n.id][0] - cx + width / 2; n.y = all[n.id][1] - cy + height / 2; });
    }

    // ── Canvas ──
    var svg = container.append('svg').attr('width', width).attr('height', height)
      .attr('viewBox', '0 0 ' + width + ' ' + height).attr('class', 'mst-svg')
      .attr('xmlns', 'http://www.w3.org/2000/svg');
    var g = svg.append('g');
    var zoom = d3.zoom().scaleExtent([0.05, 5]).on('zoom', function (e) { g.attr('transform', e.transform); });
    svg.call(zoom);

    var tooltip = container.append('div')
      .style('position', 'absolute').style('display', 'none')
      .style('background', 'rgba(255,255,255,0.97)').style('border', '1px solid #ccc')
      .style('border-radius', '4px').style('padding', '8px 10px')
      .style('font-size', '11px').style('font-family', 'Inter, sans-serif')
      .style('box-shadow', '0 2px 8px rgba(0,0,0,0.12)')
      .style('pointer-events', 'none').style('z-index', '10')
      .style('max-width', '360px').style('line-height', '1.5');
    function showTip(h) { tooltip.html(h).style('display', 'block'); }
    function moveTip(e) {
      var rect = root.getBoundingClientRect();
      tooltip.style('left', (e.clientX - rect.left + 14) + 'px').style('top', (e.clientY - rect.top - 12) + 'px');
    }
    function hideTip() { tooltip.style('display', 'none'); }
    function sampleTip(m) {
      var h = '<b>' + m.name + '</b>';
      if (m.st) h += "<br><span style='color:#666'>MLST:</span> " + m.st;
      if (m.amr) h += "<br><span style='color:#666'>Chromosomal AMR:</span> " + m.amr;
      var mf = m.metaFields || {};
      Object.keys(mf).forEach(function (k) { if (mf[k]) h += "<br><span style='color:#666'>" + k + ':</span> ' + mf[k]; });
      return h;
    }

    function nodeRadius(d) { return d.count === 1 ? 12 : 9 + Math.sqrt(d.count) * 6; }

    var legendG = svg.append('g').attr('class', 'mst-legend').attr('transform', 'translate(10, 50)').style('cursor', 'move');
    var legendAt = [10, 50];
    legendG.call(d3.drag().on('drag', function (e) {
      legendAt = [legendAt[0] + e.dx, legendAt[1] + e.dy];
      legendG.attr('transform', 'translate(' + legendAt[0] + ',' + legendAt[1] + ')');
    }));
    function updateLegend() {
      legendG.selectAll('*').remove();
      var bgRect = legendG.append('rect').attr('rx', 4).attr('fill', 'rgba(255,255,255,0.85)').attr('stroke', '#ddd').attr('stroke-width', 0.5);
      legendG.append('text').text(capitalize(currentField)).attr('x', 6).attr('y', 14)
        .attr('font-size', '11px').attr('font-weight', '600').attr('fill', '#555').attr('font-family', 'Inter, sans-serif');
      Object.keys(colorMap).filter(function (k) { return k !== ''; }).sort().forEach(function (val, i) {
        legendG.append('circle').attr('cx', 12).attr('cy', i * 18 + 32).attr('r', 5).attr('fill', colorMap[val]);
        legendG.append('text').attr('x', 22).attr('y', i * 18 + 36).text(capitalize(val))
          .attr('font-size', '11px').attr('fill', '#1f2328').attr('font-family', 'Inter, sans-serif');
      });
      var bbox = legendG.node().getBBox();
      bgRect.attr('x', bbox.x - 6).attr('y', bbox.y - 4).attr('width', bbox.width + 12).attr('height', bbox.height + 8);
    }

    function fitView(ms) {
      var b = g.node().getBBox();
      if (!b.width || !b.height) { svg.transition().duration(ms).call(zoom.transform, d3.zoomIdentity); return; }
      var pad = 60, s = Math.min((width - pad * 2) / b.width, (height - pad * 2) / b.height, 1.5);
      svg.transition().duration(ms).call(zoom.transform,
        d3.zoomIdentity.translate((width - b.width * s) / 2 - b.x * s, (height - b.height * s) / 2 - b.y * s).scale(s));
    }

    var currentThreshold = o.threshold;
    var allOpen = false, setAllOpen = function () {}, openAllBtn = document.getElementById(id + '_openall');

    // ── Draw ──
    function renderGraph(threshold) {
      g.selectAll('*').remove();
      var sg = buildSuperGraph(buildGroups(threshold));
      var nodes = sg.nodes, edges = sg.edges;
      computeLayout(sg);

      var sim = d3.forceSimulation(nodes)
        .force('link', d3.forceLink(edges).id(function (d) { return d.id; })
          .distance(function (d) { return d.snps === 0 ? 60 : 110 + Math.log(d.snps + 1) * 40; }).strength(0.4))
        .force('charge', d3.forceManyBody().strength(-400))
        .force('collision', d3.forceCollide(function (d) { return d._collisionR || (40 + Math.sqrt(d.count) * 10); }));
      if (nodes.length > 1) {
        // keep separate parts from drifting apart
        sim.force('x', d3.forceX(width / 2).strength(0.02)).force('y', d3.forceY(height / 2).strength(0.02));
      }

      var link = g.append('g').selectAll('line').data(edges).enter().append('line').attr('stroke', '#999').attr('stroke-width', 2);
      var linkLabel = g.append('g').selectAll('text').data(edges).enter().append('text')
        .text(function (d) { return d.snps; })
        .attr('font-size', '12px').attr('fill', '#c0392b').attr('font-weight', '700')
        .attr('text-anchor', 'middle').attr('dy', -6).attr('font-family', FONT)
        .attr('paint-order', 'stroke').attr('stroke', '#fff').attr('stroke-width', 4).attr('stroke-linejoin', 'round')
        .style('cursor', 'help')
        .on('mouseover', function (e, d) {
          var h = '<b>' + d.snps + ' SNPs</b>';
          if (d.bridgeFrom && d.bridgeTo) h += "<br><span style='color:#666'>Closest pair:</span> " + d.bridgeFrom + ' and ' + d.bridgeTo;
          h += "<br><span style='color:#888;font-size:10px'>The smallest distance between the two nodes. Isolates within " +
               currentThreshold + ' SNPs are merged into one node, so edges are above ' + currentThreshold + '.</span>';
          showTip(h);
        }).on('mousemove', moveTip).on('mouseout', hideTip);

      var node = g.append('g').selectAll('g').data(nodes).enter().append('g')
        .attr('class', 'mst-node').style('cursor', 'pointer')
        .call(d3.drag()
          .on('start', function (e, d) { sim.alphaTarget(0.3).restart(); d.fx = d.x; d.fy = d.y; })
          .on('drag', function (e, d) { d.fx = e.x; d.fy = e.y; })
          .on('end', function (e, d) { sim.alphaTarget(0); d.fx = null; d.fy = null; }));

      // A circle, or a pie of member colours
      function drawNodeVisual(d, el) {
        el.selectAll('.node-visual').remove();
        var r = nodeRadius(d), counts = {};
        d.members.forEach(function (m) { var c = colorMap[colorValue(m, currentField)] || GREY; counts[c] = (counts[c] || 0) + 1; });
        var cols = Object.keys(counts);
        if (cols.length <= 1) {
          el.insert('circle', ':first-child').attr('class', 'node-visual').attr('r', r).attr('fill', cols[0] || GREY)
            .attr('stroke', '#fff').attr('stroke-width', 2).attr('opacity', 0.9);
          return;
        }
        var a = -Math.PI / 2, first = el.node().firstChild;
        cols.forEach(function (c) {
          var s = counts[c] / d.count * 2 * Math.PI, b = a + s;
          el.insert('path', function () { return first; }).attr('class', 'node-visual')
            .attr('d', 'M0,0 L' + r * Math.cos(a) + ',' + r * Math.sin(a) + ' A' + r + ',' + r + ' 0 ' + (s > Math.PI ? 1 : 0) + ',1 ' +
                  r * Math.cos(b) + ',' + r * Math.sin(b) + ' Z')
            .attr('fill', c).attr('stroke', '#fff').attr('stroke-width', 1).attr('opacity', 0.9);
          a = b;
        });
        el.insert('circle', function () { return first; }).attr('class', 'node-visual').attr('r', r)
          .attr('fill', 'none').attr('stroke', '#fff').attr('stroke-width', 2);
      }
      node.each(function (d) { drawNodeVisual(d, d3.select(this)); });

      node.filter(function (d) { return d.count > 1; }).append('text').text(function (d) { return d.count; })
        .attr('text-anchor', 'middle').attr('dy', 5)
        .attr('font-size', function (d) { return Math.min(16, 9 + Math.sqrt(d.count) * 1.5) + 'px'; })
        .attr('font-weight', '700').attr('fill', '#fff')
        .attr('paint-order', 'stroke').attr('stroke', 'rgba(0,0,0,0.45)').attr('stroke-width', 3)
        .attr('font-family', 'Inter, sans-serif').style('pointer-events', 'none').attr('class', 'node-count-text');
      node.append('text').text(function (d) { return d.label; })
        .attr('text-anchor', 'middle').attr('dy', function (d) { return nodeRadius(d) + 15; })
        .attr('font-size', '12px').attr('font-family', FONT).attr('font-weight', '500')
        .attr('fill', '#1f2328').attr('class', 'node-label')
        .attr('paint-order', 'stroke').attr('stroke', '#fff').attr('stroke-width', 4).attr('stroke-linejoin', 'round');
      node.filter(function (d) { return d.count > 1; }).append('text').text(function (d) { return d.countLabel; })
        .attr('text-anchor', 'middle').attr('dy', function (d) { return nodeRadius(d) + 29; })
        .attr('font-size', '11px').attr('font-family', FONT)
        .attr('fill', '#c0392b').attr('font-weight', '600').attr('class', 'node-count-label')
        .attr('paint-order', 'stroke').attr('stroke', '#fff').attr('stroke-width', 3).attr('stroke-linejoin', 'round');

      node.on('mouseover', function (e, d) {
        if (d.count === 1) { showTip(sampleTip(d.members[0])); return; }
        var spread = 0;
        d.idx.forEach(function (a) { d.idx.forEach(function (b) { spread = Math.max(spread, dist(a, b)); }); });
        var h = '<b>' + d.count + (spread === 0 ? ' identical isolates' : ' isolates linked within ' + currentThreshold + ' SNPs') + '</b>';
        if (spread > 0) h += "<br><span style='color:#666'>Each is within " + currentThreshold +
                             ' SNPs of another member; the two furthest apart differ by ' + fmtDist(spread) + ' SNPs</span>';
        if (d.st) h += "<br><span style='color:#4e79a7;font-weight:600'>MLST: " + d.st + '</span>';
        if (d.amr) h += "<br><span style='color:#e15759'>Chromosomal AMR: " + d.amr + '</span>';
        h += "<br><span style='color:#888;font-size:10px'>" + d.members.map(function (m) { return m.name; }).join(', ') + '</span>';
        showTip(h);
      }).on('mousemove', moveTip).on('mouseout', hideTip);

      node.on('click', function (e, d) {
        e.stopPropagation();
        if (d.count <= 1) return;
        var el = d3.select(this);
        if (el.classed('expanded')) collapse(d, el); else expand(d, el);
        applySearchMarker(false);
      });

      // Expand all: open largest first, then let the layout separate the opened nodes
      setAllOpen = function () {
        node.filter(function (d) { return d.count > 1; }).nodes()
          .sort(function (a, b) { return d3.select(b).datum().count - d3.select(a).datum().count; })
          .forEach(function (n) { var el = d3.select(n); if (!el.classed('expanded')) expand(el.datum(), el); });
        nodes.forEach(function (n) { n.fx = null; n.fy = null; });
        applySearchMarker(false);
        sim.alpha(0.3).restart();
      };
      openAllBtn.style.display = nodes.some(function (n) { return n.count > 1; }) ? '' : 'none';

      function collapse(d, el) {
        el.classed('expanded', false);
        el.selectAll('.burst-node, .burst-line, .burst-group').remove();
        d._collisionR = d._burstR = d._gapAt = null;
        d.fx = null; d.fy = null;
        sim.force('collision', d3.forceCollide(function (nd) { return nd._collisionR || (10 + Math.sqrt(nd.count) * 10); }));
        sim.alpha(0.05).restart();
        drawNodeVisual(d, el);
        el.selectAll('.node-label, .node-count-label, .node-count-text').style('display', null);
      }

      // A merged node opens as its own spanning tree, rooted at its most central member
      function expand(d, el) {
        el.classed('expanded', true);
        el.selectAll('.node-visual').remove();
        el.selectAll('.node-label, .node-count-label, .node-count-text').style('display', 'none');

        var baseR = 25 + d.count * 8, room = Infinity;
        nodes.forEach(function (other) {
          if (other.id === d.id) return;
          var dx = (other.x || 0) - (d.x || 0), dy = (other.y || 0) - (d.y || 0);
          room = Math.min(room, Math.sqrt(dx * dx + dy * dy) - (other._burstR || nodeRadius(other)) - 10);
        });
        var burstR = Math.max(baseR, Math.min(room < Infinity ? room * 0.45 : baseR, baseR * 1.5));
        var longest = d.members.reduce(function (m, s) { return Math.max(m, s.name.length); }, 0);
        d._collisionR = burstR + longest * 6 + 16;
        d._burstR = burstR;

        // pin it and push overlapping neighbours away
        d.fx = d.x; d.fy = d.y;
        nodes.forEach(function (other) {
          if (other.id === d.id) return;
          var dx = (other.x || 0) - (d.x || 0), dy = (other.y || 0) - (d.y || 0), nd = Math.sqrt(dx * dx + dy * dy);
          var minSep = d._collisionR + (other._collisionR || (10 + Math.sqrt(other.count) * 10)) + 10;
          if (nd < minSep && nd > 0) {
            var ang = Math.atan2(dy, dx);
            other.x += Math.cos(ang) * (minSep - nd); other.y += Math.sin(ang) * (minSep - nd);
            if (!other.fx) { other.vx = 0; other.vy = 0; }
          }
        });
        sim.force('collision', d3.forceCollide(function (nd) { return nd._collisionR || (10 + Math.sqrt(nd.count) * 10); }));
        sim.alpha(0.05).restart();

        // spanning tree of the members: every edge is one of the links (at or below the threshold) that merged them
        var mem = d.members, big = 1e9;
        var dd = function (a, b) { var v = dist(a.id, b.id); return isFinite(v) ? v : big; };
        var rootI = 0, best = Infinity;
        mem.forEach(function (a, i) {
          var far = 0, sum = 0;
          mem.forEach(function (b) { var v = dd(a, b); far = Math.max(far, v); sum += v; });
          if (far * 1e6 + sum < best) { best = far * 1e6 + sum; rootI = i; }
        });
        var inTree = mem.map(function () { return false; }), parent = mem.map(function () { return -1; });
        var key = mem.map(function () { return Infinity; });
        key[rootI] = 0;
        mem.forEach(function () {
          var u = -1;
          for (var i = 0; i < mem.length; i++) if (!inTree[i] && (u < 0 || key[i] < key[u])) u = i;
          inTree[u] = true;
          for (var v = 0; v < mem.length; v++) {
            if (inTree[v]) continue;
            var w = dd(mem[u], mem[v]);
            if (w < key[v] || (w === key[v] && parent[v] >= 0 && mem[u].name < mem[parent[v]].name)) { key[v] = w; parent[v] = u; }
          }
        });
        var kids = mem.map(function () { return []; });
        parent.forEach(function (pi, i) { if (pi >= 0) kids[pi].push(i); });
        kids.forEach(function (k) {
          k.sort(function (a, b) { return dd(mem[a], mem[parent[a]]) - dd(mem[b], mem[parent[b]]) || mem[a].name.localeCompare(mem[b].name); });
        });
        var leaves = mem.map(function () { return 0; }), depth = mem.map(function () { return 0; }), maxDepth = 1;
        (function count(i) {
          kids[i].forEach(function (c) { depth[c] = depth[i] + 1; maxDepth = Math.max(maxDepth, depth[c]); count(c); });
          leaves[i] = kids[i].length ? kids[i].reduce(function (t, c) { return t + leaves[c]; }, 0) : 1;
        })(rootI);
        // long chains need room: at least 36 px per step
        if (burstR / maxDepth < 36) {
          burstR = 36 * maxDepth;
          d._burstR = burstR;
          d._collisionR = burstR + longest * 6 + 16;
          sim.force('collision', d3.forceCollide(function (nd) { return nd._collisionR || (10 + Math.sqrt(nd.count) * 10); }));
        }

        // leave a 90 degree gap facing the edges to other nodes, so they don't cross the members
        var vx = 0, vy = 0;
        edges.forEach(function (edge) {
          var other = edge.source.id === d.id ? edge.target : (edge.target.id === d.id ? edge.source : null);
          if (!other) return;
          var dx = (other.x || 0) - (d.x || 0), dy = (other.y || 0) - (d.y || 0), len = Math.sqrt(dx * dx + dy * dy) || 1;
          vx += dx / len; vy += dy / len;
        });
        var gapAt = (vx || vy) ? Math.atan2(vy, vx) : -Math.PI / 2;
        d._gapAt = gapAt;
        var pos = mem.map(function () { return { x: 0, y: 0, a: 0 }; });
        (function place(i, a0, a1) {
          var a = a0;
          kids[i].forEach(function (c) {
            var span = (a1 - a0) * leaves[c] / leaves[i], mid = a + span / 2, r = burstR * depth[c] / maxDepth;
            pos[c] = { x: r * Math.cos(mid), y: r * Math.sin(mid), a: mid };
            place(c, a, a + span);
            a += span;
          });
        })(rootI, (vx || vy) ? gapAt + Math.PI / 4 : -Math.PI / 2, (vx || vy) ? gapAt + 7 * Math.PI / 4 : 3 * Math.PI / 2);

        el.insert('circle', ':first-child').attr('class', 'node-visual burst-backdrop').attr('r', burstR + 14)
          .attr('fill', colorMap[colorValue(mem[rootI], currentField)] || GREY).attr('fill-opacity', 0.07)
          .attr('stroke', '#bbb').attr('stroke-dasharray', '4,3');
        var burstGroup = el.append('g').attr('class', 'burst-group');

        mem.forEach(function (m, i) {
          if (parent[i] < 0) return;
          var a = pos[parent[i]], b = pos[i], snps = Math.round(dist(mem[parent[i]].id, m.id)), zero = snps === 0;
          burstGroup.append('line').attr('class', 'burst-line')
            .attr('x1', a.x).attr('y1', a.y).attr('x2', b.x).attr('y2', b.y)
            .attr('stroke', zero ? '#ccc' : '#f28e2b').attr('stroke-width', zero ? 1 : 1.5).attr('stroke-dasharray', zero ? '3,2' : 'none');
          if (!zero) {
            burstGroup.append('g').attr('class', 'burst-line').attr('transform', 'translate(' + (a.x + b.x) / 2 + ',' + (a.y + b.y) / 2 + ')')
              .append('text').attr('class', 'burst-label').text(snps)
              .attr('font-size', '10px').attr('fill', '#c0392b').attr('font-weight', '700')
              .attr('text-anchor', 'middle').attr('dy', -3).attr('font-family', FONT)
              .attr('paint-order', 'stroke').attr('stroke', '#fff').attr('stroke-width', 3).style('pointer-events', 'none');
          }
        });
        mem.forEach(function (m, i) {
          var p0 = pos[i], isRoot = i === rootI, left = !isRoot && Math.cos(p0.a) < 0;
          var bg = burstGroup.append('g').attr('class', 'burst-node').attr('transform', 'translate(' + p0.x + ',' + p0.y + ')').datum(m);
          bg.append('circle').attr('r', isRoot ? 7 : 6).attr('fill', colorMap[colorValue(m, currentField)] || GREY)
            .attr('stroke', '#fff').attr('stroke-width', 1.5);
          bg.append('text').text(m.name)
            .attr('dx', isRoot ? 0 : (left ? -10 : 10)).attr('dy', isRoot ? 18 : 3)
            .attr('text-anchor', isRoot ? 'middle' : (left ? 'end' : 'start'))
            .attr('font-size', '11px').attr('font-family', FONT).attr('fill', '#1f2328').attr('font-weight', '500')
            .attr('paint-order', 'stroke').attr('stroke', '#fff').attr('stroke-width', 3).attr('class', 'burst-label');
          bg.on('mouseover', function (ev) { showTip(sampleTip(m)); ev.stopPropagation(); })
            .on('mousemove', function (ev) { moveTip(ev); ev.stopPropagation(); })
            .on('mouseout', function (ev) { hideTip(); ev.stopPropagation(); });
        });

        // rotate handle on the edge of the gap
        var hx = (burstR + 14) * Math.cos(gapAt + Math.PI / 4), hy = (burstR + 14) * Math.sin(gapAt + Math.PI / 4);
        var rot = el.append('g').attr('class', 'burst-line rot-handle').style('cursor', 'grab');
        rot.append('circle').attr('cx', hx).attr('cy', hy).attr('r', 5).attr('fill', '#ddd').attr('stroke', '#999').attr('stroke-width', 1);
        rot.append('text').attr('x', hx).attr('y', hy + 1).text('↻').attr('font-size', '8px').attr('text-anchor', 'middle')
          .attr('dominant-baseline', 'central').attr('fill', '#666').style('pointer-events', 'none');
        rot.call(d3.drag()
          .on('start', function (ev) { ev.sourceEvent.stopPropagation(); rot.style('cursor', 'grabbing'); })
          .on('drag', function (ev) {
            var ang = (Math.atan2(ev.y, ev.x) - (gapAt + Math.PI / 4)) * 180 / Math.PI;
            burstGroup.attr('transform', 'rotate(' + ang + ')');
            burstGroup.selectAll('.burst-label').attr('transform', 'rotate(' + (-ang) + ')');
            rot.attr('transform', 'rotate(' + ang + ')');
          })
          .on('end', function () { rot.style('cursor', 'grab'); }));
      }

      sim.on('tick', function () {
        link.attr('x1', function (d) { return d.source.x; }).attr('y1', function (d) { return d.source.y; })
            .attr('x2', function (d) { return d.target.x; }).attr('y2', function (d) { return d.target.y; });
        linkLabel.attr('x', function (d) { return (d.source.x + d.target.x) / 2; }).attr('y', function (d) { return (d.source.y + d.target.y) / 2; });
        node.attr('transform', function (d) { return 'translate(' + d.x + ',' + d.y + ')'; });
      });
      sim.on('end', function () { if (!searchFocusPending) fitView(600); });
      if (allOpen) setAllOpen(true);
    }

    function fullRender(threshold) {
      currentThreshold = threshold;
      renderGraph(threshold);
      updateLegend();
      applySearchMarker(false);   // a redraw wipes the marker
    }

    // ── Search: find the sample, then mark the node that holds it ──
    var lastSearchSample = null, searchFocusPending = false;
    var searchInput = document.getElementById(id + '_search'), searchStat = document.getElementById(id + '_searchstat');
    function setSearchStat(msg, color) { searchStat.textContent = msg; searchStat.style.color = color || '#888'; }
    // a bare isolate id matches its sample with an assembly-type suffix (SAMPLE-05_L)
    function resolveSample(q) {
      q = (q || '').trim().toLowerCase();
      if (!q) return null;
      var prefix = null, sub = null;
      for (var i = 0; i < allSamples.length; i++) {
        var nm = (allSamples[i].name || '').toLowerCase();
        if (nm === q) return allSamples[i];
        if (!prefix && nm.indexOf(q) === 0) prefix = allSamples[i];
        if (!sub && nm.indexOf(q) !== -1) sub = allSamples[i];
      }
      return prefix || sub;
    }
    function clearSearchMarker() { g.selectAll('.epiq-search-marker').remove(); }
    function applySearchMarker(doFocus) {
      clearSearchMarker();
      if (lastSearchSample === null) return;
      var sel = g.selectAll('g.mst-node').filter(function (d) {
        return d && d.members && d.members.some(function (m) { return m.id === lastSearchSample; });
      });
      if (sel.empty()) return;
      var d = sel.datum(), target = sel, cx = 0, cy = 0, r = nodeRadius(d) + 9;
      if (sel.classed('expanded')) {
        // mark the member inside an opened node
        var member = sel.selectAll('g.burst-node').filter(function (m) { return m.id === lastSearchSample; });
        if (!member.empty()) { target = member; r = 13; }
      }
      var mk = target.append('g').attr('class', 'epiq-search-marker').style('pointer-events', 'none');
      var ring = mk.append('circle').attr('cx', cx).attr('cy', cy).attr('r', r).attr('fill', 'none')
        .attr('stroke', '#e15759').attr('stroke-width', 2.5).attr('opacity', 0.95);
      // SMIL, so the pulse survives the SVG download
      ring.append('animate').attr('attributeName', 'r').attr('values', r + ';' + (r + 7) + ';' + r).attr('dur', '1.4s').attr('repeatCount', 'indefinite');
      ring.append('animate').attr('attributeName', 'opacity').attr('values', '0.95;0.4;0.95').attr('dur', '1.4s').attr('repeatCount', 'indefinite');
      mk.append('circle').attr('r', r + 11).attr('fill', 'none').attr('stroke', '#e15759').attr('stroke-width', 1)
        .attr('opacity', 0.45).attr('stroke-dasharray', '3 3');
      if (doFocus) {
        // centre on the marker itself (inside an opened node it is away from the node's centre)
        var mb = mk.node().getBoundingClientRect(), sb = svg.node().getBoundingClientRect();
        var unit = width / (sb.width || width), t = d3.zoomTransform(svg.node());
        var at = t.invert([(mb.x + mb.width / 2 - sb.x) * unit, (mb.y + mb.height / 2 - sb.y) * unit]);
        var k = target === sel ? 2.2 : Math.max(t.k, 1.2);
        svg.transition().duration(650).call(zoom.transform,
          d3.zoomIdentity.translate(width / 2, height / 2).scale(k).translate(-at[0], -at[1]));
      }
    }
    function runSearch() {
      var q = searchInput.value;
      if (!q || !q.trim()) { lastSearchSample = null; clearSearchMarker(); setSearchStat(''); return; }
      var hit = resolveSample(q);
      if (!hit) { lastSearchSample = null; clearSearchMarker(); setSearchStat('not found', '#e15759'); return; }
      lastSearchSample = hit.id;
      setSearchStat(hit.name, '#59a14f');
      searchFocusPending = true;
      applySearchMarker(true);
      setTimeout(function () { searchFocusPending = false; }, 700);
    }
    searchInput.addEventListener('keydown', function (e) { if (e.key === 'Enter') { e.preventDefault(); runSearch(); } });
    searchInput.addEventListener('input', function () {
      if (!this.value.trim()) { lastSearchSample = null; clearSearchMarker(); setSearchStat(''); }
    });

    // ── Controls ──
    fullRender(o.threshold);
    var slider = document.getElementById(id + '_threshold'), tval = document.getElementById(id + '_tval');
    slider.addEventListener('input', function () { tval.textContent = this.value; });
    slider.addEventListener('change', function () { fullRender(parseInt(this.value, 10)); });
    selectEl.addEventListener('change', function () {
      currentField = this.value;
      colorMap = buildColorMap(currentField);
      fullRender(parseInt(slider.value, 10));
    });
    document.getElementById(id + '_zin').addEventListener('click', function () { svg.transition().duration(300).call(zoom.scaleBy, 1.4); });
    document.getElementById(id + '_zout').addEventListener('click', function () { svg.transition().duration(300).call(zoom.scaleBy, 0.7); });
    document.getElementById(id + '_zreset').addEventListener('click', function () { fitView(400); });
    openAllBtn.addEventListener('click', function () {
      allOpen = !allOpen;
      this.textContent = allOpen ? 'Collapse all' : 'Expand all';
      if (allOpen) setAllOpen(true); else fullRender(currentThreshold);   // a fresh draw restores the closed layout
    });

    // SVG download: white background, halos as separate text (many viewers ignore paint-order)
    document.getElementById(id + '_dl').addEventListener('click', function () {
      var svgEl = svg.node().cloneNode(true), NS = 'http://www.w3.org/2000/svg';
      svgEl.querySelectorAll('.rot-handle').forEach(function (n) { n.remove(); });
      var bg = document.createElementNS(NS, 'rect');
      bg.setAttribute('width', '100%'); bg.setAttribute('height', '100%'); bg.setAttribute('fill', '#ffffff');
      svgEl.insertBefore(bg, svgEl.firstChild);
      svgEl.querySelectorAll('text[paint-order]').forEach(function (t) {
        var halo = t.cloneNode(true);
        halo.removeAttribute('paint-order');
        halo.setAttribute('fill', t.getAttribute('stroke') || '#ffffff');
        t.removeAttribute('paint-order');
        t.setAttribute('stroke', 'none');
        t.parentNode.insertBefore(halo, t);
      });
      svgEl.setAttribute('font-family', FONT);
      var url = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svgEl)], { type: 'image/svg+xml;charset=utf-8' }));
      var a = document.createElement('a');
      a.href = url; a.download = o.fileName || 'network.svg'; a.click();
      URL.revokeObjectURL(url);
    });
  };
})();
