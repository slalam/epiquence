"""Shared HTML report helpers."""

import base64

from . import names as _names


def make_download_button(content, filename, icon_title="Download"):
    """Create a small download icon button using base64 data URI."""
    b64 = base64.b64encode(content.encode('utf-8')).decode('utf-8')
    mime = 'image/svg+xml' if filename.endswith('.svg') else 'text/tab-separated-values'
    # Small download arrow icon as inline SVG
    icon_svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="16" height="16" viewBox="0 0 24 24" '
        'fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
        '<path d="M21 15v4a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2v-4"/>'
        '<polyline points="7 10 12 15 17 10"/>'
        '<line x1="12" y1="15" x2="12" y2="3"/>'
        '</svg>'
    )
    return (
        f'<a href="data:{mime};base64,{b64}" download="{filename}" '
        f'title="{icon_title}" '
        f'style="display:inline-flex;align-items:center;justify-content:center;'
        f'width:26px;height:26px;border-radius:4px;background:#f0f0f0;'
        f'color:#555;text-decoration:none;margin-left:6px;vertical-align:middle;'
        f'border:1px solid #ddd;" '
        f'onmouseover="this.style.background=\'#e0e0e0\'" '
        f'onmouseout="this.style.background=\'#f0f0f0\'">'
        f'{icon_svg}</a>'
    )


def display_name(raw):
    """SAMPLE-03_HL_plasmid_AA102 -> SAMPLE-03_HL_pAA102"""
    return _names.plasmid_display_name(raw)


def split_name(raw):
    """Split plasmid name into (sample_id, asm_type, mob_cluster)."""
    return _names.split_plasmid_name(raw)


# ── Standalone HTML report pages ──

# Colours for categorical cells (cluster IDs, MOB IDs); white text reads on every entry.
CATEGORICAL_PALETTE = [
    '#1565c0', '#c62828', '#2e7d32', '#6a1b9a', '#e65100',
    '#00838f', '#ad1457', '#4527a0', '#00695c', '#bf360c',
    '#283593', '#558b2f', '#d84315', '#0277bd', '#6d4c41',
    '#4e342e', '#37474f', '#827717', '#880e4f', '#1b5e20',
]

_PAGE_CSS = '''
body { font-family: Inter, -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; color: #333;
       background: #fff; margin: 0; padding: 24px 32px 48px; font-size: 14px; }
h1 { font-size: 22px; margin: 0 0 4px; }
h2 { font-size: 17px; margin: 28px 0 8px; padding-bottom: 6px; border-bottom: 2px solid #e0e0e0; }
.subtitle { color: #777; font-size: 12px; margin: 0 0 16px; }
.note { color: #c0392b; font-style: italic; margin: 8px 0 16px; }
.description { color: #555; margin: 8px 0 16px; }
.empty { color: #95a5a6; font-style: italic; }
.tbl-wrap { overflow-x: auto; margin: 8px 0 16px; }
table.epq { border-collapse: collapse; font-size: 12px; min-width: 50%; }
table.epq th { background: #f5f5f5; font-weight: 600; border-bottom: 2px solid #ddd; padding: 6px 8px;
               text-align: left; cursor: pointer; white-space: nowrap; user-select: none; }
table.epq th:hover { background: #eaeaea; }
table.epq td { border-bottom: 1px solid #eee; padding: 4px 8px; vertical-align: top; }
table.epq td:first-child { font-weight: 600; }
table.epq tbody tr:hover { outline: 2px solid #1976d2; outline-offset: -1px; }
table.epq td.num { text-align: right; font-variant-numeric: tabular-nums; }
'''

_SORT_JS = '''
<script>
(function(){
  function cellVal(td){ var v = td.getAttribute('data-sort'); return v === null ? td.textContent.trim() : v; }
  document.querySelectorAll('table.epq').forEach(function(tbl){
    tbl.querySelectorAll('th').forEach(function(th, idx){
      th.addEventListener('click', function(){
        var body = tbl.tBodies[0]; if (!body) return;
        var asc = th.getAttribute('data-dir') !== 'asc';
        tbl.querySelectorAll('th').forEach(function(h){ h.removeAttribute('data-dir'); });
        th.setAttribute('data-dir', asc ? 'asc' : 'desc');
        var rows = Array.prototype.slice.call(body.rows);
        rows.sort(function(a, b){
          var x = cellVal(a.cells[idx]), y = cellVal(b.cells[idx]);
          var nx = parseFloat(x), ny = parseFloat(y);
          var cmp = (!isNaN(nx) && !isNaN(ny) && isFinite(x) && isFinite(y)) ? nx - ny
                    : x.localeCompare(y, undefined, {numeric: true});
          return asc ? cmp : -cmp;
        });
        rows.forEach(function(r){ body.appendChild(r); });
      });
    });
  });
})();
</script>
'''


def colour_map(values, palette=None):
    """value -> background colour, assigned in sorted order so the mapping is stable."""
    palette = palette or CATEGORICAL_PALETTE
    return {v: palette[i % len(palette)] for i, v in enumerate(sorted(set(values)))}


def html_table(columns, rows, table_id='', colours=None):
    """Sortable HTML table. columns: (key, title, fmt) with fmt such as '{:.2f}' or None;
    rows: dicts by key; colours: optional {key: {value: background}}."""
    import html as _html
    colours = colours or {}
    head = ''.join(f'<th>{_html.escape(str(title))}</th>' for _, title, _ in columns)
    body = []
    for row in rows:
        cells = []
        for key, _, fmt in columns:
            val = row.get(key, '')
            numeric = isinstance(val, (int, float)) and not isinstance(val, bool)
            if fmt and numeric:
                try:
                    text = fmt.format(val)
                except (ValueError, TypeError):
                    text = str(val)
            else:
                text = '' if val is None else str(val)
            attrs = []
            if numeric:
                attrs.append('class="num"')
                attrs.append(f'data-sort="{val}"')
            bg = colours.get(key, {}).get(val)
            if bg:
                attrs.append(f'style="background:{bg};color:#fff;"')
            cells.append(f'<td {" ".join(attrs)}>{_html.escape(text)}</td>')
        body.append('<tr>' + ''.join(cells) + '</tr>')
    tid = f' id="{table_id}"' if table_id else ''
    return (f'<div class="tbl-wrap"><table class="epq"{tid}><thead><tr>{head}</tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>')


def write_rows_tsv(path, columns, rows):
    """Write rows (dicts) as a TSV with the given column keys as header."""
    import csv
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(columns)
        for row in rows:
            w.writerow([row.get(c, '') for c in columns])


def write_report_page(path, title, body_html, subtitle='', note_html='', description=''):
    """Write a self-contained HTML page around body_html."""
    import html as _html
    sub = f'<p class="subtitle">{_html.escape(subtitle)}</p>' if subtitle else ''
    note = f'<p class="note">{note_html}</p>' if note_html else ''
    desc = f'<p class="description">{_html.escape(description)}</p>' if description else ''
    page = (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f'<title>{_html.escape(title)}</title>\n<style>{_PAGE_CSS}</style>\n</head>\n<body>\n'
        f'<h1>{_html.escape(title)}</h1>\n{sub}\n{desc}\n{note}\n{body_html}\n{_SORT_JS}\n</body>\n</html>\n'
    )
    with open(path, 'w', encoding='utf-8') as f:
        f.write(page)
