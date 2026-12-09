"""Phylogenetic-tree SVG badge rendering shared by the tree renderers."""

import re
from collections import Counter

# Badge colours per category
BADGE_PALETTES = {
    # species: clearly different hues
    'species': ['#66c2a5', '#fc8d62', '#8da0cb', '#e78ac3', '#a6d854', '#ffd92f', '#e5c494', '#80b1d3', '#bc80bd', '#ccebc5', '#fdb462', '#b3b3b3'],
    # sequence types: clearly different hues
    'mlst':    ['#7fb3e0', '#f4a261', '#8bc48a', '#e88388', '#b39ddb', '#4fb7b0', '#e9c46a', '#c49a6c', '#f2a7d0', '#5d8fd6', '#d4e157', '#9aa5b1'],
    'amr':     ['#ef9a9a', '#e57373', '#ef5350', '#f48fb1', '#f06292', '#ec407a', '#e53935', '#d32f2f', '#c62828', '#b71c1c', '#ad1457', '#880e4f'],
    'meta':    ['#ffcc80', '#ffb74d', '#ffa726', '#ff9800', '#ffab40', '#ff9100', '#fb8c00', '#f57c00', '#ef6c00', '#e65100', '#d84315', '#bf360c'],
}

BADGE_NEUTRAL = '#b0bec5'


def _text_color(bg_hex):
    """Return dark or light text color based on background luminance."""
    bg = bg_hex.lstrip('#')
    r, g, b = int(bg[:2], 16), int(bg[2:4], 16), int(bg[4:6], 16)
    lum = 0.299 * r + 0.587 * g + 0.114 * b
    return '#333' if lum > 160 else '#fff'


def _build_color_map(tip_data):
    """Build per-value color decisions."""
    cat_counts = {}
    for td in tip_data:
        for cat, val in td['badges']:
            if cat not in cat_counts:
                cat_counts[cat] = Counter()
            cat_counts[cat][val] += 1

    color_map = {}
    for cat, counts in cat_counts.items():
        palette = BADGE_PALETTES.get(cat, BADGE_PALETTES['meta'])
        # every species and sequence type gets its own colour; other values only when shared, otherwise grey
        coloured = sorted(v for v, c in counts.items() if cat in ('mlst', 'species') or c >= 2)
        for i, val in enumerate(coloured):
            color_map[(cat, val)] = palette[i % len(palette)]
        for val in counts:
            color_map.setdefault((cat, val), BADGE_NEUTRAL)
    return color_map


def _add_badges_to_svg(svg_str, tip_data, color_map, initial_width):
    """Post-process SVG to add colored badges, remove clip paths, expand viewBox."""
    import xml.etree.ElementTree as ET
    ET.register_namespace('', 'http://www.w3.org/2000/svg')
    root = ET.fromstring(svg_str)

    # Remove ALL clipPath definitions and clip-path references to prevent trimming
    for clip in list(root.findall('.//{http://www.w3.org/2000/svg}clipPath')):
        for p in root.iter():
            if clip in list(p):
                p.remove(clip)
                break

    for el in root.iter():
        if 'clip-path' in el.attrib:
            del el.attrib['clip-path']
        style = el.get('style', '')
        if 'clip-path' in style:
            style = re.sub(r'clip-path\s*:\s*[^;]+;?', '', style)
            if style.strip():
                el.set('style', style)
            else:
                del el.attrib['style']

    max_x_extent = initial_width

    all_texts = root.findall('.//{http://www.w3.org/2000/svg}text')

    for text_el in all_texts:
        label = (text_el.text or '').strip()
        matching = [td for td in tip_data if td['sample'] == label]
        if not matching or not matching[0]['badges']:
            continue
        td = matching[0]

        x = float(text_el.get('x', 0))
        y = float(text_el.get('y', 0))

        # Account for parent <g> transform offset
        transform_x = 0
        parent = None
        for p in root.iter():
            if text_el in list(p):
                parent = p
                break
        if parent is None:
            continue

        transform = parent.get('transform', '')
        tm = re.search(r'translate\(\s*([\d.eE+-]+)', transform)
        if tm:
            transform_x = float(tm.group(1))

        char_w = 6.5
        badge_x = x + len(label) * char_w + 8

        # grouped per tip and badge so the report can hide a category and close the gap
        tip_group = ET.SubElement(parent, '{http://www.w3.org/2000/svg}g')
        tip_group.set('class', 'eq-badges')
        tip_group.set('transform', f'translate({badge_x:.1f},0)')
        start_x = badge_x
        offset = 0.0
        for cat, val in td['badges']:
            bg = color_map.get((cat, val), BADGE_NEUTRAL)
            fg = _text_color(bg)
            text_w = len(val) * 6.2 + 10
            badge_h = 15
            badge_y = y - 11

            badge = ET.SubElement(tip_group, '{http://www.w3.org/2000/svg}g')
            badge.set('class', 'eq-badge')
            badge.set('data-cat', cat)
            badge.set('data-w', f'{text_w:.1f}')
            badge.set('transform', f'translate({offset:.1f},0)')
            rect = ET.SubElement(badge, '{http://www.w3.org/2000/svg}rect')
            rect.set('x', '0')
            rect.set('y', str(badge_y))
            rect.set('width', str(text_w))
            rect.set('height', str(badge_h))
            rect.set('rx', '3')
            rect.set('fill', bg)

            badge_text = ET.SubElement(badge, '{http://www.w3.org/2000/svg}text')
            badge_text.set('x', '5')
            badge_text.set('y', str(y - 1))
            badge_text.set('fill', fg)
            badge_text.set('font-size', '9px')
            badge_text.set('font-family', 'monospace')
            badge_text.text = val

            offset += text_w + 4
            badge_x = start_x + offset

        if badge_x + transform_x > max_x_extent:
            max_x_extent = badge_x + transform_x

    # white background
    bg = ET.Element('{http://www.w3.org/2000/svg}rect', {'width': '100%', 'height': '100%', 'fill': '#ffffff',
                                                        'style': 'stroke:none'})
    root.insert(0, bg)

    # Expand SVG viewBox and dimensions to show all content
    max_x_extent += 30
    vb = root.get('viewBox', '')
    if vb:
        parts = vb.split()
        if len(parts) == 4:
            parts[2] = str(max_x_extent)
            root.set('viewBox', ' '.join(parts))
    root.set('width', f'{max_x_extent}px')
    # Remove preserveAspectRatio so SVG doesn't get scaled down to fit container
    if root.get('preserveAspectRatio'):
        del root.attrib['preserveAspectRatio']

    return ET.tostring(root, encoding='unicode')


def _nice_length(x):
    """Largest 1, 2 or 5 x 10^k not above x."""
    import math
    if x <= 0:
        return 0
    k = math.floor(math.log10(x))
    for m in (5, 2, 1):
        if m * 10 ** k <= x:
            return m * 10 ** k
    return 10 ** k


def add_scale_bar(svg_str, axes, mark, gap=46):
    """iTOL-style scale bar, using the tree's own projection. SVG unchanged if it cannot be computed."""
    try:
        coords = mark.ntable
        xs = [float(v) for v in coords[:, 0]]
        ys = [float(v) for v in coords[:, 1]]
        root_x, tip_x = min(xs), max(xs)
        height = tip_x - root_x
        if height <= 0:
            return svg_str
        px0, px1 = float(axes.project('x', root_x)), float(axes.project('x', tip_x))
        ppu = (px1 - px0) / height
        if ppu <= 0:
            return svg_str
        length = _nice_length(height / 4)
        bar = length * ppu
        if bar < 20:
            return svg_str
        bottom = max(float(axes.project('y', y)) for y in ys)
    except Exception:
        return svg_str
    y = bottom + gap
    label = f'{length:g}'
    x_bar = px0 + 68
    # stroke:none: toyplot strokes text by default
    font = "font-family:Inter,'Segoe UI',Roboto,'Helvetica Neue',Arial,sans-serif;font-size:11px;stroke:none;fill:#374151"
    g = (f'<g class="eq-scale">'
         f'<text x="{px0:.1f}" y="{y + 4:.1f}" style="{font}">Tree scale</text>'
         f'<line x1="{x_bar:.1f}" y1="{y:.1f}" x2="{x_bar + bar:.1f}" y2="{y:.1f}" style="stroke:#374151;stroke-width:1.2"/>'
         f'<line x1="{x_bar:.1f}" y1="{y - 4:.1f}" x2="{x_bar:.1f}" y2="{y + 4:.1f}" style="stroke:#374151;stroke-width:1.2"/>'
         f'<line x1="{x_bar + bar:.1f}" y1="{y - 4:.1f}" x2="{x_bar + bar:.1f}" y2="{y + 4:.1f}" style="stroke:#374151;stroke-width:1.2"/>'
         f'<text x="{x_bar + bar / 2:.1f}" y="{y - 8:.1f}" text-anchor="middle" style="{font}">{label}</text>'
         f'</g>')
    i = svg_str.rfind('</svg>')
    if i < 0:
        return svg_str
    svg_str = svg_str[:i] + g + svg_str[i:]
    # extend the canvas below the bar
    need = y + 22
    head = svg_str[:svg_str.find('>') + 1]
    m = re.search(r'height="([\d.]+)(px)?"', head)
    if m and float(m.group(1)) < need:
        new = head.replace(m.group(0), f'height="{need:.0f}{m.group(2) or ""}"', 1)
        vb = re.search(r'viewBox="([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+)"', new)
        if vb:
            new = new.replace(vb.group(0), f'viewBox="{vb.group(1)} {vb.group(2)} {vb.group(3)} {need:.0f}"', 1)
        svg_str = new + svg_str[len(head):]
    return svg_str
