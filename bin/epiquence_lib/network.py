"""Transmission network HTML, shared by the run report and the surveillance trees.

The drawing code is templates/network/epiq_network.js; this module only packs the data.
"""

import json
import os

_JS = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))),
                   'templates', 'network', 'epiq_network.js')
D3_URL = 'https://cdn.jsdelivr.net/npm/d3@7'


def network_html(div_id, samples, edges, color_fields, *, dist_flat=None, pairs_flat=None, cap=None,
                 height=600, threshold=20, threshold_max=100, file_name='network.svg'):
    """One network: a sized container, d3 and the library, then the call with this network's data.

    Give dist_flat (N*N distances) or pairs_flat ([i, j, d, ...] for every pair at or below cap).
    """
    if (dist_flat is None) == (pairs_flat is None):
        raise ValueError('give exactly one of dist_flat and pairs_flat')
    with open(_JS, encoding='utf-8') as f:
        lib = f.read()
    opts = {'el': div_id, 'samples': samples, 'edges': edges, 'colorFields': color_fields,
            'threshold': threshold, 'thresholdMax': threshold_max, 'fileName': file_name}
    if dist_flat is not None:
        opts['distFlat'] = dist_flat
    else:
        opts['pairs'] = pairs_flat
        opts['cap'] = cap
    data = json.dumps(opts, separators=(',', ':')).replace('</', '<\\/')
    return (f'<div id="{div_id}" style="width:100%;height:{int(height)}px;position:relative;background:#fff;'
            f'border:1px solid #e0e0e0;border-radius:4px;margin:8px 0;overflow:hidden;"></div>\n'
            f'<script src="{D3_URL}"></script>\n'
            f'<script>\n{lib}\nEpiqNetwork({data});\n</script>\n')
