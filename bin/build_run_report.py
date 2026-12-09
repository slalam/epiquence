#!/usr/bin/env python3
"""Build the EPIquence run report: one self-contained HTML page per run, from the summary tables
and the outbreak / HGT data, with an optional AI interpretation from a local model.
"""
import argparse
import csv
import datetime as dt
import glob
import html
import json
import os
import re
import sys
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.realpath(__file__))
TEMPLATE_DIR = os.path.join(HERE, 'templates', 'run_report')

META_COLS = {'workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id',
             'group_description', 'sample', 'isolate_id', 'assembly_type'}


# ── Reading ──

def read_tsv(path):
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return []
    with open(path, newline='', encoding='utf-8', errors='replace') as f:
        return [dict(r) for r in csv.DictReader(f, delimiter='\t')]


def blank(v):
    return v is None or str(v).strip() in ('', '-', 'NA', 'N/A', 'nan', 'None', '[]')


def num(v):
    if blank(v):
        return None
    try:
        return float(str(v).replace(',', '').rstrip('%x×'))
    except ValueError:
        return None


def split_list(v):
    """'a; b' or '["a","b"]' -> ['a', 'b']"""
    if blank(v):
        return []
    s = str(v).strip()
    if s.startswith('['):
        try:
            return [str(x).strip() for x in json.loads(s) if str(x).strip()]
        except ValueError:
            s = s.strip('[]')
    return [x.strip().strip('"\'') for x in re.split(r'[;,]', s) if x.strip().strip('"\'')]


def text(v):
    return '' if blank(v) else str(v).strip()


def title_case(col):
    return col.replace('_', ' ').strip().capitalize() if col.islower() else col.replace('_', ' ')


# ── Table specs ──

def column(key, title, kind='text', fmt=None, desc='', hidden=False, link=None, suffix='', tag=None, tag_by=None,
           width=None):
    """tag: colour group (same value, same colour); tag_by: row field that qualifies it (MLST scheme)."""
    return {'key': key, 'title': title, 'kind': kind, 'fmt': fmt, 'desc': desc, 'hidden': hidden, 'link': link,
            'suffix': suffix, 'tag': tag, 'tag_by': tag_by, 'width': width}


def drop_empty(columns, rows, keep=('sample',)):
    """Hide columns with no value in any row."""
    out = []
    for c in columns:
        if c['key'] in keep or any(not blank(r.get(c['key'])) and r.get(c['key']) != [] for r in rows):
            out.append(c)
    return out


def section(sid, title, desc, columns, rows, group=None, links=None, empty=None, note=None):
    return {'id': sid, 'title': title, 'desc': desc, 'columns': columns, 'rows': rows,
            'group': group, 'links': links or [], 'empty': empty, 'note': note}


def plasmid_genes_by_cluster(markers):
    """plasmid_resistance_markers.tsv -> {sample: [{'cluster': 'AA102', 'genes': [...]}, ...]}"""
    out = {}
    for r in markers:
        genes = split_list(r.get('resistance_genes'))
        if not genes:
            continue
        cluster = text(r.get('cluster_id')) or 'unclustered'
        entries = out.setdefault(r.get('sample', ''), [])
        hit = next((e for e in entries if e['cluster'] == cluster), None)
        if hit:
            hit['genes'] += [g for g in genes if g not in hit['genes']]
        else:
            entries.append({'cluster': cluster, 'genes': genes})
    return out


# ── Sections ──

def isolate_summary_section(summary, plasmid_genes):
    """One row per assembled isolate."""
    cols = [
        column('sample', 'Sample'),
        column('species', 'Species'),
        column('mlst_scheme', 'MLST Scheme'),
        column('mlst_st', 'MLST', desc='Sequence type', tag='st', tag_by='mlst_scheme'),
        column('amr_gene_count', 'AMR Gene Count', 'num', 0, 'Acquired AMR genes'),
        column('plasmid_cluster_count', 'Plasmids', 'num', 0, 'Plasmid clusters'),
        column('median_coverage', 'Median Cov', 'num', 0, 'Median coverage depth', suffix='x'),
        column('median_phred', 'Median Q', 'num', 1, 'Median read quality (Phred)'),
        column('plasmid_cluster_list', 'Plasmid Clusters', 'list', tag='plasmid'),
        column('amr_gene_list', 'AMR Genes', 'list', desc='All acquired AMR genes'),
        column('plasmid_amr', 'Plasmid AMR Genes', 'clusters', desc='AMR genes on plasmids, by plasmid cluster', tag='plasmid'),
        column('point_mutation_list', 'AMR Point Mutations', 'list'),
        column('total_reads_k', 'Total Reads (K)', 'num', 1),
        column('filtered_reads_k', 'Filtered Reads (K)', 'num', 1),
        column('pct_reads_passed', '% Reads Passed', 'num', 1),
        column('avg_read_len', 'Avg Len', 'num', 0, 'Average read length (bp)'),
        column('assembly_mbp', 'Assembly Length (Mbp)', 'num', 3),
        column('n50_kbp', 'N50 (Kb)', 'num', 1),
        column('l50', 'L50', 'num', 0),
        column('largest_mbp', 'Largest Contig (Mbp)', 'num', 3),
        column('busco_complete_pct', 'BUSCO Complete (%)', 'num', 1, 'Complete BUSCOs (single-copy + duplicated)'),
        column('busco_complete', 'BUSCO Complete', 'num', 0, hidden=True),
        column('busco_single', 'BUSCO Single-copy', 'num', 0, hidden=True),
        column('busco_duplicated', 'BUSCO Duplicated', 'num', 0, hidden=True),
        column('busco_fragmented', 'BUSCO Fragmented', 'num', 0, hidden=True),
        column('busco_missing', 'BUSCO Missing', 'num', 0, hidden=True),
        column('busco_total', 'BUSCO Total', 'num', 0, 'BUSCO groups searched', hidden=True),
        column('closest_genome_ref', 'Closest Ref', 'link', link='https://www.ncbi.nlm.nih.gov/datasets/genome/{}'),
        column('ani', 'ANI (%)', 'num', 2, 'ANI to the closest reference'),
        # hidden by default
        column('mean_coverage', 'Mean Cov', 'num', 0, 'Mean coverage depth', hidden=True, suffix='x'),
        column('total_bases_mb', 'Total Bases (Mb)', 'num', 1, hidden=True),
        column('filtered_bases_mb', 'Filtered Bases (Mb)', 'num', 1, hidden=True),
        column('pct_bases_passed', '% Bases Passed', 'num', 1, hidden=True),
        column('gc_pct', 'GC %', 'num', 1, hidden=True),
        column('pct_ge_20x', '≥20x (%)', 'num', 1, hidden=True),
        column('pct_ge_30x', '≥30x (%)', 'num', 1, hidden=True),
        column('pct_ge_50x', '≥50x (%)', 'num', 1, hidden=True),
        column('pct_ge_100x', '≥100x (%)', 'num', 1, hidden=True),
        column('total_contigs', 'Total Contigs', 'num', 0, hidden=True),
        column('plasmid_contigs', 'Plasmid Contigs', 'num', 0, hidden=True),
        column('chromosomal_contigs', 'Chromosomal Contigs', 'num', 0, hidden=True),
        column('af', 'AF', 'num', 2, 'Alignment fraction to the closest reference', hidden=True),
        column('virulence_factor_count', 'Virulence Factors', 'num', 0, hidden=True),
        column('virulence_factor_list', 'Virulence Factor List', 'list', hidden=True),
        column('chromosomal_amr_gene_list', 'Chromosomal AMR Genes', 'list', hidden=True),
        column('assembly_type', 'ASM Type', hidden=True),
    ]
    rows = []
    for r in summary:
        # read-only rows (no assembly) are left out
        if not any(not blank(r.get(k)) for k in ('species', 'mlst_st', 'n50_bp', 'assembly_length_bp')):
            continue
        n = lambda k, scale=1: (num(r.get(k)) / scale) if num(r.get(k)) is not None else None
        rows.append({
            'sample': r['sample'], 'species': text(r.get('species')), 'mlst_scheme': text(r.get('mlst_scheme')),
            'mlst_st': text(r.get('mlst_st')), 'amr_gene_count': n('amr_gene_count'),
            'plasmid_cluster_count': n('plasmid_cluster_count'), 'median_phred': n('median_phred'),
            'median_coverage': n('median_coverage'), 'plasmid_cluster_list': split_list(r.get('plasmid_cluster_list')),
            'amr_gene_list': split_list(r.get('amr_gene_list')), 'point_mutation_list': split_list(r.get('point_mutation_list')),
            'plasmid_amr': plasmid_genes.get(r['sample'], []),
            'chromosomal_amr_gene_list': split_list(r.get('chromosomal_amr_gene_list')),
            'total_reads_k': n('total_reads', 1e3), 'filtered_reads_k': n('filtered_reads', 1e3),
            'pct_reads_passed': n('pct_reads_passed'), 'avg_read_len': n('avg_read_len'),
            'assembly_mbp': n('assembly_length_bp', 1e6), 'n50_kbp': n('n50_bp', 1e3), 'l50': n('l50'),
            'largest_mbp': n('largest_contig_bp', 1e6), 'closest_genome_ref': genome_id(r.get('closest_genome_ref')),
            'ani': n('ani'), 'mean_coverage': n('mean_coverage'), 'total_bases_mb': n('total_bases', 1e6),
            'filtered_bases_mb': n('filtered_bases', 1e6), 'pct_bases_passed': n('pct_bases_passed'),
            'gc_pct': n('gc_pct'), 'pct_ge_20x': n('pct_ge_20x'), 'pct_ge_30x': n('pct_ge_30x'),
            'pct_ge_50x': n('pct_ge_50x'), 'pct_ge_100x': n('pct_ge_100x'), 'total_contigs': n('total_contigs'),
            'plasmid_contigs': n('plasmid_contigs'), 'chromosomal_contigs': n('chromosomal_contigs'), 'af': n('af'),
            'virulence_factor_count': n('virulence_factor_count'),
            'busco_complete_pct': n('busco_complete_pct'),
            **{k: n(k) for k in ('busco_complete', 'busco_single', 'busco_duplicated', 'busco_fragmented',
                                 'busco_missing', 'busco_total')},
            'virulence_factor_list': split_list(r.get('virulence_factor_list')), 'assembly_type': text(r.get('assembly_type')),
        })
    return section('isolate-summary', 'Isolate Summary and QC Metrics',
                   'One row per assembled isolate: species, typing, predicted AMR genes, plasmids, read QC and assembly '
                   'statistics.',
                   drop_empty(cols, rows), rows, empty='No assembled isolates in this run.')


def genome_id(v):
    """Drop GTDB's RS_/GB_ prefix."""
    return re.sub(r'^(RS_|GB_)', '', text(v))


def decimals(values):
    """Decimal places for a numeric column."""
    vals = [v for v in values if v is not None]
    if all(float(v).is_integer() for v in vals):
        return 0
    return 2 if any(abs(v) < 10 and round(v, 1) != v for v in vals) else 1


def plasmid_cluster_table(markers, species):
    """One row per sample and plasmid cluster, with per-contig values in the last column."""
    groups = {}
    for r in markers:
        key = (r.get('sample', ''), text(r.get('cluster_id')) or 'unknown')
        groups.setdefault(key, []).append(r)

    def merged(rows, key):
        out = []
        for r in rows:
            for v in split_list(r.get(key)):
                if v not in out:
                    out.append(v)
        return out

    out_rows = []
    for (sample, cluster), rows in sorted(groups.items()):
        sizes = [num(r.get('size')) for r in rows]
        genes = merged(rows, 'resistance_genes')
        circular = [text(r.get('circularity')).lower() for r in rows]
        contigs = []
        for r in rows:
            bits = [f"{int(num(r.get('size'))):,} bp" if num(r.get('size')) is not None else '']
            if text(r.get('circularity')):
                bits.append(text(r.get('circularity')))
            g = split_list(r.get('resistance_genes'))
            contigs.append(f"{text(r.get('contig'))} ({', '.join(b for b in bits if b)})" + (f": {'; '.join(g)}" if g else ''))
        out_rows.append({
            'sample': sample, 'species': species.get(sample, ''), 'cluster_id': cluster,
            'secondary_cluster_id': merged(rows, 'secondary_cluster_id'),
            'contigs': len(rows),
            'size': sum(x for x in sizes if x is not None) if any(x is not None for x in sizes) else None,
            # circular if any contig is
            'circularity': 'circular' if 'circular' in circular else ('linear' if any(circular) else ''),
            'num_resistance_genes': len(genes), 'resistance_genes': genes,
            'rep_type': merged(rows, 'rep_type'), 'relaxase_type': merged(rows, 'relaxase_type'),
            'mpf_type': merged(rows, 'mpf_type'), 'orit_type': merged(rows, 'orit_type'),
            'predicted_mobility': merged(rows, 'predicted_mobility'), 'closest_match': merged(rows, 'closest_match'),
            'contig_details': contigs,
        })
    cols = [
        column('sample', 'Sample'), column('species', 'Species'), column('cluster_id', 'Cluster', tag='plasmid'),
        column('contigs', 'Contigs', 'num', 0), column('size', 'Size (bp)', 'num', 0, 'Sum of the contig sizes'),
        column('circularity', 'Circularity'), column('num_resistance_genes', 'AMR Genes', 'num', 0),
        column('resistance_genes', 'Resistance Genes', 'list'), column('rep_type', 'Rep Type', 'list'),
        column('secondary_cluster_id', 'Secondary Cluster', 'list', tag='secondary'), column('relaxase_type', 'Relaxase Type', 'list'),
        column('mpf_type', 'MPF Type', 'list'), column('orit_type', 'oriT Type', 'list'),
        column('predicted_mobility', 'Predicted Mobility', 'list'), column('closest_match', 'Closest Match', 'list', desc='Closest known plasmid (NCBI Nucleotide)',
               link='https://www.ncbi.nlm.nih.gov/nuccore/{}'),
        column('contig_details', 'Contig Details', 'segments', desc='Each contig: size, circularity and resistance genes'),
    ]
    return section('plasmids', 'Plasmid Clustering and Resistance Markers',
                   'Resistance genes located on plasmid contigs, grouped by plasmid cluster.',
                   drop_empty(cols, out_rows), out_rows, empty='No plasmids reconstructed.')


# Columns shown by default in each typing table, as in the earlier report; the rest are under Columns
TYPING_COLS = {
    'ectyper': [('Serotype', 'Serotype'), ('QC', 'QC'), ('Pathotype', 'Pathotype'), ('PathotypeGenes', 'Pathotype Genes'),
                ('StxSubtypes', 'Stx Subtypes')],
    'kpsc': [('species', 'Species'), ('ST', 'ST'), ('virulence_score', 'Virulence Score'), ('resistance_score', 'Resistance Score'),
             ('K_type', 'K Type'), ('K_locus', 'K Locus'), ('K_locus_confidence', 'K Confidence'), ('O_locus', 'O Locus'),
             ('O_type', 'O Type'), ('O_locus_confidence', 'O Confidence'), ('Bla_Carb_acquired', 'Carbapenemases'),
             ('Bla_ESBL_acquired', 'ESBLs'), ('YbST', 'YbST'), ('Yersiniabactin', 'Yersiniabactin'), ('AbST', 'AbST'),
             ('Aerobactin', 'Aerobactin'), ('SmST', 'SmST'), ('Salmochelin', 'Salmochelin'), ('RmST', 'RmST'),
             ('RmpADC', 'RmpADC'), ('rmpA2', 'rmpA2'), ('rmpA', 'rmpA'), ('rmpD', 'rmpD'), ('rmpC', 'rmpC')],
    'kosc': [('species', 'Species'), ('ST', 'ST'), ('YbST', 'YbST'), ('Yersiniabactin', 'Yersiniabactin'), ('CbST', 'CbST'),
             ('Colibactin', 'Colibactin'), ('AbST', 'AbST'), ('Aerobactin', 'Aerobactin'), ('SmST', 'SmST'),
             ('Salmochelin', 'Salmochelin'), ('RmST', 'RmST'), ('RmpADC', 'RmpADC'), ('rmpA2', 'rmpA2')],
    'emmtyper': [('emm_type', 'emm Type'), ('emm_cluster', 'emm Cluster')],
    'sistr': [('cgmlst_subspecies', 'Subspecies'), ('serogroup', 'Serogroup'), ('serovar_cgmlst', 'Serovar'),
              ('h1', 'H1 - Phase1 Flagellar Antigen'), ('h2', 'H2 - Phase2 Flagellar Antigen'), ('o_antigen', 'O Antigen'),
              ('qc_status', 'QC')],
    'seroba': [('Serotype', 'Serotype'), ('Genetic_Variant', 'Genetic Variant'), ('Contamination_Status', 'Contamination Status')],
    'meningotype': [('SEROGROUP', 'Serogroup'), ('MLST', 'MLST'), ('ctrA', 'ctrA'), ('PorA', 'PorA'), ('FetA', 'FetA'),
                    ('PorB', 'PorB'), ('fHbp', 'fHbp'), ('NHBA', 'NHBA'), ('NadA', 'NadA'), ('BAST', 'BAST')],
    'elgato': [('ST', 'MLST'), ('flaA', 'flaA'), ('pilE', 'pilE'), ('asd', 'asd'), ('mip', 'mip'), ('mompS', 'mompS'),
               ('proA', 'proA'), ('neuA_neuAH', 'neuA/neuAH')],
}


def raw_table(sid, title, desc, rows, first=('sample',), titles=None, kinds=None, species=None, empty=None, show=None):
    """A summary TSV shown as is, without workflow metadata. show: [(key, title)] shown in that order, the rest hidden."""
    if not rows:
        return section(sid, title, desc, [], [], empty=empty)
    titles, kinds = titles or {}, kinds or {}
    keys = [k for k in rows[0].keys() if k and k not in META_COLS]
    if show:
        titles = {**titles, **dict(show)}
        lead = (['species'] if 'species' in keys else []) + [k for k, _ in show if k in keys and k != 'species']
        keys = lead + [k for k in keys if k not in lead]
    out_rows = []
    for r in rows:
        o = {'sample': r.get('sample', '')}
        if species is not None:
            o['species'] = species.get(r.get('sample'), '')
        for k in keys:
            kind = kinds.get(k, 'text')
            o[k] = (num(r.get(k)) if kind == 'num' else split_list(r.get(k)) if kind == 'list'
                    else genome_id(r.get(k)) if 'closest_genome' in k else text(r.get(k)))
        out_rows.append(o)
    cols = [column('sample', 'Sample')]
    if species is not None and 'species' not in keys:
        cols.append(column('species', 'Species'))
    shown = {k for k, _ in show or []}
    for k in keys:
        kind = kinds.get(k, 'text')
        cols.append(column(k, titles.get(k, title_case(k)), kind,
                           decimals(o[k] for o in out_rows) if kind == 'num' else None,
                           hidden=bool(show) and k not in shown and k != 'species'))
    return section(sid, title, desc, drop_empty(cols, out_rows), out_rows, empty=empty)


def phenotype_profile(sid, title, desc, entries, samples, empty):
    """Antimicrobial x sample profile. entries: (sample, drug, class, 'R'/'S', causes)."""
    calls, classes = {}, {}
    for s, drug, cls, call, causes in entries:
        drug = drug.strip()
        if not drug:
            continue
        classes.setdefault(drug, cls or '-')
        cur = calls.setdefault(drug, {}).get(s)
        if cur and cur['call'] == 'R' and call != 'R':
            continue
        calls[drug][s] = {'call': call, 'causes': causes}
    if not calls:
        return section(sid, title, desc, [], [], empty=empty)
    samples = [s for s in samples if any(s in calls[d] for d in calls)] or sorted({s for d in calls for s in calls[d]})
    any_r = lambda d: any(c['call'] == 'R' for c in calls[d].values())
    order = sorted(calls, key=lambda d: (0 if any_r(d) else 1, classes[d].lower(), d.lower()))
    rows = []
    for d in order:
        row = {'antimicrobial': d, 'class': classes[d]}
        for s in samples:
            row[s] = calls[d].get(s, {'call': '-', 'causes': ''})
        rows.append(row)
    cols = [column('antimicrobial', 'Antimicrobial'), column('class', 'Class')] + \
           [column(s, s, 'badge') for s in samples]
    n_r = sum(1 for d in order if any_r(d))
    return section(sid, title, desc, cols, rows, group='class',
                   note=f'{n_r} of {len(order)} antimicrobials predicted resistant in at least one sample.')


# ── Phenotypic AMR profile: ResFinder/PointFinder calls and AMRFinderPlus hits, labels as the tools give them ──

def top_level_items(s):
    """'a (x, y), b' -> ['a (x, y)', 'b']"""
    items, depth, cur = [], 0, ''
    for ch in s:
        depth += (ch == '(') - (ch == ')')
        if ch == ',' and depth == 0:
            items.append(cur.strip())
            cur = ''
        else:
            cur += ch
    if cur.strip():
        items.append(cur.strip())
    return items


def determinant_key(name):
    """Shared key for one gene or mutation across tools: 'gyrA (p.S83L)', 'gyrA p.S83L', 'gyrA_S83L' -> 'gyra s83l'."""
    s = re.sub(r'[()]', ' ', name.lower()).replace('_', ' ')
    s = re.sub(r'\b[pnr]\.', '', s)
    return ' '.join(s.split())


def parse_background(bg):
    """ResFinder 'Genetic background' -> [(name, is_mutation)]."""
    out = []
    for item in top_level_items(bg or ''):
        name, note = item, ''
        if item.endswith(')'):
            # the final ' (...)' is a note; brackets inside the name stay, as in tet(A)
            depth = 0
            for i in range(len(item) - 1, -1, -1):
                depth += (item[i] == ')') - (item[i] == '(')
                if depth == 0:
                    if i > 0 and item[i - 1] == ' ':
                        name, note = item[:i].strip(), item[i + 1:-1].strip()
                    break
        if re.match(r'^[pnr]\.', note):
            out.append((f'{name} {note}', True))
        elif name:
            out.append((name, False))
    return out


def amr_profile(T, summary, markers):
    species = {r['sample']: text(r.get('species')) for r in summary}
    st = {r['sample']: text(r.get('mlst_st')) for r in summary}
    cluster_of = {(r.get('sample'), text(r.get('contig'))): text(r.get('cluster_id')) for r in markers}

    def where(sample, contig, molecule=''):
        if not contig:
            return '', ''
        cl = cluster_of.get((sample, contig))
        if cl is not None:
            return 'plasmid', cl if cl and cl != 'unknown' else ''
        return (molecule or 'chromosome').lower(), ''

    # ResFinder gene contigs, for location of each cause
    rf_contig = {}
    for r in T('resfinder_genes.tsv'):
        gene = re.sub(r'_\d+(_.*)?$', '', text(r.get('resistance_gene')))
        rf_contig.setdefault((r['sample'], determinant_key(gene)), (text(r.get('contig')), text(r.get('molecule_type'))))

    drugs, classes, calls = [], {}, {}

    def add_call(sample, drug, cls, name, is_mut, src):
        d = drug.strip().lower()
        if not d:
            return
        if d not in classes:
            drugs.append(d)
            classes[d] = cls
        elif cls and not classes[d]:
            classes[d] = cls
        causes = calls.setdefault(sample, {}).setdefault(d, [])
        key = determinant_key(name)
        if any(c['key'] == key for c in causes):
            return
        loc, cl = ('', '') if is_mut else where(sample, *rf_contig.get((sample, key), ('', '')))
        causes.append({'n': name, 'key': key, 'mut': is_mut, 'src': src, 'loc': loc, 'cl': cl})

    pheno = T('resfinder_phenotype.tsv')
    for r in pheno:
        d = text(r.get('antimicrobial')).lower()
        cls = text(r.get('antimicrobial_class')).lower()
        if d and d not in classes:
            drugs.append(d)
            classes[d] = cls
        if text(r.get('wgs_predicted_phenotype')).lower() != 'resistant':
            continue
        for name, is_mut in parse_background(text(r.get('genetic_background'))):
            add_call(r['sample'], d, cls, name, is_mut, 'PointFinder' if is_mut else 'ResFinder')
    for r in T('pointfinder.tsv'):
        name = text(r.get('mutation')) or text(r.get('mutation_id'))
        for d in split_list(r.get('resistance')):
            add_call(r['sample'], d, classes.get(d.lower(), ''), name, True, 'PointFinder')

    hits = {}
    for r in T('amrfinder.tsv'):
        if text(r.get('type')).upper() != 'AMR' or text(r.get('scope')).lower() == 'plus':
            continue
        sub = text(r.get('subtype')).upper()
        symbol = text(r.get('element_symbol'))
        if sub not in ('AMR', 'POINT') or not symbol:
            continue
        contig = text(r.get('contig_id')).split(' ')[0]
        loc, cl = where(r['sample'], contig)
        hits.setdefault(r['sample'], {}).setdefault(symbol, {
            'cls': text(r.get('class')), 'sub': text(r.get('subclass')), 'mut': sub == 'POINT', 'loc': loc, 'cl': cl,
            'method': text(r.get('method')), 'id': num(r.get('pct_identity_to_reference')),
            'cov': num(r.get('pct_coverage_of_reference'))})

    tested = {r['sample'] for r in pheno} | set(calls) | set(hits)
    samples = [s for s in sorted(species, key=lambda s: (species[s].lower(), s)) if species[s] and s in tested]
    if not samples:
        return None
    shown = [d for d in drugs if any(d in calls.get(s, {}) for s in samples)]
    by_class = []
    for d in shown:
        c = classes.get(d, '')
        if c not in by_class:
            by_class.append(c)
    shown = [d for c in by_class for d in shown if classes.get(d, '') == c]
    di = {d: i for i, d in enumerate(shown)}

    gene_info = {}
    for s in samples:
        for sym, h in hits.get(s, {}).items():
            gene_info.setdefault(sym, (h['cls'], h['sub'], h['mut']))
    genes = sorted(gene_info, key=lambda g: (gene_info[g][0].upper(), gene_info[g][1].upper(), gene_info[g][2], g.lower()))
    gi = {g: i for i, g in enumerate(genes)}

    call_rows, hit_rows = [], []
    for si, s in enumerate(samples):
        sample_hits = {determinant_key(g): g for g in hits.get(s, {})}
        drugs_of = {}
        for d, causes in calls.get(s, {}).items():
            if d not in di:
                continue
            out = []
            for c in causes:
                g = sample_hits.get(c['key'])
                if g:
                    drugs_of.setdefault(g, []).append(di[d])
                out.append({**{k: v for k, v in c.items() if k != 'key' and v not in ('', None)}, **({'g': gi[g]} if g else {})})
            call_rows.append([si, di[d], out])
        for g, h in hits.get(s, {}).items():
            hit_rows.append([si, gi[g], {k: v for k, v in (('loc', h['loc']), ('cl', h['cl']), ('method', h['method']),
                                                           ('id', h['id']), ('cov', h['cov']), ('d', sorted(drugs_of.get(g, []))))
                                         if v not in ('', None, [])}])
    return {
        'samples': [{'s': s, 'sp': species[s], 'st': st.get(s, '')} for s in samples],
        'drugs': [{'n': d, 'cls': classes.get(d, '')} for d in shown],
        'genes': [{'n': g, 'cls': gene_info[g][0], 'sub': gene_info[g][1], 'mut': gene_info[g][2]} for g in genes],
        'calls': call_rows, 'hits': hit_rows,
        'has_resfinder': bool(drugs), 'has_amrfinder': bool(hits),
    }


# ── AI interpretation ──

AI_PROMPT_FULL = (
    "You are an expert bacterial genomic-surveillance analyst writing for public-health and\n"
    "hospital infection-prevention staff. You are interpreting an EPIquence report that combines\n"
    "QC, assembly, species identification and typing, antimicrobial resistance, plasmid analysis,\n"
    "and sample-to-sample clustering.\n\n"
    "OUTPUT FORMAT - follow exactly:\n"
    "- Do NOT output an overall report title.\n"
    '- Open with a "### Key Findings" section: 3 to 5 bullets giving the most important run-level takeaways (highest-consequence resistance, any outbreak or transmission signal, notable species, overall data confidence). Then continue with the subsections below.\n'
    '- Use "### " markdown headings for every section.\n'
    '- Under every heading write proper markdown bullets: each bullet starts on its own new line with "- ". Never put a bullet marker mid-paragraph.\n'
    "- SUMMARISE within each subsection. Do NOT produce one bullet per sample; describe patterns across the run and always indicate the sample names in the patterns\n"
    "- Use **bold** for any sample ID you mention (**SAMPLE-04_HL**), species (**Klebsiella pneumoniae**), sequence type (**ST258**), serotype/serovar, resistance class (**carbapenem-resistant**), drug and gene/allele (**bla_KPC-3**, **mgrB**), plasmid replicon/cluster, cluster ID, and QC verdict (**PASS**, **WARN**, **FAIL**).\n"
    '- PLAIN TEXT ONLY - no LaTeX and no math delimiters. Write ">=" and "<=" as plain ASCII, Greek letters as words, and "%" as a bare percent sign.\n\n'
    "Interpret; do not restate table values. Give the biological, clinical, or epidemiological MEANING\n"
    "and the REASONING. Sample suffixes indicate assembly route: _L = ONT long-read, _S = Illumina\n"
    "short-read, _HL = hybrid (long-first), _HS = hybrid (short-first), _A = pre-assembled. Coverage\n"
    "depth and assembly quality (QUAST, BUSCO completeness) gate confidence in downstream calls.\n\n"
    "### Key Findings\n"
    "- The 3 to 5 most important run-level takeaways, most urgent first.\n\n"
    "### Species and Typing\n"
    "- Summarise the species (GTDB taxonomy) and MLST or other typing seen across the run; flag unexpected species, mixed or contaminated calls, or typing that disagrees with the taxonomy.\n\n"
    "### Antimicrobial Resistance\n"
    "- Summarise resistance by drug class, naming causal genes/mutations and whether they are chromosomal or plasmid-borne; explain treatment impact and call out high-consequence phenotypes (carbapenemase, ESBL, colistin); Indicate samples of concern.\n\n"
    "### Plasmids and Mobile Elements\n"
    "- Summarise notable plasmids (replicon, size, predicted mobility) and the resistance or virulence they carry; note plasmids shared across samples as possible horizontal transfer; Indicate samples of concern.\n\n"
    "### Clustering and Outbreak Signals\n"
    "- Interpret the outbreak (clonal) and plasmid-HGT groupings: which samples group together and whether that fits transmission or a shared plasmid rather than clonal spread; state which links are strong versus weak given coverage and assembly.\n\n"
    "### Quality and Confidence\n"
    "- Say which results are trustworthy and which are not, connecting taxonomic purity, coverage depth, and assembly completeness. Do NOT call a sample well covered when depth is high but breadth or genome fraction is low.\n\n"
    "### Recommended Next Steps\n"
    "- Concrete, practical actions for the surveillance team, one bullet each."
)
AI_PROMPT_SHORT = (
    "Write a concise interpretive assessment of this EPIquence bacterial genomic-surveillance report.\n"
    "- Do NOT output a title.\n"
    '- Open with a "### Key Findings" section of 2 to 4 bullets giving the most important run-level takeaways, then brief subsections.\n'
    '- Use "### " headings and markdown bullets ("- " at the start of each new line).\n'
    "- SUMMARISE per subsection; do NOT need to go sample by sample. Name individual samples when its needed.\n"
    "- Use **bold** for any sample ID, species, sequence type, resistance class, drug, gene/mutation, plasmid, cluster ID, and QC verdict you mention.\n"
    '- Plain text only: no LaTeX, no $...$ expressions; write ">=" as plain ASCII.\n'
    "Cover: species and typing; antimicrobial resistance with causal genes and chromosomal-versus-plasmid location and treatment impact; plasmids shared across samples; outbreak and plasmid-HGT clusters and whether they suggest transmission or a shared plasmid; and confidence given coverage, taxonomic purity, and assembly completeness. "
    "Sample suffixes: _L ONT, _S Illumina, _HL/_HS hybrid, _A pre-assembled. Interpret, do not restate table values."
)


def section_markdown(sec, max_rows=400):
    """A report section as a markdown table for the model."""
    cols = [c for c in sec['columns'] if not c['hidden']]
    if not sec['rows'] or not cols:
        return ''

    def cell(c, v):
        if c['kind'] == 'badge':
            return '' if not v or v['call'] in ('-', 'S') else f"R ({v['causes']})" if v['causes'] else 'R'
        if c['kind'] == 'presence':
            return '+' if v else ''
        if c['kind'] == 'clusters':
            return ' | '.join(f"{e['cluster']}: {'; '.join(e['genes'])}" for e in (v or []))
        if c['kind'] == 'segments':
            return ' | '.join(v or [])
        if isinstance(v, list):
            return '; '.join(map(str, v))
        if v is None:
            return ''
        if isinstance(v, float):
            return f'{v:.{c["fmt"] or 0}f}'
        return str(v).replace('|', '/')

    rows = sec['rows']
    if any(c['kind'] == 'badge' for c in cols):     # resistance profiles: keep only resistant rows
        rows = [r for r in rows if any(isinstance(r.get(c['key']), dict) and r[c['key']]['call'] == 'R' for c in cols)]
        if not rows:
            return ''
    lines = ['|' + '|'.join(c['title'] for c in cols) + '|', '|' + '---|' * len(cols)]
    for r in rows[:max_rows]:
        lines.append('|' + '|'.join(cell(c, r.get(c['key'])) for c in cols) + '|')
    if len(rows) > max_rows:
        lines.append(f'({len(rows) - max_rows} more rows not shown)')
    return '\n'.join(lines)


def ai_context(run, sections, char_budget):
    """Report content in MultiQC's AI prompt layout, trimmed to the budget."""
    head = (f"EPIquence run {run['id']}: {run['description']}\nGroup: {run['group_id']} {run['group_description']}\n"
            f"Started: {run['timestamp']}\n")
    parts, used = [head], len(head)
    for sec in sections:
        table = section_markdown(sec)
        if not table:
            continue
        block = '\n----------------------\n\n' + f"Section: {sec['title']}\n"
        if sec.get('desc'):
            block += f"Section description: {sec['desc']}\n"
        block += '\n' + table + '\n'
        if used + len(block) > char_budget:
            block = block[:max(0, char_budget - used)].rsplit('\n', 1)[0] + '\n(table truncated to fit the model context)\n'
        parts.append(block)
        used += len(block)
        if used >= char_budget:
            break
    return ''.join(parts)


def ask_model(endpoint, model, prompt, timeout):
    body = json.dumps({'model': model, 'temperature': 0.0, 'stream': False,
                       'messages': [{'role': 'user', 'content': prompt}]}).encode()
    req = urllib.request.Request(endpoint, data=body, method='POST', headers={
        'Content-Type': 'application/json',
        # required by the API, ignored by Ollama
        'Authorization': f"Bearer {os.environ.get('OPENAI_API_KEY', 'ollama')}",
    })
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode('utf-8'))
    return data['choices'][0]['message']['content']


def strip_latex(s):
    """Replace LaTeX the model sometimes writes."""
    for pat, rep in [(r'\$\\ge(q)?\$', '>='), (r'\$\\le(q)?\$', '<='), (r'\$\\approx\$', '~'),
                     (r'\$\\times\$', 'x'), (r'\$\\alpha\$', 'alpha'), (r'\$\\beta\$', 'beta'),
                     (r'\$\\gamma\$', 'gamma'), (r'\$\\mu\$', 'u'), (r'\\ge\b', '>='), (r'\\le\b', '<='),
                     (r'\\%', '%'), (r'\\_', '_')]:
        s = re.sub(pat, rep, s)
    return re.sub(r'\$([^$<>]{1,40}?)\$', r'\1', s)


def markdown_to_html(md):
    """Headings, bullets, bold and paragraphs only."""
    md = re.sub(r'<think>.*?</think>', '', md, flags=re.S)        # reasoning models' scratchpad
    out, in_list, para = [], False, []

    def inline(t):
        t = html.escape(t)
        t = re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', t)
        return re.sub(r'(?<![*\w])\*(?!\s)(.+?)(?<!\s)\*(?![*\w])', r'<i>\1</i>', t)

    def flush_para():
        if para:
            out.append('<p>' + inline(' '.join(para)) + '</p>')
            para.clear()

    for raw in strip_latex(md).splitlines():
        line = raw.rstrip()
        m_h = re.match(r'^\s*#{1,6}\s+(.*)$', line)
        m_li = re.match(r'^\s*(?:[-*•]|\d+[.)])\s+(.*)$', line)
        if m_h:
            flush_para()
            if in_list:
                out.append('</ul>'); in_list = False
            out.append('<h4>' + inline(m_h.group(1).strip('# ')) + '</h4>')
        elif m_li:
            flush_para()
            if not in_list:
                out.append('<ul>'); in_list = True
            out.append('<li>' + inline(m_li.group(1)) + '</li>')
        elif not line.strip():
            flush_para()
            if in_list:
                out.append('</ul>'); in_list = False
        else:
            if in_list:
                out.append('</ul>'); in_list = False
            para.append(line.strip())
    flush_para()
    if in_list:
        out.append('</ul>')
    return '\n'.join(out)


def run_ai(args, run, sections):
    """One request, as MultiQC did: full prompt if ai_summary_full, else short."""
    if not (args.ai_summary or args.ai_summary_full):
        return None
    if not args.ai_endpoint or not args.ai_model:
        print('WARN: AI summary requested but ai_endpoint or ai_model is not set; skipped', file=sys.stderr)
        return None
    prompt = AI_PROMPT_FULL if args.ai_summary_full else AI_PROMPT_SHORT
    # ~3.5 chars per token, leaving room for the answer
    budget = max(4000, int(args.ai_context_window * 3.5 * 0.6) - len(prompt))
    content = ai_context(run, sections, budget)
    kind = 'full' if args.ai_summary_full else 'short'
    try:
        answer = ask_model(args.ai_endpoint, args.ai_model, prompt + '\n\n' + content, args.ai_timeout)
    except (urllib.error.URLError, OSError, ValueError, KeyError, IndexError) as e:
        print(f'WARN: AI summary failed (is {args.ai_endpoint} reachable?): {e}', file=sys.stderr)
        return None
    print(f'AI {kind} summary generated with {args.ai_model}', file=sys.stderr)
    return {'model': args.ai_model, 'kind': kind, 'html': markdown_to_html(answer)}


# ── Outbreak and HGT data ──

def read_json(path):
    if not os.path.isfile(path):
        return None
    try:
        with open(path, encoding='utf-8') as f:
            return json.load(f)
    except (OSError, ValueError) as e:
        print(f'WARN: cannot read {path}: {e}', file=sys.stderr)
        return None


def outbreak_data(folder):
    data = read_json(os.path.join(folder, 'outbreak_report_data.json')) if folder else None
    return (data or {}).get('clusters', [])


def hgt_data(folder):
    order = {'HL': 0, 'HS': 1, 'L': 2, 'S': 3, 'A': 4}
    out = []
    for path in glob.glob(os.path.join(folder, 'plasmid_hgt_*_report_data.json')) if folder else []:
        d = read_json(path)
        if d:
            out.append(d)
    return sorted(out, key=lambda d: (order.get(d.get('asm_type'), 9), d.get('asm_type', '')))


def outbreak_context(clusters):
    """For the AI context only."""
    rows = []
    for c in clusters:
        m = (c.get('snp') or {}).get('matrix') or []
        pairs = [m[i][j] for i in range(len(m)) for j in range(i + 1, len(m))]
        rows.append({'cluster': c['id'], 'species': c.get('species', ''), 'mlst': c.get('mlst', []),
                     'samples': c.get('samples', []),
                     'snp_range': f'{min(pairs)}-{max(pairs)}' if pairs else ''})
    return section('outbreak', 'Clonal Outbreak Detection',
                   'Clusters of closely related isolates of the same species, with pairwise SNP distances.',
                   [column('cluster', 'Cluster'), column('species', 'Species'), column('mlst', 'MLST', 'list'),
                    column('samples', 'Samples', 'list'), column('snp_range', 'Pairwise SNPs (min-max)')], rows)


def hgt_context(hgt):
    """For the AI context only."""
    rows = [{'cluster': c['id'], 'mob_ids': c.get('mob_ids', []), 'species': c.get('species', []),
             'samples': c.get('samples', []), 'genes': c.get('genes', [])}
            for d in hgt for c in d.get('clusters', [])]
    return section('hgt', 'Plasmid HGT Detection',
                   'Plasmid-level horizontal gene transfer detection based on Mash distance clustering and phylogenetic analysis',
                   [column('cluster', 'Cluster'), column('mob_ids', 'Plasmid clusters', 'list'), column('species', 'Species', 'list'),
                    column('samples', 'Samples', 'list'), column('genes', 'Resistance genes', 'list')], rows)


# ── Main ──

def main():
    ap = argparse.ArgumentParser(description='Build the EPIquence run report')
    ap.add_argument('--tables', required=True, help='Folder with the run summary TSVs')
    ap.add_argument('--outbreak', default='', help='Folder with outbreak_report_data.json')
    ap.add_argument('--hgt', default='', help='Folder with plasmid_hgt_<type>_report_data.json files')
    ap.add_argument('--outbreak-enabled', action='store_true')
    ap.add_argument('--hgt-enabled', action='store_true')
    ap.add_argument('--profile', default='')
    ap.add_argument('--taxonomy-tool', default='')
    ap.add_argument('--pipeline-version', default='')
    ap.add_argument('--nextflow-version', default='')
    ap.add_argument('--run-started', default='', help='Run start, already in the report time zone with its label')
    ap.add_argument('--ai-summary', action='store_true', help='Add an AI interpretation (short prompt)')
    ap.add_argument('--ai-summary-full', action='store_true', help='Use the detailed prompt for the AI interpretation')
    ap.add_argument('--ai-model', default='')
    ap.add_argument('--ai-endpoint', default='', help='OpenAI-compatible chat completions URL')
    ap.add_argument('--ai-context-window', type=int, default=131072)
    ap.add_argument('--ai-timeout', type=int, default=900, help='Seconds to wait for the AI answer')
    ap.add_argument('--output', default='epiquence_run_report.html')
    args = ap.parse_args()

    T = lambda name: read_tsv(os.path.join(args.tables, name))
    summary = T('isolate_summary.tsv')
    species = {r['sample']: text(r.get('species')) for r in summary}
    assembled = sorted(s for s, sp in species.items() if sp) or sorted(species)
    first = summary[0] if summary else {}
    run = {
        'id': text(first.get('workflow_id')), 'description': text(first.get('workflow_description')),
        'group_id': text(first.get('group_id')), 'group_description': text(first.get('group_description')),
        'timestamp': args.run_started or text(first.get('workflow_timestamp')), 'profile': args.profile,
        'taxonomy_tool': {'gtdbtk': 'GTDB-Tk', 'sylph': 'sylph', 'both': 'GTDB-Tk and sylph'}.get(
            args.taxonomy_tool.lower(), args.taxonomy_tool),
        'pipeline_version': args.pipeline_version, 'nextflow_version': args.nextflow_version,
        'generated': dt.datetime.now().astimezone().strftime('%Y-%m-%d %H:%M %Z').strip(), 'isolates': len(assembled),
    }

    markers = T('plasmid_resistance_markers.tsv')
    sections = [isolate_summary_section(summary, plasmid_genes_by_cluster(markers))]

    sections.append(plasmid_cluster_table(markers, species))

    mlst = raw_table(
        'typing-mlst', 'Multilocus Sequence Typing',
        'Multi-Locus Sequence Typing results showing scheme, sequence type, and individual allele values.',
        T('mlst.tsv'), species=species, titles={'scheme': 'Scheme', 'st': 'ST', **{f'locus_{i}': f'Locus {i}' for i in range(1, 11)}},
        empty='No MLST results.')
    for c in mlst['columns']:
        if c['key'] == 'st':
            c.update(tag='st', tag_by='scheme')
    mlst['typing'] = True
    sections.append(mlst)
    # Klebsiella split into its two species complexes
    kpsc = ('pneumoniae', 'quasipneumoniae', 'variicola', 'quasivariicola', 'africana')
    kleb = T('kleborate.tsv')
    in_kpsc = lambda r: any(k in species.get(r.get('sample'), '').lower() for k in kpsc)
    typing = [
        ('ectyper', T('ectyper.tsv'), 'Escherichia coli Typing',
         'Serotyping, pathotyping and Shiga toxin subtyping for E. coli isolates.', TYPING_COLS['ectyper']),
        ('kleborate-kpsc', [r for r in kleb if in_kpsc(r)], 'Klebsiella pneumoniae Species Complex Typing',
         'KPSC serotyping, virulence and resistance scoring.', TYPING_COLS['kpsc']),
        ('kleborate-kosc', [r for r in kleb if not in_kpsc(r)], 'Klebsiella oxytoca Species Complex Typing',
         'KOSC virulence typing.', TYPING_COLS['kosc']),
        ('emmtyper', T('emmtyper.tsv'), 'Streptococcus pyogenes emm Typing', 'Typing and clustering for S. pyogenes isolates.',
         TYPING_COLS['emmtyper']),
        ('sistr', T('sistr.tsv'), 'Salmonella Serovar Prediction',
         'cgMLST-based serovar and antigen prediction for Salmonella enterica isolates.', TYPING_COLS['sistr']),
        ('seroba', T('seroba.tsv'), 'Streptococcus pneumoniae Serotyping', 'Capsular serotype prediction for S. pneumoniae.',
         TYPING_COLS['seroba']),
        ('meningotype', T('meningotype.tsv'), 'Neisseria meningitidis Typing',
         'Serogroup and fine typing (PorA, FetA, MLST, Bexsero antigens) for N. meningitidis.', TYPING_COLS['meningotype']),
        ('elgato', T('elgato.tsv'), 'Legionella pneumophila Sequence Typing', 'Sequence-based typing (SBT) for L. pneumophila.',
         TYPING_COLS['elgato']),
    ]
    for tool, rows, title, desc, show in typing:
        if rows:
            sec = raw_table(f'typing-{tool}', title, desc, rows, species=species if 'species' not in rows[0] else None, show=show)
            sec['typing'] = True
            sections.append(sec)

    outbreak = outbreak_data(args.outbreak) if args.outbreak_enabled else None
    hgt = hgt_data(args.hgt) if args.hgt_enabled else None

    # Same sections, names and order as the earlier report, incl. results not shown as tables
    pheno = []
    for r in T('resfinder_phenotype.tsv'):
        genes = re.sub(r'\s+\((?:[^()]|\([^()]*\))*\)', '', text(r.get('genetic_background'))).strip(' ,')
        resistant = text(r.get('wgs_predicted_phenotype')).lower() == 'resistant' and bool(genes)
        pheno.append((r['sample'], text(r.get('antimicrobial')).capitalize(), text(r.get('antimicrobial_class')).capitalize(),
                      'R' if resistant else 'S', genes))
    pm = [(r['sample'], drug.capitalize(), '', 'R', text(r.get('mutation')) or text(r.get('mutation_id')))
          for r in T('pointfinder.tsv') for drug in split_list(r.get('resistance'))]
    iso = sections[0]
    by_sample = lambda key, title, desc: section(key, title, desc, [column('sample', 'Sample'), column('v', 'Detected', 'list')],
                                                [{'sample': r['sample'], 'v': r.get(key) or []} for r in iso['rows'] if r.get(key)])
    qc_rows = [{k: r.get(k) for k in ('sample', 'total_reads_k', 'filtered_reads_k', 'pct_reads_passed',
                                      'pct_ge_20x', 'pct_ge_30x', 'pct_ge_50x', 'pct_ge_100x')} for r in iso['rows']]
    context = [
        dict(iso, desc='Combined statistics from all pipeline modules'),
        next(x for x in sections if x['id'] == 'typing-mlst'),
        raw_table('taxonomy', 'Taxonomic Classification', 'Taxonomic classification with closest genome reference and ANI values',
                  T('taxonomy.tsv'), kinds={'ani': 'num', 'af': 'num'}),
        sections[1],
        raw_table('chromosome-markers', 'Chromosome Resistance Markers', 'Resistance genes located on chromosomal contigs',
                  T('chromosomal_resistance_markers.tsv'),
                  kinds={'size': 'num', 'num_resistance_genes': 'num', 'resistance_genes': 'list'}),
        phenotype_profile('amr-acquired', 'Phenotypic AMR Profile based on Acquired Genes by Sample',
                          'Predicted resistance phenotype attributable to acquired resistance genes.', pheno, assembled, ''),
        phenotype_profile('amr-mutations', 'Phenotypic AMR Profile based on Point Mutations by Sample',
                          'Predicted resistance phenotype attributable to chromosomal point mutations.', pm, assembled, ''),
        by_sample('chromosomal_amr_gene_list', 'Chromosomal AMR Gene Profile by Sample',
                  'Acquired AMR genes located on chromosomal contigs.'),
        section('plasmid-gene-profile', 'Plasmid AMR Gene Profile by Sample', 'Acquired AMR genes located on plasmid contigs.',
                [column('sample', 'Sample'), column('plasmid_amr', 'Detected', 'clusters')],
                [{'sample': r['sample'], 'plasmid_amr': r['plasmid_amr']} for r in iso['rows'] if r.get('plasmid_amr')]),
        by_sample('point_mutation_list', 'AMR Point Mutation Profile by Sample', 'Resistance-conferring point mutations.'),
    ] + [x for x in sections if x.get('typing') and x['id'] != 'typing-mlst']
    if outbreak:
        context.append(outbreak_context(outbreak))
    if hgt:
        context.append(hgt_context(hgt))
    context += [
        section('read-filtering', 'Read Filtering Summary', 'Number of reads before and after quality filtering',
                [column('sample', 'Sample'), column('total_reads_k', 'Total Reads (K)', 'num', 1),
                 column('filtered_reads_k', 'Filtered Reads (K)', 'num', 1), column('pct_reads_passed', '% Reads Passed', 'num', 1)],
                qc_rows),
        section('coverage', 'Cumulative Coverage Distribution', 'Proportion of bases covered at a given depth or higher',
                [column('sample', 'Sample')] + [column(f'pct_ge_{d}x', f'>={d}x (%)', 'num', 1) for d in (20, 30, 50, 100)],
                qc_rows),
    ]
    ai = run_ai(args, run, context)

    data = {'run': run, 'sections': sections, 'ai': ai, 'outbreak': outbreak, 'hgt': hgt,
            'amr': amr_profile(T, summary, markers)}

    def read(name):
        with open(os.path.join(TEMPLATE_DIR, name), encoding='utf-8') as f:
            return f.read()

    def lib(name, content):
        # stored as text: the page and the comparison maps share one copy
        return f'<script type="text/plain" id="lib-{name}">' + content.replace('</script', '<\\/script') + '</script>'

    has_maps = any(c.get('maps') for d in (hgt or []) for c in d.get('clusters', []))
    libs = [lib('d3', read('vendor/d3.min.js'))]
    if has_maps:
        libs += [lib('cgview', read('vendor/cgview.min.js')), lib('cgview-css', read('vendor/cgview.css'))]
    vendor = '\n'.join(read(os.path.join('vendor', n)) for n in ('htl.min.js', 'inputs.min.js'))
    payload = json.dumps(data, ensure_ascii=False, separators=(',', ':')).replace('</', '<\\/')
    title = f"EPIquence run {run['id']}" if run['id'] else 'EPIquence run report'
    page = (read('report.html')
            .replace('%%TITLE%%', html.escape(title))
            .replace('%%LOGO%%', read('logo.svg'))
            .replace('%%CSS%%', read('../matrix/epiq_matrix.css') + read('report.css'))
            .replace('%%LIBS%%', '\n'.join(libs))
            .replace('%%VENDOR%%', vendor.replace('</script', '<\\/script'))
            .replace('%%APP%%', (read('../matrix/epiq_matrix.js') + '\n' + read('report.js')).replace('</script', '<\\/script'))
            .replace('%%DATA%%', payload))
    with open(args.output, 'w', encoding='utf-8') as f:
        f.write(page)
    shown = sum(1 for s in sections if s['rows'])
    extras = []
    if outbreak:
        extras.append(f'{len(outbreak)} outbreak clusters')
    if hgt:
        extras.append(f"{sum(len(d.get('clusters', [])) for d in hgt)} HGT clusters")
    if ai:
        extras.append('AI summary')
    print(f"Run report written to {args.output}: {run['isolates']} isolates, {shown} tables"
          f"{''.join(', ' + e for e in extras)}", file=sys.stderr)


if __name__ == '__main__':
    main()
