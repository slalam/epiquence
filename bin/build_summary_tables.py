#!/usr/bin/env python3
"""Build the run-level summary tables under results/summaries/ from the per-sample outputs.
They feed the results database, surveillance, outbreak tree labels and the plasmid HGT views.
"""
import argparse, os, csv, re, sys, json
from datetime import datetime
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from epiquence_lib.names import contig_token


def local_stamp(value):
    """Nextflow's workflow.start ('2026-11-20T14:14:03.392Z') -> '2026-11-20 08:14:03' in the task's zone."""
    v = re.sub(r'(\.\d{6})\d+', r'\1', str(value or '').strip()).replace('Z', '+00:00')
    try:
        d = datetime.fromisoformat(v)
    except ValueError:
        return str(value or '')
    return (d.astimezone() if d.tzinfo else d).strftime('%Y-%m-%d %H:%M:%S')


def parse_tsv_dir(directory, suffix, callback):
    """Parse all TSV files matching suffix in a directory."""
    if not os.path.exists(directory):
        return
    for f in os.listdir(directory):
        if f.endswith(suffix):
            with open(f'{directory}/{f}', 'r') as fh:
                for row in csv.DictReader(fh, delimiter='\t'):
                    callback(row)

def write_versions(filepath, versions):
    """Write software versions TSV file."""
    with open(filepath, 'w') as f:
        f.write("Software\tVersion\n")
        for sw, ver in versions.items():
            f.write(f"{sw}\t{ver}\n")

AMRFINDER_SUBTYPE_AMR = 'AMR'
AMRFINDER_SUBTYPE_POINT = 'POINT'
# Scope: 'core' is NCBI's curated set, 'plus' adds efflux pumps and stress response
AMRFINDER_SCOPE_PLUS = 'plus'


def read_amrfinder_files(amrfinder_path):
    """Read every staged AMRFinderPlus TSV."""
    gene_hits = {}
    point_hits = {}
    all_rows = {}
    if not os.path.exists(amrfinder_path):
        return gene_hits, point_hits, all_rows

    for fn in sorted(os.listdir(amrfinder_path)):
        if not fn.endswith('_amrfinder.tsv'):
            continue
        sample_name = fn[:-len('_amrfinder.tsv')]
        path = os.path.join(amrfinder_path, fn)
        gene_hits[sample_name] = defaultdict(list)
        point_hits[sample_name] = defaultdict(list)
        all_rows[sample_name] = []
        with open(path, newline='') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                # all_rows is the database export and stays unfiltered.
                all_rows[sample_name].append(row)
                if (row.get('Scope') or '').strip().lower() == AMRFINDER_SCOPE_PLUS:
                    continue
                symbol = (row.get('Element symbol') or '').strip()
                contig = (row.get('Contig id') or '').strip().split()[0] if row.get('Contig id') else ''
                if not symbol or not contig:
                    continue
                subtype = (row.get('Subtype') or '').strip().upper()
                if subtype == AMRFINDER_SUBTYPE_AMR:
                    # One row per hit, so the same symbol can repeat on a contig.
                    if symbol not in gene_hits[sample_name][contig]:
                        gene_hits[sample_name][contig].append(symbol)
                elif subtype == AMRFINDER_SUBTYPE_POINT:
                    if symbol not in point_hits[sample_name][contig]:
                        point_hits[sample_name][contig].append(symbol)
    return gene_hits, point_hits, all_rows


RESFINDER_COLUMNS = ('Antimicrobial', 'Class', 'WGS-predicted phenotype', 'Match',
                     'Genetic background')
RESFINDER_EXCLUDED_CLASSES = {'under_development'}


def read_resfinder_pheno(pheno_path):
    """Read every staged ResFinder pheno_table.txt."""
    results = {}
    if not os.path.exists(pheno_path):
        return results

    for fn in sorted(os.listdir(pheno_path)):
        if not fn.endswith('_pheno_table.txt'):
            continue
        sample_name = fn[:-len('_pheno_table.txt')]
        rows = []
        with open(os.path.join(pheno_path, fn)) as f:
            for line in f:
                line = line.rstrip('\n')
                if not line.strip() or line.startswith('#'):
                    continue
                parts = line.split('\t')
                rows.append({c: (parts[i].strip() if i < len(parts) else '')
                             for i, c in enumerate(RESFINDER_COLUMNS)})
        results[sample_name] = rows
    return results


def merge_preserving_order(primary, secondary):
    """Union two gene/mutation lists, primary first, de-duplicated case-insensitively."""
    merged, seen = [], set()
    for value in list(primary) + list(secondary):
        text = (value or '').strip()
        if not text or text == '-':
            continue
        key = text.lower()
        if key not in seen:
            seen.add(key)
            merged.append(text)
    return merged


def split_list_field(value):
    """'a; b, c' -> ['a', 'b', 'c']."""
    text = (value or '').strip()
    if not text or text == '-':
        return []
    return [p.strip() for p in re.split(r'[;,]', text) if p.strip()]


def read_resfinder_hits(hits_path):
    """Read every staged ResFinder_results_tab.txt."""
    by_contig, raw = {}, {}
    if not os.path.exists(hits_path):
        return by_contig, raw
    for fn in sorted(os.listdir(hits_path)):
        if not fn.endswith('_resfinder_hits.txt'):
            continue
        sample_name = fn[:-len('_resfinder_hits.txt')]
        by_contig[sample_name] = defaultdict(list)
        raw[sample_name] = []
        with open(os.path.join(hits_path, fn), newline='') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                raw[sample_name].append(row)
                gene = (row.get('Resistance gene') or '').strip()
                contig_full = (row.get('Contig') or '').strip()
                contig = contig_full.split()[0] if contig_full else ''
                if gene and contig and gene not in by_contig[sample_name][contig]:
                    by_contig[sample_name][contig].append(gene)
    return by_contig, raw


def parse_genetic_background(value):
    """Pull the gene names out of a ResFinder "Genetic background" cell."""
    genes = []
    for entry in (value or '').split(','):
        entry = entry.strip()
        if not entry:
            continue
        gene = entry.rsplit(' (', 1)[0].strip() if ' (' in entry else entry
        if gene and gene not in genes:
            genes.append(gene)
    return '; '.join(genes)


POINTFINDER_COLUMNS = ('Mutation', 'Nucleotide change', 'Amino acid change',
                       'Resistance', 'PMID')


def format_point_mutation(mutation):
    """``gyrA p.S91F`` -> ``gyrA_S91F``."""
    m = re.match(r'^\s*(\S+)\s+(?:[a-z]\.)?(\S+)\s*$', str(mutation or ''))
    if m:
        return f"{m.group(1)}_{m.group(2)}"
    return str(mutation or '').strip()


def read_pointfinder(pointfinder_path):
    """Read every staged PointFinder_results.txt."""
    results = {}
    if not os.path.exists(pointfinder_path):
        return results
    for fn in sorted(os.listdir(pointfinder_path)):
        if not fn.endswith('_pointfinder.txt'):
            continue
        sample_name = fn[:-len('_pointfinder.txt')]
        rows = []
        with open(os.path.join(pointfinder_path, fn)) as f:
            header = f.readline().rstrip('\n').split('\t')
            for line in f:
                if not line.strip():
                    continue
                parts = line.rstrip('\n').split('\t')
                rows.append({c: (parts[i].strip() if i < len(parts) else '')
                             for i, c in enumerate(header or POINTFINDER_COLUMNS)})
        results[sample_name] = rows
    return results


def resfinder_reportable(row):
    """Exclude unnameable drugs and not-yet-validated classes from the report."""
    drug = row.get('Antimicrobial', '').strip().lower()
    cls = row.get('Class', '').strip().lower()
    if not drug or drug.startswith('unknown'):
        return False
    return cls not in RESFINDER_EXCLUDED_CLASSES


def build_resistance_marker_tables(amrfinder_path, mob_dirs_path):
    """Build plasmid and chromosome resistance marker tables by joining AMRFinderPlus hits with
    MOB-recon contig reports and mobtyper results."""
    plasmid_markers = {}
    chromo_markers = {}

    gene_hits, point_hits, amrfinder_rows = read_amrfinder_files(amrfinder_path)

    if not os.path.exists(mob_dirs_path):
        return plasmid_markers, chromo_markers, {}, gene_hits, point_hits, {}, amrfinder_rows

    # Per-sample: contig_id -> {molecule_type, cluster_id} from contig_report.txt
    sample_contig_map = {}
    # Per-sample: cluster_id -> plasmid metadata from mobtyper_results.txt
    sample_mobtyper = {}

    for d in os.listdir(mob_dirs_path):
        mob_dir = f"{mob_dirs_path}/{d}"
        if not os.path.isdir(mob_dir):
            continue
        sample_name = d.replace('_mob_recon', '')

        # Parse contig_report.txt - extract first word of contig_id, molecule_type, cluster_id
        contig_report = f"{mob_dir}/contig_report.txt"
        if os.path.exists(contig_report):
            sample_contig_map[sample_name] = {}
            with open(contig_report, 'r') as f:
                for row in csv.DictReader(f, delimiter='\t'):
                    cid_full = row.get('contig_id', '').strip()
                    cid = cid_full.split()[0] if cid_full else ''
                    if not cid:
                        continue
                    # Parse circularity from FASTA header: Unicycler (S/HS): circular=true.
                    cid_lower = cid_full.lower()
                    is_circular = ('circular=true' in cid_lower
                                   or 'circular=y' in cid_lower
                                   or 'rotated=true' in cid_lower)
                    circularity = 'circular' if is_circular else 'linear'
                    sample_contig_map[sample_name][cid] = {
                        'molecule_type': row.get('molecule_type', '').strip(),
                        'cluster_id': row.get('primary_cluster_id', '-').strip(),
                        'contig_length': row.get('contig_length', row.get('size', '0')).strip(),
                        'circularity': circularity,
                    }

        # Parse mobtyper_results.txt for per-cluster plasmid metadata
        mobtyper_file = f"{mob_dir}/mobtyper_results.txt"
        if os.path.exists(mobtyper_file):
            sample_mobtyper[sample_name] = {}
            with open(mobtyper_file, 'r') as f:
                for row in csv.DictReader(f, delimiter='\t'):
                    cluster_id = row.get('primary_cluster_id', '-').strip()
                    if not cluster_id or cluster_id == '-':
                        continue
                    sample_mobtyper[sample_name][cluster_id] = {
                        'num_contigs': row.get('num_contigs', '-').strip(),
                        'size': row.get('size', '-').strip(),
                        'secondary_cluster_id': row.get('secondary_cluster_id', '-').strip(),
                        'rep_type': row.get('rep_type(s)', '-').strip(),
                        'relaxase_type': row.get('relaxase_type(s)', '-').strip(),
                        'mpf_type': row.get('mpf_type', '-').strip(),
                        'orit_type': row.get('orit_type(s)', '-').strip(),
                        'predicted_mobility': row.get('predicted_mobility', '-').strip(),
                        'mash_nearest': row.get('mash_nearest_neighbor', '-').strip(),
                    }

    # Join: group by sample, then by cluster_id for plasmids or chromosome
    all_samples = sorted(set(list(sample_contig_map.keys()) + list(gene_hits.keys())))
    for sample_name in all_samples:
        contig_map = sample_contig_map.get(sample_name, {})
        res_contigs = gene_hits.get(sample_name, {})
        mobtyper = sample_mobtyper.get(sample_name, {})

        plasmid_clusters = defaultdict(lambda: {'contigs': [], 'genes': set(), 'circularity': []})
        chromo_genes = defaultdict(list)

        for cid, info in contig_map.items():
            genes = res_contigs.get(cid, [])
            if info['molecule_type'] == 'plasmid':
                cluster = info['cluster_id'] if info['cluster_id'] != '-' else 'unknown'
                plasmid_clusters[cluster]['contigs'].append(cid)
                plasmid_clusters[cluster]['genes'].update(genes)
                plasmid_clusters[cluster]['circularity'].append(info.get('circularity', '-'))
            elif info['molecule_type'] == 'chromosome' and genes:
                chromo_genes[cid] = genes

        # Build plasmid markers rows (metadata from mobtyper_results.txt)
        for cluster_id, cluster_info in sorted(plasmid_clusters.items()):
            row_key = f"{sample_name}:{cluster_id}"
            join_or_dash = lambda s: '; '.join(sorted(s)) if s else '-'
            meta = mobtyper.get(cluster_id, {})

            num_contigs_val = meta.get('num_contigs', str(len(cluster_info['contigs'])))
            try:
                num_contigs_int = int(num_contigs_val)
            except (ValueError, TypeError):
                num_contigs_int = len(cluster_info['contigs'])

            size_val = meta.get('size', '0')
            try:
                size_kb = int(size_val) / 1000.0
            except (ValueError, TypeError):
                size_kb = 0.0

            # Cluster is circular if any contig in the cluster is circular
            cluster_circular = 'circular' if any(c == 'circular' for c in cluster_info['circularity']) else 'linear'

            plasmid_markers[row_key] = {
                'Sample': sample_name,
                'Cluster_ID': cluster_id,
                'Num_Contigs': num_contigs_int,
                'Size_K': size_kb,
                'Circularity': cluster_circular,
                'Secondary_Cluster_ID': meta.get('secondary_cluster_id', '-'),
                'Num_Resistance_Genes': len(cluster_info['genes']),
                'Resistance_Genes': join_or_dash(cluster_info['genes']),
                'Rep_Type': meta.get('rep_type', '-'),
                'Relaxase_Type': meta.get('relaxase_type', '-'),
                'MPF_Type': meta.get('mpf_type', '-'),
                'OriT_Type': meta.get('orit_type', '-'),
                'Predicted_Mobility': meta.get('predicted_mobility', '-'),
                'Closest_Match': meta.get('mash_nearest', '-'),
                'Contigs': '; '.join(sorted(cluster_info['contigs'])),
            }

        # Build chromosome markers rows
        if chromo_genes:
            all_genes = set()
            all_contigs = []
            total_chromo_size = 0
            circularity_statuses = []
            for cid, genes in sorted(chromo_genes.items()):
                all_contigs.append(cid)
                all_genes.update(genes)
                circularity_statuses.append(contig_map.get(cid, {}).get('circularity', '-'))
                try:
                    total_chromo_size += int(contig_map.get(cid, {}).get('contig_length', 0))
                except (ValueError, TypeError):
                    pass
            chromo_circular = 'circular' if any(c == 'circular' for c in circularity_statuses) else 'linear'
            chromo_markers[sample_name] = {
                'Contigs': '; '.join(all_contigs),
                'Size_K': total_chromo_size / 1000.0,
                'Circularity': chromo_circular,
                'Num_Resistance_Genes': len(all_genes),
                'Resistance_Genes': '; '.join(sorted(all_genes)),
            }

    return (plasmid_markers, chromo_markers, sample_contig_map,
            gene_hits, point_hits, sample_mobtyper, amrfinder_rows)


def main():
    parser = argparse.ArgumentParser(description='Build the combined run-level summary TSVs')
    parser.add_argument('--workflow-id', default='')
    parser.add_argument('--workflow-description', default='')
    parser.add_argument('--group-id', default='GP001')
    parser.add_argument('--group-description', default='Healthcare-Associated Infections')
    parser.add_argument('--workflow-timestamp', default='')
    parser.add_argument('--taxonomy-tool', default='gtdbtk', choices=['gtdbtk', 'sylph', 'both'],
                        help='Species engine used for this run (versions, agreement columns)')
    args = parser.parse_args()

    # Generate default workflow_id if not provided
    from datetime import datetime
    if args.workflow_id:
        run_id = args.workflow_id
    else:
        run_id = 'W' + datetime.now().strftime('%m%d%y%H%M%S')

    group_id = args.group_id
    group_desc = args.group_description
    workflow_desc = args.workflow_description
    workflow_timestamp = local_stamp(args.workflow_timestamp) or datetime.now().strftime('%Y-%m-%d %H:%M:%S')

    # ── Data collection ──
    samples = defaultdict(dict)
    mlst_data = {}
    gtdbtk_data = {}
    # 'both' mode: sylph's call per sample, compared against the authoritative GTDB-Tk call.
    sylph_compare = {}
    taxonomy_tool = args.taxonomy_tool
    mob_data = {}

    def parse_quality(row):
        sample = row['Sample']
        try: samples[sample]['Median_Phred'] = float(row.get('Median_Phred', 0))
        except (ValueError, TypeError): samples[sample]['Median_Phred'] = 0.0
        # Pick up filter stats from fastp quality files
        if 'Reads_Before_Filter' in row:
            try:
                samples[sample]['Reads_Before_Filter'] = int(row.get('Reads_Before_Filter', 0))
                samples[sample]['Reads_After_Filter'] = int(row.get('Reads_After_Filter', 0))
                samples[sample]['Reads_After_Filter_K'] = int(row.get('Reads_After_Filter', 0)) / 1000.0
                samples[sample]['Pct_Reads_Passed'] = float(row.get('Pct_Reads_Passed', 0))
            except (ValueError, TypeError):
                pass
        if 'Bases_Before_Filter' in row:
            try:
                samples[sample]['Bases_After_Filter_Mb'] = int(row.get('Bases_After_Filter', 0)) / 1000000.0
                samples[sample]['Pct_Bases_Passed'] = float(row.get('Pct_Bases_Passed', 0))
            except (ValueError, TypeError):
                pass
    parse_tsv_dir('quality', '_quality_summary.tsv', parse_quality)

    # Parse fastplong filter stats
    def parse_filterstats(row):
        sample = row['Sample']
        try:
            samples[sample]['Reads_Before_Filter'] = int(row.get('Reads_Before_Filter', 0))
            samples[sample]['Reads_After_Filter'] = int(row.get('Reads_After_Filter', 0))
            samples[sample]['Reads_After_Filter_K'] = int(row.get('Reads_After_Filter', 0)) / 1000.0
            samples[sample]['Pct_Reads_Passed'] = float(row.get('Pct_Reads_Passed', 0))
        except (ValueError, TypeError):
            pass
        if 'Bases_Before_Filter' in row:
            try:
                samples[sample]['Bases_After_Filter_Mb'] = int(row.get('Bases_After_Filter', 0)) / 1000000.0
                samples[sample]['Pct_Bases_Passed'] = float(row.get('Pct_Bases_Passed', 0))
            except (ValueError, TypeError):
                pass
    parse_tsv_dir('filterstats', '_filterstats_summary.tsv', parse_filterstats)

    def parse_seqkit(row):
        sample = row['Sample']
        samples[sample]['Total_Reads_K'] = int(row.get('Total_Reads', 0)) / 1000.0
        samples[sample]['Total_Bases_Mb'] = int(row.get('Total_Bases', 0)) / 1000000.0
        samples[sample]['Avg_Read_Len'] = float(row.get('Avg_Len', 0))
        samples[sample]['GC_pct'] = float(row.get('GC_pct', 0))
    parse_tsv_dir('seqkit', '_seqkit_summary.tsv', parse_seqkit)

    def parse_coverage(row):
        sample = row['Sample']
        samples[sample]['Mean_Coverage'] = int(float(row.get('Mean_Coverage', 0)))
        samples[sample]['Median_Coverage'] = int(float(row.get('Median_Coverage', 0)))
        for t in [20, 30, 40, 50, 100]:
            samples[sample][f'Pct_ge_{t}x'] = float(row.get(f'Pct_ge_{t}x', 0))
    parse_tsv_dir('coverage', '_coverage_summary.tsv', parse_coverage)

    def parse_mlst(row):
        sample = row['Sample']
        samples[sample]['MLST_Scheme'] = row.get('MLST_Scheme', '-')
        samples[sample]['MLST_ST'] = row.get('MLST_ST', '-')
        mlst_data[sample] = {
            'Scheme': row.get('MLST_Scheme', '-'),
            'ST': row.get('MLST_ST', '-'),
            **{f'Locus_{i}': row.get(f'Locus_{i}', '-') for i in range(1, 8)}
        }
    parse_tsv_dir('mlst', '_mlst_parsed.tsv', parse_mlst)

    def parse_gtdbtk(row):
        sample = row['Sample']
        species = row.get('species', '')
        genus = row.get('genus', '')
        samples[sample]['Isolate_Identity'] = species or genus or row.get('classification', '-')
        samples[sample]['Closest_Genome_Ref'] = row.get('closest_genome_reference', '-')
        samples[sample]['Closest_Genome_ANI'] = row.get('closest_genome_ani', '-')
        samples[sample]['Closest_Genome_AF'] = row.get('closest_genome_af', '-')
        gtdbtk_data[sample] = {
            'Domain': row.get('domain', '-'), 'Phylum': row.get('phylum', '-'),
            'Class': row.get('class', '-'), 'Order': row.get('order', '-'),
            'Family': row.get('family', '-'), 'Genus': row.get('genus', '-'),
            'Species': row.get('species', '-'),
            'Closest_Reference': row.get('closest_genome_reference', '-'),
            'ANI': row.get('closest_genome_ani', '-'),
            'AF': row.get('closest_genome_af', '-'),
            # Absent from GTDB-Tk files; present from parse_sylph.py.
            'Method': row.get('method') or 'gtdbtk',
            'Call': row.get('call_status') or '-',
            'Second_Species': row.get('second_species') or '-',
            'Second_ANI': row.get('second_ani') or '-',
        }
    parse_tsv_dir('gtdbtk', '_gtdbtk_parsed.tsv', parse_gtdbtk)

    def parse_sylph_compare(row):
        sylph_compare[row['Sample']] = {
            'species': row.get('species') or '',
            'genus': row.get('genus') or '',
            'ani': row.get('closest_genome_ani') or '',
            'call': row.get('call_status') or '',
        }
    parse_tsv_dir('gtdbtk', '_sylph_parsed.tsv', parse_sylph_compare)

    def taxonomy_agreement(sample_name):
        """'yes' / 'no' / 'genus only' / '-' for GTDB-Tk vs sylph in 'both' mode."""
        sy = sylph_compare.get(sample_name)
        gt = gtdbtk_data.get(sample_name, {})
        if not sy:
            return '-'
        g_sp = gt.get('Species') if gt.get('Species') not in (None, '', '-') else ''
        if g_sp and sy['species']:
            return 'yes' if g_sp == sy['species'] else 'no'
        g_ge = gt.get('Genus') if gt.get('Genus') not in (None, '', '-') else ''
        if g_ge and sy['genus']:
            return 'genus only' if g_ge == sy['genus'] else 'no'
        return '-'

    def parse_quast(row):
        sample = row['Sample']
        samples[sample]['L50'] = int(row.get('L50', 0))
        samples[sample]['Largest_Contig_Mbp'] = float(row.get('Largest_Contig_Mbp', 0))
        samples[sample]['Num_Contigs'] = int(row.get('Num_Contigs', row.get('L50', 0)))
        samples[sample]['N50_kbp'] = float(row.get('N50_kbp', 0))
        samples[sample]['Total_Length_Mbp'] = float(row.get('Total_Length_Mbp', 0))
    parse_tsv_dir('quast', '_quast_summary.tsv', parse_quast)

    # BUSCO short summaries: short_summary.specific.<lineage>.<sample>.txt
    busco_pct = re.compile(r'C:([\d.]+)%\[S:')
    busco_counts = {
        'BUSCO_Complete': r'Complete BUSCOs \(C\)', 'BUSCO_Single': r'Complete and single-copy BUSCOs \(S\)',
        'BUSCO_Duplicated': r'Complete and duplicated BUSCOs \(D\)', 'BUSCO_Fragmented': r'Fragmented BUSCOs \(F\)',
        'BUSCO_Missing': r'Missing BUSCOs \(M\)', 'BUSCO_Total': r'Total BUSCO groups searched',
    }
    if os.path.isdir('busco'):
        for f in sorted(os.listdir('busco')):
            m_name = re.match(r'short_summary\.specific\.[^.]+\.(.+)\.txt$', f)
            if not m_name:
                continue
            with open(os.path.join('busco', f)) as fh:
                busco_txt = fh.read()
            d = samples[m_name.group(1)]
            m = busco_pct.search(busco_txt)
            if m:
                d['BUSCO_Complete_Pct'] = float(m.group(1))
            for key, label in busco_counts.items():
                m = re.search(r'^\s*(\d+)\s+' + label, busco_txt, re.M)
                if m:
                    d[key] = int(m.group(1))

    def parse_amrfinder(row):
        sample = row['Sample']
        # Core genes only in the AMR_Genes fields that feed isolate_summary.tsv
        samples[sample]['AMR_Genes'] = int(row.get('Num_Core_AMR_Genes', 0))
        samples[sample]['AMR_Gene_List'] = row.get('Core_AMR_Genes', '-')
        samples[sample]['Core_AMR_Genes'] = int(row.get('Num_Core_AMR_Genes', 0))
        samples[sample]['Core_AMR_Gene_List'] = row.get('Core_AMR_Genes', '-')
        samples[sample]['Plus_AMR_Genes'] = int(row.get('Num_Plus_AMR_Genes', 0))
        samples[sample]['Plus_AMR_Gene_List'] = row.get('Plus_AMR_Genes', '-')
        samples[sample]['Point_Mutations'] = int(row.get('Num_Point_Mutations', 0))
        samples[sample]['Point_Mutation_List'] = row.get('Point_Mutations', '-')
    parse_tsv_dir('amrfinder', '_amrfinder_parsed.tsv', parse_amrfinder)

    def parse_resfinder(row):
        sample = row['Sample']
        samples[sample]['Resistant_Antimicrobials'] = int(row.get('Num_Resistant', 0))
        samples[sample]['Resistant_Antimicrobial_List'] = row.get('Resistant_Antimicrobials', '-')
    parse_tsv_dir('resfinder', '_resfinder_parsed.tsv', parse_resfinder)

    def parse_mob(row):
        sample = row['Sample']
        num_plasmid_clusters = int(row.get('Num_Plasmids', 0))
        num_plasmid_contigs = int(row.get('Num_Plasmid_Contigs', 0))
        num_chromosomes = int(row.get('Num_Chromosomes', 0))
        total_size_bp = int(row.get('Total_Plasmid_Size_bp', 0))
        samples[sample]['Plasmid_Clusters'] = num_plasmid_clusters
        samples[sample]['Plasmid_Cluster_List'] = row.get('Primary_Cluster_IDs', '-')
        samples[sample]['Plasmid_Contigs'] = num_plasmid_contigs
        samples[sample]['Chromosomal_Contigs'] = num_chromosomes
        mob_data[sample] = {
            'Num_Plasmid_Clusters': num_plasmid_clusters,
            'Num_Plasmid_Contigs': num_plasmid_contigs,
            'Num_Chromosomal_Contigs': num_chromosomes,
            'Total_Plasmid_Size_K': total_size_bp / 1000.0,
            'Replicon_Types': row.get('Replicon_Types', '-'),
            'Relaxase_Types': row.get('Relaxase_Types', '-'),
            'Mash_Nearest': row.get('Mash_Nearest', '-'),
            'Primary_Cluster_IDs': row.get('Primary_Cluster_IDs', '-'),
            'Secondary_Cluster_IDs': row.get('Secondary_Cluster_IDs', '-')
        }
    parse_tsv_dir('mob', '_mob_parsed.tsv', parse_mob)

    # ── Build resistance marker tables ──
    (plasmid_markers, chromo_markers, sample_contig_map, sample_amr_genes,
     sample_point_mutations, sample_mobtyper, amrfinder_rows) = \
        build_resistance_marker_tables('amrfinder_files', 'mob_dirs')
    resfinder_pheno = read_resfinder_pheno('pheno_files')
    pointfinder_hits = read_pointfinder('pointfinder_files')
    resfinder_by_contig, resfinder_raw = read_resfinder_hits('resfinder_hit_files')

    # ── Merge both AMR callers in the isolate summary, so a gene found by one tool is kept ──
    for sample_name in list(samples.keys()):
        amrfinder_genes = split_list_field(samples[sample_name].get('AMR_Gene_List'))
        resfinder_genes = []
        for row in resfinder_pheno.get(sample_name, []):
            if resfinder_reportable(row):
                resfinder_genes.extend(
                    split_list_field(parse_genetic_background(row.get('Genetic background', ''))))
        merged_genes = merge_preserving_order(amrfinder_genes, resfinder_genes)

        amrfinder_muts = split_list_field(samples[sample_name].get('Point_Mutation_List'))
        pointfinder_muts = [format_point_mutation(r.get('Mutation', ''))
                            for r in pointfinder_hits.get(sample_name, [])]
        merged_muts = merge_preserving_order(amrfinder_muts, pointfinder_muts)

        samples[sample_name]['AMRFinder_Gene_List'] = '; '.join(amrfinder_genes) or '-'
        samples[sample_name]['ResFinder_Gene_List'] = '; '.join(
            merge_preserving_order(resfinder_genes, [])) or '-'
        samples[sample_name]['Merged_AMR_Gene_List'] = '; '.join(merged_genes) or '-'
        samples[sample_name]['Merged_AMR_Genes'] = len(merged_genes)
        samples[sample_name]['Merged_Point_Mutation_List'] = '; '.join(merged_muts) or '-'
        samples[sample_name]['Merged_Point_Mutations'] = len(merged_muts)

    # ── Plasmid HGT metadata TSV: size, resistance genes and species per plasmid ──
    with open('plasmid_hgt_metadata.tsv', 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['plasmid_name', 'size_bp', 'resistance_genes', 'species'])

        # Contig-level rows, with both callers' per-contig genes merged
        for sample_asm, contig_map in sorted(sample_contig_map.items()):
            hits = defaultdict(list)
            for contig, genes in sample_amr_genes.get(sample_asm, {}).items():
                hits[contig].extend(genes)
            known = {g.lower() for genes in sample_amr_genes.get(sample_asm, {}).values()
                     for g in genes}
            for contig, genes in resfinder_by_contig.get(sample_asm, {}).items():
                for gene in genes:
                    if gene.lower() not in known and gene not in hits[contig]:
                        hits[contig].append(gene)
            species_name = samples.get(sample_asm, {}).get('Isolate_Identity', '')
            for contig_id, info in sorted(contig_map.items()):
                if info.get('molecule_type') != 'plasmid':
                    continue
                cluster_id = info.get('cluster_id', '-')
                if not cluster_id or cluster_id == '-':
                    cluster_id = 'unknown'
                token = contig_token(contig_id)
                try:
                    size_bp = int(info.get('contig_length', 0))
                except (ValueError, TypeError):
                    size_bp = 0
                genes = ';'.join(sorted(hits.get(contig_id, [])))
                w.writerow([f"{sample_asm}_plasmid_{cluster_id}_{token}",
                            size_bp, genes, species_name])

        for row_key, pm in plasmid_markers.items():
            # row_key = "SAMPLE-03_HL:AA102" -> plasmid_name = "SAMPLE-03_HL_plasmid_AA102"
            parts = row_key.split(':', 1)
            if len(parts) == 2:
                sample_asm, cluster_id = parts
                plasmid_name = f"{sample_asm}_plasmid_{cluster_id}"
                size_bp = int(pm.get('Size_K', 0) * 1000)
                genes = pm.get('Resistance_Genes', '-')
                if genes == '-':
                    genes = ''
                else:
                    genes = genes.replace('; ', ';')
                species = samples.get(sample_asm, {}).get('Isolate_Identity', '')
                w.writerow([plasmid_name, size_bp, genes, species])

    # ── Write chromosomal AMR TSV for outbreak tree annotation ──
    with open('chromosomal_amr.tsv', 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['Sample', 'Chromosomal_AMR_Genes'])
        for sample_name, cm in sorted(chromo_markers.items()):
            genes = cm.get('Resistance_Genes', '')
            if genes and genes != '-':
                w.writerow([sample_name, genes])

    # ── Store chromosomal and plasmid AMR gene lists in samples dict ──
    for sample_name, cm in chromo_markers.items():
        genes = cm.get('Resistance_Genes', '')
        if genes and genes != '-':
            samples[sample_name]['Chromosomal_AMR_Gene_List'] = genes

    # Aggregate plasmid AMR genes per sample from plasmid_markers
    plasmid_amr_by_sample = defaultdict(set)
    for row_key, pm in plasmid_markers.items():
        parts = row_key.split(':', 1)
        if len(parts) == 2:
            sample_asm = parts[0]
            genes = pm.get('Resistance_Genes', '-')
            if genes and genes != '-':
                for g in genes.replace('; ', ';').split(';'):
                    g = g.strip()
                    if g:
                        plasmid_amr_by_sample[sample_asm].add(g)
    for sample_name, genes in plasmid_amr_by_sample.items():
        samples[sample_name]['Plasmid_AMR_Gene_List'] = '; '.join(sorted(genes))

    # ── Build virulence factor data from VirulenceFinder output ──
    sample_virulence = {}  # sample_name -> list of dicts (full hit details)
    sample_virulence_factors = {}  # sample_name -> sorted unique factor names
    if os.path.exists('virfinder_dirs'):
        for d in sorted(os.listdir('virfinder_dirs')):
            vf_dir = f"virfinder_dirs/{d}"
            results_file = f"{vf_dir}/results_tab.tsv"
            if not os.path.isdir(vf_dir) or not os.path.exists(results_file):
                continue
            sample_name = d.replace('_virulencefinder', '')
            hits = []
            factor_names = []
            with open(results_file) as f:
                reader = csv.DictReader(f, delimiter='\t')
                for row in reader:
                    vf = row.get('Virulence factor', '').strip()
                    if vf:
                        factor_names.append(vf)
                        hits.append({
                            'database': row.get('Database', ''),
                            'virulence_factor': vf,
                            'identity': row.get('Identity', ''),
                            'query_template_length': row.get('Query / Template length', ''),
                            'contig': row.get('Contig', ''),
                            'position': row.get('Position in contig', ''),
                            'protein_function': row.get('Protein function', ''),
                            'accession': row.get('Accession number', ''),
                        })
            sample_virulence[sample_name] = hits
            sample_virulence_factors[sample_name] = sorted(set(factor_names))

    # Store virulence summary in samples dict for isolate_summary.tsv
    for sample_name, factors in sample_virulence_factors.items():
        if sample_name in samples:
            samples[sample_name]['Virulence_Factor_Count'] = len(factors)
            samples[sample_name]['Virulence_Factor_List'] = json.dumps(factors) if factors else '[]'

    # ── Propagate QC values from L->HL, S->HS for hybrid assemblies ──
    qc_fields = ['Total_Reads_K', 'Total_Bases_Mb', 'Avg_Read_Len', 'GC_pct', 'Median_Phred',
                 'Reads_After_Filter_K', 'Pct_Reads_Passed', 'Reads_Before_Filter', 'Reads_After_Filter',
                 'Bases_After_Filter_Mb', 'Pct_Bases_Passed']
    for sample_name in list(samples.keys()):
        # HL gets values from L, HS gets values from S
        if sample_name.endswith('_HL'):
            base = sample_name[:-3] + '_L'
            for field in qc_fields:
                if field not in samples[sample_name] and field in samples.get(base, {}):
                    samples[sample_name][field] = samples[base][field]
        elif sample_name.endswith('_HS'):
            base = sample_name[:-3] + '_S'
            for field in qc_fields:
                if field not in samples[sample_name] and field in samples.get(base, {}):
                    samples[sample_name][field] = samples[base][field]

    # ── Convert ANI/AF to numeric ──
    for sample_name in samples:
        for field in ['Closest_Genome_ANI', 'Closest_Genome_AF']:
            val = samples[sample_name].get(field, '-')
            if val and val != '-':
                try:
                    samples[sample_name][field] = float(val)
                except (ValueError, TypeError):
                    pass


    # ── Species lookup for adding a species column to the typing tables ──
    species_lookup = {}
    import re as _re_sp
    for sample_name, row in gtdbtk_data.items():
        sp = row.get('Species', '')
        if sp and sp != '-':
            # Remove GTDB polyphyletic suffixes (e.g. _A, _B, _C, _D)
            sp = _re_sp.sub(r'_[A-Z]$', '', sp)
            sp = _re_sp.sub(r'_[A-Z] ', ' ', sp)
            species_lookup[sample_name] = sp

    # ── Software versions ──
    versions = {
        'SeqKit': '2.12.0', 'NanoPlot': '1.46.2', 'fastp': '1.0.1',
        'fastplong': '0.4.1', 'Rasusa': '3.0.0', 'Flye': '2.9.6', 'Medaka': '2.0.0',
        'Unicycler': '0.5.1', 'dnaapler': '1.3.0', 'BWA-MEM2': '2.3',
        'Polypolish': '0.6.1', 'minimap2': '2.30', 'samtools': '1.21',
        'mosdepth': '0.3.3', 'QUAST': '5.3.0', 'BUSCO': '6.0.0',
        'MLST': '2.32.2',
        'AMRFinderPlus': '4.2.7-2026-08-07.1', 'ResFinder': '4.7.2',
        'MOB-suite': '3.1.9'
    }
    if taxonomy_tool in ('gtdbtk', 'both'):
        versions['GTDB-Tk'] = '2.6.1'
    if taxonomy_tool in ('sylph', 'both'):
        versions['sylph'] = '1.0.0'
    write_versions('software_versions.tsv', versions)

    # ── Combined Summary TSVs (for database ingestion) ──

    def split_sample(sample_name):
        """Split sample like SAMPLE-04_HL into (SAMPLE-04, HL)."""
        parts = sample_name.rsplit('_', 1)
        if len(parts) == 2 and parts[1] in ('L', 'S', 'HL', 'HS'):
            return parts[0], parts[1]
        return sample_name, ''

    # Which resistance genes sit on which plasmid cluster, per sample.
    _cluster_amr = {}
    for _rk, _row in plasmid_markers.items():
        _sample = _rk.rsplit(':', 1)[0] if ':' in _rk else _row.get('Sample', '')
        _cid = str(_row.get('Cluster_ID', '') or '').strip()
        _genes_raw = str(_row.get('Resistance_Genes', '') or '').strip()
        if not _sample or not _cid or _cid == '-' or not _genes_raw or _genes_raw == '-':
            # Clusters without resistance genes are skipped
            continue
        _genes = [g.strip() for g in _genes_raw.split(';') if g.strip() and g.strip() != '-']
        if not _genes:
            continue
        _cluster_amr.setdefault(_sample, []).append((_cid, _genes))

    cluster_amr_map = {}
    for _sample, _entries in _cluster_amr.items():
        # Most-loaded plasmid first; cluster id breaks ties
        _entries.sort(key=lambda e: (-len(e[1]), e[0]))
        cluster_amr_map[_sample] = '; '.join(
            f"{_cid}:{','.join(_genes)}" for _cid, _genes in _entries)

    # isolate_summary.tsv: one row per isolate, raw values, no units/symbols
    isolate_summary_columns = [
        ('workflow_id', lambda s, d: run_id),
        ('workflow_description', lambda s, d: workflow_desc),
        ('workflow_timestamp', lambda s, d: workflow_timestamp),
        ('group_id', lambda s, d: group_id),
        ('group_description', lambda s, d: group_desc),
        ('sample', lambda s, d: s),
        ('isolate_id', lambda s, d: split_sample(s)[0]),
        ('assembly_type', lambda s, d: split_sample(s)[1]),
        ('species', lambda s, d: d.get('Isolate_Identity', '')),
        ('mlst_scheme', lambda s, d: d.get('MLST_Scheme', '')),
        ('mlst_st', lambda s, d: d.get('MLST_ST', '')),
        # amr_gene_count / amr_gene_list are the MERGED set.
        ('amr_gene_count', lambda s, d: d.get('Merged_AMR_Genes', '')),
        ('amr_gene_list', lambda s, d: d.get('Merged_AMR_Gene_List', '')),
        ('amrfinder_gene_list', lambda s, d: d.get('AMRFinder_Gene_List', '')),
        ('resfinder_gene_list', lambda s, d: d.get('ResFinder_Gene_List', '')),
        # amr_gene_count / amr_gene_list are the core set, like the chromosomal/plasmid splits
        ('amr_plus_gene_count', lambda s, d: d.get('Plus_AMR_Genes', '')),
        ('amr_plus_gene_list', lambda s, d: d.get('Plus_AMR_Gene_List', '')),
        ('chromosomal_amr_gene_list', lambda s, d: d.get('Chromosomal_AMR_Gene_List', '')),
        ('plasmid_amr_gene_list', lambda s, d: d.get('Plasmid_AMR_Gene_List', '')),
        ('plasmid_cluster_count', lambda s, d: d.get('Plasmid_Clusters', '')),
        ('plasmid_cluster_list', lambda s, d: d.get('Plasmid_Cluster_List', '')),
        ('plasmid_cluster_amr', lambda s, d: cluster_amr_map.get(s, '')),
        ('point_mutation_count', lambda s, d: d.get('Merged_Point_Mutations', '')),
        ('point_mutation_list', lambda s, d: d.get('Merged_Point_Mutation_List', '')),
        ('amrfinder_point_mutation_list', lambda s, d: d.get('Point_Mutation_List', '')),
        ('resistant_antimicrobial_count', lambda s, d: d.get('Resistant_Antimicrobials', '')),
        ('resistant_antimicrobial_list', lambda s, d: d.get('Resistant_Antimicrobial_List', '')),
        ('virulence_factor_count', lambda s, d: d.get('Virulence_Factor_Count', '')),
        ('virulence_factor_list', lambda s, d: d.get('Virulence_Factor_List', '')),
        ('median_phred', lambda s, d: d.get('Median_Phred', '')),
        ('mean_coverage', lambda s, d: d.get('Mean_Coverage', '')),
        ('median_coverage', lambda s, d: d.get('Median_Coverage', '')),
        ('total_reads', lambda s, d: int(d.get('Total_Reads_K', 0) * 1000) if d.get('Total_Reads_K') else ''),
        ('total_bases', lambda s, d: int(d.get('Total_Bases_Mb', 0) * 1000000) if d.get('Total_Bases_Mb') else ''),
        ('avg_read_len', lambda s, d: d.get('Avg_Read_Len', '')),
        ('gc_pct', lambda s, d: d.get('GC_pct', '')),
        ('filtered_reads', lambda s, d: d.get('Reads_After_Filter', int(d.get('Reads_After_Filter_K', 0) * 1000) if d.get('Reads_After_Filter_K') else '')),
        ('pct_reads_passed', lambda s, d: d.get('Pct_Reads_Passed', '')),
        ('filtered_bases', lambda s, d: int(d.get('Bases_After_Filter_Mb', 0) * 1000000) if d.get('Bases_After_Filter_Mb') else ''),
        ('pct_bases_passed', lambda s, d: d.get('Pct_Bases_Passed', '')),
        ('pct_ge_20x', lambda s, d: d.get('Pct_ge_20x', '')),
        ('pct_ge_30x', lambda s, d: d.get('Pct_ge_30x', '')),
        ('pct_ge_40x', lambda s, d: d.get('Pct_ge_40x', '')),
        ('pct_ge_50x', lambda s, d: d.get('Pct_ge_50x', '')),
        ('pct_ge_100x', lambda s, d: d.get('Pct_ge_100x', '')),
        ('total_contigs', lambda s, d: d.get('Num_Contigs', '')),
        ('plasmid_contigs', lambda s, d: d.get('Plasmid_Contigs', '')),
        ('chromosomal_contigs', lambda s, d: d.get('Chromosomal_Contigs', '')),
        ('assembly_length_bp', lambda s, d: int(d.get('Total_Length_Mbp', 0) * 1000000) if d.get('Total_Length_Mbp') else ''),
        ('n50_bp', lambda s, d: int(d.get('N50_kbp', 0) * 1000) if d.get('N50_kbp') else ''),
        ('l50', lambda s, d: d.get('L50', '')),
        ('largest_contig_bp', lambda s, d: int(d.get('Largest_Contig_Mbp', 0) * 1000000) if d.get('Largest_Contig_Mbp') else ''),
        ('busco_complete_pct', lambda s, d: d.get('BUSCO_Complete_Pct', '')),
        ('busco_complete', lambda s, d: d.get('BUSCO_Complete', '')),
        ('busco_single', lambda s, d: d.get('BUSCO_Single', '')),
        ('busco_duplicated', lambda s, d: d.get('BUSCO_Duplicated', '')),
        ('busco_fragmented', lambda s, d: d.get('BUSCO_Fragmented', '')),
        ('busco_missing', lambda s, d: d.get('BUSCO_Missing', '')),
        ('busco_total', lambda s, d: d.get('BUSCO_Total', '')),
        ('closest_genome_ref', lambda s, d: d.get('Closest_Genome_Ref', '')),
        ('ani', lambda s, d: d.get('Closest_Genome_ANI', '')),
        ('af', lambda s, d: d.get('Closest_Genome_AF', '')),
    ]
    with open('isolate_summary.tsv', 'w') as f:
        f.write('\t'.join(col[0] for col in isolate_summary_columns) + '\n')
        for sample_name in sorted(samples.keys()):
            data = samples[sample_name]
            vals = []
            for col_name, fn in isolate_summary_columns:
                try:
                    v = fn(sample_name, data)
                    vals.append(str(v) if v != '' and v is not None else '')
                except:
                    vals.append('')
            f.write('\t'.join(vals) + '\n')

    with open('taxonomy.tsv', 'w') as f:
        tax_cols = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description', 'sample', 'isolate_id', 'assembly_type', 'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species', 'closest_reference', 'ani', 'af',
                    'method', 'call_status', 'second_species', 'second_ani', 'sylph_species', 'sylph_ani', 'agreement']
        f.write('\t'.join(tax_cols) + '\n')
        for sample_name in sorted(gtdbtk_data.keys()):
            row = gtdbtk_data[sample_name]
            iso_id, asm_type = split_sample(sample_name)
            vals = [
                run_id, workflow_desc, workflow_timestamp, group_id, group_desc, sample_name, iso_id, asm_type,
                row.get('Domain', ''), row.get('Phylum', ''), row.get('Class', ''),
                row.get('Order', ''), row.get('Family', ''), row.get('Genus', ''),
                row.get('Species', ''), row.get('Closest_Reference', ''),
                str(row.get('ANI', '')), str(row.get('AF', '')),
                row.get('Method', ''),
                row.get('Call', '') if row.get('Call') != '-' else '',
                row.get('Second_Species', '') if row.get('Second_Species') != '-' else '',
                row.get('Second_ANI', '') if row.get('Second_ANI') != '-' else '',
                (sylph_compare.get(sample_name, {}).get('species') or sylph_compare.get(sample_name, {}).get('genus') or ''),
                sylph_compare.get(sample_name, {}).get('ani', ''),
                taxonomy_agreement(sample_name) if taxonomy_tool == 'both' else '',
            ]
            f.write('\t'.join(vals) + '\n')

    with open('mlst.tsv', 'w') as f:
        mlst_cols = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description', 'sample', 'isolate_id', 'assembly_type', 'scheme', 'st'] + [f'locus_{i}' for i in range(1, 8)]
        f.write('\t'.join(mlst_cols) + '\n')
        for sample_name in sorted(mlst_data.keys()):
            row = mlst_data[sample_name]
            iso_id, asm_type = split_sample(sample_name)
            vals = [run_id, workflow_desc, workflow_timestamp, group_id, group_desc, sample_name, iso_id, asm_type, row.get('Scheme', ''), row.get('ST', '')]
            for i in range(1, 8):
                vals.append(row.get(f'Locus_{i}', ''))
            f.write('\t'.join(vals) + '\n')

    # amrfinder.tsv: every AMRFinderPlus hit, unfiltered, one row per hit.
    def db_col(name):
        return (name.strip().lower().replace(' ', '_').replace('%', 'pct')
                .replace('/', '_').replace('-', '_'))

    provenance = ['workflow_id', 'workflow_description', 'workflow_timestamp',
                  'group_id', 'group_description', 'sample', 'isolate_id', 'assembly_type']

    def provenance_values(sample_name):
        iso_id, asm_type = split_sample(sample_name)
        return [run_id, workflow_desc, workflow_timestamp, group_id, group_desc,
                sample_name, iso_id, asm_type]

    amrfinder_cols = None
    with open('amrfinder.tsv', 'w') as f:
        for sample_name in sorted(amrfinder_rows.keys()):
            for row in amrfinder_rows[sample_name]:
                if amrfinder_cols is None:
                    # The file name is the authoritative sample id
                    amrfinder_cols = [c for c in row.keys() if c != 'Name']
                    f.write('\t'.join(provenance + [db_col(c) for c in amrfinder_cols]) + '\n')
                vals = provenance_values(sample_name) + [str(row.get(c, '') or '') for c in amrfinder_cols]
                f.write('\t'.join(vals) + '\n')
        if amrfinder_cols is None:
            f.write('\t'.join(provenance) + '\n')

    # resfinder_phenotype.tsv: every antimicrobial, resistant or not
    with open('resfinder_phenotype.tsv', 'w') as f:
        f.write('\t'.join(provenance + ['antimicrobial', 'antimicrobial_class',
                                        'wgs_predicted_phenotype', 'match',
                                        'genetic_background']) + '\n')
        for sample_name in sorted(resfinder_pheno.keys()):
            for row in resfinder_pheno[sample_name]:
                f.write('\t'.join(provenance_values(sample_name) + [
                    row.get('Antimicrobial', ''),
                    row.get('Class', ''),
                    row.get('WGS-predicted phenotype', ''),
                    row.get('Match', ''),
                    row.get('Genetic background', ''),
                ]) + '\n')

    # resfinder_genes.tsv: ResFinder gene hits with their molecule type
    with open('resfinder_genes.tsv', 'w') as f:
        f.write('\t'.join(provenance + ['resistance_gene', 'identity', 'coverage',
                                        'alignment_length_gene_length',
                                        'position_in_reference', 'contig',
                                        'molecule_type', 'position_in_contig',
                                        'phenotype', 'accession']) + '\n')
        for sample_name in sorted(resfinder_raw.keys()):
            contig_map = sample_contig_map.get(sample_name, {})
            for row in resfinder_raw[sample_name]:
                contig_full = (row.get('Contig') or '').strip()
                contig = contig_full.split()[0] if contig_full else ''
                f.write('\t'.join(provenance_values(sample_name) + [
                    row.get('Resistance gene', ''),
                    row.get('Identity', ''),
                    row.get('Coverage', ''),
                    row.get('Alignment Length/Gene Length', ''),
                    row.get('Position in reference', ''),
                    contig,
                    contig_map.get(contig, {}).get('molecule_type', ''),
                    row.get('Position in contig', ''),
                    row.get('Phenotype', ''),
                    row.get('Accession no.', ''),
                ]) + '\n')

    # pointfinder.tsv: every PointFinder hit, unfiltered.
    with open('pointfinder.tsv', 'w') as f:
        f.write('\t'.join(provenance + ['mutation', 'mutation_id', 'nucleotide_change',
                                        'amino_acid_change', 'resistance', 'pmid']) + '\n')
        for sample_name in sorted(pointfinder_hits.keys()):
            for row in pointfinder_hits[sample_name]:
                f.write('\t'.join(provenance_values(sample_name) + [
                    row.get('Mutation', ''),
                    format_point_mutation(row.get('Mutation', '')),
                    row.get('Nucleotide change', ''),
                    row.get('Amino acid change', ''),
                    row.get('Resistance', ''),
                    row.get('PMID', ''),
                ]) + '\n')

    # point_mutations.tsv: point mutations with their contig and molecule type
    with open('point_mutations.tsv', 'w') as f:
        f.write('\t'.join(provenance + ['mutation', 'contig', 'molecule_type',
                                        'amr_class', 'amr_subclass', 'method',
                                        'pct_identity', 'pct_coverage']) + '\n')
        for sample_name in sorted(amrfinder_rows.keys()):
            contig_map = sample_contig_map.get(sample_name, {})
            for row in amrfinder_rows[sample_name]:
                if (row.get('Subtype') or '').strip().upper() != AMRFINDER_SUBTYPE_POINT:
                    continue
                contig = (row.get('Contig id') or '').strip().split()[0] if row.get('Contig id') else ''
                mol = contig_map.get(contig, {}).get('molecule_type', '')
                f.write('\t'.join(provenance_values(sample_name) + [
                    row.get('Element symbol', ''),
                    contig,
                    mol,
                    row.get('Class', ''),
                    row.get('Subclass', ''),
                    row.get('Method', ''),
                    row.get('% Identity to reference', ''),
                    row.get('% Coverage of reference', ''),
                ]) + '\n')

    # plasmid_resistance_markers.tsv: contig-level with individual contig sizes
    plasmid_res_rows = []
    for sample_name in sorted(set(list(sample_contig_map.keys()) + list(sample_amr_genes.keys()))):
        contig_map = sample_contig_map.get(sample_name, {})
        res_contigs = sample_amr_genes.get(sample_name, {})
        mobtyper = sample_mobtyper.get(sample_name, {})

        for cid, info in sorted(contig_map.items()):
            if info['molecule_type'] != 'plasmid':
                continue
            genes = res_contigs.get(cid, [])
            cluster_id = info['cluster_id'] if info['cluster_id'] != '-' else 'unknown'
            meta = mobtyper.get(cluster_id, {})
            # Use individual contig size, not cluster size
            contig_size = info.get('contig_length', '0')
            iso_id, asm_type = split_sample(sample_name)
            plasmid_res_rows.append({
                'workflow_id': run_id,
                'workflow_description': workflow_desc,
                'workflow_timestamp': workflow_timestamp,
                'group_id': group_id,
                'group_description': group_desc,
                'sample': sample_name,
                'isolate_id': iso_id,
                'assembly_type': asm_type,
                'contig': cid,
                'cluster_id': cluster_id,
                'secondary_cluster_id': meta.get('secondary_cluster_id', '-'),
                'size': contig_size,
                'circularity': info.get('circularity', '-'),
                'num_resistance_genes': len(genes),
                'resistance_genes': '; '.join(sorted(genes)) if genes else '-',
                'rep_type': meta.get('rep_type', '-'),
                'relaxase_type': meta.get('relaxase_type', '-'),
                'mpf_type': meta.get('mpf_type', '-'),
                'orit_type': meta.get('orit_type', '-'),
                'predicted_mobility': meta.get('predicted_mobility', '-'),
                'closest_match': meta.get('mash_nearest', '-'),
            })

    with open('plasmid_resistance_markers.tsv', 'w') as f:
        pr_cols = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description', 'sample', 'isolate_id', 'assembly_type', 'contig', 'cluster_id', 'secondary_cluster_id', 'size', 'circularity', 'num_resistance_genes',
                   'resistance_genes', 'rep_type', 'relaxase_type', 'mpf_type', 'orit_type',
                   'predicted_mobility', 'closest_match']
        f.write('\t'.join(pr_cols) + '\n')
        for row in plasmid_res_rows:
            f.write('\t'.join(str(row.get(c, '')) for c in pr_cols) + '\n')

    # chromosomal_resistance_markers.tsv: contig-level with individual contig sizes
    chromo_res_rows = []
    for sample_name in sorted(set(list(sample_contig_map.keys()) + list(sample_amr_genes.keys()))):
        contig_map = sample_contig_map.get(sample_name, {})
        res_contigs = sample_amr_genes.get(sample_name, {})

        for cid, info in sorted(contig_map.items()):
            if info['molecule_type'] != 'chromosome':
                continue
            genes = res_contigs.get(cid, [])
            if genes:
                contig_size = info.get('contig_length', '0')
                iso_id, asm_type = split_sample(sample_name)
                chromo_res_rows.append({
                    'workflow_id': run_id,
                    'workflow_description': workflow_desc,
                    'workflow_timestamp': workflow_timestamp,
                    'group_id': group_id,
                    'group_description': group_desc,
                    'sample': sample_name,
                    'isolate_id': iso_id,
                    'assembly_type': asm_type,
                    'contig': cid,
                    'size': contig_size,
                    'circularity': info.get('circularity', '-'),
                    'num_resistance_genes': len(genes),
                    'resistance_genes': '; '.join(sorted(genes)),
                })

    with open('chromosomal_resistance_markers.tsv', 'w') as f:
        cr_cols = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description', 'sample', 'isolate_id', 'assembly_type', 'contig', 'size', 'circularity', 'num_resistance_genes', 'resistance_genes']
        f.write('\t'.join(cr_cols) + '\n')
        for row in chromo_res_rows:
            f.write('\t'.join(str(row.get(c, '')) for c in cr_cols) + '\n')

    # virulence_factors.tsv: per-hit detail from VirulenceFinder
    with open('virulence_factors.tsv', 'w') as f:
        vf_cols = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description',
                   'sample', 'isolate_id', 'assembly_type', 'database', 'virulence_factor', 'identity',
                   'query_template_length', 'contig', 'position', 'protein_function', 'accession']
        f.write('\t'.join(vf_cols) + '\n')
        for sample_name, hits in sorted(sample_virulence.items()):
            iso_id, asm_type = split_sample(sample_name)
            for hit in hits:
                vals = [run_id, workflow_desc, workflow_timestamp, group_id, group_desc,
                        sample_name, iso_id, asm_type,
                        hit['database'], hit['virulence_factor'], hit['identity'],
                        hit['query_template_length'], hit['contig'], hit['position'],
                        hit['protein_function'], hit['accession']]
                f.write('\t'.join(str(v) for v in vals) + '\n')

    # ── Species-Based Typing: parse results and write TSVs ──
    from parse_species_typing import (parse_ectyper_dirs, parse_kleborate_dirs, parse_emmtyper_results,
                                       parse_sistr_dirs, parse_seroba_dirs, parse_meningotype_results,
                                       parse_elgato_dirs)

    ectyper_data = parse_ectyper_dirs('ectyper_dirs')
    kleborate_data = parse_kleborate_dirs('kleborate_dirs')
    emmtyper_data = parse_emmtyper_results('emmtyper_files')
    sistr_data = parse_sistr_dirs('sistr_dirs')
    seroba_data = parse_seroba_dirs('seroba_dirs')
    meningotype_data = parse_meningotype_results('meningotype_files')
    elgato_data = parse_elgato_dirs('elgato_dirs')

    # ECTyper TSV. These columns are the header used when no isolate was typed.
    ectyper_default_cols = ['Serotype', 'QC', 'Pathotype', 'PathotypeGenes', 'StxSubtypes']
    with open('ectyper.tsv', 'w') as f:
        # Get all columns from first result
        all_ec_cols = []
        for v in ectyper_data.values():
            all_ec_cols = list(v.keys())
            break
        header = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description',
                  'sample', 'isolate_id', 'assembly_type'] + (all_ec_cols if all_ec_cols else ectyper_default_cols)
        f.write('\t'.join(header) + '\n')
        for sample_name, row in sorted(ectyper_data.items()):
            iso_id, asm_type = split_sample(sample_name)
            vals = [run_id, workflow_desc, workflow_timestamp, group_id, group_desc,
                    sample_name, iso_id, asm_type]
            for col in (all_ec_cols if all_ec_cols else ectyper_default_cols):
                vals.append(str(row.get(col, '')))
            f.write('\t'.join(vals) + '\n')

    # Kleborate TSV (KPSC and KOSC presets); header used when no isolate was typed
    kleborate_default_cols = ['species', 'ST', 'virulence_score', 'resistance_score', 'K_type', 'K_locus',
                              'K_locus_confidence', 'O_locus', 'O_type', 'O_locus_confidence',
                              'Bla_Carb_acquired', 'Bla_ESBL_acquired',
                              'YbST', 'Yersiniabactin', 'AbST', 'Aerobactin',
                              'SmST', 'Salmochelin', 'RmST', 'RmpADC', 'rmpA2', 'rmpA', 'rmpD', 'rmpC']

    with open('kleborate.tsv', 'w') as f:
        # Get all columns from first result
        all_kleb_cols = []
        for v in kleborate_data.values():
            all_kleb_cols = [k for k in v.keys() if not k.startswith('_')]
            break
        header = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description',
                  'sample', 'isolate_id', 'assembly_type', 'preset'] + (all_kleb_cols if all_kleb_cols else kleborate_default_cols)
        f.write('\t'.join(header) + '\n')
        for sample_name, row in sorted(kleborate_data.items()):
            iso_id, asm_type = split_sample(sample_name)
            preset = row.get('_preset', '')
            vals = [run_id, workflow_desc, workflow_timestamp, group_id, group_desc,
                    sample_name, iso_id, asm_type, preset]
            for col in (all_kleb_cols if all_kleb_cols else kleborate_default_cols):
                vals.append(str(row.get(col, '')))
            f.write('\t'.join(vals) + '\n')

    # emmtyper TSV
    with open('emmtyper.tsv', 'w') as f:
        header = ['workflow_id', 'workflow_description', 'workflow_timestamp', 'group_id', 'group_description',
                  'sample', 'isolate_id', 'assembly_type', 'species',
                  'emm_type', 'emm_cluster', 'num_hits', 'num_clusters',
                  'possible_emm_2', 'position_1', 'position_2']
        f.write('\t'.join(header) + '\n')
        for sample_name, row in sorted(emmtyper_data.items()):
            iso_id, asm_type = split_sample(sample_name)
            vals = [run_id, workflow_desc, workflow_timestamp, group_id, group_desc,
                    sample_name, iso_id, asm_type,
                    species_lookup.get(sample_name, '-'),
                    row.get('emm_type', ''), row.get('emm_cluster', ''),
                    row.get('num_hits', ''), row.get('num_clusters', ''),
                    row.get('possible_emm_2', ''), row.get('position_1', ''), row.get('position_2', '')]
            f.write('\t'.join(vals) + '\n')

    # ── Additional species-based typing tools (SISTR, SeroBA, meningotype, el_gato) ──
    def _emit_typing(data, tsv_name, default_cols):
        """Write a full <tool>.tsv: workflow metadata + every raw column the tool reported.
        default_cols is the header used when no isolate was typed."""
        with open(tsv_name, 'w') as f:
            all_cols = []
            for v in data.values():
                all_cols = list(v.keys())
                break
            meta_cols = ['workflow_id', 'workflow_description', 'workflow_timestamp',
                         'group_id', 'group_description', 'sample', 'isolate_id',
                         'assembly_type']
            # Tool output often carries its own sample column ('Sample' in seroba, 'Name' elsewhere).
            _meta_lower = {c.lower() for c in meta_cols}
            tool_cols = [c for c in (all_cols if all_cols else default_cols)
                         if c.strip().lower() not in _meta_lower]
            # ECTyper and Kleborate report a species themselves, so their tables carry one already.
            add_species = not any(c.strip().lower() == 'species' for c in tool_cols)
            header = meta_cols + (['species'] if add_species else []) + tool_cols
            f.write('\t'.join(header) + '\n')
            for sample_name, row in sorted(data.items()):
                iso_id, asm_type = split_sample(sample_name)
                vals = [run_id, workflow_desc, workflow_timestamp, group_id, group_desc,
                        sample_name, iso_id, asm_type]
                if add_species:
                    vals.append(species_lookup.get(sample_name, '-'))
                for col in tool_cols:
                    vals.append(str(row.get(col, '')))
                f.write('\t'.join(vals) + '\n')

    _emit_typing(sistr_data, 'sistr.tsv',
                 ['cgmlst_subspecies', 'serogroup', 'serovar_cgmlst', 'h1', 'h2', 'o_antigen',
                  'qc_status'])

    _emit_typing(seroba_data, 'seroba.tsv',
                 ['Serotype', 'Genetic_Variant', 'Contamination_Status'])

    _emit_typing(meningotype_data, 'meningotype.tsv',
                 ['SEROGROUP', 'MLST', 'ctrA', 'PorA', 'FetA', 'PorB', 'fHbp', 'NHBA', 'NadA',
                  'BAST'])

    _emit_typing(elgato_data, 'elgato.tsv',
                 ['ST', 'flaA', 'pilE', 'asd', 'mip', 'mompS', 'proA', 'neuA_neuAH'])

    print(f"Built summary tables for {len(samples)} samples")
    print(f"  - MLST data: {len(mlst_data)} samples")
    print(f"  - Taxonomy data: {len(gtdbtk_data)} samples")
    print(f"  - AMR gene data: {len(sample_amr_genes)} samples")
    print(f"  - ResFinder phenotype data: {len(resfinder_pheno)} samples")
    print(f"  - Plasmid data: {len(mob_data)} samples")
    print(f"  - Plasmid resistance markers: {len(plasmid_markers)} entries")
    print(f"  - Chromosome resistance markers: {len(chromo_markers)} entries")


if __name__ == '__main__':
    main()
