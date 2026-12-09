include { taxonomyTool } from './annotation'

process ANNOTATION_SUMMARY {
    label 'process_low'
    tag "annotation_summary"
    publishDir "${params.outdir}/summaries/raw", mode: 'copy'

    input:
    path('mlst/*')
    path('amrfinder/*')
    path('pheno/*')
    path('mob/*')
    path('gtdbtk/*')

    output:
    path "mlst.tsv", emit: mlst_combined
    path "amrfinder.tsv", emit: amrfinder_combined, optional: true
    path "resfinder_phenotype.tsv", emit: resfinder_combined, optional: true
    path "taxonomy.tsv", emit: taxonomy_combined, optional: true
    path "plasmids.tsv", emit: plasmids_combined, optional: true

    script:
    """
    echo -e "File\\tScheme\\tST\\tAllele1\\tAllele2\\tAllele3\\tAllele4\\tAllele5\\tAllele6\\tAllele7" > mlst.tsv
    for f in mlst/*_mlst.tsv; do
        [ -f "\$f" ] && cat "\$f" >> mlst.tsv
    done

    # AMRFinderPlus already carries a Name column, so a plain header-once concatenation keeps
    # every row attributable to its sample.
    first=true
    for f in amrfinder/*_amrfinder.tsv; do
        if [ -f "\$f" ]; then
            if [ "\$first" = true ]; then cat "\$f" > amrfinder.tsv; first=false
            else tail -n +2 "\$f" >> amrfinder.tsv; fi
        fi
    done

    # pheno_table.txt has no sample column and a commented preamble, so the sample name is taken
    # from the filename and prepended to every data row.
    first=true
    for f in pheno/*_pheno_table.txt; do
        if [ -f "\$f" ]; then
            sample=\$(basename "\$f" _pheno_table.txt)
            if [ "\$first" = true ]; then
                echo -e "Sample\\tAntimicrobial\\tClass\\tWGS-predicted phenotype\\tMatch\\tGenetic background" > resfinder_phenotype.tsv
                first=false
            fi
            grep -v '^#' "\$f" | grep -v '^[[:space:]]*\$' | sed "s/^/\${sample}\\t/" >> resfinder_phenotype.tsv
        fi
    done

    first=true
    for f in mob/*_contig_report.txt; do
        if [ -f "\$f" ]; then
            if [ "\$first" = true ]; then cat "\$f" > plasmids.tsv; first=false
            else tail -n +2 "\$f" >> plasmids.tsv; fi
        fi
    done

    first=true
    for f in gtdbtk/*_gtdbtk_summary.tsv; do
        if [ -f "\$f" ]; then
            if [ "\$first" = true ]; then cat "\$f" > taxonomy.tsv; first=false
            else tail -n +2 "\$f" >> taxonomy.tsv; fi
        fi
    done
    """
}

process COLLECT_ASSEMBLIES {
    label 'process_low'
    tag "collect_assemblies"
    publishDir "${params.outdir}/summaries/assemblies", mode: 'copy', saveAs: { fn -> fn.split('/')[-1] }

    input:
    path(assemblies)

    output:
    path "out/*.fasta"

    script:
    """
    mkdir -p out
    for f in ${assemblies}; do
        [ -f "\$f" ] && cp "\$f" out/
    done
    """
}

process COLLECT_CHROMOSOMES_SUMMARY {
    label 'process_low'
    tag "${sample_id}_${asm_type}"
    // Sits alongside summaries/assemblies and summaries/plasmids.
    publishDir "${params.outdir}/summaries/chromosomes", mode: 'copy'

    input:
    tuple val(sample_id), val(asm_type), path(mob_dir)

    output:
    path "${sample_id}_${asm_type}.fasta", optional: true

    script:
    """
    if [ -s "${mob_dir}/chromosome.fasta" ]; then
        cp "${mob_dir}/chromosome.fasta" "${sample_id}_${asm_type}.fasta"
    else
        echo "WARN: no chromosome.fasta in ${mob_dir}; nothing to collect for ${sample_id}_${asm_type}" >&2
    fi
    """
}

process COLLECT_PLASMIDS {
    label 'process_low'
    tag "${sample_id}_${asm_type}"
    publishDir "${params.outdir}/summaries/plasmids", mode: 'copy'

    input:
    tuple val(sample_id), val(asm_type), path(mob_dir)

    output:
    path "${asm_type}/*.fasta", optional: true

    script:
    """
    #!/usr/bin/env python3
    import csv, os, shutil

    asm_type = "${asm_type}"
    sample_id = "${sample_id}"
    mob_dir = "${mob_dir}"
    os.makedirs(asm_type, exist_ok=True)

    contig_report = os.path.join(mob_dir, "contig_report.txt")
    if not os.path.exists(contig_report):
        exit(0)

    # Map cluster_id -> list of contig_ids
    cluster_contigs = {}
    with open(contig_report) as f:
        for row in csv.DictReader(f, delimiter='\\t'):
            if row.get('molecule_type', '') == 'plasmid':
                cid = row.get('primary_cluster_id', '-').strip()
                if cid and cid != '-':
                    ctg = row.get('contig_id', '').strip().split()[0]
                    cluster_contigs.setdefault(cid, []).append(ctg)

    # For each plasmid fasta, find which cluster it belongs to
    for pf in sorted(os.listdir(mob_dir)):
        if not pf.startswith('plasmid_') or not pf.endswith('.fasta'):
            continue
        pf_path = os.path.join(mob_dir, pf)
        with open(pf_path) as fh:
            headers = [l.strip().lstrip('>').split()[0] for l in fh if l.startswith('>')]

        for cluster_id, ctgs in cluster_contigs.items():
            if any(h in ctgs for h in headers):
                dst = os.path.join(asm_type, f"p{cluster_id}_{sample_id}_{asm_type}.fasta")
                shutil.copy2(pf_path, dst)
                break
    """
}

process BUILD_SUMMARY_TABLES {
    label 'process_low'
    tag "summary_tables"
    cache false
    publishDir "${params.outdir}/summaries", mode: 'copy', pattern: '*.tsv',
               saveAs: { fn -> fn in ['plasmid_hgt_metadata.tsv', 'chromosomal_amr.tsv'] ? null : fn }

    input:
    path('seqkit/*')
    path('coverage/*')
    path('mlst/*')
    path('gtdbtk/*')
    path('quast/*')
    path('amrfinder/*')
    path('resfinder/*')
    path('mob/*')
    path('quality/*')
    path('amrfinder_files/*')
    path('pheno_files/*')
    path('pointfinder_files/*')
    path('resfinder_hit_files/*')
    path('mob_dirs/*')
    path('filterstats/*')
    path('virfinder_dirs/*')
    path('ectyper_dirs/*')
    path('kleborate_dirs/*')
    path('emmtyper_files/*')
    path('sistr_dirs/*')
    path('seroba_dirs/*')
    path('meningotype_files/*')
    path('elgato_dirs/*')
    path('busco/*')

    output:
    path "software_versions.tsv", emit: versions
    path "isolate_summary.tsv", emit: isolate_summary
    path "taxonomy.tsv", emit: combined_taxonomy
    path "mlst.tsv", emit: combined_mlst
    path "amrfinder.tsv", emit: combined_amrfinder
    path "resfinder_phenotype.tsv", emit: combined_resfinder
    path "point_mutations.tsv", emit: combined_point_mutations
    path "pointfinder.tsv", emit: combined_pointfinder
    path "resfinder_genes.tsv", emit: combined_resfinder_genes
    path "plasmid_resistance_markers.tsv", emit: combined_plasmid_resistance
    path "chromosomal_resistance_markers.tsv", emit: combined_chromosomal_resistance
    path "plasmid_hgt_metadata.tsv", emit: hgt_metadata
    path "chromosomal_amr.tsv", emit: chromosomal_amr
    path "virulence_factors.tsv", emit: combined_virulence
    path "ectyper.tsv", emit: combined_ectyper
    path "kleborate.tsv", emit: combined_kleborate
    path "emmtyper.tsv", emit: combined_emmtyper
    path "sistr.tsv", emit: combined_sistr
    path "seroba.tsv", emit: combined_seroba
    path "meningotype.tsv", emit: combined_meningotype
    path "elgato.tsv", emit: combined_elgato

    script:
    def workflow_id = params.workflow_id ?: ""
    def workflow_desc = params.workflow_description ?: ""
    def group_id = params.group_id ?: "GP001"
    def group_desc = params.group_description ?: "Healthcare-Associated Infections"
    def tax_tool = taxonomyTool(params)
    """
    build_summary_tables.py \
        --workflow-id "${workflow_id}" \
        --workflow-description "${workflow_desc}" \
        --group-id "${group_id}" \
        --group-description "${group_desc}" \
        --workflow-timestamp "${workflow.start}" \
        --taxonomy-tool ${tax_tool}
    """
}

// env.config-only setting, or fallback
def envParam(String key, fallback) {
    return params.containsKey(key) && params[key] != null && params[key] != '' ? params[key] : fallback
}

// Run start in the report time zone, e.g. "2026-11-20 08:14:03 CST" (formatted here, not in a container)
def runStarted() {
    def tz = envParam('report_timezone', System.getenv('TZ') ?: 'UTC').toString()
    try {
        def zone = java.time.ZoneId.of(tz)
        def fmt = java.time.format.DateTimeFormatter.ofPattern('yyyy-MM-dd HH:mm:ss z')
        return workflow.start.atZoneSameInstant(zone).format(fmt)
    } catch (Exception e) {
        log.warn "report_timezone '${tz}' not recognised; run start shown in UTC"
        return workflow.start.atZoneSameInstant(java.time.ZoneOffset.UTC).format(java.time.format.DateTimeFormatter.ofPattern('yyyy-MM-dd HH:mm:ss')) + ' UTC'
    }
}

// Run report: results/<workflow_id>_epiquence_run_report.html, also kept in analysis_results_dir
def runReportName() {
    return params.workflow_id ? "${params.workflow_id}_epiquence_run_report.html" : 'epiquence_run_report.html'
}

process BUILD_RUN_REPORT {
    label 'process_low'
    tag "run_report"
    cache false
    publishDir "${params.outdir}", mode: 'copy'
    publishDir "${params.analysis_results_dir ?: params.outdir}", mode: 'copy', enabled: params.analysis_results_dir as boolean

    input:
    path('tables/*')
    path('outbreak/*')
    path('hgt/*')
    val(outbreak_ran)
    val(hgt_ran)

    output:
    path "${runReportName()}", emit: report

    script:
    def outbreak_flag = outbreak_ran ? '--outbreak-enabled' : ''
    def hgt_flag = hgt_ran ? '--hgt-enabled' : ''
    def profile = workflow.profile ?: 'standard'
    def version = workflow.manifest.version ?: ''
    // AI settings: env.config only
    def ai_short = envParam('ai_summary', false).toString().toBoolean()
    def ai_full = envParam('ai_summary_full', false).toString().toBoolean()
    def ai_args = (ai_short || ai_full) ? [
        ai_short ? '--ai-summary' : '',
        ai_full ? '--ai-summary-full' : '',
        "--ai-model '${envParam('ai_model', 'gemma4')}'",
        "--ai-endpoint '${envParam('ai_endpoint', 'http://localhost:11434/v1/chat/completions')}'",
        "--ai-context-window ${envParam('ai_context_window', 131072)}",
        "--ai-timeout ${envParam('ai_timeout', 900)}",
    ].findAll().join(' ') : ''
    """
    export OPENAI_API_KEY="\${OPENAI_API_KEY:-ollama}"
    build_run_report.py \\
        --tables tables \\
        --outbreak outbreak \\
        --hgt hgt \\
        ${outbreak_flag} ${hgt_flag} \\
        --profile '${profile == 'standard' ? 'low_capacity' : profile}' \\
        --taxonomy-tool ${taxonomyTool(params)} \\
        --pipeline-version '${version}' \\
        --nextflow-version '${nextflow.version}' \\
        --run-started '${runStarted()}' \\
        ${ai_args} \\
        --output '${runReportName()}'
    """
}
