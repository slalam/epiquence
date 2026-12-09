"""ov_isolate_summary: one row per isolate per run.
Both loaders call sync_surveillance_columns(), so surveillance columns are filled whichever runs last.
"""
from sqlalchemy import inspect, text

ISOLATE_SUMMARY_TABLE = 'ov_isolate_summary'
OVERVIEW_TABLE = 'surveillance_sample_overview'

# copied from surveillance_sample_overview by sample
SURVEILLANCE_COLUMNS = {
    'tightest_cluster_level': 'TEXT',
    'in_outbreak_cluster': 'BOOLEAN',
}


def sync_surveillance_columns(conn, species_name=None):
    """Copy the surveillance columns into every run row of each sample; returns rows updated."""
    insp = inspect(conn)
    if not (insp.has_table(ISOLATE_SUMMARY_TABLE) and insp.has_table(OVERVIEW_TABLE)):
        return 0

    existing = {c['name'].lower() for c in insp.get_columns(ISOLATE_SUMMARY_TABLE)}
    for col, sql_type in SURVEILLANCE_COLUMNS.items():
        if col not in existing:
            conn.execute(text(f'ALTER TABLE {ISOLATE_SUMMARY_TABLE} ADD COLUMN {col} {sql_type}'))
            print(f'  Added column {ISOLATE_SUMMARY_TABLE}.{col}')

    def latest(col):
        return (f'(SELECT o.{col} FROM {OVERVIEW_TABLE} o '
                f'WHERE o.sample = {ISOLATE_SUMMARY_TABLE}.sample ORDER BY o.id DESC LIMIT 1)')

    where = (f'EXISTS (SELECT 1 FROM {OVERVIEW_TABLE} o '
             f'WHERE o.sample = {ISOLATE_SUMMARY_TABLE}.sample')
    params = {}
    if species_name:
        where += ' AND o.species_name = :species'
        params['species'] = species_name
    where += ')'

    sets = ', '.join(f'{col} = {latest(col)}' for col in SURVEILLANCE_COLUMNS)
    result = conn.execute(text(f'UPDATE {ISOLATE_SUMMARY_TABLE} SET {sets} WHERE {where}'), params)
    n = result.rowcount if result.rowcount is not None and result.rowcount >= 0 else 0
    scope = f' for {species_name}' if species_name else ''
    print(f'  {ISOLATE_SUMMARY_TABLE}: surveillance cluster levels set on {n} rows{scope}')
    return n
