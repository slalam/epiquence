#!/usr/bin/env python3
"""Export ov_isolate_summary (all runs) to a TSV.
Usage: export_isolate_summary.py --db-url sqlite:////path/to/epiquence_db.db --output surveillance_isolate_summary.tsv
"""
import argparse
import csv
import json
import os
import sys

from sqlalchemy import create_engine, inspect, select, MetaData, Table, JSON

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from epiquence_lib.utils import add_db_arguments, resolve_db, mask_url
from epiquence_lib.isolate_summary import ISOLATE_SUMMARY_TABLE, SURVEILLANCE_COLUMNS
from store_results_db import JSON_ARRAY_COLUMNS

# Database bookkeeping, not results.
SKIP_COLUMNS = {'id'}
# Run order first, then isolate.
ORDER_COLUMNS = ('workflow_timestamp', 'workflow_id', 'sample')


def cell(value, boolean=False, is_list=False):
    """TSV-safe text: booleans as true/false, JSON lists joined with '; '."""
    if value is None:
        return ''
    if is_list and isinstance(value, str) and value.startswith('['):
        try:
            value = json.loads(value)
        except ValueError:
            pass
    if isinstance(value, (list, tuple)):
        return cell('; '.join(str(v) for v in value)) if value else '-'
    if boolean or isinstance(value, bool):
        if isinstance(value, str):
            return value.lower()
        return 'true' if bool(value) else 'false'
    return str(value).replace('\t', ' ').replace('\r', ' ').replace('\n', ' ')


def main():
    parser = argparse.ArgumentParser(description='Export ov_isolate_summary as a TSV')
    add_db_arguments(parser)
    parser.add_argument('--output', default='surveillance_isolate_summary.tsv', help='Output TSV path')
    args = parser.parse_args()
    db_url = resolve_db(args)

    engine = create_engine(db_url, echo=False)
    if not inspect(engine).has_table(ISOLATE_SUMMARY_TABLE):
        sys.exit(f'ERROR: table {ISOLATE_SUMMARY_TABLE} not found in {mask_url(db_url)}')

    table = Table(ISOLATE_SUMMARY_TABLE, MetaData(), autoload_with=engine)
    columns = [c for c in table.columns if c.name not in SKIP_COLUMNS]
    order_by = [table.c[name] for name in ORDER_COLUMNS if name in table.c]
    if 'id' in table.c:
        order_by.append(table.c['id'])
    boolean_cols = {c.name for c in columns
                    if c.name in SURVEILLANCE_COLUMNS and SURVEILLANCE_COLUMNS[c.name] == 'BOOLEAN'}
    list_cols = {c.name for c in columns if c.name in JSON_ARRAY_COLUMNS or isinstance(c.type, JSON)}

    # write then rename, so readers never see a partial file
    tmp_path = f'{args.output}.tmp'
    n_rows = 0
    with engine.connect() as conn, open(tmp_path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE,
                            escapechar=None, quotechar=None)
        writer.writerow([c.name for c in columns])
        for row in conn.execute(select(*columns).order_by(*order_by)):
            writer.writerow([cell(row[i], c.name in boolean_cols, c.name in list_cols)
                             for i, c in enumerate(columns)])
            n_rows += 1
    os.replace(tmp_path, args.output)

    n_runs = 0
    if 'workflow_id' in table.c:
        with engine.connect() as conn:
            n_runs = len({r[0] for r in conn.execute(select(table.c['workflow_id']).distinct())})
    print(f'Exported {n_rows} rows ({n_runs} runs) from {ISOLATE_SUMMARY_TABLE} to {args.output}')


if __name__ == '__main__':
    main()
