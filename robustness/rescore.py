"""Optional full rerun using prepared reference resources."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def main():
    settings = {s['setting']: s for s in json.loads((HERE/'parameter_settings.json').read_text())}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=ROOT/'work/pipeline/prepared_inputs')
    parser.add_argument('--setting', choices=[*settings, 'all'], default='default')
    args = parser.parse_args()
    files = {'disease_signatures': HERE/'representative_disease_signatures.tsv',
             'drug_signatures': args.inputs/'drug_signatures_lincs_gse70138.tsv.gz',
             'drug_targets': args.inputs/'drug_targets.tsv',
             'ppi_edges': args.inputs/'ppi_edges_biogrid.tsv'}
    for path in files.values():
        if not path.is_file():
            parser.error(f'Missing {path}. See upstream/README.md.')
    for name, config in settings.items():
        if args.setting not in ('all', name):
            continue
        options = dict(files, out_dir=ROOT/'outputs/rescored'/name)
        options.update({k: config[k] for k in ('fdr_cutoff','lfc_cutoff','top_n_genes')})
        command = [sys.executable, str(ROOT/'scoring/core/drug_repositioning_pipeline.py')]
        for key, value in options.items():
            command.extend(['--' + key, str(value)])
        subprocess.run(command, check=True)


if __name__ == '__main__':
    main()
