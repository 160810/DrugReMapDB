"""Verify packaged files and reproduce the numerical checks without network access."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def run(script, *args):
    print('Running', script, flush=True)
    subprocess.run([sys.executable, '-B', script, *args], cwd=HERE, check=True)


def check_files():
    entries = (HERE/'SHA256SUMS').read_text(encoding='utf8').splitlines()
    for line in entries:
        expected, name = line.split('  ', 1)
        if hashlib.sha256((HERE/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'File integrity check failed for {name}')
    print('Verified SHA-256 for', len(entries), 'files.', flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Use standard Python without optimization for the audit.')
    check_files()
    run('scoring/validation/run_cross_validation.py', '--output-dir', 'outputs/numerical_validation')
    validation = HERE/'outputs/numerical_validation/cross_validation_environment.json'
    checks = json.loads(validation.read_text(encoding='utf8'))
    assert checks['all_passed'] and checks['n_cases'] == 7
    run('minimal_demo/recalculate.py')
    demo = HERE/'minimal_demo'
    assert (demo/'expected_metrics.tsv').read_text() == (demo/'recomputed_metrics.tsv').read_text()
    for step in ('build_unit_quality_assessment', 'run_quality_sensitivity',
                 'build_noise_variability_assessment', 'audit_readiness'):
        run('quality_assessment/' + step + '.py')
    run('signatures/verify_inputs.py')
    run('robustness/recalculate.py')
    run('primary_benchmark/recalculate.py')
    print('All offline checks passed.')


if __name__ == '__main__':
    main()
