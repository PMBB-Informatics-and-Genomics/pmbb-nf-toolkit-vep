"""Tests for bin/combine_plugin_results.py.

Run with: python -m pytest tests/python
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / 'combine_plugin_results.py'
HEADER = ['#Uploaded_variation', 'Location', 'Allele', 'Gene', 'Feature', 'Existing_variation']


def write_vep(path, extra_cols, rows):
    """write a minimal VEP --tab file with a ## meta line"""
    with open(path, 'w') as f:
        f.write('## ENSEMBL VARIANT EFFECT PREDICTOR\n')
        f.write('\t'.join(HEADER + extra_cols) + '\n')
        for row in rows:
            f.write('\t'.join(row) + '\n')


def write_config(path, plugins, column_sources=None):
    lines = ['plugins:']
    for name in plugins:
        lines += [f'  {name}:', '    enabled: true', '    command: "--foo"']
    if column_sources:
        lines.append('column_sources:')
        lines += [f'  {col}: {plugin}' for col, plugin in column_sources.items()]
    Path(path).write_text('\n'.join(lines) + '\n')


def run_combine(tmp_path, files, config=None):
    cmd = [sys.executable, str(SCRIPT), '--input_prefix', str(tmp_path / 'out'),
           '--input_file_list', *[str(f) for f in files]]
    if config:
        cmd += ['--plugins_config', str(config)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    return proc, tmp_path / 'out.vep_annotations.tsv'


@pytest.fixture
def plugin_files(tmp_path):
    """everything fills Existing_variation; alphamissense/cadd carry the default '-'"""
    am = tmp_path / 'chunk1.alphamissense.tsv'
    cadd = tmp_path / 'chunk1.cadd.tsv'
    ev = tmp_path / 'chunk1.everything.tsv'
    write_vep(am, ['am_pathogenicity'], [
        ['v1', '1:1', 'A', 'G1', 'T1', '-', '0.9'],
        ['v2', '1:2', 'C', 'G1', 'T1', '-', '0.1'],
    ])
    write_vep(cadd, ['CADD_PHRED'], [
        ['v1', '1:1', 'A', 'G1', 'T1', '-', '30'],
        ['v2', '1:2', 'C', 'G1', 'T1', '-', '5'],
    ])
    write_vep(ev, ['SYMBOL'], [
        ['v1', '1:1', 'A', 'G1', 'T1', 'rs123', 'ABC'],
        ['v2', '1:2', 'C', 'G1', 'T1', '-', 'ABC'],
    ])
    return am, cadd, ev


@pytest.mark.parametrize('order', [(0, 1, 2), (2, 1, 0), (1, 2, 0)])
def test_existing_variation_survives_any_input_order(tmp_path, plugin_files, order):
    files = [plugin_files[i] for i in order]
    proc, out = run_combine(tmp_path, files)
    assert proc.returncode == 0, proc.stderr
    df = pd.read_csv(out, sep='\t', dtype=str)
    assert df.set_index('#Uploaded_variation')['Existing_variation'].to_dict() == {'v1': 'rs123', 'v2': '-'}
    assert {'am_pathogenicity', 'CADD_PHRED', 'SYMBOL'} <= set(df.columns)


def test_output_identical_regardless_of_input_order(tmp_path, plugin_files):
    config = tmp_path / 'vep_plugins.yaml'
    write_config(config, ['alphamissense', 'cadd', 'everything'])
    _, out_a = run_combine(tmp_path, plugin_files, config)
    text_a = out_a.read_text()
    _, out_b = run_combine(tmp_path, list(reversed(plugin_files)), config)
    assert out_b.read_text() == text_a


def test_column_sources_forces_plugin(tmp_path, plugin_files):
    am, cadd, ev = plugin_files
    # alphamissense disagrees with everything on v1
    write_vep(am, ['am_pathogenicity'], [
        ['v1', '1:1', 'A', 'G1', 'T1', 'rsAM', '0.9'],
        ['v2', '1:2', 'C', 'G1', 'T1', '-', '0.1'],
    ])
    config = tmp_path / 'vep_plugins.yaml'
    write_config(config, ['alphamissense', 'cadd', 'everything'], {'Existing_variation': 'everything'})
    proc, out = run_combine(tmp_path, [am, cadd, ev], config)
    assert proc.returncode == 0, proc.stderr
    df = pd.read_csv(out, sep='\t', dtype=str)
    assert df.set_index('#Uploaded_variation')['Existing_variation'].to_dict() == {'v1': 'rs123', 'v2': '-'}


def test_conflicts_are_reported(tmp_path, plugin_files):
    am, cadd, ev = plugin_files
    write_vep(am, ['am_pathogenicity'], [
        ['v1', '1:1', 'A', 'G1', 'T1', 'rsAM', '0.9'],
        ['v2', '1:2', 'C', 'G1', 'T1', '-', '0.1'],
    ])
    config = tmp_path / 'vep_plugins.yaml'
    write_config(config, ['alphamissense', 'cadd', 'everything'])
    proc, out = run_combine(tmp_path, [ev, cadd, am], config)
    assert proc.returncode == 0, proc.stderr
    assert 'WARNING' in proc.stdout and 'Existing_variation' in proc.stdout
    # without column_sources, the first plugin in yaml order wins a conflict
    df = pd.read_csv(out, sep='\t', dtype=str)
    assert df.set_index('#Uploaded_variation').loc['v1', 'Existing_variation'] == 'rsAM'


def test_column_sources_missing_plugin_fails(tmp_path, plugin_files):
    config = tmp_path / 'vep_plugins.yaml'
    write_config(config, ['alphamissense', 'cadd', 'everything'], {'Existing_variation': 'clinvar'})
    proc, _ = run_combine(tmp_path, plugin_files, config)
    assert proc.returncode != 0
    assert 'clinvar' in proc.stderr
