"""Tests for bin/make_group_files.py (BRaVa annotations + SAIGE group files).

Run with: python -m pytest tests/python
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

SCRIPT = Path(__file__).resolve().parents[2] / 'bin' / 'make_group_files.py'
COLUMNS = ['#Uploaded_variation', 'Gene', 'SYMBOL', 'Feature', 'Consequence', 'MANE_SELECT',
           'CANONICAL', 'BIOTYPE', 'LoF', 'REVEL_score', 'CADD_PHRED', 'CADD_RAW', 'gnomADe_AF',
           'SpliceAI_pred']


def spliceai(ds_ag=0.0, ds_dg=0.0):
    return f'G|{ds_ag}|0.00|{ds_dg}|0.00|1|-2|3|-4'


# variant, gene, symbol, transcript, consequence, MANE, canonical, biotype, LoF, REVEL, CADD, CADD_RAW, AF, SpliceAI
ROWS = [
    ['v01', 'G1', 'GENE1', 'T1', 'stop_gained', 'NM_1', 'YES', 'protein_coding', 'HC', '-', '40', '5', '0.0001', spliceai()],
    ['v02', 'G1', 'GENE1', 'T1', 'missense_variant', 'NM_1', 'YES', 'protein_coding', '-', '0.9', '10', '1', '0.0001', spliceai()],
    ['v03', 'G1', 'GENE1', 'T1', 'missense_variant', 'NM_1', 'YES', 'protein_coding', '-', '0.1', '5', '0.5', '0.0001', spliceai()],
    ['v04', 'G1', 'GENE1', 'T1', 'synonymous_variant', 'NM_1', 'YES', 'protein_coding', '-', '-', '1', '0.1', '0.0001', spliceai()],
    ['v05', 'G1', 'GENE1', 'T1', 'synonymous_variant', 'NM_1', 'YES', 'protein_coding', '-', '-', '1', '0.1', '0.0001', spliceai(0.5)],
    ['v06', 'G1', 'GENE1', 'T1', 'splice_donor_variant', 'NM_1', 'YES', 'protein_coding', 'HC', '-', '20', '2', '0.0001', spliceai(0.1)],
    ['v07', 'G1', 'GENE1', 'T1', 'splice_donor_variant', 'NM_1', 'YES', 'protein_coding', 'HC', '-', '20', '2', '0.0001', spliceai(0.0, 0.5)],
    ['v08', 'G1', 'GENE1', 'T1', 'missense_variant', 'NM_1', 'YES', 'protein_coding', 'LC', '0.1', '5', '0.5', '0.0001', spliceai()],
    ['v09', 'G1', 'GENE1', 'T1', 'stop_gained', 'NM_1', 'YES', 'protein_coding', 'HC', '-', '40', '5', '0.05', spliceai()],
    ['v10', 'G1', 'GENE1', 'T1', 'stop_gained,splice_region_variant', 'NM_1', 'YES', 'protein_coding', 'HC', '-', '40', '5', '0.0001', spliceai()],
    # G2: no MANE transcript; canonical row kept, the other dropped
    ['v11', 'G2', 'GENE2', 'T2', 'missense_variant', '-', 'YES', 'protein_coding', '-', '0.9', '10', '1', '0.0001', spliceai()],
    ['v11', 'G2', 'GENE2', 'T2b', 'intron_variant', '-', '-', 'protein_coding', '-', '-', '10', '1', '0.0001', spliceai()],
    # G3: neither MANE nor canonical -> dropped gene
    ['v12', 'G3', 'GENE3', 'T3', 'missense_variant', '-', '-', 'protein_coding', '-', '0.9', '10', '1', '0.0001', spliceai()],
    # G4: lncRNA
    ['v13', 'G4', 'GENE4', 'T4', 'missense_variant', 'NM_4', 'YES', 'lncRNA', '-', '0.9', '10', '1', '0.0001', spliceai()],
]

DEFAULT_LABELS = {
    ('v01', 'G1'): 'pLoF',
    ('v02', 'G1'): 'damaging_missense',
    ('v03', 'G1'): 'other_missense',
    ('v04', 'G1'): 'synonymous',
    ('v06', 'G1'): 'other_missense',       # splice-only HC below the SpliceAI cutoff
    ('v07', 'G1'): 'pLoF',                 # splice-only HC at/above the cutoff
    ('v08', 'G1'): 'damaging_missense',    # LOFTEE LC
    ('v10', 'G1'): 'pLoF',                 # HC with a non-splice term
    ('v11', 'G2'): 'damaging_missense',    # canonical transcript, no MANE
}


def run(tmp_path, group_files=None, rows=ROWS, columns=COLUMNS):
    tsv = tmp_path / 'batch.vep_annotations.tsv'
    pd.DataFrame(rows, columns=columns).to_csv(tsv, sep='\t', index=False)
    config = tmp_path / 'plugins.yaml'
    cfg = {'plugins': {'everything': {'enabled': True, 'command': '--everything'}}}
    if group_files is not None:
        cfg['group_files'] = group_files
    config.write_text(yaml.safe_dump(cfg))
    proc = subprocess.run([sys.executable, str(SCRIPT), '--input_tsv', str(tsv), '--output_prefix', 'b1',
                           '--config', str(config), '--output_dir', str(tmp_path)],
                          capture_output=True, text=True)
    return proc


def labels(tmp_path):
    df = pd.read_csv(tmp_path / 'b1.brava_annotations.tsv', sep='\t', dtype=str)
    df = df.dropna(subset=['annotation'])
    return {(r.Uploaded_variation, r.Gene): r.annotation for r in df.itertuples()}


def test_defaults(tmp_path):
    proc = run(tmp_path)
    assert proc.returncode == 0, proc.stderr
    assert labels(tmp_path) == DEFAULT_LABELS
    assert (tmp_path / 'b1.dropped_genes.txt').read_text() == 'G3'


def test_group_file_is_saige_format(tmp_path):
    assert run(tmp_path).returncode == 0
    lines = (tmp_path / 'b1.saige_group_file.txt').read_text().splitlines()
    assert [l.split('\t')[:2] for l in lines] == [['G1', 'var'], ['G1', 'anno'], ['G2', 'var'], ['G2', 'anno']]
    var, anno = lines[0].split('\t')[2:], lines[1].split('\t')[2:]
    assert len(var) == len(anno)
    assert dict(zip(var, anno)) == {v: a for (v, g), a in DEFAULT_LABELS.items() if g == 'G1'}


def test_empty_section_equals_defaults(tmp_path):
    explicit = {'spliceai_threshold': 0.2, 'transcripts': 'mane_or_canonical', 'biotypes': ['protein_coding'],
                'lof_values': ['HC'], 'damaging_missense_lof_values': ['LC'], 'splice_term': 'splice_'}
    assert run(tmp_path, explicit).returncode == 0
    assert labels(tmp_path) == DEFAULT_LABELS


def test_spliceai_threshold_is_the_fallback_for_all_three_rules(tmp_path):
    assert run(tmp_path, {'spliceai_threshold': 0.05}).returncode == 0
    got = labels(tmp_path)
    assert got[('v06', 'G1')] == 'pLoF'                 # splice-only rule: 0.1 >= 0.05
    assert got[('v04', 'G1')] == 'synonymous'           # 0.0 < 0.05
    assert ('v05', 'G1') not in got                     # 0.5 >= 0.05


def test_min_splice_only_spliceai_alone(tmp_path):
    assert run(tmp_path, {'min_splice_only_spliceai': 0.05}).returncode == 0
    got = labels(tmp_path)
    assert got[('v06', 'G1')] == 'pLoF'
    assert got[('v03', 'G1')] == 'other_missense'


def test_synonymous_max_spliceai(tmp_path):
    assert run(tmp_path, {'synonymous_max_spliceai': 0.6}).returncode == 0
    assert labels(tmp_path)[('v05', 'G1')] == 'synonymous'


def test_damaging_missense_min_spliceai(tmp_path):
    # v06 is other_missense (splice term) with SpliceAI 0.1
    assert run(tmp_path, {'damaging_missense_min_spliceai': 0.1}).returncode == 0
    assert labels(tmp_path)[('v06', 'G1')] == 'damaging_missense'


def test_lof_values(tmp_path):
    assert run(tmp_path, {'lof_values': 'HC,LC', 'damaging_missense_lof_values': []}).returncode == 0
    assert labels(tmp_path)[('v08', 'G1')] == 'pLoF'


def test_transcripts_mane(tmp_path):
    assert run(tmp_path, {'transcripts': 'mane'}).returncode == 0
    got = labels(tmp_path)
    assert ('v11', 'G2') not in got
    assert (tmp_path / 'b1.dropped_genes.txt').read_text() == 'G2\nG3'


def test_transcripts_any_needs_one_row_per_gene(tmp_path):
    proc = run(tmp_path, {'transcripts': 'any'})
    assert proc.returncode != 0
    assert 'Duplicate (variant, gene)' in proc.stderr


def test_biotypes_any(tmp_path):
    assert run(tmp_path, {'biotypes': []}).returncode == 0
    assert labels(tmp_path)[('v13', 'G4')] == 'damaging_missense'


def test_af_threshold(tmp_path):
    assert run(tmp_path, {'gnomad_af_threshold': 0.1}).returncode == 0
    assert labels(tmp_path)[('v09', 'G1')] == 'pLoF'


def test_consequence_terms(tmp_path):
    assert run(tmp_path, {'missense_consequences': ['stop_gained']}).returncode == 0
    got = labels(tmp_path)
    assert ('v03', 'G1') not in got        # missense_variant no longer counts
    assert got[('v08', 'G1')] == 'damaging_missense'   # LC still does


def test_spliceai_scores_subset(tmp_path):
    # v07 scores only on DS_DG; scoring on DS_AG alone makes it splice-only below the cutoff
    assert run(tmp_path, {'spliceai_scores': ['DS_AG']}).returncode == 0
    assert labels(tmp_path)[('v07', 'G1')] == 'other_missense'


def test_renamed_columns(tmp_path):
    cols = [{'Gene': 'gene_id', 'LoF': 'lof_call'}.get(c, c) for c in COLUMNS]
    assert run(tmp_path, {'gene_col': 'gene_id', 'lof_col': 'lof_call'}, columns=cols).returncode == 0
    assert labels(tmp_path) == DEFAULT_LABELS


def test_missing_score_columns_warn(tmp_path):
    keep = [i for i, c in enumerate(COLUMNS) if c not in ('CADD_PHRED', 'CADD_RAW', 'SpliceAI_pred')]
    rows = [[r[i] for i in keep] for r in ROWS]
    proc = run(tmp_path, rows=rows, columns=[COLUMNS[i] for i in keep])
    assert proc.returncode == 0, proc.stderr
    assert 'WARNING' in proc.stdout and 'CADD_PHRED' in proc.stdout


@pytest.mark.parametrize('bad, message', [
    ({'nonsense_key': 1}, 'unknown group_files key'),
    ({'transcripts': 'all'}, 'transcripts must be one of'),
    ({'spliceai_scores': ['DS_XX']}, 'not in spliceai_fields'),
    ({'spliceai_fields': ['a', 'DS_AG'], 'spliceai_scores': ['DS_AG']}, "'|'-separated fields"),
])
def test_bad_config_fails(tmp_path, bad, message):
    proc = run(tmp_path, bad)
    assert proc.returncode != 0
    assert message in proc.stderr
