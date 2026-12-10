#!/usr/bin/env python3
"""
make_group_files.py: BRaVa annotations and SAIGE group files from a merged VEP table.

Every rule is set by the `group_files:` section of the plugins YAML (--config). Keys that
are left out take the defaults in DEFAULTS, which reproduce the original hardcoded rules.
New key names follow pmbb-release-toolkit common/scripts/extract_vep_variants.py
(--transcripts, --biotypes, --lof-values, --min-splice-only-spliceai, --splice-term,
--spliceai-fields, --spliceai-scores, --<name>-col), so a group-file config can be
reproduced from the raw VEP TSVs with that script.

Steps, per (variant, gene):
  1. Keep transcript rows allowed by `transcripts` (mane_or_canonical: the MANE Select row,
     or a canonical row that has no MANE Select value; mane; any) and whose biotype is in
     `biotypes`.
  2. Label, in this order (a later label overwrites an earlier one):
     synonymous        consequence matches `synonymous_consequences` and the SpliceAI score
                       is below `synonymous_max_spliceai` or missing
     other_missense    consequence matches `missense_consequences` or contains `splice_term`
     damaging_missense other_missense with REVEL >= `revel_threshold`, or CADD PHRED >=
                       `cadd_threshold`, or SpliceAI >= `damaging_missense_min_spliceai`;
                       or any row whose LOFTEE call is in `damaging_missense_lof_values`
     pLoF              LOFTEE call in `lof_values`, and either no consequence term contains
                       `splice_term`, or some term does not, or (all terms are splice terms
                       and) SpliceAI >= `min_splice_only_spliceai`
  3. Drop the label when the AF column is above `gnomad_af_threshold`.

The three SpliceAI cutoffs fall back to `spliceai_threshold` when unset, so configs that only
set `spliceai_threshold` keep working.
"""

import argparse
import sys

import pandas as pd
import yaml

DEFAULTS = {
    # columns (existing keys)
    'gnomad_af_col': 'gnomADe_AF',
    'cadd_col': 'CADD_PHRED',
    'cadd_raw_col': 'CADD_RAW',
    'lof_col': 'LoF',
    'consequence_col': 'Consequence',
    'revel_col': 'REVEL_score',
    'spliceai_pred_col': 'SpliceAI_pred',
    # columns (new keys; names as extract_vep_variants.py --<name>-col)
    'variant_col': '#Uploaded_variation',
    'gene_col': 'Gene',
    'symbol_col': 'SYMBOL',
    'mane_col': 'MANE_SELECT',
    'canonical_col': 'CANONICAL',
    'biotype_col': 'BIOTYPE',
    # thresholds (existing keys)
    'revel_threshold': 0.773,
    'cadd_threshold': 28.1,
    'spliceai_threshold': 0.2,
    'gnomad_af_threshold': 0.01,
    # SpliceAI cutoff per rule (new keys; null = spliceai_threshold)
    'synonymous_max_spliceai': None,
    'damaging_missense_min_spliceai': None,
    'min_splice_only_spliceai': None,
    # transcript and biotype filters (new keys)
    'transcripts': 'mane_or_canonical',      # mane_or_canonical | mane | any
    'canonical_value': 'YES',
    'biotypes': ['protein_coding'],          # [] = any biotype
    # LOFTEE calls (new keys)
    'lof_values': ['HC'],                    # -> pLoF
    'damaging_missense_lof_values': ['LC'],  # -> damaging_missense
    # consequence terms (new keys; substring match on the consequence value)
    'synonymous_consequences': ['synonymous_variant'],
    'missense_consequences': ['missense_variant', 'start_lost', 'stop_lost',
                              'inframe_insertion', 'inframe_deletion'],
    'splice_term': 'splice_',
    # SpliceAI plugin field layout (new keys)
    'spliceai_fields': ['symbol', 'DS_AG', 'DS_AL', 'DS_DG', 'DS_DL',
                        'DP_AG', 'DP_AL', 'DP_DG', 'DP_DL'],
    'spliceai_scores': ['DS_AG', 'DS_AL', 'DS_DG', 'DS_DL'],
}

LIST_KEYS = {'biotypes', 'lof_values', 'damaging_missense_lof_values', 'synonymous_consequences',
             'missense_consequences', 'spliceai_fields', 'spliceai_scores'}
FLOAT_KEYS = {'revel_threshold', 'cadd_threshold', 'spliceai_threshold', 'gnomad_af_threshold',
              'synonymous_max_spliceai', 'damaging_missense_min_spliceai',
              'min_splice_only_spliceai'}
SPLICEAI_CUTOFFS = ('synonymous_max_spliceai', 'damaging_missense_min_spliceai',
                    'min_splice_only_spliceai')
TRANSCRIPT_RULES = ('mane_or_canonical', 'mane', 'any')


def get_args():
    p = argparse.ArgumentParser(description='Generate BRaVa annotations and SAIGE group files from VEP output')
    p.add_argument('--input_tsv', required=True, help='Merged VEP annotations TSV (from merge_batches)')
    p.add_argument('--output_prefix', required=True, help='Batch name used to name output files')
    p.add_argument('--config', required=True, help='Plugins YAML; rules come from its group_files: section')
    p.add_argument('--output_dir', default='.', help='Output directory (default: current dir)')
    return p.parse_args()


def as_list(value):
    """A YAML list, or a comma-separated string ('' = empty list)."""
    if value is None:
        return []
    if isinstance(value, str):
        return [v.strip() for v in value.split(',') if v.strip()]
    return [str(v) for v in value]


def resolve_config(user_cfg):
    """Defaults + the group_files: section, with types checked and SpliceAI fallbacks applied."""
    user_cfg = user_cfg or {}
    unknown = sorted(set(user_cfg) - set(DEFAULTS))
    if unknown:
        sys.exit(f"ERROR: unknown group_files key(s): {', '.join(unknown)}. "
                 f"Known keys: {', '.join(sorted(DEFAULTS))}")
    cfg = dict(DEFAULTS)
    cfg.update(user_cfg)
    for key in LIST_KEYS:
        cfg[key] = as_list(cfg[key])
    for key in FLOAT_KEYS:
        if cfg[key] is not None:
            cfg[key] = float(cfg[key])
    for key in SPLICEAI_CUTOFFS:
        if cfg[key] is None:
            cfg[key] = cfg['spliceai_threshold']
    if cfg['transcripts'] not in TRANSCRIPT_RULES:
        sys.exit(f"ERROR: group_files transcripts must be one of {', '.join(TRANSCRIPT_RULES)}, "
                 f"not {cfg['transcripts']!r}")
    unknown_scores = [s for s in cfg['spliceai_scores'] if s not in cfg['spliceai_fields']]
    if unknown_scores or not cfg['spliceai_scores']:
        sys.exit(f"ERROR: group_files spliceai_scores {', '.join(unknown_scores) or '(empty)'} "
                 f"not in spliceai_fields {', '.join(cfg['spliceai_fields'])}")
    return cfg


def load_config(config_path):
    with open(config_path) as f:
        full = yaml.safe_load(f) or {}
    return resolve_config(full.get('group_files'))


def contains_any(series, terms):
    """True where the value contains any of the terms (plain substring match)."""
    hit = pd.Series(False, index=series.index)
    for term in terms:
        hit |= series.str.contains(term, na=False, regex=False)
    return hit


def check_columns(columns, cfg, input_tsv):
    """Exit if a column a rule needs is missing; warn about optional score columns."""
    required = [cfg['variant_col'], cfg['gene_col'], cfg['consequence_col']]
    if cfg['transcripts'] != 'any':
        required.append(cfg['mane_col'])
    if cfg['transcripts'] == 'mane_or_canonical':
        required.append(cfg['canonical_col'])
    if cfg['biotypes']:
        required.append(cfg['biotype_col'])
    missing = [c for c in required if c not in columns]
    if missing:
        sys.exit(f"ERROR: column(s) {', '.join(missing)} not in {input_tsv}; set the matching "
                 f"<name>_col key in group_files, or run VEP with --everything")
    optional = [cfg[k] for k in ('lof_col', 'revel_col', 'cadd_col', 'gnomad_af_col', 'spliceai_pred_col')]
    absent = [c for c in optional if c not in columns]
    if absent:
        print(f"WARNING: column(s) not in {input_tsv}: {', '.join(absent)}; "
              f"the rules that use them never match")


def make_new_annotations(input_tsv, cfg):
    variant_col = cfg['variant_col']
    gene_col = cfg['gene_col']
    gnomad_af_col = cfg['gnomad_af_col']
    cadd_col = cfg['cadd_col']
    cadd_raw_col = cfg['cadd_raw_col']
    lof_col = cfg['lof_col']
    consequence_col = cfg['consequence_col']
    revel_col = cfg['revel_col']
    spliceai_pred_col = cfg['spliceai_pred_col']
    mane_col = cfg['mane_col']
    canonical_col = cfg['canonical_col']
    splice_term = cfg['splice_term']

    dup_drop_cols = ['Uploaded_variation', gene_col, gnomad_af_col, lof_col,
                     consequence_col, revel_col, cadd_col, spliceai_pred_col]
    dup_drop_cols_present = None  # resolved after first chunk

    chunks = []
    before_genes = set()
    after_genes = set()

    for chunk in pd.read_table(input_tsv, sep='\t', low_memory=False, chunksize=500_000):
        if dup_drop_cols_present is None:
            check_columns(chunk.columns, cfg, input_tsv)
        chunk = chunk.mask(chunk == '-')
        chunk['Uploaded_variation'] = chunk[variant_col]
        chunk = chunk.dropna(subset=[gene_col])
        before_genes.update(chunk[gene_col])

        if cfg['transcripts'] == 'mane_or_canonical':
            mane_filter = ~pd.isnull(chunk[mane_col])
            canonical_filter = (chunk[canonical_col] == cfg['canonical_value']) & pd.isnull(chunk[mane_col])
            chunk = chunk[mane_filter | canonical_filter]
        elif cfg['transcripts'] == 'mane':
            chunk = chunk[~pd.isnull(chunk[mane_col])]
        after_genes.update(chunk[gene_col])

        if cfg['biotypes']:
            chunk = chunk[chunk[cfg['biotype_col']].isin(cfg['biotypes'])]

        if dup_drop_cols_present is None:
            dup_drop_cols_present = [c for c in dup_drop_cols if c in chunk.columns]

        chunks.append(chunk)
        del chunk

    dropped_genes = before_genes - after_genes
    print(f'Gene IDs before filter: {len(before_genes)}')
    print(f"Gene IDs after transcript filter ({cfg['transcripts']}): {len(after_genes)}")
    print(f'Dropped genes: {len(dropped_genes)}')

    df = pd.concat(chunks, ignore_index=True)
    del chunks

    print(f'Rows before dedup: {len(df):,}')
    df = df.drop_duplicates(subset=dup_drop_cols_present)
    print(f'Rows after dedup: {len(df):,}')

    df = df.set_index(['Uploaded_variation', gene_col])
    df.index.names = ['Uploaded_variation', 'Gene']

    check_dup = df[df.index.duplicated(keep=False)]
    if len(check_dup) > 0:
        print(check_dup)
        sys.exit('ERROR: Duplicate (variant, gene) pairs after filtering. '
                 'transcripts: mane_or_canonical or mane keeps one transcript per gene.')
    del check_dup

    if revel_col in df.columns:
        df[revel_col] = df[revel_col].apply(
            lambda x: max((float(v) for v in str(x).split(',') if v not in ('.', '')), default=float('nan'))
            if pd.notna(x) else x
        )
        revel = df[revel_col]
    else:
        revel = pd.Series(float('nan'), index=df.index)

    float_cols = [c for c in [cadd_raw_col, cadd_col, gnomad_af_col] if c in df.columns]
    df[float_cols] = df[float_cols].astype(float)
    lof = df[lof_col] if lof_col in df.columns else pd.Series(index=df.index, dtype=object)

    # SpliceAI score = max of the spliceai_scores fields; all-NaN if the column is absent
    if spliceai_pred_col in df.columns:
        fields = cfg['spliceai_fields']
        splice = df[spliceai_pred_col].str.split(pat='|', expand=True)
        if splice.shape[1] != len(fields):
            sys.exit(f"ERROR: {spliceai_pred_col} has {splice.shape[1]} '|'-separated fields, "
                     f"but group_files spliceai_fields lists {len(fields)}: {', '.join(fields)}")
        splice.columns = fields
        splice = splice.mask(splice == 'None')
        numeric = [f for f in fields if f in cfg['spliceai_scores'] or f.startswith(('DS_', 'DP_'))]
        splice[numeric] = splice[numeric].astype(float)
        splice['spliceai_ds'] = splice[cfg['spliceai_scores']].max(axis=1)
    else:
        splice = pd.DataFrame(index=df.index)
        splice['spliceai_ds'] = float('nan')

    brava_annots = pd.Series(dtype='str', index=df.index)
    consequence = df[consequence_col]

    # Synonymous
    syn_consequence = contains_any(consequence, cfg['synonymous_consequences'])
    syn_splice = (splice['spliceai_ds'] < cfg['synonymous_max_spliceai']) | pd.isna(splice['spliceai_ds'])
    brava_annots.loc[df.index[syn_consequence & syn_splice]] = 'synonymous'

    # Missense-type consequences
    is_splice = consequence.str.contains(splice_term, na=False, regex=False)
    missense_consequence = contains_any(consequence, cfg['missense_consequences']) | is_splice
    brava_annots.loc[df.index[missense_consequence]] = 'other_missense'

    # Damaging missense
    dm_revel = revel >= cfg['revel_threshold']
    dm_cadd = df[cadd_col] >= cfg['cadd_threshold'] if cadd_col in df.columns else pd.Series(False, index=df.index)
    dm_splice = splice['spliceai_ds'] >= cfg['damaging_missense_min_spliceai']
    dm_score = dm_revel | dm_cadd | dm_splice
    lc_loftee = lof.isin(cfg['damaging_missense_lof_values'])
    dm_mask = (missense_consequence & dm_score) | lc_loftee
    brava_annots.loc[df.index[dm_mask]] = 'damaging_missense'

    # pLoF
    splicing = df[is_splice].copy()
    splicing['Consequence_List'] = splicing[consequence_col].str.split(pat=',')
    not_only_splice_filter = splicing['Consequence_List'].apply(
        lambda x: any(splice_term not in e for e in x)
    )
    not_only_splice_idx = splicing.index[not_only_splice_filter]
    not_any_splice = ~is_splice
    only_splice = ~df.index.isin(not_only_splice_idx) & is_splice
    not_only_splice = df.index.isin(not_only_splice_idx)
    splice_only_ok = splice['spliceai_ds'] >= cfg['min_splice_only_spliceai']
    hc_plof = lof.isin(cfg['lof_values'])
    plof_mask = hc_plof & (not_any_splice | (only_splice & splice_only_ok) | not_only_splice)
    brava_annots.loc[df.index[plof_mask]] = 'pLoF'

    too_common = df[gnomad_af_col] > cfg['gnomad_af_threshold'] if gnomad_af_col in df.columns else pd.Series(False, index=df.index)
    brava_annots = brava_annots.mask(too_common)

    if spliceai_pred_col in df.columns:
        df = pd.concat([df, splice], axis=1)
    df.insert(0, 'annotation', brava_annots)

    need_cols = [c for c in [cfg['symbol_col'], 'annotation', gnomad_af_col, lof_col, consequence_col,
                              revel_col, cadd_col, 'spliceai_ds', spliceai_pred_col]
                 if c in df.columns or c == 'annotation']

    print(f'Final annotated rows: {len(df):,}')
    return df[need_cols], dropped_genes


def write_group_file(annot_df, output_prefix, output_dir):
    out_path = f'{output_dir}/{output_prefix}.saige_group_file.txt'
    annot_df = annot_df.dropna(subset=['annotation'])
    print(f'Genes with annotations: {len(annot_df.index.get_level_values("Gene").unique())}')

    gene_groups = pd.DataFrame(dtype=str, columns=['values'])
    annot_groups = pd.DataFrame(dtype=str, columns=['values'])

    for gene, sub_df in annot_df.groupby(level='Gene'):
        check_dup = sub_df[sub_df.index.duplicated(keep=False)]
        if len(check_dup) > 0:
            print(check_dup)
            sys.exit(f'ERROR: Duplicates in gene {gene}')
        variant_ids = sub_df.index.get_level_values('Uploaded_variation')
        gene_groups.loc[gene, 'values'] = '\t'.join(variant_ids)
        annot_groups.loc[gene, 'values'] = '\t'.join(sub_df['annotation'])

    gene_groups['row_type'] = 'var'
    annot_groups['row_type'] = 'anno'
    all_groups = (pd.concat([gene_groups, annot_groups])
                  .sort_values(by='row_type', ascending=False)
                  .sort_index(kind='stable'))

    with open(out_path, 'w') as f:
        for gene, row in all_groups.iterrows():
            f.write(f"{gene}\t{row['row_type']}\t{row['values']}\n")

    print(f'Wrote group file: {out_path}')


def main():
    args = get_args()
    cfg = load_config(args.config)
    print('Group-file rules: ' + ', '.join(f'{k}={cfg[k]}' for k in sorted(cfg)))

    annot_df, dropped_genes = make_new_annotations(args.input_tsv, cfg)

    brava_out = f'{args.output_dir}/{args.output_prefix}.brava_annotations.tsv'
    annot_df.to_csv(brava_out, sep='\t')
    print(f'Wrote BRaVa annotations: {brava_out}')

    dropped_out = f'{args.output_dir}/{args.output_prefix}.dropped_genes.txt'
    with open(dropped_out, 'w') as f:
        f.write('\n'.join(sorted(dropped_genes)))
    print(f'Wrote dropped genes: {dropped_out}')

    write_group_file(annot_df, args.output_prefix, args.output_dir)


if __name__ == '__main__':
    main()
