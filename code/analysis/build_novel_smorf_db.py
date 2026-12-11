#!/usr/bin/env python
"""Protein database of Comprehensive smORFs with no exact match in the mouse
UniProt reference proteome (UP000000589, 2026_03: Swiss-Prot + TrEMBL).

    python code/analysis/build_novel_smorf_db.py [--combined results/catalog] [--out results/novel_smorf_db]

Comprehensive smORF = is_smorf and orf_set primary/comprehensive in at least one run
(the 27,088-ORF catalogue). Dropped: blastoff_class sp_identical / tr_identical (the
protein is exactly a UniProt sequence). Everything else is kept, including near-identical,
truncated, extended and partial hits; blastoff_class is in each header so these can be
filtered. One record per pan_id. Sequences are as in orfs.csv: the literal first residue of
near-cognate starts (no Met substitution), no stop.

Writes <out>/smorfs_no_exact_uniprot_match.{fasta,csv} (no exact match) and
<out>/smorfs_no_uniprot_hit.{fasta,csv} (blastoff_class novel: no UniProt hit of any kind).
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

COLS = ['pan_id', 'tissue', 'tissues', 'comprehensive_in', 'primary_in', 'chrom', 'start', 'end',
        'strand', 'host_gene_name', 'gene_id', 'orf_set', 'smorf_type', 'general_smorf_type',
        'is_smorf', 'aa_length', 'blastoff_class', 'blastoff_acc', 'blastoff_gene', 'aa_seq']
EXACT = {'sp_identical', 'tr_identical'}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--combined', default=str(rp.CATALOG))
    ap.add_argument('--out', default=str(rp.NOVEL_DB))
    a = ap.parse_args()

    d = pd.read_csv(Path(a.combined) / 'orfs.csv', usecols=COLS, low_memory=False)
    comp = d[d.orf_set.isin(['primary', 'comprehensive']) & d.is_smorf.astype(str).eq('True')]
    u = comp.drop_duplicates('pan_id').sort_values('pan_id')
    # combine_results.py checked these are identical in every run; re-assert for the fields used
    for col in ('aa_seq', 'blastoff_class', 'smorf_type'):
        assert comp.groupby('pan_id')[col].nunique().max() <= 1, f'{col} differs between runs'
    novel = u[~u.blastoff_class.isin(EXACT)]

    out = Path(a.out)
    out.mkdir(exist_ok=True)
    stem = 'smorfs_no_exact_uniprot_match'
    write(novel, out / stem)
    strict = novel[novel.blastoff_class.eq('novel')]
    write(strict, out / 'smorfs_no_uniprot_hit')

    print(f'Comprehensive smORFs: {len(u):,}; exact UniProt matches dropped: '
          f'{u.blastoff_class.isin(EXACT).sum():,}; written: {len(novel):,} '
          f'({novel.aa_seq.nunique():,} distinct sequences) -> {out}/{stem}.*')
    print(f'strict (no UniProt hit): {len(strict):,} ({strict.aa_seq.nunique():,} distinct sequences) '
          f'-> {out}/smorfs_no_uniprot_hit.*')
    print(novel.blastoff_class.value_counts().to_string())


def write(df, stem):
    keep = ['pan_id', 'chrom', 'start', 'end', 'strand', 'host_gene_name', 'gene_id', 'smorf_type',
            'general_smorf_type', 'aa_length', 'blastoff_class', 'blastoff_acc', 'blastoff_gene',
            'tissues', 'comprehensive_in', 'primary_in', 'aa_seq']
    df[keep].to_csv(f'{stem}.csv', index=False)
    with open(f'{stem}.fasta', 'w') as fh:
        for r in df.itertuples():
            gene = r.host_gene_name if isinstance(r.host_gene_name, str) else 'NA'
            primary = r.primary_in if isinstance(r.primary_in, str) else 'none'
            fh.write(f'>{r.pan_id} type={r.smorf_type} uniprot={r.blastoff_class} '
                     f'len={r.aa_length} loc={r.chrom}:{r.start + 1}-{r.end}({r.strand}) '
                     f'gene={gene} comprehensive_in={r.comprehensive_in} primary_in={primary}\n')
            seq = r.aa_seq
            fh.write('\n'.join(seq[i:i + 60] for i in range(0, len(seq), 60)) + '\n')


if __name__ == '__main__':
    main()
