#!/usr/bin/env python3
"""
Aggregate real iLINCS ranked results across libraries into a single
candidate list with a simple composite score.
Inputs (if present):
  - results/connectivity/real_ilincs_ranked_LIB_5.csv
  - results/connectivity/real_ilincs_ranked_LIB_6.csv
Output:
  - results/connectivity/real_ilincs_candidates.csv
"""

from pathlib import Path
import math
import pandas as pd


INPUT_FILES = [
    Path('results/connectivity/real_ilincs_ranked_LIB_5.csv'),
    Path('results/connectivity/real_ilincs_ranked_LIB_6.csv'),
]


def load_frames(paths):
    frames = []
    for p in paths:
        if p.exists():
            df = pd.read_csv(p)
            df['source'] = p.stem
            frames.append(df)
    return frames


def composite_score(min_similarity, best_p, occurrences):
    # More negative similarity is better; smaller p is better; more occurrences is better
    sim_component = -min_similarity  # since negative is good, invert sign
    p_component = -math.log10(best_p) if best_p > 0 else 50.0
    occ_component = occurrences
    # Weights tuned simply
    return 1.0 * sim_component + 0.5 * p_component + 0.2 * occ_component


def main():
    frames = load_frames(INPUT_FILES)
    if not frames:
        print('No ranked inputs found. Run ilincs_public_demo.py and ilincs_public_process.py first.')
        return
    df = pd.concat(frames, ignore_index=True)

    # Harmonize column names
    if 'compound' not in df.columns:
        print('Missing column "compound" in inputs; cannot aggregate.')
        return
    if 'similarity' not in df.columns:
        print('Missing column "similarity" in inputs; cannot aggregate.')
        return
    if 'pValue' not in df.columns:
        print('Missing column "pValue" in inputs; cannot aggregate.')
        return

    # Group by compound
    agg = (
        df.groupby('compound')
          .agg(
              min_similarity=('similarity', 'min'),
              best_p=('pValue', 'min'),
              occurrences=('compound', 'count'),
              cell_lines=('cellline', lambda s: sorted(set([str(x) for x in s if pd.notna(x)]))),
          )
          .reset_index()
    )
    agg['composite'] = [composite_score(r.min_similarity, r.best_p, r.occurrences) for r in agg.itertuples()]
    agg = agg.sort_values(by=['composite'], ascending=False)

    out_dir = Path('results/connectivity')
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / 'real_ilincs_candidates.csv'
    # Order columns
    cols = ['compound', 'composite', 'min_similarity', 'best_p', 'occurrences', 'cell_lines']
    agg[cols].to_csv(out_path, index=False)
    print(f'Wrote {len(agg)} candidates to {out_path}')


if __name__ == '__main__':
    main()

