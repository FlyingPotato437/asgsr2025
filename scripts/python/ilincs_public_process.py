#!/usr/bin/env python3
"""
Process saved public iLINCS concordance results into ranked CSVs.
"""

from pathlib import Path
import json
import pandas as pd


def process_concordance_json(json_path: Path, out_csv: Path, reverse_only: bool = True) -> int:
    with open(json_path, 'r') as f:
        data = json.load(f)
    if not isinstance(data, list) or not data:
        return 0
    df = pd.DataFrame(data)
    # Normalize column names
    if 'similarity' in df.columns:
        # Negative similarity = reversal
        if reverse_only:
            df = df[df['similarity'] < 0].copy()
        df = df.sort_values(by=['similarity', 'pValue'], ascending=[True, True])
    # Save selected fields
    keep = [c for c in ['signatureid','compound','cellline','tissue','time','concentration','similarity','pValue','lincspertid','perturbagenID'] if c in df.columns]
    df[keep].to_csv(out_csv, index=False)
    return len(df)


def main():
    in_dir = Path('results/connectivity')
    out_dir = in_dir
    count = 0
    for lib in ['LIB_5','LIB_6']:
        in_json = in_dir / f'real_api_concordant_{lib}.json'
        if in_json.exists():
            out_csv = out_dir / f'real_ilincs_ranked_{lib}.csv'
            n = process_concordance_json(in_json, out_csv)
            print(f"{lib}: wrote {n} rows to {out_csv}")
            count += n
    if count == 0:
        print("No concordance files found to process.")


if __name__ == '__main__':
    main()

