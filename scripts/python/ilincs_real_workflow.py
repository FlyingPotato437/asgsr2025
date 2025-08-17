#!/usr/bin/env python3
"""
End-to-end real iLINCS workflow using only public endpoints:
- Create a differential signature from a public dataset via /ilincsR/LincsDataAnalysis
- Upload that signature to /SignatureMeta/uploadAndAnalyze to compute connectivity vs LIB_5
- Save results to results/connectivity

Note: This relies on iLINCS accepting a simple TSV signature payload.
"""

import json
from pathlib import Path
import requests

API_BASE = 'http://www.ilincs.org/api'


def post_form(url: str, data: dict):
    r = requests.post(url, data=data, timeout=90)
    r.raise_for_status()
    try:
        return r.json()
    except Exception:
        return r.text


def create_public_signature(dataset='EDS-1014', prop='ER', filterchk='ER:+,,,ER:-', includeORexclude=1):
    url = f"{API_BASE}/ilincsR/LincsDataAnalysis"
    payload = {
        'exp': dataset,
        'prop': prop,
        'filterchk': filterchk,
        'includeORexclude': includeORexclude,
    }
    return post_form(url, payload)


def upload_and_analyze(signature_tsv: str, lib='LIB_5'):
    url = f"{API_BASE}/SignatureMeta/uploadAndAnalyze"
    params = {'lib': lib}
    headers = {'Content-Type': 'text/plain'}
    r = requests.post(url, params=params, data=signature_tsv.encode('utf-8'), headers=headers, timeout=120)
    r.raise_for_status()
    return r.json()


def to_tsv_from_genes(genes_up, genes_down):
    # Minimal two-column format: gene	direction
    lines = ["gene\tdirection"]
    for g in genes_up:
        lines.append(f"{g}\tup")
    for g in genes_down:
        lines.append(f"{g}\tdown")
    return "\n".join(lines) + "\n"


def main():
    out_dir = Path('results/connectivity')
    out_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Create a differential signature from a public dataset
    resp = create_public_signature()
    with open(out_dir / 'public_signature_raw.json', 'w') as f:
        json.dump(resp, f, indent=2)

    # Heuristically extract up/down gene lists
    up, down = [], []
    if isinstance(resp, dict):
        # Common keys in iLINCS responses vary; try several possibilities
        # Try lists directly
        up = resp.get('up', []) or resp.get('upGenes', []) or []
        down = resp.get('down', []) or resp.get('downGenes', []) or []
        # Try nested data
        if not up and 'data' in resp and isinstance(resp['data'], dict):
            up = resp['data'].get('up', []) or resp['data'].get('upGenes', []) or []
            down = resp['data'].get('down', []) or resp['data'].get('downGenes', []) or []
        # Try arrays-of-objects with fields
        if not up and 'data' in resp and isinstance(resp['data'], list):
            # try to read items with fields gene/direction
            for item in resp['data']:
                gene = item.get('gene') or item.get('gene_symbol') or item.get('symbol')
                direction = str(item.get('direction', '')).lower()
                if gene and direction in {'up','down'}:
                    (up if direction=='up' else down).append(gene)

    # If still empty, bail gracefully
    if not up and not down:
        print('Could not parse up/down genes from public signature response; saved raw JSON for review.')
        return

    # Step 2: Upload signature and analyze against LIB_5
    tsv = to_tsv_from_genes(up, down)
    result = upload_and_analyze(tsv, lib='LIB_5')
    with open(out_dir / 'upload_and_analyze_result.json', 'w') as f:
        json.dump(result, f, indent=2)

    # Normalize results to a CSV
    try:
        import pandas as pd
        items = result.get('data', result) if isinstance(result, dict) else result
        if isinstance(items, list) and items:
            df = pd.DataFrame(items)
            keep = [c for c in ['compound','cellline','time','concentration','similarity','pValue','signatureid','lincspertid','perturbagenID'] if c in df.columns]
            if keep:
                df = df.sort_values(by=['similarity','pValue'], ascending=[True, True])
                df[keep].to_csv(out_dir / 'real_ilincs_ranked_upload_LIB_5.csv', index=False)
                print('Saved ranked results to results/connectivity/real_ilincs_ranked_upload_LIB_5.csv')
            else:
                print('Upload-and-analyze returned unexpected schema; see JSON file.')
        else:
            print('Upload-and-analyze returned no list items; see JSON file.')
    except Exception as e:
        print('Failed to write ranked CSV:', e)


if __name__ == '__main__':
    main()

