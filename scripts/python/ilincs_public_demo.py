#!/usr/bin/env python3
"""
Public iLINCS API demo (no API key required).
Queries selected REST endpoints and saves results under results/connectivity.
"""

import os
import sys
import json
import time
from pathlib import Path
import requests

API_BASE = os.getenv('ILINCS_API_BASE', 'http://www.ilincs.org/api')


def get_json(url, params=None):
    r = requests.get(url, params=params, timeout=60)
    r.raise_for_status()
    try:
        return r.json()
    except Exception:
        # Some endpoints might return plain numbers or text
        return r.text


def main():
    out_dir = Path('results/connectivity')
    out_dir.mkdir(parents=True, exist_ok=True)

    outputs = {}

    # 1) Count signatures
    url = f"{API_BASE}/SignatureMeta/count"
    outputs['SignatureMeta_count'] = get_json(url)

    # 2) Term search with synonyms in chemical perturbagen library (LIB_5)
    url = f"{API_BASE}/SignatureMeta/findTermWithSynonyms"
    params = {
        'term': 'vorinostat',
        'library': 'LIB_5',
        'limit': 25,
    }
    outputs['findTermWithSynonyms_vorinostat'] = get_json(url, params=params)

    # 3) Signature metadata example
    sig_id = os.getenv('ILINCS_EXAMPLE_SIG', 'LINCSCP_10260')
    url = f"{API_BASE}/SignatureMeta/{sig_id}"
    outputs['SignatureMeta_example'] = get_json(url)

    # 4) Find concordant signatures between a signature and a library
    url = f"{API_BASE}/SignatureMeta/findConcordantSignatures"
    params = {
        'sigID': sig_id,
        'lib': 'LIB_1'
    }
    outputs['findConcordantSignatures'] = get_json(url, params=params)

    # Save outputs separately and as a summary
    for key, data in outputs.items():
        with open(out_dir / f"real_api_{key}.json", 'w') as f:
            json.dump(data, f, indent=2)

    with open(out_dir / 'real_api_summary.json', 'w') as f:
        json.dump({'timestamp': time.time(), 'keys': list(outputs.keys())}, f, indent=2)

    # Print a brief summary to stdout
    n_count = outputs['SignatureMeta_count'] if isinstance(outputs['SignatureMeta_count'], (int, float)) else outputs['SignatureMeta_count']
    term_hits = len(outputs['findTermWithSynonyms_vorinostat']) if isinstance(outputs['findTermWithSynonyms_vorinostat'], list) else 0
    conc_hits = len(outputs['findConcordantSignatures']) if isinstance(outputs['findConcordantSignatures'], list) else 0
    print(f"SignatureMeta count: {n_count}; term hits: {term_hits}; concordant hits: {conc_hits}")


if __name__ == '__main__':
    main()

