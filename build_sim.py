#!/usr/bin/env python3
"""Build the similarity side index for the Ensembl graph.

    python3 build_sim.py                       # data/index/sim.sqlite
    python3 build_sim.py --k 20 --min-similarity 0.05
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ensembl_adapter.sim_build import build  # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DB = os.path.join(ROOT, "data", "index", "ensembl_chr20_r116.sqlite")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", default=DEFAULT_DB)
    parser.add_argument("--out", default=os.path.join(ROOT, "data", "index", "sim.sqlite"))
    parser.add_argument("--k", type=int, default=10)
    parser.add_argument("--min-similarity", type=float, default=0.05)
    args = parser.parse_args()
    print(json.dumps(build(args.db, args.out, args.k, args.min_similarity),
                     indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
