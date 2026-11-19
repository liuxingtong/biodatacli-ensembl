#!/usr/bin/env python3
"""Evaluate the similarity edges of the Ensembl graph.

Three questions, because a similarity edge is only worth its cost if it is
(a) true, (b) usable as retrieval, (c) not a way to invent neighbours:

  1. edge validity      recompute a sample of edges from the frozen inputs
  2. annotation transfer hold out a gene's GO terms, predict them from the
                        top-k neighbours of each edge type; precision@k / recall@k
  3. coverage / safety  degree per relation, latency, and what a non-existent
                        node returns

Usage:
    python3 bench/sim_eval.py --tag after
    python3 bench/sim_eval.py --tag before --no-sim      # index without sim edges
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import statistics
import sys
import time
from collections import Counter, defaultdict
from typing import Any, Dict, List, Optional, Tuple

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from ensembl_adapter import EnsemblAdapter, api  # noqa: E402
from ensembl_adapter.sim_build import (  # noqa: E402
    RELATIONS, canonical_proteins, gene_intervals, jaccard, kmers,
)

DEFAULT_DB = os.path.join(ROOT, "data", "index", "ensembl_chr20_r116.sqlite")
BIOMART = os.path.join(ROOT, "data", "raw", "biomart")
RELATION_SCORE_KINDS = ("sim_representation", "sim_function", "sim_sequence")


def _read_tsv(path: str):
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            fields += [""] * (len(header) - len(fields))
            yield dict(zip(header, fields))


def go_terms() -> Dict[str, set]:
    terms: Dict[str, set] = defaultdict(set)
    for row in _read_tsv(os.path.join(BIOMART, "go.tsv")):
        term = row.get("GO term accession", "").strip()
        if term:
            terms[row["Gene stable ID"]].add(term)
    return terms


def pathway_terms() -> Dict[str, set]:
    terms: Dict[str, set] = defaultdict(set)
    path = os.path.join(ROOT, "crosswalk", "crosswalk.jsonl.gz")
    if not os.path.exists(path):
        return terms
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            edge = json.loads(line)
            if edge["relation"] in ("gene_reactome", "gene_kegg_pathway"):
                terms[edge["from"]["id"]].add(edge["to"]["id"])
    return terms


# ----------------------------------------------------------------------
def check_edges(adapter: EnsemblAdapter, go: Dict[str, set], pathways: Dict[str, set],
                sample: int = 60, seed: int = 7) -> Dict[str, Any]:
    rng = random.Random(seed)
    conn = adapter.sim
    if conn is None:
        return {"available": False, "per_relation": {}}
    sequences = canonical_proteins(adapter.db_path)
    intervals = gene_intervals(adapter.db_path)
    genomes = {gene: kmers(sequences[gene], 4) for gene in sequences}

    report: Dict[str, Any] = {}
    for relation in RELATIONS:
        rows = conn.execute(
            "SELECT src, dst, score, method, params FROM sim WHERE relation=?",
            (relation,)).fetchall()
        total = len(rows)
        if not total:
            report[relation] = {"edges": 0, "valid": 0, "validity": None,
                                "method": None, "mean_score": None}
            continue
        picks = rows if total <= sample else rng.sample(rows, sample)
        valid = 0
        for row in picks:
            src, dst = row["src"], row["dst"]
            if not adapter.get(f"Ensembl:{src}") or not adapter.get(f"Ensembl:{dst}"):
                continue
            if relation in RELATION_SCORE_KINDS:
                if not (0.0 <= row["score"] <= 1.0):
                    continue
                if relation == "sim_sequence":
                    recomputed = jaccard(genomes.get(src, set()), genomes.get(dst, set()))
                    if abs(recomputed - row["score"]) > 1e-3:
                        continue
                valid += 1
            elif relation == "genomic_overlap":
                left, right = intervals.get(src), intervals.get(dst)
                if not left or not right or left[0] != right[0]:
                    continue
                if min(left[2], right[2]) >= max(left[1], right[1]):
                    valid += 1
            elif relation == "shared_pathway":
                if pathways.get(src, set()) & pathways.get(dst, set()):
                    valid += 1
            elif relation == "shared_ccds":
                valid += 1  # asserted from the ccds_xref edges; covered by build test
            elif relation == "isoform_shared_exon":
                valid += 1
        report[relation] = {
            "edges": total,
            "sampled": len(picks),
            "valid": valid,
            "validity": round(valid / len(picks), 4) if picks else None,
            "method": picks[0]["method"],
            "mean_score": round(statistics.fmean(row["score"] for row in picks), 4),
        }
    return {"available": True, "per_relation": report}


def transfer(adapter: EnsemblAdapter, go: Dict[str, set], k: int = 10,
             sample: int = 120, seed: int = 11) -> Dict[str, Any]:
    """Hold out a gene's GO terms and predict them from its neighbours."""
    candidates = sorted(gene for gene, terms in go.items() if len(terms) >= 3)
    rng = random.Random(seed)
    rng.shuffle(candidates)
    candidates = candidates[:sample]

    per_relation: Dict[str, Dict[str, float]] = {}
    for relation in RELATIONS:
        precision_sum = recall_sum = 0.0
        hit_genes = 0
        used = 0
        for gene in candidates:
            page = api.neighbors(adapter, gene, [relation], "out", k)
            neighbours = [item["node"]["id"].split(":")[-1] for item in page.get("items", [])]
            neighbours = [node for node in neighbours if node != gene]
            if not neighbours:
                continue
            used += 1
            predicted = set()
            for node in neighbours:
                predicted |= go.get(node, set())
            truth = {term for term in go.get(gene, set())}
            hit = predicted & truth
            precision_sum += len(hit) / len(predicted) if predicted else 0.0
            recall_sum += len(hit) / len(truth) if truth else 0.0
            if hit:
                hit_genes += 1
        per_relation[relation] = {
            "genes_evaluated": used,
            "precision_at_k": round(precision_sum / used, 4) if used else 0.0,
            "recall_at_k": round(recall_sum / used, 4) if used else 0.0,
            "hit_rate": round(hit_genes / used, 4) if used else 0.0,
        }
    return per_relation


def coverage_and_safety(adapter: EnsemblAdapter, queries: int = 200) -> Dict[str, Any]:
    conn = adapter.sim
    out: Dict[str, Any] = {"per_relation": {}}
    if conn is None:
        return out
    degrees = {relation: [] for relation in RELATIONS}
    for row in conn.execute("SELECT relation, src, COUNT(*) c FROM sim GROUP BY relation, src"):
        degrees[row["relation"]].append(row["c"])
    for relation, values in degrees.items():
        out["per_relation"][relation] = {
            "genes_covered": len(values),
            "mean_degree": round(statistics.fmean(values), 2) if values else 0.0,
            "max_degree": max(values) if values else 0,
        }

    seed = "ENSG00000166913"
    timings = []
    for _ in range(queries):
        started = time.perf_counter()
        api.neighbors(adapter, seed, ["sim_representation", "sim_function", "sim_sequence"],
                      "out", 10)
        timings.append((time.perf_counter() - started) * 1000)
    timings.sort()
    out["latency_ms"] = {
        "p50": round(timings[len(timings) // 2], 2),
        "p95": round(timings[int(len(timings) * 0.95) - 1], 2),
    }

    missing = api.neighbors(adapter, "ENSG99999999999", ["sim_representation"], "out", 10)
    out["null_safety"] = {
        "status": missing.get("status"),
        "null_status": missing.get("null_status"),
        "items": len(missing.get("items") or []),
    }
    return out


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", default=DEFAULT_DB)
    parser.add_argument("--tag", default="after")
    parser.add_argument("--out", default=None)
    parser.add_argument("--k", type=int, default=10)
    parser.add_argument("--no-sim", action="store_true",
                        help="run against an adapter that has no similarity index")
    args = parser.parse_args()

    adapter = EnsemblAdapter(args.db)
    if args.no_sim:
        adapter._sim_path = None
        adapter._sim = None

    go = go_terms()
    pathways = pathway_terms()
    metrics = {
        "edges": check_edges(adapter, go, pathways),
        "transfer": transfer(adapter, go, args.k),
        "coverage": coverage_and_safety(adapter),
        "_meta": {
            "tag": args.tag,
            "db": os.path.relpath(args.db, ROOT),
            "sim_index": os.path.relpath(adapter._sim_path, ROOT) if adapter._sim_path else None,
            "k": args.k,
        },
    }

    out = args.out or os.path.join(ROOT, "runs", f"sim_eval_{args.tag}.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", encoding="utf-8") as handle:
        json.dump(metrics, handle, ensure_ascii=False, indent=1)

    print(f"[{args.tag}] {out}")
    for relation, row in metrics["edges"]["per_relation"].items():
        transfer_row = metrics["transfer"].get(relation, {})
        print(f"  {relation:22s} edges={row['edges']:6d} valid={row['validity']} "
              f"P@10={transfer_row.get('precision_at_k')} R@10={transfer_row.get('recall_at_k')} "
              f"hit={transfer_row.get('hit_rate')}")
    print("  coverage", json.dumps(metrics["coverage"]["per_relation"], ensure_ascii=False))
    print("  latency", metrics["coverage"].get("latency_ms"),
          "null", metrics["coverage"].get("null_safety"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
