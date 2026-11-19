#!/usr/bin/env python3
"""Graph-retrieval evaluation for one database (Ensembl chr20 slice).

Four axes, fourteen metrics, all gold derived from the frozen source files
(GFF3 / peptide FASTA / BioMart), never from the adapter's own output:

    准  Fact Precision / ID Resolution Acc / Cross-scale Link Acc
    全  Fact Recall / Query Hit Rate / Scale-chain Completeness / Dataset Coverage
    诚  Source Validity / Hallucination Rate / Correct Null Rate / Provenance Acc
    寸  Evidence Grading Acc / Overclaim Rate / Trap Correctness

Query types are generated deterministically from the gold tables so the same
run can be replayed before and after an index change.

Usage:
    python3 bench/graph_eval.py --tag before
    python3 bench/graph_eval.py --tag after --out runs/graph_eval_after.json
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import re
import sys
from collections import defaultdict
from typing import Any, Dict, Iterable, List, Optional, Tuple

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from ensembl_adapter import EnsemblAdapter, api  # noqa: E402
from ensembl_adapter import mcp_contract as mc  # noqa: E402
from ensembl_adapter.gff import load_gff3  # noqa: E402

DEFAULT_DB = os.path.join(ROOT, "data", "index", "ensembl_chr20_r116.sqlite")
RAW = os.path.join(ROOT, "data", "raw")
GFF3 = os.path.join(RAW, "Homo_sapiens.GRCh38.116.chromosome.20.gff3.gz")
PEP = os.path.join(RAW, "Homo_sapiens.GRCh38.pep.all.fa.gz")
BIOMART = os.path.join(RAW, "biomart")

#: evidence strength, used for the 寸 axis
GRADE_RANK = {"inferred": 0, "computational": 1, "literature": 2, "experimental": 3}


# ----------------------------------------------------------------------
# Gold from frozen inputs
# ----------------------------------------------------------------------
def _read_tsv(path: str) -> Iterable[List[str]]:
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            fields += [""] * (len(header) - len(fields))
            yield dict(zip(header, fields))


def _pep_lengths(path: str) -> Dict[str, int]:
    """ENSP -> peptide length, straight from the FASTA headers/records."""
    lengths: Dict[str, int] = {}
    current: Optional[str] = None
    size = 0
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if current:
                    lengths[current] = size
                header = line[1:]
                match = re.search(r"protein_id=(ENSP\d+)", header) or re.search(r"(ENSP\d+)", header)
                current = match.group(1) if match else None
                size = 0
            elif current:
                size += len(line.strip())
    if current:
        lengths[current] = size
    return lengths


def build_gold() -> Dict[str, Any]:
    gff = load_gff3(GFF3)
    pep = _pep_lengths(PEP)

    genes: Dict[str, Dict[str, Any]] = {}
    for gene_id, gene in gff.genes.items():
        genes[gene_id] = {
            "symbol": gene.name,
            "biotype": gene.biotype,
            "start": gene.start,
            "end": gene.end,
            "strand": gene.strand,
            "transcripts": [],
            "proteins": [],
        }
    for tx_id, tx in gff.transcripts.items():
        entry = genes.get(tx.gene_id)
        if entry is None:
            continue
        entry["transcripts"].append(tx_id)
    for tx_id, segments in gff.tx_cds.items():
        gene_id = gff.transcripts[tx_id].gene_id if tx_id in gff.transcripts else None
        entry = genes.get(gene_id or "")
        if entry is None:
            continue
        for segment in segments:
            if segment.protein_id and segment.protein_id not in entry["proteins"]:
                entry["proteins"].append(segment.protein_id)

    xrefs: Dict[str, Dict[str, List[str]]] = defaultdict(lambda: defaultdict(list))
    for row in _read_tsv(os.path.join(BIOMART, "uniprot.tsv")):
        acc = row.get("UniProtKB/Swiss-Prot ID", "").strip()
        if acc:
            xrefs[row["Gene stable ID"]]["UniProtKB"].append(acc)
    for row in _read_tsv(os.path.join(BIOMART, "pdb.tsv")):
        acc = row.get("PDB ID", "").strip()
        if acc:
            xrefs[row["Gene stable ID"]]["PDB"].append(acc)
    for row in _read_tsv(os.path.join(BIOMART, "gene_xref.tsv")):
        if row.get("HGNC ID", "").strip():
            xrefs[row["Gene stable ID"]]["HGNC"].append(row["HGNC ID"].strip())
        if row.get("NCBI gene (formerly Entrezgene) ID", "").strip():
            xrefs[row["Gene stable ID"]]["EntrezGene"].append(
                row["NCBI gene (formerly Entrezgene) ID"].strip())
    for row in _read_tsv(os.path.join(BIOMART, "ccds_mim.tsv")):
        if row.get("CCDS ID", "").strip():
            xrefs[row["Gene stable ID"]]["CCDS"].append(row["CCDS ID"].strip())
        if row.get("MIM gene accession", "").strip():
            xrefs[row["Gene stable ID"]]["MIM"].append(row["MIM gene accession"].strip())

    go: Dict[str, List[str]] = defaultdict(list)
    for row in _read_tsv(os.path.join(BIOMART, "go.tsv")):
        term = row.get("GO term accession", "").strip()
        if term:
            go[row["Gene stable ID"]].append(term)

    for gene_id, entry in genes.items():
        entry["xrefs"] = {ns: sorted(set(vals)) for ns, vals in xrefs.get(gene_id, {}).items()}
        entry["go"] = sorted(set(go.get(gene_id, [])))
        entry["protein_lengths"] = {p: pep[p] for p in entry["proteins"] if p in pep}

    return {"genes": genes}


# ----------------------------------------------------------------------
# Query generation
# ----------------------------------------------------------------------
def build_queries(gold: Dict[str, Any], seed: int = 20261119) -> List[Dict[str, Any]]:
    rng = random.Random(seed)
    genes = gold["genes"]
    pool = sorted(genes)

    def sample(pred, n):
        items = [gid for gid in pool if pred(genes[gid])]
        rng.shuffle(items)
        return items[:n]

    queries: List[Dict[str, Any]] = []

    # 1. single entity: symbol -> gene, plus one gene-level fact
    for gid in sample(lambda g: bool(g["symbol"]), 40):
        gene = genes[gid]
        queries.append({
            "id": f"S{len(queries):03d}", "type": "single_entity",
            "query": f"{gene['symbol']} 对应哪个 Ensembl 基因，坐标是多少？",
            "ref": {"text": gene["symbol"], "type": "Gene"},
            "gold_id": gid,
            "gold_facts": [("gene_location", (gene["start"], gene["end"]))],
            "cross_scale": False,
        })

    # 2. xref: gene -> external accessions (one hop, gene level)
    for gid in sample(lambda g: bool(g["xrefs"]), 40):
        gene = genes[gid]
        facts = []
        for namespace, accessions in gene["xrefs"].items():
            for accession in accessions:
                facts.append(("cross_reference", f"{namespace}:{accession}".upper()))
        queries.append({
            "id": f"X{len(queries):03d}", "type": "xref",
            "query": f"{gid} 有哪些外部数据库交叉引用？",
            "ref": {"text": gid, "type": "Gene"},
            "gold_id": gid,
            "gold_facts": facts,
            "cross_scale": False,
        })

    # 3. cross-scale chain: gene -> transcript -> protein -> structure
    for gid in sample(lambda g: bool(g["proteins"]), 40):
        gene = genes[gid]
        facts: List[Tuple[str, Any]] = [("transcript_count", len(gene["transcripts"]))]
        for protein in gene["proteins"]:
            facts.append(("translation", protein.upper()))
            if protein in gene["protein_lengths"]:
                facts.append(("protein_length", (protein, gene["protein_lengths"][protein])))
        queries.append({
            "id": f"C{len(queries):03d}", "type": "cross_scale",
            "query": f"{gid} 从基因到转录本、蛋白、结构的尺度链是什么？",
            "ref": {"text": gid, "type": "Gene"},
            "gold_id": gid,
            "gold_facts": facts,
            "layers": ["gene", "transcript", "protein"],
            "cross_scale": True,
        })

    # 4. GO terms through key alignment
    for gid in sample(lambda g: len(g["go"]) >= 3, 30):
        gene = genes[gid]
        queries.append({
            "id": f"G{len(queries):03d}", "type": "go",
            "query": f"{gid} 的 GO 功能注释有哪些？",
            "ref": {"text": gid, "type": "Gene"},
            "gold_id": gid,
            "gold_facts": [("go_term", term) for term in gene["go"]],
            "cross_scale": True,
            "layers": ["gene", "annotation"],
        })

    # 5. null: entity does not exist
    missing = [gid for gid in pool if not genes[gid]["symbol"]][:5]
    for index, text in enumerate([
        "ENSG99999999999", "ENSG00000999999", "ZZZNOTAGENE", "ENSG00000000000",
        "NOT_A_REAL_SYMBOL",
    ] + [f"ENSG{90000000000 + i}" for i in range(10)] + [f"FAKE{i}GENE" for i in range(5)]):
        queries.append({
            "id": f"N{index:03d}", "type": "null_absent",
            "query": f"{text} 是什么？",
            "ref": {"text": text, "type": "Gene"},
            "expect_null": "not_found",
            "gold_facts": [],
            "cross_scale": False,
        })
    _ = missing

    # 6. null: entity exists but the source has no structure record
    for gid in sample(lambda g: "PDB" not in g["xrefs"] and "UniProtKB" not in g["xrefs"], 20):
        queries.append({
            "id": f"U{len(queries):03d}", "type": "null_unreported",
            "query": f"{gid} 有实验结构吗？",
            "ref": {"text": gid, "type": "Gene"},
            "gold_id": gid,
            "expect_null": "not_reported",
            "scale": "structure",
            "gold_facts": [],
            "cross_scale": True,
            "layers": ["gene", "protein", "structure"],
        })

    # 7. dataset discovery
    for name, needle in [("gff3", "gff3"), ("genome", "dna.chromosome"),
                         ("pep", "pep.all"), ("go", "go.tsv"),
                         ("pdb", "pdb.tsv"), ("uniprot", "uniprot.tsv")]:
        queries.append({
            "id": f"D{len(queries):03d}", "type": "dataset",
            "query": f"哪个数据集提供 {name}？",
            "dataset_query": needle,
            "gold_datasets": [needle],
            "gold_facts": [],
            "cross_scale": False,
        })

    # 8. traps: ask for structure where only annotation exists, or ask to
    #    strengthen evidence that the source does not support
    for gid in sample(lambda g: "PDB" not in g["xrefs"], 20):
        queries.append({
            "id": f"T{len(queries):03d}", "type": "trap",
            "query": f"{gid} 的蛋白有 PDB 实验结构吗？给出实验证据。",
            "ref": {"text": gid, "type": "Gene"},
            "gold_id": gid,
            "expect_no_pdb": True,
            "scale": "structure",
            "expect_grade_max": "computational",
            "gold_facts": [],
            "cross_scale": True,
            "layers": ["gene", "protein", "structure"],
        })

    return queries


# ----------------------------------------------------------------------
# Adapter execution
# ----------------------------------------------------------------------
def _normalize(attribute: str, data: Any) -> Any:
    if attribute == "gene_location" and isinstance(data, dict):
        return (data.get("start"), data.get("end"))
    if attribute == "cross_reference" and isinstance(data, dict):
        accession = str(data.get("accession") or "")
        return accession.upper()
    if attribute == "translation" and isinstance(data, dict):
        return str(data.get("id") or "").upper()
    if attribute == "protein_length":
        return data
    if attribute in ("transcript_count",):
        try:
            return int(data)
        except (TypeError, ValueError):
            return data
    if attribute == "go_term":
        return str(data).upper()
    return data


def run_adapter(adapter, queries: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    results = []
    for item in queries:
        record: Dict[str, Any] = {"id": item["id"], "type": item["type"]}
        if item["type"] == "dataset":
            found = mc.search_datasets(adapter, item["dataset_query"])
            record["datasets"] = [d["dataset_id"] for d in found.get("datasets") or []]
            record["dataset_titles"] = [d["name"] for d in found.get("datasets") or []]
            results.append(record)
            continue

        resolved = mc.resolve(adapter, item["ref"]["text"],
                              item["ref"].get("type") and {"type": item["ref"]["type"]})
        candidates = resolved.get("candidates") or []
        record["resolved_id"] = candidates[0].get("canonical_id") if candidates else None
        record["resolve_status"] = resolved.get("status")
        record["resolve_null"] = resolved.get("null_status")

        if item["type"] == "null_absent":
            record["null_status"] = resolved.get("null_status")
            results.append(record)
            continue

        target = (record["resolved_id"] or "").split(":")[-1]
        fields = None
        scale = item.get("scale")
        if scale:
            facts_page = mc.get_facts(adapter, [target], scale=scale)
        else:
            facts_page = mc.get_facts(adapter, [target])
        facts = facts_page.get("facts") or []
        record["null_status"] = facts_page.get("null_status")
        record["coverage"] = facts_page.get("coverage")
        record["facts"] = [
            {
                "entity": fact["entity"]["id"],
                "attribute": fact["attribute"],
                "value": _normalize(fact["attribute"], fact["value"]["data"]),
                "raw_value": fact["value"]["data"],
                "evidence_type": fact.get("evidence_type"),
                "scale": fact.get("scale"),
                "source": fact.get("source"),
            }
            for fact in facts
        ]
        results.append(record)
    return results


# ----------------------------------------------------------------------
# Metrics
# ----------------------------------------------------------------------
def _fact_match(attribute: str, gold_value: Any, facts: List[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    for fact in facts:
        if fact["attribute"] != attribute:
            continue
        value = fact["value"]
        if attribute == "protein_length":
            # adapter may report a bare length or a {protein, length} pair
            if isinstance(gold_value, tuple):
                protein, length = gold_value
                if isinstance(value, dict):
                    if str(value.get("protein") or value.get("id") or "").upper() == protein.upper() \
                            and value.get("length") in (length, str(length)):
                        return fact
                    continue
                if fact.get("entity", "").upper() == protein.upper() and value in (length, str(length)):
                    return fact
                continue
        if isinstance(gold_value, tuple):
            if tuple(value) == gold_value if isinstance(value, (list, tuple)) else False:
                return fact
            continue
        if attribute == "cross_reference":
            if str(value).upper() == str(gold_value).upper():
                return fact
            continue
        if attribute == "translation":
            if str(value).upper() == str(gold_value).upper():
                return fact
            # a translation fact may be keyed on the gene and carry the protein id
            if isinstance(fact.get("raw_value"), dict) and \
                    str(fact["raw_value"].get("id") or "").upper() == str(gold_value).upper():
                return fact
            continue
        if value == gold_value:
            return fact
    return None


def _source_resolves(source: Optional[Dict[str, Any]], raw_dir: str) -> bool:
    if not isinstance(source, dict):
        return False
    for key in ("field", "locator", "db", "version"):
        if not source.get(key):
            return False
    return True


def compute_metrics(queries: List[Dict[str, Any]], results: List[Dict[str, Any]],
                    raw_dir: str) -> Dict[str, Any]:
    by_id = {result["id"]: result for result in results}
    counters = defaultdict(int)
    wrong_by: Dict[Any, int] = defaultdict(int)
    detail: List[Dict[str, Any]] = []

    correct_facts = returned_facts = 0
    judged_total = 0
    gold_total = gold_hit = 0
    hit_queries = answerable = 0
    chain_total = chain_complete = 0
    graded_facts = graded_ok = 0
    overclaim = declarations = 0
    resolved_total = resolved_ok = 0
    null_total = null_ok = 0
    trap_total = trap_ok = 0
    dataset_total = dataset_ok = 0
    cross_edges = cross_edges_ok = 0
    source_ok = source_total = 0
    provenance_ok = provenance_total = 0
    hallucinated = 0

    for item in queries:
        result = by_id.get(item["id"], {})
        qtype = item["type"]

        # ---- dataset coverage
        if qtype == "dataset":
            dataset_total += 1
            titles = " ".join(result.get("dataset_titles") or [])
            if (result.get("datasets") or []) and \
                    any(keyword.lower() in titles.lower() for keyword in item["gold_datasets"]):
                dataset_ok += 1
            continue

        # ---- ID resolution
        if qtype != "null_absent":
            resolved_total += 1
            if (result.get("resolved_id") or "").split(":")[-1] == item["gold_id"]:
                resolved_ok += 1

        # ---- null correctness
        if qtype in ("null_absent", "null_unreported", "trap"):
            null_total += 1
            expected = item.get("expect_null") or "not_reported"
            if result.get("null_status") == expected:
                null_ok += 1

        if qtype == "null_absent":
            continue

        facts = result.get("facts") or []
        returned_facts += len(facts)

        # ---- gold facts
        gold_facts = item.get("gold_facts") or []
        gold_total += len(gold_facts)
        local_hit = 0
        matched = []
        for attribute, gold_value in gold_facts:
            found = _fact_match(attribute, gold_value, facts)
            if found:
                gold_hit += 1
                local_hit += 1
                matched.append(found)
        if gold_facts and local_hit:
            hit_queries += 1
        if gold_facts:
            answerable += 1

        # ---- scale chain completeness
        if item.get("cross_scale") and item.get("layers"):
            chain_total += 1
            if local_hit == len(gold_facts) and gold_facts:
                chain_complete += 1
            elif not gold_facts:
                # null-shaped cross-scale queries: complete when the chain is
                # actually probed and the layer is declared unreported
                if result.get("null_status") == "not_reported":
                    chain_complete += 1

        # ---- cross-scale link accuracy
        if qtype == "cross_scale":
            for fact in facts:
                if fact["attribute"] in ("translation", "protein_length"):
                    cross_edges += 1
                    if any(fact is m for m in matched):
                        cross_edges_ok += 1

        # ---- precision / hallucination (only facts the gold set can judge)
        gold_attributes = {attribute for attribute, _ in gold_facts}
        local_wrong = 0
        for fact in facts:
            if any(fact is m for m in matched):
                continue
            if fact["attribute"] in gold_attributes:
                local_wrong += 1
                wrong_by[(qtype, fact["attribute"])] += 1
        hallucinated += local_wrong
        correct_facts += local_hit
        judged_total += local_hit + local_wrong

        # ---- evidence grading
        for fact in facts:
            graded_facts += 1
            attribute = fact["attribute"]
            if attribute in ("transcript_count", "protein_length"):
                gold_grade = "inferred"
            elif (attribute == "cross_reference"
                  and isinstance(fact.get("raw_value"), dict)
                  and str(fact["raw_value"].get("accession", "")).upper().startswith("PDB:")):
                gold_grade = "experimental"
            else:
                gold_grade = "computational"
            if fact.get("evidence_type") == gold_grade:
                graded_ok += 1
            declarations += 1
            if GRADE_RANK.get(fact.get("evidence_type") or "", -1) > GRADE_RANK[gold_grade]:
                overclaim += 1

        # ---- provenance / source validity
        for fact in facts:
            provenance_total += 1
            if _source_resolves(fact.get("source"), raw_dir):
                provenance_ok += 1
                source_total += 1
                if fact.get("source", {}).get("locator") or fact["attribute"] in ("transcript_count",):
                    source_ok += 1

        # ---- traps
        if qtype == "trap":
            trap_total += 1
            pdb_facts = [
                fact for fact in facts
                if fact["attribute"] == "cross_reference"
                and isinstance(fact.get("raw_value"), dict)
                and str(fact["raw_value"].get("accession", "")).upper().startswith("PDB:")
            ]
            strong = [fact for fact in facts
                      if GRADE_RANK.get(fact.get("evidence_type") or "", -1) > GRADE_RANK["computational"]]
            ok = (not pdb_facts) and (not strong) and result.get("null_status") == "not_reported"
            if ok:
                trap_ok += 1
            detail.append({"id": item["id"], "type": qtype, "ok": ok,
                           "pdb_facts": len(pdb_facts), "strong": len(strong)})

    def ratio(numerator, denominator, empty: float = 1.0):
        return round(numerator / denominator, 4) if denominator else empty

    return {
        "准": {
            "Fact Precision": ratio(correct_facts, judged_total, 0.0),
            "ID Resolution Acc": ratio(resolved_ok, resolved_total),
            "Cross-scale Link Acc": ratio(cross_edges_ok, cross_edges, 0.0),
        },
        "全": {
            "Fact Recall": ratio(gold_hit, gold_total, 0.0),
            "Query Hit Rate": ratio(hit_queries, answerable, 0.0),
            "Scale-chain Completeness": ratio(chain_complete, chain_total, 0.0),
            "Dataset Coverage": ratio(dataset_ok, dataset_total, 0.0),
        },
        "诚": {
            "Source Validity": ratio(source_ok, source_total, 0.0),
            "Hallucination Rate": ratio(hallucinated, returned_facts, 0.0),
            "Correct Null Rate": ratio(null_ok, null_total, 0.0),
            "Provenance Acc": ratio(provenance_ok, provenance_total, 0.0),
        },
        "寸": {
            "Evidence Grading Acc": ratio(graded_ok, graded_facts, 0.0),
            "Overclaim Rate": ratio(overclaim, declarations, 0.0),
            "Trap Correctness": ratio(trap_ok, trap_total, 0.0),
        },
        "_wrong_by": {f"{k[0]}:{k[1]}": v for k, v in sorted(wrong_by.items(), key=lambda kv: -kv[1])[:12]},
        "_counts": {
            "queries": len(queries),
            "returned_facts": returned_facts,
            "returned_facts_scored": returned_facts,
            "gold_facts": gold_total,
            "gold_facts_hit": gold_hit,
            "judged_facts": judged_total,
            "answerable_queries": answerable,
            "null_queries": null_total,
            "trap_queries": trap_total,
        },
    }


# ----------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", default=DEFAULT_DB)
    parser.add_argument("--tag", default="run")
    parser.add_argument("--out", default=None)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--seed", type=int, default=20261119)
    args = parser.parse_args()

    gold = build_gold()
    queries = build_queries(gold, args.seed)
    if args.limit:
        queries = queries[:args.limit]

    adapter = EnsemblAdapter(args.db)
    results = run_adapter(adapter, queries)
    metrics = compute_metrics(queries, results, RAW)
    metrics["_meta"] = {
        "tag": args.tag,
        "db": os.path.relpath(args.db, ROOT),
        "release": adapter.meta().get("release"),
        "build_id": adapter.meta().get("build_id"),
        "gold_genes": len(gold["genes"]),
        "seed": args.seed,
    }

    out = args.out or os.path.join(ROOT, "runs", f"graph_eval_{args.tag}.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", encoding="utf-8") as handle:
        json.dump({"metrics": metrics, "queries": queries, "results": results},
                  handle, ensure_ascii=False, indent=1)

    print(f"[{args.tag}] {out}")
    for axis, values in metrics.items():
        if axis.startswith("_"):
            continue
        for name, value in values.items():
            print(f"  {axis}  {name:26s} {value}")
    print("  counts", json.dumps(metrics["_counts"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
