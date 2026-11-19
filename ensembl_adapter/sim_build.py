"""Similarity edges for the Ensembl graph index.

The graph is not only "what the source asserts" (``has_transcript``,
``uniprot_xref``); it also carries the three similarity families the platform
design asks for, plus the ones that only make sense inside Ensembl:

    sim_representation   表征相似度  hashed k-mer vector of the canonical
                                     protein, cosine  (``kmer3-cosine``)
    sim_function         功能相似度  TF-IDF over the gene description text,
                                     cosine  (``tfidf-genedesc``)
    sim_sequence         数据匹配    Jaccard of the 5-mer sets, i.e. an
                                     alignment-free sequence identity estimate
                                     (``kmer5-jaccard``, Mash-style)
    isoform_shared_exon              two genes whose transcripts reuse the
                                     same exon record
    genomic_overlap                  two genes whose intervals overlap
    shared_pathway                   two genes on the same KEGG/Reactome pathway

Every edge stores the method and its parameters, so a neighbour can be
recomputed and a reader can tell a model score from a source assertion.  The
index is a separate SQLite file; it is derived data and can be rebuilt from
the same frozen inputs at any time.

Build:
    python3 build_sim.py --db data/index/ensembl_chr20_r116.sqlite \
                         --out data/index/sim.sqlite
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import sqlite3
import time
from collections import Counter, defaultdict
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

RELATIONS = (
    "sim_representation",
    "sim_function",
    "sim_sequence",
    "isoform_shared_exon",
    "shared_ccds",
    "genomic_overlap",
    "shared_pathway",
)

#: relations whose score is a similarity in [0, 1]
SIMILARITY_RELATIONS = RELATIONS[:3]

SCHEMA = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE sim (
    src      TEXT NOT NULL,
    dst      TEXT NOT NULL,
    relation TEXT NOT NULL,
    score    REAL NOT NULL,
    method   TEXT NOT NULL,
    params   TEXT,
    PRIMARY KEY (src, dst, relation)
);
CREATE INDEX sim_src ON sim(src, relation, score DESC);
CREATE INDEX sim_dst ON sim(dst, relation, score DESC);
"""

TOKEN_RE = re.compile(r"[A-Za-z][A-Za-z0-9\-]{2,}")
STOPWORDS = {
    "the", "and", "for", "with", "from", "that", "this", "which", "into",
    "source", "hgnc", "symbol", "acc", "gene", "protein", "ensembl",
}


# ----------------------------------------------------------------------
# Vectors
# ----------------------------------------------------------------------
def hash_vector(sequence: str, k: int = 3, dims: int = 1024) -> np.ndarray:
    """Hashed k-mer counts, L2 normalised: a cheap sequence representation."""
    vector = np.zeros(dims, dtype=np.float32)
    if len(sequence) < k:
        return vector
    for index in range(len(sequence) - k + 1):
        kmer = sequence[index:index + k]
        digest = hashlib.blake2b(kmer.encode(), digest_size=8).digest()
        vector[int.from_bytes(digest, "big") % dims] += 1.0
    norm = float(np.linalg.norm(vector))
    return vector / norm if norm else vector


def kmers(sequence: str, k: int = 5) -> set:
    if len(sequence) < k:
        return set()
    return {sequence[index:index + k] for index in range(len(sequence) - k + 1)}


def jaccard(left: set, right: set) -> float:
    if not left or not right:
        return 0.0
    inter = len(left & right)
    return inter / float(len(left) + len(right) - inter)


def tokenize(text: str) -> List[str]:
    return [token.lower() for token in TOKEN_RE.findall(text or "")
            if token.lower() not in STOPWORDS]


def tfidf_matrix(documents: List[List[str]]) -> np.ndarray:
    vocabulary: Dict[str, int] = {}
    df: Counter = Counter()
    for tokens in documents:
        for token in set(tokens):
            if token not in vocabulary:
                vocabulary[token] = len(vocabulary)
            df[token] += 1
    total = max(1, len(documents))
    matrix = np.zeros((len(documents), max(1, len(vocabulary))), dtype=np.float32)
    for row, tokens in enumerate(documents):
        counts = Counter(tokens)
        for token, count in counts.items():
            column = vocabulary.get(token)
            if column is None:
                continue
            matrix[row, column] = (1.0 + math.log(count)) * math.log(total / (1.0 + df[token]))
    norms = np.linalg.norm(matrix, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    return matrix / norms


def topk(matrix: np.ndarray, index: int, k: int, ids: Sequence[str]) -> List[Tuple[str, float]]:
    scores = matrix @ matrix[index]
    scores = np.nan_to_num(scores)
    order = np.argsort(-scores)
    out: List[Tuple[str, float]] = []
    for position in order:
        if position == index:
            continue
        score = float(scores[position])
        if score <= 0:
            break
        out.append((ids[position], score))
        if len(out) >= k:
            break
    return out


# ----------------------------------------------------------------------
# Build
# ----------------------------------------------------------------------
def canonical_proteins(index_path: str) -> Dict[str, str]:
    """gene stable id -> the sequence of its longest protein product."""
    conn = sqlite3.connect("file:" + os.path.abspath(index_path) + "?mode=ro", uri=True)
    rows = conn.execute(
        "SELECT g.stable_id AS gene, p.stable_id AS protein, p.length AS length"
        " FROM node g"
        " JOIN edge e1 ON e1.src=g.node_id AND e1.relation='has_transcript'"
        " JOIN node t ON t.node_id=e1.dst"
        " JOIN edge e2 ON e2.src=t.node_id AND e2.relation='has_translation'"
        " JOIN node p ON p.node_id=e2.dst"
        " WHERE g.kind='gene'"
    ).fetchall()
    best: Dict[str, Tuple[int, str]] = {}
    for gene, protein, length in rows:
        length = length or 0
        if gene not in best or length > best[gene][0]:
            best[gene] = (length, protein)
    sequences: Dict[str, str] = {}
    for gene, (_length, protein) in best.items():
        row = conn.execute("SELECT seq FROM seq WHERE seq_id=?", (protein,)).fetchone()
        if row and row[0]:
            sequences[gene] = row[0]
    conn.close()
    return sequences


def gene_descriptions(gff_path: str) -> Dict[str, str]:
    from .gff import load_gff3
    data = load_gff3(gff_path)
    return {gene_id: (gene.description or gene.name or "")
            for gene_id, gene in data.genes.items()}


def gene_intervals(index_path: str) -> Dict[str, Tuple[str, int, int]]:
    conn = sqlite3.connect("file:" + os.path.abspath(index_path) + "?mode=ro", uri=True)
    rows = conn.execute(
        "SELECT stable_id, seq_region, start, end FROM node WHERE kind='gene'").fetchall()
    conn.close()
    return {row[0]: (row[1], row[2], row[3]) for row in rows
            if row[1] and row[2] and row[3]}


def shared_exons(index_path: str) -> List[Tuple[str, str, str]]:
    """gene pairs that reuse the same exon record (alternative splicing)."""
    conn = sqlite3.connect("file:" + os.path.abspath(index_path) + "?mode=ro", uri=True)
    rows = conn.execute(
        "SELECT t.stable_id AS transcript, t2.stable_id AS gene, ei.exon_id"
        " FROM exon_instance ei"
        " JOIN node t2 ON t2.kind='gene'"
        " JOIN edge e1 ON e1.dst=t2.node_id AND e1.relation='has_transcript'"
        " JOIN node t ON t.node_id=e1.dst AND t.stable_id=ei.transcript_id"
    ).fetchall()
    conn.close()
    by_exon: Dict[str, set] = defaultdict(set)
    for _transcript, gene, exon in rows:
        by_exon[exon].add(gene)
    pairs = []
    for exon, genes in by_exon.items():
        if len(genes) < 2:
            continue
        ordered = sorted(genes)
        for i in range(len(ordered)):
            for j in range(i + 1, len(ordered)):
                pairs.append((ordered[i], ordered[j], exon))
    return pairs


def shared_ccds(index_path: str) -> List[Tuple[str, str, str]]:
    """gene pairs whose transcripts point at the same CCDS record."""
    conn = sqlite3.connect("file:" + os.path.abspath(index_path) + "?mode=ro", uri=True)
    rows = conn.execute(
        "SELECT g.stable_id AS gene, d.global_id AS ccds"
        " FROM node g"
        " JOIN edge e1 ON e1.src=g.node_id AND e1.relation='has_transcript'"
        " JOIN node t ON t.node_id=e1.dst"
        " JOIN edge e2 ON e2.src=t.node_id AND e2.relation='ccds_xref'"
        " JOIN node d ON d.node_id=e2.dst"
        " WHERE g.kind='gene'").fetchall()
    conn.close()
    by_ccds: Dict[str, set] = defaultdict(set)
    for gene, ccds in rows:
        by_ccds[ccds].add(gene)
    pairs: List[Tuple[str, str, str]] = []
    for ccds, genes in by_ccds.items():
        if len(genes) < 2:
            continue
        ordered = sorted(genes)
        for i in range(len(ordered)):
            for j in range(i + 1, len(ordered)):
                pairs.append((ordered[i], ordered[j], ccds))
    return pairs


def top_per_gene(pairs: List[Tuple[str, str, str]], relation: str, method: str,
                 k: int) -> List[Tuple[str, str, str, float, str, Dict[str, object]]]:
    """Collapse many shared terms into the k strongest gene-pair edges."""
    counts: Dict[Tuple[str, str], List[str]] = defaultdict(list)
    for gene, other, term in pairs:
        counts[(gene, other)].append(term)
    by_gene: Dict[str, List[Tuple[str, int, List[str]]]] = defaultdict(list)
    for (gene, other), terms in counts.items():
        by_gene[gene].append((other, len(terms), terms))
    edges = []
    for gene, items in by_gene.items():
        items.sort(key=lambda item: (-item[1], item[0]))
        for other, count, terms in items[:k]:
            edges.append((gene, other, relation, float(count), method,
                          {"shared": sorted(terms)[:5], "count": count}))
    return edges


def shared_pathways(crosswalk_path: str) -> List[Tuple[str, str, str]]:
    pairs: List[Tuple[str, str, str]] = []
    if not os.path.exists(crosswalk_path):
        return pairs
    opener = gzip.open if crosswalk_path.endswith(".gz") else open
    by_term: Dict[str, set] = defaultdict(set)
    with opener(crosswalk_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            edge = json.loads(line)
            if edge["relation"] not in ("gene_reactome", "gene_kegg_pathway"):
                continue
            term = edge["to"]["id"]
            by_term[term].add(edge["from"]["id"])
    for term, genes in by_term.items():
        ordered = sorted(genes)
        for i in range(len(ordered)):
            for j in range(i + 1, len(ordered)):
                pairs.append((ordered[i], ordered[j], term))
    return pairs


def build(index_path: str, out_path: str, k_sim: int = 10,
          min_similarity: float = 0.05, candidates: int = 200) -> Dict[str, object]:
    started = time.time()
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(index_path))))
    sequences = canonical_proteins(index_path)
    descriptions = gene_descriptions(
        os.path.join(root, "data", "raw", "Homo_sapiens.GRCh38.116.chromosome.20.gff3.gz"))

    # functional similarity is text-only, so it also covers genes without a
    # protein product; representation and sequence need a sequence
    text_ids = sorted(set(descriptions))
    gene_ids = sorted(set(sequences))
    text_position = {gene: index for index, gene in enumerate(text_ids)}

    representation = np.vstack([hash_vector(sequences[gene]) for gene in gene_ids])
    documents = [tokenize(descriptions[gene]) for gene in text_ids]
    functional = tfidf_matrix(documents)

    edges: List[Tuple[str, str, str, float, str, Dict[str, object]]] = []
    stats: Dict[str, int] = defaultdict(int)

    for index, gene in enumerate(gene_ids):
        for other, score in topk(representation, index, k_sim, gene_ids):
            edges.append((gene, other, "sim_representation", round(score, 4),
                          "kmer3-cosine", {"k": 3, "dims": 1024}))
            stats["sim_representation"] += 1
    for index, gene in enumerate(text_ids):
        for other, score in topk(functional, index, k_sim, text_ids):
            edges.append((gene, other, "sim_function", round(score, 4),
                          "tfidf-genedesc", {"tokens": len(documents[index])}))
            stats["sim_function"] += 1

    # sequence identity: candidates from the cheap representation, exact
    # 5-mer Jaccard for the shortlist (alignment-free, Mash-style)
    kmer_sets = {gene: kmers(sequences[gene], 4) for gene in gene_ids}
    for index, gene in enumerate(gene_ids):
        shortlist = [other for other, _score in topk(representation, index, candidates, gene_ids)]
        scored = []
        for other in shortlist:
            score = jaccard(kmer_sets[gene], kmer_sets[other])
            if score >= min_similarity:
                scored.append((other, score))
        scored.sort(key=lambda item: (-item[1], item[0]))
        for other, score in scored[:k_sim]:
            edges.append((gene, other, "sim_sequence", round(score, 4),
                          "kmer4-jaccard", {"k": 4, "min": min_similarity}))
            stats["sim_sequence"] += 1

    intervals = gene_intervals(index_path)
    overlap: Dict[Tuple[str, str], int] = defaultdict(int)
    ordered = sorted(intervals)
    for i, gene in enumerate(ordered):
        chrom, start, end = intervals[gene]
        for other in ordered[i + 1:]:
            ochrom, ostart, oend = intervals[other]
            if ochrom != chrom or ostart > end:
                break
            shared = min(end, oend) - max(start, ostart) + 1
            if shared > 0:
                overlap[(gene, other)] += shared
    for (gene, other), shared in overlap.items():
        edges.append((gene, other, "genomic_overlap", float(shared), "interval-overlap",
                      {"bp": shared}))
        stats["genomic_overlap"] += 1

    for gene, other, exon in shared_exons(index_path):
        edges.append((gene, other, "isoform_shared_exon", 1.0, "shared-exon-record",
                      {"exon": exon}))
        stats["isoform_shared_exon"] += 1

    pathway_edges = top_per_gene(
        shared_pathways(os.path.join(root, "crosswalk", "crosswalk.jsonl.gz")),
        "shared_pathway", "shared-pathway-id", k_sim)
    edges.extend(pathway_edges)
    stats["shared_pathway"] = len(pathway_edges)

    ccds_edges = top_per_gene(shared_ccds(index_path), "shared_ccds",
                              "shared-ccds-id", k_sim)
    edges.extend(ccds_edges)
    stats["shared_ccds"] = len(ccds_edges)

    if os.path.exists(out_path):
        os.remove(out_path)
    conn = sqlite3.connect(out_path)
    conn.executescript(SCHEMA)
    conn.executemany(
        "INSERT OR REPLACE INTO sim(src,dst,relation,score,method,params)"
        " VALUES (?,?,?,?,?,?)",
        [(src, dst, relation, score, method, json.dumps(params, sort_keys=True))
         for src, dst, relation, score, method, params in edges])
    meta = {
        "format": "ensembl-sim-m1",
        "build_id": hashlib.sha256(
            "|".join(sorted({f"{s}>{d}:{r}" for s, d, r, *_ in edges})).encode()
        ).hexdigest()[:16],
        "built_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "genes_with_sequence": len(gene_ids),
        "genes_with_text": len(text_ids),
        "edges": len(edges),
        "relations": json.dumps(stats, sort_keys=True),
        "k": k_sim,
        "min_similarity": min_similarity,
    }
    conn.executemany("INSERT INTO meta(key,value) VALUES (?,?)", list(meta.items()))
    conn.commit()
    conn.close()
    return {**meta, "seconds": round(time.time() - started, 1)}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--db", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--k", type=int, default=10)
    parser.add_argument("--min-similarity", type=float, default=0.05)
    args = parser.parse_args()
    result = build(args.db, args.out, args.k, args.min_similarity)
    print(json.dumps(result, indent=1, ensure_ascii=False))
