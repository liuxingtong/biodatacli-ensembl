# 图索引的边类型：Ensembl 单库（2026-11-19）

技术方案把图索引的边分成两类：**来源断言的边**（`has_transcript`、`uniprot_xref` 这类，能追到原始记录）和**相似边**（方案第 2 页那三类）。下面按方案的三类各给一个实现，再补 Ensembl 自己的特色边。

## 三类通用相似边

| 方案里的类别 | 本库实现 | 方法标识 | 用什么算 |
|---|---|---|---|
| 表征相似度（模型 embedding） | `sim_representation` | `kmer3-cosine` | 规范蛋白序列的 3-mer 哈希向量（1024 维，L2 归一），cosine 取 top-10 |
| 功能相似度（文本 embedding） | `sim_function` | `tfidf-genedesc` | 基因描述文本的 TF-IDF 向量，cosine 取 top-10 |
| 数据匹配相似度（序列/结构比对） | `sim_sequence` | `kmer4-jaccard` | 4-mer 集合 Jaccard（Mash 式无比对估计），≥0.05 取 top-10 |

**表征相似度这一格现在是替身。** 方案要求模型 embedding，本机没有 ESM2 权重也没外网，所以先用 3-mer 哈希向量占位；条目里写的是 `kmer3-cosine`，不是 `esm2`，不冒充。换模型只改 `sim_build.hash_vector` 一处，边表结构、分数语义、检索路径都不用动。它的 P@10 只有 0.043，正说明这个替身偏弱，不能拿它当功能召回用。

## Ensembl 特色边

| 边类型 | 定义 | 现状 |
|---|---|---|
| `shared_pathway` | 两个基因在同一条 KEGG/Reactome 通路上，按共同通路数排序 | 2,609 条，307 个基因 |
| `genomic_overlap` | 基因组区间重叠（反义/嵌套基因） | 71 条，62 个基因 |
| `shared_ccds` | 两个基因的转录本指向同一 CCDS 记录 | 1 条 |
| `isoform_shared_exon` | 两个基因的转录本复用同一条 exon 记录 | **0 条**：chr20 切片里每条 exon 记录只属于一个基因，这是数据的真实情况，不是漏建 |

## 边的可信度和用途

边只在自己能核实的前提下才算数。抽样 60 条逐条重算：序列边用 4-mer Jaccard 复算（误差 1e-3 内），重叠边用区间复算，通路边回 crosswalk 查共同通路。

| 边类型 | 边数 | 覆盖基因 | 边有效率 | P@10 | R@10 |
|---|---|---|---|---|---|
| `sim_function` | 18,465 | 1,907 | 1.00 | 0.129 | 0.468 |
| `sim_representation` | 5,480 | 548 | 1.00 | 0.043 | 0.395 |
| `shared_pathway` | 2,609 | 307 | 1.00 | 0.055 | 0.451 |
| `sim_sequence` | 108 | 76 | 1.00 | 0.428 | 0.597 |
| `genomic_overlap` | 71 | 62 | 1.00 | 0.086 | 0.069 |
| `shared_ccds` | 1 | 1 | 1.00 | — | — |
| `isoform_shared_exon` | 0 | 0 | — | — | — |
| **合计** | **26,734** | — | 1.00 | — | — |

P@10 / R@10 是**注释迁移**：把某基因的 GO 项藏起来，用它的 top-10 邻居的 GO 去预测，比对藏在源文件里的真值。这是唯一一个不拿边自己的分数量自己的指标。

读法：

- `sim_sequence` 质量最高（P@10 0.43），但只覆盖 76 个基因——chr20 切片太小，14-3-3 这类家族的其他成员不在本染色体上，家族内邻居建不出来。
- `sim_function` 覆盖最广（1,907/1,972），P@10 0.13 但 R@10 0.47：作为候选生成够用，不能当判定。
- `sim_representation` 现有替身偏弱，只能做粗排。
- `genomic_overlap` R@10 0.069：邻居本来就不功能相关，符合预期；这条边的用途是找反义/嵌套转录，不是找功能相似。
- 三类相似边的分数**不能互相相加**：方案第 15 页明确禁止把 BM25、向量相似度和序列比对分数直接相加，这里只保留各路排名。

## 检索侧

```python
api.neighbors(adapter, "ENSG00000166913", ["sim_function"], "out", 10)
api.neighbors(adapter, "ENSG00000166913", ["has_transcript", "sim_function"], "out", 10)  # 混查
```

返回条目带 `edge.score`、`edge.method`、`edge.params`，`source.field` 写 `derived: <method>`，locator 指向 `sim.sqlite:<relation>`。相似边不在来源断言的边表里，是独立的派生索引 `data/index/sim.sqlite`，可随时用 `build_sim.py` 重建（6 秒）。

`capabilities()` 现在把边分成两组返回：`edge_types.asserted` 与 `edge_types.similarity`，并给出 `similarity.methods`、`build_id`、每类边数。没有相似索引时这几类边不会出现在 `relations` 里——不声明不存在的能力。

延迟 p50 0.98 ms、p95 1.06 ms；不存在的节点返回 `not_found` + 0 条，不会退化成"空列表=没有相似项"。

## 复现

```bash
python3 build_sim.py                     # 建相似边（6 s）
python3 bench/sim_eval.py --tag after    # 边有效率 + 注释迁移
python3 bench/sim_eval.py --tag before --no-sim   # 无相似边时的基线
```

## 还没做

1. `sim_representation` 换真模型（ESM2 / 蛋白语言模型）后重测 P@10，现在这版只能当粗排。
2. 结构相似度：切片里只有 4DNK 一个结构，没法建链级相似边；要等 PDB 库那侧提供。
3. 相似边的阈值是拍出来的（0.05 / top-10），没有按任务调过；M6 要优化边选择的话，这里是可以调的旋钮。
