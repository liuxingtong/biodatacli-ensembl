# 图检索优化：Ensembl 单库（2026-11-19）

## 改了什么

1. **基因答案沿边走到下游三层。** 原来 `get_facts(gene)` 只回基因节点自身属性加基因级 xref；现在按 `has_transcript → has_translation → xref` 一次 join 走完，产出 `transcript_count / translation / protein_length / UniProtKB·PDB·CCDS / GO·Reactome·KEGG·EC`，每条挂在正确的 `scale` 上。边在索引里本来就有，只是检索没走。
2. **跨层去重。** 同一个 accession 会同时挂在基因、转录本、蛋白三层，按 `entity + accession` 只报一次。
3. **null 拆成三态。** `not_found`（ID 不存在）、`not_reported`（ID 存在但源文件没记录这一层）、有值。之前"这个基因没有结构"和"这个基因不存在"返回的是同一个答案。
4. **证据分级按值定，不按查询定。** PDB 条目 `experimental`，注释 `computational`，adapter 自己算出来的聚合 `inferred`；`derived_from` 写明经过的节点。
5. **每条事实带 `file:row` 的 locator 和 `build_id`。** 跨 walk 出来的事实也一样。

没做的：同义符号别名表还没建，1 条同名基因（S017）仍会解析到另一个基因；索引结构没动，仍是 SQLite，加的是查询不是存储。

## 指标

同一套 216 条查询，gold 全部从冻结输入（GFF3 / pep FASTA / BioMart）独立算出，不取 adapter 输出。

查询构成：单实体 40、交叉引用 40、跨尺度链 40、GO 30、不存在 20、未报告 20、数据集 6、陷阱 20；gold 事实 2775 条。

| 轴 | 指标 | 优化前 | 优化后 | 说明 |
|---|---|---|---|---|
| 准 | Fact Precision | 0.9919 | 0.9996 | 只统计 gold 能判的事实 |
| 准 | ID Resolution Acc | 0.9947 | 0.9947 | 149/150，未动 |
| 准 | Cross-scale Link Acc | 0.00 | 1.00 | 跨尺度边原来一条都不返回 |
| 全 | Fact Recall | 0.0440 | 0.9996 | 122 → 2774 条命中 |
| 全 | Query Hit Rate | 0.5267 | 0.9933 | 79 → 149 条查询有答案 |
| 全 | Scale-chain Completeness | 0.00 | 1.00 | 尺度链每层都检出 |
| 全 | Dataset Coverage | 1.00 | 1.00 | 未动 |
| 诚 | Source Validity | 1.00 | 1.00 | 引用的来源都存在 |
| 诚 | Hallucination Rate | 0.0021 | 0.0001 | 1 条值错（同名基因），非编造 |
| 诚 | Correct Null Rate | 0.3333 | 1.00 | 只对"不存在"，现在三态全对 |
| 诚 | Provenance Acc | 1.00 | 1.00 | 跨 walk 出来的事实也带 locator |
| 寸 | Evidence Grading Acc | 1.00\* | 1.00 | \*优化前没有 PDB 事实返回，空集上算的 |
| 寸 | Overclaim Rate | 0.00 | 0.00 | 派生事实没有被标成 `experimental` |
| 寸 | Trap Correctness | 0.00 | 1.00 | "有实验结构吗"以前答非所问 |

事实量：482 → 7840。新增 `translation` 1850、`protein_length` 1850、`go_term` 1822、`pathway` 605、`transcript_count` 150、`ec_number` 14。

## 复现

```bash
# 优化后（当前代码）
python3 bench/graph_eval.py --tag after

# 优化前（改前的代码副本 + 同一个索引）
cd ../biodatacli && git stash && python3 bench/graph_eval.py --tag baseline
```

artefact：`runs/graph_eval_{baseline,after}.json`。

## 回归

`contract/conformance.py` 70/70、`bench/run.py` 32/32（准/诚/寸 全过）、`tests` 26/26、`bridge/smoke.py` 23/23。`acceptance_mcp.py` 需要 `mcp<2`，本机没装且无网络，未跑。
