# 对象存储方案：原始数据不进服务器磁盘

**目标**：服务器只保留 adapter 代码与 M2–M4 代码；Ensembl 的原始数据（GFF3/FASTA/BioMart/KEGG）
全部放在 S3 桶里，按需读取。这样换版本、加库、扩容量都不依赖服务器磁盘。

现状：chr20 切片需要 49 MB 原始数据 + 96 MB 索引；全基因组需要 967 MB 原始数据 + 3.26 GB
索引（2,622,629 节点 / 6,782,632 边）。这两份都要搬走。

---

## 一、先分清两类东西

| 类别 | 例子 | 放哪 | 理由 |
|---|---|---|---|
| **原始数据** | GFF3、基因组 FASTA、肽段 FASTA、BioMart TSV、KEGG link | **只放 S3** | 体积大、不可变、按 release 归档 |
| **派生索引** | 节点表、邻接表、ID 表、序列偏移表 | **S3 分片 + 本地 LRU 缓存** | 由原始数据确定性生成，可随时重建 |
| **代码与配置** | `ensembl_adapter/`、M2–M4、`capabilities.json`、manifest | 服务器磁盘（很小） | 需要版本管理，不是数据 |

关键判断：**“不落盘”指原始数据不落盘，不是指索引也完全不落盘**。索引要么放本地（简单），要么分片后放
S3（彻底）。下面两条路径都给，建议先走 A，再按需升 B。

---

## 二、S3 布局（不可变快照 + manifest）

```
s3://<bucket>/ensembl/
  release-116/
    manifest.json                     # 版本、文件清单、sha256、size、retrieved_at
    raw/
      Homo_sapiens.GRCh38.116.gff3.bgz         # bgzip，可随机读
      Homo_sapiens.GRCh38.116.gff3.bgz.tbi     # tabix 索引（按 seqid/区间查询）
      Homo_sapiens.GRCh38.dna.primary_assembly.fa        # 未压缩，随机读
      Homo_sapiens.GRCh38.dna.primary_assembly.fa.fai    # faidx：每染色体 offset/linebases
      Homo_sapiens.GRCh38.dna.primary_assembly.fa.gzi    # bgzip 时的辅助（若压）
      Homo_sapiens.GRCh38.pep.all.fa / .fai
      biomart/{uniprot,pdb,gene_xref,ccds_mim,go,reactome}.tsv.bgz / .tbi
      kegg/{pathway,enzyme}.txt
  release-116/index/                 # 由构建程序写出，供运行时使用
    nodes/NNNN.bin                   # 按 hash(node_id) 分片，每片一个定长记录文件
    edges/NNNN.bin                   # 按 hash(src) 分片，CSV/二进制，按 relation 排序
    idmap/NNNN.bin                   # alias/stable_id -> node_id
    seq.fai                          # 蛋白序列偏移（指向 pep.fa）
    catalog.json                     # 分片数、每条记录长度、字段序、构建 build_id
```

约定：

- **按 release 分目录、只增不改**。新 release 写新前缀，回滚 = 改配置里的 release 号。
- `manifest.json` 是唯一可信入口：每个文件的 `sha256 + size + format + retrieved_at`。
  adapter 启动时校验，`build_id` 由 manifest 哈希得出，和现在 `build_id` 的语义一致。
- 分片数取 1024（2 的幂，`hash & 1023`），单片大小控制在 200–500 KB。

**为什么要这些格式**：

| 数据 | 现在 | 改成 | 原因 |
|---|---|---|---|
| GFF3 | `.gz` | **bgzip + .tbi** | 普通 gzip 无法随机读；bgzip 按块压缩，tabix 给块偏移 |
| 基因组 FASTA | `.fa.gz` | **未压缩 + .fai** | 取 60 个碱基不该解压 900 MB；`.fai` 给出每染色体字节偏移 |
| BioMart TSV | `.tsv`（几十 MB） | **bgzip + .tbi**（按第一列） | 按 key 查一行，而不是全表扫描 |
| 邻接表 | SQLite 索引 | **按 src 分片的定长/变长记录** | 一次邻居查询只读 1–2 片 |

> 若不想改格式：退一步把 `.fa.gz` 原样放 S3，运行时只能整段流式解压（慢），或者用 `fuse` 挂载
> （见第五节）。这是 A 方案里唯一可以妥协的点。

---

## 三、路径 A：原始数据在 S3，索引留本地（建议先做）

改动最小，1–2 周可落地。

**构建**（每次换 release 跑一次，产物是本地索引）：

```
S3 流式读取 ──> 解析 ──> 本地建图（现有 build.py）──> 本地索引
```

- `fetch_data.py` 改为 `stream_from_s3(key) -> file-like`：`rclone cat --offset/--count` 或 boto3 `get_object(Range=...)`，
  本地只留管道/临时文件，构建结束即删。
- 需要随机访问的地方（CDS 拼接要读基因组）：按染色体用 `.fai` 算 offset，`Range` 读那一段，
  内存里拼出该染色体序列（人类最大 chr1 约 250 MB），用完释放。
- 峰值磁盘 = 索引本身（3.26 GB）；峰值内存 ≈ 单条染色体序列 + 该染色体解析结果。

**运行**：与现在完全一致（SQLite），只是索引的来源变成“从 S3 构建”。查询延迟不变。

**代价**：服务器仍要有 3.26 GB 索引盘位；好处是**原始数据彻底不落盘**，省 967 MB 且换版本只换构建输入。

---

## 四、路径 B：索引也进 S3，本地只留缓存（彻底方案）

服务器只有代码 + 一个 LRU 缓存目录（可放在 `/dev/shm`，重启即清）。

### 4.1 每类查询读什么

| 接口 | 需要的数据 | 读 S3 的量（一次请求） |
|---|---|---|
| `resolve("YWHAB")` | `idmap` 分片（symbol/alias → node_id） | 1 片，约 200–400 KB |
| `resolve("P31946")` | `idmap` + `edges`（xref 反向） | 2 片，约 0.5 MB |
| `get_facts(seq)` | `seq.fai` + `pep.fa` 的 Range | 几 KB |
| `get_facts(region)` | 蛋白序列 Range + `cds` 分片（codon/基因组区间） | 1 片 + 几 KB |
| `expand(id, key)` | `edges` 分片（按 src 哈希） | 1–2 片，约 0.5 MB |
| `search(text)` | 倒排索引分片（按 term 哈希），或用 `idmap` 做前缀扫描 | 1 片 |

按 6.78M 边、1024 片算，单片约 265 万字节的 1/1024 ≈ **265 KB**；节点表 2.62M 条同理约 200 KB/片。
一次查询 0.3–1 MB，Ceph 内网 50–100 MB/s、往返 10–30 ms，**冷缓存一次请求 20–60 ms**，热缓存 <5 ms。

### 4.2 本地缓存

- 目录 `/var/cache/biodatacli/` 或 `/dev/shm/bdc/`，容量 1–2 GB，LRU 淘汰。
- 缓存键 = `(bucket, release, shard, etag)`；`etag` 来自 S3，天然处理“同版本不可变”。
- 首次查询（冷）慢，之后稳定；这点要在 `describe()` 里声明，避免调用方误判性能。

### 4.3 构建仍要临时空间

构建时仍需拼装（分片要排序后切）。两种做法：

1. **本地临时目录**：建完导出分片、上传 S3、删临时（峰值 3–4 GB，短时）。
2. **纯流式**：按染色体构建 → 写该染色体的中间分片 → 上传 → 删除；全局合并改在“按 key 排序的外排”
   （`sort -S 512M` 或 SQLite 临时表）。峰值降到几百 MB，但代码改动更大。

建议先 1，稳定后再 2。

---

## 五、访问层（代码里新增什么）

新增 `ensembl_adapter/store.py`，三个后端实现同一接口：

```python
class ObjectStore:
    def get(self, key: str, offset: int | None = None, length: int | None = None) -> bytes
    def stream(self, key: str) -> Iterator[bytes]
    def stat(self, key: str) -> dict          # size, etag, last_modified
```

- `RcloneStore`：`rclone cat --offset N --count M`（集群已有 rclone，PDF 里给过配置）
- `S3Store`：boto3 `get_object(Range=...)`（推荐，少一次进程）
- `FuseStore`：`s3fs`/`rclone mount` 挂载，代码零改动，但延迟高、`grep -r` 会把网络打爆（PDF 里也提醒过）
- `LocalStore`：现有本地文件，保证离线可跑、CI 可用

上层读 `seq.fai` / `.tbi` 的小解析器（各 50–80 行）即可，不需要引入 pysam。

**失败语义**：S3 超时/403 一律映射为 `null_status = "access_failed"`（现有四态里已有），
不重试到超时、不返回空列表冒充“查不到”。这点和原则 6 一致。

---

## 六、M2–M4 的代码放哪

它们不需要数据，只需要 adapter 的 8 个工具：

- 服务器上是纯代码 + 配置（`catalog.json`、`manifest.json` 的 URL）。
- M3 的图扩展走 `expand`，M4 的重排不碰数据，天然无状态。
- 只有 M1 adapter 需要 `store.py`；M2–M4 感知不到 S3。

---

## 七、一致性、版本与可复现

1. 目录按 `release-116/` 不可变；`manifest.json` 是唯一入口，含每个文件的 sha256。
2. `build_id = sha256(manifest)`，写入索引 `catalog.json`；查询响应里带 `build_id`（现有字段）。
3. 缓存键含 `etag`，数据被替换（理论上不该发生）会自然失效。
4. 回放：给出 `(release, build_id, trace.jsonl)` 就能复现一次查询；trace 已有。
5. 校验：`manifest` 里的大小/哈希在构建开始时全量核对一遍，缺文件直接失败，不“部分构建”。

---

## 八、迁移步骤

| 阶段 | 内容 | 产出 | 估时 |
|---|---|---|---|
| P0 | 数据侧把 GFF3 转 bgzip+tabix、FASTA 转未压缩+fai、TSV 转 bgzip+tabix，写 manifest | S3 上的 `release-116/raw/` | 2–3 天（一次性脚本） |
| P1 | `store.py` + `fetch_data.py` 改成流式，构建不落原始数据（路径 A） | 本地索引 + 原样查询 | 3–5 天 |
| P2 | 索引导出成分片、上传 S3；新增 `S3Store` 读取路径 | 路径 B 可跑 | 1.5–2 周 |
| P3 | 冷/热缓存、并发、超时与降级；把 S3 模式纳入 conformance | 生产可用 | 1 周 |

**验收**（每阶段都要过）：

1. **等价性**：同一批题（现有 32 条 bench + 70 条 conformance）在 `LocalStore` 与 `S3Store` 下结果逐字节一致。
2. **延迟**：冷缓存 p95 < 300 ms，热缓存 p95 < 30 ms（`resolve`/`expand`）。
3. **降级**：断网/403 时返回 `access_failed`，不抛异常、不返回空。
4. **无残留**：构建结束后 `du -sh` 临时目录为 0，`/mnt/data3` 上不再有 raw 目录。

---

## 九、风险与取舍

| 风险 | 影响 | 对策 |
|---|---|---|
| 每次查询都走网络 | p95 抖动，S3 抖动直接影响可用性 | LRU 缓存 + 超时 + `access_failed` 语义；热点分片可预热 |
| 分片设计不当 | 单片过大（如 PDB 超级节点）拖慢单次查询 | 按 src 哈希分片，超大连边节点单独成片 |
| 构建仍需临时盘 | “零磁盘”不彻底 | 先接受（峰值几 GB、短时），P3 再做纯流式 |
| 数据格式改造 | GFF3/TSV 转 bgzip 需要一次重跑 | 一次性脚本，产物落 S3 后不再改 |
| FUSE 挂载误用 | `grep -r` 打爆网络 | 代码里只走 `store.get/stream`，不暴露挂载点给业务代码 |

---

## 十、结论

- **原始数据不落盘**：改动小（`fetch_data` 流式 + store 层），收益直接（省 1 GB、换版本只换前缀）。
- **索引也不落盘**：需要把索引改成“分片 + 稀疏目录”，读路径改成 Range 读取 + LRU。这是 B 方案，
  约 2–3 周，换来服务器只留代码。
- 建议节奏：**先 A 后 B**。A 完成即可对外说“数据在 S3”，B 完成才算“服务器只有代码”。
  两者共用同一套 manifest 与 `store.py`，B 不是推倒重来。
