# bioinformatics-skills

Bioinformatics analysis skills collection.

每个 Skill 一个目录，入口为 `SKILL.md`。按需提供 `README_zh.md`、`templates/`、
`references/`、`scripts/` 和 `assets/`。论文引用以对应 Skill 的主文档或参考资料为准。

## Skills

### [`genome-circos`](genome-circos/SKILL.md) — 双基因组染色体圈图与英文图例

同源染色体按对交错排列，展示基因与重复序列分布、端粒、rDNA 和可选的比对连带。输出 SVG、英文图例与窗口统计表；可另导出矢量 PDF 和 PNG。[使用示例](genome-circos/README.md)仅使用合成数据。

### [`omics-report-writing`](omics-report-writing/SKILL.md) — 组学论文报告写作与审校

用已有产物写 RNA-seq、基因组重测序或组装的论文支撑报告，不替代分析流程。逐样本报告
Raw/Clean reads、碱基量、Q20/Q30、GC 和 mapping；正文沿「输入 → 方法 → 过滤 → 结果 → 图表」
组织。附[论文模板](omics-report-writing/templates/paper-report.md)、[逐样本 QC 表头](omics-report-writing/assets/table-s1-rnaseq-qc.tsv)
和只读校验脚本；与侧重自包含 HTML 出稿的 `analysis-report` 并列使用。

### `rnaseq-hisat2-featurecounts-deseq2` — 植物批量 RNA-seq 主线流程

raw FASTQ → fastp 质控 → HISAT2 比对 → featureCounts 定量 → TPM + 组织级低表达过滤
→ DESeq2 差异表达 → clusterProfiler GO/KEGG 多组富集。

```
rnaseq-hisat2-featurecounts-deseq2/
├── SKILL.md              # 主文档（中文，含全部实测坑点 + Citations）
├── README_zh.md          # 中文速查说明
└── templates/
    ├── run_fastp.sh                    # PE 批量质控（幂等）
    ├── build_hisat2_index.sh           # GFF3→GTF → splice_sites/exons → 建索引（含 python PATH 修复）
    ├── run_hisat2.sh                   # 批量比对（sam_nfs / lowio 两种模式，含 0-read guard）
    ├── calc_tpm_filter.py              # TPM 计算 + 组织级过滤，输出 4 个矩阵
    ├── run_deseq2.R                    # DESeq2 多比较 + volcano/MA/PCA/heatmap
    └── run_multigroup_enrichment.R     # 多组 clusterProfiler 富集（x=group 散点图）
```

核心坑点（详见 SKILL.md）：
- `exit 134` 有两个完全不同的原因——**NFS 满** 或 **/tmp 满**（大基因组每样本 SAM 10-21 GB，
  并行 N 个瞬间吃满 /tmp）。必须先 `df -h /tmp` 再决定 SAM 写哪
- `hisat2 -x` 传 **index 前缀**，不是 fasta 路径（报错信息极具误导性）
- 样本名带括号 `H4(3)` → **静默产出 0-read BAM 且 exit 0**，必须加 post-mapping guard
- `--no-unal` 让 flagstat 报 100% mapped，真实比对率看 `.hisat2.log`
- GFF3 必须先转 GTF，否则 splice_sites/exons 是 0 字节
- `enricher()` 的 TERM2GENE 列名必须大写 `TERM`/`GENE`，否则静默返回 0 条结果
- TPM 低表达过滤是**组织级**（任一组织平均 TPM ≥ 1），全局平均会删掉组织特异基因

### `resequencing-popgen-pipeline` — 植物重测序群体遗传主线流程

raw FASTQ → fastp 质控 → minibwa 比对 → **freebayes 联合 calling**（100 kb 分块、SGE 数组、
可断点续跑）→ VCF concat/norm/硬过滤 → plink2 LD+PCA / KING 亲缘 / ADMIXTURE
→ IBS 邻接树 → π / Tajima's D / Fst / LD decay / ROH → 群体结构五图 + HTML 报告。

```
resequencing-popgen-pipeline/
├── SKILL.md              # 主文档（中文，26 条避坑 + Citations）
├── README_zh.md          # 中文速查说明
└── templates/
    ├── make_regions.py               # .fai → 100 kb 分块区间
    ├── make_work_units.py            # 分块 → N 个工作单元（轮转均分）
    ├── freebayes_call_unit.sh        # 跑一个工作单元（可断点续跑）
    ├── freebayes_call_unit_array.sub # SGE 数组提交模板
    ├── circular_tree_admixture_rings.R   # 环形树 + K=2..N admixture 外圈
    └── tree_structure_combined.R         # 矩形 NJ 树 + admixture 条形图合一
```

**硬性约定**：SNP calling 一律使用 **freebayes**，不使用 `bcftools mpileup/call`；bcftools 只用于
calling 之后的 VCF 工具链（concat / norm / index / stats / +fixploidy）。

### `vcf-to-gwas` — VCF → GWAS → 单性状报告

VCF → plink2 质控 / LD 剪枝 / PCA → Fast3VmrMLM 多位点 GWAS → 最近基因注释
→ 每个性状一份 HTML 报告（Manhattan/QQ、主峰区域图、±1 Mb 全部基因、区域 QTN 信号、
候选基因单倍型）→ 可选 SuSiE 精细定位（含 LD 诊断）→ 可选 GWAS Catalog 已知位点查询。

```
vcf-to-gwas/
├── SKILL.md              # 主文档（流程、参数、方法、实测坑点 + Citations）
├── README_zh.md          # 中文速查说明
├── templates/
│   ├── 01_vcf2plink.sh              # VCF→bed、统一 ID、LD 剪枝、PCA
│   ├── 02_make_inputs.R             # trait.csv / PCA.csv（按 .fam 顺序）
│   ├── 03_run_fast3vmrmlm.R         # Fast3VmrMLM v2.0
│   ├── 04_annotate_qtl.py           # QTN 最近基因注释（±50 kb）
│   ├── 05_gene_coords.R             # GFF3 → gene_coords.rds
│   ├── 20_trait_report_figs.R       # 单性状图表
│   ├── 21_trait_report.Rmd          # 报告模板（含 SuSiE/变异位置补充章节）
│   ├── 22_render_all.R              # 批量渲染
│   ├── 23_finemap_susie.R           # SuSiE 精细定位（个体基因型、in-sample LD）
│   ├── 26_known_loci.py             # GWAS Catalog 已知位点查询
│   ├── 00_config.example.R          # 报告/精细定位配置模板
│   ├── pipeline.env.example         # 流程环境变量模板
│   └── run_all.sh                   # 一键串联（RUN_REPORTS=1 时含报告）
└── references/
    ├── fine-mapping.md              # SuSiE/FINEMAP 选择、LD 诊断、坑点
    ├── known-loci.md                # GWAS Catalog / 跨物种查询注意事项
    └── pitfalls.md                  # 全流程实测坑点
```

核心坑点（详见 SKILL.md）：
- Fast3VmrMLM 的 **LOD 与单标记 −log₁₀P 不可混用**（前者来自多位点模型）
- `trait.csv` / `PCA.csv` 按行对齐 `.fam`，表头必须是 `<Phenotype>` / `<pca>`
- 非标准染色体需 `--allow-extra-chr`；变异 ID 统一为 `chr:pos:ref:alt`
- 区域缺失率 10–17% 时，提取基因型要放宽 `--geno`（0.1 → 0.25 → 0.5）
- 表格单元格若只有 `+`/`-` 会被 pandoc 当成列表，破坏整张表

### `togcn` — 时序共表达网络（TO-GCN）与分层调控

单一时序或多条件时序 RNA-seq 的层级调控网络构建：

```
togcn/
├── SKILL.md              # 主文档（何时用、8 步流程、出图与 Methods 要点）
├── references/
│   ├── algorithm.md      # 官方三程序算法（C1/C2 语义、八类共表达、BFS 源码级整理）
│   └── pitfalls.md       # 19 条实测坑点 + 数字自检表
└── templates/
    ├── Cutoff_single.cpp / TO-GCN_single.cpp   # 官方源码
    ├── togcn_fast.cpp                          # 等价优化实现（邻接表）
    ├── build_matrices.R                        # TPM 建矩阵 + 组水平过滤
    ├── build_tree.py                           # 重建 BFS 树（带父节点）
    ├── merge_layers.py                         # 层合并（min_n / max_n）
    ├── layer_heatmaps.R                        # 层热图（基因级 z-score）
    ├── network_circles.R                       # 逐层调控圈
    └── seed_expression.R                       # 种子基因表达
```

核心要点（详见 SKILL.md）：

- 阈值必须由官方 `Cutoff` 给出，并扫描确认网络没被压成“小世界”（最大层占比 > 50% 就要警惕）
- 自写实现必须与官方二进制在同一矩阵上 `diff` 层级文件一致才能用
- 层级是**图距离**，报告时必须同时给出边数与覆盖节点数
- 跨层边必须保留：把基因按“最强 TF 所在层”放置会让层间调控消失

### `analysis-report` — 分析报告写作（材料方法 → 结果 → 解读）

把一次完整分析（原始数据到最终图表）写成自包含 HTML 报告：

```
analysis-report/
├── SKILL.md                    # 骨架 + 三条硬规则 + 技术实现
├── references/style-guide.md   # 逐段模板、措辞规则、自检清单、常见错误
└── templates/
    ├── report_template.Rmd     # 可直接改用的骨架
    └── render.R                # 渲染脚本（含 pandoc PATH 处理）
```

核心要点（详见 SKILL.md）：

- 每一步固定三段：**材料方法**（软件/版本/参数/阈值来源）→ **结果**（只放事实）→ **解读**（2–4 句）
- 解读回答三件事：数字说明什么、能推出什么、有什么保留；不许拿后文结论倒推
- 交付前跑自检清单：正文数字与表一致、每图有编号与引用、无服务器路径与账号

### [`plant-genome-annotation`](plant-genome-annotation/SKILL.md) — 植物基因组全流程注释（EDTA-mod → BRAKER4 → 多证据过滤 → 功能注释）

整合原 `braker4-gene-annotation` 与 `plant-functional-annotation`，覆盖从组装到功能注释的完整流程：
EDTA-mod（+ TEtrimmer，含多机负载均衡队列）软屏蔽 → BRAKER4（GeneMark-ETP + 按样本重训 AUGUSTUS + TSEBRA + UTR）→
多证据分层过滤（DIAMOND + Pfam-A + featureCounts，HC/LC/TE 分级、高拷贝未命名重复拦截、100% RNA-seq 内含子支持剪接体筛选）或快速过滤 →
完整 ORF 硬校验（≥50 aa）与按位置标准化命名（`chr`/`Mt`/`Pt`/`Un` + `G`/`L`/`T`）→ 独立 ORF 审计 / 结构校验 / 本地 `/tmp` BUSCO 质控 →
功能注释（eggNOG-mapper + 多库 DIAMOND + InterProScan，分列整合 GO/KEGG/结构域）。

```
plant-genome-annotation/
├── SKILL.md                     # 主文档：四阶段全流程 + 参数 + 实测基准 + Citations
├── README_zh.md                 # 中文速查
├── scripts/
│   ├── softmask_from_edta.py         # 合并 EDTA 重复区间并软屏蔽基因组
│   ├── edta_queue_worker.sh          # 多机共享 NFS 负载均衡 EDTA-mod 队列调度器
│   ├── preflight.py                  # BRAKER4 跑前检查（软屏蔽比例、BAM 索引、序列一致）
│   ├── run_evidence.sh               # Stage A：DIAMOND + Pfam-A + featureCounts 证据层
│   ├── classify_tiers.py             # Stage B1：多证据 HC/LC/TE 分层 + 剪接体筛选 + 融合/拆分候选
│   ├── filter_braker_utr.py          # Stage B2：完整 ORF 硬校验（>=50 aa）+ chr/Mt/Pt/Un 重命名
│   ├── run_stageB.sh                 # Stage B 一键串联（分层 → 切分 → 过滤重命名 → 审计）
│   ├── filter_and_rename_braker.py   # 快速模式一趟过滤与重命名
│   ├── audit_fasta.py                # 独立 CDS/蛋白零缺陷 ORF 审计
│   ├── check_annotation.py           # 成品 GFF3/ID 表/编号连续性校验
│   ├── run_busco_qc.sh               # 本地 /tmp 蛋白 BUSCO 质控（避免 NFS 崩溃）
│   └── select_best_diamond_hits.py   # 功能注释 DIAMOND 严格阈值最佳命中筛选
├── templates/
│   ├── config.ini / samples.csv.example
│   ├── run_braker_sequential.sh      # 逐样本顺序跑 BRAKER4
│   └── postprocess.sh                # 后台自动后处理封装
└── references/
    ├── pitfalls.md                   # 19 条实测坑点 + 交付前自检表
    ├── config_templates.md           # EDTA-mod / 队列 / BRAKER4 配置模板
    └── methods_template.md           # 中英文论文 Materials & Methods 模板
```

核心要点（详见 SKILL.md 与 pitfalls.md）：
- **统一用 EDTA-mod + TEtrimmer**：不与 HiTE 混用；软屏蔽只改大小写，下游必须做重复区与证据过滤
- **先过滤再改名**：保证 `1..N` 连续编号无空洞；高拷贝 `uncharacterized` 命中（>10 位点）自动拦截 rDNA/串联重复假阳性
- **本地 `/tmp` 跑 BUSCO + 独立 CDS 翻译审计**：避免 NFS 竞争崩溃和 `gffread` 省去终止密码子带来的假阳性
- **功能注释保留原始 ID 与原始结果**：eggNOG-mapper、多库 DIAMOND、InterProScan 分列整合，不覆盖源 GFF3/FASTA

### [`review-manuscript-revision`](review-manuscript-revision/SKILL.md) — 学术综述写作、去 AI 味、修订模式与回稿信全流程

面向植物学/基因组学英文综述（*JIPB*、*Molecular Plant*、*Plant Communications*、*New Phytologist* 等）的端到端修改与审校工作流及零依赖纯 Python OOXML 工具包：
基线提取与体检 → Crossref API 逐篇核对文献 → 深度去 AI 味与结构重塑 → 印刷级矢量图（PDF + 300-DPI PNG）与定量三线表 → 原生 Word 修订模式（`TrackChanges`）与 `Clean` 双版本同步生成 → 逐点回稿信（`Response_to_Reviewers.docx`）与零缺陷自动化质检。

```
review-manuscript-revision/
├── SKILL.md                               # 六阶段标准流程 + 零缺陷交付门禁
├── scripts/
│   ├── ooxml_track_changes_engine.py      # 原生 Word 修订模式、三线表、文献排序与回稿信引擎
│   └── audit_docx_review.py               # 一键体检（修订一致性、文献双向匹配、图表顺序、AI 痕迹、斜体与化学式）
└── references/
    ├── ai_tells_and_humanization.md       # 高频 AI 句式模板、套话禁用表与句长节奏重写指南
    └── figure_and_reviewer_pitfalls.md    # 命名/斜体/上下标规范、矢量图坑点与 10 条投稿前审稿人预审清单
```

核心要点（详见 SKILL.md 与 references）：
- **零依赖双版本保证**：`TrackChanges.docx` 接受全部修订后文本与 `Clean.docx` 字节级一致，无嵌套修订节点
- **投稿前“严格审稿人”预审**：覆盖文题相称性、完整案例闭环、实证 vs. 模拟边界、百分比分母、G×G×E 争鸣平衡、多组学统计整合与资源表分类
- **AI 痕迹量化清零**：自动扫描破折号 `—`、否定排比套话、`alongside` 频次、虚浮 `-ing` 伴随尾巴与超长句
- **回稿信防串稿**：自动校验正文共同作者名单与通讯作者星号转义
