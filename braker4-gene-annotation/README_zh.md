# 植物基因组结构注释（BRAKER4）速查

主文档见 [SKILL.md](SKILL.md)，实测坑点见 [references/pitfalls.md](references/pitfalls.md)。

```
braker4-gene-annotation/
├── SKILL.md                     # 主文档：输入、7 步、阈值理由、结果表
├── README_zh.md                 # 本文件
├── scripts/
│   ├── preflight.py             # 跑前检查：文件、BAM 索引、软屏蔽比例、序列一致性
│   ├── filter_and_rename_braker.py  # ORF 过滤 + 重复区假单外显子过滤 + 改名（一趟完成）
│   ├── audit_fasta.py           # 独立 ORF 审计（CDS 翻译 vs 蛋白 FASTA）
│   └── check_annotation.py      # 成品结构校验：命名、编号连续、父子关系、ID 表一致
├── templates/
│   ├── config.ini               # BRAKER4 运行配置
│   ├── samples.csv.example      # 单行样本表（bam_files 用冒号分隔）
│   ├── run_braker_sequential.sh # 逐样本顺序跑 Snakemake（含续跑与校验）
│   └── postprocess.sh           # 等 BRAKER 完成 → 过滤改名 → 取序列 → 审计 → BUSCO
└── references/pitfalls.md       # 14 条实测坑点 + 交付前自检表
```

## 最短路径

```bash
# 0) 目录
R=/path/to/run_dir; mkdir -p $R/{logs,augustus_config,scratch}

# 1) 跑前检查
python3 scripts/preflight.py --samples $R/samples_all.csv --expect-protein-db /orthodb/v13/ --skip-protein-scan

# 2) 后台跑 BRAKER（每样本约 1–2 天，48 核）
nohup setsid bash templates/run_braker_sequential.sh $R WHG027_A WHG027_B >/dev/null 2>&1 &

# 3) 每个样本挂一个后处理，自动等它跑完
nohup setsid bash templates/postprocess.sh WHG027_A Fc027a $R >/dev/null 2>&1 &
```

## 三条不能省的规矩

1. **BRAKER 原始输出不是成品**：必须过 ORF 过滤 + 重复区单外显子过滤，再按位置改名。
2. **先过滤再改名**：否则编号出现空洞，`1..N` 连续性破坏。
3. **两套基因组用错地方就静默出错**：算屏蔽比例用 `genome_masked.fa`，gffread 取序列用 `genome.fa`。

## 命名规则

```
Fc003b01G0000100        <前缀><两位染色体码>G<五位>00
Fc003b01G0000100.1      转录本
Fc003b01G0000100.1:CDS:1  子特征
```

前缀 = 属首字母 + 种首字母 + 品种 + 单倍型（`Fc003b` = *Ficus carica* WHG003 haplotype B）。`chr01`–`chr13` 对应 `01`–`13`，其余（Pt、Mt1、Mt2、未挂载）统一用 `Un` 并共用一个计数器。

## 交付前自检

```bash
python3 scripts/check_annotation.py --gff Fc003b.genes.gff3 --prefix Fc003b \
  --longest Fc003b.longest.gff3 \
  --id-map-gene Fc003b.id_map.gene.tsv --id-map-transcript Fc003b.id_map.transcript.tsv \
  --filter-report orf_filter_report.tsv --genome-fai genome.fa.fai
```

期望 `check_annotation PASSED`，并核对打印出的每条染色体基因数是否与染色体长度大致成比例。

## 参考量级（无花果四套，OrthoDB Viridiplantae v13）

| 样本 | 前缀 | 基因 | 转录本 | BUSCO(longest) |
|---|---|---|---|---|
| WHG027_A | Fc027a | 26,135 | 32,331 | C:98.9% |
| WHG027_B | Fc027b | 26,823 | 32,996 | C:98.9% |
| WHG003_A | Fc003a | 28,690 | 35,448 | C:99.2% |
| WHG003_B | Fc003b | 27,205 | 33,591 | C:99.2% |
