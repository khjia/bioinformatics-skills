# plant-genome-annotation — 植物基因组全流程注释（重复 + 结构 + 过滤 + 功能）

从组装 FASTA 到发表级结构与功能注释的统一端到端流程（整合了原 `braker4-gene-annotation` 与 `plant-functional-annotation`，并新增 EDTA-mod 双机队列与多证据分层过滤）。

## 四大阶段

1. **Part I · 重复序列注释与软屏蔽（EDTA-mod + TEtrimmer）**
   - 统一使用 `EDTA-mod`（开启 TEtrimmer 校正 `#Unknown`），不混用 HiTE。
   - 多基因组/泛基因组使用 `scripts/edta_queue_worker.sh` + `queue.tsv` 在共享 NFS 的多台服务器间按 CPU 负载自动分流。
   - `scripts/softmask_from_edta.py` 合并区间并生成软屏蔽基因组。
2. **Part II · 结构基因预测（BRAKER4）**
   - 跑前必跑 `scripts/preflight.py` 校验软屏蔽、BAM 索引与序列一致性。
   - 顺序执行 BRAKER4（GeneMark-ETP + 按样本重训 AUGUSTUS + TSEBRA + StringTie-2 UTR），完成后清理 `GeneMark-ETP/etp_data/` 释放数百 GB 空间。
3. **Part III · 多证据分层过滤、剪接体筛选、ORF 审计、重命名与 BUSCO 质控**
   - **标准模式（推荐）**：`run_evidence.sh`（DIAMOND + Pfam-A + featureCounts，不用 TEsorter）→ `run_stageB.sh`（`classify_tiers.py` HC/LC/TE 分层 + 高拷贝未命名重复 >10 位点拦截 + 100% RNA-seq 内含子支持剪接体筛选 + `filter_braker_utr.py` ≥50 aa 完整 ORF 硬校验 + `chr`/`Mt`/`Pt`/`Un` 标准化命名 + `audit_fasta.py` 零缺陷审计）→ `run_busco_qc.sh`（本地 `/tmp` 跑蛋白 BUSCO，避免 NFS 竞争崩溃）。
   - **快速模式**：`scripts/filter_and_rename_braker.py` 一趟完成完整 ORF + 重复区零证据单外显子过滤与重命名。
   - 成品结构校验：`scripts/check_annotation.py`。
4. **Part IV · 功能注释（eggNOG-mapper + DIAMOND + InterProScan）**
   - 以最终 HC 代表蛋白（`*.protein.longest.fa`）为输入，分别运行 eggNOG-mapper、多库 DIAMOND（配 `scripts/select_best_diamond_hits.py` 严格筛选 `pident > 30` 且 `evalue < 1e-5` 最佳命中）与 InterProScan（`-dp` 本地运行），保留原始 ID 与原始结果并分列整合。

## 实测基准

- **菜豆 `Pv25_08`（`Pvzbb`，标准多证据模式）**：35,329 原始基因 → **28,041 HC 基因 / 33,704 转录本**（含 `Mt` 44 + `Pt` 25；LC 2,703、TE 716 单独存档），单外显子 26.4%，ORF 审计 **0 缺陷**，`fabales_odb12` 蛋白 BUSCO **99.1%（7,775/7,775，0 损失）**。
- **无花果 `WHG003_B`（`Fc003b`，快速模式）**：**27,205 基因 / 33,591 转录本**，`embryophyta_odb12.2` 蛋白 BUSCO **99.2%**。

详细参数、避坑清单与中英文论文 Methods 模板见 [SKILL.md](SKILL.md)、[references/pitfalls.md](references/pitfalls.md) 和 [references/methods_template.md](references/methods_template.md)。
