# Materials & Methods Templates (EN / ZH)

Replace bracketed placeholders (`<...>`) with your sample-specific counts and
software versions.

---

## English Version (Nature Genetics / Molecular Plant Style)

> **Repeat annotation and genome soft-masking**
>
> Transposable elements (TEs) were annotated de novo for each genome assembly
> using EDTA-mod (`zgtools EDTA-mod`) with TEtrimmer enabled to curate
> unclassified (`#Unknown`) consensus sequences. Annotated repeat intervals were
> merged and used to soft-mask the genome assembly prior to structural gene
> prediction.
>
> **Structural gene prediction, filtering, and quality control**
>
> Protein-coding genes were predicted on the EDTA soft-masked genome using
> BRAKER4 (v0.4.0-beta), integrating paired-end RNA-seq alignments (`HISAT2`
> `--dta`; `<N_RNA>` libraries), OrthoDB plant protein sequences (`Viridiplantae`),
> and lineage-specific `compleasm`/BUSCO hints (`<LINEAGE>`), with UTRs
> annotated via StringTie-2.
>
> Raw gene models (`<RAW_GENES>` genes and `<RAW_TX>` transcripts) were refined
> using a multi-evidence hierarchical filtering pipeline. Three independent
> evidence layers were compiled: (i) protein homology searches using DIAMOND
> (`--more-sensitive`, E-value ≤ 1 × 10⁻⁵) against UniProtKB/Swiss-Prot and a
> curated plant RefSeq protein dataset (`<REFSEQ_N>` sequences); (ii) protein
> domain annotation against Pfam-A using `hmmsearch` (HMMER v3.4; `--cut_ga`);
> and (iii) gene-level transcriptional quantification across all paired-end
> RNA-seq libraries using `featureCounts` (Subread v2.1.1; `-p --countReadPairs
> -B -C -s 0`) to calculate maximum transcripts per million (TPM) per gene.
>
> Models carrying TE-associated Pfam domains or top DIAMOND hits to TE proteins
> were classified as TE-derived and archived separately (`<TE_GENES>` genes),
> unless protected by a `<LINEAGE>` BUSCO hit or strong homology (E-value ≤
> 1 × 10⁻¹⁰, ≥50% query and subject coverage) to a functionally named non-TE
> plant protein (preserving domesticated TE-derived genes such as *FAR1/FHY3*
> and *MUSTANG*). Unsupported single-exon models with ≥50% CDS overlap with
> EDTA-masked repeats and no extrinsic evidence (RNA-seq/protein hints or UTRs),
> as well as short single-exon models (<300 bp CDS) lacking homology, non-TE
> Pfam domains, and expression (maximum TPM < 1.0), were discarded. To prevent
> tandem repeat or rDNA arrays misannotated as hypothetical proteins in public
> databases from inflating the gene set, `uncharacterized`/`hypothetical`
> reference subjects shared by more than 10 distinct loci were excluded from
> homology rescue.
>
> Remaining loci were stratified into high-confidence (HC) and low-confidence
> (LC) tiers. A transcript was assigned to the HC set if it satisfied at least
> one of the following criteria: (1) matched a `<LINEAGE>` BUSCO orthogroup;
> (2) showed strong non-TE homology (E-value ≤ 1 × 10⁻¹⁰, ≥50% query and subject
> coverage, excluding high-copy uncharacterized hits); (3) was a multi-exon
> model with at least one intron supported by RNA-seq or protein evidence;
> (4) contained at least one non-TE Pfam domain; or (5) was an expressed
> single-exon model (maximum TPM ≥ 2.0) supported by exon hints or UTR
> annotations. Models failing these criteria were archived separately as the LC
> set (`<LC_GENES>` genes). For multi-isoform loci, the longest CDS transcript
> in the highest confidence tier was selected as the representative model, and
> alternative isoforms were retained only if they were multi-exon with distinct
> intron chains and 100% RNA-seq intron support. Finally, all retained models
> were audited for complete open reading frames (phase 0, length divisible by 3,
> canonical ATG start and terminal stop codons, no internal stop codons or
> ambiguous bases, and protein length ≥ 50 aa). The final HC annotation
> comprised `<HC_GENES>` protein-coding genes (`<HC_TX>` transcripts;
> `<SE_PCT>`% single-exon; median CDS length `<MED_CDS>` bp; `<UTR_PCT>`% with
> UTRs) with a protein BUSCO completeness of `<BUSCO_C>`% (`<LINEAGE>`),
> matching the unfiltered prediction with zero BUSCO loss.

---

## 中文版（学位论文 / 项目报告）

> **重复序列注释与基因组软屏蔽**
>
> 利用 `EDTA-mod`（开启 TEtrimmer 对未分类 `#Unknown` 一致序列进行校正）对组装基因组进行从头转座子（TE）注释；合并全部重复序列注释区间后对基因组进行软屏蔽，用于后续基因结构预测。
>
> **基因结构预测、多证据分层过滤与质量评估**
>
> 基于 EDTA 软屏蔽基因组，利用 BRAKER4（v0.4.0-beta）整合 `<N_RNA>` 套双端 RNA-seq 比对结果（`HISAT2 --dta`）、OrthoDB 植物蛋白库（`Viridiplantae`）及近缘谱系 `compleasm`/BUSCO 提示（`<LINEAGE>`）进行蛋白编码基因预测，并结合 StringTie-2 完成 UTR 注释。
>
> 对 BRAKER4 原始预测结果（`<RAW_GENES>` 个基因、`<RAW_TX>` 条转录本）采用多证据分层过滤策略。首先构建 3 项独立证据：（1）利用 DIAMOND（`--more-sensitive`，E ≤ 1×10⁻⁵）将预测蛋白比对至 UniProtKB/Swiss-Prot 及植物 RefSeq 蛋白库（共 `<REFSEQ_N>` 条序列）；（2）利用 HMMER（v3.4，`hmmsearch --cut_ga`）扫描 Pfam-A 结构域数据库；（3）利用 `featureCounts`（v2.1.1，`-p --countReadPairs -B -C -s 0`）统计所有双端 RNA-seq 文库的基因表达量，计算各基因在全部样本中的最大 TPM。
>
> 过滤流程首先将含 TE 相关 Pfam 结构域或最佳同源命中为转座子蛋白的模型归类为 TE 来源基因并单独归档（`<TE_GENES>` 个），但受 BUSCO（`<LINEAGE>`）或明确功能命名的非 TE 植物蛋白强同源（E ≤ 1×10⁻¹⁰，双向覆盖度 ≥ 50%）保护的基因除外，以保留 *FAR1/FHY3*、*MUSTANG* 等驯化转座子基因。进一步删除位于 EDTA 重复屏蔽区（CDS 重叠 ≥ 50%）且无外源证据（RNA-seq/蛋白 hints 或 UTR）的单外显子模型，以及 CDS 长度 < 300 bp 且无同源、无非 TE Pfam 结构域且最大 TPM < 1.0 的短单外显子模型；同时将公共库中被超过 10 个基因同时命中的高拷贝 `uncharacterized/hypothetical` 蛋白排除在同源保留之外，以避免 rDNA 或串联重复阵列混入主集。
>
> 其余基因划分为高可信（HC）与低可信（LC）两级。满足以下任一条件者纳入 HC 主集：（1）命中 `<LINEAGE>` BUSCO 基因；（2）与非 TE 蛋白具有强同源（E ≤ 1×10⁻¹⁰，双向覆盖度 ≥ 50%，排除高拷贝未命名重复）；（3）多外显子且至少 1 个内含子获 RNA-seq 或蛋白证据支持；（4）含明确非 TE Pfam 结构域；（5）单外显子且最大 TPM ≥ 2.0 并具外显子或 UTR 支持。未满足上述条件者单独归档为 LC 集（`<LC_GENES>` 个基因）。在可变剪接层面，每个基因以最高置信层级中 CDS 最长转录本为代表，其余剪接体仅保留多外显子、内含子链唯一且 100% 内含子获 RNA-seq 支持的模型。最后对所有保留转录本进行完整 ORF 硬校验（相框为 0、长度为 3 的倍数、无模糊碱基、标准 ATG 起始与末端终止、无内部终止密码子、蛋白长度 ≥ 50 aa）。最终获得 `<HC_GENES>` 个高可信蛋白编码基因（`<HC_TX>` 条转录本；单外显子比例 `<SE_PCT>`%；CDS 中位长度 `<MED_CDS>` bp；`<UTR_PCT>`% 具 UTR 注释），`<LINEAGE>` 蛋白 BUSCO 完整度达 `<BUSCO_C>`%，与过滤前相比零损失。
