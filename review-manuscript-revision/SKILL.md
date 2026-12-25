---
name: review-manuscript-revision
description: >-
  End-to-end workflow and automated OOXML toolkit for writing, auditing, de-AI humanizing,
  and revising academic review manuscripts (.docx), generating publication-grade vector figures
  (PDF + 300-DPI PNG), applying native Word Track Changes without breaking formatting, verifying
  every reference via Crossref, and drafting point-by-point peer-review response letters.
  Use whenever asked 写综述 / 修改综述 / 综述去AI味 / 审稿意见修改 / 大修回稿 / 写回稿信 /
  修订模式修改Word / 核对参考文献与图表 / 检查论文AI痕迹, or when polishing a scientific review
  for journals such as JIPB, Molecular Plant, Plant Communications, New Phytologist, or Trends in Plant Science.
tags: [academic-review, peer-review, track-changes, docx, humanizer, crossref, figures, rebuttal, plant-genomics]
---

# Academic Review Manuscript Polish & Peer-Review Revision Workflow

A complete, battle-tested runbook and pure-Python OOXML toolkit (`zipfile` + `xml.etree.ElementTree`, zero third-party Word dependencies) for taking a scientific review `.docx` from draft or peer-review comments to a submission-ready package:

```text
Input (.docx draft  OR  submitted .docx + Reviewer Comments)
  │
  ├─ Stage 1  Baseline Extraction & Forensic Audit (scripts/audit_docx_review.py)
  ├─ Stage 2  Literature & Factual Verification (live Crossref API + primary-source check)
  ├─ Stage 3  Structural Synthesis & De-AI Prose Rewrite (references/ai_tells_and_humanization.md)
  ├─ Stage 4  True-Scale Vector Figures & Quantitative Tables (references/figure_and_reviewer_pitfalls.md)
  ├─ Stage 5  Dual .docx Build: Native Word Track Changes + Clean (scripts/ooxml_track_changes_engine.py)
  └─ Stage 6  Point-by-Point Response Letter & Zero-Defect Gate (scripts/audit_docx_review.py)
```

> **Core Golden Rule**: Never rely on generic caveats (*"does not by itself prove..."*, *"not simply X, but Y"*) to fake critical depth, and never trust unverified numbers, citations, or co-author headers. Every claim must earn its number, table row, or verified citation, and `TrackChanges` accepted text must equal `Clean` text byte-for-byte.

---

## Stage 1 — Baseline Extraction & Forensic Audit

Before editing any `.docx` manuscript, inspect its existing styles, author/affiliation block, funding, tables, embedded media (`word/media/image*.png`), and run the automated audit:

```powershell
C:\Users\khjia\.local\bin\python3.11.exe `
  "C:\Users\khjia\.gemini\config\skills\review-manuscript-revision\scripts\audit_docx_review.py" `
  --clean "path\to\manuscript.docx"
```

1. **Preserve manuscript identity & formatting**: Follow the exact page, font, spacing, line-numbering, three-line table, and vector-figure specifications in [references/formatting_and_layout_spec.md](references/formatting_and_layout_spec.md). Keep the exact author list, superscript affiliation indices, corresponding-author emails, funding grants, font family (Times New Roman 12 pt + `SimSun`, 1.5× line spacing, continuous line numbering), and journal citation format.
2. **Pre-submission self-review / Reviewer mapping**:
   - If polishing a **draft before submission**, run the **Pre-Submission "Tough Peer-Reviewer" Checklist** in [references/figure_and_reviewer_pitfalls.md](references/figure_and_reviewer_pitfalls.md) (Section 5: title-to-content balance, end-to-end case studies, empirical vs. simulation claims, denominator precision, G×G×E/debate balance, multi-omics statistical bridges, and non-overstated headings).
   - If revising after **peer review**, build an explicit mapping table linking every Reviewer Major/Minor comment to exact target section(s), paragraph(s), table(s), figure panel(s), new primary references, and quantitative metrics needed.

---

## Stage 2 — Literature & Factual Verification

Reviewers routinely catch conflated studies, synonym genes treated as distinct loci, and imprecise metrics. Verify every factual claim before writing prose:

1. **Verify every new or suspect reference via live Crossref API** (`https://api.crossref.org/works/<DOI>` or query search):
   - Check exact author surnames/initials (first 10 authors + `et al.` for Cell Press / JIPB style), year (`2025a/b` suffixes), **sentence-case** article title (never leave raw Crossref Title Case!), italicized journal title, volume, and article/page numbers (check for missing spaces like `Plant Communications7`).
   - Italicize Latin genus/species names and gene symbols *inside* reference titles (e.g., `(*Phaseolus vulgaris* L.)` — keep taxonomic authority `L.` Roman).
2. **Factual precision checks** (see [references/figure_and_reviewer_pitfalls.md](references/figure_and_reviewer_pitfalls.md)):
   - **Pangenomes**: Strictly separate the number of *de novo* assemblies used to build a pangenome from the number of resequenced accessions genotyped against it; distinguish gene-based, iterative mapping-and-assembly, pairwise assembly-based, and sequence-graph (Minigraph / Minigraph-Cactus / PGGB) approaches.
   - **Genome assemblies**: Apply one consistent 4-tier taxonomy across text, tables, and figures (`Chr-scale`, `Gap-free`, `Near-T2T`, `T2T`); report `NR` rather than guessing unreported QV/LAI metrics; specify haploid vs. phased polyploid size; note independent repeat-array validation (read depth, *k*-mer spectra, Hi-C, optical mapping, FISH).
   - **Gene loci**: Check for synonymous locus names (e.g., *GmSWEET10a* = *GmSWEET39* = *Glyma.15G049200*); separate classical pre-T2T positional cloning from discoveries genuinely enabled by T2T/pangenome resources; separate candidate sweep associations from experimentally validated causal alleles.

---

## Stage 3 — Critical Synthesis & De-AI Prose Humanization

Consult [references/ai_tells_and_humanization.md](references/ai_tells_and_humanization.md) (and pair with `academic-humanizer` when needed) to eliminate every LLM writing fingerprint:

1. **Zero negative-parallelism templates**: Eliminate `"not simply ... but"`, `"not merely ... but"`, `"does not by itself"`, `"does not automatically"`, and cut `"rather than"` to <=2 genuine technical contrasts across the whole paper.
2. **Zero em dashes (`—`) and zero prose semicolons outside parentheses**: Recast em dashes with commas, parentheses, colons, or clean sentence splits.
3. **Eliminate LLM connective & buzzword tics**:
   - Cut `"alongside"` to <=1–2 occurrences in the entire manuscript (replace with `"and"`, `"with"`, `"as well as"`, or split the sentence).
   - Ban stock AI words/metaphors: *cornerstone, proving ground, serves as, unlock/unleash, hallmark (repeated), transformative/transformed, high-value frontier, emerging frontiers, hinges on bridging gaps, will be decisive for, underscoring/illustrating/highlighting* (`-ing` tails), and *"practical roadmap for the next decade / Success will be measured by..."* grand-finale closers.
4. **Break clause-stacked mega-sentences & drumbeat paragraph endings**:
   - Split 65–105-word multi-clause sentences into crisp 15–38-word sentences mixed with short 10–15-word topic sentences.
   - Do **not** end every paragraph with `Together, these studies show...` or a gerund-subject moral (`Doing X will be essential/necessary/an immediate priority for Y`). Let most paragraphs end directly on concrete data, mechanistic comparisons, or falsifiable biological questions.

---

## Stage 4 — True-Scale Vector Figures & Structured Quantitative Tables

Follow [references/figure_and_reviewer_pitfalls.md](references/figure_and_reviewer_pitfalls.md) and [references/formatting_and_layout_spec.md](references/formatting_and_layout_spec.md):

1. **Figures (dual vector `.pdf` + 300-DPI `.png` embedded in `.docx`)**:
   - **No top figure title** on the canvas; use bold parenthesized panel labels `(A)`, `(B)`, `(C)` at ~9.5–10 pt.
   - **True printed font scale** at 180 mm double-column width (`510.2 pt`): minimum label size **>= 4.5 pt**, body labels **5.0–6.5 pt**, subheaders **6.5–7.5 pt**, zero text collisions.
   - **Typography inside figures**: Italicize all Latin genera/species (`*G. max* W82`, `*Medicago* super-pan`, `*Arachis* peg`) and gene symbols (`*Rhg1*`, `*AhYABBY*`), keep suprageneric tribes/families (`Fabaceae`, `Phaseoleae`, `Fabeae`), common nouns (`rhizobia`), and protein families (`NLR`, `CENH3`) Roman, and render chemical subscripts/superscripts (`N₂`, `Na⁺`, `Al³⁺`) properly.
   - **Conceptual honesty**: Never plot schematic speculation as empirical curves; visually separate **established workflows** (solid borders) from **emerging / prospective tools** (dashed borders), and model genomic selection and genome editing as parallel complementary tracks rather than a single linear pipeline.
   - **Visually inspect every rendered `.png`** with `read_file` before embedding into Word.
2. **Tables**:
   - Ungroup distinct species in assembly comparison tables; include quantitative metrics (`Size`, `Contig N50`, `Gaps`, `Telomeres`, `BUSCO`, `QV`, `LAI`, `Repeat validation`).
   - In functional gene tables, include `Discovery Era & Approach`, `Causal Variant Type`, `Functional Evidence & Mechanism`, and `Breeding Utility & Reference`.
   - Categorize database/tool tables explicitly (`Genomic Resources`, `Biological Databases`, `Bioinformatics Software`, `DNA Foundation Models`) with official URLs/GitHub links.

---

## Stage 5 — Dual `.docx` Generation (Native Word Track Changes + Clean)

Use the reusable engine in [scripts/ooxml_track_changes_engine.py](scripts/ooxml_track_changes_engine.py) to generate **both** `*_TrackChanges.docx` and `*_Clean.docx` from the exact same rewrite dictionary:

- Write prose and table cells using lightweight inline markup: `**bold**`, `*italic*`, `^{superscript}`, `_{subscript}` (never leave raw `Na+`, `Al3+`, `N2`, or unitalicized `*in situ*`, `*de novo*`, `*cis*-regulatory`).
- Anchor table insertions to saved XML element references (`anchor_el`) rather than `el.itertext()`, because in `track=True` mode `itertext()` concatenates `<w:del>` + `<w:ins>` text!
- Replace `word/media/image*.png` bytes directly inside the `.docx` zip archive when updating figures so image dimensions, relationships, and captions stay intact.
- Re-sort the entire `References` section strictly by `(normalized_surname_1, initials_1, year, suffix, surname_2)`.

---

## Stage 6 — Point-by-Point Response Letter & Zero-Defect Gate

1. **Generate `Response_to_Reviewers.docx`** (using `ResponseLetterBuilder` in [scripts/ooxml_track_changes_engine.py](scripts/ooxml_track_changes_engine.py)):
   - **CRITICAL**: Copy the exact author list (escaping corresponding-author asterisks as `^{*}` so `*...*` italic parsing never swallows them!) and primary affiliation directly from the target manuscript — never paste from another manuscript template!
   - Include: Cover Note to Editors → Numbered Summary of Key Revisions → Point-by-Point responses to every General, Major, and Minor comment (`Reviewer comment` shaded block → `Response` → `Location of revision` matching exact table column headers and section/paragraph numbers).
   - Apply the same de-AI and zero-em-dash discipline to the Response Letter itself.
2. **Run the mandatory Zero-Defect Gate** on all three output `.docx` files before finishing:
   ```powershell
   C:\Users\khjia\.local\bin\python3.11.exe `
     "C:\Users\khjia\.gemini\config\skills\review-manuscript-revision\scripts\audit_docx_review.py" `
     --clean "path\to\manuscript_Clean.docx" `
     --track "path\to\manuscript_TrackChanges.docx" `
     --response "path\to\Response_to_Reviewers.docx"
   ```
   **All gates must pass**:
   - `TrackChanges accepted == Clean` (`True`) and `nested_ins_del == 0`
   - `Uncited refs == 0`, `Missing citations == 0`, `Sort issues == 0`, `Title-Case / spacing ref bugs == 0`
   - Sequential callout order: `Figure 1A → 1B → 2A...` and `Table 1 → 2 → 3 → 4`
   - `Unformatted chemical formulas == 0`, `Missing italics == 0`, `Wrongly italicized Roman terms == 0`
   - `Em dashes == 0`, `Negative parallelisms == 0`, `Response Letter author match == True`, `Stray markup tokens == 0`.
