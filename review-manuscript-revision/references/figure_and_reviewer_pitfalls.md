# Scientific, Typographic & Peer-Review Pitfalls Checklist

A checklist of concrete errors caught during peer review and forensic audits of genomics and breeding review articles.

---

## 1. Nomenclature, Italics & Chemical Formulas ( Manuscript + Tables + Figures + References )

1. **Taxonomic ranks**:
   - **Italicize** all plant, animal, fungal, and bacterial genera, species, and subspecies (`*Glycine max*`, `*Pisum sativum*`, `*Bradyrhizobium*`, `*Sinorhizobium*/*Ensifer*`, `*Heterodera glycines*`, `*Agrobacterium rhizogenes*`).
   - Keep **Roman (upright)** all suprageneric ranks: families (`Fabaceae`, `Leguminosae`, `Solanaceae`), subfamilies (`Papilionoideae`), tribes (`Phaseoleae`, `Fabeae`, `Trifolieae`), clades (`Fabids`, `IRLC`), taxonomic authorities (`L.`, `Walp.`, `Sweet`), and common English nouns (`rhizobia`, `bradyrhizobia`).
2. **Genes vs. Proteins**:
   - **Italicize** plant/bacterial gene and locus symbols (`*Dt1*`, `*E1*`, `*GmSWEET10a*`, `*AhYABBY*`, `*Rhg1*`, `*NIN*`, `*RPG*`, `*nod*`, `*nif*`, `*fix*`) and karyotype variables (`2*n* = 4*x* = 40`, `*k*-mer`, `*r* = 0.81`).
   - Keep **Roman** encoded proteins and protein/domain families (`NLR`, `CENH3`, `DELLA`, `ALMT`, `MATE`, `CCaMK`, `SYMRK`).
   - **Italicize** Latin scholarly terms (`*de novo*`, `*in situ*`, `*in vitro*`, `*in vivo*`, `*cis*-regulatory`, `*trans*-acting`, `*per se*`) in headings, text, tables, and figure panels.
3. **Chemical formulas & ionic charges**:
   - Never leave plain-text `Na+`, `K+`, `Ca2+`, `Mg2+`, `Al3+`, `Fe2+`, `NH4+`, `NO3-`, `N2`, `CO2`, `O2`, `H2O2` in text, tables, or **figure panels**.
   - Use Word `<w:vertAlign w:val="superscript"/>` / `"subscript"` (`Na^{+}`, `Al^{3+}`, `N_{2}`) in `.docx` and explicit subscript offset (`N₂`) in vector figures.

---

## 2. Genomics & Breeding Domain Pitfalls

1. **Assembly completeness tiers**:
   - Never label a near-complete assembly (e.g., 20/22 telomeres or 9/11 T2T chromosomes) as `T2T` in a figure while calling it `near-complete` in a table. Define and enforce 4 tiers everywhere: `Chr-scale` (pseudomolecules with internal repeat gaps), `Gap-free` (0 internal gaps, incomplete telomeres), `Near-T2T` (0 or few gaps, most chromosomes T2T), and `T2T` (0 gaps, all telomeres and centromeres verified).
2. **Repeat array lengths vs. gap closure**:
   - Never imply that single ultra-long ONT reads traverse multi-megabase satellite arrays or that closing a gap proves accurate satellite/rDNA copy number. Distinguish individual reads spanning moderate repeats from overlapping-read assembly of Mb-scale arrays, and cite independent validation (uniform HiFi/ONT read depth, *k*-mer multiplicity, Hi-C continuity, optical mapping, FISH).
3. **Pangenome methodology & accession counts**:
   - Always separate **assemblies used to construct the pangenome** (e.g., 14 assemblies) from **resequenced accessions genotyped against it** (e.g., 2,320 accessions).
   - Never lump iterative short-read mapping-and-assembly pangenomes with sequence-graph pangenomes (Minigraph, Minigraph-Cactus, PGGB).
4. **Classical vs. T2T-enabled gene discovery**:
   - Clearly distinguish genes cloned via classical pre-T2T linkage/GWAS mapping from structural or non-reference loci directly uncovered by T2T assemblies or pangenomes.
   - Check every gene pair for **synonymy** against reference locus IDs (e.g., *GmSWEET10a* and *GmSWEET39* both refer to *Glyma.15G049200*).
5. **Predictive breeding honesty**:
   - Do not draw schematic curves claiming `SNP + SV > SNP` prediction accuracy unless plotting real published numbers; clearly label established workflows (solid boxes) vs. emerging/prospective tools (dashed boxes), and treat genomic selection (polygenic GEBVs) and genome editing (validated major alleles) as parallel, complementary tracks.
   - Distinguish DNA foundation models' demonstrated zero-shot variant-effect scoring from their still-prospective performance on quantitative agronomic traits vs. GBLUP/RR-BLUP.

---

## 3. Vector Figure Typography & Layout Rules

1. **No figure title at top of canvas**; panel labels must use bold parentheses `(A)`, `(B)`, `(C)` at ~9.5–10 pt.
2. **True print font scale**: Compute exact point sizes at journal column width (180 mm = `510.236 pt`). Keep all text strictly within **4.5 pt – 10.0 pt** (body labels 5.0–6.5 pt).
3. **Mixed Italic/Roman kerning**: When rendering multi-segment text (`*Rhg1* CNV`, `CNV (*Rhg1*)`, `*A. hypogaea* 4x`), add ~`0.14 × font_size` horizontal clearance when transitioning from an `Italic` segment to a `Roman` segment so right-leaning italic glyphs never collide with parentheses or following letters, and use exact glyph width measurement (`MeasureString` with `GenericTypographic` + `MeasureTrailingSpaces` in GDI+) rather than heuristic character averages.
4. **Synchronize numbers across figures and tables**: Genome sizes in cladogram bar charts (Figure 1A) must match Table 1 values (e.g., `515 Mb` for `514.85 Mb`, `523 Mb` for `523.32 Mb`, `494 Mb` for `494.47 Mb`).
5. **AI figure disclosure**: If figures were generated programmatically via Python/vector scripts from author-curated data rather than raster generative AI image synthesis, state this explicitly in the AI declaration so journals do not mistake vector schematics for Midjourney/DALL·E output.

---

## 4. Response Letter Synchronization Pitfalls

1. **Verify the exact co-author list and affiliation**: Always extract the author list directly from `[P1]` of the target manuscript `.docx` — never copy a Response Letter header from another paper!
2. **Escape corresponding-author asterisks**: In lightweight `*italic*` markup parsers, two single asterisks (`Na-Na Li*, and Kai-Hua Jia*`) will be misparsed as an italic span swallowing the asterisks! Always format them as superscripts (`Na-Na Li^{*}, and Kai-Hua Jia^{*}`).
3. **Match table column headers and section/paragraph indices**: Verify every `"Location of revision"` line and every quoted column/category name in the Response Letter against the final compiled `Clean.docx`.

---

## 5. Pre-Submission "Tough Peer-Reviewer" Checklist

Before submitting *any* review manuscript, audit it against these common Major-Revision triggers drawn from real peer-review critiques:

1. **Title-to-content proportionality**: If the title promises an applied outcome (e.g., *predictive breeding*, *climate resilience*, *crop improvement*), that theme must receive a substantial dedicated section, quantitative evidence, and ideally a benchmark table — not two brief paragraphs tacked onto the end.
2. **Worked-through case studies (no name-dropping)**: Include at least 1–2 end-to-end examples tracing *resource/pangenome discovery → specific structural or sequence variant → functional/field validation → realized outcome* (e.g., cultivar name, trial design, % gain).
3. **Empirical vs. simulation vs. theoretical claims**: For proposed breeding or engineering strategies (e.g., deleterious-load purging via OCS, *de novo* domestication, DNA foundation models), explicitly state whether each claim rests on field trials, simulations, or theory, and always note trade-offs and risks (e.g., repulsion-phase linkage drag losing favorable alleles).
4. **Biological-barrier realism**: Never imply that better genomic coordinates alone solve biological constraints (e.g., T2T maps locate inversions and cold spots, but breaking linkage drag in suppressed-recombination intervals still requires large recombinant populations, crossover modifiers, or editing).
5. **Exact denominator & cross-species range checks**:
   - Check every percentage's exact denominator (e.g., *"20.1% of nonredundant genes in one 4× assembly"* ≠ *"core genes conserved across the genus"*).
   - Never generalize narrow biological ranges (e.g., gene counts, repeat fractions) across species with contrasting ploidies and annotation pipelines.
6. **Balanced coverage of active debates & G×G×E**: Check whether recent studies challenge a classic single-origin or single-pathway consensus; for symbiosis or microbiome traits, connect host genetics to microbial variation and environment (G×G×E), not just host signaling genes.
7. **Analytical bridge for multi-omics**: When reviewing transcriptomics, single-cell, spatial, epigenomics, or 3D chromatin, go beyond listing atlases — explain the statistical methods linking natural variation to molecular and agronomic phenotypes (eQTL, TWAS, ASE, methylation QTL, colocalization).
8. **Proportional, non-overstated headings**: Audit section titles for sweeping claims (e.g., *"X as primary engines of Y"* → *"Contributions of X, Y, and Z to..."*).
9. **No conflated genes, traits, or wave labels**:
   - Give distinct genes their own rows in summary tables (e.g., *NIN* vs. *RPG*).
   - Separate distinct phenotypes in figures and tables (e.g., pod/seed size loci vs. geocarpy signaling).
   - Verify figure legends cite sources for phylogenies, quantitative metrics, and mechanisms, and that every milestone sits inside the correct time-wave description.
10. **Standardized resource tables**: Always separate genomic/pangenome resources, biological databases, bioinformatics software, and AI/foundation models into distinct categories with official URLs or repository links.

