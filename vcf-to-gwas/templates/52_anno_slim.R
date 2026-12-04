## 52_anno_slim.R ---- parse the combined annotation table into report-friendly fields
suppressMessages(library(data.table))
WDIR <- Sys.getenv("GWAS_WDIR", "/media/nfs1/hermes/project/yuanbaofeng/09.postgwas2")
source(file.path(WDIR, "scripts/00_config.R"))

a <- fread(anno_file, sep = "\t", quote = "", na.strings = c("", "-", "NA"))
cat("rows:", nrow(a), " cols:", ncol(a), "\n")

g <- function(x) gsub("^-$|^NA$", NA_character_, trimws(as.character(x)))

out <- data.table(gene = a$gene)
out[, name := g(a$Preferred_name)]
out[, eggnog_desc := g(a[["eggNOG free text description"]])]

## Swiss-Prot: sp|ACC|NAME_ARATH description OS=...
sw <- g(a$Swiss_Prot)
out[, swiss_name := fifelse(is.na(sw), NA_character_, sub("^sp\\|[^|]+\\|([^ ]+) .*$", "\\1", sw))]
out[, swiss_desc := fifelse(is.na(sw), NA_character_, sub("^sp\\|[^|]+\\|[^ ]+ (.*) OS=.*$", "\\1", sw))]

## NR: gi|...| description [species]
nr <- g(a$NR)
out[, nr_desc := fifelse(is.na(nr), NA_character_, sub("^.*\\| ", "", nr))]
out[, nr_desc := fifelse(is.na(nr_desc), NA_character_, sub(" \\[[^]]*\\]$", "", nr_desc))]
out[, nr_species := fifelse(is.na(nr), NA_character_, sub("^.*\\[([^]]*)\\]$", "\\1", nr))]

## EC / KEGG
out[, ec := g(a$EC)]
ko <- g(a$KEGG_ko)
out[, ko := fifelse(is.na(ko), NA_character_, gsub("~", " ", ko))]

## KEGG pathway names: "ko00062~Fatty acid elongation; ko01110~..."
pw <- g(a$KEGG_Pathway)
parse_pw <- function(x) {
  if (is.na(x)) return(NA_character_)
  p <- trimws(strsplit(x, ";")[[1]])
  nm <- sub("^[^~]*~", "", p)
  nm <- nm[nzchar(nm)]
  if (!length(nm)) return(NA_character_)
  paste(head(nm, 2), collapse = "；")
}
out[, pathway := vapply(pw, parse_pw, character(1))]
out[, module := g(a$KEGG_Module)]

## Pfam: first two domain names, trimmed
pf <- g(a$Pfam)
parse_pf <- function(x) {
  if (is.na(x)) return(NA_character_)
  p <- trimws(strsplit(x, ";")[[1]])
  nm <- sub("^PF[0-9]+ ", "", p)
  nm <- nm[nzchar(nm)]
  nm <- ifelse(nchar(nm) > 38, paste0(substr(nm, 1, 36), "…"), nm)
  if (!length(nm)) return(NA_character_)
  paste(head(nm, 2), collapse = "；")
}
out[, pfam := vapply(pf, parse_pf, character(1))]

## Arabidopsis homolog
at <- g(a$A.thaliana)
out[, at_id := fifelse(is.na(at), NA_character_, sub("\\..*$", "", sub(" .*$", "", at)))]
out[, at_desc := fifelse(is.na(at), NA_character_,
                         sub('.*description:"([^"]*)".*', "\\1", at))]
out[!is.na(at_desc) & at_desc == at, at_desc := NA_character_]

## COG category letters -> short meaning
COGMAP <- c(J = "翻译", K = "转录", L = "复制修复", D = "细胞周期", O = "翻译后修饰",
            M = "膜与细胞壁", N = "细胞运动", P = "离子转运", T = "信号转导",
            U = "囊泡运输", V = "防御", W = "胞外结构", Y = "核结构", Z = "细胞骨架",
            A = "RNA加工", B = "染色质", C = "能量代谢", E = "氨基酸代谢",
            F = "核苷酸代谢", G = "糖代谢", H = "辅酶代谢", I = "脂质代谢",
            Q = "次生代谢", R = "通用功能", S = "功能未知")
cog <- g(a[["COG Functional Category"]])
out[, cog := fifelse(is.na(cog), NA_character_,
                     vapply(strsplit(gsub("[^A-Z]", "", cog), ""), function(s) {
                       if (!length(s)) return(NA_character_)
                       paste0(paste(s, collapse = "/"), " ", paste(unique(COGMAP[s]), collapse = "/"))
                     }, character(1)))]

## GO count
go <- g(a$GOs)
out[, n_go := fifelse(is.na(go), 0L, lengths(regmatches(go, gregexpr("GO:", go))))]

## unified short annotation: name > swiss > eggNOG > NR > Pfam
out[, anno_main := fcase(
  !is.na(name), name,
  !is.na(swiss_name) & !is.na(swiss_desc), paste0(swiss_name, "：", swiss_desc),
  !is.na(swiss_desc), swiss_desc,
  !is.na(eggnog_desc), eggnog_desc,
  !is.na(nr_desc), nr_desc,
  !is.na(pfam), pfam,
  default = "未注释")]
out[, anno_main := ifelse(nchar(anno_main) > 70, paste0(substr(anno_main, 1, 68), "…"), anno_main)]

keep <- c("gene", "name", "anno_main", "ec", "pfam", "pathway", "module", "ko",
          "at_id", "at_desc", "cog", "n_go", "swiss_name", "swiss_desc",
          "eggnog_desc", "nr_desc", "nr_species")
out <- out[, ..keep]
fwrite(out, file.path(data_dir, "gene_annotation_slim.tsv"), sep = "\t")

cat("coverage:\n")
cat(sprintf("  name          %5.1f%%\n", 100 * mean(!is.na(out$name))))
cat(sprintf("  any anno_main %5.1f%% (未注释 %.1f%%)\n", 100 * mean(out$anno_main != "未注释"),
            100 * mean(out$anno_main == "未注释")))
cat(sprintf("  EC            %5.1f%%\n", 100 * mean(!is.na(out$ec))))
cat(sprintf("  Pfam          %5.1f%%\n", 100 * mean(!is.na(out$pfam))))
cat(sprintf("  pathway       %5.1f%%\n", 100 * mean(!is.na(out$pathway))))
cat(sprintf("  AT            %5.1f%%\n", 100 * mean(!is.na(out$at_id))))
cat(sprintf("  COG           %5.1f%%\n", 100 * mean(!is.na(out$cog))))
cat(sprintf("  GO>=1         %5.1f%%\n", 100 * mean(out$n_go > 0)))
cat("DONE 52\n")
