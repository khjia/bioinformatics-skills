## 44_render_one.R ---- render one trait report (prefix, trait) with the step-based template
Sys.setenv(RSTUDIO_PANDOC = "/media/nfs1/hermes/miniforge3/bin")
suppressMessages(library(rmarkdown))
W <- "/media/nfs1/hermes/project/yuanbaofeng/09.postgwas2"
Sys.setenv(GWAS_WDIR = W)
source(file.path(W, "scripts/00_config.R"))
a <- commandArgs(trailingOnly = TRUE)
p <- a[1]; tr <- a[2]
cn_vee <- c(vee_alpha = "α-生育酚", vee_beta = "β-生育酚", vee_gamma = "γ-生育酚",
            vee_delta = "δ-生育酚", vee_total = "VE 总量")
cn <- if (p == "fa") unname(trait_cn[tr]) else unname(cn_vee[tr])
safe <- function(x) gsub("[ /\\\\*?\"<>|]", "", gsub(":", "-", x))
out <- sprintf("元宝枫_%s_单性状GWAS分析报告_%s.html", safe(cn), format(Sys.Date(), "%Y-%m-%d"))
ok <- tryCatch({
  render(file.path(W, "report/21_trait_report_v2.Rmd"), output_file = out,
         output_dir = file.path(W, "report"),
         intermediates_dir = tempdir(), knit_root_dir = W,
         params = list(prefix = p, trait = tr, cn = cn),
         envir = new.env(parent = globalenv()), quiet = TRUE)
  TRUE
}, error = function(e) { cat("FAIL", tr, conditionMessage(e), "\n"); FALSE })
cat(if (ok) sprintf("OK %s\n", tr) else sprintf("FAIL %s\n", tr))
