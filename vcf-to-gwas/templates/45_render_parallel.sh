#!/bin/bash
cd /media/nfs1/hermes/project/yuanbaofeng/09.postgwas2 || exit 1
export PATH=/media/nfs1/hermes/miniforge3/bin:$PATH
export RSTUDIO_PANDOC=/media/nfs1/hermes/miniforge3/bin
export GWAS_WDIR=$PWD
R=/media/nfs1/hermes/miniforge3/bin/Rscript
J=$HOME/scratch/render_jobs.txt

FA="oil_g100g protein_g100g seed_weight_g fa_C16_0 fa_C16_1 fa_C18_0 fa_C18_1 fa_C18_2 fa_C18_3n6 fa_C18_3n3 fa_C20_0 fa_C20_1 fa_C20_2 fa_C22_0 fa_C22_1 fa_C24_0 fa_C24_1"
VEE="vee_alpha vee_beta vee_gamma vee_delta vee_total"

: > "$J"
for t in $FA;  do echo "fa $t"  >> "$J"; done
for t in $VEE; do echo "vee $t" >> "$J"; done

xargs -P 4 -L 1 "$R" scripts/44_render_one.R < "$J" > logs/render_parallel.log 2>&1
echo "PARALLEL DONE"
grep -c "^OK" logs/render_parallel.log
grep "^FAIL" logs/render_parallel.log
