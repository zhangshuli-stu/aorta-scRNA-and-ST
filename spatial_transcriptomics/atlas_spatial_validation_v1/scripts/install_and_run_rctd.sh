#!/usr/bin/env bash
# Wait for the spacexr source download, install it into the local r-lib, then run the four RCTD jobs.
# Usage (from spatial_aorta root): bash <asv1>/scripts/install_and_run_rctd.sh <asv1 dir>
set -u
A=$1
DL=$A/qmat_dl
LOG=$A/logs/install_and_run_rctd.log
exec >> "$LOG" 2>&1
echo "[$(date)] waiting for download"
# curl writes the final status line to dl.log when it exits
until [ -s "$DL/dl.log" ]; do sleep 60; done
echo "[$(date)] curl finished: $(cat $DL/dl.log)"
tar -tzf "$DL/spacexr_master.tar.gz" > /dev/null || { echo "archive incomplete"; exit 1; }
rm -rf "$DL/src" && mkdir -p "$DL/src"
tar -xzf "$DL/spacexr_master.tar.gz" -C "$DL/src" \
  spacexr-master/DESCRIPTION spacexr-master/NAMESPACE spacexr-master/LICENSE \
  spacexr-master/R spacexr-master/man spacexr-master/inst
sed -i '/^VignetteBuilder/d' "$DL/src/spacexr-master/DESCRIPTION"
Rscript -e "
.libPaths(c('$PWD/$A/r-lib', .libPaths())); options(repos = 'https://cloud.r-project.org', Ncpus = 8)
need <- c('readr','ggplot2','pals','Matrix','doParallel','foreach','quadprog','tibble','dplyr','reshape2',
          'fields','mgcv','CompQuadForm','Rfast','locfdr','metafor','data.table')
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
cat('missing deps:', miss, '\n')
if (length(miss)) install.packages(miss, lib = '$PWD/$A/r-lib')
install.packages('$DL/src/spacexr-master', repos = NULL, type = 'source', lib = '$PWD/$A/r-lib')
library(spacexr, lib.loc = '$PWD/$A/r-lib'); cat('SPACEXR_OK', as.character(packageVersion('spacexr', lib.loc = '$PWD/$A/r-lib')), '\n')
" || { echo "install failed"; exit 1; }
for job in "visium L1" "merscope L1" "visium L2" "merscope L2"; do
  set -- $job
  echo "[$(date)] RCTD $1 $2"
  Rscript $A/scripts/02_run_rctd.R . $A $1 $2 48 > $A/logs/rctd_$1_$2.log 2>&1
  echo "[$(date)] RCTD $1 $2 exit=$?"
done
Rscript $A/scripts/03_summarise_validation.R . $A > $A/logs/03_summarise_validation.log 2>&1
echo "[$(date)] all done exit=$?"
