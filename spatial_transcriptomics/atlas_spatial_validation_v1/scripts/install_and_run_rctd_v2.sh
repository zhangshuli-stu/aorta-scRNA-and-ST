#!/usr/bin/env bash
# v2: codeload cannot resume and curl stops at its 2 h limit, so the package is assembled from three parts:
#   - Q_mat_1-3.rds from the (partial) codeload tarball on the server
#   - Q_mat_4-5.rds from 2 MB chunks uploaded from the Mac (qmat_dl/chunks)
#   - everything else (R/, man/, DESCRIPTION, X_vals.rds ...) from qmat_dl/rest_noQ.tar.gz
# Every Qmat file is checked against the md5 of the Mac copy (spacexr 2.2.1) before install.
# Then installs spacexr into r-lib and runs the four RCTD jobs and the summary.
# Usage (from spatial_aorta root): bash <asv1>/scripts/install_and_run_rctd_v2.sh <asv1 dir>
set -u
A=$1
DL=$A/qmat_dl
LOG=$A/logs/install_and_run_rctd_v2.log
exec >> "$LOG" 2>&1
PKG=$DL/pkg/spacexr
Q=$PKG/inst/extdata/Qmat
declare -A MD5=([Q_mat_1.rds]=0670c9df31a4f81c1396cc9a73ecef44 [Q_mat_2.rds]=aeb0816d32f18da62e2acf460196a6bd
                [Q_mat_3.rds]=e342ae523a68b37c842e59d546b6a1be [Q_mat_4.rds]=1f23e87d41831736681b01f1e9c055ff
                [Q_mat_5.rds]=bb5cdff5addf0c3a676c6f003caf285f [X_vals.rds]=cb1fc1e4bced4ba826c22accb2048209)
ok() { [ -f "$Q/$1" ] && [ "$(md5sum "$Q/$1" | cut -d' ' -f1)" = "${MD5[$1]}" ]; }

echo "[$(date)] v2 start"
rm -rf "$DL/pkg" && mkdir -p "$DL/pkg" && tar -xzf "$DL/rest_noQ.tar.gz" -C "$DL/pkg" || { echo "rest_noQ extract failed"; exit 1; }
sed -i '/^VignetteBuilder/d' "$PKG/DESCRIPTION"

# Q_mat_1-3 from the codeload tarball (wait until curl has stopped writing it)
while pgrep -f "spacexr_master.tar.gz" | grep -v $$ > /dev/null; do sleep 60; done
for f in Q_mat_1.rds Q_mat_2.rds Q_mat_3.rds; do
  tar -xzf "$DL/spacexr_master.tar.gz" -O "spacexr-master/inst/extdata/Qmat/$f" > "$Q/$f" 2>/dev/null
  ok $f && echo "$f ok (codeload)" || echo "$f incomplete in codeload tarball"
done
ok Q_mat_1.rds && ok Q_mat_2.rds || { echo "Q_mat_1/2 bad"; exit 1; }
# Q_mat_3 fallback: the complete 2 MB chunks of the partial file, plus the missing chunks from the Mac (q3.md5)
if ! ok Q_mat_3.rds; then
  mkdir -p "$DL/chunks3" && split -b 2m "$Q/Q_mat_3.rds" "$DL/chunks3/q3_"
  touch "$DL/q3_partial_split.done"
  until [ -f "$DL/q3.md5" ] && (cd "$DL/chunks3" && md5sum -c --quiet ../q3.md5 > /dev/null 2>&1); do sleep 60; done
  cat "$DL"/chunks3/q3_* > "$Q/Q_mat_3.rds"
  ok Q_mat_3.rds && echo "Q_mat_3.rds ok (partial + Mac chunks)" || { echo "Q_mat_3 bad"; exit 1; }
fi

# Q_mat_4-5 from the uploaded chunks (wait until every chunk matches its md5)
until (cd "$DL/chunks" && md5sum -c --quiet ../chunks.md5 > /dev/null 2>&1); do sleep 60; done
cat "$DL"/chunks/q4_* > "$Q/Q_mat_4.rds"; cat "$DL"/chunks/q5_* > "$Q/Q_mat_5.rds"
for f in Q_mat_4.rds Q_mat_5.rds X_vals.rds; do ok $f && echo "$f ok" || { echo "$f bad"; exit 1; }; done

Rscript -e "
.libPaths(c('$PWD/$A/r-lib', .libPaths())); options(repos = 'https://cloud.r-project.org', Ncpus = 8)
need <- c('readr','ggplot2','pals','Matrix','doParallel','foreach','quadprog','tibble','dplyr','reshape2',
          'fields','mgcv','CompQuadForm','Rfast','locfdr','metafor','data.table')
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
cat('missing deps:', miss, '\n')
if (length(miss)) install.packages(miss, lib = '$PWD/$A/r-lib')
install.packages('$PKG', repos = NULL, type = 'source', lib = '$PWD/$A/r-lib')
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
