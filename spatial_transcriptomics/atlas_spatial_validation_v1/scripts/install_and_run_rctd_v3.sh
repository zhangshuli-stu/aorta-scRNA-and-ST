#!/usr/bin/env bash
# v3: spacexr 2.2.1 source (R/, man/, DESCRIPTION ...) from qmat_dl/rest_noQ.tar.gz (Mac copy); the large
# Qmat files from the user's existing spacexr 2.2.1 install in ~/R/.../4.3.bk (identical md5 to the Mac copy).
# Then installs spacexr into r-lib and runs the four RCTD jobs and the summary.
# Usage (from spatial_aorta root): bash <asv1>/scripts/install_and_run_rctd_v3.sh <asv1 dir>
set -u
A=$1
DL=$A/qmat_dl
LOG=$A/logs/install_and_run_rctd_v3.log
exec >> "$LOG" 2>&1
# make r-lib visible to install subprocesses and to RCTD parallel workers
# ~/.Renviron sets R_LIBS itself, so give these jobs their own environ file with r-lib first
printf 'R_LIBS=%s:/refdir/Rlib\nR_LIBS_USER=/home/data/t080553/R/x86_64-pc-linux-gnu-library/4.5\n' "$PWD/$A/r-lib" > "$A/scripts/Renviron_rctd"
export R_ENVIRON_USER="$PWD/$A/scripts/Renviron_rctd"
# ~/.Rprofile also resets .libPaths(); use a copy of it with r-lib first (same internal mirrors)
cat > "$A/scripts/Rprofile_rctd" <<RPROF
.libPaths(c('$PWD/$A/r-lib', '~/R/x86_64-pc-linux-gnu-library/4.3', '/refdir/Rlib', '/usr/local/lib/R/library'))
options(repos = c(CRAN = 'http://10.10.11.66:8182'), BioC_mirror = 'http://10.10.11.66:8183', Ncpus = 4)
# one BLAS/OpenMP thread per R process, so CPU use = number of RCTD workers (shared-server limit: 8 per task)
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1, OMP_THREAD_LIMIT = 1)
RPROF
export R_PROFILE_USER="$PWD/$A/scripts/Rprofile_rctd"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# RCTD workers per job (server rule: <= 8 CPUs per task); override with CORES=... when allowed
CORES=${CORES:-8}
PKG=$DL/pkg/spacexr
Q=$PKG/inst/extdata/Qmat
declare -A MD5=([Q_mat_1.rds]=0670c9df31a4f81c1396cc9a73ecef44 [Q_mat_2.rds]=aeb0816d32f18da62e2acf460196a6bd
                [Q_mat_3.rds]=e342ae523a68b37c842e59d546b6a1be [Q_mat_4.rds]=1f23e87d41831736681b01f1e9c055ff
                [Q_mat_5.rds]=bb5cdff5addf0c3a676c6f003caf285f [X_vals.rds]=cb1fc1e4bced4ba826c22accb2048209)
ok() { [ -f "$Q/$1" ] && [ "$(md5sum "$Q/$1" | cut -d' ' -f1)" = "${MD5[$1]}" ]; }

echo "[$(date)] v3 start"
rm -rf "$DL/pkg" && mkdir -p "$DL/pkg" && tar -xzf "$DL/rest_noQ.tar.gz" -C "$DL/pkg" || { echo "rest_noQ extract failed"; exit 1; }
sed -i '/^VignetteBuilder/d' "$PKG/DESCRIPTION"

# all Qmat files copied (read-only source) from the user's existing spacexr 2.2.1 install, md5-checked
OLD=/home/data/t080553/R/x86_64-pc-linux-gnu-library/4.3.bk/spacexr/extdata/Qmat
for f in Q_mat_1.rds Q_mat_2.rds Q_mat_3.rds Q_mat_4.rds Q_mat_5.rds X_vals.rds; do
  cp "$OLD/$f" "$Q/$f" && ok $f && echo "$f ok" || { echo "$f bad"; exit 1; }
done

Rscript -e "
.libPaths(c('$PWD/$A/r-lib', .libPaths())); options(Ncpus = 4)
need <- c('readr','ggplot2','pals','Matrix','doParallel','foreach','quadprog','tibble','dplyr','reshape2',
          'fields','mgcv','CompQuadForm','Rfast','locfdr','metafor','data.table')
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
cat('missing deps:', miss, '\n')
if (length(miss)) install.packages(miss, lib = '$PWD/$A/r-lib')
install.packages('$PKG', repos = NULL, type = 'source', lib = '$PWD/$A/r-lib')
library(spacexr, lib.loc = '$PWD/$A/r-lib'); cat('SPACEXR_OK', as.character(packageVersion('spacexr', lib.loc = '$PWD/$A/r-lib')), '\n')
" || { echo "install failed"; exit 1; }
# Pin each job (master, workers and any library threads) to the CORES least busy CPUs, so the job never
# uses more than CORES CPUs even if a library starts its own threads
pick_cpus() {
  local a b
  a=$(grep '^cpu[0-9]' /proc/stat); sleep 3; b=$(grep '^cpu[0-9]' /proc/stat)
  paste <(echo "$a") <(echo "$b") | awk -v n="$CORES" '{
      ia=$5+$6; ta=0; for(i=2;i<=11;i++) ta+=$i; ib=$16+$17; tb=0; for(i=13;i<=22;i++) tb+=$i;
      busy=1-(ib-ia)/((tb-ta)+1e-9); sub("cpu","",$1); print busy, $1 }' | sort -g | head -n "$CORES" | cut -d' ' -f2 | paste -sd,
}
for job in "visium L1" "merscope L1" "visium L2" "merscope L2"; do
  set -- $job
  CPUS=$(pick_cpus)
  echo "[$(date)] RCTD $1 $2 on CPUs $CPUS"
  taskset -c "$CPUS" Rscript $A/scripts/02_run_rctd.R . $A $1 $2 $CORES > $A/logs/rctd_$1_$2.log 2>&1; rc=$?
  echo "[$(date)] RCTD $1 $2 exit=$rc"
done
taskset -c "$(pick_cpus)" Rscript $A/scripts/03_summarise_validation.R . $A > $A/logs/03_summarise_validation.log 2>&1; rc=$?
echo "[$(date)] all done exit=$rc"
