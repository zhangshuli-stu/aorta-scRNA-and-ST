#!/usr/bin/env bash
# v3: first the atlas main cell types (CT, 13 labels of `celltype`) on Visium and MERSCOPE, then the rest of
# MERSCOPE L2. Builds the CT reference (01b) if missing. v2 header: MERSCOPE L2 split into parts;
# that can run in parallel; 02b_merge_parts.R joins them. Same time-of-day CPU budget for the shared server:
#   07:00-20:00  8 CPUs in total      20:00-23:00  12 CPUs      23:00-07:00  32 CPUs
# Each job: 4-8 workers (server rule: <= 8 CPUs per task), pinned with taskset to the least busy CPUs, one
# BLAS/OpenMP thread per R process. The budget gates new launches only. A job is done when its output dir has
# sessionInfo.txt (written last). Jobs already running (from the v1 scheduler) are detected and counted as 8.
# At most 2 launches per job. When all are done: merge the parts, then 03_summarise_validation.R.
# Usage (from spatial_aorta root): bash <asv1>/scripts/run_rctd_scheduler_v3.sh <asv1 dir>
set -u
A=$1
LOG=$A/logs/run_rctd_scheduler.log
exec >> "$LOG" 2>&1
export R_ENVIRON_USER="$PWD/$A/scripts/Renviron_rctd" R_PROFILE_USER="$PWD/$A/scripts/Rprofile_rctd"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
K=3
JOBS=("visium CT" "merscope CT" "merscope L2 2/$K" "merscope L2 3/$K")
MAXJOB=8; MINJOB=4

budget() {
  local h=$((10#$(date +%H)))
  if   [ $h -ge 7 ] && [ $h -lt 20 ]; then echo 8
  elif [ $h -ge 20 ] && [ $h -lt 23 ]; then echo 12
  else echo 32; fi
}
pick_cpus() {  # $1 = number of CPUs; least busy over a 3 s sample
  local a b
  a=$(grep '^cpu[0-9]' /proc/stat); sleep 3; b=$(grep '^cpu[0-9]' /proc/stat)
  paste <(echo "$a") <(echo "$b") | awk '{
      ia=$5+$6; ta=0; for(i=2;i<=11;i++) ta+=$i; ib=$16+$17; tb=0; for(i=13;i<=22;i++) tb+=$i;
      busy=1-(ib-ia)/((tb-ta)+1e-9); sub("cpu","",$1); print busy, $1 }' | sort -g | head -n "$1" | cut -d' ' -f2 | paste -sd,
}
# $1 ds, $2 level, $3 optional k/K
key_of() { if [ -n "${3:-}" ]; then echo "$1_$2_part${3%/*}of${3#*/}"; else echo "$1_$2"; fi; }
dir_of() { echo "$A/rctd/$(key_of "$@")"; }
is_done() { [ -f "$(dir_of "$@")/sessionInfo.txt" ]; }
job_pid() {  # R exec line of a running instance (v1 or v2 script)
  if [ -n "${3:-}" ]; then pgrep -f "02_run_rctd(_v[23])?\.R( --args)? \. $A $1 $2 [0-9]+ $3\$" | head -1
  else pgrep -f "02_run_rctd(_v[23])?\.R( --args)? \. $A $1 $2 [0-9]+\$" | head -1; fi
}
launches() { cat "$(dir_of "$@")/launches" 2>/dev/null || echo 0; }

declare -A CORES_OF
if [ ! -f $A/reference/rctd_reference_CT.rds ]; then
  echo "[$(date)] build CT reference"
  taskset -c "$(pick_cpus 1)" Rscript $A/scripts/01b_build_rctd_reference_celltype.R /home/data/t080553/aorta $A/reference > $A/logs/01b_build_reference_CT.log 2>&1; rc=$?
  echo "[$(date)] CT reference exit=$rc"; [ $rc -eq 0 ] || exit 1
fi
echo "[$(date)] scheduler v3 start (CT first, then MERSCOPE L2 parts)"
while :; do
  used=0; pending=(); n_done=0
  for j in "${JOBS[@]}"; do
    set -- $j
    if is_done "$@"; then n_done=$((n_done + 1)); continue; fi
    pid=$(job_pid "$@")
    if [ -n "$pid" ]; then used=$((used + ${CORES_OF[$(key_of "$@")]:-8})); continue; fi
    if [ "$(launches "$@")" -ge 2 ]; then n_done=$((n_done + 1)); continue; fi   # gave up on this job
    pending+=("$j")
  done
  if [ $n_done -eq ${#JOBS[@]} ]; then break; fi
  free=$(( $(budget) - used ))
  for j in "${pending[@]}"; do
    [ $free -lt $MINJOB ] && break
    set -- $j
    c=$(( free < MAXJOB ? free : MAXJOB ))
    cpus=$(pick_cpus $c)
    k=$(key_of "$@"); d=$(dir_of "$@")
    CORES_OF[$k]=$c
    mkdir -p "$d"; echo $(( $(launches "$@") + 1 )) > "$d/launches"
    echo "[$(date)] start RCTD $k with $c workers on CPUs $cpus (budget $(budget), in use $used)"
    ( taskset -c "$cpus" Rscript $A/scripts/02_run_rctd_v3.R . $A $1 $2 $c ${3:-} > $A/logs/rctd_$k.log 2>&1; rc=$?
      echo "[$(date)] RCTD $k exit=$rc" ) &
    sleep 20   # let the job appear in the process table before the next check
    used=$((used + c)); free=$((free - c))
  done
  sleep 60
done
wait
echo "[$(date)] all RCTD jobs finished; not done: $(for j in "${JOBS[@]}"; do set -- $j; is_done "$@" || echo -n "$(key_of "$@") "; done)"
taskset -c "$(pick_cpus 2)" Rscript $A/scripts/02b_merge_parts.R $A merscope L2 $K > $A/logs/02b_merge_merscope_L2.log 2>&1; rc=$?
echo "[$(date)] merge merscope L2 exit=$rc"
taskset -c "$(pick_cpus 4)" Rscript $A/scripts/03_summarise_validation.R . $A > $A/logs/03_summarise_validation.log 2>&1; rc=$?
echo "[$(date)] all done exit=$rc"
