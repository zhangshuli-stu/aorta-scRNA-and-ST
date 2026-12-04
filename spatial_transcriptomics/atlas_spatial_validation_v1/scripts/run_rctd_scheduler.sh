#!/usr/bin/env bash
# Run the remaining RCTD jobs under a time-of-day CPU budget for the shared server:
#   07:00-20:00  8 CPUs in total      20:00-23:00  12 CPUs      23:00-07:00  32 CPUs
# Each job gets at most 8 CPUs (server rule) and at least 4, and is pinned with taskset to the least busy
# CPUs, with one BLAS/OpenMP thread per R process. The budget only gates new launches; running jobs keep
# their CPUs. A job is done when rctd/<job>/sessionInfo.txt exists (02_run_rctd.R writes it last).
# A job already running (started by install_and_run_rctd_v3.sh) is detected and counted as 8 CPUs.
# When all four are done, runs 03_summarise_validation.R.
# Usage (from spatial_aorta root): bash <asv1>/scripts/run_rctd_scheduler.sh <asv1 dir>
set -u
A=$1
LOG=$A/logs/run_rctd_scheduler.log
exec >> "$LOG" 2>&1
export R_ENVIRON_USER="$PWD/$A/scripts/Renviron_rctd" R_PROFILE_USER="$PWD/$A/scripts/Rprofile_rctd"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
JOBS=("visium L1" "merscope L1" "visium L2" "merscope L2")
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
dir_of() { echo "$A/rctd/$1_$2"; }
is_done() { [ -f "$(dir_of $1 $2)/sessionInfo.txt" ]; }
job_pid() { pgrep -f "02_run_rctd.R( --args)? \. $A $1 $2 " | head -1; }   # running instance (R exec line), if any

declare -A CORES_OF
echo "[$(date)] scheduler start"
while :; do
  used=0; pending=(); n_done=0
  for j in "${JOBS[@]}"; do
    set -- $j
    if is_done $1 $2; then n_done=$((n_done + 1)); continue; fi
    pid=$(job_pid $1 $2)
    if [ -n "$pid" ]; then used=$((used + ${CORES_OF[$1_$2]:-8})); continue; fi
    if [ -f "$(dir_of $1 $2)/FAILED" ]; then n_done=$((n_done + 1)); continue; fi
    # at most 2 launches per job, so a job that keeps failing is not restarted forever
    if [ "$(cat "$(dir_of $1 $2)/launches" 2>/dev/null || echo 0)" -ge 2 ]; then n_done=$((n_done + 1)); continue; fi
    pending+=("$j")
  done
  if [ $n_done -eq ${#JOBS[@]} ]; then break; fi
  free=$(( $(budget) - used ))
  for j in "${pending[@]}"; do
    [ $free -lt $MINJOB ] && break
    set -- $j
    c=$(( free < MAXJOB ? free : MAXJOB ))
    cpus=$(pick_cpus $c)
    CORES_OF[$1_$2]=$c
    echo "[$(date)] start RCTD $1 $2 with $c workers on CPUs $cpus (budget $(budget), in use $used)"
    mkdir -p "$(dir_of $1 $2)"
    echo $(( $(cat "$(dir_of $1 $2)/launches" 2>/dev/null || echo 0) + 1 )) > "$(dir_of $1 $2)/launches"
    ( taskset -c "$cpus" Rscript $A/scripts/02_run_rctd.R . $A $1 $2 $c > $A/logs/rctd_$1_$2.log 2>&1; rc=$?
      echo "[$(date)] RCTD $1 $2 exit=$rc"
      [ $rc -ne 0 ] && echo "exit $rc" > "$(dir_of $1 $2)/FAILED" ) &
    sleep 20   # let the job appear in the process table before the next check
    used=$((used + c)); free=$((free - c))
  done
  sleep 60
done
wait
echo "[$(date)] all RCTD jobs finished; failed: $(ls $A/rctd/*/FAILED 2>/dev/null | wc -l)"
taskset -c "$(pick_cpus 4)" Rscript $A/scripts/03_summarise_validation.R . $A > $A/logs/03_summarise_validation.log 2>&1; rc=$?
echo "[$(date)] all done exit=$rc"
