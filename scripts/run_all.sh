```bash
#!/usr/bin/env bash
# run_all.sh
# Runs the whole simulation benchmark: simulation -> DE methods -> metrics and figures.
#
# Usage:
#   bash scripts/run_all.sh            # continue: simulate only if needed, run unfinished DE jobs
#   bash scripts/run_all.sh --resim    # simulate again, keep finished DE runs
#   bash scripts/run_all.sh --fresh    # delete simulated data and results, start over
#
# Use --fresh after changing simulation settings.
# Run inside screen so it survives disconnecting.

set -euo pipefail                                    # stop on errors

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # folder this script lives in
cd "$script_dir/.."                                  # move to project root
[ -f scripts/settings.R ] || { echo "Cannot find scripts/settings.R"; exit 1; }  # sanity check

sim_dir="dataset/sim"                                # simulated data folder
res_dir="results/sim"                                # results folder

mode="continue"                                      # default: continue where we left off
case "${1:-}" in
  "")       ;;                                       # no option: continue
  --resim)  mode="resim" ;;                          # redo simulation only
  --fresh)  mode="fresh" ;;                          # wipe everything and start over
  *)        echo "Unknown option: $1 (use --resim or --fresh)"; exit 1 ;;  # bad option
esac

if [ "$mode" = "fresh" ]; then                       # fresh mode asks first
  read -r -p "Delete $sim_dir/sim_*.rds and everything in $res_dir? [y/N] " ans  # confirm
  [ "$ans" = "y" ] || { echo "Cancelled."; exit 0; }  # only continue on y
  rm -f "$sim_dir"/sim_*.rds "$sim_dir"/index.csv    # delete simulated files
  rm -rf "$res_dir"                                  # delete all results
fi

mkdir -p "$res_dir/logs"                             # make log folder
log="$res_dir/logs/run_$(date +%Y%m%d_%H%M%S).log"   # timestamped log file
exec > >(tee -a "$log") 2>&1                         # send output to screen and log

stamp() { date "+%Y-%m-%d %H:%M:%S"; }               # current time
step() {                                             # run one named step with timing
  local name="$1"; shift                             # step name, rest is the command
  echo ""
  echo "[$(stamp)] START  $name"                      # start message
  local t0=$SECONDS                                  # start timer
  "$@"                                               # run the command
  local dt=$((SECONDS - t0))                         # elapsed time
  printf "[%s] DONE   %s (%dh %02dm %02ds)\n" "$(stamp)" "$name" $((dt/3600)) $((dt%3600/60)) $((dt%60))  # done message
}

echo "[$(stamp)] Pipeline started (mode: $mode)"     # startup message
echo "Log file: $log"
total0=$SECONDS                                      # overall timer

# 1. Simulation
if [ "$mode" = "continue" ] && [ -f "$sim_dir/index.csv" ]; then  # already simulated?
  echo "[$(stamp)] SKIP simulation ($sim_dir/index.csv exists; use --resim to redo it)"  # skip
else
  step "1/3 simulation" Rscript scripts/simulation.R  # run simulation
fi

# 2. DE methods (skips finished jobs)
if [ -f "$res_dir/runs/errors.log" ]; then           # old errors log exists
  mv "$res_dir/runs/errors.log" "$res_dir/runs/errors_previous.log"  # archive it
fi
step "2/3 DE methods" Rscript scripts/driver.R    # run DE driver

if [ -s "$res_dir/runs/errors.log" ]; then           # any failures?
  echo "WARNING: some DE jobs failed, see $res_dir/runs/errors.log"  # warn
  echo "Fix the cause and rerun; only missing jobs will run."  # resume tip
fi

# 3. Metrics and figures
step "3/3 metrics and figures" Rscript scripts/figures.R  # metrics + figures

dt=$((SECONDS - total0))                             # total elapsed
echo ""
printf "[%s] ALL DONE in %dh %02dm\n" "$(stamp)" $((dt/3600)) $((dt%3600/60))  # final time
echo "Results: $res_dir   Figures: $res_dir/figures   Log: $log"  
```