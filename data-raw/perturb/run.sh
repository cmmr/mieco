#!/bin/sh
# The whole perturbation survey (plans/perturbation.md):
#
#   sh data-raw/perturb/run.sh <dir>
#
# builds into <dir> (build.sh), runs every call there is into <dir>/out, and writes
# data-raw/perturb/survey.csv, moved.rds and the table of plans/perturbation.md. Needs
# tinytest, jsonlite and Matrix in R's libraries, python3, and MIECO_JOBS processes (4).
# To run some of it again, delete its files of <dir>/out: those that are there are kept.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
mkdir -p "$1/out"
dir=$(cd "$1" && pwd)
jobs=${MIECO_JOBS:-4}
cd "$root"
[ -f "$dir/lib/mieco/libs/mieco.so" ] || sh data-raw/perturb/build.sh "$dir"

# A line for each piece of work: its file, and the command. (The long ones first.)
stored () {   # <redraw> <family> [<k> <n>]
  echo "$1_$2_${3:-0} env MIECO_REDRAW=$1 Rscript data-raw/perturb/stored.r $dir $dir/out/$1_$2_${3:-0}.rds $2 ${3:-} ${4:-}"
}
{
  for redraw in 0 1; do
    for k in 1 2 3 4 5 6 7 8; do stored $redraw da_models $k 8; done
    for k in 1 2 3 4 5; do stored $redraw tables $k 5; done
    for f in tests/full/expected/native_*.rds; do
      f=$(basename "$f" .rds); f=${f#native_}
      case $f in da_models|tables|predict) ;; *) stored $redraw "$f" ;; esac
    done
  done
  for s in $(sed -n '/^STUDIES <- /,/^extremes <- /p' data-raw/perturb/studies.r | grep -oE '[a-z_0-9]+ += function' | sed 's/ .*//') \
           $(seq 7 30 | sed 's/^/random/'); do
    echo "study_$s Rscript data-raw/perturb/study.r $dir $dir/out/study_$s.rds $s"
  done
  echo "predict Rscript data-raw/perturb/predict.r $dir $dir/out/predict.rds"
  for k in 1 2; do echo "figures_$k Rscript data-raw/perturb/figures.r $dir $dir/out/figures_$k.rds $k 2"; done
} | while read -r name command; do [ -f "$dir/out/$name.rds" ] || echo "$command"; done > "$dir/work"
xargs -P "$jobs" -d '\n' -I{} sh -c '{} 2>&1 | tail -3' < "$dir/work" | tee "$dir/log"
Rscript data-raw/perturb/collect.r "$dir/out"
