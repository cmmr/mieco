#!/bin/bash
export MIECO_SAME_BITS=1
# usage: MIECO_SCRATCH=<a directory of your own> rt.sh <repo dir> <lib dir> [tier|none]  -- install (from a copy, so no objects land in the tree) and run tests; prints a summary only
set -u; repo=$(cd "$1" && pwd); lib=$2; tier=${3:-build}; sp=${MIECO_SCRATCH:?name a scratch directory of your own in it}
log=$(mktemp -p $sp rt.XXXX.log); bd=$sp/build-$(basename "$lib")
mkdir -p "$lib" "$bd"
rsync -a --delete --exclude .git --exclude .claude --exclude '*.o' --exclude '*.so' "$repo/" "$bd/"
# R's Makevars track no headers: when one changed, every object is stale.
hs=$(cat "$bd"/src/*.h "$bd"/src/core/*.h 2>/dev/null | md5sum | cut -d' ' -f1)
[ "$(cat "$bd/.hstamp" 2>/dev/null)" = "$hs" ] || { find "$bd/src" -name '*.o' -delete; rm -f "$bd"/src/*.so; echo "$hs" > "$bd/.hstamp"; }
( cd "$bd" && MAKEFLAGS=-j4 R CMD INSTALL --library="$lib" . ) >"$log" 2>&1 || { echo "INSTALL FAILED ($log)"; grep -nE 'error|Error' "$log" | head -20; exit 1; }
grep -E 'warning:' "$log" | sort -u | head -10
[ "$tier" = none ] && { echo "installed  log $log"; exit 0; }
( cd "$bd/tests" && MIECO_TESTS=$tier R_LIBS="$lib:/root/rlib" Rscript tinytest.r ) >>"$log" 2>&1; rc=$?
tr '\r' '\n' <"$log" | grep -E '^All ok|^Showing|FAILED|^----- |^Error|tests? .*fails' | sort -u | head -40
echo "exit $rc  log $log"; exit $rc
