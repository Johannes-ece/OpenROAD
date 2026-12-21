#!/bin/bash
# compare_tests.sh <module> <base_openroad> <new_openroad> <out_dir>
#
# Runs every Tcl integration test of src/<module>/test with both binaries,
# each in its own copy of the test tree, and compares the logs (without
# run-time and memory lines) and every result file the test writes.
# Exit status 1 if any test differs.
set -u
mod=$1; base=$2; new=$3; out=$4
root=$(git rev-parse --show-toplevel)
tests=$(sed -n '/or_integration_tests/,/^)/p' "$root/src/$mod/test/CMakeLists.txt" \
  | grep -E '^\s+[A-Za-z0-9_]+\s*$' | tr -d ' ')
rm -rf "$out" && mkdir -p "$out"
for v in base new; do
  mkdir -p "$out/$v"
  git -C "$root" archive HEAD "src/$mod" test | tar x -C "$out/$v"
done
filt() {
  grep -v -E 'elapsed time|cpu time|memory =|peak =|[Rr]untime|seconds|^OpenROAD |Features included|license|^This program|^Copyright|GNU' "$1"
}
same=0; diff_count=0
for t in $tests; do
  [ -f "$out/base/src/$mod/test/$t.tcl" ] || continue
  for v in base new; do
    bin=$base; [ "$v" = new ] && bin=$new
    (cd "$out/$v/src/$mod/test" && timeout 1800 "$bin" -exit -no_splash -threads 4 "$t.tcl" > "$t.log" 2>&1
     echo "exit $?" >> "$t.log")
  done
  d=0
  cmp -s <(filt "$out/base/src/$mod/test/$t.log") <(filt "$out/new/src/$mod/test/$t.log") || d=1
  for f in $(cd "$out/base/src/$mod/test" && ls results 2>/dev/null | grep -E "^$t[-_.]"); do
    cmp -s "$out/base/src/$mod/test/results/$f" "$out/new/src/$mod/test/results/$f" || d=1
  done
  if [ $d = 0 ]; then
    same=$((same + 1)); echo "SAME $mod/$t"
  else
    diff_count=$((diff_count + 1)); echo "DIFF $mod/$t"
    diff <(filt "$out/base/src/$mod/test/$t.log") <(filt "$out/new/src/$mod/test/$t.log") | head -20
  fi
done
echo "$mod: $same same, $diff_count different"
[ $diff_count = 0 ]
