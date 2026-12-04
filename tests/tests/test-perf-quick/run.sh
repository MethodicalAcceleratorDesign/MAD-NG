#!/bin/sh
# Quick benchmark of several MAD-NG versions on the same machine: bench.mad is run by each binary in
# its own scratch directory, the versions are interleaved, the best time of the rounds is kept.
# usage: ./run.sh [-n rounds] [-r nrep] [-o clic|lhc|fcc] mad-1.1.14 mad-1.2.0 ../../../src/mad
# -n rounds (default 1), -r calls of each command (default 1: first call only), -o one lattice only.
# Output: time of the first call of each command [s] per binary, ratio to the first binary, then
# (with -r) the steady state, then the results of the commands that differ between the binaries.
set -e
here=$(cd "$(dirname "$0")" && pwd) ; root=$here/../../..
rounds=1 ; nrep=1 ; only=
while getopts n:r:o: o ; do case $o in n) rounds=$OPTARG ;; r) nrep=$OPTARG ;; o) only=$OPTARG ;; *) exit 1 ;; esac ; done
shift $((OPTIND-1))
[ $# -ge 1 ] || { sed -n 2,7p "$0" ; exit 1 ; }
work=$(mktemp -d) ; trap 'rm -rf "$work"' EXIT
i=0
for b in "$@" ; do
  i=$((i+1)) ; mkdir "$work/$i"
  case $b in /*) ;; *) b=$PWD/$b ;; esac ; eval "bin$i=\$b"
  ln -s "$root"/examples/ex-lhc/lhcb1.seq "$root"/examples/ex-lhc/lhc_var0.mad \
        "$root"/examples/ex-clic-ffs-match/clic_bds_ffs.seq \
        "$root"/tests/tests/test-fccee-synrad/fccee_t.seq "$work/$i/"
done
nb=$i ; r=0
while [ $r -lt $rounds ] ; do
  r=$((r+1)) ; i=0
  while [ $i -lt $nb ] ; do
    i=$((i+1)) ; eval "b=\$bin$i"
    (
      cd "$work/$i"
      if ! NREP=$nrep ONLY=$only "$b" -q "$here/bench.mad" > raw 2>&1; then
        cat raw >&2
        exit 1
      fi
      awk -F'|' -v binary="$b" '
        /^MAD-NG/ { print $0, binary; header=1; next }
        /^total +[|]/ { print; total=1; next }
        $4 ~ /^[[:space:]]*FAILED:/ { failed=1 }
        NF == 4 && $2 ~ /^[[:space:]]*[0-9]+[.][0-9]+[[:space:]]*$/ { print; rows++ }
        END { if (!header || !rows || !total || failed) exit 1 }
      ' raw > "out.$r" || { echo "Incomplete benchmark output from $b" >&2; cat raw >&2; exit 1; }
    )
  done
done
awk -F'|' -v nb=$nb -v nrep=$nrep '
  FNR == 1 { split(FILENAME, p, "/") ; b = p[length(p)-1]+0 }
  /^MAD-NG/ { ver[b] = $0 ; next }
  { k = $1 ; if (!(k in idx)) { idx[k] = ++n ; key[n] = k }
    if (!((k,b) in t1) || $2+0 < t1[k,b]) t1[k,b] = $2+0
    if (!((k,b) in tn) || $3+0 < tn[k,b]) tn[k,b] = $3+0
    res[k,b] = $4 }
  function table (t, title,   i, b) {
    printf "\n%-22s", title ; for (b=1; b<=nb; b++) printf((b == 1 ? " %8s" : " %8s  ratio"), "[" b "]") ; printf "\n"
    for (i=1; i<=n; i++) { k = key[i] ; if (t == 2 && k ~ /^total/) continue
      printf "%-22s", k
      for (b=1; b<=nb; b++) { x = t == 1 ? t1[k,b] : tn[k,b] ; y = t == 1 ? t1[k,1] : tn[k,1]
        if (b == 1) printf(" %8.3f", x) ; else printf(" %8.3f %6.2f", x, (y > 0 ? x/y : 0)) }
      printf "\n" } }
  END {
    for (b=1; b<=nb; b++) printf "[%d] %s\n", b, ver[b]
    table(1, "first call [s]") ; if (nrep > 1) table(2, "steady state [s]")
    printf "\nresults that differ:\n"
    for (i=1; i<=n; i++) { k = key[i] ; d = 0
      for (b=2; b<=nb; b++) if (res[k,b] != res[k,1]) d = 1
      if (d) for (b=1; b<=nb; b++) printf "%-22s [%d]%s\n", k, b, res[k,b] }
  }' "$work"/*/out.*
