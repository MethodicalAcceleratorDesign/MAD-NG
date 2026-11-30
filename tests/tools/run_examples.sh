#!/bin/zsh
# usage: run_examples.sh [--longtests] <scratch-dir> [npar] [list]
# Copy examples (tracked and untracked inputs) and tests/share to scratch, then run
# examples/*/ex-*.mad or the dir/file names from list. Regular cases have a 30 min
# limit. ex-lhc-f2002 checks its first steps unless --longtests is given.
longtests=0
if [[ "$1" == --longtests ]]; then longtests=1; shift; fi
D=${1:?scratch dir}; D=${D:A}; P=${2:-3}; L=$3; R=${0:A:h:h:h}
if [[ -n "$L" ]]; then L=${L:A}; fi
long_case=ex-lhc-f2002/ex-lhc-f2002.mad
mkdir -p "$D" && rsync -a "$R/examples/" "$D/examples/" && rsync -a "$R/tests/share/" "$D/tests/share/" || exit 1
[[ -e "$D/src" ]] || ln -s "$R/src" "$D/src" || exit 1
cd "$D/examples" || exit 1
{ if [[ -n "$L" ]]; then cat "$L"; else for f in */ex-*.mad; do print -r -- "$f"; done; fi } |
xargs -P "$P" -I{} zsh -c '
  [[ -n "$1" ]] || exit 0
  d=${1:h}; b=${1:t}
  cd "$2/examples/$d" || exit 1
  limit=1800
  args=("$b")
  if [[ "${d:t}/$b" == "$3" ]]; then
    if [[ "$4" == 1 ]]; then limit=0
    else args+=(--check-first-steps)
    fi
  fi
  t0=$(perl -MTime::HiRes=time -e "print time")
  GNUTERM=dumb perl -e "alarm shift @ARGV; exec @ARGV" "$limit" "$2/src/mad" "${args[@]}" > "${b:r}.runlog" 2>&1
  s=$?
  t1=$(perl -MTime::HiRes=time -e "print time")
  printf "%3d %7.1f %s\n" "$s" "$((t1-t0))" "$1"
' _ {} "$D" "$long_case" "$longtests"
