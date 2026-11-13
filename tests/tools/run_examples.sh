#!/bin/zsh
# usage: run_examples.sh <scratch-dir> [npar] [list]
# copy examples (tracked and untracked inputs) and tests/share into <scratch-dir>, link src,
# run every examples/*/ex-*.mad (or the dir/file names of list) there, 30 min limit each,
# print "status time dir/file" (examples must not run inside examples/: outputs are tracked)
D=${1:?scratch dir}; P=${2:-3}; L=$3; R=${0:A:h:h:h}
mkdir -p $D && rsync -a $R/examples/ $D/examples/ && rsync -a $R/tests/share/ $D/tests/share/
[ -e $D/src ] || ln -s $R/src $D/src
cd $D/examples
{ if [ -n "$L" ]; then cat $L; else for f in */ex-*.mad; do print -r -- "$f"; done; fi } |
xargs -P $P -I{} zsh -c 'd=${1:h}; b=${1:t}; cd '"$D"'/examples/$d; t0=$(perl -MTime::HiRes=time -e "print time"); GNUTERM=dumb perl -e "alarm 1800; exec @ARGV" '"$D"'/src/mad $b > ${b:r}.runlog 2>&1; s=$?; t1=$(perl -MTime::HiRes=time -e "print time"); printf "%3d %7.1f %s\n" $s $((t1-t0)) $1' _ {}
