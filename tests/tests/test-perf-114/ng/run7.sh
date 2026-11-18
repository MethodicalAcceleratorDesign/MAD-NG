#!/bin/zsh
# interleaved timing: 1.1.14 (m4), base 1eace281 (m2), 1.2 HEAD (m2), standalone binaries, 5 rounds
S=$1; P=$S/perf; R=$P/r7.txt; O=/Users/ldeniau/Projects/madng/examples/mad-macos-1.1.14
cd $P; : > $R
for r in 1 2 3 4 5; do
  echo "LOAD round $r $(uptime | sed 's/.*load averages: //')" >> $R
  for c in "lhc twiss 0 b10" "lcc twiss 0 b10" "lcc twiss 1 b10" "ttbar twiss 0 b10" "ttbar twiss 1 b10" "lhc track 0 b10" "ttbar track 1 b10" "lhc knob 0 b20" "lhc nf 0 b20"; do
    for b in "v114 $O 4 old" "base $S/relb/src/mad 2 old" "v12 $S/rel12/src/mad 2 new"; do set -- ${=c} ${=b}
      out=$(AMP=1e-6 RBARC=1 NS=1 L=$1 T=$2 RF=$3 M=$7 VER=$8 $6 -q $4.mad 2>&1 | tail -1); echo "$1_$2_RF$3 $5 $out" >> $R
    done
  done
done
echo "LOAD end $(uptime | sed 's/.*load averages: //')" >> $R
