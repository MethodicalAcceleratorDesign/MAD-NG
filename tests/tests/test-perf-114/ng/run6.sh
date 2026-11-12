#!/bin/zsh
S=$1; O=/Users/ldeniau/Projects/madng/examples/mad-macos-1.1.14; H=/Users/ldeniau/Projects/madng/src/mad
cd $S/t114/tw; : > $S/t114/r6.txt
for r in 1 2 3 4 5; do
  echo "LOAD round $r $(uptime | sed 's/.*load averages: //')" >> $S/t114/r6.txt
  for c in "lhc twiss 0" "lcc twiss 0" "lcc twiss 1" "ttbar twiss 0" "ttbar twiss 1" "lhc track 0" "ttbar track 1"; do set -- ${=c}
    for b in "v114_m4 $O 4 old" "chroma_m2 $H 2 new"; do set -- ${=c} ${=b}
      out=$(cd $7 && AMP=1e-6 RBARC=1 NS=1 L=$1 T=$2 RF=$3 M=$6 $5 -q b10.mad 2>&1 | tail -1); echo "$1_$2_RF$3 $4 $out" >> $S/t114/r6.txt
    done
  done
done
echo "LOAD end $(uptime | sed 's/.*load averages: //')" >> $S/t114/r6.txt
