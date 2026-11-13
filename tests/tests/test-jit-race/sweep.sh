#!/bin/zsh
# usage: sweep.sh <binary> <tag> <observer|none> dirs...
S=/private/tmp/claude-504/-Users-ldeniau-Projects-madng-src/b95fad34-baef-4e03-99d2-22813a21c371/scratchpad
B=$1 ; G=$2 ; W=$3 ; shift 3
cd $S/t114/tw/new
for d in "$@"; do
  mkdir -p $S/$d/$G ; cp -p $B $S/$d/$G/mad
  M=$S/$d/$G/mad
  if [[ $W == none ]]; then
    o=$( { L=lhc T=track M=2 AMP=1e-6 RF=0 /usr/bin/time -l $M b10.mad; } 2>&1 )
  else
    o=$( { L=lhc T=track M=2 AMP=1e-6 RF=0 F=b10.mad /usr/bin/time -l $M $W; } 2>&1 )
  fi
  t=$(echo $o | awk '/instructions retired/{printf "%.3f", $1/1e9}')
  r=$(echo $o | grep '^lhc' | awk '{print $5}')
  echo "== $d $G instr=$t $r"
  [[ $W != none ]] && echo $o | grep -E '^(ALL|TOP|MX|ABORT)'
done
