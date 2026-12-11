#!/bin/sh
# usage: sh grid.sh M200 tag
M=$1; T=$2
for Mg in 1e10 5e10 1e11; do
  python3 -I s1129.py $M $Mg 0   30 20000 0.25 11 runs/${T}_Mg${Mg}_ctl.npz 1.0
  python3 -I s1129.py $M $Mg 0.1 30 20000 0.25 11 runs/${T}_Mg${Mg}_t0.1.npz 1.0
  python3 -I s1129.py $M $Mg 0.3 30 20000 0.25 11 runs/${T}_Mg${Mg}_t0.3.npz 1.0
done
