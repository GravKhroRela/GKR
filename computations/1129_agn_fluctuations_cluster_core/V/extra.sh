#!/bin/sh
if [ "$1" = A ]; then
python3 -I s1129.py 1e15 1e11 0.1 30 20000 0.125 11 runs/X_M15_Mg1e11_t0.1_dt0.125.npz 1.0
python3 -I s1129.py 1e15 1e11 0.001 30 20000 0.25 11 runs/X_M15_Mg1e11_imp.npz 1.0
else
python3 -I s1129.py 1e15 1e11 0   30 20000 0.25 12 runs/X_M15_Mg1e11_s12_ctl.npz 1.0
python3 -I s1129.py 1e15 1e11 0.1 30 20000 0.25 12 runs/X_M15_Mg1e11_s12_t0.1.npz 1.0
python3 -I s1129.py 1e15 3e11 0   30 20000 0.25 11 runs/X_M15_Mg3e11_ctl.npz 1.0
python3 -I s1129.py 1e15 3e11 0.1 30 20000 0.25 11 runs/X_M15_Mg3e11_t0.1.npz 1.0
python3 -I s1129.py 1e15 1e12 0   30 20000 0.25 11 runs/X_M15_Mg1e12_ctl.npz 1.0
python3 -I s1129.py 1e15 1e12 0.1 30 20000 0.25 11 runs/X_M15_Mg1e12_t0.1.npz 1.0
fi
