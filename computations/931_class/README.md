# 931 — Linear cosmology in CLASS

1. Get CLASS v3.4.4 (`git clone https://github.com/lesgourg/class_public`, commit 3ad9caf), copy it, then run `python E/patch_lvdm.py <copy>` and `make class` in the copy.
2. Stage A (ΛCDM validation): run the unmodified copy on `base_2018_plikHM_TTTEEE_lowl_lowE_lensing.ini` and compare with the theoretical Planck 2018 spectrum (PR3 files on the IRSA mirror, see `data/SOURCES.md`).
3. Stage B: `python E/e_931_runs.py <modified binary> <ini of stage A> <folder of the Planck files> <working folder>`.
4. Correct mapping (amendment 2): `python E/e_931_runs_amend2.py` (same arguments; `AM2_Y=1e-4,1e-5` for other values).
5. Check: `python V/v_931b.py`, then `python V/v_931c.py` (independent of CLASS).
