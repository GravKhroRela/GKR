# GKR — computation codes for the paper “Relativistic khronodynamic gravitation”

This repository contains the scripts behind the computed results of the paper (status **C** and **Ca**), the protocols written before each computation, and copies of the public data that were used.

Author of the theory: D. Korenblum.

## Layout

| Folder | Content |
|---|---|
| `computations/NNN_name/` | One working folder per study, numbered as in the research log. It holds the protocol (`PROTOCOL_NNN.md` or `protocol_NNN.md`), the main computation `E/` and the independent check `V/` (a second code written without reading the first), together with the reference outputs (`*.txt`, `*.json`, `*.out`). |
| `data/` | Copies of public data, with their sources (see `data/SOURCES.md`). |
| `CORRESPONDENCE.md` | Table linking each computed result of the paper to the script that produces it, with its verification status. |

The statuses used in the paper are:
- **C**: computed, then recomputed independently by a second code;
- **Ca**: computed once.

## Environment

Python ≥ 3.10 with `numpy` and `scipy` (`matplotlib` for a few figures). No other package is required.

```bash
pip install -r requirements.txt
```

## Running

All paths are relative to the **repository root**, so every script is run from the root:

```bash
python computations/879_sparc_baryonic_halo/e_879.py
```

The script `run.py` runs a script from the root and puts its folder on the search path; some scripts read neighbouring files:

```bash
python run.py computations/879_sparc_baryonic_halo/e_879b.py
```

The reference outputs obtained in the original computations are kept next to the scripts. Some scripts reuse code from an earlier folder (`exec(open('computations/…').read())`); that folder is included.

## Known limitations

- The scripts of the studies before log entry 787 were not kept; the corresponding results are flagged in `CORRESPONDENCE.md` and will be recomputed.
- Several computations of entries 897 to 920 were done in an interactive environment whose code was not archived; they are flagged in the same way.
- The scripts reflect the state of the computation at the time it was done. Comments, docstrings and printed text are in English; some internal variable and function names keep their original French form.

## License

The code and documentation are released under the MIT license (file `LICENSE`). The files in `data/` are copies of third-party publications and remain subject to the terms of their sources: cite the original papers (`data/SOURCES.md`).

## Citation

See `CITATION.cff`.
