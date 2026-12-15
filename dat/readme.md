# Existence C-Type

## Data files from successful runs

This directory contains data files generated during successful runs of the proof with truncation degree `const N=24` for the polynomial part of the space.

Setting the flag `const use_precomputed = true` in an appropriate notebook will load these files from the `dat/` folder rather than repeating the calculations.

Data files are provided for 3 different interval arithmetic versions: `wide`, `emul`, and `llvm`. The following table summarises:

| Notebook | Julia Version | Interval Arithmetic |
| --- | --- | --- |
| ctype_proof_n24_wide.ipynb | 1.13.4 | wide |
| ctype_proof_n24_emul.ipynb | 1.13.4 | emul |
| ctype_proof_n24_llvm.ipynb | 1.10.1 | llvm |

