# Existence C-Type

## Data files from successful runs

This directory contains data files generated (via Serialization) during successful runs of the proof with truncation degree `const N::Int64 = 24` for the polynomial part of the space.

Setting the flag `const use_precomputed = true` in an appropriate notebook will load these files from the `dat/` folder rather than repeating the calculations.

Data files are provided for 3 different interval arithmetic versions: `wide`, `emul`, and `llvm`. The following table summarises:

| Run | Notebook | Julia Version | Interval Arithmetic |
| --- | --- | --- | --- |
| 1 | ctype_proof_n24_wide.ipynb | 1.13.4 | wide (widening using prev/next float) |
| 2 | ctype_proof_n24_emul.ipynb | 1.13.4 | emul (using RoundingEmulator) |
| 3 | ctype_proof_n24_llvm.ipynb | 1.10.1 | llvm (accessing hardware rounding with LLVM) |

In terms of inputs, the notebooks differ only in the selection of the appropriate rounding mode near the top of the notebook (and hence in the resulting outputs); the commands are the same in each.

We note that the results from run 3 are identical to those from run 2 (and that the intervals produced in run 1 are supersets of those in runs 2, 3).

Note: data files serialized in one version of Julia must typically be deserialized in the same version of Julia.
