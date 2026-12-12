## Notes
* Under Julia 1.10.1 the unit tests for LLVM rounding, in particular constant folding and compiler site, may fail on some systems. For this reason, we have provided the `wide` and `emul` rounding models instead, with `wide` suggested as the default.

## Assumptions
* If using BigFloat: The code will be run under multiprocessing, not with threads. (The rounding modes are safe at the per-process level.)
* If using fast/crude rounding: Flush-to-zero is not switched on. (The code checks this.)

