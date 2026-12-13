## Notes
* Under Julia 1.10.1 it is possible that some unit tests for LLVM rounding, in particular constant inputs and compiled call site, may fail on some systems (due to constant folding and other compiler optimisations). It is advisable to run the tests on your system before use.
* We have provided the `wide` and `emul` rounding models, with `wide` suggested as the default - these should pass all unit tests.

## Assumptions
* If using `BigFloat`: The code will be run under multiprocessing, not with threads. (The rounding modes are safe at the per-process level.)
* If using `wide` rounding: Flush-to-zero is not switched on. (The code checks this.)

