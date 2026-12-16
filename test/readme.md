## Notes
* Under Julia 1.10.1 it is possible that some unit tests for LLVM rounding, in particular constant inputs and compiled call site, may fail on some systems (due to constant folding and other compiler optimisations). It is advisable to run the tests on your system before use.
* We have provided the `wide` and `emul` rounding models, with `wide` suggested as the default - these should pass all unit tests.

## Assumptions
* If using `BigFloat` or `llvm`: The code will be run under multiprocessing, not with threads. (The rounding modes are safe at the per-process level.)
* If using `wide`, `llvm`, or `emul` rounding: Flush-to-zero is not switched on. (The code checks this at include-time. If desired, the check could be performed on Interval construction, but this would entail additional cost. For now, we leave it to the user not to change the setting, either deliberately or by activating a library that changes it.)

## Test Suite Note

During peer-review revisions for the accompanying paper, Claude Sonnet 5.5 (Anthropic) was used to help adapt unit tests and suggest additional edge-case tests for the interval arithmetic routines. All tests were reviewed and verified by the authors.
