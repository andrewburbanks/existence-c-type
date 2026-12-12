Assumptions:
* The code will be run under multiprocessing, not with threads. This comment affects the BigFloat implementation: the rounding modes are safe at the per-process level.
* Flush-to-zero is not switched on.
