Assumptions:
* If using BigFloat: The code will be run under multiprocessing, not with threads. (The rounding modes are safe at the per-process level.)
* If using fast/crude rounding: Flush-to-zero is not switched on. (The code checks this.)

