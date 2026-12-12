all:	test_interval_1_10_1.out test_interval_1_13_4.out

test_interval_1_10_1.out:	test_interval.jl $(wildcard ../rigorous/*.jl)
	-julia +1.10.1 test_interval.jl > test_interval_1_10_1.out 2>&1

test_interval_1_13_4.out:	test_interval.jl $(wildcard ../rigorous/*.jl)
	-julia +1.13.4 test_interval.jl > test_interval_1_13_4.out 2>&1

