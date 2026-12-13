all:	test_interval_1_10_1_results.txt test_interval_1_13_4_results.txt

test_interval_1_10_1_results.txt:	test_interval.jl $(wildcard ../rigorous/*.jl)
	-julia +1.10.1 test_interval.jl > test_interval_1_10_1_results.txt 2>&1

test_interval_1_13_4_results.txt:	test_interval.jl $(wildcard ../rigorous/*.jl)
	-julia +1.13.4 test_interval.jl > test_interval_1_13_4_results.txt 2>&1

