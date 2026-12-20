# Rigorous computational framework

> Implements rigorous enclosures for computations involving intervals, rectangles, and balls of functions analytic on bidisc domains.

## Notes

In this library, **the following design choices were made in the interval arithmetic:**
* Only finite interval endpoints are allowed.
* Empty intervals are not allowed.
* All intervals must be proper and closed, i.e., mathematically [lo, hi] with lo<=hi.
* Intervals are immutable and the relevant constructors enforce the above.
* `==` stands for *same interval* so that `X==X` is true for all intervals.
* `<`, `<=` stand for definitely-less-than and definitely-less-than-or-equals for enclosed values.
* We never perform minima, maxima, hashing or sorting, on intervals, only on their relevant endpoints.

## Important components

Preliminary:
* `Preliminaries.jl` - various operators and functions that we will overload

Nonrigorous polynomials:
* `Poly2.jl` - polynomials in two variables with truncated operations
* `Poly2D.jl` - polynomials in two variables with truncated operations, expanded with respect to a bidisc

Generic methods for both nonrigorous and rigorous versions:
* `Russian.jl` - efficient polynomial and function ball exponentiation
* `Newton.jl` - Newton method

Interval arithmetic / minimal:
* `Interval.jl` - automatically loads the selected interval arithmetic model from those below
* `Interval_Float64_wide.jl` - using Float64 and prev/next float to widen intervals (default)

Interval arithmetic / optional:
* `Interval_Float64_emul.jl` - replaces rounding modes by using RoundingEmulator package
* `Interval_Float64_llvm.jl` - using Float64 with LLVM access to rounding modes (potentially unsafe)
* `Interval_BigFloat.jl` - for use with BigFloat and IEEE directed rounding modes
* `SetRoundingLLVM.jl` - helper for accessing LLVM rounding modes

Rectangles in the complex plane and coverings of circles, discs, bidiscs:
* `Rectangle.jl` - rectangle enclosure of complex number
* `Cover.jl` - rectangle coverings

Rigorous framework for functions analytic on bidiscs:
* `Domain2.jl` - bidisc domains in two complex variables
* `Trunc2.jl` - truncated power series with interval coefficients
* `StdBall2.jl` - standard balls of functions (analytic on the unit bidisc)
* `Ball2.jl` - non-standard balls of functions (analytic on general bidiscs)

## Code Review & Verification

During revisions for the accompanying paper, AI tools were used to critique the underlying interval arithmetic code and to
look for potential correctness issues in the structures built upon it. This contributed
to improved enclosures for integer powers and square roots, additional unit tests,
and measures intended to reduce the risk of compiler optimisations affecting directed
rounding in an alternative (optional) LLVM-based implementation. Any issues
were reviewed and verified by the authors, who take responsibility for the final code.
