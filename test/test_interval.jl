# Unit tests for the Interval implementations:
#   IW (wide)     : nextfloat/prevfloat widening     (Interval_Float64_wide.jl)
#   IE (emul)     : RoundingEmulator replacing LLVM  (Interval_Float64_emul.jl)
#   IL (llvm)     : LLVM directed rounding           (Interval_Float64_llvm.jl)
#   IB (BigFloat) : BigFloat directed rounding       (Interval_BigFloat.jl)
#
# Note:
#   Assumes that rigorous framework files are in ../rigorous/ folder.
#
# Run with (examples under linux with stdout/stderr redirection):
#   julia +1.10.1 test_interval.jl > test_interval_1_10_1_results.txt 2>&1
#   julia +1.13.4 test_interval.jl > test_interval_1_13_4_results.txt 2>&1
#
# Layout (M indicates an input module)
#   * generic_tests(M; argerr)   API-level tests every correct implementation should pass
#                                (enclosure against exact Rational{BigInt}, validation,
#                                algebraic laws, ...). Run on every version.
#   * wide_tests(M)         specific to prevfloat/nextfloat widening.
#   * emul_tests(M)              specific to directed rounding: results must be the TIGHTEST
#                                Float64 enclosure (exact when representable).
#   * llvm_tests(M)              specific to directed rounding: results must be the TIGHTEST
#                                Float64 enclosure (exact when representable).
#   * bigfloat_tests(M)          specific to BigFloat: tightness and behaviour across precisions.
#   * differential_tests(W, E|L)   compares widefloat and emul/LLVM versions on identical random inputs.
#   * differential_bigfloat_tests(W, E|L, B)
#                                checks  B (256-bit) inside E|L inside W, and that E|L equals B
#                                rounded outward to Float64 for single-rounding operations.

if Base.Rounding.get_zero_subnormals()
    error("get_zero_subnormals() == true; assumed to be false for tests!")
end

using Test
using Random

@show VERSION Base.JLOptions().opt_level Base.JLOptions().check_bounds Base.JLOptions().can_inline Base.JLOptions().code_coverage

# ---------------------------------------------------------------------------------------
# Loading the implementations
# ---------------------------------------------------------------------------------------
module IW
    const RR = Float64
    include(joinpath(@__DIR__, "../rigorous/Preliminaries.jl"))
    include(joinpath(@__DIR__, "../rigorous/Interval_Float64_wide.jl"))
end

@eval module IE
    const RR = Float64
    include(joinpath(@__DIR__, "../rigorous/Preliminaries.jl"))
    include(joinpath(@__DIR__, "../rigorous/Interval_Float64_emul.jl"))
end

if VERSION <= v"1.10.1" && get(ENV, "SKIP_LLVM", "") != "1"
@eval module IL
    const RR = Float64
    include(joinpath(@__DIR__, "../rigorous/Preliminaries.jl"))
    include(joinpath(@__DIR__, "../rigorous/Interval_Float64_llvm.jl"))
end
else
    @info "LLVM version not loaded (Julia > 1.10.1 or SKIP_LLVM=1)"
end

module IB
    const RR = BigFloat
    include(joinpath(@__DIR__, "../rigorous/Preliminaries.jl"))
    include(joinpath(@__DIR__, "../rigorous/Interval_BigFloat.jl"))
    
    # ---- TEST-ONLY conveniences, so the shared suite can use Float64 literals -------------
    # (the BigFloat Interval only accepts BigFloat/Int arguments; Float64 -> BigFloat is exact
    # whenever the working precision is >= 53 bits)
    Interval(lo::Float64, hi::Float64) = Interval(RR(lo), RR(hi))
    Interval(lo::Float64, hi::Int)     = Interval(RR(lo), hibound(hi))
    Interval(lo::Int, hi::Float64)     = Interval(lobound(lo), RR(hi))
    Interval(a::Float64)               = Interval(RR(a), RR(a))
    (+)(x::Interval, a::Float64) = x + Interval(a)
    (+)(a::Float64, x::Interval) = Interval(a) + x
    (-)(x::Interval, a::Float64) = x - Interval(a)
    (-)(a::Float64, x::Interval) = Interval(a) - x
    (*)(x::Interval, a::Float64) = x * Interval(a)
    (*)(a::Float64, x::Interval) = Interval(a) * x
    (/)(x::Interval, a::Float64) = x / Interval(a)
    (/)(a::Float64, x::Interval) = Interval(a) / x
    (<)(x::Interval, a::Float64) = x < RR(a)
    (<)(a::Float64, x::Interval) = RR(a) < x
    (>)(x::Interval, a::Float64) = x > RR(a)
    (>)(a::Float64, x::Interval) = RR(a) > x
    balanced(x::Float64) = balanced(Interval(x))
    # this version has no sqr / russian_sqr; x^2 is a single correctly rounded power
    sqr(x::Interval) = x^2
end

# ---------------------------------------------------------------------------------------
# Exact-reference helpers
# ---------------------------------------------------------------------------------------
R(x) = Rational{BigInt}(x)

# Is the exact rational z inside the interval r?
encl(r, z) = R(r.lo) <= z <= R(r.hi)

mods = isdefined(@__MODULE__, :IL) ? (IW, IE, IL, IB) : (IW, IE, IB)
for M in mods
    @eval M tenth_times(x) = x * (Interval(1) / Interval(10))
end

# ---------------------------------------------------------------------------------------
# Care with constant arithmetic and LLVM
# ---------------------------------------------------------------------------------------

# In our earlier LLVM rounding model, the compiler evaluates constant arithmetic in
# advance using round-to-nearest. As a result, when inside a function,
# Interval(1)/Interval(10) returns [0.1, 0.1], and x * (Interval(1)/Interval(10)) misses
# the desired x/10 sometimes. Interval(0.1) + Interval(0.2) and sqrt(Interval(2.0)) also
# end up zero-width. This happens despite certain unit tests passing, do to the context.
# Below we provide a test that makes this situation fail loudly.
#
# We have implemented a fix by providing Interval_Float64_Emulated.jl which makes use of
# the EmulatedRounding.jl package provided by the Julia IntervalArithmetic team. This
# emulates directed rounding by providing rounded versions of the standard operations.
# So we rewrote a copy of the LLVM code using add_down, add_up, etc.
# The following are used later to check for constant-folding.

for M in mods
    @eval M begin
        cf_add()  = Interval(2^53) + Interval(1)
        cf_sub()  = Interval(2^53) - Interval(-1)
        cf_mul()  = Interval(2^27 + 1) * Interval(2^27 + 1)
        cf_div()  = Interval(1) / Interval(10)
        cf_rec()  = iRec(Interval(10))
        cf_sqr()  = sqr(Interval(2^27 + 1))
        cf_pow()  = Interval(3)^40
        cf_npow() = Interval(10)^-1
        cf_vpow() = (p = -1; Interval(10)^p)
        cf_sqrt() = sqrt(Interval(2))
        cf_mix(x) = x * (Interval(1) / Interval(10))
    end
end


# ---------------------------------------------------------------------------------------
# Tests that must hold for any implementation with this API
# ---------------------------------------------------------------------------------------
function generic_tests(M::Module; argerr = ErrorException, lowprec = f -> f(),
                       ntrials::Int = 500, seed::Int = 20261210)
    Interval    = M.Interval
    sqr         = M.sqr
    hull        = M.hull
    nonnegative = M.nonnegative
    balanced    = M.balanced
    absr        = M.absr
    iRec        = M.iRec

    rng = MersenneTwister(seed)

    # ---- random generators ------------------------------------------------------------
    rand_float() = (rand(rng, Bool) ? 1.0 : -1.0) * (0.5 + rand(rng)) * 2.0^rand(rng, -10:10)

    function rand_interval()            # any sign pattern, sometimes degenerate or narrow
        a = rand_float(); b = rand_float()
        r = rand(rng)
        if r < 0.1
            b = a
        elseif r < 0.3
            b = a + (rand(rng) - 0.5) * abs(a) * 1e-9
        end
        lo, hi = minmax(a, b)
        Interval(lo, hi)
    end

    function rand_pos_interval()        # strictly positive
        a = abs(rand_float()); b = abs(rand_float())
        rand(rng) < 0.1 && (b = a)
        Interval(minmax(a, b)...)
    end

    rand_nonzero_interval() = (x = rand_pos_interval(); rand(rng, Bool) ? x : -x)

    function rand_point(x)              # a Float64 inside x (endpoints included)
        r = rand(rng)
        r < 0.1 && return x.lo
        r < 0.2 && return x.hi
        clamp(x.lo + rand(rng) * (x.hi - x.lo), x.lo, x.hi)
    end

    # a superset of x (outward perturbation of the endpoints)
    grow(x) = Interval(x.lo - rand(rng) * abs(x.lo), x.hi + rand(rng) * abs(x.hi))

    # check op(x,y) encloses exact(s,t) for sampled points s in x, t in y
    function enclosure_binary(label, op, exact, genx, geny)
        for _ in 1:ntrials
            x = genx(); y = geny()
            z = op(x, y)
            for _ in 1:4
                s = rand_point(x); t = rand_point(y)
                ok = encl(z, exact(R(s), R(t)))
                ok || @info "enclosure failure" label x y s t z
                @test ok
            end
        end
    end


    # ======================================================================================
    @testset "construction and validation" begin
        x = Interval(1.0, 2.0)
        @test x.lo == 1.0 && x.hi == 2.0

        p = Interval(3.5)
        @test p.lo == 3.5 && p.hi == 3.5

        @test Interval(x) === x
        @test Interval(3) == Interval(3.0)

        m = Interval(1, 2.5)
        @test m.lo == 1.0 && m.hi == 2.5

        @test Interval(-0.0, 0.0) == Interval(0.0)

        @test_throws ErrorException Interval(2.0, 1.0)
        @test_throws ErrorException Interval(1, 0)
        @test_throws ErrorException Interval(NaN, 1.0)
        @test_throws ErrorException Interval(1.0, NaN)
        @test_throws ErrorException Interval(NaN)
        @test_throws ErrorException Interval(-Inf, 1.0)
        @test_throws ErrorException Interval(1.0, Inf)
        @test_throws ErrorException Interval(Inf)
        @test_throws ErrorException Interval(-Inf)
    end

    @testset "construction from large Ints is outward rounded" begin
      # lowprec: for BigFloat these run at precision 53 so that 2^53+1 is not representable
      lowprec() do
        i = 2^53 + 1                       # not representable as Float64
        b = Interval(i)
        @test b.lo < b.hi
        @test b.lo == 2.0^53 && b.hi == 2.0^53 + 2
        @test i in b
        @test (-i) in Interval(-i)

        b = Interval(typemax(Int))
        @test b.lo < b.hi
        @test typemax(Int) in b

        b = Interval(typemin(Int))         # -2^63 is exactly representable
        @test b.lo == b.hi == -2.0^63
        @test typemin(Int) in b

        # Int endpoints: lower endpoint rounds down, upper endpoint rounds up
        b = Interval(2^53 + 1, 2^53 + 1)
        @test b.lo == 2.0^53 && b.hi == 2.0^53 + 2
      end
    end

    # ======================================================================================
    @testset "membership, subset, equality" begin
        x = Interval(1.0, 3.0)
        @test 1.0 in x && 2.0 in x && 3.0 in x          # closed interval
        @test !(0.999999 in x) && !(3.000001 in x)
        @test 2 in x && !(4 in x) && !(0 in x)           # Int membership
        @test 0.0 in Interval(-0.0)

        @test Interval(1.0, 2.0) in x                    # subset
        @test x in x
        @test !(Interval(0.5, 2.0) in x)
        @test !(Interval(2.0, 4.0) in x)
        @test !(x in Interval(1.5, 2.0))

        @test Interval(1.0, 2.0) == Interval(1.0, 2.0)
        @test Interval(1.0, 2.0) != Interval(1.0, 2.5)
        @test Interval(1.0, 2.0) != Interval(0.5, 2.0)
        @test Interval(0.0) == Interval(-0.0)
    end

    @testset "ordering comparisons" begin
        a = Interval(1.0, 2.0); b = Interval(3.0, 4.0); c = Interval(2.0, 3.0)
        @test a < b
        @test !(b < a)
        @test !(a < c)                  # touching at 2.0 is not strictly less
        @test !(a < a)
        @test b > a
        @test !(a > b)

        @test a < 3.0 && a < 3
        @test !(a < 2.0)
        @test 0.5 < a && 0 < a
        @test !(1.0 < a)
        @test 3 > a && 3.0 > a
        @test a > 0.5 && a > 0
        @test !(a > 1.0)

        @test M.comparable(a, b)
        @test M.comparable(b, a)
        @test M.comparable(a, c)        # touching counts as comparable
        @test !M.comparable(Interval(1.0, 3.0), Interval(2.0, 4.0))
        @test !M.comparable(Interval(1.0, 4.0), Interval(2.0, 3.0))
    end

    # ======================================================================================
    @testset "unary operations" begin
        @testset "negation" begin
            @test -Interval(1.0, 2.0) == Interval(-2.0, -1.0)
            @test -Interval(-3.0, 5.0) == Interval(-5.0, 3.0)
            @test -Interval(0.0) == Interval(0.0)
            for _ in 1:ntrials
                x = rand_interval()
                @test -(-x) == x
                @test (-x).lo == -x.hi && (-x).hi == -x.lo
            end
        end

        @testset "abs and absr" begin
            @test abs(Interval(-3.0, 2.0)) == Interval(0.0, 3.0)
            @test abs(Interval(-5.0, -2.0)) == Interval(2.0, 5.0)
            @test abs(Interval(2.0, 5.0)) == Interval(2.0, 5.0)
            @test abs(Interval(0.0, 5.0)) == Interval(0.0, 5.0)
            @test abs(Interval(-5.0, 0.0)) == Interval(0.0, 5.0)
            @test absr(Interval(2.0, 5.0)) == Interval(0.0, 5.0)
            @test absr(Interval(-7.0, 2.0)) == Interval(0.0, 7.0)
            for _ in 1:ntrials
                x = rand_interval(); t = rand_point(x)
                @test encl(abs(x), abs(R(t)))
                @test encl(absr(x), abs(R(t)))
                @test abs(x).lo >= 0
            end
        end

        @testset "balanced" begin
            @test balanced(Interval(-3.0, 2.0)) == Interval(-3.0, 3.0)
            @test balanced(Interval(1.0, 2.0)) == Interval(-2.0, 2.0)
            @test balanced(Interval(-2.0, -1.0)) == Interval(-2.0, 2.0)
            @test balanced(-2.5) == Interval(-2.5, 2.5)
            @test balanced(Interval(0.0)) == Interval(0.0)
            for _ in 1:ntrials
                x = rand_interval()
                b = balanced(x)
                @test b.lo == -b.hi
                @test x in b
            end
        end

        @testset "nonnegative" begin
            @test nonnegative(Interval(-1.0, 2.0)) == Interval(0.0, 2.0)
            @test nonnegative(Interval(1.0, 2.0)) == Interval(1.0, 2.0)
            @test nonnegative(Interval(-1.0, 0.0)) == Interval(0.0, 0.0)
            @test_throws argerr nonnegative(Interval(-3.0, -1.0))
        end

        @testset "ceil" begin
            @test ceil(Interval(1.2, 3.4)) == Interval(2.0, 4.0)
            @test ceil(Interval(2.0, 3.0)) == Interval(2.0, 3.0)
            @test ceil(Interval(-1.5, -0.5)) == Interval(-1.0, 0.0)
            @test ceil(Interval(0.1)) == Interval(1.0)
            for _ in 1:ntrials
                x = rand_interval(); t = rand_point(x)
                @test ceil(t) in ceil(x)
            end
        end

        @testset "zero and one" begin
            @test zero(Interval) == Interval(0.0)
            @test one(Interval) == Interval(1.0)
            x = Interval(2.0, 3.0)
            @test zero(x) == Interval(0.0)
            @test one(x) == Interval(1.0)
        end
    end

    # ======================================================================================
    @testset "binary arithmetic: enclosure of exact results (random)" begin
        enclosure_binary("+", +, +, rand_interval, rand_interval)
        enclosure_binary("-", -, -, rand_interval, rand_interval)
        enclosure_binary("*", *, *, rand_interval, rand_interval)
        enclosure_binary("/", /, //, rand_interval, rand_nonzero_interval)
    end

    @testset "reciprocal" begin
        for _ in 1:ntrials
            y = rand_nonzero_interval(); t = rand_point(y)
            @test encl(iRec(y), 1 // R(t))
        end
        @test_throws ErrorException iRec(Interval(-1.0, 1.0))
        @test_throws ErrorException iRec(Interval(0.0))
        @test_throws ErrorException iRec(Interval(0.0, 1.0))
        @test_throws ErrorException iRec(Interval(-1.0, 0.0))
    end

    @testset "division by intervals containing zero is an error" begin
        @test_throws ErrorException Interval(1.0) / Interval(-1.0, 1.0)
        @test_throws ErrorException Interval(1.0) / Interval(0.0, 1.0)     # zero at endpoint
        @test_throws ErrorException Interval(1.0) / Interval(-1.0, 0.0)
        @test_throws ErrorException Interval(1.0) / Interval(0.0)
        @test_throws ErrorException Interval(1.0, 2.0) / 0
        @test_throws ErrorException Interval(1.0, 2.0) / 0.0
        @test_throws ErrorException 1 / Interval(-2.0, 2.0)
        @test_throws ErrorException 1.0 / Interval(-2.0, 2.0)
        # tiny but non-zero denominators are fine
        z = Interval(1.0) / Interval(1e-300, 1.0)
        @test encl(z, 1 // R(1e-300))
    end

    @testset "mixed Interval/scalar operations (Int and Float64)" begin
        for _ in 1:ntrials
            x = rand_interval(); t = rand_point(x)
            xn = rand_nonzero_interval(); tn = rand_point(xn)
            for a in (rand(rng, -20:20), rand_float())
                @test encl(x + a, R(t) + R(a))
                @test encl(a + x, R(a) + R(t))
                @test encl(x - a, R(t) - R(a))
                @test encl(a - x, R(a) - R(t))
                @test encl(x * a, R(t) * R(a))
                @test encl(a * x, R(a) * R(t))
                a != 0 && @test encl(x / a, R(t) / R(a))
                @test encl(a / xn, R(a) / R(tn))
            end
        end
    end

    @testset "sign-case combinations (hand-picked classes)" begin
        classes = (Interval(2.0, 3.0),     # strictly positive
                   Interval(-3.0, -2.0),   # strictly negative
                   Interval(-2.0, 3.0),    # straddles zero
                   Interval(0.0, 2.0),     # zero as lower endpoint
                   Interval(-2.0, 0.0),    # zero as upper endpoint
                   Interval(0.0))          # the point zero
        pts(x) = unique(filter(t -> t in x, [x.lo, x.hi, x.lo / 2 + x.hi / 2, 0.0, 1.0, -1.0]))
        for x in classes, y in classes
            for (label, op, ex) in (("+", +, +), ("-", -, -), ("*", *, *))
                z = op(x, y)
                for s in pts(x), t in pts(y)
                    ok = encl(z, ex(R(s), R(t)))
                    ok || @info "failure" label x y s t z
                    @test ok
                end
            end
            if 0 in y
                @test_throws ErrorException x / y
            else
                z = x / y
                for s in pts(x), t in pts(y)
                    @test encl(z, R(s) / R(t))
                end
            end
        end
        # a few exact-value spot checks (loose: only the widening may differ)
        z = Interval(2.0, 3.0) * Interval(-5.0, -4.0)        # exact [-15, -8]
        @test z.lo <= -15.0 && z.hi >= -8.0
        @test z.lo > -15.0 - 1e-13 && z.hi < -8.0 + 1e-13
        z = Interval(-2.0, 3.0) * Interval(-5.0, 4.0)        # exact [-15, 12]
        @test z.lo <= -15.0 && z.hi >= 12.0
        @test z.lo > -15.0 - 1e-13 && z.hi < 12.0 + 1e-13
    end

    @testset "documented use: enclosing 1/10 by Interval(1)/Interval(10)" begin
        # Care; this can still fail in LLVM if inside a function with constant arithmetic
	# A further test has been added to reveal this.
        z = Interval(1) / Interval(10)
        @test encl(z, 1 // 10)
        s = Interval(1) / Interval(10) + Interval(2) / Interval(10)
        @test encl(s, 3 // 10)
    end

    @testset "algebraic properties" begin
        for _ in 1:ntrials
            x = rand_interval(); y = rand_interval()
            @test x + y == y + x                       # commutativity is exact
            @test x * y == y * x
            @test x - y == x + (-y)
            @test 0 in x - x                           # dependency problem, but still encloses 0
            @test x in x + Interval(0.0)               # identities enclose (may widen)
            @test x in x * Interval(1.0)
            @test x in x / Interval(1.0)
            @test x in x - Interval(0.0)
        end
    end

    @testset "inclusion isotonicity" begin
        for _ in 1:ntrials
            x = rand_interval(); y = rand_interval()
            xp = grow(x); yp = grow(y)
            @test x + y in xp + yp
            @test x - y in xp - yp
            @test x * y in xp * yp
            @test sqr(x) in sqr(xp)
            @test abs(x) in abs(xp)
            yn = rand_nonzero_interval(); ynp = grow(yn)
            if !(0 in ynp)
                @test x / yn in xp / ynp
            end
            p = abs(x); pp = abs(xp)              # non-negative, and p is inside pp
            @test sqrt(p) in sqrt(pp)
        end
    end

    # ======================================================================================
    @testset "squaring" begin
        for _ in 1:ntrials
            x = rand_interval()
            z = sqr(x)
            @test z.lo >= 0
            for _ in 1:4
                t = rand_point(x)
                @test encl(z, R(t)^2)
            end
            @test sqr(x) in x * x                      # sqr is never looser than x*x
            @test x^2 == sqr(x)
        end
        z = sqr(Interval(-2.0, 3.0))
        @test z.lo == 0.0 && z.hi >= 9.0
        @test (Interval(-2.0, 3.0) * Interval(-2.0, 3.0)).lo < 0.0   # dependency problem for x*x
        @test 0.0 in sqr(Interval(0.0))
        @test sqr(Interval(0.0)).lo == 0.0
    end

    @testset "integer powers" begin
        for _ in 1:ntrials
            x = rand_interval()
            for p in 0:9
                z = x^p
                for _ in 1:2
                    t = rand_point(x)
                    ok = encl(z, R(t)^p)
                    ok || @info "power failure" x p t z
                    @test ok
                end
                if p > 0 && iseven(p)
                    @test z.lo >= 0
                end
            end
        end

        @testset "special exponents" begin
            x = Interval(-2.0, 3.0)
            @test x^0 == Interval(1.0)
            @test x^1 == x
            @test x^UInt(3) == x^3
            @test x^UInt(4) == x^4
            @test Interval(-2.0, 3.0)^2 == sqr(Interval(-2.0, 3.0))
        end

        @testset "one-signed intervals agree with repeated multiplication" begin
            for _ in 1:ntrials
                xp = rand_pos_interval()
                xn = -rand_pos_interval()
                if isdefined(M, :russian_sqr)             # computed by repeated squaring
                    @test xp^3 == nonnegative(xp * sqr(xp))
                    @test xn^3 == xn * sqr(xn)
                else                                      # single correctly-rounded pow: tighter
                    @test xp^3 in nonnegative(xp * sqr(xp))
                    @test xn^3 in xn * sqr(xn)
                end
                @test xn^2 == sqr(xn)
            end
        end

        @testset "even/odd powers of straddling intervals" begin
            x = Interval(-2.0, 3.0)
            @test (x^2).lo == 0.0 && (x^2).hi >= 9.0
            @test (x^3).lo <= -8.0 && (x^3).hi >= 27.0
            @test (x^4).lo == 0.0 && (x^4).hi >= 81.0
            @test (x^5).lo <= -32.0 && (x^5).hi >= 243.0
            y = Interval(-3.0, 2.0)
            @test (y^4).hi >= 81.0 && (y^3).lo <= -27.0
        end

        isdefined(M, :russian_sqr) && @testset "russian_sqr agrees with x^p away from zero" begin
            x = Interval(1.1, 1.3)
            @test M.russian_sqr(x, 0) == one(x)
            @test M.russian_sqr(x, 1) == x
            for p in 2:12
                @test M.russian_sqr(x, p) == x^p
                @test encl(M.russian_sqr(x, p), R(1.2)^p)
            end
        end

        @testset "negative exponents" begin
            for _ in 1:ntrials
                x = rand_nonzero_interval()
                for p in -1:-1:-6
                    t = rand_point(x)
                    z = x^p
                    ok = encl(z, R(t)^p)
                    ok || @info "negative power failure" x p t z
                    @test ok
                end
		# Note: the following is an implementation-consistency check
		# not a mathematical requirement. We could check enclosure
		# (looser) instead.
                @test x^-1 == 1 / x
            end
            z = Interval(2.0, 4.0)^-2
            @test encl(z, 1 // 16) && encl(z, 1 // 4) && encl(z, 1 // 9)
            @test_throws ErrorException Interval(-1.0, 2.0)^-1
            @test_throws ErrorException Interval(-1.0, 2.0)^-2
            @test_throws ErrorException Interval(0.0, 2.0)^-3
        end

        @testset "literal and runtime exponents agree (literal_pow override)" begin
            x = Interval(2.0, 4.0); y = Interval(-3.0, 5.0)
            @test x^3  == x^Ref(3)[]
            @test x^-2 == x^Ref(-2)[]

            # Literal powers go through the Base.literal_pow override.  Use wrapper functions:
            # @inferred(x^3) would call ^ directly and never reach literal_pow.
            # (needs `::Int` on the exponent in the override to infer)
            cube(z) = z^3
            recip2(z) = z^-2

	    for p in -6:9
                xx = p < 0 ? x : y
                @test Base.literal_pow(^, xx, Val(p)) == xx^p # literal route == runtime route
            end
        end

    end

    @testset "sqrt" begin
        for _ in 1:ntrials
            x = rand_interval()
            a, b = minmax(abs(x.lo), abs(x.hi))
            p = Interval(a, b)                                       # non-negative interval
            z = sqrt(p)
            @test z.lo >= 0
            for _ in 1:3
                t = rand_point(p)
                # sqrt(t) in [lo,hi]  <=>  lo^2 <= t <= hi^2  (all non-negative)
                ok = R(z.lo)^2 <= R(t) <= R(z.hi)^2
                ok || @info "sqrt failure" p t z
                @test ok
            end
        end
        @test 2.0 in sqrt(Interval(4.0))
        @test 3 in sqrt(Interval(9.0, 9.0))
        z = sqrt(Interval(0.0, 4.0))
        @test z.lo == 0.0 && z.hi >= 2.0
        @test sqrt(Interval(0.0)).lo == 0.0
        @test_throws argerr sqrt(Interval(-1.0, 4.0))
        @test_throws argerr sqrt(Interval(-2.0, -1.0))
        @test sqrt(Interval(-0.0, 1.0)).lo == 0.0
    end

    # ======================================================================================
    @testset "hull" begin
        @test hull(Interval(1.0, 2.0), Interval(5.0, 6.0)) == Interval(1.0, 6.0)
        @test hull(Interval(1.0, 4.0), Interval(2.0, 3.0)) == Interval(1.0, 4.0)
        @test hull(Interval(1.0, 2.0), Interval(1.0, 2.0)) == Interval(1.0, 2.0)
        @test hull([Interval(3.0, 4.0), Interval(-1.0, 0.0), Interval(1.0, 2.0)]) == Interval(-1.0, 4.0)
        @test hull([Interval(7.0)]) == Interval(7.0)
        for _ in 1:ntrials
            x = rand_interval(); y = rand_interval(); z = rand_interval()
            h = hull(x, y)
            @test x in h && y in h
            @test hull(x, y) == hull(y, x)
            @test hull(x, x) == x
            @test hull([x, y, z]) == hull(hull(x, y), z)
            @test hull([x, y, z]) == hull([z, x, y])
        end
    end

    @testset "matrix * interval" begin
        A = [Interval(1.0) Interval(-2.0); Interval(3.0) Interval(0.5, 1.0)]
        c = Interval(2.0, 3.0)
        B = A * c
        @test size(B) == size(A)
        for i in 1:2, j in 1:2
            for s in (A[i, j].lo, A[i, j].hi), t in (c.lo, c.hi)
                @test encl(B[i, j], R(s) * R(t))
            end
        end
        @test c * A == A * c
    end

    @testset "bound_quasi_power_2" begin
        # c = d = 1/2, M = 3: candidates are d^3 = 1/8, 2*c*d^2 = 1/4, 3*c^2*d = 3/8, 4*c^3 = 1/2
        b = M.bound_quasi_power_2(Interval(0.5), Interval(0.5), 3)
        @test R(b.lo) <= 1 // 8
        @test R(b.hi) >= 1 // 2
        @test b.lo > 0.125 - 1e-12 && b.hi < 0.5 + 1e-12          # and it is reasonably tight

        # Encloses every candidate term for assorted parameters
        for (cv, dv, e) in ((0.3, 0.2, 2), (0.9, 0.1, 5), (0.5, 0.99, 0), (0.0, 0.5, 4), (0.7, 0.7, 6))
            b = M.bound_quasi_power_2(Interval(cv), Interval(dv), e)
            @test encl(b, R(dv)^e)
            for j in 2:(e + 1)
                k = max(0, e + 1 - j)
                @test encl(b, j * R(cv)^(j - 1) * R(dv)^k)
            end
        end

        # argument validation
        @test_throws argerr M.bound_quasi_power_2(Interval(1.5), Interval(0.5), 2)   # c >= 1
        @test_throws argerr M.bound_quasi_power_2(Interval(0.5), Interval(1.5), 2)   # d >= 1
        @test_throws argerr M.bound_quasi_power_2(Interval(0.5), Interval(0.5), -1)  # M < 0
    end

    @testset "type stability" begin
        x = Interval(1.0, 2.0); y = Interval(3.0, 4.0)
        @test @inferred(x + y) isa Interval
        @test @inferred(x - y) isa Interval
        @test @inferred(x * y) isa Interval
        @test @inferred(x / y) isa Interval
        @test @inferred(sqr(x)) isa Interval
        @test @inferred(sqrt(x)) isa Interval
        @test @inferred(x + 1) isa Interval
        @test @inferred(2.0 * x) isa Interval
	cube(x) = x^3;  recip2(x) = x^-2
        @test @inferred(cube(x)) isa Interval
        @test @inferred(recip2(x)) isa Interval
    end
    
    @testset verbose=true "compiled call site: $M" begin
        @test encl(M.tenth_times(M.Interval(1)), 1 // 10)
    end

@testset verbose=true "constant inputs" begin
        n53 = R(2)^53 + 1
        sq  = (R(2)^27 + 1)^2
        @test encl(M.cf_add(), n53)
        @test encl(M.cf_sub(), n53)
        @test encl(M.cf_mul(), sq)
        @test encl(M.cf_div(), 1 // 10)
        @test encl(M.cf_rec(), 1 // 10)
        @test encl(M.cf_sqr(), sq)
        @test encl(M.cf_pow(), R(3)^40)
        @test encl(M.cf_npow(), 1 // 10)
        @test encl(M.cf_vpow(), 1 // 10)
        z = M.cf_sqrt()
        @test R(z.lo)^2 <= 2 <= R(z.hi)^2
        @test encl(M.cf_mix(M.Interval(1)), 1 // 10)
end

end

# ---------------------------------------------------------------------------------------
# Tests specific to Float64 with prevfloat/nextfloat widening
# ---------------------------------------------------------------------------------------
function wide_tests(M::Module; ntrials::Int = 500, seed::Int = 7)
    Interval = M.Interval
    sqr = M.sqr
    rng = MersenneTwister(seed)

    rand_float() = (rand(rng, Bool) ? 1.0 : -1.0) * (0.5 + rand(rng)) * 2.0^rand(rng, -10:10)
    function rand_interval()
        a = rand_float(); b = rand_float()
        rand(rng) < 0.1 && (b = a)
        Interval(minmax(a, b)...)
    end
    function rand_nonzero_interval()
        a = abs(rand_float()); b = abs(rand_float())
        x = Interval(minmax(a, b)...)
        rand(rng, Bool) ? x : -x
    end

    exact_range(op, x, y) = begin
        vals = [op(R(a), R(b)) for a in (x.lo, x.hi) for b in (y.lo, y.hi)]
        minimum(vals), maximum(vals)
    end

    # z must enclose [elo, ehi] and exceed it by at most k * eps(max |endpoint|) per side
    function check_tight(z, elo, ehi, k)
        slack = k * R(eps(max(abs(z.lo), abs(z.hi))))
        @test R(z.lo) <= elo
        @test R(z.hi) >= ehi
        @test elo - R(z.lo) <= slack
        @test R(z.hi) - ehi <= slack
    end

	# the following test could be added
	# but it would require checking get_zero_subnormals() in the constructor
	# this would be very time-consuming.
	# instead, we check at include-time and assume that the user will not deliberately change it
	# or activate libraries that change it
	#@testset "flush-to-zero is rejected" begin
    #    set_zero_subnormals(true)
    #    try
    #        @test_throws ErrorException Interval(1.0)
    #    finally
    #        set_zero_subnormals(false)
    #    end
    #end
	
    @testset "widening characterisation (documents current behaviour)" begin
        z = Interval(1.0, 2.0) + Interval(3.0, 4.0)
        @test z.lo == prevfloat(4.0) && z.hi == nextfloat(6.0)

        # even exactly-representable results are widened by one ulp each side
        w = Interval(1.0) + Interval(1.0)
        @test w.lo == prevfloat(2.0) && w.hi == nextfloat(2.0)
        @test w.lo < 2.0 < w.hi

        w = Interval(2.0) * Interval(3.0)
        @test w.lo == prevfloat(6.0) && w.hi == nextfloat(6.0)

        # division widens twice (once in iRec, once in the product)
        w = Interval(1.0) / Interval(4.0)
        @test w.lo == prevfloat(0.25, 2) && w.hi == nextfloat(0.25, 2)

        @test M.wide_interval(1.0, 2.0) == Interval(prevfloat(1.0), nextfloat(2.0))

        # operations that must NOT widen (exact)
        x = Interval(-3.0, 2.0)
        @test (-x) == Interval(-2.0, 3.0)
        @test abs(x) == Interval(0.0, 3.0)
        @test x^1 == x
        @test x^0 == Interval(1.0)
        @test M.hull(x, Interval(5.0)) == Interval(-3.0, 5.0)
        @test M.balanced(x) == Interval(-3.0, 3.0)
    end

    @testset "0.1 + 0.2 and point-interval pitfalls" begin
        z = Interval(0.1) + Interval(0.2)
        @test 0.1 + 0.2 in z               # the floating-point answer 0.30000000000000004
        @test 0.3 in z                     # and the literal 0.3
        @test z.lo < z.hi

        # The documented pitfall: the double nearest 0.1 does NOT enclose the real number 1/10
        @test !encl(Interval(0.1), 1 // 10)
        @test encl(Interval(1) / Interval(10), 1 // 10)
    end

    @testset "tightness: at most a few ulps wider than the exact range" begin
        for _ in 1:ntrials
            x = rand_interval(); y = rand_interval(); yn = rand_nonzero_interval()

            elo, ehi = exact_range(+, x, y);  check_tight(x + y, elo, ehi, 4)
            elo, ehi = exact_range(-, x, y);  check_tight(x - y, elo, ehi, 4)
            elo, ehi = exact_range(*, x, y);  check_tight(x * y, elo, ehi, 4)
            elo, ehi = exact_range(//, x, yn); check_tight(x / yn, elo, ehi, 16)

            # sqr: exact range of t^2 over x
            z = sqr(x)
            ehi = max(R(x.lo)^2, R(x.hi)^2)
            elo = (x.lo <= 0 <= x.hi) ? zero(ehi) : min(R(x.lo)^2, R(x.hi)^2)
            check_tight(z, elo, ehi, 4)
        end
    end

    @testset "overflow is detected" begin
        big = Interval(floatmax())
        @test_throws ErrorException big + big
        @test_throws ErrorException (-big) - big
        @test_throws ErrorException big * big
        @test_throws ErrorException big * (-big)
        @test_throws ErrorException sqr(Interval(1e200))
        @test_throws ErrorException Interval(1.0) / Interval(5e-324)          # 1/5e-324 overflows
        @test_throws ErrorException Interval(1.0) / Interval(5e-324, 1.0)
        # floatmax itself is fine to hold
        @test Interval(-floatmax(), floatmax()).hi == floatmax()
        # results that stay finite are not rejected
        @test Interval(1e300) + Interval(1e300) isa Interval
	@test_throws ErrorException Interval(1e110)^3
        @test_throws ErrorException Interval(-1e110)^3
        @test_throws ErrorException Interval(1e-200)^-3    # errors whether it overflows or underflows to a zero-containing interval
    end

    @testset "underflow and subnormals are enclosed" begin
        tiny = 5e-324                                       # smallest positive subnormal
        z = Interval(tiny) * Interval(0.5)                  # exact 2.5e-324 rounds to 0
        @test encl(z, R(tiny) * R(0.5))
        z = Interval(1e-200) * Interval(1e-200)
        @test encl(z, R(1e-200)^2)
        @test z.lo <= 0 <= z.hi
        z = Interval(tiny) + Interval(tiny)
        @test encl(z, 2 * R(tiny))
        z = Interval(1e-200, 2e-200)^3
        @test encl(z, R(1.5e-200)^3)
        z = sqrt(Interval(tiny))
        @test R(z.lo)^2 <= R(tiny) <= R(z.hi)^2
    end

    @testset "zero handling" begin
        z = Interval(0.0) * Interval(5.0, 6.0)
        @test z.lo <= 0 <= z.hi
        @test z.lo == prevfloat(0.0) && z.hi == nextfloat(0.0)
        z = Interval(0.0) + Interval(0.0)
        @test z.lo == prevfloat(0.0) && z.hi == nextfloat(0.0)
        # sqr of zero is clamped to be non-negative
        z = sqr(Interval(0.0))
        @test z.lo == 0.0 && z.hi == nextfloat(0.0)
        @test sqrt(Interval(0.0)).lo == 0.0
        # signed zeros
        @test Interval(-0.0) == Interval(0.0)
        @test 0.0 in Interval(-0.0) && -0.0 in Interval(0.0)
        @test_throws ErrorException Interval(1.0) / Interval(-0.0)
    end
end


# ---------------------------------------------------------------------------------------
# Shared random generators for the version-specific / differential tests
# ---------------------------------------------------------------------------------------
function make_gens(Interval, rng)
    rand_float() = (rand(rng, Bool) ? 1.0 : -1.0) * (0.5 + rand(rng)) * 2.0^rand(rng, -10:10)
    function rand_interval()
        a = rand_float(); b = rand_float()
        r = rand(rng)
        if r < 0.1
            b = a
        elseif r < 0.3
            b = a + (rand(rng) - 0.5) * abs(a) * 1e-9
        end
        Interval(minmax(a, b)...)
    end
    function rand_nonzero_interval()
        a = abs(rand_float()); b = abs(rand_float())
        x = Interval(minmax(a, b)...)
        rand(rng, Bool) ? x : -x
    end
    function rand_nonneg_interval()
        a = abs(rand_float()); b = abs(rand_float())
        rand(rng) < 0.15 && (a = 0.0)
        Interval(minmax(a, b)...)
    end
    (; rand_float, rand_interval, rand_nonzero_interval, rand_nonneg_interval)
end

exact_range(op, x, y) = begin
    vals = [op(R(a), R(b)) for a in (x.lo, x.hi) for b in (y.lo, y.hi)]
    minimum(vals), maximum(vals)
end

# z.lo is the largest representable number <= elo, and z.hi the smallest >= ehi
function check_exact_tight(z, elo, ehi)
    @test R(z.lo) <= elo
    if z.lo == 0
        @test elo == 0            # R(z.lo) <= elo already gives elo >= 0
    else
        @test elo < R(nextfloat(z.lo))
    end

    @test ehi <= R(z.hi)
    if z.hi == 0
        @test ehi == 0
    else
        @test R(prevfloat(z.hi)) < ehi
    end
end
#function check_exact_tight(z, elo, ehi)
#    @test R(z.lo) <= elo < R(nextfloat(z.lo))
#    @test R(prevfloat(z.hi)) < ehi <= R(z.hi)
#end

# ---------------------------------------------------------------------------------------
# LLVM directed-rounding specific tests: results must be the TIGHTEST Float64 enclosure
# Also used to test Emulated Rounding replacing LLVM by passing correct module
# ---------------------------------------------------------------------------------------
function llvm_tests(M::Module; ntrials::Int = 500, seed::Int = 11)
    Interval = M.Interval
    sqr = M.sqr
    iRec = M.iRec
    rng = MersenneTwister(seed)
    g = make_gens(Interval, rng)

    # z.lo is the largest double <= elo, and z.hi the smallest double >= ehi
    function check_exact_tight(z, elo, ehi)
        @test R(z.lo) <= elo < R(nextfloat(z.lo))
        @test R(prevfloat(z.hi)) < ehi <= R(z.hi)
    end

	# the following test could be added
	# but it would require checking get_zero_subnormals() in the constructor
	# this would be very time-consuming.
	# instead, we check at include-time and assume that the user will not deliberately change it
	# or activate libraries that change it
	#@testset "flush-to-zero is rejected" begin
    #    set_zero_subnormals(true)
    #    try
    #        @test_throws ErrorException Interval(1.0)
    #    finally
    #        set_zero_subnormals(false)
    #    end
    #end

    @testset "exactly representable results are not widened" begin
        @test Interval(1.0) + Interval(1.0) == Interval(2.0)
        @test Interval(1.0, 2.0) + Interval(3.0, 4.0) == Interval(4.0, 6.0)
        @test Interval(1.0, 2.0) - Interval(0.5, 3.0) == Interval(-2.0, 1.5)
        @test Interval(2.0) * Interval(3.0) == Interval(6.0)
        @test Interval(-2.0, 3.0) * Interval(-5.0, 4.0) == Interval(-15.0, 12.0)
        @test Interval(1.0) / Interval(4.0) == Interval(0.25)
        @test sqr(Interval(3.0)) == Interval(9.0)
        @test sqr(Interval(-2.0, 3.0)) == Interval(0.0, 9.0)
        @test sqrt(Interval(4.0)) == Interval(2.0)
        @test Interval(2.0)^3 == Interval(8.0)
        @test Interval(1.5)^2 == Interval(2.25)
        @test Interval(0.0) * Interval(5.0, 6.0) == Interval(0.0)
        @test sqr(Interval(0.0)) == Interval(0.0)
        @test sqrt(Interval(0.0)) == Interval(0.0)
        for _ in 1:ntrials                       # small integers: everything is exact
            a = rand(rng, -1000:1000); b = rand(rng, -1000:1000)
            @test Interval(a) + Interval(b) == Interval(Float64(a + b))
            @test Interval(a) - Interval(b) == Interval(Float64(a - b))
            @test Interval(a) * Interval(b) == Interval(Float64(a * b))
        end
    end

    @testset "inexact results are exactly one ulp wide" begin
        z = Interval(1.0) / Interval(3.0)
        @test z.hi == nextfloat(z.lo)
        @test encl(z, 1 // 3)

        z = Interval(1) / Interval(10)
        @test z.hi == nextfloat(z.lo)
        @test encl(z, 1 // 10)

        z = Interval(0.1) + Interval(0.2)
        @test z.lo == 0.3 && z.hi == 0.1 + 0.2     # 0.3 and 0.30000000000000004
        @test z.hi == nextfloat(z.lo)

        z = sqrt(Interval(2.0))
        @test z.hi == nextfloat(z.lo)
    end

    @testset "tightness: result is the tightest enclosure (random)" begin
        for _ in 1:ntrials
            x = g.rand_interval(); y = g.rand_interval(); yn = g.rand_nonzero_interval()
            elo, ehi = exact_range(+, x, y);  check_exact_tight(x + y, elo, ehi)
            elo, ehi = exact_range(-, x, y);  check_exact_tight(x - y, elo, ehi)
            elo, ehi = exact_range(*, x, y);  check_exact_tight(x * y, elo, ehi)

            # reciprocal: lo = rd(1/hi), hi = ru(1/lo)
            z = iRec(yn)
            check_exact_tight(z, 1 // R(yn.hi), 1 // R(yn.lo))

            # sqr
            z = sqr(x)
            ehi = max(R(x.lo)^2, R(x.hi)^2)
            elo = (x.lo <= 0 <= x.hi) ? zero(ehi) : min(R(x.lo)^2, R(x.hi)^2)
            check_exact_tight(z, elo, ehi)

            # sqrt of a non-negative interval: z.lo^2 <= p.lo < nextfloat(z.lo)^2 etc.
            p = g.rand_nonneg_interval()
            z = sqrt(p)
            @test R(z.lo)^2 <= R(p.lo) < R(nextfloat(z.lo))^2
            if p.hi > 0
                @test R(prevfloat(z.hi))^2 < R(p.hi) <= R(z.hi)^2
            else
                @test z.hi == 0.0
            end
        end
    end

    @testset "overflow is detected" begin
        big = Interval(floatmax())
        @test_throws ErrorException big + big
        @test_throws ErrorException (-big) - big
        @test_throws ErrorException big * big
        @test_throws ErrorException big * (-big)
        @test_throws ErrorException sqr(Interval(1e200))
        @test_throws ErrorException Interval(1.0) / Interval(5e-324)
        @test_throws ErrorException Interval(1.0) / Interval(5e-324, 1.0)
        @test Interval(1e300) + Interval(1e300) isa Interval
        @test_throws ErrorException Interval(1e110)^3
        @test_throws ErrorException Interval(-1e110)^3
        @test_throws ErrorException Interval(1e-200)^-3    # errors whether it overflows or underflows to a zero-containing interval
    end

    @testset "underflow and subnormals are enclosed tightly" begin
        tiny = 5e-324
        z = Interval(tiny) * Interval(0.5)                  # exact 2.5e-324
        @test z.lo == 0.0 && z.hi == tiny
        z = Interval(1e-200) * Interval(1e-200)             # exact 1e-400
        @test z.lo == 0.0 && z.hi == tiny
        z = Interval(-1e-200) * Interval(1e-200)
        @test z.lo == -tiny && z.hi == 0.0
        z = Interval(tiny) + Interval(tiny)
        @test z == Interval(2 * tiny)
        z = sqrt(Interval(tiny))
        @test R(z.lo)^2 <= R(tiny) <= R(z.hi)^2
    end

    @testset "rounding mode does not leak out of Interval operations" begin
        x = Interval(0.1, 0.7); y = Interval(1.3, 2.9)
        for _ in 1:10
            x + y; x - y; x * y; x / y; sqr(x); sqrt(x); x^5; x^-3
        end
        a = Ref(0.1); b = Ref(0.2); one_ = Ref(1.0); three = Ref(3.0)
        @test a[] + b[] == 0.30000000000000004     # would be 0.3 if stuck at RoundDown
        @test one_[] / three[] == 0.3333333333333333   # would differ if stuck at RoundUp
    end

    fp_mode_ok() = (a = Ref(0.1); b = Ref(0.2); o = Ref(1.0); t = Ref(3.0);
                a[] + b[] == 0.30000000000000004 && o[] / t[] == 0.3333333333333333)

    @testset "Float64 rounding mode restored after errors" begin
        @test_throws ErrorException Interval(1.0) / Interval(-1.0, 1.0);        @test fp_mode_ok()
        @test_throws ErrorException sqrt(Interval(-1.0, 4.0));                  @test fp_mode_ok()
        @test_throws ErrorException Interval(-1.0, 1.0)^-1;                     @test fp_mode_ok()
        @test_throws ErrorException Interval(floatmax()) * Interval(floatmax()); @test fp_mode_ok()
    end
end


# ---------------------------------------------------------------------------------------
# Differential tests: prevfloat/nextfloat (P) versus LLVM directed rounding (L)
# or EmulatedRounding (E) by passing-in the correct module
# ---------------------------------------------------------------------------------------
function differential_tests(P::Module, L::Module; ntrials::Int = 500, seed::Int = 5)
    rng = MersenneTwister(seed)
    g = make_gens(P.Interval, rng)
    toL(x) = L.Interval(x.lo, x.hi)
    toP(x) = P.Interval(x.lo, x.hi)
    same(zp, zl) = zp.lo == zl.lo && zp.hi == zl.hi

    # P is L widened by at most one float step per endpoint (for ops with one rounding)
    lo_step(zp, zl; nonneg = false) =
        zp.lo == zl.lo || zp.lo == (nonneg ? max(prevfloat(zl.lo), 0.0) : prevfloat(zl.lo))
    hi_step(zp, zl) = zp.hi == zl.hi || zp.hi == nextfloat(zl.hi)

    @testset "single-rounding operations: $L is inside $P, at most 1 float step apart" begin
        for _ in 1:ntrials
            x = g.rand_interval(); y = g.rand_interval(); yn = g.rand_nonzero_interval()
            for (label, op) in (("+", +), ("-", -), ("*", *))
                zp = op(x, y); zl = op(toL(x), toL(y))
                @test toP(zl) in zp
                ok = lo_step(zp, zl) && hi_step(zp, zl)
                ok || @info "step failure" label x y zp zl
                @test ok
            end
            zp = P.iRec(yn); zl = L.iRec(toL(yn))
            @test toP(zl) in zp
            @test lo_step(zp, zl) && hi_step(zp, zl)

            zp = P.sqr(x); zl = L.sqr(toL(x))
            @test toP(zl) in zp
            @test hi_step(zp, zl)
            @test lo_step(zp, zl; nonneg = true)

            p = g.rand_nonneg_interval()
            zp = sqrt(p); zl = sqrt(toL(p))
            @test toP(zl) in zp
            @test hi_step(zp, zl)
            @test lo_step(zp, zl; nonneg = true)
        end
    end

    @testset "compound operations: $L is inside $P" begin
        for _ in 1:ntrials
            x = g.rand_interval(); y = g.rand_nonzero_interval()
            @test toP(toL(x) / toL(y)) in x / y
            for p in -4:7
                (p < 0 && 0 in x) && continue
                xx = p < 0 ? y : x
                zp = xx^p; zl = toL(xx)^p
                ok = toP(zl) in zp
                ok || @info "power failure" xx p zp zl
                @test ok
            end
            a = rand(rng, -9:9); af = g.rand_float()
            @test toP(toL(x) + a) in x + a
            @test toP(a * toL(x)) in a * x
            @test toP(af - toL(x)) in af - x
            a != 0 && @test toP(toL(x) / a) in x / a
            @test toP(a / toL(y)) in a / y
        end
    end

    @testset "rounding-free operations agree exactly" begin
        for _ in 1:ntrials
            x = g.rand_interval(); y = g.rand_interval()
            xl = toL(x); yl = toL(y)
            @test same(-x, -xl)
            @test same(abs(x), abs(xl))
            @test same(P.absr(x), L.absr(xl))
            @test same(P.balanced(x), L.balanced(xl))
            @test same(P.hull(x, y), L.hull(xl, yl))
            @test same(ceil(x), ceil(xl))
            @test (x < y) == (xl < yl)
            @test (x > y) == (xl > yl)
            @test (x in y) == (xl in yl)
            @test P.comparable(x, y) == L.comparable(xl, yl)
            @test (x == y) == (xl == yl)
            t = g.rand_float()
            @test (t in x) == (t in xl)
            @test (x < t) == (xl < t)
            if x.hi >= 0
                @test same(P.nonnegative(x), L.nonnegative(xl))
            end
        end
    end

    @testset "quasi-power bound: $L is inside $P" begin
        for (cv, dv, e) in ((0.3, 0.2, 2), (0.9, 0.1, 5), (0.5, 0.5, 3), (0.0, 0.5, 4), (0.7, 0.7, 6))
            bp = P.bound_quasi_power_2(P.Interval(cv), P.Interval(dv), e)
            bl = L.bound_quasi_power_2(L.Interval(cv), L.Interval(dv), e)
            @test toP(bl) in bp
        end
    end
end

# ---------------------------------------------------------------------------------------
# BigFloat specific tests
# ---------------------------------------------------------------------------------------
function bigfloat_tests(M::Module; ntrials::Int = 300, seed::Int = 13)
    Interval = M.Interval
    sqr = M.sqr
    iRec = M.iRec
    rng = MersenneTwister(seed)

    @testset "exactly representable results are not widened (default precision)" begin
        @test Interval(1.0) + Interval(1.0) == Interval(2.0)
        @test Interval(1.0, 2.0) + Interval(3.0, 4.0) == Interval(4.0, 6.0)
        @test Interval(2.0) * Interval(3.0) == Interval(6.0)
        @test Interval(-2.0, 3.0) * Interval(-5.0, 4.0) == Interval(-15.0, 12.0)
        @test Interval(1.0) / Interval(4.0) == Interval(0.25)
        @test sqrt(Interval(4.0)) == Interval(2.0)
        @test Interval(2.0)^3 == Interval(8.0)
        @test Interval(-2.0)^3 == Interval(-8.0)
        @test Interval(-2.0, 3.0)^2 == Interval(0.0, 9.0)
        g = make_gens(Interval, rng)
        for _ in 1:ntrials            # sums and products of two Float64 are exact in 256 bits
            a = g.rand_float(); b = g.rand_float()
            for z in (Interval(a) + Interval(b), Interval(a) - Interval(b), Interval(a) * Interval(b))
                @test z.lo == z.hi
            end
        end
    end

    @testset "inexact results are exactly one ulp wide, at every precision" begin
        for prec in (24, 53, 64, 113, 256, 1000)
            setprecision(BigFloat, prec) do
                z = Interval(1) / Interval(3)
                @test z.hi == nextfloat(z.lo)
                @test encl(z, 1 // 3)
                @test R(z.hi) - R(z.lo) == 1 // big(2)^(prec + 1)   # ulp of numbers in [1/4, 1/2)

                z = Interval(1) / Interval(10)
                @test z.hi == nextfloat(z.lo)
                @test encl(z, 1 // 10)

                z = sqrt(Interval(2))
                @test z.hi == nextfloat(z.lo)
                @test R(z.lo)^2 < 2 < R(z.hi)^2
            end
        end
    end

    @testset "tightness at low precision (so that rounding actually happens)" begin
        setprecision(BigFloat, 40) do
            g = make_gens(Interval, rng)
            for _ in 1:ntrials
                x = g.rand_interval(); y = g.rand_interval(); yn = g.rand_nonzero_interval()
                elo, ehi = exact_range(+, x, y);  check_exact_tight(x + y, elo, ehi)
                elo, ehi = exact_range(-, x, y);  check_exact_tight(x - y, elo, ehi)
                elo, ehi = exact_range(*, x, y);  check_exact_tight(x * y, elo, ehi)
                check_exact_tight(iRec(yn), 1 // R(yn.hi), 1 // R(yn.lo))

                p = g.rand_nonneg_interval()
                z = sqrt(p)
                @test R(z.lo)^2 <= R(p.lo)
                z.lo == 0 ? (@test p.lo == 0) : (@test R(p.lo) < R(nextfloat(z.lo))^2)
                p.hi > 0 ? (@test R(prevfloat(z.hi))^2 < R(p.hi) <= R(z.hi)^2) : (@test z.hi == 0)

                # powers (single correctly rounded pow): exact range of t^n over x
                for n in 2:7
                    z = x^n
                    vals = (R(x.lo)^n, R(x.hi)^n)
                    ehi = maximum(vals)
                    elo = (iseven(n) && x.lo <= 0 <= x.hi) ? zero(ehi) : minimum(vals)
                    check_exact_tight(z, elo, ehi)
                end
            end
        end
    end

    @testset "enclosure holds at assorted precisions" begin
        for prec in (11, 24, 53, 113, 256)
            setprecision(BigFloat, prec) do
                g = make_gens(Interval, rng)
                pt(z) = clamp(z.lo + rand(rng) * (z.hi - z.lo), z.lo, z.hi)
                for _ in 1:ntrials ÷ 3
                    x = g.rand_interval(); y = g.rand_interval(); yn = g.rand_nonzero_interval()
                    p = g.rand_nonneg_interval()
                    s = pt(x); t = pt(y); u = pt(yn); v = pt(p)
                    @test encl(x + y, R(s) + R(t))
                    @test encl(x - y, R(s) - R(t))
                    @test encl(x * y, R(s) * R(t))
                    @test encl(x / yn, R(s) / R(u))
                    @test encl(sqr(x), R(s)^2)
                    @test encl(x^3, R(s)^3)
                    @test encl(x^4, R(s)^4)
                    @test encl(yn^-2, R(u)^-2)
                    z = sqrt(p)
                    @test R(z.lo)^2 <= R(v) <= R(z.hi)^2
                end
            end
        end
    end

    @testset "rounding mode is restored (also after errors)" begin
        x = Interval(1.0, 2.0)
        x + x; x - x; x * x; x / x; x^3; x^-2; sqrt(x)
        @test Base.rounding(BigFloat) == RoundNearest
        @test_throws ErrorException x / Interval(-1.0, 1.0)
        @test Base.rounding(BigFloat) == RoundNearest
        @test_throws ErrorException sqrt(Interval(-1.0, 4.0))
        @test Base.rounding(BigFloat) == RoundNearest
        @test_throws ErrorException x^-1 * (Interval(-1.0, 1.0)^-1)
        @test Base.rounding(BigFloat) == RoundNearest
    end

    @testset "no overflow/underflow at Float64-extreme magnitudes" begin
        z = Interval(1e300) * Interval(1e300)
        @test encl(z, R(1e300)^2)
        z = Interval(1e-300) * Interval(1e-300)
        @test z.lo > 0 && encl(z, R(1e-300)^2)
        z = sqr(Interval(1e200))
        @test encl(z, R(1e200)^2)
        z = Interval(1e300) + Interval(1e300)
        @test encl(z, 2 * R(1e300))
    end

	@testset "BigFloat inside a caller's setrounding: $mode" for mode in (RoundUp, RoundDown)
        I = IB.Interval
        tiny, a = BigFloat(2)^-300, BigFloat(2)^200 + 1     # exact inputs, inexact results
        setrounding(BigFloat, mode) do
            @test encl(I(1) + I(tiny), 1 + 1 // big(2)^300)
            @test encl(I(1) - I(-tiny), 1 + 1 // big(2)^300)
            @test encl(I(a) * I(a), (big(2)^200 + 1)^2 // 1)
            @test encl(I(1) / I(3), 1 // 3)
            @test encl(IB.iRec(I(3)), 1 // 3)
            @test encl(I(3)^200, big(3)^200 // 1)
            @test encl(I(3)^-1, 1 // 3)
            z = sqrt(I(2))
            @test R(z.lo)^2 <= 2 <= R(z.hi)^2
            @test rounding(BigFloat) == mode                # caller's mode left alone
        end
    end
end

# ---------------------------------------------------------------------------------------
# Differential tests including BigFloat (B): B (256 bit) inside L inside P
# ---------------------------------------------------------------------------------------
function differential_bigfloat_tests(P::Module, L::Module, B::Module;
                                     ntrials::Int = 300, seed::Int = 17)
    rng = MersenneTwister(seed)
    g = make_gens(P.Interval, rng)
    toL(x) = L.Interval(x.lo, x.hi)
    toB(x) = B.Interval(x.lo, x.hi)                    # exact: Float64 -> BigFloat(256)
    inside(a, b) = b.lo <= a.lo && a.hi <= b.hi        # a within b (mixed Float64/BigFloat OK)
    rounds_to(zl, zb) = zl.lo == Float64(zb.lo, RoundDown) && zl.hi == Float64(zb.hi, RoundUp)

    @testset "single-rounding ops: $L == $B rounded outward, and $B in $L in $P" begin
        for _ in 1:ntrials
            x = g.rand_interval(); y = g.rand_interval(); yn = g.rand_nonzero_interval()
            p = g.rand_nonneg_interval()
            cases = (("+",    x + y,        toL(x) + toL(y),       toB(x) + toB(y)),
                     ("-",    x - y,        toL(x) - toL(y),       toB(x) - toB(y)),
                     ("*",    x * y,        toL(x) * toL(y),       toB(x) * toB(y)),
                     ("iRec", P.iRec(yn),   L.iRec(toL(yn)),       B.iRec(toB(yn))),
                     ("sqr",  P.sqr(x),     L.sqr(toL(x)),         B.sqr(toB(x))),
                     ("sqrt", sqrt(p),      sqrt(toL(p)),          sqrt(toB(p))))
            for (label, zp, zl, zb) in cases
                ok = rounds_to(zl, zb) && inside(zb, zl) && inside(zl, zp)
                ok || @info "differential failure" label x y yn p zp zl zb
                @test ok
            end
        end
    end

    @testset "compound ops (division, powers, scalars): $B in $L in $P" begin
        for _ in 1:ntrials
            x = g.rand_interval(); yn = g.rand_nonzero_interval()
            zp = x / yn; zl = toL(x) / toL(yn); zb = toB(x) / toB(yn)
            @test inside(zb, zl) && inside(zl, zp)
            for n in -4:7
                xx = n < 0 ? yn : x
                zp = xx^n; zl = toL(xx)^n; zb = toB(xx)^n
                ok = inside(zb, zl) && inside(zl, zp)
                ok || @info "power failure" xx n zp zl zb
                @test ok
            end
            a = rand(rng, -9:9); af = g.rand_float()
            for (zp, zl, zb) in ((x + a, toL(x) + a, toB(x) + a),
                                 (a * x, a * toL(x), a * toB(x)),
                                 (af - x, af - toL(x), af - toB(x)),
                                 (a / yn, a / toL(yn), a / toB(yn)))
                @test inside(zb, zl) && inside(zl, zp)
            end
        end
    end

    @testset "BigFloat is essentially exact for point inputs" begin
        tol = 8 * R(eps(BigFloat))
        for _ in 1:ntrials
            a = g.rand_float(); b = g.rand_float()
            xa = B.Interval(a); xb = B.Interval(b)
            for z in (xa + xb, xa - xb, xa * xb, xa / xb, sqrt(B.Interval(abs(a))))
                @test R(z.hi) - R(z.lo) <= tol * max(abs(R(z.lo)), abs(R(z.hi)))
            end
        end
    end
end


# ---------------------------------------------------------------------------------------
@testset verbose=true "Interval implementations" begin
    @testset verbose=true "IW (wide): Interval_Float64_wide.jl prevfloat/nextfloat widening" begin
        @testset verbose=true "generic (API-level) tests" begin
            generic_tests(IW)
        end
        @testset verbose=true "prevfloat/nextfloat specific tests" begin
            wide_tests(IW)
        end
    end

    have_L = isdefined(@__MODULE__, :IL)
    have_E = isdefined(@__MODULE__, :IE)
    have_B = isdefined(@__MODULE__, :IB)

    if have_L
        @testset verbose=true "IL (llvm): Interval_Float64_llvm.jl LLVM rounding modes" begin
            @testset verbose=true "generic (API-level) tests" begin
                generic_tests(IL; argerr = ErrorException)
            end
            @testset verbose=true "directed-rounding specific tests" begin
                llvm_tests(IL)
            end
        end
        @testset verbose=true "differential: IW (wide) vs IL (llvm)" begin
            differential_tests(IW, IL)
        end
    else
        @info "SKIP_LLVM set: LLVM version and its differential tests skipped"
    end

    if have_E
	@testset verbose=true "IE (emul): Interval_Float64_emul.jl using RoundingEmulator" begin
            @testset verbose=true "generic (API-level) tests" begin
                generic_tests(IE; argerr = ErrorException)
            end
            @testset verbose=true "directed-rounding specific tests" begin
                llvm_tests(IE)
            end
        end
        @testset verbose=true "differential: IW (wide) vs IE (emul)" begin
            differential_tests(IW, IE)
        end
    end

    if have_B
	@testset verbose=true "IB (BigFloat): Interval_BigFloat.jl" begin
            @testset verbose=true "generic (API-level) tests" begin
                generic_tests(IB; lowprec = f -> setprecision(f, BigFloat, 53))
            end
            @testset verbose=true "BigFloat specific tests" begin
                bigfloat_tests(IB)
            end
        end
    else
        @info "SKIP_BIGFLOAT set: BigFloat version skipped"
    end

    if have_L && have_B
        @testset verbose=true "differential: IB (BigFloat) vs IL (llvm) vs IW (wide)" begin
            differential_bigfloat_tests(IW, IL, IB)
        end
    end

    if have_E && have_B
        @testset verbose=true "differential: IB (BigFloat) vs IE (emul) vs IW (wide)" begin
            differential_bigfloat_tests(IW, IE, IB)
        end
    end
end

