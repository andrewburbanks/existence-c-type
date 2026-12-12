RR == BigFloat || error("Generic interval routines only tested with BigFloat")

struct Interval
    lo::RR
    hi::RR
    function Interval(lo::RR, hi::RR)
        isfinite(lo) && isfinite(hi) || error("Interval not finite: [$lo, $hi]")
        lo <= hi || error("bad Interval: [$lo, $hi]")
        new(lo, hi)
    end
end

# The user is responsible for passing correctly constructed BigFloats or Ints.
# Below we handle the case of large Ints not being converted directly to floats.
# Note that we assume that multiprocessing will be used, rather than threads,
# so that rounding modes are safe at the per-process level.
# All code that could throw errors is outside the regions of directed rounding.
# We assume that the user will not change precision during the run of a proof.
# Note that Base operators and functions are imported via Prelminaries.jl.

@inline lobound(a::RR) = a
@inline hibound(a::RR) = a
@inline lobound(a::Int) = RR(a, RoundDown)
@inline hibound(a::Int) = RR(a, RoundUp)

# Some include-time checks
setprecision(RR, 53) do   # low precision, so that 2^53+1 is not representable
    for n in (2^53+1, -2^53-1)
        lobound(n) < n < hibound(n) || error("BigFloat(::Int, mode) not valid for large Ints")
    end
    x = RR(-1)/3; n = 3
    setrounding(RR, RoundDown); a = x^n
    setrounding(RR, RoundUp);   b = x^n
    setrounding(RR, RoundNearest)
    a < b || error("BigFloat ^ does not honour the rounding mode")
end

Interval(lo::Union{RR,Int}, hi::Union{RR,Int}) = Interval(lobound(lo), hibound(hi))
Interval(a::Union{RR,Int}) = Interval(lobound(a), hibound(a))
Interval(i::Interval) = i

# membership
in(a::Number, x::Interval) = x.lo <= a <= x.hi

# subset
in(x::Interval, y::Interval) = y.lo <= x.lo && x.hi <= y.hi

# same interval (does *not* mean that enclosed values are certainly equal)
same(x::Interval, y::Interval) = x.lo == y.lo && x.hi == y.hi

# Certainly equal
(==)(x::Interval, y::Interval) = x.lo == y.lo && x.hi == y.hi #&& x.lo == x.hi #temporary removal

# Certainly less than or equal
(<=)(x::Interval, y::Interval) = x.hi <= y.lo
(>=)(x::Interval, y::Interval) = y <= x

# Certainly less than / greater than
(<)(x::Interval, y::Interval) = x.hi < y.lo
(>)(x::Interval, y::Interval) = y < x

(<)(x::Union{RR, Int}, y::Interval) = x < y.lo
(<)(x::Interval, y::Union{RR, Int}) = x.hi < y

(>)(x::Union{RR, Int}, y::Interval) = y<x
(>)(x::Interval, y::Union{RR, Int}) = y<x

(<=)(x::Union{RR, Int}, y::Interval) = x <= y.lo
(<=)(x::Interval, y::Union{RR, Int}) = x.hi <= y

(>=)(x::Union{RR, Int}, y::Interval) = y<=x
(>=)(x::Interval, y::Union{RR, Int}) = y<=x

function abs(x::Interval)
    if 0 in x
        return Interval(0, max(abs(x.lo), abs(x.hi)))
    else
        return Interval(min(abs(x.lo), abs(x.hi)), max(abs(x.lo), abs(x.hi)))
    end
end

absr(x::Interval) = Interval(RR(0), max(abs(x.lo), abs(x.hi)))

function +(x::Interval, y::Interval)
    setrounding(RR, RoundDown)
    lo::RR = x.lo+y.lo
    setrounding(RR, RoundUp)
    hi::RR = x.hi+y.hi
    setrounding(RR, RoundNearest)
    Interval(lo, hi)
end

(-)(x::Interval) = Interval(-x.hi, -x.lo)
(-)(x::Interval, y::Interval) = x+(-y)

(+)(x::Interval, a::Union{RR, Int}) = x+Interval(a)
(+)(a::Union{RR, Int}, x::Interval) = x+a
(-)(x::Interval, a::Union{RR, Int}) = x+(-Interval(a))
(-)(a::Union{RR, Int}, x::Interval) = -x+a

function *(x::Interval, y::Interval)
    setrounding(RR, RoundDown)
    lo::RR = min(x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
    setrounding(RR, RoundUp)
    hi::RR = max(x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
    setrounding(RR, RoundNearest)
    Interval(lo, hi)
end

(*)(x::Interval, a::Union{RR, Int}) = x*Interval(a)
(*)(a::Union{RR, Int}, x::Interval) = x*a

function iRec(x::Interval)
    if 0 in x
        error("division by zero")
    else
        setrounding(RR, RoundDown)
        lo::RR = RR(1)/x.hi
        setrounding(RR, RoundUp)
        hi::RR = RR(1)/x.lo # this does not work correctly for Float64 LLVM
        setrounding(RR, RoundNearest)
        Interval(lo, hi)
    end
end

(/)(x::Interval, y::Interval) = x*iRec(y)
(/)(x::Interval, a::Union{RR, Int}) = x/Interval(a)
(/)(a::Union{RR, Int}, x::Interval) = Interval(a)*iRec(x)

# Ensure literal powers use our code. This especially
# affects negative powers that can be lowered via
# literal_pow into inv of positive power and then can
# cause problems because we do not define inv.
@inline _val_to_int(::Val{p}) where {p} = p
function Base.literal_pow(::typeof(^), x::Interval, @nospecialize(v::Val))
    p = Base.inferencebarrier(_val_to_int(v))::Int
    return x^p
end

function ^(x::Interval, n::Union{Int, UInt})
    n == 0 && return Interval(1)
    n < 0 && return Interval(1) / (x ^ -unsigned(n)) 
    if isodd(n) || x.lo >= 0
        setrounding(RR, RoundDown)
        a::RR = x.lo^n
        setrounding(RR, RoundUp)
        b::RR = x.hi^n
        setrounding(RR, RoundNearest)
        return Interval(a, b)
    elseif x.hi < 0
        setrounding(RR, RoundDown)
        c::RR = x.hi^n
        setrounding(RR, RoundUp)
        d::RR = x.lo^n
        setrounding(RR, RoundNearest)
        return Interval(c, d)
    else
        setrounding(RR, RoundUp)
        e::RR = x.lo^n
        f::RR = x.hi^n
        setrounding(RR, RoundNearest)
        return Interval(0, max(e, f))
    end
end

function sqrt(x::Interval)
    x.lo >= RR(0) || error("sqrt($x) requires non-negative lower bound")
    setrounding(RR, RoundDown)
    a = Base.sqrt(x.lo)
    setrounding(RR, RoundUp)
    b = Base.sqrt(x.hi)
    setrounding(RR, RoundNearest)
    Interval(a, b)
end

comparable(x::Interval, y::Interval) = x.hi <= y.lo || x.lo >= y.hi

function bound_quasi_power_2(c::Interval, d::Interval, M::Int)
    c < Interval(1) && d < Interval(1) && M >= 0 || error("bound_quasi_power_2($c, $d, $M) arguments")
    c = nonnegative(c)
    d = nonnegative(d)
    ceil_x_hat = max(M+1, Int(ceil(1/(1-c)).hi)+1)
    biggest = d^M
    for j=2:ceil_x_hat
        k = max(0, M+1-j)
        biggest = hull(biggest, j*c^(j-1)*d^k)
    end
    biggest
end

function balanced(i::Interval)
    a = max(abs(i.lo), abs(i.hi))
    Interval(-a, a)
end
balanced(x::RR) = balanced(Interval(x))

function nonnegative(i::Interval)
    a = max(i.lo, RR(0))
    i.hi >= 0 || error("nonnegative($i) requires non-negative upper bound")
    Interval(a, i.hi)
end

function hull(v::Array{Interval, 1})
    lo = minimum(i -> i.lo, v)
    hi = maximum(i -> i.hi, v)
    Interval(lo, hi)
end
hull(x::Interval, y::Interval) = hull([x, y])

ceil(x::Interval) = Interval(ceil(x.lo), ceil(x.hi))
    
(*)(A::Matrix{Interval}, c::Interval) = [x*c for x in A]
(*)(c::Interval, A::Matrix{Interval}) = A*c

zero(::Type{Interval}) = Interval(RR(0))
one(::Type{Interval}) = Interval(RR(1))

zero(i::Interval) = Interval(0)
one(i::Interval) = Interval(1)
