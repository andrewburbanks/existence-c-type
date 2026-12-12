RR == Float64 || error("Crude/fast rounding is only designed for RR=Float64")

struct Interval
    lo::RR
    hi::RR
    function Interval(lo::RR, hi::RR)
        isfinite(lo) && isfinite(hi) || error("Interval not finite: [$lo, $hi]")
        lo <= hi || error("bad Interval: [$lo, $hi]")
        new(lo, hi)
    end
end

# The user is responsible for passing carefully constructed Float or Int values.
# So, for example, if wishing to enclose 1/10, do not use Interval(0.1) and
# instead use Interval(1)/Interval(10).

# Note that Base operators and functions are imported via Prelminaries.jl.

# We assume that fast-math is not being used (so flush to zero does not occur).

# Large integers don't always convert exactly to Floats, so we make use of
# the Float64 constructors rounding arguments.

@inline lobound(a::RR) = a
@inline hibound(a::RR) = a
@inline lobound(a::Int) = RR(a, RoundDown)
@inline hibound(a::Int) = RR(a, RoundUp)
lobound(2^53+1) < 2^53+1 < hibound(2^53+1) || error("Float64(::Int, mode) for large +ve Ints")
lobound(-2^53-1) < -2^53-1 < hibound(-2^53-1) || error("Float64(::Int, mode) for large -ve Ints")

Interval(lo::Union{RR, Int}, hi::Union{RR, Int}) = Interval(lobound(lo), hibound(hi))
Interval(a::Union{RR, Int}) = Interval(lobound(a), hibound(a))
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

wide_interval(lo, hi) = Interval(prevfloat(lo), nextfloat(hi))

absr(x::Interval) = Interval(RR(0), max(abs(x.lo), abs(x.hi)))

function +(x::Interval, y::Interval)
    lo::RR = x.lo+y.lo
    hi::RR = x.hi+y.hi
    wide_interval(lo, hi)
end

(-)(x::Interval) = Interval(-x.hi, -x.lo)
(-)(x::Interval, y::Interval) = x+(-y)

(+)(x::Interval, a::Union{RR, Int}) = x+Interval(a)
(+)(a::Union{RR, Int}, x::Interval) = x+a

(-)(x::Interval, a::Union{RR, Int}) = x+(-Interval(a))
(-)(a::Union{RR, Int}, x::Interval) = -x+a

function *(x::Interval, y::Interval)
    lo::RR = min(x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
    hi::RR = max(x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
    wide_interval(lo, hi)
end

(*)(x::Interval, a::Union{RR, Int}) = x*Interval(a)
(*)(a::Union{RR, Int}, x::Interval) = x*a

function iRec(x::Interval)
    if 0 in x
        error("division by zero")
    else
        lo::RR = RR(1)/x.hi
        hi::RR = RR(1)/x.lo
        wide_interval(lo, hi)
    end
end

(/)(x::Interval, y::Interval) = x*iRec(y)
(/)(a::Union{RR, Int}, x::Interval) = Interval(a)*iRec(x)
(/)(x::Interval, a::Union{RR, Int}) = x*iRec(Interval(a))

#handle that tightness to 1ULP is not guaranteed for Float64 ^:
@inline function sqr(x::Interval)
    if x.lo >= RR(0)
        return nonnegative(wide_interval(x.lo*x.lo, x.hi*x.hi))
    elseif x.hi <= RR(0)
        return nonnegative(wide_interval(x.hi*x.hi, x.lo*x.lo))
    else
        hi = nextfloat(max(x.lo*x.lo, x.hi*x.hi))
        return Interval(RR(0), hi)
    end
end

#power using the above repeated squaring
function russian_sqr(t::Interval, p::Union{Int, UInt})
    p >= 0 || error("russian_sqr($t, $p): nonnegative exponents only")
    if p == 0
        return one(t)
    elseif p == 1
        return t
    end
    
    # ignore trailing zeros in binary expansion
    trailing = trailing_zeros(p) + 1
    p >>= trailing
    
    # repeatedly square
    while (trailing -= 1) > 0
        t = sqr(t)
    end
    
    # compute the rest
    u = t
    while p > 0
        trailing = trailing_zeros(p) + 1
        p >>= trailing
        while (trailing -= 1) >= 0
            t = sqr(t)
        end
        u *= t
    end
    u
end

# Ensure literal powers use our code. This especially
# affects negative powers that can be lowered via
# literal_pow into inv of positive power and then can
# cause problems because we do not define inv.
@inline _val_to_int(::Val{p}) where {p} = p
function Base.literal_pow(::typeof(^), x::Interval, @nospecialize(v::Val))
    p = Base.inferencebarrier(_val_to_int(v))::Int
    return x^p
end

# Gain tight bounds by applying the above to singleton intervals
# to avoid dependency problems. Note that if p == typemin(Int)
# then it is still handled correctly.
function (^)(x::Interval, p::Union{Int, UInt})
    p == 0 && return Interval(1)
    p == 1 && return x
    p < 0 && return Interval(1)/(x^ -unsigned(p))

    if x.lo >= RR(0)
        return nonnegative(russian_sqr(x, p))
    elseif x.hi <= RR(0)
        r = russian_sqr(x, p)
        return iseven(p) ? nonnegative(r) : r
    end
    
    if isodd(p)
        lo = russian_sqr(Interval(x.lo), p).lo
        hi = russian_sqr(Interval(x.hi), p).hi
        return Interval(lo, hi)
    else
        hi_lo = russian_sqr(Interval(x.lo), p).hi
        hi_hi = russian_sqr(Interval(x.hi), p).hi
        return Interval(RR(0), max(hi_lo, hi_hi))
    end
end

function sqrt(x::Interval)
    x.lo >= RR(0) || error("sqrt($x) Square root of negative")
    lo = Base.sqrt(x.lo) #IEEE-754
    hi = Base.sqrt(x.hi) #IEEE-754
    return nonnegative(wide_interval(lo, hi))
end

comparable(x::Interval, y::Interval) = x.hi <= y.lo || x.lo >= y.hi

# In the following, c and d are norms, therefore non-negative.
function bound_quasi_power_2(c::Interval, d::Interval, M::Int)
    c < RR(1) && d < RR(1) && M >= 0 || error("bound_quasi_power_2($c, $d, $M) arguments")
    c = nonnegative(c)
    d = nonnegative(d)
    ceil_x_hat = max(M+1, Int(ceil(1/(1-c)).hi) + 1)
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

zero(i::Interval) = Interval(RR(0))
one(i::Interval) = Interval(RR(1))
