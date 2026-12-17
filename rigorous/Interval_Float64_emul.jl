RR == Float64 || error("Interval_Float64_Emulated.jl should only be imported with RR == Float64")
!get_zero_subnormals() || error("expected get_zero_subnormals() == false")

# We use RoundingEmulator.jl to simulate rounding modes.

import RoundingEmulator: add_down, add_up, mul_down, mul_up, div_down, div_up, sqrt_down, sqrt_up

div_down(1.0, 3.0) < div_up(1.0, 3.0) || error("RoundingEmulator") # sanity check; not a thorough test

# Note that Base functions and operators are included in Preliminaries.jl.

struct Interval
    lo::RR
    hi::RR
    function Interval(lo::RR, hi::RR)
        isfinite(lo) && isfinite(hi) || error("Interval not finite: [$lo, $hi]")
        lo <= hi || error("bad Interval: [$lo, $hi]")
        new(lo, hi)
    end
end

# Handle converting large ints to floats:
@inline lobound(x::RR) = x
@inline hibound(x::RR) = x
@inline lobound(x::Int) = RR(x, RoundDown)
@inline hibound(x::Int) = RR(x, RoundUp)

Interval(lo::Union{RR, Int}, hi::Union{RR, Int}) = Interval(lobound(lo), hibound(hi))
Interval(a::Union{RR, Int}) = Interval(lobound(a), hibound(a))
Interval(i::Interval) = i

# membership
in(a::Number, x::Interval) = x.lo <= a <= x.hi

# subset
in(x::Interval, y::Interval) = y.lo <= x.lo && x.hi <= y.hi

# define == to mean same interval (does not imply definitely equals for enclosed quantities) 
(==)(x::Interval, y::Interval) = x.lo == y.lo && x.hi == y.hi

# certainly less than or equal
(<=)(x::Interval, y::Interval) = x.hi <= y.lo

(<=)(x::Union{RR, Int}, y::Interval) = x <= y.lo
(<=)(x::Interval, y::Union{RR, Int}) = x.hi <= y

# certainly less than
(<)(x::Interval, y::Interval) = x.hi < y.lo

(<)(x::Union{RR, Int}, y::Interval) = x < y.lo
(<)(x::Interval, y::Union{RR, Int}) = x.hi < y

function abs(x::Interval)
    if 0 in x
        return Interval(0, max(abs(x.lo), abs(x.hi)))
    else
        return Interval(min(abs(x.lo), abs(x.hi)), max(abs(x.lo), abs(x.hi)))
    end
end

absr(x::Interval) = Interval(RR(0), max(abs(x.lo), abs(x.hi)))

function +(x::Interval, y::Interval)
    lo::RR = add_down(x.lo, y.lo)
    hi::RR = add_up(x.hi, y.hi)
    Interval(lo, hi)
end

(-)(x::Interval) = Interval(-x.hi, -x.lo)
(-)(x::Interval, y::Interval) = x+(-y)

(+)(x::Interval, a::Union{RR, Int}) = x + Interval(a)
(+)(a::Union{RR, Int}, x::Interval) = x + a

(-)(x::Interval, a::Union{RR, Int}) = x+(-Interval(a))
(-)(a::Union{RR, Int}, x::Interval) = -x+a

function *(x::Interval, y::Interval)
    lo::RR = min(mul_down(x.lo, y.lo), mul_down(x.lo, y.hi), mul_down(x.hi, y.lo), mul_down(x.hi, y.hi))
    hi::RR = max(mul_up(x.lo, y.lo), mul_up(x.lo, y.hi), mul_up(x.hi, y.lo), mul_up(x.hi, y.hi))
    Interval(lo, hi)
end

(*)(x::Interval, a::Union{RR, Int}) = x*Interval(a)
(*)(a::Union{RR, Int}, x::Interval) = x*a

function iRec(x::Interval)
    if 0 in x
        error("division by zero")
    else
        lo::RR = div_down(RR(1), x.hi)
        hi::RR = div_up(RR(1), x.lo)
        Interval(lo, hi)
    end
end

(/)(x::Interval, y::Interval) = x*iRec(y)
(/)(a::Union{RR, Int}, x::Interval) = a*iRec(x)
(/)(x::Interval, a::Union{RR, Int}) = x*iRec(Interval(a))

#handle that tightness to 1ULP is not guaranteed for Float64 ^:
@inline function sqr(x::Interval)
    if x.lo >= RR(0)
        a::RR = mul_down(x.lo, x.lo)
        b::RR = mul_up(x.hi, x.hi)
        return Interval(a, b)
    elseif x.hi <= RR(0)
        c::RR = mul_down(x.hi, x.hi)
        d::RR = mul_up(x.lo, x.lo)
        return Interval(c, d)
    else
        e::RR = mul_up(x.lo, x.lo)
        f::RR = mul_up(x.hi, x.hi)
        g = max(e, f)
        return Interval(RR(0), g)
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

#gain tight bounds by applying the above to singleton intervals
#to avoid dependency problems
function (^)(x::Interval, p::Union{Int, UInt})
    p == 0 && return Interval(1)
    p == 1 && return x
    p < 0 && return Interval(1)/(x^ -unsigned(p))

    if x.lo >= RR(0) || x.hi <= RR(0)
        return russian_sqr(x, p)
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
    x.lo >= RR(0) || error("sqrt($x) requires nonnegative interval")
    a = sqrt_down(x.lo)
    b = sqrt_up(x.hi)
    Interval(a, b)
end

comparable(x::Interval, y::Interval) = x.hi <= y.lo || x.lo >= y.hi
 
function bound_quasi_power_2(c::Interval, d::Interval, M::Int)
    c < RR(1) && d < RR(1) && M >= 0 || error("bound_quasi_power_2($c, $d, $M) requires c,d certainly <1 and M>=0")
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
    i.hi>=0 || error("nonnegative($i) requires non-negative upper bound on argument")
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
