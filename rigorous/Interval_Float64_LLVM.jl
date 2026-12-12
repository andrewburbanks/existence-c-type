RR == Float64 || error("Interval_Float64_LLVM.jl should only be imported with RR == Float64")

# Support for rounding modes in Float64 is provided by adapting
# the code of https://github.com/orkolorko/SetRoundingLLVM.jl
# by Isaia Nisoli [https://github.com/orkolorko]
#
# The reliable way to engage the rounding modes is provided
# by the version of setrounding in which we provide a function
# to be executed, together with a rounding mode.
#
# Otherwise (if using the single call to set a mode),
# it appears that the compiler attempts to re-order
# or otherwise optimise-away the rounding.
#
# Only supported in earlier Julia versions, e.g., 1.10.1, due
# to deprecated LLVM intrinsics.

include("SetRoundingLLVM.jl")

llvm_setrounding(()->1.0/3.0, RoundDown) < llvm_setrounding(()->1.0/3.0, RoundUp) || error("llvm_setrounding")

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
    lo::RR = llvm_setrounding(()->x.lo+y.lo, RoundDown)
    hi::RR = llvm_setrounding(()->x.hi+y.hi, RoundUp)
    Interval(lo, hi)
end

(-)(x::Interval) = Interval(-x.hi, -x.lo)
(-)(x::Interval, y::Interval) = x+(-y)

(+)(x::Interval, a::Union{RR, Int}) = x + Interval(a)
(+)(a::Union{RR, Int}, x::Interval) = x + a
(-)(x::Interval, a::Union{RR, Int}) = x+(-Interval(a))
(-)(a::Union{RR, Int}, x::Interval) = -x+a

function *(x::Interval, y::Interval)
    lo::RR = llvm_setrounding(()->min(x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi), RoundDown)
    hi::RR = llvm_setrounding(()->max(x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi), RoundUp)
    Interval(lo, hi)
end

(*)(x::Interval, a::Union{RR, Int}) = x*Interval(a)
(*)(a::Union{RR, Int}, x::Interval) = x*a

function iRec(x::Interval)
    if 0 in x
        error("division by zero")
    else
        lo::RR = llvm_setrounding(()->RR(1)/x.hi, RoundDown)
        hi::RR = llvm_setrounding(()->RR(1)/x.lo, RoundUp)
        Interval(lo, hi)
    end
end

(/)(x::Interval, y::Interval) = x*iRec(y)
(/)(a::Union{RR, Int}, x::Interval) = a*iRec(x)
(/)(x::Interval, a::Union{RR, Int}) = x*iRec(Interval(a))

#handle that tightness to 1ULP is not guaranteed for Float64 ^:
@inline function sqr(x::Interval)
    if x.lo >= RR(0)
        a::RR = llvm_setrounding(()->x.lo*x.lo, RoundDown)
        b::RR = llvm_setrounding(()->x.hi*x.hi, RoundUp)
        return Interval(a, b)
    elseif x.hi <= RR(0)
        c::RR = llvm_setrounding(()->x.hi*x.hi, RoundDown)
        d::RR = llvm_setrounding(()->x.lo*x.lo, RoundUp)
        return Interval(c, d)
    else
        e::RR = llvm_setrounding(()->x.lo*x.lo, RoundUp)
        f::RR = llvm_setrounding(()->x.hi*x.hi, RoundUp)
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
    @assert x.lo >= RR(0)
    a = llvm_setrounding(()->Base.sqrt(x.lo), RoundDown)
    b = llvm_setrounding(()->Base.sqrt(x.hi), RoundUp)
    Interval(a, b)
end

comparable(x::Interval, y::Interval) = x.hi <= y.lo || x.lo >= y.hi
 
function bound_quasi_power_2(c::Interval, d::Interval, M::Int)
    @assert c < RR(1) && d < RR(1) && M >= 0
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
    @assert i.hi>=0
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
