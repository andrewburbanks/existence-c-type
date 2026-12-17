# Support for rounding modes in Float64 is provided by modifying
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

# The original license follows:

# MIT License
# 
# Copyright (c) 2022 Isaia Nisoli nisoli@im.ufrj.br and contributors
# 
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
# 
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
# 
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

# The code has been modified (note commented lines and changes explained below).

#module SetRoundingLLVM

#export llvm_rounding, llvm_setrounding, @roundup, @identity_macro

#0  - toward zero
#1  - to nearest, ties to even
#2  - toward positive infinity
#3  - toward negative infinity
#4  - to nearest, ties away from zero

to_llvm(::RoundingMode{:ToZero}) = 0
to_llvm(::RoundingMode{:Nearest}) = 1
to_llvm(::RoundingMode{:Up}) = 2
to_llvm(::RoundingMode{:Down}) = 3
to_llvm(::RoundingMode{:NearestTiesAway}) = 4

function from_llvm(x::Int32)
    if x==0
        return RoundToZero
    elseif x == 1
        return RoundNearest
    elseif x == 2
        return RoundUp
    elseif x == 3
        return RoundDown
    elseif x == 4
        return RoundNearestTiesAway
    else 
        @error "Undefined behavior"
    end
end 

"""
    llvm_rounding()

Return the current rounding mode for Float64

"""
llvm_rounding() = from_llvm(ccall("llvm.flt.rounds", llvmcall, Int32, () ))

"""
    llvm_setrounding(round::RoundingMode)    

Set the rounding mode of Float64, controlling the rounding of basic arithmetic functions (+,
-, *, / and sqrt) and type conversion. Other numerical functions may give incorrect or invalid values when
using rounding modes other than the default RoundNearest

Available modes are:

* RoundToZero
* RoundNearest
* RoundUp
* RoundDown

"""
llvm_setrounding(rounding::RoundingMode) = ccall("llvm.set.rounding", llvmcall, Cvoid, (Int32, ), to_llvm(rounding))

# Note (modified):
# We use nospecialize to ensure that floating-point operations inside f() will
# execute between two llvm.set.rounding intrinsics rather than
# LLVM "hoisting" instructions. This does slow things down a little.

# Important changes: noinline, nospecialize, inferencebarrier
# We note that these may not be enough to guarantee preservation of rounding on all systems.
# The implementations Interval_Float64_wide.jl and Interval_Float64_emul.jl are provided,
# to avoid the need to access hardware rounding modes (wide is suggested as the default).
@noinline function llvm_setrounding(@nospecialize(f::Function), rounding::RoundingMode)
    old_rounding = llvm_rounding()
    llvm_setrounding(rounding)
    try 
        return Base.inferencebarrier(f)()
    finally 
        llvm_setrounding(old_rounding)
    end
end

# The following messages were given in the original implementation.
# We reproduce them here, but label them as legacy messages and direct the user to unit test results.
function __init__()
    if Sys.iswindows()
        @warn "(SetRoundingLLVM legacy message: The multithread behavior is not guaranteed)"
    else 
        @info "(SetRoundingLLVM legacy message: Multithread tests run fine on this platform)"
    end
end

#end
