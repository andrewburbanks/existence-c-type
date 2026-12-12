if RR == Float64
    if float_rounding == "wide"
        include("Interval_Float64_wide.jl")
    elseif float_rounding == "emul"
        include("Interval_Float64_emul.jl")
    elseif float_rounding == "llvm"
        include("Interval_Float64_llvm.jl")
    else
        error("float_rounding: choose wide, emul, or llvm.")
    end
else
    include("Interval_BigFloat.jl")
end
