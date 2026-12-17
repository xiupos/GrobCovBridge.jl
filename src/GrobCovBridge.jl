module GrobCovBridge

using Oscar
import Oscar.Singular as S

export GrobCovSegment, CGSSegment
export grobcov, cgsdr

include("conversion.jl")
include("output.jl")
include("grobcov.jl")

end
