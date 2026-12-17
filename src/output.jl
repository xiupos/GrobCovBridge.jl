"""
    GrobCovSegment

One segment from the output of `grobcov`. The parameter space is partitioned into
segments; on each segment the Groebner cover basis `basis` has leading power product
list `lpp`.

Fields:
- `lpp`:     leading power products of the basis (Oscar MPolyRingElem vector)
- `basis`:   reduced Groebner basis as an Oscar MPolyIdeal
- `segment`: P-representation of the parameter segment as
             `[[prime_ideal, [excl_ideal_1, ...]], ...]`
             meaning ∪_i (V(prime_i) \\ ∪_j V(excl_ij))
"""
struct GrobCovSegment
    lpp::Vector{<:Oscar.MPolyRingElem}
    basis::Oscar.MPolyIdeal
    segment::Vector  # Vector of [MPolyIdeal, Vector{MPolyIdeal}]
end

"""
    CGSSegment

One segment from the output of `cgsdr`. Each segment gives conditions on the
parameters (null and nonnull ideals) and a basis for the ideal on that segment.

Fields:
- `null`:    ideal whose variety is the null set of the segment (Oscar MPolyIdeal)
- `nonnull`: ideal whose variety must be avoided (Oscar MPolyIdeal)
- `basis`:   Groebner basis on this segment (Oscar MPolyIdeal)
"""
struct CGSSegment
    null::Oscar.MPolyIdeal
    nonnull::Oscar.MPolyIdeal
    basis::Oscar.MPolyIdeal
end

# `raw` holds triples `[lpp, basis, P-representation]`, the last as
# `[[prime, [excl, ...]], ...]`
function parse_grobcov_output(P::ParamRing, raw)
    ideals(Is) = MPolyIdeal[to_oscar(P, I) for I in Is]
    return GrobCovSegment[
        GrobCovSegment(gens(to_oscar(P, lpp)), to_oscar(P, basis),
                       Vector[[to_oscar(P, prime), ideals(excls)] for (prime, excls) in segment])
        for (lpp, basis, segment) in raw]
end

# `raw` holds triples `[E, N, basis]` for the segment V(E) \ V(N)
parse_cgsdr_output(P::ParamRing, raw) =
    CGSSegment[CGSSegment(to_oscar(P, E), to_oscar(P, N), to_oscar(P, B)) for (E, N, B) in raw]
