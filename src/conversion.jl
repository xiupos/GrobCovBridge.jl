"""
    ParamRing(R, params, main_vars)

The Oscar ring `R` seen as `Q(params)[main_vars]`, with the Singular rings that
`grobcov.lib` needs. `params` and `main_vars` must partition the generators of `R`.

Fields:
- `R`:         the Oscar ring
- `param_idx`: indices of `params` in `gens(R)`
- `main_idx`:  indices of `main_vars` in `gens(R)`
- `SF`:        Singular `Q(params)`
- `SF_gens`:   the parameters in `SF`
- `SR`:        Singular `SF[main_vars]`
- `SQ`:        Singular `QQ[params]`, for numerators and denominators of `SF` elements
"""
struct ParamRing{T<:MPolyRing}
    R::T
    param_idx::Vector{Int}
    main_idx::Vector{Int}
    SF::S.N_FField
    SF_gens::Vector{<:S.n_transExt}
    SR::S.PolyRing{<:S.n_transExt}
    SQ::S.PolyRing{<:S.n_Q}
end

function ParamRing(R::MPolyRing, params, main_vars)
    isempty(params) && throw(ArgumentError("At least one parameter is required."))
    param_idx = _var_indices(R, params)
    main_idx  = _var_indices(R, main_vars)
    idx = vcat(param_idx, main_idx)
    allunique(idx) ||
        throw(ArgumentError("A variable appears twice in params and main_vars."))
    length(idx) == ngens(R) ||
        throw(ArgumentError("params and main_vars must together cover all variables of the base ring."))

    names(is) = string.(symbols(R)[is])
    SF, SF_gens = S.FunctionField(S.QQ, names(param_idx))
    SR, _ = S.polynomial_ring(SF, names(main_idx))
    SQ, _ = S.polynomial_ring(S.QQ, names(param_idx))
    return ParamRing(R, param_idx, main_idx, SF, SF_gens, SR, SQ)
end

function _var_indices(R, vars)
    map(vars) do v
        i = parent(v) === R ? findfirst(==(v), gens(R)) : nothing
        i === nothing && throw(ArgumentError("Variable $v is not a generator of the base ring."))
        i
    end
end

"""
    to_singular(P::ParamRing, f)

Convert the Oscar polynomial `f` in `P.R` to an element of `P.SR`.
"""
function to_singular(P::ParamRing, f)
    a = P.SF_gens
    x = S.gens(P.SR)
    result = zero(P.SR)
    for i in 1:length(f)
        e = exponent_vector(f, i)
        c = P.SF(coeff(f, i)) * prod(a .^ e[P.param_idx]; init = one(P.SF))
        result += P.SR(c) * prod(x .^ e[P.main_idx]; init = one(P.SR))
    end
    return result
end

to_singular(P::ParamRing, I::MPolyIdeal) = S.Ideal(P.SR, elem_type(P.SR)[to_singular(P, f) for f in gens(I)])

"""
    to_oscar(P::ParamRing, f)

Convert an element of `P.SR` back to an Oscar polynomial in `P.R`.

Coefficients must be polynomials in the parameters. A non-constant denominator
cannot be represented in `P.R` and raises an error.
"""
function to_oscar(P::ParamRing, f)
    ctx = MPolyBuildCtx(P.R)
    e = zeros(Int, ngens(P.R))
    for (c, main_e) in zip(S.coefficients(f), S.exponent_vectors(f))
        num = S.n_transExt_to_spoly(S.numerator(c); parent_ring = P.SQ)
        den = S.n_transExt_to_spoly(S.denominator(c); parent_ring = P.SQ)
        S.is_constant(den) ||
            error("Coefficient $c has a non-constant denominator; only polynomial coefficients in the parameters are supported.")
        d = QQ(S.QQ(only(collect(S.coefficients(den)))))

        e[P.main_idx] = main_e
        for (cc, param_e) in zip(S.coefficients(num), S.exponent_vectors(num))
            e[P.param_idx] = param_e
            push_term!(ctx, QQ(S.QQ(cc)) // d, copy(e))
        end
    end
    return finish(ctx)
end

to_oscar(P::ParamRing, I::S.sideal) = ideal(P.R, elem_type(P.R)[to_oscar(P, I[i]) for i in 1:S.ngens(I)])
