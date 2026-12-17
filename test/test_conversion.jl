using GrobCovBridge: ParamRing, to_singular, to_oscar
const S = Oscar.Singular

@testset "Conversion" verbose = true begin

    @testset "ParamRing: ring types and dimensions" begin
        R, (a, b, x, y) = polynomial_ring(QQ, ["a", "b", "x", "y"])
        P = ParamRing(R, [a, b], [x, y])
        @test S.transcendence_degree(P.SF) == 2
        @test S.nvars(P.SR) == 2
        @test to_singular(P, a * x) isa S.spoly
    end

    @testset "ParamRing: variables need not be in ring order" begin
        R, (x, a, y) = polynomial_ring(QQ, ["x", "a", "y"])
        P = ParamRing(R, [a], [y, x])
        f = a^2 * x * y^3 - 2 * a * x + 5
        @test to_oscar(P, to_singular(P, f)) == f
    end

    @testset "ideal: generator count preserved" begin
        R, (a, x, y) = polynomial_ring(QQ, ["a", "x", "y"])
        P = ParamRing(R, [a], [x, y])
        for n in 1:3
            I = ideal(R, [a^i * x^(n - i) - i for i in 0:(n - 1)])
            @test S.ngens(to_singular(P, I)) == n
        end
    end

    @testset "to_oscar: concrete values" begin
        R, (a, x, y) = polynomial_ring(QQ, ["a", "x", "y"])
        P = ParamRing(R, [a], [x, y])
        (sa,) = P.SF_gens
        sx, sy = S.gens(P.SR)
        cases = [
            (P.SR(sa) * sx + one(P.SR),       a * x + 1),
            (P.SR(sa^2) - 2 * one(P.SR),      a^2 - 2),
            (P.SR(sa) * sy - 3 * sx,          a * y - 3 * x),
            (P.SR(sa // 2) * sx,              a * x // 2),
            (one(P.SR),                       one(R)),
        ]
        @testset "→ $(repr(expected))" for (f_sing, expected) in cases
            @test to_oscar(P, f_sing) == expected
        end
    end

    @testset "to_oscar: non-constant denominator throws" begin
        R, (a, x) = polynomial_ring(QQ, ["a", "x"])
        P = ParamRing(R, [a], [x])
        (sa,) = P.SF_gens
        @test_throws ErrorException to_oscar(P, P.SR(1 // sa) * S.gens(P.SR)[1])
    end

    @testset "round trip" begin
        R, (a, b, x, y) = polynomial_ring(QQ, ["a", "b", "x", "y"])
        P = ParamRing(R, [a, b], [x, y])
        cases = [
            a * x + b * y,
            a^2 * x - b^2 * y + 1,
            3 * a * b * x^2 + x - 1,
            a + b,
            R(QQ(3, 2)),
            zero(R),
        ]
        @testset "f = $(repr(f))" for f in cases
            @test to_oscar(P, to_singular(P, f)) == f
        end
    end

    @testset "invalid variable splits throw ArgumentError" begin
        R, (a, x, y) = polynomial_ring(QQ, ["a", "x", "y"])
        _, (z,) = polynomial_ring(QQ, ["z"])
        @test_throws ArgumentError ParamRing(R, typeof(a)[], [a, x, y])
        @test_throws ArgumentError ParamRing(R, [a], [x])
        @test_throws ArgumentError ParamRing(R, [a, x], [x, y])
        @test_throws ArgumentError ParamRing(R, [a, z], [x, y])
        @test_throws ArgumentError grobcov(ideal(R, typeof(a)[]), [a], [x, y])
    end

end
