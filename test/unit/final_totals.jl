@testitem "Final totals add up a completed table" begin
    using Distributions, StableRNGs
    table = [5 7 4; 3 2 missing; 1 missing missing]
    means = [5.0 6.0 5.0; 3.0 3.0 3.0; 1.0 1.0 1.0]
    laws = Poisson.(means)
    by_hand(rng, laws) = vec(sum(complete(rng, laws, table); dims = 1))
    @test final_totals(StableRNG(1), laws, table) ==
        by_hand(StableRNG(1), laws)
    @test final_totals(laws, table)[1] == 9
    # Many draws, one after the other from the same generator.
    many = [Poisson.(m .* means) for m in (0.5, 1.0, 2.0, 40.0)]
    rng = StableRNG(2)
    want = reduce(hcat, [by_hand(rng, laws) for laws in many])
    @test final_totals(StableRNG(2), many, table) == want
    @test size(final_totals(many[1:0], table)) == (3, 0)
    # Iterations by chains, one chain after the other.
    @test final_totals(StableRNG(2), reshape(many, 2, 2), table) == want
    # The mean of the total is what is known and what is expected.
    draws = final_totals(StableRNG(3), fill(laws, 20_000), table)
    @test vec(mean(draws; dims = 2)) ≈ [9, 9 + 1, 4 + 3 + 1] rtol = 0.02
end

@testitem "A day with no distributions has no total" begin
    using Distributions, StableRNGs
    table = [5 7 4; 3 2 missing; 1 missing missing]
    laws = Matrix{Union{Missing, Poisson{Float64}}}(Poisson.(ones(3, 3)))
    laws[:, 3] .= missing
    totals = final_totals(StableRNG(1), laws, table)
    @test totals[1] == 9
    @test totals[2] >= 9
    @test ismissing(totals[3])
    # The days that are left are drawn as they would be on their own.
    @test totals[1:2] ==
        final_totals(StableRNG(1), Poisson.(ones(3, 2)), table[:, 1:2])
    # One `missing` is enough.
    laws[:, 3] .= Poisson.(ones(3))
    laws[1, 3] = missing
    @test ismissing(final_totals(laws, table)[3])
    draws = final_totals([laws, laws], table)
    @test all(ismissing, draws[3, :])
    @test !any(ismissing, draws[1:2, :])
    @test all(ismissing, final_totals(fill(missing, 3, 3), table))
end

@testitem "final_totals errors and types" begin
    using Dates, Distributions, StableRNGs
    day = Date(2026, 1, 5)
    table = reporting_table(
        [day, day + Day(1)], [day, day + Day(1)];
        today = day + Day(1), max_delay = 1
    )
    laws = Poisson.(ones(2, 2))
    some = Matrix{Union{Missing, eltype(laws)}}(laws)
    @test (@inferred final_totals(laws, table)) isa Vector{Int}
    @test (@inferred final_totals([laws, laws], table)) isa Matrix{Int}
    @test (@inferred final_totals(some, table)) isa Vector{Union{Missing, Int}}
    @test (@inferred final_totals([some], table)) isa
        Matrix{Union{Missing, Int}}
    # Laws of several kinds, and amounts that are not whole numbers.
    mixed = [Poisson(1.0) Geometric(0.5); Poisson(1.0) Geometric(0.5)]
    @test final_totals(mixed, table) isa Vector{Int}
    @test final_totals(Gamma.(ones(2, 2)), table) isa Vector{Float64}
    @test_throws "Poisson.(expected)" final_totals(ones(2, 2), table)
    @test_throws "Poisson.(expected)" final_totals([ones(2, 2)], table)
    @test_throws DimensionMismatch final_totals(Poisson.(ones(3, 2)), table)
    @test_throws DimensionMismatch final_totals([laws, laws[1:1, :]], table)
end
