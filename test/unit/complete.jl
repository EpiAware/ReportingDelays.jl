@testitem "complete keeps what is known" begin
    using Distributions, StableRNGs
    table = [5 7 4; 3 2 missing; 1 missing missing]
    laws = Poisson.([5.0 6.0 5.0; 3.0 3.0 3.0; 1.0 1.0 1.0])
    full = complete(StableRNG(1), laws, table)
    known = .!ismissing.(table)
    @test full[known] == table[known]
    @test full isa Matrix{Int}
    @test full == complete(StableRNG(1), laws, table)
    @test complete(laws, table)[known] == table[known]
    # A table with nothing missing is not changed.
    @test complete(laws, full) == full
end

@testitem "A nowcast holds the final counts" begin
    using Dates, Distributions, StableRNGs
    # The counts are more spread than a Poisson, which `complete` is told.
    rng = StableRNG(5)
    days = Date(2026, 1, 5):Day(1):Date(2026, 2, 8)
    today = last(days)
    delay = weekday_effect(
        [0.2, 0.3, 0.25, 0.15, 0.1], [0, 0, 0, 0, 0, -1, -1]; days
    )
    laws = map(delay.chances .* 60) do m
        NegativeBinomial(4.0, 4 / (4 + m))
    end
    held = map(1:400) do _
        final = [rand(rng, law) for law in laws]
        table = [
            days[t] + Day(d - 1) <= today ? final[d, t] : missing
                for d in axes(final, 1), t in axes(final, 2)
        ]
        draws = [
            vec(sum(complete(rng, laws, table); dims = 1)) for _ in 1:200
        ]
        late = (length(days) - 3):length(days)
        map(late) do t
            lower, upper = quantile(getindex.(draws, t), [0.05, 0.95])
            lower <= sum(final[:, t]) <= upper
        end
    end
    # Whole counts hold a little more than 90%.
    @test 0.88 <= mean(reduce(vcat, held)) <= 0.95
end

@testitem "complete errors and types" begin
    using Distributions, StableRNGs
    table = [1 missing; 2 3]
    @test_throws "Poisson.(expected)" complete([1.0 2.0; 3.0 4.0], table)
    @test_throws DimensionMismatch complete(Poisson.([1.0, 2.0]), table)
    @inferred complete(StableRNG(1), Poisson.(ones(2, 2)), table)
end
