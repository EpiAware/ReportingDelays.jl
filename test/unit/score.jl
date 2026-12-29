@testitem "The score is the sum over known counts" begin
    using Dates, Distributions, StableRNGs
    rng = StableRNG(6)
    days = Date(2026, 1, 5):Day(1):Date(2026, 1, 25)
    cases = [day for day in days for _ in 1:9]
    reports = cases .+ Day.(rand(rng, 0:6, length(cases)))
    table = reporting_table(cases, reports; today = last(days), max_delay = 5)
    means = 1 .+ rand(rng, size(table)...)
    for law in (Poisson, m -> NegativeBinomial(3.0, 3 / (3 + m)))
        want = sum(CartesianIndices(table)) do I
            known = table.days[I[2]] + Day(I[1] - 1) <= table.today
            known ? logpdf(law(means[I]), table[I]) : 0.0
        end
        @test logpdf(law.(means), table) ≈ want
    end
    # A count its distribution cannot give, and a table with nothing known.
    @test logpdf(Poisson.(zero(means)), table) == -Inf
    late = reporting_table(
        cases, reports; today = last(days), max_delay = 5,
        days = (last(days) + Day(1)):Day(1):(last(days) + Day(3))
    )
    @test logpdf(Poisson.(ones(6, 3)), late) == 0
    @inferred logpdf(Poisson.(means), table)
    @test_throws "Poisson.(expected)" logpdf(means, table)
    @test_throws DimensionMismatch logpdf(Poisson.(means[1:2, :]), table)
end
