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

@testsnippet DelayAlone begin
    using Dates, Distributions, StableRNGs
    days = Date(2026, 1, 5):Day(1):Date(2026, 2, 8)
    base = [0.2, 0.3, 0.25, 0.15, 0.1]
    weekend = [0, 0, 0, 0, 0, -1.2, -0.7]
    delay = weekday_effect(base, weekend; days)
    rng = StableRNG(7)
    cases = [day for day in days for _ in 1:rand(rng, 0:12)]
    reports = [
        day + Day(rand(rng, delay_on(delay, day))) for day in cases
    ]
    today = last(days)
end

@testitem "A delay alone scores as a multinomial" setup = [DelayAlone] begin
    for max_delay in (2, 4, 6), now in (today, today - Day(6))
        table = reporting_table(cases, reports; today = now, max_delay, days)
        want = 0.0
        for t in eachindex(days)
            k = min(max_delay, (now - days[t]).value)
            k >= 0 || continue
            n = [table[d + 1, t] for d in 0:k]
            p = [d < 5 ? delay.chances[d + 1, t] : 0.0 for d in 0:k]
            want += logpdf(Multinomial(sum(n), p ./ sum(p)), n)
        end
        @test logpdf(delay, table) ≈ want
    end
    # The share ever reported cancels, as each day's total is known.
    table = reporting_table(cases, reports; today, max_delay = 4, days)
    @test logpdf(thin(delay, 0.3), table) ≈ logpdf(delay, table)
end

@testitem "A delay alone is found from the table" setup = [DelayAlone] begin
    # Many people, so the best effect lies close to the one they were made with.
    people = [day for day in days for _ in 1:400]
    seen = [day + Day(rand(rng, delay_on(delay, day))) for day in people]
    table = reporting_table(people, seen; today, max_delay = 4, days)
    score(w) = logpdf(
        weekday_effect(base, [0, 0, 0, 0, 0, w, -0.7]; days), table
    )
    grid = -2.0:0.05:-0.4
    @test abs(grid[argmax(score.(grid))] + 1.2) <= 0.15
end

@testitem "Delays that cannot be" setup = [DelayAlone] begin
    using ForwardDiff: ForwardDiff
    first_days = days[1:3]
    known = last(first_days)
    c = [first_days[1], first_days[1], first_days[3]]
    r = [first_days[1], first_days[2], first_days[3]]
    table = reporting_table(c, r; today = known, max_delay = 2)
    by(chances) = ReportingDelays.DelayByDay(first_days, repeat(chances, 1, 3))
    # Reports at a delay with no chance, with and without some elsewhere.
    @test logpdf(by([0.6, 0.0, 0.4]), table) == -Inf
    @test logpdf(by([0.0, 0.5, 0.5]), table) == -Inf
    # No share at all by now, and then on a day with no reports.
    @test logpdf(by([0.0, 0.0, 1.0]), table) == -Inf
    none = reporting_table(
        Date[], Date[]; today = known, max_delay = 2, days = first_days
    )
    @test logpdf(by([0.0, 0.0, 1.0]), none) == 0
    gradient(q) = ForwardDiff.gradient(q) do q
        logpdf(by([q[1], q[2], 1 - q[1] - q[2]]), table)
    end
    @test all(isfinite, gradient([0.6, 0.0]))
    @test all(isfinite, gradient([0.0, 0.0]))
    # A delay far too long does not stop a sampler.
    long = weekday_effect(
        truncated(LogNormal(6.0, 0.05); upper = 14), weekend;
        days, max_delay = 14
    )
    whole = reporting_table(cases, reports; today, max_delay = 14, days)
    @test logpdf(long, whole) == -Inf
end

@testitem "A delay alone, errors and types" setup = [DelayAlone] begin
    table = reporting_table(cases, reports; today, max_delay = 4, days)
    @test_throws "the same `days`" logpdf(
        weekday_effect(base, weekend; days = days[1:9]), table
    )
    @inferred logpdf(delay, table)
end
