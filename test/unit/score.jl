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

@testitem "Days with no reports leave the slope alone" setup = [
    DelayAlone,
] begin
    using ForwardDiff: ForwardDiff
    # One closed day in the middle, and the last day of the table.
    shut = (days[10], last(days))
    rows = [
        (day, day + Day(d)) for day in days for d in 0:4 if day + Day(d) ∉ shut
    ]
    table = reporting_table(
        first.(rows), last.(rows), [1 + i % 4 for i in eachindex(rows)];
        today, max_delay = 4, days
    )
    law(θ) = truncated(LogNormal(θ[1], exp(θ[2])); upper = 4)
    # Every way to write it: a plain number, and ones with a slope of `NaN`.
    closings = (
        θ -> -Inf, θ -> -Inf * one(θ[3]), θ -> θ[3] - Inf,
        θ -> log(0 * exp(θ[3])),
    )
    shut_by(closed) = θ -> report_date_effect(
        law(θ),
        date -> date in shut ? closed(θ) : θ[3] * (dayofweek(date) > 5);
        days, max_delay = 4
    )
    scores = (
        by -> logpdf(by, table),
        by -> logpdf(Poisson.(20 .* by.chances), table),
        by -> logpdf(NegativeBinomial.(5, 1 ./ (1 .+ 4 .* by.chances)), table),
        by -> logpdf(Binomial.(20, by.chances), table),
    )
    θ = [0.8, -0.6, -0.9]
    for score in scores
        plain = θ -> score(shut_by(closings[1])(θ))
        # Differences of the score itself, on both sides of each parameter.
        want = map(eachindex(θ)) do i
            h = 1.0e-5 .* (eachindex(θ) .== i)
            (plain(θ .+ h) - plain(θ .- h)) / 2.0e-5
        end
        for closed in closings
            by = shut_by(closed)
            @test score(by(θ)) ≈ plain(θ)
            slope = ForwardDiff.gradient(θ -> score(by(θ)), θ)
            @test slope ≈ want rtol = 1.0e-5
        end
    end
    # A report on a closed day is still impossible.
    seen = reporting_table([days[10]], [days[10]]; today, max_delay = 4, days)
    for score in (
            by -> logpdf(by, seen), by -> logpdf(Poisson.(by.chances), seen),
            by -> logpdf(Binomial.(20, by.chances), seen),
        )
        @test score(shut_by(closings[1])(θ)) == -Inf
    end
end

@testitem "A count of zero scores as its distribution says" begin
    using Dates, Distributions
    day = Date(2026, 1, 5)
    table = reporting_table(
        Date[], Date[]; today = day, max_delay = 0, days = day:Day(1):day
    )
    for law in (
            Poisson(0.0), Poisson(2.5), Poisson(3), Binomial(4, 0.0),
            Binomial(4, 0.3), Binomial(4, 1.0), Binomial(0, 1.0),
            Binomial(0, 0.0), Geometric(0.3),
        )
        @test logpdf(fill(law, 1, 1), table) ≈ logpdf(law, 0) atol = 1.0e-12
    end
end

@testitem "Amounts score as counts do" setup = [DelayAlone] begin
    # Amounts that are whole numbers score as the counts do.
    counts = reporting_table(cases, reports; today, max_delay = 4, days)
    amounts = reporting_table(
        cases, reports, ones(length(cases)); today, max_delay = 4, days
    )
    @test logpdf(delay, amounts) ≈ logpdf(delay, counts)
    # Others are worked out from the formula, here for one day.
    day = days[1]
    table = reporting_table(
        fill(day, 3), day .+ Day.(0:2), [1.5, 0.0, 2.25];
        today = day + Day(3), max_delay = 4, days = day:Day(1):day
    )
    using Distributions: loggamma
    p = delay.chances[1:4, 1] ./ sum(delay.chances[1:4, 1])
    want = loggamma(4.75) - loggamma(2.5) - loggamma(3.25) +
        1.5 * log(p[1]) + 2.25 * log(p[3])
    one_day = ReportingDelays.DelayByDay(day:Day(1):day, delay.chances[:, 1:1])
    @test logpdf(one_day, table) ≈ want
    @inferred logpdf(delay, amounts)
    @inferred logpdf(Normal.(ones(5, length(days))), amounts)
end
