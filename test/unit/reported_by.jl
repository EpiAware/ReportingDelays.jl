@testsnippet Snapshots begin
    using Dates, Distributions
    days = Date(2026, 1, 5):Day(1):Date(2026, 2, 8)
    base = [0.4, 0.3, 0.15, 0.1]
    weekend = [0, 0, 0, 0, 0, -1.2, -0.7]
end

@testitem "Shares match a sum by hand" setup = [Snapshots] begin
    weekly = weekday_effect(base, weekend; days)
    snapshots = (
        last(days), days[20], days[2], first(days), first(days) - Day(3),
    )
    for date in snapshots
        by_hand(chance) = [
            sum(chance(d, t) for d in 0:3 if day + Day(d) <= date; init = 0.0)
                for (t, day) in enumerate(days)
        ]
        @test reported_by(base, date; days) ≈ by_hand((d, t) -> base[d + 1])
        @test reported_by(weekly, date) ≈
            by_hand((d, t) -> weekly.chances[d + 1, t])
    end
    # Fewer days than the delay.
    @test reported_by(base, days[2]; days = days[1:2]) ≈ [0.7, 0.4]
    # Those never reported are left out.
    @test reported_by(base, last(days); days)[1] ≈ sum(base)
end

@testitem "Snapshots of a series match simulated people" setup = [
    Snapshots,
] begin
    using StableRNGs
    rng = StableRNG(4)
    n = 20_000
    snapshots = (days[15], days[22], days[29], last(days))
    seen = zeros(length(days), length(snapshots))
    for t in eachindex(days), _ in 1:n
        # A case at any time in its day.
        wait = floor(Int, rand(rng) + rand(rng, LogNormal(1.0, 0.5)))
        report = days[t] + Day(wait)
        for (k, date) in enumerate(snapshots)
            seen[t, k] += report <= date
        end
    end
    for (k, date) in enumerate(snapshots)
        share = reported_by(LogNormal(1.0, 0.5), date; days, max_delay = 30)
        error = sqrt.(n .* share .* (1 .- min.(share, 1)))
        @test all(abs.(seen[:, k] .- n .* share) .<= 5 .* error .+ 0.1)
        # The start of the day would give another share.
        late = findlast(<=(date), days)
        @test !isapprox(share[late], cdf(LogNormal(1.0, 0.5), 1); rtol = 0.1)
    end
end

@testitem "Other patterns count towards the share" setup = [Snapshots] begin
    date = Date(2026, 1, 24)
    weekly = weekday_effect(base, weekend; days)
    @test reported_by(thin(weekly, 0.6), date) ≈
        0.6 .* reported_by(weekly, date)
    # Nothing new comes out between two Thursdays.
    released = released_on(weekly, Thursday)
    @test reported_by(released, date) ≈
        reported_by(released, Date(2026, 1, 22))
    # The cases reported so far are the reports made so far.
    cases = [100.0 + 3t for t in eachindex(days)]
    @test sum(cases .* reported_by(weekly, date)) ≈
        sum(Convolution(weekly)(cases)[days .<= date])
end

@testitem "reported_by errors and types" setup = [Snapshots] begin
    weekly = weekday_effect(base, weekend; days)
    @test_throws "days` that run to it" reported_by(
        weekly, last(days) + Day(1)
    )
    @test_throws "give the dates of the cases" reported_by(base, last(days))
    @test_throws "such as `Date(2026, 2, 1)`" reported_by(base, 20; days)
    @inferred reported_by(base, last(days); days)
    @inferred reported_by(weekly, last(days))
    @inferred reported_by(LogNormal(1.0, 0.5), last(days); days)
end

@testitem "Many dates are a column each" setup = [Snapshots] begin
    weekly = weekday_effect(base, weekend; days)
    # Out of order, one of them twice, and one before every case.
    dates = [days[20], days[3], last(days), days[20], first(days) - Day(2)]
    for (shares, one) in (
            (reported_by(weekly, dates), date -> reported_by(weekly, date)),
            (
                reported_by(base, dates; days),
                date -> reported_by(base, date; days),
            ),
            (
                reported_by(LogNormal(1.0, 0.5), dates; days),
                date -> reported_by(LogNormal(1.0, 0.5), date; days),
            ),
        )
        @test size(shares) == (length(days), length(dates))
        for (k, date) in enumerate(dates)
            @test shares[:, k] ≈ one(date)
        end
        @test shares[:, 1] == shares[:, 4]
    end
    # Fewer days than the delay, and no dates.
    @test reported_by(base, days[1:2]; days = days[1:2]) ≈ [0.4 0.7; 0.0 0.4]
    @test size(reported_by(weekly, Date[])) == (length(days), 0)
    @test_throws "days` that run to it" reported_by(
        weekly, [days[1], last(days) + Day(1)]
    )
    @inferred reported_by(weekly, dates)
    @inferred reported_by(base, dates; days)
end

@testitem "Pairs of days and dates are a share each" setup = [
    Snapshots,
] begin
    using StableRNGs
    rng = StableRNG(11)
    weekly = weekday_effect(base, weekend; days)
    # In no order, some twice, some dates before the cases and some after the
    # last of the days.
    case_days = rand(rng, days, 300)
    dates = case_days .+ Day.(rand(rng, -2:6, 300))
    @test any(>(last(days)), dates)
    by_hand(chance) = [
        sum(chance(d, t) for d in 0:3 if day + Day(d) <= date; init = 0.0)
            for (day, t, date) in zip(
                case_days, indexin(case_days, days), dates
            )
    ]
    @test reported_by(weekly, case_days, dates) ≈
        by_hand((d, t) -> weekly.chances[d + 1, t])
    @test reported_by(base, case_days, dates; days) ≈
        by_hand((d, t) -> base[d + 1])
    # Every pair in a table, one after the other.
    table = reported_by(weekly, days)
    pairs = vec(collect(Iterators.product(days, days)))
    @test reported_by(weekly, first.(pairs), last.(pairs)) == vec(table)
    @test reported_by(LogNormal(1.0, 0.5), first.(pairs), last.(pairs); days) ==
        vec(reported_by(LogNormal(1.0, 0.5), days; days))
    @test isempty(reported_by(weekly, Date[], Date[]))
    @inferred reported_by(weekly, case_days, dates)
    @inferred reported_by(base, case_days, dates; days)
end

@testitem "Errors for pairs of days and dates" setup = [Snapshots] begin
    weekly = weekday_effect(base, weekend; days)
    @test_throws "got 2 case days and 1 dates" reported_by(
        weekly, days[1:2], days[1:1]
    )
    for outside in (first(days) - Day(1), last(days) + Day(1))
        @test_throws "this delay is for cases from" reported_by(
            weekly, [days[1], outside], days[1:2]
        )
        @test_throws "this delay is for cases from" reported_by(
            base, [days[1], outside], days[1:2]; days
        )
    end
    @test_throws "two vectors of dates" reported_by(
        weekly, days[1], days[1:2]
    )
    @test_throws "give the dates of the cases" reported_by(
        base, days[1:2], days[1:2]
    )
end
