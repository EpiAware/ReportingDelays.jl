@testsnippet Batches begin
    using Dates, Distributions
    days = Date(2026, 1, 5):Day(1):Date(2026, 2, 8)
    base = [0.2, 0.3, 0.25, 0.15, 0.1]
    cases = [100.0 + 3t for t in 1:length(days)]
    releases = [Date(2026, 1, 8), Date(2026, 1, 15), Date(2026, 1, 30)]
end

@testitem "Reports wait for the next release" setup = [Batches] begin
    for released in (Thursday, Monday, releases)
        is_release(date) = released isa Integer ?
            dayofweek(date) == released : date in released
        delay = weekly_batch(base; released, days)
        want = zeros(length(days))
        for t in eachindex(days), d in eachindex(base)
            date = days[t] + Day(d - 1)
            while date <= last(days) && !is_release(date)
                date += Day(1)
            end
            date <= last(days) &&
                (want[(date - first(days)).value + 1] += base[d] * cases[t])
        end
        @test expected(delay, cases) ≈ want
    end
end

@testitem "Weekly releases match simulated people" setup = [Batches] begin
    using StableRNGs
    rng = StableRNG(3)
    n = 20_000
    published = zeros(length(days))
    for t in eachindex(days), _ in 1:n
        s = t + floor(Int, rand(rng) + rand(rng, LogNormal(1.0, 0.5)))
        # The first day is a Monday, so Thursdays are days 4, 11, 18, ...
        s += mod(4 - s, 7)
        s <= length(days) && (published[s] += 1)
    end
    delay = weekly_batch(
        LogNormal(1.0, 0.5); released = Thursday, days, max_delay = 30
    )
    want = expected(delay, fill(n, length(days)))
    @test all(abs.(published .- want) .<= 5 .* sqrt.(want))
end

@testitem "A release sums the reports since the last" setup = [Batches] begin
    using ComposableRecurrences: window_sums
    weekly = weekday_effect(base, [0, 0, 0, 0, 0, -1, -1]; days)
    ends = findall(dayofweek.(days) .== Thursday)
    published = expected(weekly_batch(weekly; released = Thursday), cases)
    @test published[ends] ≈ window_sums(expected(weekly, cases), ends)
    @test sum(published) ≈ sum(published[ends])
end

@testitem "What is and is not published" setup = [Batches] begin
    # A day of the week goes on past the last day, so nothing is lost.
    delay = weekly_batch(base; released = Thursday, days)
    @test all(≈(1), sum(delay.chances; dims = 1))
    # The same releases as dates, listed well past the last day.
    listed = first(days):Day(1):(last(days) + Day(20))
    thursdays = filter(date -> dayofweek(date) == Thursday, listed)
    same = weekly_batch(base; released = thursdays, days)
    @test same.chances == delay.chances
    @test weekly_batch(
        base; released = Date(2026, 1, 8):Day(7):Date(2026, 2, 26), days
    ).chances == delay.chances
    # A list that stops loses the reports made after its last date.
    short = weekly_batch(base; released = releases, days)
    held = vec(sum(short.chances; dims = 1))
    for t in eachindex(days)
        in_time = (last(releases) - days[t]).value + 1
        @test held[t] ≈ sum(base[1:clamp(in_time, 0, 5)]; init = 0.0)
    end
end

@testitem "weekly_batch errors, printing and types" setup = [Batches] begin
    @test_throws "from 1, Monday" weekly_batch(base; released = 8, days)
    @test_throws "such as Thursday" weekly_batch(base; released = "Thu", days)
    @test_throws "in order" weekly_batch(
        base; released = reverse(releases), days
    )
    @test_throws "nothing is published" weekly_batch(
        base; released = [Date(2025, 1, 1)], days
    )
    delay = @inferred weekly_batch(base; released = Thursday, days)
    @inferred weekly_batch(base; released = releases, days)
    @test sprint(show, delay) ==
        "weekly_batch([0.2, 0.3, 0.25, 0.15, 0.1]; released = Thursday, " *
        "days = 2026-01-05:Day(1):2026-02-08)"
    listed = weekly_batch(base; released = releases, days)
    @test occursin(
        "released = [2026-01-08, 2026-01-15, 2026-01-30]", sprint(show, listed)
    )
end
