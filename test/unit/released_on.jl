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
        delay = released_on(base, released; days)
        want = zeros(length(days))
        for t in eachindex(days), d in eachindex(base)
            date = days[t] + Day(d - 1)
            while date <= last(days) && !is_release(date)
                date += Day(1)
            end
            date <= last(days) &&
                (want[(date - first(days)).value + 1] += base[d] * cases[t])
        end
        @test Convolution(delay)(cases) ≈ want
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
    delay = released_on(
        LogNormal(1.0, 0.5), Thursday; days, max_delay = 30
    )
    want = Convolution(delay)(fill(n, length(days)))
    @test all(abs.(published .- want) .<= 5 .* sqrt.(want))
end

@testitem "A release sums the reports since the last" setup = [Batches] begin
    using ComposableRecurrences: window_sums
    weekly = weekday_effect(base, [0, 0, 0, 0, 0, -1, -1]; days)
    ends = findall(dayofweek.(days) .== Thursday)
    published = Convolution(released_on(weekly, Thursday))(cases)
    @test published[ends] ≈ window_sums(Convolution(weekly)(cases), ends)
    @test sum(published) ≈ sum(published[ends])
end

@testitem "What is and is not published" setup = [Batches] begin
    # A day of the week goes on past the last day, so nothing is lost.
    delay = released_on(base, Thursday; days)
    @test all(≈(1), sum(delay.chances; dims = 1))
    # The same releases as dates, listed well past the last day.
    listed = first(days):Day(1):(last(days) + Day(20))
    thursdays = filter(date -> dayofweek(date) == Thursday, listed)
    same = released_on(base, thursdays; days)
    @test same.chances == delay.chances
    @test released_on(
        base, Date(2026, 1, 8):Day(7):Date(2026, 2, 26); days
    ).chances == delay.chances
    # A list that stops loses the reports made after its last date.
    short = released_on(base, releases; days)
    held = vec(sum(short.chances; dims = 1))
    for t in eachindex(days)
        in_time = (last(releases) - days[t]).value + 1
        @test held[t] ≈ sum(base[1:clamp(in_time, 0, 5)]; init = 0.0)
    end
end

@testitem "released_on errors and types" setup = [Batches] begin
    @test_throws "from 1, Monday" released_on(base, 8; days)
    @test_throws "such as Thursday" released_on(base, "Thu"; days)
    @test_throws "in order" released_on(
        base, reverse(releases); days
    )
    @test_throws "nothing comes out" released_on(
        base, [Date(2025, 1, 1)]; days
    )
    @inferred released_on(base, Thursday; days)
    @inferred released_on(base, releases; days)
end

@testitem "Any open days match a count by hand" setup = [Batches] begin
    later = last(days) + Day(12)
    holiday = Date(2026, 1, 19)
    shut = Date(2026, 1, 28)
    effects = weekday_effect(base, [0.1, 0, 0.2, 0, 0, -0.5, -1.0]; days)
    for is_open in (
            date -> dayofweek(date) <= 5 && date != holiday,
            date -> dayofweek(date) in (Monday, Wednesday, Friday),
            date -> dayofweek(date) <= 5 && date <= shut,
            date -> true,
        )
        open = filter(is_open, first(days):Day(1):later)
        delay = released_on(effects, open)
        want = zeros(length(base) + 12, length(days))
        for t in eachindex(days), d in eachindex(base)
            date = days[t] + Day(d - 1)
            while date <= later && !is_open(date)
                date += Day(1)
            end
            # What never finds an open day is lost.
            date <= later || continue
            want[(date - days[t]).value + 1, t] += effects.chances[d, t]
        end
        n = size(delay.chances, 1)
        @test delay.chances ≈ want[1:n, :]
        @test all(iszero, want[(n + 1):end, :])
        person = delay_on(delay, days[5])
        @test pdf.(person, 0:(n - 1)) ≈ want[1:n, 5]
    end
end
