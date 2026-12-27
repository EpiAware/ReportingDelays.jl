@testsnippet Changes begin
    using Dates, Distributions
    days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)
    slow = [0.1, 0.2, 0.3, 0.25, 0.15]
    fast = [0.6, 0.4]
    change = Date(2026, 1, 15)
    cases = [100.0 + 3t for t in 1:length(days)]
end

@testitem "A change goes by the day of the event" setup = [Changes] begin
    delay = changed_on(slow, change => fast; days)
    want = zeros(length(days))
    for t in eachindex(days)
        p = days[t] < change ? slow : fast
        for d in eachindex(p)
            t + d - 1 <= length(days) && (want[t + d - 1] += p[d] * cases[t])
        end
    end
    @test expected(delay, cases) ≈ want
end

@testitem "A change matches simulated people" setup = [Changes] begin
    using StableRNGs
    rng = StableRNG(2)
    n = 20_000
    reports = zeros(length(days))
    for t in eachindex(days), _ in 1:n
        # A uniform time in the day of the event, then a whole number of days.
        mu = days[t] < change ? 1.2 : 0.4
        s = t + floor(Int, rand(rng) + rand(rng, LogNormal(mu, 0.5)))
        s <= length(days) && (reports[s] += 1)
    end
    delay = changed_on(
        LogNormal(1.2, 0.5), change => LogNormal(0.4, 0.5);
        days, max_delay = 40
    )
    want = expected(delay, fill(n, length(days)))
    @test all(abs.(reports .- want) .<= 5 .* sqrt.(want) .+ 1)
end

@testitem "A change agrees with TimeVarying's change points" setup = [Changes] begin
    using ComposableRecurrences: Convolution, Primary, TimeVarying
    later = Date(2026, 1, 22)
    delay = changed_on(slow, change => fast, later => slow; days)
    points = [
        1 => slow, findfirst(days .== change) => fast,
        findfirst(days .== later) => slow,
    ]
    direct = Convolution(TimeVarying(points, Primary()))(cases)
    @test expected(delay, cases) ≈ direct
end

@testitem "Changes stack with effects in either order" setup = [Changes] begin
    week = [0.0, 0.0, 0.0, 0.0, 0.0, -1.0, -0.5]
    # The delays are the same length, so nothing can be put off past the end of
    # one and not the other.
    other = reverse(slow)
    after = weekday_effect(changed_on(slow, change => other; days), week)
    before = changed_on(
        weekday_effect(slow, week; days),
        change => weekday_effect(other, week; days); days
    )
    @test after.chances ≈ before.chances
end

@testitem "Changes outside the days" setup = [Changes] begin
    early = changed_on(slow, Date(2025, 12, 1) => fast; days)
    late = changed_on(slow, Date(2026, 6, 1) => fast; days)
    @test expected(early, cases) ≈ expected(fast, cases)
    @test expected(late, cases) ≈ expected(slow, cases)
end

@testitem "changed_on errors, printing and types" setup = [Changes] begin
    @test_throws "date => delay" changed_on(slow, change, fast; days)
    @test_throws "date => delay" changed_on(slow; days)
    @test_throws "in date order" changed_on(
        slow, change => fast, change => slow; days
    )
    delay = @inferred changed_on(
        slow, change => LogNormal(0.4, 0.5); days, max_delay = 20
    )
    @test size(delay.chances, 1) == 21
    @test sprint(show, delay) ==
        "changed_on([0.1, 0.2, 0.3, 0.25, 0.15], " *
        "2026-01-15 => LogNormal(0.4, 0.5); " *
        "days = 2026-01-05:Day(1):2026-02-01)"
end
