@testsnippet Effects begin
    using Dates, Distributions
    using ModifiedDistributions: get_dist, thin

    days = Date(2026, 1, 5):Day(1):Date(2026, 2, 15)
    weekend = [0.0, 0.0, 0.0, 0.0, 0.0, -1.2, -0.7]
    base = [0.0, 0.35, 0.3, 0.2, 0.1, 0.05]

    # The chance that an event on `day` is reported after `d` days, one day at a
    # time from its definition, for a delay reported in full.
    function by_hand(p, effect, day)
        left, out = 1.0, zeros(length(p))
        for d in 0:(length(p) - 1)
            hazard = p[d + 1] / sum(p[(d + 1):end])
            if d < length(p) - 1 && 0 < hazard < 1
                odds = hazard / (1 - hazard) * exp(effect(day + Day(d)))
                hazard = odds / (1 + odds)
            end
            out[d + 1] = left * hazard
            left -= out[d + 1]
        end
        return out
    end
end

@testitem "Effects match the hazard worked out by hand" setup = [Effects] begin
    effect(date) = weekend[dayofweek(date)]
    delay = weekday_effect(base, weekend; days)
    for (t, day) in enumerate(days)
        @test delay.chances[:, t] ≈ by_hand(base, effect, day)
    end
    dates = first(days):Day(1):(last(days) + Day(5))
    from_function = report_date_effect(base, effect; days)
    from_vector = report_date_effect(base, effect.(dates); days)
    @test from_function.chances == delay.chances
    @test from_vector.chances == delay.chances
end

@testitem "Effects match simulated people" setup = [Effects] begin
    using StableRNGs
    # Each person is asked about once a day until they are reported.
    function days_to_report(rng, day)
        for d in 0:(length(base) - 2)
            left = sum(base[(d + 1):end])
            odds = base[d + 1] / (left - base[d + 1])
            odds *= exp(weekend[dayofweek(day + Day(d))])
            rand(rng) < odds / (1 + odds) && return d
        end
        return length(base) - 1
    end
    rng = StableRNG(1)
    n = 20_000
    some_days = days[1:7]
    reports = zeros(length(some_days))
    for (t, day) in enumerate(some_days), _ in 1:n
        s = t + days_to_report(rng, day)
        s <= length(some_days) && (reports[s] += 1)
    end
    delay = weekday_effect(base, weekend; days = some_days)
    want = Convolution(delay)(fill(n, length(some_days)))
    @test all(abs.(reports .- want) .<= 5 .* sqrt.(want))
end

@testitem "No effect leaves a delay as it was" setup = [Effects] begin
    using ComposableRecurrences: delay_lags
    for delay in (base, LogNormal(1.0, 0.5), Poisson(3.0))
        none = weekday_effect(delay, zeros(7); days)
        cases = 50.0 .+ (1:length(days))
        plain = delay isa Vector ? Convolution(delay) :
            Convolution(delay; lags = delay_lags(delay))
        @test Convolution(none)(cases) ≈ plain(cases)
    end
end

@testitem "What lies past the longest delay is lost" setup = [Effects] begin
    delay = weekday_effect(LogNormal(1.0, 0.5), weekend; days, max_delay = 20)
    @test size(delay.chances) == (21, length(days))
    # What lies past 20 days is lost, and the effects lose nothing more.
    whole = weekday_effect(LogNormal(1.0, 0.5), zeros(7); days, max_delay = 20)
    # A uniform time in the day of the event, by averaging over it.
    us = (0.5:9999.5) ./ 10_000
    F(x) = sum(u -> cdf(LogNormal(1.0, 0.5), x - u), us) / length(us)
    totals = sum(delay.chances; dims = 1)
    @test maximum(abs.(totals .- F(21))) < 1.0e-6
    want = [F(d + 1) - F(d) for d in 0:20]
    @test maximum(abs.(whole.chances[:, 1] .- want)) < 1.0e-6
end

@testitem "A share that is never reported is kept" setup = [Effects] begin
    delay = LogNormal(1.0, 0.5)
    all_reported = weekday_effect(delay, weekend; days, max_delay = 20)
    some = weekday_effect(thin(delay, 0.6), weekend; days, max_delay = 20)
    @test some.chances ≈ 0.6 .* all_reported.chances
    again = report_date_effect(some, _ -> 0.4)
    @test sum(again.chances; dims = 1) ≈ sum(some.chances; dims = 1)
    # The same for a delay given as a vector.
    whole = weekday_effect(base, weekend; days)
    part = weekday_effect(0.6 .* base, weekend; days)
    @test part.chances ≈ 0.6 .* whole.chances
end

@testitem "Effects add up in any order" setup = [Effects] begin
    holiday(date) = date == Date(2026, 1, 14) ? -2.0 : 0.0
    both(date) = holiday(date) + weekend[dayofweek(date)]
    one = report_date_effect(weekday_effect(base, weekend; days), holiday)
    two = weekday_effect(report_date_effect(base, holiday; days), weekend)
    @test one.chances ≈ two.chances
    @test one.chances ≈ report_date_effect(base, both; days).chances
end

@testitem "No reports on a date with an effect of -Inf" setup = [Effects] begin
    closed = Date(2026, 1, 14)
    delay = report_date_effect(
        [0.5, 0.3, 0.2], date -> date == closed ? -Inf : 0.0; days
    )
    s = findfirst(days .== closed)
    @test delay.chances[1, s] == 0
    @test delay.chances[2, s - 1] == 0
    # Cases two days before are on their last day, so they are still reported.
    @test delay.chances[3, s - 2] ≈ 0.2
end

@testitem "Errors say what to write" setup = [Effects] begin
    ln = LogNormal(1.0, 0.5)
    @test_throws "seven effects, Monday first" weekday_effect(
        ln, weekend[1:6]; days
    )
    @test_throws "max_delay >= 13" weekday_effect(
        ln, weekend; days, max_delay = 5
    )
    @test_throws "whole number of days" weekday_effect(
        ln, weekend; days, max_delay = 20.5
    )
    @test_throws "from 0" weekday_effect(ln, weekend; days, max_delay = -1)
    @test_throws "at most 1" weekday_effect([0.9, 0.3], weekend; days)
    @test_throws "leave out `max_delay = 9`" weekday_effect(
        base, weekend; days, max_delay = 9
    )
    @test_throws "none left out" weekday_effect(
        base, weekend; days = days[1:2:9]
    )
    @test_throws "holds no days" weekday_effect(base, weekend; days = Date[])
    @test_throws "dates of the cases" weekday_effect(base, weekend; days = 1:3)
    @test_throws "give an effect for each" report_date_effect(
        base, zeros(3); days
    )
    @test_throws "function of the date" report_date_effect(base, 0.3; days)
    @test_throws "no case on 2026-01-05 is reported" weekday_effect(
        thin(ln, 0.0), weekend; days
    )
    delay = weekday_effect(base, weekend; days)
    @test_throws "leave out `days`" weekday_effect(
        delay, weekend; days = days[2:end]
    )
end

@testitem "A delay by day from a matrix of chances" setup = [Effects] begin
    using ReportingDelays: DelayByDay
    built = weekday_effect(base, weekend; days)
    own = DelayByDay(days, built.chances)
    cases = 50.0 .+ (1:length(days))
    @test Convolution(own)(cases) == Convolution(built)(cases)
    @test weekday_effect(own, zeros(7)).chances ≈ built.chances
    @test sprint(show, own) ==
        "DelayByDay: 0 to 5 days, for cases from 2026-01-05 to 2026-02-15"
    @test_throws "a column for each day" DelayByDay(days, ones(2, 3))
    @test_throws "at most 1" DelayByDay(days, ones(2, length(days)))
    never = DelayByDay(days, zeros(2, length(days)))
    @test Convolution(never)(cases) == zeros(length(days))
    @test_throws "no case on 2026-01-05 is reported" weekday_effect(
        never, weekend
    )
    # One day among others is named.
    some = repeat(base, 1, length(days))
    some[:, 3] .= 0
    @test_throws "no case on 2026-01-07 is reported" weekday_effect(
        DelayByDay(days, some), weekend
    )
end

@testitem "A truncated delay fits any max_delay" setup = [Effects] begin
    # A value a sampler can try, with a quarter of the delay past 20 days.
    long = LogNormal(2.5, 0.8)
    @test_throws "max_delay" weekday_effect(
        long, weekend; days, max_delay = 20
    )
    delay = weekday_effect(
        truncated(long; upper = 20), weekend; days, max_delay = 20
    )
    @test size(delay.chances, 1) == 21
    @test all(≈(1), sum(delay.chances; dims = 1))
end

@testitem "report_dates are the dates an effect is needed for" setup = [Effects] begin
    using ReportingDelays: report_dates
    dates = report_dates(base; days)
    @test dates == first(days):Day(1):(last(days) + Day(5))
    from_table = report_date_effect(base, cos.(1:length(dates)); days)
    @test report_dates(from_table) == dates
    @test report_dates(LogNormal(1.0, 0.5); days, max_delay = 20) ==
        first(days):Day(1):(last(days) + Day(20))
end

@testitem "delay_on is the delay of one day" setup = [Effects] begin
    delay = weekday_effect(base, weekend; days)
    day = Date(2026, 1, 9)
    one = @inferred delay_on(delay, day)
    effect(date) = weekend[dayofweek(date)]
    @test pdf.(one, 0:5) ≈ by_hand(base, effect, day)
    # A share that is never reported stays lost, and the delay of those that are
    # is one call away.
    part = delay_on(weekday_effect(0.6 .* base, weekend; days), day)
    @test typeof(part) == typeof(one)
    @test pdf.(part, 0:5) ≈ 0.6 .* pdf.(one, 0:5)
    @test pdf.(get_dist(part), 0:5) ≈ pdf.(one, 0:5)
    @test logpdf(part, 6) == -Inf
    @test_throws "for cases from 2026-01-05" delay_on(delay, Date(2025, 1, 1))
    never = ReportingDelays.DelayByDay(days, zeros(2, length(days)))
    @test_throws "is reported" delay_on(never, day)
end

@testitem "A delay by day keeps its days and length" setup = [Effects] begin
    @test_throws "give the dates of the cases" weekday_effect(base, weekend)
    delay = weekday_effect(base, weekend; days)
    @test_throws "already has its longest" weekday_effect(
        delay, weekend; max_delay = 10
    )
end

@testitem "Patterns stack for a single day" setup = [Effects] begin
    day = Date(2026, 1, 9)
    one = day:Day(1):day
    weekly = weekday_effect(base, weekend; days = one)
    stacked = report_date_effect(weekly, _ -> 0.2)
    both = report_date_effect(
        base, date -> weekend[dayofweek(date)] + 0.2; days = one
    )
    @test size(stacked.chances) == (6, 1)
    @test stacked.chances ≈ both.chances
    @test size(changed_on(weekly, day => weekly).chances) == (6, 1)
    @test size(weekly_batch(weekly; released = Thursday).chances, 2) == 1
end

@testitem "A weekday effect repeats every week" setup = [Effects] begin
    effect(date) = weekend[dayofweek(date)]
    # From any day of the week, for less than a week and for many.
    for start in 0:6, n in (1, 3, 7, 8, 30)
        some = (first(days) + Day(start)) .+ Day.(0:(n - 1))
        weekly = weekday_effect(base, weekend; days = some)
        by_date = report_date_effect(base, effect; days = some)
        @test weekly.chances ≈ by_date.chances
    end
end
