@testitem "expected sums the delays of each day's events" begin
    using Dates
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 29)
    p = [0.2, 0.4, 0.3, 0.1]
    delay = weekday_effect(p, [0.1, 0, 0, 0, -0.2, -1, -2]; days)
    cases = [100.0 + 7t for t in 1:length(days)]
    want = zeros(length(days))
    for t in eachindex(days), d in 0:3
        t + d <= length(days) || continue
        want[t + d] += delay.chances[d + 1, t] * cases[t]
    end
    @test expected(delay, cases) ≈ want
end

@testitem "expected is the Convolution of the same delay" begin
    using ComposableRecurrences: Convolution
    using Distributions
    using ModifiedDistributions: thin
    cases = collect(100.0:140.0)
    for delay in (LogNormal(1.0, 0.5), Poisson(3.0), thin(Gamma(2.0, 1.0), 0.6))
        @test expected(delay, cases; max_delay = 20) ==
            Convolution(delay; lags = 21)(cases)
    end
    p = [0.5, 0.3, 0.1]
    @test expected(p, cases) == Convolution(p)(cases)
    @test expected([0.5, 0.3, 0.2], [100, 100, 100, 0]) ≈ [50, 80, 100, 50]
end

@testitem "expected checks the number of days" begin
    using Dates
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 8)
    delay = weekday_effect([0.5, 0.5], zeros(7); days)
    @test_throws "give the 4 days of cases before these" expected(
        delay, ones(3)
    )
    @test_throws "no delay from 2026-02-28 to 2026-03-01" expected(
        delay, ones(7); history = ones(2)
    )
    @test_throws "`days = 2026-02-28:Day(1):2026-03-08`" expected(
        delay, ones(9)
    )
end

@testitem "The operator shares the delay's matrix" begin
    using ComposableRecurrences: Convolution
    using Dates
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 8)
    delay = weekday_effect([0.5, 0.5], zeros(7); days)
    @test Convolution(delay).kernel.x === delay.chances
end

@testitem "Results are type stable" begin
    using Dates, Distributions
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 8)
    delay = @inferred weekday_effect(LogNormal(1.0, 0.5), zeros(7); days)
    @inferred report_date_effect(delay, _ -> 0.0)
    @inferred expected(delay, ones(7))
    @inferred expected(LogNormal(1.0, 0.5), ones(7))
end

@testitem "Gradients at zero, in a fresh process with non-const globals" begin
    # A model written at the REPL, where every input is a non-const global.
    code = """
    using ReportingDelays, Dates, Distributions, ForwardDiff
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 15)
    cases = fill(100.0, 14)
    seen = fill(90.0, 14)
    function loglik(θ)
        week = [0, 0, 0, 0, 0, θ[3], θ[4]]
        delay = weekday_effect(
            LogNormal(θ[1], exp(θ[2])), week; days, max_delay = 25
        )
        return sum(logpdf.(Poisson.(expected(delay, cases)), Int.(seen)))
    end
    g = ForwardDiff.gradient(loglik, [1.0, -0.7, 0.0, 0.0])
    h = 1.0e-5
    fd = map(1:4) do i
        up, down = [1.0, -0.7, 0.0, 0.0], [1.0, -0.7, 0.0, 0.0]
        up[i] += h
        down[i] -= h
        (loglik(up) - loglik(down)) / 2h
    end
    exit(maximum(abs.(g .- fd) ./ max.(abs.(fd), 1)) < 1.0e-4 ? 0 : 1)
    """
    project = Base.active_project()
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $code`
    @test success(pipeline(cmd; stderr))
end

@testitem "history gives the reports of earlier cases" begin
    using Dates, Distributions
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 29)
    cases = [100.0 + 7t for t in 1:length(days)]
    for delay in (
            [0.2, 0.4, 0.3, 0.1], LogNormal(1.0, 0.5),
            weekday_effect([0.2, 0.4, 0.4], [0, 0, 0, 0, 0, -1, -1]; days),
        )
        whole = expected(delay, cases)
        later = expected(delay, cases[15:end]; history = cases[1:14])
        @test later ≈ whole[15:end]
    end
    # Steady cases give steady reports from the first day.
    steady = expected([0.5, 0.5], fill(10.0, 5); history = [10.0])
    @test steady ≈ fill(10.0, 5)
end

@testitem "expected takes a row of cases for each group" begin
    using Dates
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 15)
    young = [100.0 + 7t for t in 1:length(days)]
    old = [50.0 + 2t^2 for t in 1:length(days)]
    both = permutedims([young old])
    delay = weekday_effect([0.2, 0.4, 0.4], [0, 0, 0, 0, 0, -1, -1]; days)
    for d in (delay, [0.2, 0.4, 0.4])
        got = @inferred expected(d, both)
        @test got ≈ permutedims([expected(d, young) expected(d, old)])
        later = expected(d, both[:, 6:end]; history = both[:, 1:5])
        @test later ≈ got[:, 6:end]
    end
    @test_throws "2 days of cases" expected(delay, both')
    @test_throws "and 3 of history" expected(delay, young; history = ones(3))
    @test_throws "has the form of `cases`" expected(
        [0.5, 0.5], both; history = ones(3)
    )
end
