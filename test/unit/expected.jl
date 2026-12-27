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

@testitem "expected takes a distribution or a vector" begin
    using CensoredDistributions, Distributions
    ln = LogNormal(1.0, 0.5)
    cut = double_interval_censored(ln, Uniform(0, 1); upper = 21, interval = 1)
    cases = collect(100.0:140.0)
    p = pdf.(Ref(cut), 0:20)
    @test expected(ln, cases; max_delay = 20) ≈ expected(p, cases)
    @test expected([0.5, 0.3, 0.2], [100, 100, 100, 0]) ≈ [50, 80, 100, 50]
end

@testitem "expected checks the number of days" begin
    using Dates
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 8)
    delay = weekday_effect([0.5, 0.5], zeros(7); days)
    @test_throws "got 3 days of cases" expected(delay, ones(3))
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
