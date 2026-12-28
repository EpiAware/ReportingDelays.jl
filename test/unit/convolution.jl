@testitem "Reports sum the delays of each day's cases" begin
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
    @test Convolution(delay)(cases) ≈ want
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
    @inferred Convolution(delay)(ones(7))
    @inferred Convolution(LogNormal(1.0, 0.5); lags = 8)(ones(7))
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
        return sum(logpdf.(Poisson.(Convolution(delay)(cases)), Int.(seen)))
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

@testitem "Earlier days give the reports of earlier cases" begin
    using Dates
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 29)
    cases = [100.0 + 7t for t in 1:length(days)]
    delay = weekday_effect([0.2, 0.4, 0.4], [0, 0, 0, 0, 0, -1, -1]; days)
    whole = Convolution(delay)(cases)
    @test Convolution(delay)(cases; start = 15) ≈ whole[15:end]
    # The two groups are worked out one by one.
    groups = permutedims([cases reverse(cases)])
    both = @inferred Convolution(delay)(groups)
    @test both[1, :] ≈ whole
    @test both[2, :] ≈ Convolution(delay)(reverse(cases))
end

@testitem "Cases that do not match the days" begin
    using Dates
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 8)
    delay = weekday_effect([0.5, 0.5], zeros(7); days)
    @test_throws DimensionMismatch Convolution(delay)(ones(9))
    # Cases for the last days alone would be read as the first days.
    @test_throws "stop" Convolution(delay)(ones(5))
    @test_throws "stop" Convolution(delay)(ones(2, 5))
    @test_throws "stop" Convolution(delay)(ones(5); start = 3)
    @test Convolution(delay)(ones(5); stop = 5) ≈ [0.5, 1, 1, 1, 1]
    @test_throws "inside x, not as history" Convolution(delay)(
        ones(7); history = ones(2)
    )
end

@testitem "Convolution is ComposableRecurrences' own" begin
    using ComposableRecurrences: ComposableRecurrences
    using Dates
    @test ReportingDelays.Convolution === ComposableRecurrences.Convolution
    days = Date(2026, 3, 2):Day(1):Date(2026, 3, 8)
    delay = weekday_effect([0.5, 0.5], zeros(7); days)
    @test Convolution(delay) isa ComposableRecurrences.Convolution
end
