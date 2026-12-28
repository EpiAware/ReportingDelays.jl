@testsnippet Shares begin
    using Dates, Distributions
    days = Date(2026, 1, 5):Day(1):Date(2026, 1, 25)
    base = [0.2, 0.3, 0.25, 0.15, 0.1]
    weekend = [0.0, 0.0, 0.0, 0.0, 0.0, -1.2, -0.7]
    delay = weekday_effect(base, weekend; days)
    cases = [100.0 + 3t for t in 1:length(days)]
    shares = [0.4 + 0.02t for t in 1:length(days)]
end

@testitem "A share is taken by the day of the case" setup = [Shares] begin
    @test thin(delay, 0.6).chances ≈ 0.6 .* delay.chances
    @test Convolution(thin(delay, 0.6))(cases) ≈
        Convolution(delay)(0.6 .* cases)
    @test Convolution(thin(delay, shares))(cases) ≈
        Convolution(delay)(shares .* cases)
    @test thin(thin(delay, 0.6), 0.5).chances ≈ thin(delay, 0.3).chances
    @test pdf.(delay_on(thin(delay, shares), days[4]), 0:4) ≈
        shares[4] .* pdf.(delay_on(delay, days[4]), 0:4)
end

@testitem "A share and effects go in either order" setup = [Shares] begin
    shared = thin(weekday_effect(base, zeros(7); days), shares)
    @test weekday_effect(shared, weekend).chances ≈
        thin(delay, shares).chances
    before = weekday_effect(thin(LogNormal(1.0, 0.5), 0.6), weekend; days)
    after = thin(weekday_effect(LogNormal(1.0, 0.5), weekend; days), 0.6)
    @test before.chances ≈ after.chances
    # A share of zero goes last.
    none = [t == 3 ? 0.0 : 0.6 for t in eachindex(days)]
    @test Convolution(thin(delay, none))(cases) ≈
        Convolution(delay)(none .* cases)
    @test_throws "no case on 2026-01-07" weekday_effect(
        thin(delay, none), weekend
    )
end

@testitem "thin errors, types and owner" setup = [Shares] begin
    using ModifiedDistributions: ModifiedDistributions
    @test ReportingDelays.thin === ModifiedDistributions.thin
    @test_throws "from 0 to 1; got 1.2" thin(delay, 1.2)
    @test_throws "from 0 to 1; got -0.1" thin(delay, [-0.1; shares[2:end]])
    @test_throws "one for each of the 21 days" thin(delay, [0.5, 0.6])
    @test_throws "share.(delay.days)" thin(delay, _ -> 0.5)
    @test_throws "a number from 0 to 1" thin(delay, "half")
    @inferred thin(delay, 0.6)
    @inferred thin(delay, shares)
end

@testitem "Values at a limit keep their gradient" setup = [Shares] begin
    using ForwardDiff: ForwardDiff
    total(delay) = sum(Convolution(delay)(cases))
    # The exact share is a limit, and so is a chance of zero.
    for s in (0.0, 1.0)
        @test ForwardDiff.derivative(s -> total(thin(delay, s)), s) ≈
            total(delay)
    end
    @test ForwardDiff.derivative(0.0) do q
        delay = changed_on([1 - q, q], days[4] => [0.5, 0.5]; days)
        Convolution(delay)(cases)[1]
    end ≈ -cases[1]
    @test ForwardDiff.derivative(1.0) do s
        pdf(delay_on(thin(delay, s), days[4]), 2)
    end ≈ pdf(delay_on(delay, days[4]), 2)
end
