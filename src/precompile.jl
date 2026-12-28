# Compile the README's first calls when the package is precompiled, so they
# run quickly the first time.
@setup_workload begin
    days = Date(2026, 1, 5):Day(1):Date(2026, 1, 18)
    p = [0.5, 0.3, 0.2]
    week = [0.0, 0.0, 0.0, 0.0, 0.0, -1.0, -1.0]
    cases = fill(100.0, length(days))
    @compile_workload begin
        delay = weekday_effect(p, week; days)
        Convolution(delay)(cases)
        Convolution(report_date_effect(delay, _ -> 0.0))(cases)
        Convolution(thin(delay, 0.5))(cases)
        Convolution(p)(cases)
        sprint(show, delay)
    end
end
