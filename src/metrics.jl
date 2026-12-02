"""
    mean_relative_error(prediction, reference)

Mean of `|prediction - reference| / |reference|` in percent.
"""
mean_relative_error(prediction, reference) = 100 * mean(abs.(prediction .- reference) ./ abs.(reference))

"""
    ratio_statistics(ratios)

Statistics of prediction / reference ratios: `(n, median, mean, rms_deviation, within_20)`, where `rms_deviation` is
the root-mean-square deviation from one in percent and `within_20` the fraction of ratios in 0.8-1.2.
"""
function ratio_statistics(ratios)
    r = Float64[x for x in ratios if isfinite(x)]
    isempty(r) && return (n=0, median=NaN, mean=NaN, rms_deviation=NaN, within_20=NaN)
    return (n=length(r), median=median(r), mean=mean(r), rms_deviation=100 * sqrt(mean((r .- 1) .^ 2)), within_20=fraction_within(r, 0.2))
end

"""
    median_absolute_relative_error(prediction, reference)

Median of `|prediction - reference| / |reference|` in percent.
"""
median_absolute_relative_error(prediction, reference) = 100 * median(abs.(prediction .- reference) ./ abs.(reference))

"""
    fraction_within(ratios, tolerance)

Fraction of the ratios that lie within `1 ± tolerance`.
"""
fraction_within(ratios, tolerance) = isempty(ratios) ? NaN : count(r -> abs(r - 1) <= tolerance, ratios) / length(ratios)
