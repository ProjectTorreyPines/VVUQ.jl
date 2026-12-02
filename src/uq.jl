"""
    UncertainInput(name, sigma, description)

One uncertain input: a dimensionless scale factor with nominal value 1 and standard deviation `sigma`.
"""
struct UncertainInput
    name::Symbol
    sigma::Float64
    description::String
end

const INPUT_DESCRIPTIONS = Dict(
    :Te => "electron temperature profile",
    :Ti => "ion temperature profile",
    :ne => "electron and thermal ion density profiles",
    :rot => "toroidal rotation profile",
    :Zeff => "effective charge at fixed electron density",
    :Pnb => "neutral beam sources (heat, particles, torque, driven current)",
    :Pec => "electron cyclotron sources (heat, driven current)",
    :B0 => "vacuum toroidal field",
    :Ip => "plasma current at fixed shape")

# order in which inputs are applied and reported
const INPUT_ORDER = [:Te, :Ti, :ne, :rot, :Zeff, :Pnb, :Pec, :B0, :Ip]

"""
    uncertain_inputs(table)

Inputs from a `name => sigma` table (for example the `[uncertainties]` section of a `workflow.toml`), in a fixed order.
Known names: `Te`, `Ti`, `ne`, `rot`, `Zeff`, `Pnb`, `Pec`, `B0`, `Ip`.
"""
function uncertain_inputs(table::AbstractDict)
    names = Symbol.(collect(keys(table)))
    unknown = setdiff(names, INPUT_ORDER)
    isempty(unknown) || error("unknown uncertain input(s) $(join(unknown, ", ")); known: $(join(INPUT_ORDER, ", "))")
    return [UncertainInput(n, Float64(table[string(n)]), INPUT_DESCRIPTIONS[n]) for n in INPUT_ORDER if n in names]
end

"""
    linear_sigma(derivatives, sigma)

Standard deviation of outputs by linear propagation of independent inputs,
`sigma_y = sqrt(sum_k (dy/dln(theta_k) * sigma_k)^2)`. `derivatives` is a vector (one output, one entry per input) or
a matrix (outputs in rows, inputs in columns).
"""
linear_sigma(derivatives::AbstractVector, sigma::AbstractVector) = sqrt(sum((derivatives .* sigma) .^ 2))
linear_sigma(derivatives::AbstractMatrix, sigma::AbstractVector) = vec(sqrt.(sum((derivatives .* sigma') .^ 2; dims=2)))

"""
    variance_shares(derivatives, sigma)

Fraction of the linear variance of one output that each input carries.
"""
function variance_shares(derivatives::AbstractVector, sigma::AbstractVector)
    v = (derivatives .* sigma) .^ 2
    total = sum(v)
    return total > 0 ? v ./ total : zero(v)
end

"""
    deviation_in_sigma(prediction, experiment, sigma)

`(prediction - experiment) / sigma`: how far a prediction is from the measurement in units of its input uncertainty.
"""
deviation_in_sigma(prediction, experiment, sigma) = (prediction - experiment) / sigma

"""
    sample_factors(inputs, rng)

One random draw of the scale factors, `1 + sigma * randn()` for each input.
"""
sample_factors(inputs::Vector{UncertainInput}, rng::AbstractRNG) = Dict(i.name => 1.0 + i.sigma * randn(rng) for i in inputs)
