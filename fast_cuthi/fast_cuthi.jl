# Fast CUTHI - "Clusters Unifying Through Hiding" Interpolation, optimized.
#
# Gives the same results as the original cuthi() (to floating-point rounding),
# but much faster:
#   - station-to-station geometry is computed once, not on every query;
#   - no sqrt or division in the inner loop;
#   - the hiding factors are multiplied first and raised to the power s once;
#   - a station is dropped as soon as it is fully hidden;
#   - leave-one-out cross-validation reuses the same geometry.
#
# Cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting
# Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
# https://doi.org/10.3390/sci7010030
#
# Usage (stations: N x 3 matrix of x, y, z):
#   model = FastCuthi(stations; s=0.5, alpha=2)
#   v  = interpolate(model, x, y)       # or model(x, y)
#   r2 = cross_validation(model)
#   pred = cross_validation_predictions(model)
#   set_values!(model, new_z)           # same stations, new measurements
#
#   v = fast_cuthi(x, y, stations; s=0.5, alpha=2)   # one-shot, same call as cuthi()
#
# A model keeps scratch buffers: use one model per thread.
# Run the built-in check: julia fast_cuthi.jl
# Run the sample-data example: julia fast_cuthi.jl stations.csv

using Printf

const TINY = 1e-250  # below this, fold the product into logs to avoid underflow

struct FastCuthi
    n::Int
    s::Float64
    alpha::Float64
    xs::Vector{Float64}
    ys::Vector{Float64}
    zs::Vector{Float64}
    d2::Matrix{Float64}          # station-to-station distance^2 (symmetric)
    h::Matrix{Float64}           # 1/(4*distance), 0 for itself and duplicates
    skip_scale::Vector{Float64}  # 2^(number of skipped pairs for the station)
    r2::Vector{Float64}          # scratch
    isr::Vector{Float64}         # scratch
end

function FastCuthi(stations::AbstractMatrix; s=0.5, alpha=2)
    n = size(stations, 1)
    xs = Float64.(stations[:, 1])
    ys = Float64.(stations[:, 2])
    zs = Float64.(stations[:, 3])
    d2 = zeros(n, n)
    h = zeros(n, n)
    skip_scale = ones(n)
    for k in 1:n, j in 1:n
        dd = (xs[k] - xs[j])^2 + (ys[k] - ys[j])^2
        d2[j, k] = dd
        if dd > 0
            h[j, k] = 0.25 / sqrt(dd)
        else
            skip_scale[k] *= 2.0  # h stays 0: the factor is exactly 0.5; undone here
        end
    end
    FastCuthi(n, Float64(s), Float64(alpha), xs, ys, zs, d2, h, skip_scale, zeros(n), zeros(n))
end

function set_values!(m::FastCuthi, values::AbstractVector)
    length(values) == m.n || throw(ArgumentError("wrong number of values"))
    m.zs .= values
    m
end

# If exclude > 0, that station is left out (cross-validation).
function _eval(m::FastCuthi, x::Float64, y::Float64, exclude::Int)
    n, r2, isr, d2, h = m.n, m.r2, m.isr, m.d2, m.h
    @inbounds for i in 1:n
        r2[i] = (m.xs[i] - x)^2 + (m.ys[i] - y)^2
    end
    exclude > 0 && (r2[exclude] = 1.0)  # placeholder; this station is skipped
    @inbounds for i in 1:n
        (r2[i] == 0 && i != exclude) && return m.zs[i]
    end
    @inbounds for i in 1:n
        isr[i] = 1 / sqrt(r2[i])
    end
    extra = 1.0
    if exclude > 0
        isr[exclude] = 0.0  # its factor becomes exactly 0.5 ...
        extra = 2.0         # ... and is undone here
    end

    num = 0.0
    den = 0.0
    @inbounds for k in 1:n
        k == exclude && continue
        w = m.alpha == 2 ? 1 / r2[k] : m.alpha == 0 ? 1.0 : r2[k]^(-m.alpha / 2)
        if m.s != 0
            rk = r2[k]
            p = 1.0
            logp = 0.0
            for j in 1:n  # column k: contiguous in memory
                # (1 + cos(angle at station j between station k and the point)) / 2
                f = clamp((d2[j, k] + r2[j] - rk) * h[j, k] * isr[j] + 0.5, 0.0, 1.0)
                p *= f
                if p < TINY
                    p == 0 && break  # fully hidden
                    logp += log(p)
                    p = 1.0
                end
            end
            scale = m.skip_scale[k] * extra
            if p == 0
                w = 0.0
            elseif logp == 0
                w *= (p * scale)^m.s
            else
                w *= exp(m.s * (logp + log(p * scale)))
            end
        end
        num += w * m.zs[k]
        den += w
    end
    num / den
end

interpolate(m::FastCuthi, x::Real, y::Real) = _eval(m, Float64(x), Float64(y), 0)
(m::FastCuthi)(x::Real, y::Real) = interpolate(m, x, y)

# Leave-one-out predictions: element i is the value at station i
# estimated from all the other stations.
cross_validation_predictions(m::FastCuthi) = [_eval(m, m.xs[i], m.ys[i], i) for i in 1:m.n]

# Leave-one-out coefficient of determination (R^2).
function cross_validation(m::FastCuthi)
    pred = cross_validation_predictions(m)
    mean = sum(m.zs) / m.n
    1 - sum((m.zs .- pred) .^ 2) / sum((m.zs .- mean) .^ 2)
end

# One-shot call with the same arguments as the original cuthi().
# For many points, build FastCuthi once and reuse it.
fast_cuthi(x, y, stations; s=0.5, alpha=2) = interpolate(FastCuthi(stations; s=s, alpha=alpha), x, y)

# Example with sample_data/stations.csv (columns name,x,y,value): CUTHI against IDW (s = 0).
function sample_example(path)
    rows = [parse.(Float64, split(strip(line), ",")[2:4]) for line in readlines(path)[2:end] if !isempty(strip(line))]
    stations = permutedims(hcat(rows...))
    cuthi = FastCuthi(stations; s=0.5, alpha=2)
    idw = FastCuthi(stations; s=0, alpha=2)  # s = 0 is plain IDW
    println("Temperature at x=700000, y=3500000:")
    @printf("  CUTHI %.2f  IDW %.2f\n", cuthi(700000, 3500000), idw(700000, 3500000))
    println("Leave-one-out cross-validation:")
    z = stations[:, 3]
    for (name, model) in (("CUTHI", cuthi), ("IDW", idw))
        e = z .- cross_validation_predictions(model)
        r2 = 1 - sum(e .^ 2) / sum((z .- sum(z) / length(z)) .^ 2)
        @printf("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f\n", name, r2,
                sqrt(sum(e .^ 2) / length(z)), sum(abs.(e)) / length(z))
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    sample_example(ARGS[1])  # julia fast_cuthi.jl stations.csv
elseif abspath(PROGRAM_FILE) == (@__FILE__)
    # Same test stations in every language version, so the outputs can be compared.
    i = collect(1.0:60.0)  # a plain vector: ranges use extra-precision arithmetic
    x = 200 .* mod.(0.7548776662 .* i, 1.0) .- 50
    y = 200 .* mod.(0.5698402910 .* i, 1.0) .- 50
    stations = hcat(x, y, y .^ 2 .- x .^ 2)
    g(v) = isinteger(v) ? string(Int(v)) : string(v)
    for (s, alpha) in [(0.5, 2.0), (1.0, 0.0)]
        model = FastCuthi(stations; s=s, alpha=alpha)
        println("s=$(g(s)) alpha=$(g(alpha))")
        for (qx, qy) in [(0.0, 0.0), (37.5, -12.25), (120.0, 80.0)]
            @printf("  cuthi(%s, %s) = %.10f\n", g(qx), g(qy), model(qx, qy))
        end
        @printf("  cv R2 = %.10f\n", cross_validation(model))
    end
end
