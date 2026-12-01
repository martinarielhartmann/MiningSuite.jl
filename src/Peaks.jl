# Peaks.jl — peak picking (port of `sig.peaks`)

"""
    PeakResult

Result of [`peaks`](@ref):
  * `index`   – 1-based indices of the selected peaks in `y`
  * `pos`     – (precise, interpolated) position on the x-axis of each peak
  * `val`     – (precise, interpolated) value of each peak, on the (optionally
    flipped/normalised) working curve — the MATLAB `peakpreciseval`
  * `exact_pos`, `exact_val` – un-interpolated position/value on the working
    curve
  * `raw_val` – the original, unprocessed value of `y` at each peak index
    (the MATLAB `peakval`)
"""
struct PeakResult
    index::Vector{Int}
    pos::Vector{Float64}
    val::Vector{Float64}
    exact_pos::Vector{Float64}
    exact_val::Vector{Float64}
    raw_val::Vector{Float64}
end

"""
    peaks(y; xaxis=nothing, total=Inf, contrast=0.1, threshold=NaN,
          order=:amplitude, valleys=false, nobegin=false, noend=false,
          interpol=true, normalize=:global, reso=0, resofirst=false,
          first=0) -> PeakResult

Detect peaks in the 1-D curve `y`, port of MiningSuite `sig.peaks` defaults:
  * the curve is globally normalised to `[0,1]` (unless `normalize=:none`),
  * local maxima above `max(contrast, threshold)` are candidates,
  * a contrast filter keeps only peaks separated by a notch of at least
    `contrast`,
  * with `reso = t > 0`, peaks closer than `t` x-axis units to a higher
    peak are removed (the MATLAB `Reso` option; with `resofirst = true` the
    *earlier* of two conflicting peaks is removed instead of the later
    one, as in MATLAB `First`),
  * at most `total` peaks are kept, ordered by amplitude (default),
  * the peak position/value are refined by quadratic (parabolic)
    interpolation when `interpol` is true.

`xaxis` gives the coordinate of each sample (defaults to `1:length(y)`).
`first` is the MATLAB `SelectFirst` value (default 0, as when the option
is not passed; it only matters when the key is passed with an invalid
value, where MATLAB substitutes `contrast/2`).

To overlay the detected peaks on a plot of the original curve, mark them
at `pos` / `raw_val` (the original-scale values): `val` is on the
normalised working curve and does not match the original y-axis.
"""
function peaks(y; xaxis::Union{Nothing,AbstractVector} = nothing,
               total::Real = Inf, contrast::Real = 0.1, threshold::Real = NaN,
               order::Symbol = :amplitude, valleys::Bool = false,
               nobegin::Bool = false, noend::Bool = false,
               interpol::Bool = true, normalize::Symbol = :global,
               reso::Real = 0, resofirst::Bool = false, first::Real = 0.0)
    y = vec(y isa Vector{Float64} ? y : Float64.(y))
    L = length(y)
    x = xaxis === nothing ? (1:L) : vec(xaxis isa Vector{Float64} ? xaxis : Float64.(xaxis))

    # empty input -> no peaks (a frame larger than the signal yields an
    # empty spectro envelope; MATLAB reports zero events rather than erroring)
    if L == 0
        return PeakResult(Int[], Float64[], Float64[], Float64[], Float64[],
                          Float64[])
    end

    yorig = y                      # original curve (for `raw_val`)
    y = valleys ? (-y) : y
    # MATLAB: `Threshold` is only transformed (1-t) for valleys when the
    # user explicitly sets it; the default (NaN) stays 0 in both cases.
    thr = isnan(threshold) ? 0.0 : (valleys ? 1.0 - threshold : threshold)
    cthr = contrast
    # MATLAB `SelectFirst`: default 0 when the key is not passed; the
    # keydefault `contrast/2` applies only when the key is passed with an
    # invalid (NaN) value, so callers that need it pass `first=cthr/2`.

    if normalize == :global
        mx = maximum(y)
        mn = minimum(y)
        range = mx - mn
        range > 0 ? (y = (y .- mn) ./ range) : nothing
    elseif normalize == :local
        mn = minimum(y)
        range = maximum(y) - mn
        range > 0 ? (y = (y .- mn) ./ range) : nothing
    end  # :none -> unchanged

    # pad both ends with (−)Inf so boundaries can be peaks
    yp = vcat(nobegin ? Inf : -Inf, y, noend ? Inf : -Inf)   # length L+2
    # Use @views to avoid copying diff output
    @inbounds dy = diff(yp)                                            # length L+1
    lim = normalize == :none ? thr : max(cthr, thr)

    # Pre-allocate peak candidates (most common case: ~10-20% of data)
    p = Int[]
    sizehint!(p, max(10, div(L, 10)))
    
    @inbounds for i in 1:L
        if yp[i+1] >= lim && dy[i] > 0 && dy[i+1] <= 0
            push!(p, i)
        end
    end
    
    if isempty(p)
        return PeakResult(Int[], Float64[], Float64[], Float64[], Float64[],
                          Float64[])
    end

    if cthr > 0
        p = _contrast_select(yp, p, cthr, Float64(first))
    end
    if isempty(p)
        return PeakResult(Int[], Float64[], Float64[], Float64[], Float64[],
                          Float64[])
    end

    # Reso: remove peaks too close to higher peaks (sig.peaks option.reso)
    if reso > 0
        p = _reso_select(x, yp, p, reso, resofirst)
        if isempty(p)
            return PeakResult(Int[], Float64[], Float64[], Float64[], Float64[],
                              Float64[])
        end
    end

    # keep at most `total`, by amplitude
    if length(p) > total
        ord = sortperm(yp[p .+ 1]; rev = true)
        p = p[ord[1:Int(total)]]
    end
    # order
    if order == :abscissa
        sort!(p)
    elseif order == :amplitude
        p_vals = yp[p .+ 1]
        ord = sortperm(p_vals; rev = true)
        p = p[ord]
    end

    exact_pos = x[p]
    exact_val = yp[p .+ 1]
    raw_val = yorig[p]             # MATLAB `peakval`: original Ydata values
    if interpol
        pp, pv = _quadratic(yp, p, x)
    else
        pp, pv = exact_pos, exact_val
    end
    return PeakResult(p, pp, pv, exact_pos, exact_val, raw_val)
end

# Contrast-based peak selection (faithful port of the `sig.peaks` routine).
function _contrast_select(yp, p, cthr, first)
    finalm = Int[]
    j = 1
    mj = p[1]
    jj = 2
    bufmin = Inf
    bufmax = yp[mj + 1]
    oldbufmin = minimum(yp[1:p[1]])
    while jj <= length(p)
        bufmin = min(bufmin, minimum(yp[(p[jj-1]+2):p[jj]]))
        if bufmax - bufmin < cthr
            if yp[p[jj]+1] > bufmax &&
               (yp[p[jj]+1] - bufmax > first || (bufmax - oldbufmin < cthr))
                j = jj; mj = p[j]
                bufmax = yp[mj+1]
                oldbufmin = min(oldbufmin, bufmin)
                bufmin = Inf
            elseif yp[p[jj]+1] - bufmax <= first
                bufmax = max(bufmax, yp[p[jj]+1])
                oldbufmin = min(oldbufmin, bufmin)
            end
        else
            if bufmax - oldbufmin < cthr
                oldbufmin = min(oldbufmin, bufmin)
            else
                push!(finalm, mj)
                oldbufmin = bufmin
            end
            bufmax = yp[p[jj]+1]
            j = jj; mj = p[j]
            bufmin = Inf
        end
        jj += 1
    end
    if (isempty(oldbufmin) || bufmax - oldbufmin >= cthr) &&
       (p[j] == length(yp) || bufmax - minimum(yp[(p[j]+2):end]) >= cthr)
        push!(finalm, p[j])
    end
    return finalm
end

# Resonance-based peak thinning (faithful port of the `sig.peaks` routine):
# peaks are processed in order of decreasing amplitude; a peak within `reso`
# x-axis units of a higher peak is removed (or, with `resofirst`, the higher
# one if it is the earlier).
function _reso_select(x, yp, p, reso, resofirst)
    # stable amplitude order (ties keep their earlier position, as MATLAB's
    # stable sort)
    vals = yp[p .+ 1]
    ord = sortperm([(-v, i) for (i, v) in enumerate(vals)])
    p = p[ord]
    keep = trues(length(p))
    @inbounds for j in 1:length(p)
        for jj in (j+1):length(p)
            if abs(x[p[jj]] - x[p[j]]) < reso
                if resofirst && p[j] > p[jj]
                    keep[j] = false
                else
                    keep[jj] = false
                end
            end
        end
    end
    return p[keep]
end

# Quadratic (parabolic) interpolation of the peak position and value.
function _quadratic(yp, p, x)
    n = length(p)
    pp = zeros(n)
    pv = zeros(n)
    Ly = length(yp)
    for i in 1:n
        k = p[i]
        if k > 2 && k < Ly
            y0 = yp[k+1]    # peak
            ym = yp[k]      # left
            yp_ = yp[k+2]   # right
            r = (yp_ - ym) / (2 * (2*y0 - yp_ - ym))
            pv[i] = y0 - 0.25 * (ym - yp_) * r
            # A peak at the padded end (or a perfectly flat peak) makes
            # `r` NaN. MATLAB then leaves `pp(i)` at its zeros() initial
            # value (both if-branches fail on NaN); mirror that exactly.
            if !isnan(r)
                if r >= 0
                    pp[i] = (1 - r) * x[k] + r * x[k+1]
                else
                    pp[i] = (1 + r) * x[k] - r * x[k-1]
                end
            end
        else
            pv[i] = yp[k+1]
            pp[i] = x[k]
        end
    end
    return pp, pv
end
