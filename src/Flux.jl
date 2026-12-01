# Flux.jl — spectral flux (frame-to-frame spectral change)

"""
    flux(x::Signal; fsize=0.05, fhop=0.5, inc=false, dist=:euclidean,
         median=(0.0, 0.0), halfwave=false) -> (v, t)

Spectral flux (MATLAB `sig.flux`): the distance between consecutive STFT
magnitude spectra (default framing 0.05 s, hop 0.5). Returns the flux curve
`v` (length `nframes-1`) and the time of each flux sample (seconds).

`dist` selects the distance (MATLAB `Dist`): `:euclidean` (default) or
`:city` (city-block / L1). `inc` (MATLAB `Inc`) restricts the distance to
the *increasing* part of the frame difference: `max(0, a-b)` instead of
`a-b` — the "onset" component of the flux. Note that MATLAB `sig.events`
passes `Inc=1` by default when it adds a flux to the onset curve.

`median=(w, s)` (MATLAB `Median=[w s]`, default off: `[0 0]`): after the
distance is computed, subtract `s` times the moving median of the curve
over a window of `±round(w·frate)` frames (`frate = sr/fhop/(fsize·sr)`,
the frame rate):
`v[t] = v[t] − s·median(v[max(1,t−lr):min(n,t+lr)])`, the medians being
taken from the unmodified curve (MATLAB `sig.flux` "after" stage).
`halfwave=true` (MATLAB `Halfwave`) then clips the result: `v = max(0, v)`.
"""
function flux(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
              inc::Bool = false, dist::Symbol = :euclidean,
              median::Tuple = (0.0, 0.0), halfwave::Bool = false)
    S, _ = stft(x; fsize = fsize, fhop = fhop)
    nbin, nf = size(S)
    v = zeros(nf - 1)
    if inc
        # positive-part distance: sum_k max(0, a_k - b_k)^2 (or its sum for
        # city-block). No BLAS trick applies (max is non-linear).
        if dist == :city
            @inbounds @views for i in 1:nf-1
                s = 0.0
                for k in 1:nbin
                    d = S[k, i+1] - S[k, i]
                    s += d > 0 ? d : 0.0
                end
                v[i] = s
            end
        else
            @inbounds @views for i in 1:nf-1
                s = 0.0
                for k in 1:nbin
                    d = S[k, i+1] - S[k, i]
                    s += d > 0 ? d * d : 0.0
                end
                v[i] = sqrt(s)
            end
        end
    elseif dist == :city
        # L1: |a-b| per bin
        @inbounds @views for i in 1:nf-1
            s = 0.0
            for k in 1:nbin
                s += abs(S[k, i+1] - S[k, i])
            end
            v[i] = s
        end
    else
        # ‖a-b‖² = ‖a‖² + ‖b‖² - 2 a·b: three BLAS dots, no temporaries
        # (full, non half-wave, Euclidean).
        @inbounds @views for i in 1:nf-1
            a, b = S[:, i+1], S[:, i]
            v[i] = sqrt(max(0.0, dot(a, a) + dot(b, b) - 2 * dot(a, b)))
        end
    end
    # MATLAB `sig.flux` "after" stage: moving-median subtraction, then
    # half-wave rectification (order verified against R2026a).
    frate = x.sr / fhop / (fsize * x.sr)   # = 1/(fsize·fhop) (getfrate)
    if median[1] != 0
        v = flux_median(v, Int(round(median[1] * frate)), median[2])
    end
    if halfwave
        v = max.(v, 0.0)
    end
    # Time axis, bit-identical to the MATLAB `sig.Signal` xdata for this
    # signal: x(k) = (k + Sstart·Srate) · (1/Srate) with k = 0-based, where
    # the first flux sample (change between frames 1 and 2) is attributed to
    # frame 2, so Sstart = fsize/2 + hop and Srate = frate. The axis is
    # materialized element by element: a lazy range would evaluate points as
    # start + k·step and differ from MATLAB's (k + Sstart·Srate)·(1/Srate)
    # by 1 ulp at roughly a third of the points (verified against R2026a).
    s0 = (fsize / 2 + fhop * fsize) * frate
    invr = 1 / frate
    t = Vector{Float64}(undef, nf - 1)
    @inbounds for k in 0:nf-2
        t[k + 1] = (k + s0) * invr
    end
    return v, t
end

"""
    flux_median(v, lr, scalfact) -> y

The MATLAB `sig.flux` `Median` routine: `y[t] = v[t] − scalfact·median(v[max(1,t−lr):min(n,t+lr)])`,
with the window medians read from the *original* curve `v` (MATLAB writes a
new array). `lr` is the (integer) window radius in samples.
"""
function flux_median(v, lr::Int, scalfact)
    lr < 0 && throw(ArgumentError("flux_median: window radius must be >= 0"))
    n = length(v)
    y = similar(v)
    @inbounds @views for t in 1:n
        y[t] = v[t] - scalfact * Statistics.median(v[max(1, t - lr):min(n, t + lr)])
    end
    return y
end
