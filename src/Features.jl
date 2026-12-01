# Features.jl — classic spectral features and RMS

"""
    centroid(S, f)

Spectral centroid: `sum(f .* S) / sum(S)`.
"""
centroid(S, f) = dot(f, S) / sum(S)

"""
    rolloff(S, f; p=0.85)

Spectral roll-off point: the lowest frequency below which a proportion `p`
(default 0.85) of the total spectral energy is contained.
"""
function rolloff(S, f; p::Real = 0.85)
    p = p > 1 ? p / 100 : p
    thr = sum(S) * p
    # single running-sum pass (the cumulative sum is only needed to find the
    # first bin whose running total reaches the threshold)
    s = 0.0
    @inbounds for i in eachindex(S)
        s += S[i]
        s >= thr && return f[i]
    end
    return NaN
end

"""
    spread(S, f)

Spectral spread: standard deviation of the (normalised) spectral
distribution around the centroid.
"""
function spread(S, f)
    c = centroid(S, f)
    ss = 0.0; sw = 0.0
    @inbounds for i in eachindex(S)
        d = f[i] - c
        ss += d * d * S[i]
        sw += S[i]
    end
    sqrt(ss / sw)
end

"""
    flatness(S)

Spectral flatness: geometric mean / arithmetic mean of the spectrum
(`prod(S.^(1/n)) / mean(S)`), matching MATLAB. A zero bin forces the
geometric mean (and the flatness) to 0; an infinite ratio is clamped to 0.
"""
function flatness(S)
    n = length(S)
    ari = sum(S) / n
    geo = 1.0
    @inbounds for i in eachindex(S)
        geo *= S[i] ^ (1 / n)
    end
    y = geo / ari
    return isinf(y) ? 0.0 : y
end

"""
    rms(x::Signal)

Signal RMS as defined by MiningSuite `sig.rms`: `sqrt(sum(x.^2))` (the
Euclidean / L2 norm of the signal).
"""
rms(x::Signal) = sqrt(dot(x.data, x.data))
rms(x::AbstractVector) = sqrt(dot(x, x))

# --- convenience: features of a whole signal (global, like the default) ---

"""
    centroid(x::Signal)

Default `sig.centroid` (input = "Direct"): the time centroid of the
waveform, `sum(t .* x) / sum(x)` with `t = (0:N-1)/sr`.
"""
function centroid(x::Signal)
    d = x.data
    s = 0.0
    @inbounds for i in 1:length(d)
        s += (i - 1) * d[i]
    end
    return s / x.sr / sum(d)
end

"""Spectral centroid (Hz) of a signal (full-signal FFT)."""
function spectral_centroid(x::Signal)
    S, f = spectrum(x)
    return centroid(S, f)
end
"""Global spectral roll-off of a signal."""
function rolloff(x::Signal; p::Real = 0.85)
    S, f = spectrum(x)
    return rolloff(S, f; p = p)
end
"""Global spectral spread of a signal."""
function spread(x::Signal)
    S, f = spectrum(x)
    return spread(S, f)
end
"""Global spectral flatness of a signal."""
function flatness(x::Signal)
    S, _ = spectrum(x)
    return flatness(S)
end
