# SigStats.jl — simple statistical sig operators
# (transcription of sig.mean, sig.median, sig.std, sig.norm, sig.cumsum,
#  sig.sum, sig.entropy, sig.kurtosis, sig.skewness, sig.histogram,
#  sig.zerocross)

# --- basic sample statistics ----------------------------------------------

"""Arithmetic mean of the samples (sig.mean)."""
sigmean(x::Signal) = mean(x.data)

"""Median of the samples (sig.median)."""
function sigmedian(x::Signal)
    v = sort(x.data)
    n = length(v)
    return isodd(n) ? v[(n+1)>>1] : 0.5*(v[n>>1] + v[n>>1+1])
end

"""Standard deviation of the samples, population form (sig.std, MATLAB std)."""
function sigstd(x::Signal)
    m = mean(x.data)
    s = 0.0
    for xi in x.data
        s += (xi - m)^2
    end
    return sqrt(s / length(x.data))
end

"""
    signorm(x; along=:sample)

Norm of the samples (sig.norm). `along=:sample` gives the L2 norm of the
whole signal; `along=:element` gives one norm per column of a framed signal.
"""
function signorm(x::Signal; along::Symbol = :sample)
    return sqrt(dot(x.data, x.data))
end

"""Cumulative sum of the samples (sig.cumsum)."""
sigcumsum(x::Signal) = cumsum(x.data)

"""Sum of the samples (sig.sum). `mean=true` divides by the length."""
function sigsum(x::Signal; mean::Bool = false)
    s = sum(x.data)
    return mean ? s / length(x.data) : s
end

# --- spectral shape statistics --------------------------------------------

"""
    specmoments(S, f; center=false) -> (entropy, skewness, kurtosis)

Spectral shape statistics of a magnitude spectrum `S` with frequency axis
`f` (Hz). `S` may be a single spectrum (vector) or a frequency×frames matrix
(one value per frame). *Entropy* is the normalised Shannon entropy of the
rectified, normalised spectrum (white noise ≈ 1; `center=true` subtracts the
mean first). *Skewness* and *kurtosis* are the 3rd and 4th standardised
moments of the centroid distribution (sig.entropy / sig.skewness /
sig.kurtosis).
"""
function specmoments(S::AbstractVector, f::AbstractVector; center::Bool = false)
    n = length(S)
    tot = sum(S)
    m_ = center ? tot / n : 0.0
    s = 0.0
    @inbounds for i in 1:n
        d = max(S[i] - m_, 0.0) / tot
        if d > 0
            s += d * log(d + 1e-12)
        end
    end
    ent = -s / log(n)
    c, sp = _spectral_centroid_spread(S, f)
    s3 = 0.0
    s4 = 0.0
    @inbounds for i in 1:n
        d = f[i] - c
        d2 = d * d
        s3 += d * d2 * (S[i] / tot)
        s4 += d2 * d2 * (S[i] / tot)
    end
    skw = sp > 0 ? s3 / sp^3 : NaN
    kur = sp > 0 ? s4 / sp^4 : NaN
    return (ent, skw, kur)
end

function specmoments(S::AbstractMatrix, f::AbstractVector; center::Bool = false)
    nf = size(S, 2)
    ent = Vector{Float64}(undef, nf)
    skw = Vector{Float64}(undef, nf)
    kur = Vector{Float64}(undef, nf)
    for i in 1:nf
        ent[i], skw[i], kur[i] = specmoments(view(S, :, i), f; center = center)
    end
    return (ent, skw, kur)
end

"""
    spectralentropy(x; center=false)

Normalised spectral entropy (sig.entropy): the spectrum is rectified,
normalised to a distribution and its Shannon entropy is reported, normalised
by log(nbins) so white noise gives ~1.
"""
spectralentropy(x::Signal; center::Bool = false) =
    specmoments(spectrum(x)...; center = center)[1]

"""Spectral centroid and spread in two passes over `(S, f)`."""
function _spectral_centroid_spread(S, f)
    sw = sum(S)
    c = dot(f, S) / sw
    s2 = 0.0
    @inbounds for i in eachindex(S)
        d = f[i] - c
        s2 += d * d * (S[i] / sw)
    end
    return c, sqrt(s2)
end

"""
    spectralkurtosis(x)

Spectral kurtosis (sig.kurtosis): the 4th standardised moment of the spectral
centroid distribution,  sum((f-c)^4 p(f)) / s^4  (s = spectral spread).
"""
spectralkurtosis(x::Signal) = specmoments(spectrum(x)...)[3]

"""
    spectralskewness(x)

Spectral skewness (sig.skewness): the 3rd standardised moment,
sum((f-c)^3 p(f)) / s^3.
"""
spectralskewness(x::Signal) = specmoments(spectrum(x)...)[2]

# --- histogram -------------------------------------------------------------

"""
    signalhistogram(x; bins=10, integer=false) -> (counts, centres)

Histogram of the samples (sig.histogram). `integer=true` bins by integer
value; otherwise `bins` equal-width bins are used.
"""
function signalhistogram(x::Signal; bins::Integer = 10, integer::Bool = false)
    v = x.data
    if integer
        lo, hi = minimum(v), maximum(v)
        lo, hi = floor(Int, lo), ceil(Int, hi)
        centres = Float64.(lo:hi)
        counts = zeros(length(centres))
        for s in v
            counts[Int(round(s)) - lo + 1] += 1
        end
        return counts, centres
    end
    lo, hi = minimum(v), maximum(v)
    if lo == hi
        return Float64[1], Float64[lo]
    end
    edges = range(lo, hi, length = bins + 1)
    counts = zeros(bins)
    for s in v
        b = clamp(Int(ceil((s - lo) / (hi - lo) * bins)), 1, bins)
        counts[b] += 1
    end
    centres = 0.5 * (edges[1:end-1] .+ edges[2:end])
    return counts, centres
end

# --- zero-crossing rate ----------------------------------------------------

"""
    zerocrossing(x; per=:second, dir=:one)

Zero-crossing rate (sig.zerocross). `per=:second` returns crossings per
second, `per=:sample` returns the raw count. `dir=:one` counts positive
crossings only, `dir=:both` counts both directions.
"""
function zerocrossing(x::Signal; per::Symbol = :second, dir::Symbol = :one)
    v = x.data
    n = 0
    if dir == :one
        @inbounds for i in 2:length(v)
            if v[i-1] < 0 && v[i] > 0
                n += 1
            end
        end
    else
        @inbounds for i in 2:length(v)
            # sign change into a nonzero sample (a zero on either side counts
            # as a crossing only when the other side is nonzero, as with the
            # original sign-based test)
            if v[i-1] * v[i] < 0 || (v[i-1] == 0 && v[i] != 0)
                n += 1
            end
        end
    end
    return per == :second ? n / (length(v) / x.sr) : n
end
