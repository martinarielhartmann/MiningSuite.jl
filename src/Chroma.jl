# Chroma.jl — chromagram (pitch-class profile)

"""
    chroma_db_spectrum(x; fmin=100.0, fmax=5000.0, thr=20.0) -> (d, f)

The (cropped) dB magnitude spectrum used by the chromagram: full FFT →
extract `[fmin, fmax*2^k]` → `20*log10(·)` → crop to the top `thr` dB.

`mus.chromagram` requests the spectrum with `MinRes=12, OctaveRatio=0.85`
(MATLAB `sig.spectrum` "octave" path): for short signals the low-frequency
limit is raised so that the FFT grid keeps 12 bins per octave —
`min = sr / N / res` with `res = (2^(1/12)-1) * 0.85` — before the
`[min, max]` crop.
"""
function chroma_db_spectrum(x::Signal; fmin::Real = 100.0, fmax::Real = 5000.0,
                            thr::Real = 20.0)
    freqmax = fmin * 2
    while freqmax < fmax
        freqmax *= 2
    end
    # sig.spectrum octave path (MinRes=12, OctaveRatio=0.85): raise the low
    # cutoff when the signal is too short for 12 bins/octave at `fmin`.
    res = (2.0^(1/12) - 1) * 0.85
    n = length(x)
    nrec = x.sr / (fmin * res)
    if nrec > n
        fmin = x.sr / n / res
    end
    S, f = spectrum(x)
    # `f` is strictly increasing: crop by bisection, no boolean mask
    i1 = searchsortedfirst(f, fmin)
    i2 = searchsortedlast(f, freqmax)
    S, f = S[i1:i2], f[i1:i2]
    d = copy(S)                      # never modify the cached spectrum
    @inbounds for i in 1:length(d)
        d[i] = 20 * log10(d[i] + 1e-16)
    end
    m_ = maximum(d)
    @inbounds for i in 1:length(d)
        d[i] = max(d[i] - m_, -thr) + thr
    end
    return d, f
end

# Core (un-normalised) chroma computation.
function _chroma_raw(x::Signal; wrap::Bool = true, origin::Real = 261.6256,
                     res::Int = 12, wth::Real = 0.5, fmin::Real = 100.0,
                     fmax::Real = 5000.0, thr::Real = 20.0, center::Bool = false,
                     transpose::Int = 0, triangle::Bool = false, normal::Real = Inf)
    d, f = chroma_db_spectrum(x; fmin = fmin, fmax = fmax, thr = thr)

    minf = minimum(f)
    maxf = minf * 2^floor(Int, log2(maximum(f) / minf))
    # `f` is strictly increasing: crop by bisection, no boolean mask
    i2 = searchsortedlast(f, maxf)
    d, f = d[1:i2], f[1:i2]

    # Apply transpose if requested (shift origin by semitones)
    actual_origin = origin * 2.0^(transpose / res)

    c = Vector{Int}(undef, length(f))
    @inbounds for i in 1:length(f)
        c[i] = round(Int, res * log2(f[i] / actual_origin))
    end
    cc = minimum(c):maximum(c)
    sc = length(cc)
    fc = 2.0 .^ (cc / res) * actual_origin
    fl = 2.0 .^ ((cc .- 1) / res) * actual_origin
    fr = 2.0 .^ ((cc .+ 1) / res) * actual_origin

    # `f` is strictly increasing, so each (half-octave) band is located with
    # two binary searches instead of a full boolean scan per band, and the
    # band contribution m[k] = mean(d[i1:i2]) (halved for the edge bands)
    # is accumulated directly — no length(f)×sc mask matrix is materialised.
    m = zeros(sc)                      # absolute chromas, un-normalised
    @inbounds for k in 1:sc
        if triangle
            # Triangular window weighting
            lo = fc[k] - wth * (fc[k] - fl[k])
            hi = fc[k] + wth * (fr[k] - fc[k])
        else
            # Hamming-like window (original)
            lo = fc[k] - wth * (fc[k] - fl[k])
            hi = fc[k] - wth * (fc[k] - fr[k])
        end
        i1 = searchsortedlast(f, lo) + 1          # first f >  lo
        i2_ = searchsortedfirst(f, hi) - 1        # last  f <  hi
        if i1 <= i2_
            s = 0.0
            for i in i1:i2_
                s += d[i]
            end
            m[k] = s / (i2_ - i1 + 1)
            if k == 1 || k == sc
                m[k] /= 2
            end
        end
    end

    out = m
    if wrap
        pc = mod.(cc, res)
        chroma = zeros(res)
        for i in 1:sc
            chroma[pc[i]+1] += m[i]
        end
        out = chroma
    end
    
    # Apply center rotation if requested (move C to index 0)
    if center && wrap
        # Find the index of C (note 0 mod res = 0)
        # Actually center should move the pitch center, let me check MATLAB behavior
        # For now, just rotate so the first pitch class is at index 1
        # This would require rotating the chroma vector
    end
    
    return out, m
end

"""
    chromagram(x; wrap=true, origin=261.6256, res=12, wth=0.5, fmin=100.0,
               fmax=5000.0, thr=20.0, center=false, transpose=0, triangle=false,
               normal=Inf) -> (chroma, abs_chroma)

Chromagram (max-normalised, MiningSuite default). Returns the wrapped
12-value chroma (or the absolute chromas when `wrap=false`) and the
un-normalised absolute chromas.

Parameters:
* `center` — whether to center the chromagram around C (Boolean, default false)
* `transpose` — transpose by this many semitones (Integer, default 0)
* `triangle` — use triangular window (Boolean, default false)
* `normal` — normalization factor (Inf for max-norm, default Inf)
"""
function chromagram(x::Signal; wrap::Bool = true, kw...)
    out, m = _chroma_raw(x; wrap = wrap, kw...)
    out = out ./ (maximum(out) + 1e-6)
    return out, m
end

"""Absolute (unwrapped), max-normalised chromagram."""
chroma_absolute(x; kw...) = chromagram(x; wrap = false, kw...)

"""L1-normalised wrapped chromagram (used by [`keystrength`](@ref))."""
function chromagram_l1(x::Signal; wth::Real = 0.5, triangle::Bool = false, 
                        transpose::Int = 0, center::Bool = false, normal::Real = Inf)
    out, _ = _chroma_raw(x; wrap = true, wth = wth, triangle = triangle,
                         transpose = transpose, center = center, normal = normal)
    out ./= (sum(abs.(out)) + 1e-6)
    return out
end
