# RhythmComplexity.jl — rhythmic complexity from the modulation spectrum.
#
# Julia port of the method in
# https://github.com/martinarielhartmann/rhythmic_complexity
# (Martin A. Hartmann; `src/complexity.jl`, method "spectrum").
#
# Pipeline
#   1. mono signal (optionally only the middle `TrimSec` seconds);
#   2. mel power spectrogram (20 ms rectangular frames, 50 % overlap,
#      FFT zero-padded to ≈ 4× the frame, 128 triangular mel bands,
#      dB, referenced to the global maximum);
#   3. modulation spectrum: the (zero-padded) periodogram of each mel-band energy
#      trajectory, restricted to the rhythm range `ModRange` = 1–3 Hz;
#   4. covariance of the modulation spectra across the modulation
#      frequencies (band means removed, *not* variance-normalised, so
#      louder bands weigh more);
#   5. entropy of the normalised covariance eigenvalues: the effective
#      dimensionality `exp(H)` divided by the number of modulation bins.
#
# Regular (periodic) rhythms concentrate the modulation energy in few
# dimensions (value → 0); irregular/polyrhythmic textures spread it over
# many (value → 1).

"""
    rhythmcomplexity_melspec(x::Signal; NbBands=128, Fmin=20.0, Fmax=sr/2,
                             FrameMs=20, Overlap=0.5)

dB mel spectrogram used by [`rhythmcomplexity`](@ref). Returns
`(S, t, fs)`: `S` is `nframes × NbBands` (dB, maximum = 0), `t` the frame
centre times (s) and `fs` the frame rate (Hz).
"""
function rhythmcomplexity_melspec(x::Signal; NbBands::Integer = 128,
                                  Fmin::Real = 20.0, Fmax::Real = x.sr / 2,
                                  FrameMs::Real = 20, Overlap::Real = 0.5)
    sr = x.sr
    y = x.data
    n = round(Int, FrameMs / 1000 * sr)
    nov = round(Int, Overlap * n)
    hop = n - nov
    (n >= 2 && hop >= 1) || throw(ArgumentError("invalid frame size/overlap"))
    length(y) >= n || throw(ArgumentError("signal shorter than one $(FrameMs) ms frame"))
    nfft = nextprod((2, 3, 5, 7), 4n)
    nfr = (length(y) - nov) ÷ hop
    nbin = nfft ÷ 2 + 1
    freq = (0:nbin-1) .* (sr / nfft)

    # power spectrogram (rectangular window), nbin × nfr
    plan = FFTW.plan_rfft(zeros(nfft))
    buf = zeros(nfft)
    P = Matrix{Float64}(undef, nbin, nfr)
    for k in 1:nfr
        fill!(buf, 0.0)
        o = (k - 1) * hop
        @inbounds copyto!(buf, 1, y, o + 1, n)
        X = plan * buf
        @inbounds for i in 1:nbin
            P[i, k] = abs2(X[i]) / (sr * n)
        end
    end

    # triangular mel filterbank
    h2m(f) = 2595.0 * log10(1.0 + f / 700.0)
    m2h(m) = 700.0 * (10.0^(m / 2595.0) - 1.0)
    pts = m2h.(range(h2m(Fmin), h2m(Fmax), length = NbBands + 2))
    fb = zeros(NbBands, nbin)
    for m in 1:NbBands
        f1, f2, f3 = pts[m], pts[m+1], pts[m+2]
        for (i, f) in enumerate(freq)
            if f1 <= f <= f2
                fb[m, i] = (f - f1) / (f2 - f1)
            elseif f2 < f <= f3
                fb[m, i] = (f3 - f) / (f3 - f2)
            end
        end
    end
    mel = fb * P
    db = 10 .* log10.(mel .+ eps())
    db .-= maximum(db)
    t = [(n / 2 + (k - 1) * hop) / sr for k in 1:nfr]
    return permutedims(db), t, sr / hop
end

"""
    rhythmcomplexity(x; Trim=false, TrimSec=10, ModRange=[1, 3], NbBands=128,
                     FrameMs=20, Overlap=0.5, Details=false)

Rhythmic complexity of an audio signal (`x`: `Signal` or file path), after
Hartmann's *rhythmic_complexity* (<https://github.com/martinarielhartmann/rhythmic_complexity>).

The mel-band energy trajectories are Fourier-analysed (modulation spectrum)
in `ModRange` Hz; the complexity is the effective dimensionality
`exp(H)` of the eigenvalue spectrum of the modulation-frequency covariance
matrix, divided by the number of modulation bins (so it lies in `(0, 1]`).
Low values: a few dominant periodicities (regular rhythm); high values:
many independent periodicities (irregular rhythm / polyrhythm).

`Trim = true` keeps only the middle `TrimSec` seconds. Returns `NaN` for a
signal too short to contain modulation bins in `ModRange`.

With `Details = true` a `NamedTuple` `(complexity, freqs, modspec, cov,
eigenvalues)` is returned, `modspec` being `NbBands × nfreq`.
"""
function rhythmcomplexity(x::Signal; Trim::Bool = false, TrimSec::Real = 10,
                          ModRange = (1, 3), NbBands::Integer = 128,
                          FrameMs::Real = 20, Overlap::Real = 0.5,
                          Details::Bool = false)
    y = x
    if Trim
        L = length(x.data); w = round(Int, TrimSec * x.sr)
        a = max(1, (L - w) ÷ 2 + 1); b = min(L, (L + w) ÷ 2)
        y = Signal(x.data[a:b], x.sr)
    end
    S, _, fs = rhythmcomplexity_melspec(y; NbBands = NbBands,
                                        FrameMs = FrameMs, Overlap = Overlap)
    N = size(S, 1)
    # periodogram of the band trajectories, zero-padded to the next
    # 7-smooth length (DSP.jl's `periodogram` default, as in the original)
    nf = nextprod((2, 3, 5, 7), N)
    pf = (0:nf÷2) .* (fs / nf)
    sel = findall(f -> ModRange[1] <= f <= ModRange[2], pf)
    if length(sel) < 2
        return Details ? (complexity = NaN, freqs = pf[sel], modspec = zeros(NbBands, length(sel)),
                          cov = zeros(0, 0), eigenvalues = Float64[]) : NaN
    end
    M = Matrix{Float64}(undef, size(S, 2), length(sel))
    s1 = zeros(nf)
    plan = FFTW.plan_rfft(s1)
    for k in 1:size(S, 2)
        v = @view S[:, k]
        s1[1:N] .= v .- mean(v)
        X = plan * s1
        for (j, i) in enumerate(sel)
            p = abs2(X[i]) / (fs * N)
            (i != 1 && !(iseven(nf) && i == nf ÷ 2 + 1)) && (p *= 2)  # one-sided
            M[k, j] = p
        end
    end
    c = _eig_complexity!(M)
    Details || return c.complexity
    return (complexity = c.complexity, freqs = pf[sel], modspec = M,
            cov = c.cov, eigenvalues = c.eigenvalues)
end
rhythmcomplexity(path::AbstractString; kw...) = rhythmcomplexity(loadwav(path); kw...)

# exp(entropy of the normalised covariance eigenvalues) / #dimensions.
# Centres `M` (rows = observations) in place.
function _eig_complexity!(M::AbstractMatrix)
    nd = size(M, 2)
    M .-= mean(M, dims = 1)
    C = Symmetric(M' * M)
    λ = eigvals(C)
    p = max.(λ ./ sum(λ), eps())
    H = -sum(p .* log.(p))
    return (complexity = exp(H) / nd, cov = Matrix(C), eigenvalues = sort(λ, rev = true))
end
