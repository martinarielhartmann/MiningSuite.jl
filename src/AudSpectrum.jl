# AudSpectrum.jl — aud.spectrum: auditory spectral representations
#
# Faithful port of MiningSuite `aud.spectrum` (sig.spectrum init/main +
# aud.spectrum.after). Pipeline order (matching MATLAB):
#   1. (frame if Frame=1) -> magnitude FFT spectrum (Hamming, 2^nextpow2)
#   2. after1: min/max element extraction, optional power-square
#   3. routine: Terhardt weighting -> Mel/Bark filterbank (weights*x+1e-16)
#               -> Mask (spreading)
#   4. after2: log10(x+1e-16) -> dB (x*10, x*2 if power==1) -> crop

"""
    _fft_mag(x::Vector{<:Real}, sr::Real, nfft::Int, w::Vector{<:Real}) -> S

Magnitude of the zero-padded FFT of a signal (or a frame given by `x`).
"""
function _fft_mag(x::AbstractVector{<:Real}, nfft::Int, w::AbstractVector{<:Real})
    xp = zeros(nfft)
    L = min(length(x), nfft)
    @inbounds for i in 1:L
        xp[i] = x[i] * w[i]
    end
    return abs.(rfft(xp))
end

"""
    _extract_freq(S, f, fmin, fmax) -> (S2, f2)

Keep the frequency bins in [fmin, fmax] (both inclusive), from the first to
the last matching bin (sig.spectrum `extract`).
"""
function _extract_freq(S, f, fmin, fmax)
    # S is (nfreq × nframes); the frequency axis is the row (dim 1) axis.
    keep = (f .>= fmin) .& (f .<= fmax)
    if !any(keep)
        return S[1:0, :], f[1:0]
    end
    idx = findall(keep)
    r = idx[1]:idx[end]
    if S isa Matrix
        return S[r, :], f[r]
    end
    return S[r], f[r]
end

"""
    _mask_spread(cb) -> C

Schroeder (1979) spreading-function matrix for `cb` bands (aud.spectrum
'Mask').
"""
function _mask_spread(cb::Int)
    spread = zeros(cb, cb)
    for i in 1:cb
        for j in 1:cb
            d = i - j
            spread[i, j] = 10.0 ^ ((15.81 + 7.5 * (d + 0.474) -
                                     17.5 * sqrt(1.0 + (d + 0.474)^2)) / 10.0)
        end
    end
    return spread
end

"""
    _terhardt_w(f) -> W

Per-frequency Terhardt audibility weighting (Pampalk MA Toolbox), applied
before the Mel transform.
"""
function _terhardt_w(f)
    W = zeros(length(f))
    for k in 2:length(f)
        fk = f[k] / 1000.0
        W[k] = 10.0 ^ ((-3.64 * fk^(-0.8) +
                        6.5 * exp(-0.6 * (fk - 3.3)^2) -
                        0.001 * fk^4) / 20.0)
    end
    W = W .^ 2
    return W
end

"""
    _crop_db(d, N)

aud.spectrum `crop`: subtract the global max, floor at -N, add N.
`d` is a matrix (bands × frames) or vector.
"""
function _crop_db(d, N)
    m = maximum(d)
    d = d .- m
    d = max.(d, -N) .+ N
    return d
end

"""
    aud_spectrum(x::Signal; band=:Mel, nbbands=40, fmin=0.0, fmax=Inf,
                 db=0.0, log=0, power=0, mask=0, terhardt=0, frame=0,
                 fsize=0.05, fhop=0.5) -> Matrix{Float64}

MiningSuite `aud.spectrum`. Returns `bands × (frame ? nframes : 1)`.

- `band`: `:Mel` (default), `:Bark`, or `:Freq` (linear bins)
- `nbbands`: number of Mel bands (default 40; ignored for Freq)
- `fmin`/`fmax`: restrict to this frequency range (Hz)
- `db`: dB conversion (0 = off; `Inf` = dB with no crop; finite = crop floor)
- `log`: log10 (implied by `db != 0`)
- `power`: 1 = square the magnitude (power spectrum)
- `mask`: 1 = apply the Schroeder spreading function (Mel/Bark only)
- `terhardt`: 1 = apply the Terhardt audibility weighting
- `frame`: 1 = per-frame spectrum (0.05 s, hop 0.5 by default)
"""
function aud_spectrum(x::Signal; band::Symbol = :Mel, nbbands::Int = 40,
                      fmin::Real = 0.0, fmax::Real = Inf, db::Real = 0.0,
                      log::Integer = 0, power::Integer = 0, mask::Integer = 0,
                      terhardt::Integer = 0, frame::Integer = 0,
                      fsize::Real = 0.05, fhop::Real = 0.5)
    sr = Float64(x.sr)
    N = length(x.data)

    # --- framing -----------------------------------------------------------
    if frame != 0
        # MATLAB `sig.frame`: hop from the *unfloored* frame length
        # (see `frame`).
        h = fhop * (fsize * sr)
        l = floor(Int, fsize * sr)
        nfr = nframes(N, l, h)
        nfft = numpow2(l)
        w = _window(:hamming, l)
        starts = framestarts(nfr, h)
        S = zeros(nfft >> 1 + 1, nfr)
        st = fft_state(nfft)                    # shared plan + buffers
        xp = st.xp
        out = st.out
        @inbounds for i in 1:nfr
            st_ = starts[i]
            n = min(l, N - st_)               # zero-pad short (last) frames
            for k in 1:n
                xp[k] = x.data[st_ + k] * w[k]
            end
            xp[(n + 1):nfft] .= 0
            FFTW.mul!(out, st.plan, xp)
            _abs_into!(view(S, :, i), out)
        end
        f = freqaxis(nfft, Int(sr))
    else
        # Identical transform to `spectrum` (hamming, zero-padded to 2^k,
        # |rfft|): reuse the per-signal cache instead of recomputing the FFT.
        # The returned array is shared — it is never mutated below.
        S, f = spectrum(x)
        S = S[:, 1:1]
    end

    # --- after1: min/max extraction + power --------------------------------
    if fmin > 0 || fmax < Inf
        S, f = _extract_freq(S, f, fmin, fmax)
    end
    powscale = 1
    if power != 0
        S = S .^ 2
        powscale = 2
    end

    # --- routine: terhardt -> mel/bark -> mask -----------------------------
    if terhardt != 0
        Wt = _terhardt_w(f)
        S = S .* Wt                             # new array (S may be cached)
    end
    if band == :Mel
        if size(S, 2) == 1
            # Single-column fast path: skip the ~40 MB dense weight matrix.
            S = _mel_energy(f, S, nbbands) .+ 1e-16
        else
            W = mel_weights(f; nbbands = nbbands)
            S = W * S .+ 1e-16
        end
    elseif band == :Bark
        if size(S, 2) == 1
            S = _bark_energy(f, S) .+ 1e-16
        else
            W = bark_weights(f)
            S = W * S .+ 1e-16
        end
    end

    if mask != 0
        cb = size(S, 1)
        C = _mask_spread(cb)
        S = C * S
    end

    # --- after2: log -> dB -> crop -----------------------------------------
    if log != 0 || db != 0
        S = log10.(S .+ 1e-16)
        if db != 0
            S = S * 10.0
            if powscale == 1
                S = S * 2.0
            end
        end
        if db > 0 && isfinite(db)
            S = _crop_db(S, db)
        end
    end

    return S
end
