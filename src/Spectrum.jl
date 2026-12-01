# Spectrum.jl — core spectral analysis (port of MATLAB sig.spectrum)
#
# Design (mirrors MATLAB):
#   * `spectrum(x; window, min, max)` and `stft(x; fsize, fhop, window)`
#     return `(S, f)`: `S` the magnitude spectrum (vector for the full
#     signal, `nfreq × nframes` matrix for the STFT) and `f` the
#     frequency axis in Hz.
#   * Full-signal transforms are zero-padded to a power of two
#     (`nfft = 2^ceil(log2(N))`), so the frequency axis is dense.
#   * Per-signal *results* are cached in WeakKeyDicts keyed by the Signal
#     object (mutable, identity-keyed), so `spectrum(x) == spectrum(x)`
#     holds until the signal is garbage-collected or `clearcaches!()` is
#     called. This is the Julia counterpart of MATLAB's per-object
#     computed-data cache.
#
# FFT working state (FFTW plans + scratch buffers) is a separate concern:
# a plan depends only on the transform length, not on the signal, so
# plans and buffers are shared across calls of the same length (FFTW.jl
# docs: hold onto a plan when the same transform is repeated). They are
# *not* part of the per-signal result caches and survive `clearcaches!()`.

# ---------------------------------------------------------------------------
# FFT working state (planned transforms + scratch buffers), shared per length
# ---------------------------------------------------------------------------
"""FFT working state: real input buffer, one-sided complex output buffer and
the FFTW plan for an `nfft`-point real FFT. Created once per length."""
struct FFTState
    xp::Vector{Float64}            # real input (length nfft)
    out::Vector{ComplexF64}        # one-sided output (nfft/2+1 bins)
    plan::FFTW.Plan
end

const FFT_STATES = Dict{Int, FFTState}()

"""FFTW plan for a length-`nfft` real FFT.

The plan is created with `FFTW.MEASURE` (the measured plan runs ~30-55 %
faster than the `FFTW.ESTIMATE` plan a bare `rfft` call would use). Results
agree with the ESTIMATE plan to ~1e-15 (the planner may pick a different
algorithm; both are well within the reference tolerances).

For transforms of ≥ 2^16 samples a 4-thread plan is requested: on an FFTW
build without threading support the request is a no-op and a single-threaded
plan is created instead. The planner time is capped with `timelimit = 0.1`
(an uncapped MEASURE search takes 7 s for the first 262144-point plan in a
fresh process; the 0.1 s budget still finds the fast plan, at ≤ ~0.15 s
once per length, ≤ ~0.03 s after the first plan of the process)."""
function _plan_rfft_fast(xp)
    nt = length(xp) >= (1 << 16) ? 4 : 1
    return plan_rfft(xp, 1; flags = FFTW.MEASURE, num_threads = nt,
                     timelimit = 0.1)
end

"""FFT working state (plan + scratch buffers) for an `nfft`-point real FFT.
See [`_plan_rfft_fast`](@ref) for the planner flags."""
function fft_state(nfft::Integer)
    got = get(FFT_STATES, nfft, nothing)
    got === nothing || return got
    xp = zeros(nfft)
    out = Array{ComplexF64}(undef, nfft >> 1 + 1)
    st = FFTState(xp, out, _plan_rfft_fast(xp))
    FFT_STATES[nfft] = st
    return st
end

"""FFT working state for a real-FFT round trip (forward *and* inverse),
shared per length. For operators that transform and then transform back
(band-pass filtering, autocorrelation): the three buffers and both plans are
reused on every call of the same length, so there is no per-call buffer
allocation. Plans use FFTW_ESTIMATE (like a bare `rfft`/`irfft` call), so
results are bit-identical to the one-shot transforms."""
struct RealFFTState
    xpin::Vector{Float64}      # real input (length M)
    spec::Vector{ComplexF64}   # one-sided spectrum (M/2+1 bins)
    yout::Vector{Float64}      # inverse output (length M)
    plan_f::FFTW.Plan         # rfft:  xpin -> spec
    plan_i::FFTW.Plan         # irfft: spec -> yout
end

const REAL_FFT_STATES = Dict{Int, RealFFTState}()

"""Real-FFT round-trip working state for an `M`-point transform (M even).

Large transforms (`M >= 2^20`) get multi-threaded FFTW plans when the
runtime has worker threads (up to 8 workers — beyond that the planner
overhead and the cache thrashing eat the gain). A threaded plan can
reassociate the transform differently than the single-threaded one, so
results may differ from the old single-threaded path by ~1 ulp — far below
the 1e-9 tolerance the test suite validates against, and worth ~5-10x on
multi-minute recordings. Small transforms stay single-threaded, where
threading is pure overhead.
"""
function real_fft_state(M::Integer)
    got = get(REAL_FFT_STATES, M, nothing)
    got === nothing || return got
    xpin = zeros(M)
    spec = Array{ComplexF64}(undef, M >> 1 + 1)
    yout = Array{Float64}(undef, M)
    nt = M >= (1 << 20) ? min(Threads.nthreads(), 8) : 1
    st = RealFFTState(xpin, spec, yout,
                      plan_rfft(xpin; num_threads = nt),
                      plan_irfft(spec, M; num_threads = nt))
    REAL_FFT_STATES[M] = st
    return st
end

"""`dst[i] = abs(src[i])` for a complex source — in-place, no temporaries.

Uses `sqrt(re^2 + im^2)`, ~10x faster than `hypot` and identical to within
one ulp for all inputs with |z| < ~1e154. If an `Inf` appears (overflow, or
a genuinely infinite input), the pass is redone with `hypot`, which is
scale-safe."""
function _abs_into!(dst, src)
    @inbounds for i in eachindex(dst, src)
        z = src[i]
        r = real(z)
        im = imag(z)
        dst[i] = sqrt(r * r + im * im)
    end
    if any(isinf, dst)
        @inbounds for i in eachindex(dst, src)
            z = src[i]
            dst[i] = hypot(real(z), imag(z))
        end
    end
    return dst
end

# ---------------------------------------------------------------------------
# Per-signal result caches (WeakKeyDict: entries vanish with the signal)
# ---------------------------------------------------------------------------
const SPECTRUM_CACHE = WeakKeyDict{Signal, Tuple{Vector{Float64}, Vector{Float64}}}()
const STFT_CACHE = WeakKeyDict{Signal, Dict{Tuple, Any}}()

"""Drop all cached per-signal results (spectrum / STFT). FFT plans, scratch
buffers, windows and filterbank weight matrices are kept — they are reusable
infrastructure (pure functions of transform length / window length /
bands), not signal data."""
function clearcaches!()
    empty!(SPECTRUM_CACHE)
    empty!(STFT_CACHE)
    return nothing
end

# ---------------------------------------------------------------------------
# spectrum — full-signal magnitude spectrum (zero-padded power-of-two FFT)
# ---------------------------------------------------------------------------
"""
    spectrum(x::Signal; window::Symbol = :hamming, min::Real = 0.0,
             max::Real = Inf) -> (S, f)

Magnitude spectrum of the full signal. The signal is windowed, zero-padded
to a power of two and transformed with a real FFT. Returns a tuple
`(S, f)` where `S` is the one-sided magnitude spectrum and `f` the
frequency axis in Hz. With `window = :hamming` (the default) the result is
cached per signal; other windows are always computed fresh.
"""
function spectrum(x::Signal; window::Symbol = :hamming, min::Real = 0.0,
                  max::Real = Inf, nfft::Integer = 0, power::Bool = false)
    if nfft == 0 && !power && window == :hamming
        S, f = _spectrum_cached(x)
    else
        S, f = _spectrum(x, window; nfft = nfft)
        power && (S = S .^ 2)
    end
    if min > 0 || max < Inf
        # f is strictly increasing, so a bisection crop is exact and avoids
        # a boolean mask + gather:
        i1 = searchsortedfirst(f, min)
        i2 = searchsortedlast(f, max)
        S, f = S[i1:i2], f[i1:i2]
    end
    return S, f
end

function _spectrum_cached(x::Signal)
    got = get(SPECTRUM_CACHE, x, nothing)
    got !== nothing && return got
    res = _spectrum(x, :hamming)
    SPECTRUM_CACHE[x] = res
    return res
end

"""Transform the full signal (windowed, zero-padded) into a magnitude
spectrum. The shared input buffer is zeroed beyond the written length so
stale data from another signal with the same padded length cannot leak in.
With `nfft > 0` the transform length is `nfft` (MATLAB `Length`/`Res`/
`ZeroPad` policies) instead of the next power of two. If `nfft < N`, the
transform uses only the first `nfft` samples — exactly like MATLAB's
`fft(x, nfft)`, which truncates the windowed signal to the transform
length. The window itself is of the *full signal length* `N` — MATLAB
applies `window(winf, N)` to the whole signal and only then truncates via
`fft(x, nfft)` (verified against R2026a: a re-normalised window of length
`nfft` diverges by O(1) on real audio)."""
function _spectrum(x::Signal, window::Symbol; nfft::Integer = 0)
    N = length(x)
    M = nfft > 0 ? nfft : numpow2(N)
    st = fft_state(M)
    K = min(N, M)
    w = _window_prefix(window, K, N)
    d = x.data
    @inbounds for i in 1:K
        st.xp[i] = d[i] * w[i]
    end
    fill!(view(st.xp, (K + 1):M), 0.0)
    FFTW.mul!(st.out, st.plan, st.xp)
    S = Vector{Float64}(undef, M >> 1 + 1)
    _abs_into!(S, st.out)
    f = freqaxis(M, x.sr)
    return S, f
end

"""Full-signal transform kept in complex form (for the `Phase` option):
windowed, zero-padded, one-sided FFT. Returns `(C, f)`. As in `_spectrum`,
an `nfft` shorter than the signal truncates the transform to its first
`nfft` samples, windowed with the first `nfft` samples of the full-length
window (MATLAB `fft(x, nfft)` semantics)."""
function _spectrum_cplx(x::Signal, window::Symbol; nfft::Integer = 0)
    N = length(x)
    M = nfft > 0 ? nfft : numpow2(N)
    st = fft_state(M)
    K = min(N, M)
    w = _window_prefix(window, K, N)
    d = x.data
    @inbounds for i in 1:K
        st.xp[i] = d[i] * w[i]
    end
    fill!(view(st.xp, (K + 1):M), 0.0)
    FFTW.mul!(st.out, st.plan, st.xp)
    C = copy(st.out)
    f = freqaxis(M, x.sr)
    return C, f
end

# ---------------------------------------------------------------------------
# FFT length policy (port of the N computation in sig.spectrum main.m)
# ---------------------------------------------------------------------------
"""
    fft_length(sr, N; ZeroPad=0, Res=NaN, MinRes=0, Length=NaN,
               OctaveRatio=0, Min=0) -> (nfft, min_adj)

MATLAB `sig.spectrum` transform-length policy, applied to a pre-framing
length `N` at sample rate `sr`. Returns the transform length `nfft` and the
(possibly adjusted) low-frequency cut `min_adj` (lowered when the signal is
too short for the requested octave resolution; the caller warns about it).
"""
function fft_length(sr, N, ZeroPad, Res, MinRes, Length_, OctaveRatio, Min)
    if isinf(ZeroPad)
        N = 2 * N
    elseif ZeroPad > 0
        N = N + ZeroPad
    end
    if OctaveRatio > 0
        if MinRes > 0
            res = (2^(1 / MinRes) - 1) * OctaveRatio
            # MATLAB: Nrec = sampling/(min*res); for min == 0, Nrec is Inf,
            # so the adjustment always fires and min becomes sampling/N/res.
            Nrec = Min > 0 ? sr / (Min * res) : Inf
            if Nrec > N
                Min = sr / N / res
            end
        end
        return numpow2(ceil(Int, N)), Min
    end
    if isnan(Length_)
        if isnan(Res)
            if MinRes > 0 && N < sr / MinRes
                N = sr / MinRes
            end
            return numpow2(ceil(Int, N)), Min
        end
        return ceil(Int, sr / Res), Min
    end
    return Int(round(Length_)), Min
end

# ---------------------------------------------------------------------------
# Constant-Q transform (port of the constq branch of sig.spectrum main.m)
# ---------------------------------------------------------------------------
"""MATLAB-style rounding: halves round away from zero (Julia's `round`
uses banker's rounding, so `round(220.5)` is 220 in Julia but 221 in
MATLAB — which changes CQT window lengths such as
`round(44100/200) = round(220.5)`)."""
md_round(x::Real) = x > 0 ? floor(x + 0.5) : ceil(x - 0.5)

"""
    cqt(x::Signal; fmin=16.3516, fmax=Inf, bins=12, window::Symbol=:hamming)
    -> (S, f)

Constant-Q transform of the full signal: a direct DFT at each geometric
frequency `f_k = fmin * r^(k-1)` (`r = 2^(1/bins)`), with a window of
length `N_k = round(Q * sr / f_k)` (`Q = 1/(r-1)`) and the fixed frequency
step `2*Q/(N0*2*pi)` (`N0` = window length of the lowest band). Port of
the `option.constq` branch of `sig.spectrum` main.m (MATLAB's `sig.cqt` /
`sig.cqtaxis` are missing from the R2026a reference, so the band
frequencies `f` are returned directly).
"""
function cqt(x::Signal; fmin::Real = 16.3516, fmax::Real = Inf,
             bins::Real = 12, window::Symbol = :hamming)
    sr = x.sr
    fmin = fmin > 0 ? fmin : 16.3516
    fmax = min(sr / 2, fmax)
    r = 2^(1 / bins)
    Q = 1 / (r - 1)
    B = floor(Int, log(fmax / fmin) / log(r))
    fj = fmin * r .^ (0:B-1)
    N0 = Int(md_round(Q * sr / fmin))
    d = x.data
    N = length(d)
    S = Vector{Float64}(undef, B)
    @inbounds for k in 1:B
        # single-bin (fractional) DFT of the windowed signal at f_k:
        # exponent step 2*pi*Q/Nk per sample  (MATLAB: j2piQn(1:Nk)/Nk)
        Nk = min(Int(md_round(Q * sr / fj[k])), N0)
        we = _window(window, Nk) .* exp.((-1im * 2pi * Q / Nk) .* (0:Nk - 1))
        K = min(Nk, N)
        s = zero(ComplexF64)
        for n in 1:K
            s += d[n] * we[n]
        end
        S[k] = abs(s) / Nk
    end
    return S, fj
end

"""Framed constant-Q transform: each frame is truncated (zero-padded) to
the per-band window length before the DFT, as in the MATLAB routine when
the input is a framed signal."""
function cqt_stft(x::Signal, l::Integer, h::Real, fmin::Real, fmax::Real,
                  bins::Real, window::Symbol)
    sr = x.sr
    fmin = fmin > 0 ? fmin : 16.3516
    fmax = min(sr / 2, fmax)
    r = 2^(1 / bins)
    Q = 1 / (r - 1)
    B = floor(Int, log(fmax / fmin) / log(r))
    fj = fmin * r .^ (0:B-1)
    N0 = Int(md_round(Q * sr / fmin))
    nfr = nframes(length(x), l, h)
    S = Matrix{Float64}(undef, B, nfr)
    d = x.data
    starts = framestarts(nfr, h)
    @inbounds for k in 1:B
        Nk = min(Int(md_round(Q * sr / fj[k])), N0)
        we = _window(window, Nk) .* exp.((-1im * 2pi * Q / Nk) .* (0:Nk - 1))
        K = min(Nk, l)
        for i in 1:nfr
            st = starts[i]
            s = zero(ComplexF64)
            for n in 1:min(K, length(d) - st)
                s += d[st + n] * we[n]
            end
            S[k, i] = abs(s) / Nk
        end
    end
    return S, fj
end

# ---------------------------------------------------------------------------
# stft — short-time magnitude spectrogram -> (S, f)
# ---------------------------------------------------------------------------
"""
    stft(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
         window::Symbol = :hamming) -> (S, f)

Short-time magnitude spectrogram. `fsize` (seconds) and `fhop` (fraction of
the frame) follow the MATLAB conventions; `nfft` is the smallest power of
two ≥ the frame length. Returns a tuple `(S, f)`: `S` is a matrix with one
column per frame and `f` the frequency axis in Hz. Results are cached per
signal and per parameter triple.
"""
function stft(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
              window::Symbol = :hamming, nfft::Integer = 0,
              power::Bool = false, cplx::Bool = false)
    key = (fsize, fhop, window, nfft, power, cplx)
    per = get(STFT_CACHE, x, nothing)
    if per !== nothing
        got = get(per, key, nothing)
        got !== nothing && return got
    end
    sr = x.sr
    N = length(x)
    # MATLAB `sig.frame`: the hop is computed from the *unfloored* frame
    # length (`h = fhop·fsize·sr`, possibly fractional); only the window
    # length is floored. See `frame` for the drift this avoids.
    h = fhop * (fsize * sr)
    l = floor(Int, fsize * sr)
    nfr = nframes(N, l, h)
    nfft = nfft > 0 ? nfft : numpow2(l)
    # If the caller forces a transform shorter than the frame (e.g. a coarse
    # `Res`), MATLAB `fft(frame, nfft)` uses only the first `nfft` samples of
    # the windowed frame — the window itself has the full frame length `l`
    # (`window(winf, l)(1:nfft)`), as verified against R2026a.
    K = min(l, nfft)
    st = fft_state(nfft)
    w = _window_prefix(window, K, l)
    d = x.data
    S = cplx ? Array{ComplexF64}(undef, nfft >> 1 + 1, nfr) :
            zeros(nfft >> 1 + 1, nfr)
    starts = framestarts(nfr, h)
    # Zero the padding once: every frame only writes [1:K] of the shared
    # input buffer, so [K+1:nfft] stays zero for the whole call.
    fill!(view(st.xp, (K + 1):nfft), 0.0)
    if cplx
        @inbounds for i in 1:nfr
            st_ = starts[i]
            n = min(K, N - st_)
            for k in 1:n
                st.xp[k] = d[st_ + k] * w[k]
            end
            n < K && fill!(view(st.xp, (n + 1):K), 0.0)
            FFTW.mul!(st.out, st.plan, st.xp)
            copyto!(view(S, :, i), st.out)
        end
    else
        @inbounds for i in 1:nfr
            st_ = starts[i]
            n = min(K, N - st_)
            for k in 1:n
                st.xp[k] = d[st_ + k] * w[k]
            end
            n < K && fill!(view(st.xp, (n + 1):K), 0.0)
            FFTW.mul!(st.out, st.plan, st.xp)
            _abs_into!(view(S, :, i), st.out)
        end
        if power
            @inbounds for i in 1:nfr, j in 1:size(S, 1)
                S[j, i] = S[j, i] * S[j, i]
            end
        end
    end
    f = freqaxis(nfft, sr)
    res = (S, f)
    if per === nothing
        per = Dict{Tuple, Any}()
        STFT_CACHE[x] = per
    end
    per[key] = res
    return res
end

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
"""One-sided frequency axis (Hz) for an `nfft`-point FFT at sample rate
`sr` (MATLAB `freqaxis`): `0:sr/nfft:sr/2`."""
function freqaxis(nfft::Integer, sr::Real)
    return collect((0:(nfft >> 1)) * (sr / nfft))
end

"""0-based start sample of each frame: `Int(floor((i-1) * h)) + offset`
for frame `i = 1:nfr` (MATLAB `sig.spectrum` framing)."""
function framestarts(nfr::Integer, h::Real, offset::Integer = 0)
    return [Int(floor((i - 1) * h)) + offset for i in 1:nfr]
end

"""Number of frames when framing a length-`N` signal with frame size `l`
and hop `h` (optionally starting at `offset`): `floor((N - l - offset)/h) + 1`.
A signal shorter than one frame still yields a single (zero-padded) frame,
matching MATLAB `sig.frame`."""
function nframes(N::Integer, l::Integer, h::Real, offset::Integer = 0)
    N <= 0 && return 0
    return max(1, floor(Int, (N - l - offset) / h) + 1)
end

"""Frame-time centers in samples: `(i-1) * fhop * fsize + fsize/2` for
`i = 1:nfr` (MATLAB `framedim` centres)."""
function frame_centers(nfr::Integer, fsize::Real, fhop::Real)
    hop = fhop * fsize
    out = Vector{Float64}(undef, nfr)
    @inbounds for i in 0:nfr - 1
        out[i + 1] = i * hop + fsize / 2
    end
    return out
end

# ---------------------------------------------------------------------------
# Window cache (pure function of (symbol, length); shared across signals)
# ---------------------------------------------------------------------------
# Building a Hamming window is the single most expensive step of a
# full-signal spectrum for medium/long signals (hundreds of thousands of
# cos calls, a few ms). Since a window depends only on its length, it is
# cached globally and shared by every signal of the same length. It is
# infrastructure like the FFT plans, not signal data, so it survives
# `clearcaches!()`.
const WINDOW_CACHE = Dict{Tuple{Symbol,Int}, Vector{Float64}}()
const WINDOW_ORDER = Vector{Tuple{Symbol,Int}}()    # insertion order
const WINDOW_CACHE_MAX = 16
const WINDOW_MAX_LEN = 1 << 22                      # 32 MiB per window

"""Window of length `n` for a window symbol (MATLAB `hamming` / `hann` /
rectangular), cached per (symbol, length) (see the `WINDOW_CACHE` note
above). Windows longer than 2^22 samples are computed fresh each time."""
function _window(sym::Symbol, n::Integer)
    key = (sym, n)
    got = get(WINDOW_CACHE, key, nothing)
    if got !== nothing
        return got
    end
    if sym == :hamming
        w = hammingw(n)
    elseif sym == :hann
        w = hannw(n)
    elseif sym == :rect
        w = ones(n)
    else
        error("unknown window: $sym")
    end
    if n <= WINDOW_MAX_LEN
        WINDOW_CACHE[key] = w
        push!(WINDOW_ORDER, key)
        while length(WINDOW_ORDER) > WINDOW_CACHE_MAX
            delete!(WINDOW_CACHE, popfirst!(WINDOW_ORDER))
        end
    end
    return w
end

"""First `K` samples of an `N`-point window (MATLAB `window(winf, N)(1:K)`).

MATLAB windowing is always applied at the full signal/frame length; a
shorter FFT length (`Res`/`Length` below the input length) truncates the
windowed signal via `fft(x, nfft)` — it does *not* re-normalise a window
of length `nfft`. (Verified against R2026a, unframed and framed.)"""
function _window_prefix(sym::Symbol, K::Integer, N::Integer)
    return _window(sym, N)[1:K]
end

# ---------------------------------------------------------------------------
# Post-processing (ports of sig.spectrum after1.m / after2.m routines)
# ---------------------------------------------------------------------------
"""Causal moving-average smoothing along the time axis (per frequency row),
window `N` (port of `timesmooth` in after1.m,
`filter(ones(1,N)/N, 1, d)` along dimension 2). MATLAB `filter`
zero-pads the head, so every output sample — including the first
`N-1` — is divided by the full `N` (verified against R2026a)."""
function spec_timesmooth!(S, N::Integer)
    N >= 1 || return S
    N == 1 && return S
    nfr = size(S, 2)
    nfr <= 1 && return S
    @inbounds for j in 1:size(S, 1)
        # copy: the causal window must read the *original* row values, not
        # the already-smoothed ones written back earlier in the loop
        row = copy(S[j, :])
        acc = 0.0
        for i in 1:nfr
            acc += row[i]
            if i > N
                acc -= row[i - N]
            end
            S[j, i] = acc / N
        end
    end
    return S
end

"""Causal moving-average smoothing along the frequency axis (per time
column), window `N` (port of the `smooth`/`Aver` routine in
after2.m, `filter(ones(1,N)/N, 1, d)` along the 'element'
dimension). As in `spec_timesmooth!`, the head is divided by the
full `N` (MATLAB `filter` zero-padding), not by the partial
window size."""
function spec_smooth_freq!(S, N::Integer)
    N >= 1 || return S
    N == 1 && return S
    nfr = size(S, 2)
    nfreq = size(S, 1)
    @inbounds for i in 1:nfr
        # copy: the causal window must read the *original* column values,
        # not the already-smoothed ones written back earlier in the loop
        col = copy(S[:, i])
        acc = 0.0
        for j in 1:nfreq
            acc += col[j]
            if j > N
                acc -= col[j - N]
            end
            S[j, i] = acc / N
        end
    end
    return S
end

"""Gaussian smoothing along the frequency axis, standard `sigma`
(port of `gausssmooth` in after2.m). MATLAB computes
`y = filter(gauss,1,[x;zeros(4*sigma,1)]); y(4*sigma:end)` with the
kernel `exp(-p^2/2sigma^2)/(sigma*2pi)` for the integer offsets
`p = -4*sigma:4*sigma` (i.e. `+-floor(4*sigma)`) — this is the centred
zero-padded convolution evaluated at `j-1` (a one-sample delay of the
naive centred result; the shift was verified against R2026a)."""
function spec_gauss_freq!(S, sigma::Real)
    sigma > 0 || return S
    nfr = size(S, 2)
    nfreq = size(S, 1)
    w = Int(floor(4 * sigma))
    k = zeros(2w + 1)
    inv = 1 / (sigma * 2pi)
    @inbounds for m in -w:w
        k[m + w + 1] = inv * exp(-(m * m) / (2 * sigma * sigma))
    end
    tmp = zeros(nfreq + 2w)
    @inbounds for i in 1:nfr
        col = view(S, :, i)
        # tmp[w+1 : w+nfreq] = col, zero-padded both sides
        for j in 1:nfreq
            tmp[w + j] = col[j]
        end
        # out[j] = sum_p g(p) * x[j-1-p]  (MATLAB y(4*sigma:end) shift)
        for j in 1:nfreq
            acc = 0.0
            for m in 0:(2w)
                acc += tmp[j + 2w - 1 - m] * k[m + 1]
            end
            col[j] = acc
        end
    end
    return S
end

"""Spectral product / sum over harmonic multiples `coefs` (port of
`mprodsum` in after1.m; `op` is `*` or `+`).

MATLAB builds each harmonic vector `xi` from the *original* input `x`
(not from the accumulating result): `xi = ones(size(x))` with
`xi(1:floor(end/mpr)) = x(mpr:mpr:end)`, then `y = y.*xi` (prod) or
`y = y + xi` (sum) — so the sum adds 1 to the upper bins beyond
`floor(nfreq/mpr)`, and each harmonic factor uses the pre-mprodsum
values."""
function spec_prodsum!(S, coefs, op)
    nfreq = size(S, 1)
    nfr = size(S, 2)
    Sorig = copy(S)
    for mpr in coefs
        mpr > 0 || continue
        k = floor(Int, nfreq / mpr)
        if op === :*
            @inbounds for i in 1:nfr, j in 1:k
                S[j, i] = S[j, i] * Sorig[mpr * j, i]
            end
        else
            @inbounds for i in 1:nfr, j in 1:k
                S[j, i] = S[j, i] + Sorig[mpr * j, i]
            end
            if k < nfreq
                @inbounds for i in 1:nfr, j in (k + 1):nfreq
                    S[j, i] = S[j, i] + 1.0
                end
            end
        end
    end
    return S
end

"""L2 normalisation over the whole matrix (port of `norm` in after1.m,
MATLAB `Normal`). The spectrum data object carries a single 'element'
dimension (frames are not a data dimension), so MATLAB's
`d.apply(@norm,{},{'element'})` returns one global norm for framed
spectra and every element is divided by it (verified against R2026a:
framed `Normal=1` scales by 1/√(nframes) relative to per-column L2).
"""
function spec_norm_cols!(S)
    # MATLAB `routine_norm` computes `d.apply(@norm, {}, {'element'})`:
    # the whole Ydata matrix is passed to MATLAB's `norm`, which for a
    # matrix is the *largest singular value* (for the single-column /n×1
    # unframed case this reduces to the L2 vector norm). Divide the whole
    # matrix by that scalar.
    nfreq, nfr = size(S)
    if nfr == 1
        n = 0.0
        @inbounds for v in S
            n += v * v
        end
        n = sqrt(n)
    else
        g = S' * S # nfr×nfr Gram matrix — cheap even for long spectra
        λmax = maximum(eigen(Hermitian(g)).values)
        n = sqrt(max(λmax, 0.0))
    end
    if n > 0
        S ./= n
    end
    return S
end

"""dB crop (port of `crop` in after2.m): subtract the global maximum, then
floor at `-db` and shift back: `d = max(d - max(d), -db) + db`."""
function spec_dbcrop!(S, db::Real)
    m_ = maximum(S)
    @inbounds for i in eachindex(S)
        S[i] = max(S[i] - m_, -db) + db
    end
    return S
end
