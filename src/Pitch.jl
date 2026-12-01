# Pitch.jl — fundamental-frequency estimation (port of `aud.pitch`)
#
# MATLAB `aud.pitch` default (unframed) pipeline, ported faithfully:
#
#   1. `aud.filterbank(x,'2Channels')` (unless `NoFilterBank`)
#   2. per channel, `sig.autocor(x,'Generalized',gener)`:
#        - mean-centred, multiplied by the symmetric Hann window of the
#          full signal length,
#        - circular generalised autocorrelation `ifft(|fft(x)|^gener)` —
#          the FFT is taken at *exactly* the signal length (MATLAB does
#          not zero-pad here) and the result is *not* normalised,
#        - keep lags 0..maxt-1 with `maxt = min(ceil(0.05*sr)+1, ceil(l/2))`.
#   3. `sig.sum` — sum the channels (default).
#   4. `sig.autocor(x,'Enhanced',2:10,'Freq')` — MIRautocor harmonic
#      enhancement on the summed curve.
#   5. `sig.autocor(x,'Min',mi,'Hz','Max',ma,'Hz')` — crop the curve to the
#      [mi,ma] Hz range (element indices `round(sr/fmax)+1` ..
#      `round(sr/fmin)+1` of the full curve; the cropped x-axis of element
#      j is `sr/(round(sr/fmax)+j)` Hz).
#   6. `sig.peaks(...)` — global normalisation, NoBegin/NoEnd sentinels,
#      local maxima above `max(Contrast,Threshold)`, contrast notch
#      selection, amplitude ordering, quadratic peak interpolation on the
#      Hz axis.
#   7. `aud.Pitch` — `Ydata = peakprecisepos` (Hz),
#      `amplitude = peakval` (raw curve value at each peak index).
#
# All stages have been verified point-by-point against the MATLAB R2026a
# reference (see test/runtests.jl, `pitch_ref.mat`).

# ---------------------------------------------------------------------------
# Full-signal-length FFT state (pitch pipeline)
# ---------------------------------------------------------------------------
#
# `aud.pitch` (unframed) transforms the *entire* filterbank channel with a
# DFT of exactly the signal length (no zero padding — see the header), so
# the transform length is the raw sample count, which for music files is
# typically a large prime (e.g. 6 740 399 for beethoven.mp3, 184 269 for
# ragtime.wav). FFTW handles such lengths with a Bluestein algorithm whose
# cost is ~2x a same-size power-of-two transform. Plans and scratch
# buffers are therefore cached per length (as in `real_fft_state`) and
# created with `FFTW.MEASURE`; for transforms of ≥ 2^16 samples FFTW's
# thread pool is used (the `_plan_rfft_fast` convention, with 8 threads —
# the Bluestein path saturates around 2x single-thread speed at 8).
# Results agree with the one-shot `rfft`/`irfft` calls to ~1e-15 (the
# planner may pick a different algorithm, as for every other operator).
# The Hann window of the signal length is kept with the state: for lengths
# above `_window`'s 2^22 cache bound it would otherwise be rebuilt (a few
# ms to ~100 ms of cos calls) on every call.

struct PitchFFTState
    xpin::Vector{Float64}          # real input (length l)
    spec::Vector{ComplexF64}       # one-sided spectrum (l/2+1 bins)
    pspec::Vector{ComplexF64}      # accumulated powered spectra (channel sum)
    yout::Vector{Float64}          # inverse output (length l)
    win::Vector{Float64}           # symmetric Hann window of length l
    plan_f::FFTW.Plan              # rfft:  xpin -> spec
    plan_i::FFTW.Plan              # irfft: pspec/spec -> yout
end

const PITCH_FFT_STATES = Dict{Int, PitchFFTState}()
# Insertion order of the cached lengths (a plain `Dict` has no order, and
# keyless `popfirst!` only exists for `OrderedDict`): FIFO eviction.
const _PITCH_FFT_ORDER = Int[]
const _PITCH_FFT_MAX_STATES = 8

"""Working state (plan + buffers + window) for the full-signal-length
real-FFT round trip of the pitch pipeline, cached per signal length.
Survives [`clearcaches!`](@ref) — it is reusable infrastructure, not
signal data."""
function _pitch_fft_state(l::Integer)
    got = get(PITCH_FFT_STATES, l, nothing)
    got === nothing || return got
    if length(PITCH_FFT_STATES) >= _PITCH_FFT_MAX_STATES
        delete!(PITCH_FFT_STATES, popfirst!(_PITCH_FFT_ORDER))
    end
    xpin = zeros(l)
    spec = Array{ComplexF64}(undef, l >> 1 + 1)
    pspec = Array{ComplexF64}(undef, l >> 1 + 1)
    yout = Array{Float64}(undef, l)
    nt = l >= (1 << 16) ? min(8, Sys.CPU_THREADS) : 1
    plan_f = plan_rfft(xpin; flags = FFTW.MEASURE, num_threads = nt, timelimit = 0.1)
    plan_i = plan_irfft(spec, l; flags = FFTW.MEASURE, num_threads = nt, timelimit = 0.1)
    st = PitchFFTState(xpin, spec, pspec, yout, hannw(l), plan_f, plan_i)
    PITCH_FFT_STATES[l] = st
    push!(_PITCH_FFT_ORDER, l)
    return st
end

# `|z|^g` in place (real, zero imaginary part), no temporaries. `abs2` =
# re^2+im^2 replaces `hypot`: identical to within one ulp for all
# magnitudes < 1e154 (far beyond any FFT of audio data) and ~5-10x cheaper.
@inline function _pow_into!(S, g)
    if g == 0.5
        @inbounds for k in eachindex(S)
            S[k] = ComplexF64(sqrt(sqrt(abs2(S[k]))), 0.0)
        end
    elseif g == 2
        @inbounds for k in eachindex(S)
            S[k] = ComplexF64(abs2(S[k]), 0.0)
        end
    else
        @inbounds for k in eachindex(S)
            S[k] = ComplexF64(sqrt(abs2(S[k])) ^ g, 0.0)
        end
    end
end

# Circular generalised autocorrelation (port of `compute_gen` +
# `subroutine` in +sig/+autocor/main.m): `c[k] = ifft(|fft(x)|^g)[k]`
# (1-based k = 1..maxlag, i.e. lags 0..maxlag-1), the FFT being taken over
# the full signal length. `x` must already be mean-centred and windowed.
#
# The round trip runs on the cached [`PitchFFTState`](@ref) for the signal
# length: plan and buffers are reused across channels and across calls of
# the same length, so only the (small) first `maxlag` lags are returned —
# a copy, so the shared `yout` buffer is not leaked.
function gen_autocor_circ(x::AbstractVector{<:Real}, g::Real, maxlag::Int)
    st = _pitch_fft_state(length(x))
    @inbounds @views for i in eachindex(x)
        st.xpin[i] = x[i]
    end
    return _gen_autocor_circ!(st, g, maxlag)
end

# Forward + power + inverse round trip on pre-filled `st.xpin`, returning
# a copy of the first `maxlag` lags.
@inline function _gen_autocor_circ!(st::PitchFFTState, g::Real, maxlag::Int)
    FFTW.mul!(st.spec, st.plan_f, st.xpin)
    _pow_into!(st.spec, g)
    FFTW.mul!(st.yout, st.plan_i, st.spec)
    return st.yout[1:maxlag]
end

"""
    pitch(x::Signal; filtertype=:2Channels, sumchan=true, gener=0.5,
          enh=2:10, fmin=75.0, fmax=2400.0, contrast=0.1, threshold=0.4,
          total=Inf, order=:amplitude, reso=0) -> (freqs, PeakResult)

Fundamental-frequency estimation — a faithful port of MATLAB `aud.pitch`
(default, unframed pipeline). `filtertype` selects the input filterbank
(`:2Channels` default, `:NoFilterBank`, `:Gammatone`); `sumchan` sums the
filterbank channels before peak picking (MATLAB `Sum`, default on); `gener`
the generalised-autocorrelation exponent (default 0.5); `enh` the MIRautocor enhancement
scaling factors (`2:10` default, `0` disables); `fmin`/`fmax` bound the
search range in Hz; `contrast`/`threshold`/`total`/`order`/`reso` map to
the `sig.peaks` options.

Returns the pitch frequencies (Hz, ordered by descending amplitude, as in
MATLAB) and the full [`PeakResult`](@ref): `r.pos` is the interpolated
frequency (MATLAB `peakprecisepos`), `r.raw_val` the raw curve value at
each peak index (MATLAB `peakval`, the `amplitude` of the MATLAB
`Pitch` object), `r.index` the 1-based index into the cropped 571-point
curve, and `r.exact_pos` the un-interpolated Hz position.
"""
function pitch(x::Signal; filtertype::Symbol = Symbol("2Channels"),
               sumchan = true,
               gener::Real = 0.5, enh = (2:10), fmin::Real = 75.0,
               fmax::Real = 2400.0, contrast::Real = 0.1,
               threshold::Real = 0.4, total::Real = Inf,
               order::Symbol = :amplitude, reso::Real = 0)
    sr = Float64(x.sr)
    l = length(x.data)
    l >= 4 || throw(ArgumentError("pitch: signal too short"))

    # 1. filterbank (2 channels by default)
    if filtertype == :NoFilterBank
        fb = reshape(Float64.(x.data), l, 1)
    else
        fb = aud_filterbank(x; filtertype = filtertype)
    end
    nch = size(fb, 2)

    # 2+3. generalised autocorrelation per channel, then sum the channels.
    #    (maxt from `sig.autocor`: min delay 0, max delay 0.05 s for
    #    audio-rate signals)
    #
    # The channels are summed (or there is a single one), so the sum can
    # be formed *in the spectrum* by linearity of the inverse transform:
    #
    #     sum_ch ifft(|fft(w·x_ch)|^g)  ==  ifft(sum_ch |fft(w·x_ch)|^g)
    #
    # One inverse transform is therefore enough no matter how many
    # channels the filterbank has (MATLAB iffts each channel and sums in
    # the time domain; the results agree to ~1 ulp).
    maxt = min(ceil(Int, 0.05 * sr) + 1, cld(l, 2))
    st = _pitch_fft_state(l)
    w = st.win
    if sumchan || nch == 1
        nb = l >> 1 + 1
        @inbounds for k in 1:nb
            st.pspec[k] = ComplexF64(0.0)
        end
        for ch in 1:nch
            y = @views fb[:, ch]
            m = mean(y)
            # Fused mean-centre + Hann window straight into the
            # (contiguous) FFT input buffer — one pass, no temporaries.
            @inbounds @views for i in 1:l
                st.xpin[i] = (y[i] - m) * w[i]
            end
            FFTW.mul!(st.spec, st.plan_f, st.xpin)
            _pow_into!(st.spec, gener)
            @inbounds for k in 1:nb
                st.pspec[k] += st.spec[k]
            end
        end
        FFTW.mul!(st.yout, st.plan_i, st.pspec)
        c = st.yout[1:maxt]
    else
        throw(ArgumentError("pitch: Sum=false not yet supported by the " *
                            "Julia port (MATLAB keeps the channels separate)"))
    end

    # 4. MIRautocor enhancement (x-axis: lags 0..maxt-1 in seconds)
    if !(enh isa Real && iszero(enh)) && maxt > 3
        t = (0:maxt - 1) / sr
        c = enhance_autocor(c, t; e = enh)
    end

    # 5. crop to [fmin, fmax] Hz — element indices round(sr/fmax)+1 ..
    #    round(sr/fmin)+1 of the full curve (MATLAB `sig.axis.find` +
    #    `extract`); the cropped axis of element j is sr/(round(sr/fmax)+j).
    i1 = round(Int, sr / fmax)
    i2 = min(round(Int, sr / fmin), maxt - 1)
    if i1 >= maxt
        return Float64[],
               PeakResult(Int[], Float64[], Float64[], Float64[], Float64[],
                          Float64[])
    end
    c2 = c[(i1 + 1):(i2 + 1)]
    n2 = length(c2)
    f = sr ./ (i1 .+ (1:n2))   # ./ → 1-D vector (`/` would give a 1×n row)

    # 6. peak picking (MATLAB sig.peaks defaults + aud.pitch options)
    r = peaks(c2; xaxis = f, total = total, contrast = contrast,
              threshold = threshold, order = order, reso = reso,
              nobegin = true, noend = true, interpol = true,
              normalize = :global)
    return r.pos, r
end
