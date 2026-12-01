# Tempo.jl — tempo (BPM) estimation (MiningSuite mus.tempo / aud.tempo)

"""
    tempo(x::Signal; mi=40, ma=200, enh=2:10,
          reso="ToiviainenSnyder", contrast=0.1, threshold=0,
          fallback=true) -> (bpm, autocorr, lags)

Tempo estimation — a faithful port of the MiningSuite `mus.tempo` /
`aud.tempo` default pipeline (MATLAB `aud.tempo.init` → `aud.events` →
`mus.autocor`):

  1. a 10-channel gammatone (ERB) filterbank (`aud.filterbank`, lowF = 50);
  2. a per-channel envelope, `max(0, filtfilt(|y|))`, with the first-order
     IIR `a2 = exp(-1/(0.02*sr))` (`aud.envelope` 'Filter'/'IIR', tau = 0.02);
  3. a novelty curve: the first difference of each channel, summed over
     channels (`aud.events` with `Diff = 1`, `Sum = 1`), normalised to unit
     maximum absolute value (`Normal = 1`);
  4. the autocorrelation over `[60/ma, 60/mi]` s (`sig.autocor` 'coeff',
     no window, `NormalWindow = 0`), the MIRautocor harmonic enhancement
     for the factors in `enh` (default `2:10`), and the Toiviainen–Snyder
     resonance weighting;
  5. the strongest peak (`sig.peaks` with `Total = 1`, `Threshold = 0`,
     `Contrast = 0.1`, `NoBegin`, `NoEnd`, no normalisation) gives the
     inter-onset interval; the tempo is `60 / interval`, using the exact
     lag value at the peak index (MATLAB `aud.tempo.main`, no
     interpolation).

Returns the tempo (BPM), the (enhanced, resonance-weighted) autocorrelation
curve and its lag axis (seconds). The `fsize`/`fhop` keyword arguments are
accepted for API compatibility but ignored, as the MATLAB pipeline
operates on the full-rate signal.

If `sig.peaks` finds no peak, MATLAB returns an empty tempo signal; with
`fallback=false` the tempo is `NaN` in that case (the `mus.tempo` /
`aud.tempo` API layer uses this), while the default `fallback=true` falls
back to the global maximum of the curve as a best-effort peak (used by the
top-level `tempo` for robustness on degenerate inputs).
"""
function tempo(x::Signal; mi::Real = 40, ma::Real = 200, enh = 2:10,
               reso::Union{Real,AbstractString} = "ToiviainenSnyder",
               contrast::Real = 0.1, threshold::Real = 0,
               fsize::Real = 0.05, fhop::Real = 0.5, fallback::Bool = true)
    sr = Float64(x.sr)
    d = x.data                                  # Vector{Float64}; read-only here
    n = length(d)
    if n < 2
        return NaN, Float64[], Float64[]
    end

    # 1-2. gammatone filterbank + per-channel envelope (aud.events →
    #      aud.envelope 'Filter'/'IIR'): env_k = max(0, filtfilt(|fb_k|)).
    #      The half-wave rectification is fused into the filterbank so the
    #      envelope stage works on `fb` in place with a reusable buffer.
    tau = 0.02
    a2 = exp(-1 / (tau * sr))
    b1 = 1 - a2
    fb = gammatone_filter(d, sr, 10; lowF = 50, halfwave = true)
    nch = size(fb, 2)
    _tempo_envelope!(fb, a2, b1, n)

    # 3. novelty curve: per-channel first difference, summed over channels
    #    (aud.events `Diff=1`, `Sum=1`), normalised (aud.events `Normal=1`:
    #    divide by the maximum absolute value)
    nov = _tempo_novelty(fb, n, nch)
    mx = maximum(abs, nov)
    if mx == 0                      # silent input: no tempo
        return NaN, Float64[], Float64[]
    end
    nov ./= mx

    # 4. autocorrelation + MIRautocor enhancement + resonance weighting
    #    (mus.autocor: Min = 60/ma, Max = 60/mi, Enhanced = enh,
    #    Resonance = reso, NormalWindow = 0, no window)
    c, lags = _mus_autocor(nov, sr; tmin = 60 / ma, tmax = 60 / mi,
                           window = :none, gener = 2.0, coeff = true,
                           enh = enh, reso = reso, normalwindow = false)

    # 5. strongest peak -> BPM (sig.peaks Total=1, Threshold=0,
    #    Contrast=0.1, NoBegin, NoEnd, Normalize=0; aud.tempo.main:
    #    tempo = 60 / peakpos with the raw axis value at the peak index)
    if isempty(c)
        return NaN, c, lags
    end
    pk = peaks(c; xaxis = lags, total = 1, threshold = threshold,
               contrast = contrast, nobegin = true, noend = true,
               interpol = true, normalize = :none, first = 0.0)
    k = isempty(pk.index) ? (fallback ? argmax(c) : 0) : pk.index[1]
    if k == 0
        return NaN, c, lags
    end
    bpm = 60 / lags[k]
    return bpm, c, lags
end

# Per-channel envelope of [`tempo`](@ref): `fb[:, k] = max(0, filtfilt1(
# fb[:, k], a2, b1))`, in place, on one reusable scratch buffer per thread
# (the old code allocated three full-signal arrays per channel). Channels
# are independent, so the loop parallelises; the result is bit-identical to
# the serial one for any thread count.
function _tempo_envelope!(fb, a2, b1, n)
    nch = size(fb, 2)
    N = n + 2 * min(3, n - 1)
    nt = Threads.nthreads()
    if nt > 1
        @sync @threads for t in 1:nt
            t <= nch || continue
            # NB: this local must not reuse a name assigned anywhere in this
            # function — such a name would be captured by the @threads task
            # closure and shared between tasks (a data race). `tbuf` is only
            # assigned here, so it is a per-task closure local.
            tbuf = Vector{Float64}(undef, N)
            for k in (t:nt:nch)
                filtfilt1_max0!(view(fb, :, k), view(fb, :, k), a2, b1, tbuf)
            end
        end
    else
        sbuf = Vector{Float64}(undef, N)
        for k in 1:nch
            filtfilt1_max0!(view(fb, :, k), view(fb, :, k), a2, b1, sbuf)
        end
    end
    return fb
end

# Novelty curve of [`tempo`](@ref): `nov[i] = Σ_k fb[i+1, k] − fb[i, k]`.
# The `i` loop is split into contiguous chunks, one per thread; each chunk
# sums the channels in order, so the result is bit-identical to the serial
# loop for any thread count.
function _tempo_novelty(fb, n, nch)
    nov = Vector{Float64}(undef, n - 1)
    nt = Threads.nthreads()
    if nt > 1
        nchunks = min(nt, n - 1)
        @sync @threads for t in 1:nchunks
            lo = (t - 1) * (n - 1) ÷ nchunks + 1
            hi = t * (n - 1) ÷ nchunks
            @inbounds for i in lo:hi
                # NB: `sv` is assigned only here — a name that is also
                # assigned in the serial branch (like `s`) would be captured
                # by the @threads task closure and shared between tasks.
                sv = 0.0
                for k in 1:nch
                    sv += fb[i + 1, k] - fb[i, k]
                end
                nov[i] = sv
            end
        end
    else
        @inbounds for i in 1:(n - 1)
            s = 0.0
            for k in 1:nch
                s += fb[i + 1, k] - fb[i, k]
            end
            nov[i] = s
        end
    end
    return nov
end
