# SigEvents.jl — sig.events / sig.segment / the Spectro envelope
# (transcription of sig.events, sig.segment, and the aud.envelope 'Spectro'
#  method used as the default onset curve by sig.events)

"""
    spectro_envelope(x; fsize=0.1, fhop=0.1, power=true, window=:hann) ->
        (curve, rate)

The 'Spectro' envelope (aud.envelope / sig.envelope `Method='Spectro'`): the
sum over frequency of the (power) spectrogram per frame. `fsize` is the frame
length in **seconds**; `fhop` is the hop as a **ratio** of the frame length
(MiningSuite `FrameHop` semantics, default 0.1 = 10% overlap-free hop). The
frame is zero-padded to a power of two. `power` squares the magnitudes (the
MATLAB default). Returns the onset curve and its sampling rate (Hz).
"""
function spectro_envelope(x::Signal; fsize::Real = 0.1, fhop::Real = 0.1,
                          power::Bool = true, window::Symbol = :hann)
    sr = x.sr
    N = length(x)
    l = round(Int, fsize * sr)         # frame length in samples
    h = max(1, round(Int, fhop * l))   # hop as a RATIO of the frame length
    nfr = max(0, floor(Int, (N - l) / h) + 1)
    nfft = numpow2(l)                  # zero-pad to a power of two
    w = _window(window, l)
    curve = Vector{Float64}(undef, nfr)
    rate = sr / h                      # frames per second
    d = x.data
    if power
        # Parseval, no FFT needed: the one-sided power sum over the nfft-point
        # DFT `X` of a zero-padded frame `b` (length l) is
        #     sum_{k=0}^{nfft/2} |X[k]|^2 = (nfft*E + |X[0]|^2 + |X[nfft/2]|^2) / 2
        # where E is the frame energy, X[0] the sum of the frame and
        # X[nfft/2] its alternating sum. Verified to ~1e-15 relative against
        # the explicit per-frame FFT power sum.
        buf = Vector{Float64}(undef, l)
        alt = ones(l)
        @inbounds alt[2:2:end] .= -1.0
        @inbounds for i in 1:nfr
            st_ = (i - 1) * h
            for k in 1:l
                buf[k] = d[st_ + k] * w[k]
            end
            E = dot(buf, buf)
            X0 = sum(buf)
            Xn = dot(buf, alt)
            curve[i] = 0.5 * (nfft * E + X0 * X0 + Xn * Xn)
        end
        return curve, rate
    end
    # Magnitude path: needs the FFT (planned transform, shared buffers)
    stf = fft_state(nfft)
    xp = stf.xp
    out = stf.out
    fill!(view(xp, (l + 1):nfft), 0.0)
    nbin = nfft >> 1 + 1
    @inbounds for i in 1:nfr
        st_ = (i - 1) * h
        for k in 1:l
            xp[k] = d[st_ + k] * w[k]
        end
        FFTW.mul!(out, stf.plan, xp)
        c = 0.0
        for k in 1:nbin
            z = out[k]
            c += hypot(real(z), imag(z))
        end
        curve[i] = c
    end
    return curve, rate
end

"""
    events(x; method=:spectro, fsize=0.1, fhop=0.1, power=true,
           filter=:IIR, tau=0.02, cutoff=37.0, hilb=false, decim=0,
           timesmooth=0, fluxadd=false,
           pow2=false, diff=false, diffhwr=false, smooth=0, chwr=false,
           normal=true, oplog=false, center=false, minlog=0.0,
           contrast=0.01, threshold=0.0, valleys=false, single=false)
        -> (times, curve, rate)

Event detection (MATLAB `sig.events`): build an onset curve, apply the
post-options, and pick its peaks to estimate event times. Returns the event
times (seconds), the (post-processed) onset curve and its rate (Hz).

**Onset curve**
  * `:spectro` (default) — the Spectro envelope ([`spectro_envelope`](@ref))
    with `fsize` (s), `fhop` (hop ratio) and `power` (`PowerSpectrum`);
    `timesmooth` > 0 applies a causal moving average of that width to the
    curve (MATLAB `TimeSmooth`, keydefault 10);
  * `:filter` — [`envelope`](@ref) with `filter` (`:IIR`/`:HalfHann`/
    `:Butter`, MATLAB `FilterType`), `tau`, `cutoff`, `hilb`, `decim`
    (MATLAB `Tau`/`CutOff`/`Hilbert`/`Decim`). The post-decimation follows
    the MATLAB rule: 16 when no pre-decimation is used, else none;
  * `:flux` — the spectral flux.
`fluxadd` adds a flux computed with the same framing as the Spectro curve
(MATLAB `SpectralFlux`); `fluxinc` (default `true`, the MATLAB `Inc`
default) restricts it to the increasing (positive-part) component.

**Post-options** (MATLAB order, applied to the curve before peak picking):
`pow2` (`Power`: square), `diff` (`Diff`), `diffhwr` (`HalfwaveDiff`),
`smooth` (`Smooth`, moving-average width; MATLAB keydefault 30),
`chwr` (`HalfwaveCenter`: centre + half-wave), `normal` (`Normal`, MATLAB
default 1: max-abs normalise), `oplog` (`Log`: log10), `center`
(`Center`), `minlog` (`MinLog`: values below -minlog become NaN).

Peak selection uses the MATLAB `sig.events` options: `contrast` (0.01),
`threshold`, `valleys` (`Detect='Valleys'`) and `single` (`Single`).
Event times follow the MATLAB `sdata` convention: frame centres
`(i-1)*fhop*fsize + fsize/2` for the Spectro curve and `(i-1)/rate` for the
Filter/flux curves.

Note: MATLAB applies the pipeline per frequency band to the 2-D Spectro
envelope and returns one peak list per band; this port works on the
standard 1-D onset curve (sum over the power spectrogram) used throughout
the codebase.
"""
function events(x::Signal; method::Symbol = :spectro, fsize::Real = 0.1,
                fhop::Real = 0.1, power::Bool = true,
                filter::Symbol = :IIR, tau::Real = 0.02, cutoff::Real = 37.0,
                hilb::Bool = false, decim::Int = 0, timesmooth::Int = 0,
                fluxadd::Bool = false, fluxinc::Bool = true,
                pow2::Bool = false, diff::Bool = false,
                diffhwr::Bool = false, smooth::Int = 0, chwr::Bool = false,
                normal::Bool = true, oplog::Bool = false, center::Bool = false,
                minlog::Real = 0.0,
                contrast::Real = 0.01, threshold::Real = 0.0,
                valleys::Bool = false, single::Bool = false)
    if method == :spectro
        curve, rate = spectro_envelope(x; fsize = fsize, fhop = fhop,
                                       power = power)
    elseif method == :filter
        # MATLAB: post-decimation 16 unless a pre-decimation is requested.
        e = envelope(x; filter = filter, tau = tau, cutoff = cutoff,
                     hilb = hilb, decim = decim,
                     down = decim > 0 ? 0 : 16)
        curve, rate = e.ydata, e.sr
    elseif method == :flux
        v, _ = flux(x)
        curve, rate = v, x.sr
    else
        throw(ArgumentError("unknown events method: $(repr(method))"))
    end
    if fluxadd
        # MATLAB: y = y + sig.flux(x, 'Inc', option.inc) — add the flux
        # (same framing as the Spectro curve so the rates align).
        fv, _ = method == :spectro ?
            flux(x; fsize = fsize, fhop = fhop, inc = fluxinc) :
            flux(x; inc = fluxinc)
        m = min(length(curve), length(fv))
        @inbounds for i in 1:m
            curve[i] += fv[i]
        end
    end
    if timesmooth > 0
        curve = _causal_ma(curve, timesmooth)
    end
    # MATLAB post-option order: Power, Diff, HalfwaveDiff, Smooth,
    # HalfwaveCenter, Normal, Log, Center, MinLog.
    curve = _events_post(curve, rate; pow2 = pow2, diff = diff,
                         diffhwr = diffhwr, smooth = smooth, chwr = chwr,
                         normal = normal, oplog = oplog, center = center,
                         minlog = minlog)
    # MATLAB sdata time axis: frame centres for the Spectro curve,
    # (i-1)/rate for the 1-D Filter/flux curves.
    if method == :spectro
        xaxis = (0:length(curve) - 1) .* (fhop * fsize) .+ fsize / 2
    else
        xaxis = (0:length(curve) - 1) ./ rate
    end
    total = single ? 1 : Inf
    noend = single ? false : true
    pr = peaks(curve, xaxis = xaxis, total = total, contrast = contrast,
               threshold = threshold, valleys = valleys, order = :abscissa,
               nobegin = false, noend = noend)
    return pr.pos, curve, rate
end

# The `sig.events` / `aud.events` post-options, applied to a 1-D onset curve
# in the MATLAB order: `Power` (square), `Diff`, `HalfwaveDiff`, `Smooth`
# (moving average), `HalfwaveCenter`, `Normal` (max-abs), `Log` (log10),
# `Center`, `MinLog`. `lambda > 0` applies the `aud.envelope` difference gain
# `(1-λ) + λ·rate/10` to the diff output (the MATLAB `Lambda` option, used by
# `aud.events` but not by `sig.events`).
function _events_post(curve, rate; pow2 = false, diff = false,
                      diffhwr = false, lambda = 0.0, smooth = 0,
                      chwr = false, normal = true, oplog = false,
                      center = false, minlog = 0.0)
    if pow2
        @inbounds for i in eachindex(curve)
            curve[i] *= curve[i]
        end
    end
    if diff || diffhwr
        curve = Base.diff(curve)
    end
    if diffhwr
        @inbounds for i in eachindex(curve)
            curve[i] = curve[i] > 0 ? curve[i] : 0.0
        end
    end
    if lambda > 0
        g = (1 - lambda) + lambda * rate / 10
        @inbounds for i in eachindex(curve)
            curve[i] *= g
        end
    end
    if smooth > 0
        curve = _moving_smooth(curve, smooth)
    end
    if chwr
        m = sum(curve) / length(curve)
        @inbounds for i in eachindex(curve)
            curve[i] = curve[i] > m ? curve[i] - m : 0.0
        end
    end
    if normal
        mx = 0.0
        @inbounds for i in eachindex(curve)
            mx = max(mx, abs(curve[i]))
        end
        if mx > 0
            @inbounds for i in eachindex(curve)
                curve[i] /= mx
            end
        end
    end
    if oplog
        @inbounds for i in eachindex(curve)
            curve[i] = log10(curve[i])
        end
    end
    if center
        m = sum(curve) / length(curve)
        @inbounds for i in eachindex(curve)
            curve[i] -= m
        end
    end
    if minlog > 0
        @inbounds for i in eachindex(curve)
            if curve[i] < -minlog
                curve[i] = NaN
            end
        end
    end
    return curve
end

# Causal moving average with zero initial state (MATLAB `filter(ones(1,n),1,x)`
# as used by the `TimeSmooth` option): `y[i] = mean(x[max(1,i-n+1):i])`.
function _causal_ma(x, n)
    m = length(x)
    n <= 1 || m == 0 && return copy(x)
    y = similar(x)
    @inbounds for i in 1:m
        lo = max(1, i - n + 1)
        s = 0.0
        for k in lo:i
            s += x[k]
        end
        y[i] = s / (i - lo + 1)
    end
    return y
end

"""
    segment(x, times) -> Vector{UnitRange{Int}}

Segment (sig.segment, simplified): split the signal into segments delimited by
the event `times` (seconds). Returns a vector of sample ranges.
"""
function segment(x::Signal, times)
    sr = x.sr
    N = length(x)
    idx = vcat(1, [clamp(round(Int, t * sr) + 1, 1, N) for t in times], N)
    idx = sort(unique(idx))
    return [idx[i]:idx[i+1] for i in 1:(length(idx) - 1)]
end
