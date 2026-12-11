# SigUtil.jl — framing, I/O, and data-access operators
# (transcription of sig.frame, sig.read, sig.save, sig.play, sig.length,
#  sig.getflength, sig.getfrate, sig.getdata, sig.filterbank)

"""
    frame(x; fsize=0.05, fhop=0.5, window=:hamming) -> Matrix{Float64}

Frame the signal into a `nsamples × nframes` matrix (sig.frame). `fsize` is
the frame length in seconds and `fhop` a ratio of `fsize`. Each frame is
windowed (default symmetric Hamming); `window = false` returns the raw
frames, as MATLAB `mirframe` does.
"""
function frame(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
               window::Union{Symbol,Bool} = :hamming)
    sr = x.sr
    N = length(x)
    # MATLAB `sig.frame`: the hop is computed from the *unfloored* frame
    # length (`h = fhop·fsize·sr`), so `h` can be fractional; only the
    # window length is floored. Keeping `h` integral (fhop·floor(l)) drifts
    # the frame starts by up to (nfr-1)·fhop·frac(l·sr) samples.
    h = fhop * (fsize * sr)
    l = floor(Int, fsize * sr)
    nfr = nframes(N, l, h)
    # `window = false` replicates MATLAB `mirframe`, which frames the raw
    # signal without applying a window
    w = window === false ? nothing : _window(window, l)
    F = zeros(l, nfr)
    starts = framestarts(nfr, h)
    @inbounds for i in 1:nfr
        st = starts[i]
        # zero-pad when the (last) frame extends past the end of the signal
        n = min(l, N - st)
        if w === nothing
            F[1:n, i] = x.data[st+1 : st+n]
        else
            F[1:n, i] = x.data[st+1 : st+n] .* w[1:n]
        end
    end
    return F
end

"""Signal length (sig.length). `unit=:second` (default) or `:sample`."""
function siglength(x::Signal; unit::Symbol = :second)
    return unit == :sample ? length(x) : duration(x)
end

"""Frame length in seconds (sig.getflength)."""
getflength(sr::Int, fsize::Real, fsizeunit::Symbol = :second) =
    fsizeunit == :sample ? fsize / sr : fsize

"""Frame rate (sig.getfrate) for the given hop/frame parameters."""
function getfrate(sr::Int, fhop::Real, fhopunit::Symbol = :ratio,
                  fsize::Real = 0.05, fsizeunit::Symbol = :second)
    if fhopunit == :ratio
        l = fsizeunit == :second ? fsize * sr : fsize
        return sr / fhop / l
    elseif fhopunit == :second
        return 1 / fhop
    elseif fhopunit == :sample
        return sr / fhop
    else   # Hz
        return fhop
    end
end

"""Extract the data array from an operator result (sig.getdata)."""
getdata(d) = d isa Data ? d.ydata : (isdesign(d) ? evaluate(d).ydata : d)

"""Read an audio file (sig.read) — alias for [`loadwav`](@ref)."""
sigread(path::AbstractString) = loadwav(path)

"""Save an audio signal to a WAV file (sig.save)."""
function sigsave(path::AbstractString, x::Signal)
    open(path, "w") do io
        wavwrite(x.data, io; Fs = x.sr, nbits = 32)
    end
    return path
end

"""Play a signal (sig.play). No-op in headless mode; returns the signal."""
sigplay(x::Signal; block::Bool = false) = x

"""
    filterbank(x; type=:mel, bands=20) -> Vector{Float64}

Apply a mel- or bark-scale filterbank to the whole-signal spectrum and return
the per-band energies. `type=:mel` (default, `bands` triangular mel filters)
or `:bark` (the fixed MiningSuite bark bands).
"""
function filterbank(x::Signal; type::Symbol = :mel, bands::Int = 20)
    S, f = spectrum(x)
    if type == :mel
        W = mel_weights(f; nbbands = bands)
    else
        W = bark_weights(f)
    end
    return W * S
end

# ---------------------------------------------------------------------------
# Signal-level waveform operations (transcription of +sig/@Signal/*.m)
# ---------------------------------------------------------------------------
"""Remove the DC offset (sig.Signal.center)."""
sig_center(x::Signal) = Signal(x.data .- mean(x.data), x.sr)

"""
    sig_detrend(x; thr) -> Signal

Remove low-frequency content below `thr` Hz (sig.Signal.detrend): the FFT
bins up to (and including) the one just above `thr` are zeroed.
"""
function sig_detrend(x::Signal; thr::Real)
    n = length(x.data)
    X = rfft(x.data)
    N = min(floor(Int, thr * n / x.sr), n >> 1)
    X[1:min(N + 1, length(X))] .= 0.0
    return Signal(irfft(X, n), x.sr)
end

"""Half-wave rectification (sig.Signal.halfwave)."""
sig_halfwave(x::Signal) = Signal(max.(x.data, 0.0), x.sr)

"""Full-wave rectification (sig.Signal.fwr)."""
sig_fwr(x::Signal) = Signal(abs.(x.data), x.sr)

"""
    sig_median(x; order, offset=0) -> Signal

Median filter (sig.Signal.median): `y(i) = x(i) - offset*median`
over the window of radius `order` samples (clamped at the edges).
"""
function sig_median(x::Signal; order::Integer, offset::Real = 0.0)
    X = x.data
    n = length(X)
    y = copy(X)
    for i in 1:n
        y[i] = X[i] - offset * _vmedian(X[max(1, i - order):min(n, i + order)])
    end
    return Signal(y, x.sr)
end

"""Median of a plain vector (helper for [`sig_median`](@ref))."""
function _vmedian(v)
    s = sort(v)
    n = length(s)
    return isodd(n) ? s[(n + 1) >> 1] : 0.5 * (s[n >> 1] + s[n >> 1 + 1])
end

"""Time (seconds) to sample index (sig.Signal.sindex)."""
sig_sindex(x::Signal, t::Real) = round(Int, t * x.sr)

"""
    sig_resample(x, newrate) -> Signal

Rational resampling (sig.Signal.resample), as in MATLAB's
`resample(x, p, q)`: upsample by `p`, low-pass with a Hamming-windowed sinc
(`fir1(2p, p/q)`, causal), downsample by `q`.
"""
function sig_resample(x::Signal, newrate::Integer)
    sr = x.sr
    if newrate == sr
        return x
    end
    p, q = _rat(Float64(newrate) / sr)
    # upsample by p (insert p-1 zeros between samples)
    xu = zeros(length(x.data) * p)
    xu[1:p:length(xu)] = x.data
    # low-pass + downsample
    h = _fir1(2 * p, p / q)
    y = _causal_filter(xu, h)
    yd = y[1:q:length(y)]
    return Signal(yd, Int(newrate))
end

"""Continued-fraction approximation of a ratio (MATLAB `rat`)."""
function _rat(x::Float64; tol::Float64 = 1e-6, maxden::Int = 1000)
    r = x
    p0, q0 = 0, 1
    p1, q1 = 1, 0
    for _ in 1:40
        a = floor(Int, r)
        p2, q2 = a * p1 + p0, a * q1 + q0
        p0, q0, p1, q1 = p1, q1, p2, q2
        if q2 > maxden
            break
        end
        rem = r - a
        if rem == 0
            break
        end
        if abs(rem) < tol
            return p1, q1
        end
        r = 1 / rem
    end
    return p1, q1
end

"""Windowed-sinc low-pass filter (MATLAB `fir1(n, Wn)`, Hamming window)."""
function _fir1(n::Int, Wn::Real)
    m = 0:n
    α = (n + 1) / 2
    if α == round(α)                     # n odd: removable singularity at m=α
        k = Int(α)
        x = [m == k ? Wn : sin(π * Wn * (m - α)) / (π * (m - α)) for m in m]
    else
        x = [sin(π * Wn * (m - α)) / (π * (m - α)) for m in m]
    end
    return x .* hammingw(n + 1)
end

"""Causal FIR filter (MATLAB `filter(h, 1, x)`)."""
function _causal_filter(x::AbstractVector, h::AbstractVector)
    n = length(x)
    nh = length(h)
    y = zeros(n)
    @inbounds for k in 1:n
        s = 0.0
        for j in 1:min(k, nh)
            s += h[j] * x[k - j + 1]
        end
        y[k] = s
    end
    return y
end

"""
    sig_trim(x; where=:JustStart, threshold=0.06) -> (Signal, start)

Trim silence (sig.Signal.trim): a frame-based RMS (100-sample frames,
hop 10) is computed and normalised to [0,1]; the leading and/or trailing
frames below `threshold` are cut. `where` is `:JustStart`, `:JustEnd` or
`:BothEnds`. Returns the trimmed signal and the first sample kept.
"""
function sig_trim(x::Signal; where::Symbol = :JustStart, threshold::Real = 0.06)
    t = x.data
    trimframe = 100
    trimhop = 10
    nframes = max(1, floor(Int, (length(t) - trimframe) / trimhop) + 1)
    rms = zeros(nframes)
    for j in 1:nframes
        st = (j - 1) * trimhop + 1
        en = min(st + trimframe - 1, length(t))
        d0 = t[st:en]
        rms[j] = sqrt(sum(d0 .^ 2)) / sqrt(length(d0))
    end
    lo, hi = minimum(rms), maximum(rms)
    rms = (rms .- lo) ./ max(hi - lo, eps())
    nosil = findall(rms .> threshold)
    n1, n2 = 1, length(t)
    if where in (:JustStart, :BothEnds) && !isempty(nosil)
        nosil1 = minimum(nosil)
        nosil1 = nosil1 > 1 ? nosil1 - 1 : nosil1
        n1 = (nosil1 - 1) * trimhop + 1
    end
    if where in (:JustEnd, :BothEnds) && !isempty(nosil)
        nosil2 = maximum(nosil)
        nosil2 = nosil2 < length(rms) ? nosil2 + 1 : nosil2
        n2 = (nosil2 - 1) * trimhop + 1
    end
    n1 = max(1, min(n1, length(t)))
    n2 = max(n1, min(n2, length(t)))
    return Signal(t[n1:n2], x.sr), n1
end

"""
    sig_extract(x, t1, t2; unit=:second) -> Signal

Extract a zone of the signal (sig.Signal.extract). `t1`, `t2` are times in
seconds (default) or sample indices (`unit=:sample`); negative values count
from the end of the signal. Out-of-range zones are truncated (with a
warning, as in MATLAB).
"""
function sig_extract(x::Signal, t1::Real, t2::Real; unit::Symbol = :second)
    n = length(x)
    if unit == :second
        x1 = round(Int, t1 * x.sr) + 1
        x2 = round(Int, t2 * x.sr) + 1
    else
        x1 = round(Int, t1)
        x2 = round(Int, t2)
    end
    if t1 < 0
        x1 += n
        x2 += n
    end
    if !isfinite(x1) || x1 > n
        @warn "sig.Signal: The 'Excerpt' zone is out of reach. No result returned."
        return Signal([x.data[1]], x.sr)
    end
    if !isfinite(x2) || x2 > n
        x2 = n
    end
    x1 = max(1, x1)
    x2 = max(x1, x2)
    return Signal(x.data[x1:x2], x.sr)
end
