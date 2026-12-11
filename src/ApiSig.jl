# ApiSig.jl — `sig` module: MATLAB-compatible signal operators.
#
# Operator names and option names match MATLAB MiningSuite R2026a (the
# `+sig` package). See ApiCore.jl for the shared design:
#   * options use the MATLAB 'Key' names and MATLAB default values;
#   * an unsupported option with a non-default value throws ArgumentError;
#   * operators accept Signal / result types / (S, f) / (y, x) tuples.

"""
The `sig` namespace: signal I/O and spectral/temporal operators
(MATLAB `+sig` package, R2026a).

Operator names and option names/defaults match MATLAB; options are passed as
Julia keyword arguments, and an option that is not yet implemented throws
`ArgumentError` when set to a non-default value.

Operators accept a [`Signal`](@ref), a result type (`Spectrum`,
[`Envelope`](@ref), [`Peaks`](@ref), ...), a `(S, f)` / `(y, x)` tuple, or a
WAV file path.

Implemented operators include the I/O (`signal` — WAV loading, `read`,
`save`, `play`, `length`), the spectral features (`spectrum`, `centroid`,
`rolloff`, `spread`, `flatness`, `rms`, `entropy`, `skewness`, `kurtosis`,
`histogram`, `zerocross`), the time-series operators (`flux`, `events`,
`novelty`, `peaks`, `autocor`, `cepstrum`, `crosscor`, `simmatrix`,
`envelope`, `frame`, `filterbank`, `segment`), the statistics (`mean`,
`median`, `std`, `norm`, `cumsum`, `sum`) and the object-model entry points
(`options`, `operate`, `compute`, `evaleach`, `unit`, `subunit`, `axis`,
`position`, `defaults`, `data`, `sync`, `getdata`, `getflength`, `getfrate`,
`recent`, `warning`).

The top-level package additionally exports the unqualified numerical
workhorses (`spectrum`, `flux`, `onsets`, `stft`, ...); the `sig.*`
wrappers add the MATLAB-compatible option handling on top of them.
"""
module sig

# `Statistics` is needed for plain-vector statistics (e.g. `median`) in
# places where the MATLAB-compatible `sig.median` operator below would
# otherwise shadow `Base`/`Statistics`. Import it qualified-free but always
# call statistics on plain vectors with the `Statistics.` prefix.
using Statistics

# Parent implementations are imported under a `_` prefix where the name
# collides with the MATLAB-compatible operator defined below (the public
# `spectrum`, `flux`, ... are the sig.* versions; the parent's numerical
# workhorses are `_spectrum`, `_flux`, ...).
using ..Miningsuite:
    Signal, Data, Design, Spectrum, Autocor, Cepstrum, Crosscor, Envelope,
    Flux, Simmatrix, PeakResult, Peaks,
    api_check, onoff, as_signal, as_spectrum, as_timeseries, frame_wise,
    sr_of,
    loadwav, duration, sigread, sigsave, sigplay, siglength,
    loadaudio_raw,
    sig_center, sig_detrend, sig_fwr,
    sig_resample, sig_trim, sig_extract,
    sigmean, sigmedian, sigstd, signorm, sigcumsum, sigsum,
    spectralentropy, spectralkurtosis, spectralskewness,
    signalhistogram, zerocrossing, savefile, convolve2, chunklim, _window,
    _complex_spectrum,
    _spectrum_cplx as _spectrum_cplx, fft_length as _fft_length,
    cqt as _cqt, cqt_stft as _cqt_stft,
    spec_timesmooth! as _spec_timesmooth!, spec_prodsum! as _spec_prodsum!,
    spec_norm_cols! as _spec_norm_cols!, spec_dbcrop! as _spec_dbcrop!,
    spec_smooth_freq! as _spec_smooth_freq!,
    spec_gauss_freq! as _spec_gauss_freq!,
    # parent implementations (aliased)
    stft as _stft, spectrum as _spectrum, flux as _flux, flux_median as _flux_median,
    frame as _frame,
    centroid as _centroid, rolloff as _rolloff, spread as _spread,
    flatness as _flatness, peaks as _peaks, autocor as _autocor,
    enhance_autocor,
    cepstrum as _cepstrum, crosscor as _crosscor, simmatrix as _simmatrix,
    envelope as _envelope, filterbank as _filterbank,
    sig_filterbank_iir as _sig_filterbank_iir, events as _events,
    novelty as _novelty, segment as _segment,
    getdata as _getdata, getflength as _getflength, getfrate as _getfrate,
    sigcompute as _sigcompute, evaleach as _evaleach,
    sig_options as _sig_options, sig_operate as _sig_operate,
    sig_unit as _sig_unit, sig_subunit as _sig_subunit,
    sig_axis as _sig_axis, sig_position as _sig_position,
    sig_defaults as _sig_defaults, sig_data as _sig_data,
    sig_sync as _sig_sync, sig_warning as _sig_warning,
    sig_recent as _sig_recent

# ===========================================================================
# Types (MATLAB data classes of the sig package)
# ===========================================================================

const design = Design

# ===========================================================================
# sig.signal — input
# ===========================================================================

"""
    signal(path; Center=false, Channel=nothing, FreqBand=nothing,
           Sampling=nothing, Extract=nothing, Trim=false,
           TrimThreshold=0.06, FWR=false, Detrend=0, Point=nothing,
           Dim=1, Mix=true)

Read a sound file (WAV, MP3, AIFF, FLAC, OGG, …) and return a `Signal`.
MATLAB counterpart: `sig.signal`.

* `Channel` — extract one channel (1-based) instead of mixing;
* `Mix=false` — return one `Signal` per channel (Vector of Signal);
* `Sampling` — resample to the given rate (Hz);
* `Extract` — `(t1, t2)` time interval to keep (seconds);
* `Trim` — trim leading/trailing silence below `TrimThreshold`;
* `Detrend` — high-pass length in seconds (0 = off, MATLAB default).

As in MATLAB, MP3 files are decoded with mpg123 and their first 2257
samples (the `mp3read` warm-up delay) are dropped.
"""
function signal(path::AbstractString; Center = false, Channel = nothing,
                FreqBand = nothing, Sampling = nothing, Extract = nothing,
                Trim = false, TrimThreshold = 0.06, FWR = false, Detrend = 0,
                Point = nothing, Dim = 1, Mix = true)
    api_check("sig.signal", "FreqBand", FreqBand, nothing)
    api_check("sig.signal", "Point", Point, nothing)
    api_check("sig.signal", "Dim", Dim, 1)
    # WAV via WAV.jl, MP3 / AIFF / FLAC / OGG / … via libsndfile
    # (MATLAB `sig.read` reader chain; see `loadaudio_raw`).
    raw, rate = loadaudio_raw(path)
    if raw isa AbstractVector
        v = raw
    else
        if Channel !== nothing
            v = raw[:, Channel]
        elseif onoff(Mix)
            # MATLAB `Mix` is a boolean: on (default) mixes all channels
            # into one mono track, off keeps the channels separate.
            v = Base.sum(raw; dims = 2)[:] / size(raw, 2)
        else
            return [Signal(raw[:, c], Int(rate)) for c in 1:size(raw, 2)]
        end
    end
    x = Signal(v, Int(rate))
    Sampling === nothing || (x = sig_resample(x, Int(Sampling)))
    if Extract !== nothing
        # MATLAB `Extract` is a 2-element vector [start end] in seconds.
        if !(Extract isa AbstractVector && Base.length(Extract) == 2)
            throw(ArgumentError(
                "Miningsuite.sig.signal: 'Extract' must be a 2-element " *
                "vector [start end] (seconds, as in MATLAB); got $(repr(Extract))."))
        end
        x = sig_extract(x, Extract[1], Extract[2])
    end
    onoff(Trim) && (x = sig_trim(x; threshold = TrimThreshold))
    onoff(Center) && (x = sig_center(x))
    onoff(FWR) && (x = sig_fwr(x))
    if Detrend > 0
        x = sig_detrend(x; thr = Detrend)
    end
    return x
end

# ===========================================================================
# sig.spectrum
# ===========================================================================

"""
    spectrum(x; Frame=false, FrameSize=0.05, FrameHop=0.5, Window="hamming",
             Min=0, Max=Inf, log=0, dB=0, [other MATLAB options])

Magnitude (or power, or complex) spectrum of a signal — full signal, or
framed when `Frame=true` (MATLAB frames automatically via `FrameAuto`;
this port keeps the framing explicit). MATLAB counterpart: `sig.spectrum`.

Transform-length options (`ZeroPad`, `Res`, `MinRes`, `Length`,
`OctaveRatio`, `WarningRes`) follow the MATLAB `sig.spectrum` policy
(see `fft_length`); `ConstantQ` selects the constant-Q branch
(bins per octave). Post-processing options: `Power`, `Prod`, `Sum`,
`Normal`, `NormalLength`, `log`, `dB` (dB cropping), `Smooth`, `Gauss`,
`TimeSmooth`, `Phase`. `AlongBands`, `Collapsed`, `Rapid` and `Enhanced`
are declared by MATLAB but unused there and are therefore rejected here.

Semantics verified against MATLAB R2026a (see `test_spectrum_options!`):

* Transform shorter than the input (`Res`/`Length` below the signal or
  frame length): the *full-length* window is applied first and only then
  the signal is truncated by `fft(x, nfft)` — the window is never
  re-normalised to `nfft`.
* `Normal` is an on/off switch (any non-zero value): MATLAB computes
  `d.apply(@norm, {}, {'element'})`, passing the *whole* Ydata matrix to
  the built-in `norm` — the L2 norm for the single-column (unframed)
  case, the largest singular value for a framed matrix — and divides the
  whole matrix by that scalar.
* `NormalLength` divides by `Ssize/Srate` (the input duration). MATLAB
  file-based signals have `Ssize` = sample count; a raw-vector
  `sig.Signal` has `Ssize = 0` and the result is all-Inf (division by
  zero). Julia's `Signal` always knows its length, so it divides by
  `N/sr` — equivalent to the file-based / explicit-`Ssize` MATLAB case.
* `OctaveRatio` with a `Min` below the resolution the signal length
  supports warns that the signal is too short for the requested octave
  resolution (the adjustment only feeds the warning; the crop still uses
  the user-supplied `Min` — the default-octave spectrum starts at 0 Hz).
* `TimeSmooth` is a causal moving average along the frame axis and
  `Smooth`/`Aver` one along the frequency axis; both divide the first
  `N-1` samples by the full window `N` (MATLAB `filter` zero-padding).
  `Gauss` is a centred Gaussian (`p = -4σ:4σ`) along the frequency axis.
* `Phase` is suppressed by `log`, `dB`, `Power`, `Prod`, `Sum`, `Smooth`
  and `Gauss`; when present it is *not* cropped by `Min`/`Max` (MATLAB
  quirk, reproduced faithfully) and it holds real angles (MATLAB stores
  `out.apply(@angle)`, not the complex spectrum).
* `ConstantQ` uses `r = 2^(1/ConstantQ)`, `Q = 1/(r-1)` and a per-band
  Hamming window of `Nk = round(Q·sr/fj)` samples (`abs(·)/Nk`); the
  `xdata` are the band centre frequencies `fj = fmin·r^(0:B-1)` with
  `B = floor(log(fmax/fmin)/log(r))`.
"""
function spectrum(x; Frame = false, FrameSize = 0.05, FrameHop = 0.5,
                  Window = "hamming", Min = 0, Max = Inf,
                  MinRes = 0, Res = NaN, Length = NaN, ZeroPad = 0,
                  WarningRes = 0, OctaveRatio = 0, ConstantQ = 0,
                  AlongBands = 0, NormalLength = 0, Normal = 0,
                  Prod = nothing, Sum = nothing, log = 0, dB = 0, Power = 0,
                  Enhanced = nothing, Collapsed = 0, Smooth = 0, Gauss = 0,
                  TimeSmooth = 0, Rapid = 0, Phase = false)
    api_check("sig.spectrum", "AlongBands", AlongBands, 0)
    api_check("sig.spectrum", "Enhanced", Enhanced, nothing)
    api_check("sig.spectrum", "Collapsed", Collapsed, 0)
    api_check("sig.spectrum", "Rapid", Rapid, 0)
    win = _win(Window)

    # Phase is dropped by MATLAB when any magnitude post-processing runs:
    phase_wanted = onoff(Phase) && !(onoff(log) || dB > 0 || onoff(Power) ||
                                    Prod !== nothing || Sum !== nothing ||
                                    onoff(Smooth) || onoff(Gauss))
    want_cplx = phase_wanted
    want_power = onoff(Power)

    if x isa Signal
        sr = Float64(x.sr)
        # NOTE: bare `length` in this module resolves to the MATLAB `sig.length`
        # operator (duration in seconds) — always use `Base.length` for the
        # sample count of a Signal.
        N = Base.length(x)
        if onoff(ConstantQ)
            bins = ConstantQ > 0 ? ConstantQ : 12
            fmin = Min > 0 ? Min : 16.3516
            fmax = Max < Inf ? Max : Inf
            if onoff(Frame)
                l = floor(Int, FrameSize * sr)
                h = FrameHop * l
                S, f = _cqt_stft(x, l, h, fmin, fmax, bins, win)
            else
                S, f = _cqt(x; fmin = fmin, fmax = fmax, bins = bins,
                            window = win)
            end
            S = S isa AbstractVector ? reshape(S, :, 1) : S
            ph = nothing  # MATLAB: phase = [] for CQT
        else
            # MATLAB N policy (applied to the pre-framing length):
            n0 = onoff(Frame) ? floor(Int, FrameSize * sr) : N
            nfft, min_adj = _fft_length(sr, n0, ZeroPad, Res, MinRes, Length,
                                        OctaveRatio, Min)
            if onoff(OctaveRatio) && min_adj > Min
                # MATLAB warns (unconditionally, no WarningRes check) whenever
                # the adjustment fires — including the Min = 0 default, where
                # Nrec = Inf always exceeds the signal length. The adjusted
                # minimum is only used for this warning: `after1` receives the
                # *original* options struct, so the actual crop always uses
                # the user-supplied Min (verified against R2026a: the
                # default-octave spectrum starts at 0 Hz).
                @warn "sig.spectrum: the input signal is too short to obtain the desired octave resolution. Lowest frequencies will be ignored." maxlog=1
            end
            if !onoff(OctaveRatio) && isnan(Res) && isnan(Length) &&
               MinRes > 0 && n0 < sr / MinRes && WarningRes > 0 &&
               n0 < sr / WarningRes
                @warn "sig.spectrum: the input signal is too short to obtain the desired frequency resolution. Performed zero-padding will not guarantee the quality of the results." maxlog=1
            end
            if onoff(Frame)
                if want_cplx
                    C, f = _stft(x; fsize = FrameSize, fhop = FrameHop,
                                 window = win, nfft = nfft, cplx = true)
                    # MATLAB stores the *angle* (out.apply(@angle)), not the
                    # complex spectrogram
                    ph = angle.(C)
                    S = abs.(C)
                else
                    # Magnitude only: MATLAB squares in after1 *after*
                    # TimeSmooth (routine_square), so we must not square
                    # here or the Power+TimeSmooth order is wrong.
                    S, f = _stft(x; fsize = FrameSize, fhop = FrameHop,
                                 window = win, nfft = nfft)
                    ph = nothing
                end
            else
                if want_cplx
                    C, f = _spectrum_cplx(x, win; nfft = nfft)
                    # MATLAB stores the *angle* (out.apply(@angle)), not the
                    # complex spectrum
                    ph = angle.(C)
                    S = abs.(C)
                else
                    S, f = _spectrum(x; window = win, nfft = nfft)
                    ph = nothing
                    # (Power squaring happens in after1, after TimeSmooth)
                end
            end
        end
    else
        sr = x isa Spectrum ? x.sr : 0.0
        S, f = as_spectrum(x)
        ph = nothing
    end

    # --- after1: frequency extraction ------------------------------------
    # NOTE: MATLAB crops the magnitude only; the `phase` property keeps its
    # full (uncropped) length even when Min/Max crop the spectrum (verified
    # against R2026a — reproduced here faithfully).
    if Min > 0 || Max < Inf
        S, f = _crop_freq(S, f, Min, Max)
    end
    S = S isa AbstractMatrix ? Matrix{Float64}(S) :
                                reshape(Float64.(S), Base.length(S), 1)
    if TimeSmooth > 0
        if S isa AbstractMatrix && size(S, 2) > 1
            _spec_timesmooth!(S, Int(round(TimeSmooth)))
        else
            # MATLAB degeneracy: on single-column (unframed) Ydata the
            # `filter(...,1,d,[],2)` in routine_timesmooth runs along the
            # singleton 'sample' dimension, i.e. each element is simply
            # divided by N (verified against R2026a).
            @. S = S / Int(round(TimeSmooth))
        end
    end

    # --- after1: power / product / sum / normalisation ---------------------
    # MATLAB order (after1.m): TimeSmooth -> square (Power/Prod/Sum) ->
    # Prod -> Sum -> Normal -> NormalLength. The square must come *after*
    # TimeSmooth.
    power_ = 1
    if want_power || Prod !== nothing || Sum !== nothing
        if power_ == 1
            @. S = S * S
            power_ = 2
        end
    end
    if Prod !== nothing
        _spec_prodsum!(S, _spec_harmonics(Prod), :*)
    end
    if Sum !== nothing
        _spec_prodsum!(S, _spec_harmonics(Sum), :+)
    end
    if onoff(Normal)
        # MATLAB divides by `apply(@norm)` over the whole Ydata matrix:
        # L2 norm for the single-column case, largest singular value for a
        # framed matrix (the built-in `norm` is the spectral norm for
        # matrices). The numeric `Normal` value only switches it on/off.
        _spec_norm_cols!(S)
    end
    if onoff(NormalLength) && x isa Signal
        il = Base.length(x) / Float64(x.sr)
        @. S = S / il
    end

    # --- after2: log / dB / crop / smooth ---------------------------------
    ph = (onoff(log) || dB > 0) ? nothing : ph
    if onoff(log) || dB > 0
        @. S = log10(S + 1e-16)
        if dB > 0
            @. S = S * 10 * (power_ == 2 ? 1 : 2)
            if isfinite(dB)
                _spec_dbcrop!(S, float(dB))
            end
        end
    end
    if Smooth > 0
        _spec_smooth_freq!(S, Int(round(Smooth)))
    end
    if Gauss > 0
        _spec_gauss_freq!(S, float(Gauss))
    end

    # single-column spectra are returned as vectors (MATLAB deframes them)
    if S isa Matrix && size(S, 2) == 1
        S = S[:, 1]
        ph !== nothing && (ph = ph[:, 1])
    end
    return Spectrum(S, f, sr, ph)
end

"""MATLAB window name -> Julia symbol."""
function _win(w)
    w = string(lowercase(w))
    if w == "hamming"
        return :hamming
    elseif w in ("rect", "rectangular", "boxcar")
        return :rect
    elseif w in ("hann", "hanning")
        return :hann
    end
    return :hamming
end

"""Harmonic coefficients for `Prod`/`Sum` (MATLAB: a scalar selects that
single harmonic; a vector selects the list; the 2:6 keydefault is applied
by sig.options when the option is absent, so here any value the user
supplied is taken literally)."""
function _spec_harmonics(v)
    if v isa AbstractArray
        return Int.(round.(Float64.(vec(v))))
    end
    return [Int(round(float(v)))]
end

"""Restrict a spectrum to [Min, Max] Hz."""
function _crop_freq(S, f, Min, Max)
    m = (f .>= Min) .& (f .<= Max)
    return S[m, :], f[m]
end

# ===========================================================================
# sig.flux
# ===========================================================================

"""
    flux(x; FrameSize=0.05, FrameHop=0.5, Dist="Euclidean", Inc=0,
         BackSmooth="", Complex=0, Gaps=0, Halfwave=0, Median=[0 0])

Spectral flux (frame-to-frame distance of the STFT magnitude).
MATLAB counterpart: `sig.flux`. `Dist` is the `pdist` metric
(`'Euclidean'` or `'City'`); `Inc=1` makes the distance one-sided
(only positive frame-to-frame changes, MATLAB `Inc` routine).

`Median=[w s]` (default `[0 0]`, off) subtracts `s` times the moving median
of the flux curve over a window of `±round(w·frate)` frames — a robust
normalisation against slow spectral drift (MATLAB `Median`, applied in the
"after" stage). `Halfwave=1` then clips the result to its positive part.
Order (verified against R2026a): distance → median → halfwave.

`BackSmooth`, `Gaps` and `Complex` are declared by MATLAB but not applied
by `sig.flux` in R2026a (`Complex` in fact errors: the default framed
spectrum carries no phase) and are rejected here.

Returns a [`Flux`](@ref) object (iteration yields `(y, t)`).
"""
function flux(x; FrameSize = 0.05, FrameHop = 0.5, Dist = "Euclidean",
              Inc = 0, BackSmooth = "", Complex = 0, Gaps = 0, Halfwave = 0,
              Median = [0 0])
    api_check("sig.flux", "BackSmooth", BackSmooth, "")
    api_check("sig.flux", "Complex", Complex, 0)
    api_check("sig.flux", "Gaps", Gaps, 0)
    medw, meds = _flux_median_args(Median)
    x = as_signal(x)
    v, t = _sig_flux_curve(x; fsize = FrameSize, fhop = FrameHop,
                           inc = onoff(Inc), dist = lowercase(string(Dist)))
    # MATLAB "after" stage: moving-median subtraction, then halfwave
    if medw != 0
        frate = x.sr / FrameHop / (FrameSize * x.sr)   # getfrate: 1/(fsize·fhop)
        v = _flux_median(v, Int(round(medw * frate)), meds)
    end
    if onoff(Halfwave)
        v = max.(v, 0.0)
    end
    return Flux(v, t)
end

"""Validate MATLAB `Median=[window scale]`; returns `(window, scale)`."""
function _flux_median_args(median)
    m = if median isa AbstractVector
        median
    elseif median isa AbstractMatrix && size(median) in ((1, 2), (2, 1))
        vec(median)                      # MATLAB [w s] is a 1×2 row vector
    else
        throw(ArgumentError(
            "Miningsuite.sig.flux: 'Median' must be a 2-element numeric " *
            "vector [window scale], as in MATLAB."))
    end
    (Base.length(m) == 2 && all(isfinite, Float64.(m))) || throw(ArgumentError(
        "Miningsuite.sig.flux: 'Median' must be a 2-element numeric vector " *
        "[window scale], as in MATLAB."))
    w, s = Float64(m[1]), Float64(m[2])
    w < 0 && throw(ArgumentError(
        "Miningsuite.sig.flux: 'Median' window must be non-negative."))
    return w, s
end

"""
    _sig_flux_curve(x; fsize, fhop, inc, dist) -> (v, t)

The distance part of MATLAB `sig.flux` (before the "after" stage):
frame-to-frame `pdist` of the STFT magnitude (`dist` = `"euclidean"` or
`"city"`, one-sided when `inc`).
"""
function _sig_flux_curve(x; fsize, fhop, inc, dist)
    if !inc && dist in ("euclidean", "city")
        # the validated parent implementations
        if dist == "euclidean"
            return _flux(x; fsize = fsize, fhop = fhop)
        end
        S, _ = _stft(x; fsize = fsize, fhop = fhop)
        return _pdist_curve(S, :manhattan), _flux_time(fsize, fhop, size(S, 2), x.sr)
    end
    # Inc / non-default metric: recompute frame by frame
    S, _ = _stft(x; fsize = fsize, fhop = fhop)
    nf = size(S, 2)
    l = size(S, 1)
    v = zeros(nf - 1)
    @inbounds @views for i in 1:nf-1
        a, b = S[:, i], S[:, i+1]
        if inc
            d = max.(0.0, b .- a)
            v[i] = dist == "city" ? Base.sum(d) : Base.sqrt(Base.sum(d .^ 2))
        else
            d = abs.(b .- a)
            v[i] = dist == "city" ? Base.sum(d) : Base.sqrt(Base.sum(d .^ 2))
        end
    end
    return v, _flux_time(fsize, fhop, nf, x.sr)
end

"""Time axis of the flux curve: first sample at `fsize/2 + fhop·fsize`,
then spaced by one hop (MATLAB `sig.flux` Sstart/Srate convention).

Bit-identical to MATLAB's `sig.Signal` xdata: x(k) = (k + Sstart·Srate)·(1/Srate),
Sstart = fsize/2 + hop, Srate = frate = sr/fhop/(fsize·sr), evaluated element
by element (a lazy range would differ by 1 ulp at ~30% of the points)."""
function _flux_time(fsize, fhop, nf, sr)
    frate = sr / fhop / (fsize * sr)
    s0 = (fsize / 2 + fhop * fsize) * frate
    invr = 1 / frate
    t = Vector{Float64}(undef, nf - 1)
    @inbounds for k in 0:nf-2
        t[k + 1] = (k + s0) * invr
    end
    return t
end

"""Frame-to-frame `pdist` curve (full, two-sided distance)."""
function _pdist_curve(S, metric)
    nf = size(S, 2)
    v = zeros(nf - 1)
    @inbounds @views for i in 1:nf-1
        d = abs.(S[:, i+1] .- S[:, i])
        v[i] = metric == :manhattan ? Base.sum(d) : Base.sqrt(Base.sum(d .^ 2))
    end
    return v
end

# ===========================================================================
# Spectral features
# ===========================================================================

"""
    centroid(x; Input="Direct", Across="", Frame=false, FrameSize=0.05,
             FrameHop=0.5)

Centroid of a signal, of its distribution, or of its spectrum.
MATLAB counterpart: `sig.centroid`. With `Input="Spectrum"` (or when the
input is a `Spectrum`) the result is the spectral centroid.
"""
function centroid(x; Input = "Direct", Across = "", Frame = false,
                  FrameSize = 0.05, FrameHop = 0.5)
    api_check("sig.centroid", "Across", Across, "")
    if x isa Spectrum || uppercase(string(Input)) == "SPECTRUM"
        S, f = as_spectrum(x)
        y = frame_wise(v -> Base.sum(v .* f) / max(Base.sum(v), 1e-16), S)
        if S isa AbstractMatrix
            hop = FrameHop * FrameSize
            t = (0:size(S, 2)-1) .* hop
        else
            t = (0:Base.length(y)-1)
        end
        return Envelope(y, t)
    end
    x = as_signal(x)
    if onoff(Frame)
        F = _frame(x; fsize = FrameSize, fhop = FrameHop)
        y = frame_wise(v -> Base.sum(v .* (1:Base.length(v))) /
                              max(Base.sum(v), 1e-16), F)
        hop = FrameHop * FrameSize
        return Envelope(y, (0:size(F, 2)-1) .* hop)
    end
    return _centroid(x)
end

"""
    sig.rolloff(x; Threshold = 85)

Spectral roll-off frequency (MATLAB `sig.rolloff`). `Threshold` is the
percentage of total spectral energy (MATLAB default 85, i.e. 85%).
"""
function rolloff(x; Threshold = 85)
    S, f = as_spectrum(x)
    if S isa AbstractMatrix
        return frame_wise(v -> _rolloff(v, f; p = Threshold / 100), S)
    end
    return _rolloff(S, f; p = Threshold / 100)
end

"""
    spread(x; Frame=false, FrameSize=0.05, FrameHop=0.5)

Spectral spread (MATLAB `sig.spread`). With `Frame=true`, the signal is
framed (windowed) and the spread of each per-frame spectrum is returned
as an `Envelope`, matching MATLAB's `sig.spread(x, 'frame', on)`.
"""
function spread(x; Frame = false, FrameSize = 0.05, FrameHop = 0.5)
    if x isa Signal && onoff(Frame)
        sr = x.sr
        F = _frame(x; fsize = FrameSize, fhop = FrameHop)
        y = frame_wise(v -> _spread(_spectrum(Signal(v, sr))...), F)
        hop = FrameHop * FrameSize
        return Envelope(y, (0:size(F, 2)-1) .* hop)
    end
    S, f = as_spectrum(x)
    if S isa AbstractMatrix
        return frame_wise(v -> _spread(v, f), S)
    end
    return _spread(S, f)
end

"""Spectral flatness (MATLAB `sig.flatness`)."""
function flatness(x)
    S, _f = as_spectrum(x)
    if S isa AbstractMatrix
        return frame_wise(v -> _flatness(v), S)
    end
    return _flatness(S)
end

"""
    rms(x; Median=0, Frame=false, FrameSize=0.05, FrameHop=0.5)

Root-mean-square. MATLAB counterpart: `sig.rms`.
Note: as in the MATLAB reference implementation, the default (non-median)
result is `sqrt(sum(x.^2))` of the whole signal. With `Frame=true` the
framed version matches MATLAB `mirrms`: rectangular (unwindowed) frames
and true RMS per frame, `sqrt(sum(x²)/l)`.
"""
function rms(x; Median = 0, Frame = false, FrameSize = 0.05, FrameHop = 0.5)
    x = as_signal(x)
    # NOTE: bare `median`/`sum` in this module resolve to the MATLAB
    # operators (which take a Signal) — use the qualified Statistics/Base
    # versions for plain vectors.
    f(v) = onoff(Median) ? Base.sqrt(Statistics.median(v.^2)) :
                      Base.sqrt(Base.sum(v.^2))
    if onoff(Frame)
        # MATLAB `mirrms`: rectangular frames, true RMS = sqrt(sum(x²)/l).
        F = _frame(x; fsize = FrameSize, fhop = FrameHop, window = :rect)
        g(v) = onoff(Median) ? Base.sqrt(Statistics.median(v.^2)) :
                           Base.sqrt(Statistics.mean(v.^2))
        y = frame_wise(g, F)
        hop = FrameHop * FrameSize
        return Envelope(y, (0:size(F, 2)-1) .* hop)
    end
    return f(x.data)
end

"""Spectral entropy (MATLAB `sig.entropy`)."""
entropy(x) = spectralentropy(as_signal(x))

"""Spectral kurtosis (MATLAB `sig.kurtosis`)."""
kurtosis(x) = spectralkurtosis(as_signal(x))

"""Spectral skewness (MATLAB `sig.skewness`)."""
skewness(x) = spectralskewness(as_signal(x))

"""Median of the samples (MATLAB `sig.median`)."""
median(x) = sigmedian(as_signal(x))

"""Mean of the samples (MATLAB `sig.mean`)."""
mean(x) = sigmean(as_signal(x))

"""Standard deviation (MATLAB `sig.std`)."""
std(x) = sigstd(as_signal(x))

"""L2 norm (MATLAB `sig.norm`)."""
norm(x) = signorm(as_signal(x))

"""Cumulative sum (MATLAB `sig.cumsum`)."""
cumsum(x) = sigcumsum(as_signal(x))

"""Sum of the samples (MATLAB `sig.sum`)."""
sum(x) = sigsum(as_signal(x))

"""
    histogram(x; Bins=10, Integer=false)

Histogram of the samples. MATLAB counterpart: `sig.histogram`.
"""
histogram(x; Bins = 10, Integer = false) =
    signalhistogram(as_signal(x); bins = Bins, integer = onoff(Integer))

"""
    zerocross(x; Per="second", Dir="one")

Number of zero-crossings per second. MATLAB counterpart: `sig.zerocross`.
"""
function zerocross(x; Per = "second", Dir = "one")
    per = uppercase(Per) == "SAMPLE" ? :sample : :second
    dir = uppercase(Dir) == "BOTH" ? :both : :one
    return zerocrossing(as_signal(x); per = per, dir = dir)
end

"""Length of the signal (MATLAB `sig.length`)."""
length(x; unit::Symbol = :second) = siglength(as_signal(x); unit = unit)

# ===========================================================================
# sig.peaks
# ===========================================================================

"""
    peaks(y; xaxis=nothing, Total=Inf, NoBegin=0, NoEnd=0,
          Order="Amplitude", Valleys=0, Contrast=0.1, SelectFirst=0,
          Threshold=NaN, Interpol="Quadratic", Reso=0, First=0,
          logsc="Lin", Normalize="Global", Extract=0, Only=0)

Peak picking. MATLAB counterpart: `sig.peaks`.
`y` may be a `Signal`, a `(y, x)` time series, or a plain vector.
Returns a [`Peaks`](@ref) object: `y, x = sig.peaks(...)` yields the peak
values and positions (MATLAB semantics); `peaks.index` gives the 1-based
indices in the input.
"""
function peaks(y; xaxis = nothing, Total = Inf, NoBegin = 0, NoEnd = 0,
               Order = "Amplitude", Valleys = 0, Contrast = 0.1,
               SelectFirst = 0, Threshold = NaN, Interpol = "Quadratic",
               Reso = 0, First = 0, logsc = "Lin", Normalize = "Global",
               Extract = 0, Only = 0)
    api_check("sig.peaks", "logsc", logsc, "Lin")
    api_check("sig.peaks", "Extract", Extract, 0)
    api_check("sig.peaks", "Only", Only, 0)
    yv, xv = as_timeseries(y)
    order = uppercase(string(Order)) == "ABSCISSA" ? :abscissa : :amplitude
    normal = uppercase(string(Normalize)) == "LOCAL" ? :local :
             (uppercase(string(Normalize)) == "NO" ? :none : :global)
    pk = _peaks(
        yv;
        xaxis = xaxis === nothing ? xv : xaxis,
        total = Total,
        contrast = Contrast,
        threshold = Threshold,
        order = order,
        valleys = onoff(Valleys),
        nobegin = onoff(NoBegin),
        noend = onoff(NoEnd),
        interpol = !isempty(string(Interpol)) &&
                   uppercase(string(Interpol)) == "QUADRATIC",
        normalize = normal,
        reso = Reso,
        resofirst = onoff(First))
    return Peaks(pk.index, pk.pos, pk.val)
end

# ===========================================================================
# sig.autocor / sig.cepstrum / sig.crosscor
# ===========================================================================

"""
    autocor(x; Min=0, Max=Inf, scale="coeff", Generalized=2, Halfwave=0,
            Enhanced=nothing, Freq=0, Window=NaN, NormalWindow="On")

Autocorrelation. MATLAB counterpart: `sig.autocor`.
`Generalized` is the generalized-autocorrelation exponent (`p`).
Returns an [`Autocor`](@ref) object; iteration yields `(c, lags)` with lags
in seconds.
"""
function autocor(x; Min = 0, Max = Inf, scale = "coeff",
                 Generalized = 2, Halfwave = 0, Enhanced = nothing, Freq = 0,
                 Window = NaN, NormalWindow = "On")
    api_check("sig.autocor", "Freq", Freq, 0)
    api_check("sig.autocor", "Window", Window, NaN)
    api_check("sig.autocor", "NormalWindow", NormalWindow, "On")
    x = as_signal(x)
    # MATLAB default `scale` is 'coeff' (normalised); compare case-insensitively.
    coeff = lowercase(string(scale)) == "coeff"
    c, lags = _autocor(
        x.data;
        tmin = Min, tmax = Max,
        gener = Generalized,
        sampling = 1 / x.sr,   # Min/Max are seconds (MATLAB units)
        coeff = coeff)
    if onoff(Halfwave)
        c = max.(c, 0)
    end
    if Enhanced !== nothing
        # MATLAB: `Enhanced=1` (keydefault) means the default `2:10`; a
        # vector is used as-is (applied when the highest factor > 1).
        e = Enhanced == 1 ? (2:10) : Enhanced
        if maximum(Int.(e)) > 1
            c = enhance_autocor(c, lags; e = e)
        end
    end
    return Autocor(c, lags)
end

"""
    cepstrum(x; Min=0.0002, Max=0.05, Freq=0, Complex=0)

Cepstrum (log-spectrum FFT). MATLAB counterpart: `sig.cepstrum`.
With `Complex=1` returns `(magnitude, phase)`.
"""
function cepstrum(x; Min = 0.0002, Max = 0.05, Freq = 0, Complex = 0)
    api_check("sig.cepstrum", "Freq", Freq, 0)
    complex = onoff(Complex)
    if x isa Signal
        sr = Float64(x.sr)
        out = _cepstrum(x; min = Min, max = Max, complex = complex)
        # real cepstrum keeps L-1 bins at most; complex keeps L
        L = complex ? Base.length(_complex_spectrum(x)) :
                    Base.length(_spectrum(x)[1]) - 1
    else
        S, _f = as_spectrum(x)
        v = S isa AbstractMatrix ? S[:, 1] : S
        complex && throw(ArgumentError(
            "sig.cepstrum: Complex=1 requires a Signal input (the complex " * 
            "cepstrum needs the spectrum phase)"))
        sr = x isa Spectrum && x.sr > 0 ? x.sr : 1.0
        out = _cepstrum(v, sr; min = Min, max = Max)
        L = Base.length(v) - 1
    end
    # quefrency axis: the parent extracts the bins [ceil(Min*sr)+1 : len]
    # of the (mirrored) DFT with len = min(ceil(Max*sr), L), i.e. the lags
    # start at ceil(Min*sr) samples.
    st = Base.min(ceil(Int, Min * sr) + 1, Base.min(ceil(Int, Max * sr), L))
    n = out isa Tuple ? Base.length(out[1]) : Base.length(out)
    lags = ((st - 1) .+ (0:n-1)) ./ sr
    if out isa Tuple
        return (Cepstrum(out[1], lags), Cepstrum(out[2], lags))
    end
    return Cepstrum(out, lags)
end

"""
    crosscor(x; Max=Inf, scale="coeff", Halfwave=0)

Cross-correlation (autocorrelation of the signal with itself).
MATLAB counterpart: `sig.crosscor`. `Max` in seconds (default Inf).
"""
function crosscor(x; Max = Inf, scale = "coeff", Halfwave = 0)
    api_check("sig.crosscor", "Halfwave", Halfwave, 0)
    x = as_signal(x)
    c, lags = _crosscor(x; maxt = Max,
                                   scale = lowercase(string(scale)) == "coeff" ? :coeff : :none)
    if onoff(Halfwave)
        c = max.(c, 0)
    end
    return Crosscor(c, lags)
end

# ===========================================================================
# sig.simmatrix
# ===========================================================================

"""
    simmatrix(x; FrameSize=0.05, FrameHop=1.0, Distance="cosine",
              Similarity="oneminus", Dissimilarity=0, Width=Inf, Filter=0,
              View="Standard", Half=0, Warp=0, Cluster=0)

Similarity/dissimilarity matrix between STFT frames (a full port of the
computation of `sig.simmatrix`):

* `Distance` — `"cosine"` (default), `"euclidean"`, `"cityblock"`,
  `"correlation"`, `"chebychev"`, `"hamming"`, `"jaccard"` or `"spearman"`.
* `Similarity` — `"oneminus"` (default, `1-d`), `"exponential"`, or a
  univariate function applied element-wise to the distance.  Ignored when
  `Dissimilarity` is on.
* `Dissimilarity` — return the raw distance instead of the similarity.
* `Width` — `Inf` (default, full matrix) or a positive number: a finite width
  keeps a Hanning-tapered band around the diagonal (Standard view) or limits
  the TimeLag width.
* `Filter` — when on, forces the `TimeLag` view.
* `View` — `"Standard"` (default, also `"Horizontal"`) or `"TimeLag"`.
* `Half` — keep the upper triangle (Standard) / one side (TimeLag).

`x` may also be a [`Simmatrix`](@ref) (re-application, as in MATLAB).
`Warp` and `Cluster` are display/annotation options without a numerical
effect here and must stay at their defaults.
Returns a [`Simmatrix`](@ref) carrying the `similarity`, `view`, `half` and
`diagwidth` metadata.
"""
function simmatrix(x; FrameSize = 0.05, FrameHop = 1.0,
                   Distance = "cosine", Similarity = "oneminus",
                   Dissimilarity = 0, Width = Inf, Filter = 0,
                   View = "Standard", Half = 0, Warp = 0, Cluster = 0)
    api_check("sig.simmatrix", "Warp", Warp, 0)
    api_check("sig.simmatrix", "Cluster", Cluster, 0)
    dist = _simmatrix_distance_symbol(Distance)
    view = _simmatrix_view_symbol(View, Filter)
    dissim = onoff(Dissimilarity)
    half = onoff(Half)
    if x isa Simmatrix
        # re-application: the columns of the existing matrix are the frames
        D = _simmatrix(x.S; distance = dist, K = Width, view = view,
                       half = half, dissimilar = dissim, simf = Similarity)
        return Simmatrix(D, _simmatrix_simflag(dissim, Similarity), view, half,
                         _simmatrix_diagwidth(Width), x.sr)
    end
    x = as_signal(x)
    D = _simmatrix(
        x; fsize = FrameSize, fhop = FrameHop, distance = dist,
        K = Width, view = view, half = half, dissimilar = dissim,
        simf = Similarity)
    return Simmatrix(D, _simmatrix_simflag(dissim, Similarity), view, half,
                     _simmatrix_diagwidth(Width), 1.0 / (FrameHop * FrameSize))
end

"""Map a MATLAB `Distance` string to a metric symbol."""
function _simmatrix_distance_symbol(d)
    s = lowercase(string(d))
    for m in (:cosine, :euclidean, :cityblock, :correlation, :chebychev,
              :hamming, :jaccard, :spearman)
        s == string(m) && return m
    end
    error("simmatrix: unknown Distance '$(d)' (supported: cosine, euclidean, " *
          "cityblock, correlation, chebychev, hamming, jaccard, spearman)")
end

"""Map a MATLAB `View` string (+ `Filter`) to a view symbol."""
function _simmatrix_view_symbol(v, filter)
    onoff(filter) && return :timelag
    s = lowercase(string(v))
    return s in ("timelag", "l") ? :timelag : :standard
end

"""The `diagwidth` stored on the result: the odd-ified `Width` (Inf stays Inf)."""
_simmatrix_diagwidth(K) = isinf(K) ? Inf : 2 * floor(Int, K / 2) + 1

"""The `similarity` metadata: 0 for a raw distance, otherwise the name of the
similarity function applied."""
function _simmatrix_simflag(dissim, simf)
    dissim && return 0
    simf isa Function && return 1
    s = lowercase(string(simf))
    return s == "similarity" ? "oneminus" : s
end

# ===========================================================================
# sig.envelope
# ===========================================================================

"""
    envelope(x; Method="Filter", Hilbert=0, Decim=0, FilterType="IIR",
             Tau=0.02, CutOff=0, Down=missing, UpSample=0, Complex=0,
             PowerSpectrum=0, TimeSmooth=0, SpectroFrame=0.05, Sampling=0,
             Halfwave=0, Center=0, HalfwaveCenter=0, Log=0, MinLog=0,
             Power=0, Diff=0, HalfwaveDiff=0, Smooth=0, Gauss=0, Normal=0)

Envelope. MATLAB counterpart: `sig.envelope`.
Returns an [`Envelope`](@ref) object; iteration yields `(y, t)`.
"""
function envelope(x; Method = "Filter", Hilbert = 0, Decim = 0,
                  FilterType = "IIR", Tau = 0.02, CutOff = 0, Down = missing,
                  UpSample = 0, Complex = 0, PowerSpectrum = 0,
                  TimeSmooth = 0, SpectroFrame = 0.05, Sampling = 0,
                  Halfwave = 0, Center = 0, HalfwaveCenter = 0, Log = 0,
                  MinLog = 0, Power = 0, Diff = 0, HalfwaveDiff = 0,
                  Smooth = 0, Gauss = 0, Normal = 0)
    api_check("sig.envelope", "Complex", Complex, 0)
    api_check("sig.envelope", "PowerSpectrum", PowerSpectrum, 0)
    api_check("sig.envelope", "TimeSmooth", TimeSmooth, 0)
    api_check("sig.envelope", "Sampling", Sampling, 0)
    api_check("sig.envelope", "HalfwaveCenter", HalfwaveCenter, 0)
    api_check("sig.envelope", "MinLog", MinLog, 0)
    api_check("sig.envelope", "Power", Power, 0)
    api_check("sig.envelope", "Normal", Normal, 0)
    api_check("sig.envelope", "SpectroFrame", SpectroFrame, 0.05)
    x = as_signal(x)
    ft = uppercase(string(FilterType))
    ft in ("IIR", "HALFHANN", "BUTTER") ||
        throw(ArgumentError(
            "Miningsuite.sig.envelope: FilterType must be \"IIR\", \"HalfHann\" or \"Butter\" " *
            "(got $(repr(FilterType)))"))
    d = _envelope(
        x;
        method = uppercase(string(Method)) == "SPECTRO" ? :Spectro : :Filter,
        hilb = onoff(Hilbert),
        tau = Tau,
        filter = ft == "HALFHANN" ? :HalfHann : ft == "BUTTER" ? :Butter : :IIR,
        cutoff = CutOff > 0 ? CutOff : 37.0,
        decim = Int(Decim),
        down = Down,
        up = Int(UpSample),
        hwr = onoff(Halfwave),
        center = onoff(Center),
        oplog = onoff(Log),
        diff = onoff(Diff),
        diffhwr = onoff(HalfwaveDiff),
        smooth = Int(Smooth),
        gauss = Gauss)
    return Envelope(d.ydata, d.xdata)
end

# ===========================================================================
# sig.frame / sig.filterbank
# ===========================================================================

"""
    frame(x; FrameSize=0.05, FrameHop=0.5, Window="hamming")

Framing. MATLAB counterpart: `sig.frame`. Returns the (windowed) frame
matrix (frame length × number of frames).
"""
function frame(x; FrameSize = 0.05, FrameHop = 0.5, Window = "hamming")
    x = as_signal(x)
    return _frame(x; fsize = FrameSize, fhop = FrameHop,
                             window = _win(Window))
end

"""
    filterbank(x; CutOff=nothing, Hop=1, Order=4, NbChannels=0,
               Channel=nothing)

Filterbank. MATLAB counterpart: `sig.filterbank`.
`CutOff` is the vector of channel cut-off frequencies (Hz).
"""
function filterbank(x; CutOff = nothing, Hop = 1, Order = 4, NbChannels = 0,
                    Channel = nothing)
    api_check("sig.filterbank", "Hop", Hop, 1)
    api_check("sig.filterbank", "NbChannels", NbChannels, 0)
    api_check("sig.filterbank", "Channel", Channel, nothing)
    x = as_signal(x)
    if CutOff === nothing
        return _filterbank(x; type = :mel, bands = 20)
    end
    return _sig_filterbank_iir(x.data, x.sr, collect(Float64, CutOff);
                                          order = Order)
end

# ===========================================================================
# sig.events / sig.novelty / sig.segment
# ===========================================================================

"""
    events(x; Method="Spectro", FrameSize=0.1, FrameHop=0.1,
           PowerSpectrum=1, SpectroFrame=NaN, TimeSmooth=0,
           FilterType="IIR", Tau=0.02, CutOff=37.0, Decim=0, Hilbert=0,
           SpectralFlux=0, Inc=1, Power=0, Diff=0, HalfwaveDiff=0,
           Smooth=0, HalfwaveCenter=0, Normal=1, Log=0, Center=0, MinLog=0,
           Contrast=0.01, Threshold=0.0, Valleys=0, Single=0, Detect="Peaks")

Event detection. MATLAB counterpart: `sig.events`.
Returns `(times, curve, rate)`: event times (s), the onset curve, its rate.

Curve: `Method` "Spectro"/"Filter"; Spectro options `FrameSize`, `FrameHop`
(or `SpectroFrame=[size hop]`), `PowerSpectrum`, `TimeSmooth`; Filter
options `FilterType`, `Tau`, `CutOff`, `Decim`, `Hilbert`; `SpectralFlux`
adds a flux (`Inc` = positive-part, MATLAB default 1).
Post-options (MATLAB order): `Power`, `Diff`, `HalfwaveDiff`, `Smooth`,
`HalfwaveCenter`, `Normal` (default 1), `Log`, `Center`, `MinLog`.
Peaks: `Contrast`, `Threshold`, `Valleys`/`Detect`, `Single`.
Not implemented: `Envelope`, `PreSilence`, `PostSilence`, `Down`,
`Sampling`, `UpSample`, `Complex`, `Median`, `Halfwave`, `Novelty`,
`KernelSize` (throws if set to a non-default value).
"""
function events(x; Method = "Spectro", FrameSize = 0.1, FrameHop = 0.1,
                PowerSpectrum = 1, SpectroFrame = NaN, TimeSmooth = 0,
                FilterType = "IIR", Tau = 0.02, CutOff = 37.0,
                Decim = 0, Hilbert = 0, SpectralFlux = 0, Inc = 1,
                Power = 0, Diff = 0, HalfwaveDiff = 0, Smooth = 0,
                HalfwaveCenter = 0, Normal = 1, Log = 0, Center = 0,
                MinLog = 0, Contrast = 0.01, Threshold = 0.0, Valleys = 0,
                Single = 0, Detect = "Peaks",
                Envelope = NaN, PreSilence = 0, PostSilence = 0,
                Down = NaN, Sampling = 0, UpSample = 0, Complex = 0,
                Median = [0.2, 1.3], Halfwave = 1, Novelty = 0,
                KernelSize = 0)
    api_check("sig.events", "Envelope", Envelope, NaN)
    api_check("sig.events", "PreSilence", PreSilence, 0)
    api_check("sig.events", "PostSilence", PostSilence, 0)
    api_check("sig.events", "Down", Down, NaN)
    api_check("sig.events", "Sampling", Sampling, 0)
    api_check("sig.events", "UpSample", UpSample, 0)
    api_check("sig.events", "Complex", Complex, 0)
    api_check("sig.events", "Median", Median, [0.2, 1.3])
    api_check("sig.events", "Halfwave", Halfwave, 1)
    api_check("sig.events", "Novelty", Novelty, 0)
    api_check("sig.events", "KernelSize", KernelSize, 0)

    x = as_signal(x)
    meth = uppercase(string(Method))
    if !(meth in ("SPECTRO", "FILTER", "FLUX"))
        throw(ArgumentError(
            "Miningsuite.sig.events: Method must be \"Spectro\" or \"Filter\" " *
            "(got $(repr(Method)))"))
    end
    m = meth == "FILTER" ? :filter : (meth == "FLUX" ? :flux : :spectro)

    # SpectroFrame [size hop] overrides FrameSize/FrameHop.
    fsize, fhop = FrameSize, FrameHop
    if SpectroFrame isa AbstractVector && length(SpectroFrame) == 2 &&
       !isnan(SpectroFrame[1]) && !isnan(SpectroFrame[2])
        fsize, fhop = SpectroFrame[1], SpectroFrame[2]
    end

    # TimeSmooth / Smooth: MATLAB keydefault (10 / 30) on Boolean-on.
    ts = TimeSmooth > 1 ? TimeSmooth : (onoff(TimeSmooth) ? 10 : 0)
    sm = Smooth > 1 ? Smooth : (onoff(Smooth) ? 30 : 0)

    ft = uppercase(string(FilterType))
    if !(ft in ("IIR", "HALFHANN", "BUTTER"))
        throw(ArgumentError(
            "Miningsuite.sig.events: FilterType must be \"IIR\", \"HalfHann\" " *
            "or \"Butter\" (got $(repr(FilterType)))"))
    end
    fsym = ft == "HALFHANN" ? :HalfHann : (ft == "BUTTER" ? :Butter : :IIR)

    det = uppercase(string(Detect))
    if !(det in ("", "PEAKS", "VALLEYS", "NO", "OFF"))
        throw(ArgumentError(
            "Miningsuite.sig.events: Detect must be \"Peaks\" or \"Valleys\" " *
            "(got $(repr(Detect)))"))
    end

    return _events(
        x; method = m, fsize = fsize, fhop = fhop,
        power = onoff(PowerSpectrum),
        filter = fsym, tau = Tau, cutoff = CutOff,
        hilb = onoff(Hilbert), decim = Int(Decim), timesmooth = Int(ts),
        fluxadd = onoff(SpectralFlux), fluxinc = onoff(Inc),
        pow2 = onoff(Power), diff = onoff(Diff),
        diffhwr = onoff(HalfwaveDiff), smooth = Int(sm),
        chwr = onoff(HalfwaveCenter), normal = onoff(Normal),
        oplog = onoff(Log), center = onoff(Center), minlog = MinLog,
        contrast = Contrast, threshold = Threshold,
        valleys = onoff(Valleys) || det == "VALLEYS",
        single = onoff(Single))
end

"""
    novelty(x; FrameSize=0.05, FrameHop=1.0, Distance="cosine", 
            K=Inf, Similarity="exponential", View="Standard", 
            Half=true, Normal=true)

Frame novelty score. MATLAB counterpart: `sig.novelty`.

Parameters:
* `K` / `Width` / `KernelSize` — kernel size (Inf for full lookback, default
  Inf; finite K forces `Half=false` and the TimeLag view, as in MATLAB)
* `Similarity` / `Measure` — similarity function (default "exponential",
  the MATLAB default; or "oneminus", or a Function)
* `View` — matrix view ("Standard" default, "TimeLag", "Horizontal")
* `Half` — keep half the matrix (Boolean, default true; ignored for finite K)
* `Normal` — kept for API compatibility (a no-op, as in MATLAB)
"""
function novelty(x; FrameSize = 0.05, FrameHop = 1.0, Distance = "cosine",
                 K = Inf, Similarity = "exponential", View = "Standard",
                 Half = true, Normal = true)
    x = as_signal(x)
    dist = _simmatrix_distance_symbol(Distance)
    view_sym = _simmatrix_view_symbol(View, 0)
    return _novelty(x; fsize = FrameSize, fhop = FrameHop, distance = dist,
                    K = K, simf = Similarity, view = view_sym,
                    half = onoff(Half), normal = onoff(Normal))
end

"""
    segment(x, times)

Cut a signal at the given times (seconds). MATLAB counterpart:
`sig.segment`. Returns a vector of `Signal`.
"""
segment(x, times) = _segment(as_signal(x), times)

# ===========================================================================
# sig framework objects (data / compute / options / operate / units)
# ===========================================================================

"""Apply an algorithm to data (MATLAB `sig.compute`)."""
compute(algo, ydata) = _sigcompute(algo, ydata)

"""Build an options struct (MATLAB `sig.options`)."""
options(specif, args, name) = _sig_options(specif, args, name)

"""Generic operator engine (MATLAB `sig.operate`)."""
function operate(pack, name, specif, init, main, after, argin;
                 combine = "no", extensive = false, variable_options = false)
    return _sig_operate(pack, name, specif, init, main, after, argin;
                                   combine = combine, extensive = extensive,
                                   variable_options = variable_options)
end

"""Data object constructor (MATLAB `sig.data`)."""
data(content; dims = String[], layers = 1, multioutput = 0) =
    _sig_data(content; dims = dims, layers = layers,
                         multioutput = multioutput)

"""Unit object (MATLAB `sig.unit`)."""
unit(name, origin = 0, rate = 0; generator = nothing, finder = nothing) =
    _sig_unit(name, origin, rate; generator = generator, finder = finder)

"""Subunit object (MATLAB `sig.subunit`)."""
subunit(dimname, unitname, converter; parameter = NaN) =
    _sig_subunit(dimname, unitname, converter; parameter = parameter)

"""Axis object (MATLAB `sig.axis`)."""
axis(name, start; unit = nothing, subunit = nothing) =
    _sig_axis(name, start; unit = unit, subunit = subunit)

"""Position object (MATLAB `sig.position`)."""
position(index) = _sig_position(index)

"""Defaults store (MATLAB `sig.defaults`)."""
defaults() = _sig_defaults()

"""Synchronization object (MATLAB `sig.sync`)."""
sync(args...; kwargs...) = _sig_sync(args...; kwargs...)

# ===========================================================================
# sig I/O and utilities
# ===========================================================================

"""Read a sound file (WAV, MP3, AIFF, FLAC, OGG, …; MATLAB `sig.read`). Alias of [`loadwav`](@ref)."""
read(path::AbstractString) = sigread(path)

"""Save a signal (MATLAB `sig.save`)."""
save(path::AbstractString, x::Signal) = sigsave(path, x)

"""Play a signal (MATLAB `sig.play`). No-op without audio output."""
play(x::Signal; block::Bool = false) = sigplay(x; block = block)

"""Extract the data array from an operator result (MATLAB `sig.getdata`)."""
getdata(d) = _getdata(d)

"""Frame length (MATLAB `sig.getflength`)."""
getflength(sr::Int, fsize::Real, fsizeunit::Symbol = :second) =
    _getflength(sr, fsize, fsizeunit)

"""Frame rate (MATLAB `sig.getfrate`)."""
getfrate(sr::Int, fhop::Real, fhopunit::Symbol = :ratio,
         fsize::Real = 0.05, fsizeunit::Symbol = :second) =
    _getfrate(sr, fhop, fhopunit, fsize, fsizeunit)

"""Warn (MATLAB `sig.warning`)."""
warning(operator::AbstractString, message::AbstractString) =
    _sig_warning(operator, message)

"""Recently evaluated design (MATLAB `sig.recent`)."""
recent(d = nothing) = _sig_recent(d)

"""Evaluate every operator of a design (MATLAB `sig.evaleach`)."""
evaleach(design, x; chunk::Int = 0) = _evaleach(design, x; chunk = chunk)

end # module sig
