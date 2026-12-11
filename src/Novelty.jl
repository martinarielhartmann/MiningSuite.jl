# Novelty.jl — onset-detection-function battery ported from MIRtoolbox:
#   mirlowenergy (lowenergy), mirfdw (fdw), mirregularity (regularity),
#   mirbeatspectrum (beatspectrum), mirharmonicity (harmonicity),
#   mirinharmonicity (inharmonicity), mironsets (mir_onsets, multi-strategy
#   onset detection with attack/decay), mirstat (stat_curve).
#
# All curve-returning functions return `(curve, t)` with `t` the time axis
# in seconds, matching the codebase convention.

using LinearAlgebra

# ===========================================================================
# mirlowenergy
# ===========================================================================

"""
    lowenergy(x; threshold=NaN, fsize=0.05, fhop=0.5, asr=false)
        -> (curve, t)

Fraction of low-energy samples per frame (MIRtoolbox `mirlowenergy`).
For each frame (default 50 ms, 50 % overlap), the fraction of samples
whose amplitude (or squared amplitude with `asr = true`, the ASR variant)
is below `threshold`× the frame mean. `threshold` defaults to 1 (0.5 for
`asr`), as in MATLAB.
"""
function lowenergy(x::Signal; threshold::Real = NaN, fsize::Real = 0.05,
                   fhop::Real = 0.5, asr::Bool = false)
    sr = x.sr
    N = length(x.data)
    l = max(1, round(Int, fsize * sr))
    h = max(1, round(Int, fhop * l))
    nfr = max(0, div(N - l, h) + 1)
    thr = isnan(threshold) ? (asr ? 0.5 : 1.0) : threshold
    v = Vector{Float64}(undef, nfr)
    t = Vector{Float64}(undef, nfr)
    d = x.data
    for i in 1:nfr
        s = @view d[(i-1)*h+1:(i-1)*h+l]
        if asr
            e = s .^ 2
            v[i] = mean(e .< thr * mean(e))
        else
            v[i] = mean(s .< thr * mean(s))
        end
        t[i] = (i - 1) * h / sr + l / (2sr)
    end
    return (v, t)
end

# ===========================================================================
# mirfdw — filter dependent windowing
# ===========================================================================

const _FDW_BANDS = (
    (0.0, 50.0), (50.0, 100.0), (100.0, 200.0), (200.0, 400.0),
    (400.0, 800.0), (800.0, 1600.0), (1600.0, 3200.0), (3200.0, 6400.0),
    (6400.0, 12800.0), (12800.0, 22050.0))

# window length in seconds for the band (f1, f2) (MIRtoolbox `frameconfig`)
function _fdw_window(f1::Real, f2::Real)
    if f1 * f2 == 0
        return 100 / (f2 * 0.5)
    elseif f2 / f1 >= 1.1
        return 100 / sqrt(f1 * f2)
    else
        return 200 * (f2 + f1)
    end
end

"""
    fdw(x; method=:flux, order=4) -> (curves, rates, t)

Spectral sub-band features using Filter Dependent Windowing (MIRtoolbox
`mirfdw`). The signal is passed through ten octave bandpass filters
(0–50 … 12800–22050 Hz), and each band is framed with a window whose
length depends on the band's center frequency (100/√(f₁f₂) seconds for
octave bands, 200/f₂ for the 0–50 Hz band), with 50 % overlap. `method`
is the per-band operator: `:flux` (default, the one-sided spectral flux)
or `:rms` (short-time RMS).

Returns the per-band curves (a vector of 10 curves), the per-band frame
rates and the (shared) time axis of the first band.
"""
function fdw(x::Signal; method::Symbol = :flux, order::Int = 4)
    sr = x.sr
    nyq = sr / 2
    curves = Vector{Vector{Float64}}()
    rates = Vector{Float64}()
    t = Float64[]
    for (f1, f2) in _FDW_BANDS
        f2c = min(f2, nyq * 0.999)
        f1c = min(f1, f2c / 2)
        if f1c >= f2c || f2c <= 0
            push!(curves, Float64[])
            push!(rates, 0.0)
            continue
        end
        if f1c <= 0
            b, a = butter_ba(order, 2f2c / sr, 1)     # lowpass
        elseif f1c * 2 >= f2c
            b, a = butter_ba(order, 2f2c / sr, 2)     # highpass
        else
            b, a = butter_ba(order, [2f1c, 2f2c] / sr, 3)  # bandpass
        end
        y = df2t_filter(x.data, a, b)
        n = _fdw_window(f1c, f2c)
        l = max(8, round(Int, n * sr))
        h = max(1, div(l, 2))
        nf = max(0, div(length(y) - l, h) + 1)
        w = _window(:hann, l)
        nout = max(nf - (method == :flux ? 1 : 0), 0)
        c = Vector{Float64}(undef, nout)
        tt = Vector{Float64}(undef, nout)
        rate = sr / h
        if method == :rms
            @inbounds for i in 1:nf
                s = @view y[(i-1)*h+1:(i-1)*h+l]
                c[i] = sqrt(mean(s.^2))
                tt[i] = (i - 1) * h / sr + l / (2sr)
            end
        else
            # one-sided spectral flux of the band (50 % overlap STFT)
            nfft = numpow2(l)
            stf = fft_state(nfft)
            xp = stf.xp
            out = stf.out
            nbin = nfft >> 1 + 1
            prev = zeros(nbin)
            fill!(view(xp, (l+1):nfft), 0.0)
            @inbounds for i in 1:nf
                s = @view y[(i-1)*h+1:(i-1)*h+l]
                for k in 1:l
                    xp[k] = s[k] * w[k]
                end
                FFTW.mul!(out, stf.plan, xp)
                if i > 1
                    acc = 0.0
                    for k in 1:nbin
                        d = abs(out[k]) - prev[k]
                        acc += d > 0 ? d : 0.0
                    end
                    c[i-1] = acc
                    tt[i-1] = (i - 1) * h / sr + l / (2sr)
                end
                copyto!(prev, out)
            end
        end
        push!(curves, c)
        push!(rates, rate)
        if isempty(t)
            t = tt
        end
    end
    return (curves, rates, t)
end

# ===========================================================================
# mirregularity
# ===========================================================================

"""
    regularity(x; method="Jensen", contrast=0.01, fsize=0.05, fhop=0.5)
        -> (curve, t)

Spectral irregularity (MIRtoolbox `mirregularity`): the degree of
variation of the successive peaks of each frame's spectrum. `x` is an
audio [`Signal`](@ref) (framed with `fsize`/`fhop`) or a `(S, f)` pair —
a framed spectrum (frames × bins) and its frequency axis.

* `method = "Jensen"` (default, Jensen 1999):
  `sum((a(i+1) − a(i))²) / sum(a²)` over the sorted peak amplitudes;
* `method = "Krimphoff"` (Krimphoff et al. 1994):
  `log10(sum(|a(i) − mean(a(i−1), a(i), a(i+1))|))` over the middle peaks.
"""
function regularity(x; method::AbstractString = "Jensen",
                    contrast::Real = 0.01, fsize::Real = 0.05,
                    fhop::Real = 0.5)
    if x isa Signal
        S, f = stft(x; fsize = fsize, fhop = fhop)
    elseif x isa Tuple && length(x) == 2
        S, f = x
    else
        error("regularity: input must be a Signal or a (S, f) pair")
    end
    S = S isa Matrix{Float64} ? S : Matrix{Float64}(S)
    S = S'                      # frames × bins
    nf = size(S, 1)
    v = Vector{Float64}(undef, nf)
    for i in 1:nf
        row = S[i, :]
        # peak picking per frame (contrast on the local scale)
        mx = maximum(row)
        mn = minimum(row)
        rg = mx - mn
        rn = rg > 0 ? (row .- mn) ./ rg : row
        pk = findall(i2 -> i2 > 1 && i2 < length(rn) &&
                          rn[i2] > rn[i2-1] && rn[i2] >= rn[i2+1] &&
                          rn[i2] > contrast, eachindex(rn))
        if length(pk) < 2
            v[i] = 0.0
            continue
        end
        a = row[pk]
        if lowercase(String(method)) == "krimphoff" && length(a) >= 3
            avrg = (a[1:end-2] .+ a[2:end-1] .+ a[3:end]) / 3
            v[i] = log10(sum(abs.(a[2:end-1] .- avrg)))
        else
            v[i] = sum((a[2:end] .- a[1:end-1]).^2) / sum(a.^2)
        end
    end
    t = (0:nf-1) .* (fhop * fsize) .+ fsize / 2
    return (v, t)
end

# ===========================================================================
# mirbeatspectrum
# ===========================================================================

"""
    beatspectrum(x; distance="cosine", method="Autocor", maxtime=4.0)
        -> (curve, t)

Beat spectrum (MIRtoolbox `mirbeatspectrum`): the similarity between
frames separated by a given lag, computed on the MFCC coefficients
(ranks 8–30, 25 ms frame, 10 ms hop — the `mirbeatspectrum` defaults)
reduced to its first `maxtime` seconds.

* `method = "Autocor"` (default): for lag i, the mean of the
  elementwise product of the first l−i+1 rows with the last l−i+1 rows
  of the similarity matrix;
* `method = "Diag"`: the mean of the (i−1)-th diagonal.
"""
function beatspectrum(x::Signal; distance::AbstractString = "cosine",
                      method::AbstractString = "Autocor",
                      maxtime::Real = 4.0)
    C = mfcc(x; nbbands = 40, rank = 8:30, fsize = 0.025, fhop = 0.4)
    return _beatspectrum_core(C; distance = distance, method = method,
                              maxtime = maxtime, dt = 0.01)
end

function beatspectrum(C::AbstractMatrix{<:Real}; dt::Real = 0.01,
                      distance::AbstractString = "cosine",
                      method::AbstractString = "Autocor",
                      maxtime::Real = 4.0)
    return _beatspectrum_core(C; distance = distance, method = method,
                              maxtime = maxtime, dt = dt)
end

function _beatspectrum_core(C; distance, method, maxtime, dt)
    C = C isa Matrix{Float64} ? C : Matrix{Float64}(C)
    # trim to maxtime seconds (mirspectrum frames start at dt/2)
    l = min(size(C, 2), ceil(Int, (maxtime + dt / 2) / dt))
    l = max(l, 2)
    D = _simmatrix_core(C[:, 1:l]; distance = Symbol(lowercase(String(distance))),
                        K = Inf, view = :standard, half = false,
                        dissimilar = false, simf = "oneminus")
    S = D[:, 1:l]
    v = Vector{Float64}(undef, l)
    if lowercase(String(method)) == "diag"
        for i in 1:l
            v[i] = mean(diag(S, i - 1))
        end
    else
        for i in 1:l
            v[i] = mean(S[1:l-i+1, :] .* S[i:l, :])
        end
    end
    t = (0:l-1) .* dt
    return (v, t)
end

# ===========================================================================
# mirharmonicity / mirinharmonicity
# ===========================================================================

# per-frame peak picking + harmonic peak tracking: for each frame, the
# strongest peak is the fundamental; peaks near n·f0 (n = 1..nmax, within
# 50 cents) form the tracked harmonic series. Returns (allpk, hamps):
# per-frame vectors of all peak amplitudes and of the tracked harmonic
# peak amplitudes.
function _spec_harmonic_peaks(S::Matrix{Float64}, f::Vector{Float64};
                              contrast::Real = 0.01, nmax::Int = 20)
    nf = size(S, 2)
    allpk = Vector{Vector{Float64}}(undef, nf)
    hamps = Vector{Vector{Float64}}(undef, nf)
    for j in 1:nf
        col = S[:, j]
        rn = _local_norm(col)
        pk = findall(i -> i > 1 && i < length(rn) &&
                          rn[i] > rn[i-1] && rn[i] >= rn[i+1] &&
                          rn[i] > contrast, eachindex(rn))
        allpk[j] = col[pk]                  # all peak amplitudes
        if isempty(pk)
            hamps[j] = Float64[]
            continue
        end
        imax = pk[argmax(rn[pk])]
        f0 = f[imax]
        sel_a = Float64[]
        for n in 1:nmax
            ft = n * f0
            ft > f[end] && break
            # nearest peak within 50 cents of the harmonic position
            cents = 1200 * log2.(f ./ max.(ft, 1e-9))
            cands = findall(p -> abs(cents[p]) <= 50, pk)
            if isempty(cands)
                continue
            end
            p = cands[argmin(abs.(f[cands] .- ft))]
            push!(sel_a, col[p])
        end
        hamps[j] = sel_a
    end
    return (allpk, hamps)
end

# local (min-max) normalization of a vector
function _local_norm(v)
    mx = maximum(v)
    mn = minimum(v)
    rg = mx - mn
    return rg > 0 ? (v .- mn) ./ rg : v
end

"""
    harmonicity(x; harmonic=20, contrast=0.01, fsize=0.05, fhop=0.5)
        -> (harmonic_energy, inharmonic_energy, harmonicity, t)

Rohde's harmonicity (MIRtoolbox `mirharmonicity`): for each frame, the
energy of the peaks of the spectrum that belong to the tracked harmonic
series (up to `harmonic` partials) divided by the total peak energy.
`x` is an audio [`Signal`](@ref) or a `(S, f)` framed-spectrum pair.

Returns the per-frame harmonic energy, inharmonic energy and their ratio
(harmonicity), plus the time axis.
"""
function harmonicity(x; harmonic::Int = 20, contrast::Real = 0.01,
                     fsize::Real = 0.05, fhop::Real = 0.5)
    if x isa Signal
        S, f = stft(x; fsize = fsize, fhop = fhop)
        t = (0:size(S, 2)-1) .* (fhop * fsize) .+ fsize / 2
    elseif x isa Tuple && length(x) == 2
        S, f = x
        t = Float64[0.0; cumsum(fill(0.0, size(S, 2)-1))]
    else
        error("harmonicity: input must be a Signal or a (S, f) pair")
    end
    S = S isa Matrix{Float64} ? S : Matrix{Float64}(S)
    S = S'                     # frames × bins
    (allpk, hamps) = _spec_harmonic_peaks(S, Float64.(f);
                                          contrast = contrast,
                                          nmax = harmonic)
    nf = size(S, 1)
    he = Vector{Float64}(undef, nf)
    ie = Vector{Float64}(undef, nf)
    hi = Vector{Float64}(undef, nf)
    for j in 1:nf
        tot = sum(allpk[j].^2)
        a = hamps[j]
        if isempty(a)
            he[j] = 0.0
            ie[j] = tot
            hi[j] = 0.0
        else
            he[j] = sum(a.^2)
            ie[j] = max(tot - he[j], 0.0)
            hi[j] = tot > 0 ? he[j] / tot : 0.0
        end
    end
    return (he, ie, hi, t)
end

"""
    inharmonicity(x; f0=nothing, fsize=0.1, fhop=0.125) -> (curve, t)

Inharmonicity (MIRtoolbox `mirinharmonicity`): the mean triangular
distance of the spectral energy to the nearest integer multiple of the
pitch. For each frame, `v = sum(w·a) / sum(a)` where `w = 2·|f/f0 −
round(f/f0)|` (the triangular weighting) and `a` the magnitude. `f0` may
be given as a per-frame vector (the MATLAB `f0` input); otherwise the
per-frame pitch is estimated from the generalized autocorrelation peak of
each frame segment (60–300 Hz, the MATLAB `mirpitch` range).
"""
function inharmonicity(x::Signal; f0::Union{Nothing,AbstractVector} = nothing,
                       fsize::Real = 0.1, fhop::Real = 0.125)
    sr = x.sr
    S, _ = stft(x; fsize = fsize, fhop = fhop)
    S = S isa Matrix{Float64} ? S : Matrix{Float64}(S)
    S = S'
    nf = size(S, 1)
    f = (0:size(S, 1)-1) * (sr / (2 * size(S, 1)))
    if f0 === nothing
        l = max(1, round(Int, fsize * sr))
        h = max(1, round(Int, fhop * l))
        f0v = Vector{Float64}(undef, nf)
        for j in 1:nf
            seg = x.data[(j-1)*h+1:min(length(x.data), (j-1)*h+l)]
            cj, lags = _mus_autocor(seg, sr; tmin = 60 / 300,
                                    tmax = 60 / 60,
                                    window = :hann, gener = 0.5,
                                    coeff = true, enh = (2:10), reso = 0,
                                    normalwindow = true)
            m = min(length(cj), length(lags))
            if m > 1 && maximum(cj[1:m]) > 0
                imax = argmax(cj[1:m])
                f0v[j] = lags[imax] > 0 ? 1 / lags[imax] : NaN
            else
                f0v[j] = NaN
            end
        end
    else
        f0v = Float64.(vec(f0))
    end
    v = Vector{Float64}(undef, nf)
    for j in 1:nf
        fk = j <= length(f0v) ? f0v[j] : NaN
        if !(fk > 0)
            v[j] = NaN
            continue
        end
        a = S[:, j]
        r = f ./ fk
        rr = 2 * abs.(r .- round.(r))
        sa = sum(a)
        v[j] = sa > 0 ? sum(rr .* a) / sa : NaN
    end
    t = (0:nf-1) .* (fhop * fsize) .+ fsize / 2
    return (v, t)
end

# ===========================================================================
# mironsets — multi-strategy onset detection
# ===========================================================================

"""
    MirOnsets

Result of [`mir_onsets`](@ref) (MIRtoolbox `mironsets`):

* `curve` — the onset detection function (after local normalization);
* `t` — time axis (seconds);
* `times` — the detected onset times (seconds);
* `attacks` — attack start times (zeros when `attack` was off);
* `decays` — decay end times (zeros when `decay` was off);
* `rate` — the curve sampling rate (Hz).
"""
struct MirOnsets
    curve::Vector{Float64}
    t::Vector{Float64}
    times::Vector{Float64}
    attacks::Vector{Float64}
    decays::Vector{Float64}
    rate::Float64
end

"""
    mir_onsets(x; strategy="Envelope", method="Spectro",
               frame=(0.1, 0.1), fbank=40, fbanktype="Gammatone",
               distance="cosine", min=30.0, max=1000.0,
               detect=true, contrast=0.01, threshold=0.0, single=false,
               localframe=(3.0, 0.1), attack=false, decay=false,
               burst=0.0)

Onset detection (MIRtoolbox `mironsets`). `x` is an audio [`Signal`](@ref).

**Strategies** (`strategy`, with `method` where applicable):

* `"Envelope"` (default) — temporal envelope. `method = "Spectro"`
  (default): the short-time spectral energy (`frame = (0.1, 0.1)` by
  default). `method = "Filter"`: the sum of the `fbank`-channel
  filterbank envelopes (`fbanktype = "Gammatone"`, `"Scheirer"` or
  `"Klapuri"`), with the IIR envelope (tau 20 ms, cutoff 37 Hz).
* `"SpectralFlux"` — the one-sided spectral flux with median
  normalization (0.2 s window, 1.3× scale — the `mironsets` defaults).
* `"Emerge"` — emerging-peak flux: per-frame spectral peaks are tracked;
  the novelty is the amplitude of peaks that have no counterpart in the
  previous frame (within 50 cents), so slow spectral shifts (vibrato) do
  not produce onsets.
* `"Novelty"` — the similarity-matrix novelty (cosine distance, the
  `mironsets` `Novelty` strategy).
* `"Pitch"` — novelty of the frame-decomposed autocorrelation
  (`min`…`max` Hz, defaults 30–1000).
* `"Waveform"` — flux of the raw waveform segments.

**Detection**: the curve is locally normalized over `localframe`
(default 3 s, 10 % hop — the `mironsets` `Frame` default) before peak
picking with `contrast` / `threshold` / `single`. With `detect = false`
only the curve is returned. `attack` / `decay` request the attack start /
decay end times (50 % / 40 % envelope crossings, as in `aud.events`).
`burst > 0` merges peaks closer than `burst` seconds, keeping the
stronger of two adjacent peaks (the Klapuri 1999 burst detection).

Returns a [`MirOnsets`](@ref) object.
"""
function mir_onsets(x::Signal; strategy::AbstractString = "Envelope",
                    method::AbstractString = "Spectro",
                    frame::NTuple{2,Real} = (0.1, 0.1),
                    fbank::Int = 40, fbanktype::AbstractString = "Gammatone",
                    distance::AbstractString = "cosine",
                    min::Real = 30.0, max::Real = 1000.0,
                    detect::Bool = true, contrast::Real = 0.01,
                    threshold::Real = 0.0, single::Bool = false,
                    localframe::NTuple{2,Real} = (3.0, 0.1),
                    attack::Bool = false, decay::Bool = false,
                    burst::Real = 0.0)
    fl, fh = frame
    (curve, rate) = _onset_curve(x; strategy = strategy, method = method,
                                 frame = frame, fbank = fbank,
                                 fbanktype = fbanktype,
                                 distance = distance, min = min, max = max)
    n = length(curve)
    t = (0:n-1) ./ rate
    # local normalization over localframe windows (mironsets Frame default)
    lf, lh = localframe
    # NOTE: the `min`/`max` keywords (MATLAB 'min'/'max' options) shadow the
    # Base functions inside this body, so use `Base.max`/`Base.min` explicitly
    wr = Base.max(1, round(Int, lf * rate))
    hr = Base.max(1, round(Int, lh * rate))
    nc = copy(curve)
    for i in 1:n
        a = Base.max(1, i - div(wr, 2))
        b = Base.min(n, i + div(wr, 2))
        mx = maximum(nc[a:b])
        mn = minimum(nc[a:b])
        rg = mx - mn
        nc[i] = rg > 0 ? (nc[i] - mn) / rg : 0.0
    end
    times = Float64[]
    attacks = zeros(n)
    decays = zeros(n)
    if detect
        pr = peaks(nc; xaxis = t, total = single ? 1 : Inf,
                   contrast = contrast, threshold = threshold,
                   order = :abscissa, nobegin = false, noend = true,
                   interpol = true)
        times = copy(pr.pos)
        if burst > 0
            times = _burst_merge(nc, t, times, pr.val, burst)
        end
        if attack || decay
            (attacks, decays) = _onset_ad(nc, t, times, rate)
        end
    end
    return MirOnsets(nc, t, times, attacks, decays, rate)
end

function _onset_curve(x::Signal; strategy, method, frame, fbank, fbanktype,
                      distance, min, max)
    fl, fh = frame
    s = lowercase(String(strategy))
    if s in ("envelope", "env")
        if lowercase(String(method)) == "filter"
            # filterbank envelopes summed (mironsets Envelope/Filter)
            y = _onset_fbank(x, fbank, fbanktype)
            e = envelope(y; filter = :IIR, tau = 0.02, cutoff = 37.0,
                         down = 16)
            return (e.ydata, e.sr)
        end
        return spectro_envelope(x; fsize = fl, fhop = fh, power = true)
    elseif s in ("spectralflux", "flux")
        v, _ = flux(x; fsize = fl, fhop = fh, inc = true, halfwave = true,
                    median = (0.2, 1.3))
        return (v, 1 / (fl * fh))
    elseif s == "emerge"
        return _emerge_curve(x; fsize = fl, fhop = fh)
    elseif s == "novelty"
        sc = novelty(x; fsize = fl, fhop = fh, distance =
                     Symbol(lowercase(String(distance))),
                           simf = "exponential")
        return (Float64.(vec(sc)), 1 / (fl * fh))
    elseif s == "pitch"
        return _pitch_novelty_curve(x; fsize = fl, fhop = fh,
                                    min = min, max = max)
    elseif s == "waveform"
        # flux of the raw waveform: frame it as a 1-band "spectrum"
        sr = x.sr
        l = max(1, round(Int, fl * sr))
        h = max(1, round(Int, fh * l))
        nf = max(0, div(length(x.data) - l, h) + 1)
        v = zeros(max(nf - 1, 0))
        for i in 1:max(nf - 1, 0)
            a = @view x.data[(i-1)*h+1:(i-1)*h+l]
            b = @view x.data[i*h+1:i*h+l]
            v[i] = sqrt(sum((a .- b).^2))
        end
        return (v, sr / h)
    else
        error("mir_onsets: unknown strategy $strategy")
    end
end

# filterbank decomposition (Gammatone / Scheirer / Klapuri) summed to one
# signal
function _onset_fbank(x::Signal, nch::Int, fbanktype::AbstractString)
    sr = x.sr
    ft = lowercase(String(fbanktype))
    if ft == "gammatone"
        y = gammatone_filter(x.data, sr, nch)
    elseif ft == "scheirer"
        # (-Inf 200 400 800 1600 3200 +Inf): LP 200, BP 200-400-800-1600-3200,
        # HP 3200
        nyq = sr / 2
        chans = Vector{Float64}[]
        push!(chans, df2t_filter(x.data, butter_ba(4, 200 / nyq, 1)[2],
                                 butter_ba(4, 200 / nyq, 1)[1]))
        for (f1, f2) in ((200, 400), (400, 800), (800, 1600), (1600, 3200))
            b, a = butter_ba(4, [f1, f2] / nyq, 3)
            push!(chans, df2t_filter(x.data, a, b))
        end
        b, a = butter_ba(4, 3200 / nyq, 2)
        push!(chans, df2t_filter(x.data, a, b))
        y = hcat(chans...)
    elseif ft == "klapuri"
        exps = vcat(0:2, (9 .+ (0:17)) / 3)
        fs = 44 * 2.0 .^ exps
        nyq = sr / 2
        chans = Vector{Float64}[]
        for k in 1:length(fs)
            f1 = k > 1 ? fs[k-1] : 0.0
            f2 = fs[k]
            if f1 * 2 >= f2
                b, a = butter_ba(4, f2 / nyq, 2)
            else
                b, a = butter_ba(4, [max(f1, f2 / 2), f2] / nyq, 3)
            end
            push!(chans, df2t_filter(x.data, a, b))
        end
        y = hcat(chans...)
    else
        error("mir_onsets: unknown filterbank type $fbanktype")
    end
    return Signal(sum(y, dims = 2)[:], sr)
end

# emerging-peak flux (the mironsets 'Emerge' strategy)
function _emerge_curve(x::Signal; fsize::Real = 0.1, fhop::Real = 0.5)
    sr = x.sr
    l = max(1, round(Int, fsize * sr))
    nfft = numpow2(l)
    S, _ = stft(x; fsize = fsize, fhop = fhop)
    S = S isa Matrix{Float64} ? S : Matrix{Float64}(S)
    nf = size(S, 2)
    v = zeros(max(nf - 1, 0))
    f = (0:size(S, 1)-1) * (sr / nfft)
    pkprev = Int[]
    for j in 2:nf
        col = S[:, j]
        rn = _local_norm(col)
        pk = findall(i -> i > 1 && i < length(rn) &&
                          rn[i] > rn[i-1] && rn[i] >= rn[i+1], eachindex(rn))
        pk = pk[rn[pk] .> 0.02]
        acc = 0.0
        for p in pk
            ft = f[p]
            matched = false
            for q in pkprev
                fq = f[q]
                if abs(1200 * log2(ft / max(fq, 1e-9))) <= 50
                    matched = true
                    break
                end
            end
            if !matched
                acc += col[p]
            end
        end
        v[j-1] = acc
        pkprev = pk
    end
    return (v, 1 / (fsize * fhop))
end

# pitch novelty: novelty of the frame-decomposed autocorrelation
function _pitch_novelty_curve(x::Signal; fsize::Real = 0.1, fhop::Real = 0.5,
                              min::Real = 30.0, max::Real = 1000.0)
    sr = x.sr
    # NOTE: `min`/`max` keywords shadow the Base functions in this body
    l = Base.max(1, round(Int, fsize * sr))
    h = Base.max(1, round(Int, fhop * l))
    nf = Base.max(0, div(length(x.data) - l, h) + 1)
    # one autocorrelation column per frame, over [min, max] Hz
    tmax = Base.min(60 / min, 1.0)
    tmin = 60 / max
    c = Matrix{Float64}(undef, Base.max(1, round(Int, (tmax - tmin) * sr / 2)), nf)
    for j in 1:nf
        seg = x.data[(j-1)*h+1:Base.min(length(x.data), (j-1)*h+l)]
        cj, _ = _mus_autocor(seg, sr; tmin = tmin, tmax = tmax,
                             window = :hann, gener = 2.0, coeff = true,
                             enh = nothing, reso = 0, normalwindow = true)
        m = Base.min(size(c, 1), length(cj))
        c[1:m, j] = cj[1:m]
    end
    # normalize columns and compute the novelty (K = Inf checkerboard)
    for j in 1:nf
        mx = maximum(abs.(c[:, j]))
        mx > 0 && (@. c[:, j] /= mx)
    end
    # similarity matrix (cosine) + novelty
    D = _simmatrix_core(c; distance = :cosine, K = Inf, view = :standard,
                        half = false, dissimilar = false, simf = "oneminus")
    sc = _algo_inf(D)
    return (Float64.(vec(sc)), 1 / (fsize * fhop))
end

# attack/decay times for the detected onsets (50 %/40 % crossings)
function _onset_ad(curve, t, times, rate)
    n = length(curve)
    m = length(times)
    attacks = zeros(m)
    decays = zeros(m)
    for k in 1:m
        i = clamp(round(Int, times[k] * rate) + 1, 1, n)
        pk = curve[i]
        a = i
        for j in (i-1):-1:max(1, i - 200)
            a = j
            curve[j] < 0.5 * pk && break
        end
        attacks[k] = t[a]
        d = i
        for j in (i+1):min(n, i + 200)
            d = j
            curve[j] < 0.4 * pk && break
        end
        decays[k] = t[d]
    end
    return (attacks, decays)
end

# burst merge (Klapuri 1999): peaks closer than `burst` seconds are merged,
# keeping the stronger of two adjacent peaks
function _burst_merge(curve, t, times, vals, burst)
    if length(times) < 2
        return times
    end
    keep = BitVector(true, length(times))
    for i in 1:length(times)-1
        times[i+1] - times[i] < burst || continue
        if vals[i+1] < vals[i]
            keep[i+1] = false
        else
            keep[i] = false
        end
    end
    return times[keep]
end

# ===========================================================================
# mirstat — statistics of a curve
# ===========================================================================

"""
    stat_curve(v, t; field="") -> NamedTuple

Statistics of a 1-D curve (MIRtoolbox `mirstat` `computestat`): `Mean`,
`Std`, `Slope` (least-squares slope of the mean/std-normalized curve over
normalized time), `PeriodFreq`, `PeriodAmp` and `PeriodEntropy`
(periodogram-based: the dominant periodic frequency, its autocorrelation
amplitude, and the normalized entropy of the |autocorrelation|).

`field` prefixes the keys (the MATLAB field-name mechanism, e.g.
`field = "PeakPos"` gives `PeakPosMean`, …).
"""
function stat_curve(v::AbstractVector{<:Real}, t::AbstractVector{<:Real};
                    field::AbstractString = "")
    dn = Float64.(vec(v))
    t = Float64.(vec(t))
    # the time axis may be longer than the curve (e.g. derivative features
    # lose frames): align from the start
    if length(t) > length(dn)
        t = t[1:length(dn)]
    end
    # element-wise negation (`!isnan.(dn)` would negate the whole BitVector)
    nonan = .!isnan.(dn)
    dnn = dn[nonan]
    m = isempty(dnn) ? NaN : mean(dnn)
    s = length(dnn) > 1 ? std(dnn) : NaN
    sl = NaN
    if !isnan(s) && s > 0 && length(dnn) > 2
        dk = (dnn .- m) / s
        n = length(dk)
        tk = (0:n-1) ./ (n - 1) .- 0.5
        # least-squares slope (scalar, normalized time)
        sl = sum((dk .- mean(dk)) .* (tk .- mean(tk))) /
             max(sum((tk .- mean(tk)).^2), 1e-30)
    end
    pa = NaN
    pf = NaN
    pe = NaN
    dn2 = dn[nonan]
    if length(dn2) > 1 && length(t) > 1
        # regular sampling?
        dt = diff(t[nonan])
        framesampling = (length(dt) > 1 && all(abs.(diff(dt)) .< 1e-9)) ? dt[1] : NaN
        cor = _autocor_pos(dn2)
        if length(cor) > 2
            # zero the first descending slope of the autocorrelation
            firstmin = findfirst(i -> cor[i+1] > cor[i], 1:length(cor)-1)
            if firstmin !== nothing || isnan(framesampling)
                cor2 = copy(cor)
                if firstmin !== nothing
                    cor2[1:firstmin] .= 0
                end
                (pa, pfk) = (maximum(cor2), argmax(cor2))
                if pfk > 1 && !isnan(framesampling)
                    pf = 1 / ((pfk - 1) * framesampling)
                end
            end
            ac = abs.(cor)
            sa = sum(ac)
            if sa > 0
                acn = ac ./ sa
                pe = -sum(acn .* log.(acn .+ 1e-12)) / log(length(ac))
            end
        end
    end
    f = String(field)
    return (
        Symbol(f * "Mean") => m,
        Symbol(f * "Std") => s,
        Symbol(f * "Slope") => sl,
        Symbol(f * "PeriodFreq") => pf,
        Symbol(f * "PeriodAmp") => pa,
        Symbol(f * "PeriodEntropy") => pe,
    )
end

# positive-lag autocorrelation (coeff) of a vector
function _autocor_pos(d)
    n = length(d)
    dm = d .- mean(d)
    cor = Vector{Float64}(undef, n)
    for k in 0:n-1
        acc = 0.0
        for i in 1:n-k
            acc += dm[i] * dm[i+k]
        end
        cor[k+1] = acc / (n - k)
    end
    return cor
end
