# MusSeq.jl — music-theory operators on sequences and the musical spectral
# domain: mus.pitch, mus.tempo (Pattern method), mus.spectrum, and the
# mus.mode / mus.scale data classes.

# ---------------------------------------------------------------------------
# mus.mode / mus.scale (practical transcription of mus/@mode, mus/@scale)
# ---------------------------------------------------------------------------

"""
    Mode(name, pitches, maqam=false)

A mode definition (transcription of the MATLAB `mus.Mode` class).
`pitches` are the scale degrees in semitones, ascending, starting at 0
and including the upper octave (12). `maqam` marks a maqam (a mode that
is neither major nor minor).
"""
struct MusMode
    name::String
    pitches::Vector{Int}
    maqam::Bool
    MusMode(name, pitches, maqam = false) = new(name, Int.(vec(pitches)), maqam)
end

"""The minor mode (`mus.mode` / `initmode` of mus/score.m)."""
const MINOR_MODE = MusMode("minor", [0 2 3 5 7 9 11 12])
"""The major mode."""
const MAJOR_MODE = MusMode("major", [0 2 4 5 7 9 11 12])

"""
    mus_mode(name) -> MusMode

`mus.mode`: build a mode from its name (`"minor"` or `"major"`).
"""
function mus_mode(name::AbstractString)
    lower = lowercase(name)
    if lower == "minor"
        return MINOR_MODE
    elseif lower == "major"
        return MAJOR_MODE
    end
    error("unknown mode: $name")
end

"""
    mus_mode(pitches; maqam=false) -> MusMode

`mus.mode`: build a mode from a list of semitone intervals (e.g.
`mus_mode([0 2 3 5 7 9 11 12])`).
"""
function mus_mode(pitches; maqam = false)
    p = Int.(vec(pitches))
    name = p == Int.(MAJOR_MODE.pitches) ? "major" :
           p == Int.(MINOR_MODE.pitches) ? "minor" :
           maqam ? "maqam" : "custom"
    return MusMode(name, p, maqam)
end

"""
    MusScale(mode, tonic)

A scale: a [`MusMode`](@ref) transposed so that its first degree sits at
`tonic` (a semitone number). Practical transcription of the MATLAB
`mus.Scale` class: the scale-grammar parts (sub/superscales, mode
assignment) are not transcribed.
"""
struct MusScale
    mode::MusMode
    tonic::Int
    MusScale(mode, tonic) = new(mode, Int(tonic))
end

"""`mus_scale` — `mus.scale`: build a scale from a mode and a tonic."""
mus_scale(mode::MusMode, tonic) = MusScale(mode, tonic)

"""`scale_origin(s)` — `mus.Scale.origin`: the tonic of the scale."""
scale_origin(s::MusScale) = s.tonic

"""
    scale_degrees(s, n=1) -> Vector{Int}

`mus.Scale.degrees`: the scale degrees in semitones relative to the
tonic (e.g. `[0 2 4 5 7 9 11 12] - tonic` for a major scale).
"""
scale_degrees(s::MusScale, n = 1) = s.mode.pitches .- s.tonic

"""`scale_transposition(s, tonic)` — transpose a scale to a new tonic."""
scale_transposition(s::MusScale, tonic) = MusScale(s.mode, Int(tonic))

# ---------------------------------------------------------------------------
# mus.pitch
# ---------------------------------------------------------------------------

"""
    mus_pitch(x; inter=false, sampling=nothing) -> Data

`mus.pitch` — extract pitch values.

* For a [`Sequence`](@ref) (onset times + values): pitch values are the
  sequence values, onsets the sequence times.
* For a [`SeqSequence`](@ref) (symbolic sequence from
  [`mus_score`](@ref)): pitch values are the `chro` parameter and onsets
  the `onset` parameter of each event.
* For a [`Signal`](@ref): the (global) fundamental frequency estimate of
  [`pitch`](@ref) converted to the chromatic pitch scale
  (MIDI-like, A4 = 69). Note that the frame-by-frame F0 tracking of the
  MATLAB `aud.pitch` operator is not transcribed, so the signal path
  returns a single (global) pitch value.

With `inter=true` the inter-pitch differences (`p[i]-p[i-1]`) are
returned instead of the pitch values (yname `"Inter-Pitch"`). With
`sampling=t` the (event-based) pitch series is resampled onto a uniform
grid of step `t` seconds using zero-order hold, as MATLAB's
`interp1(t, p, t2, 'previous')`.

Returns a [`Data`](@ref) with `xname = :time`.
"""
function mus_pitch(x; inter::Bool = false, sampling = nothing)
    if x isa Sequence
        p0 = copy(x.values)
        t = copy(x.times)
    elseif x isa SeqSequence
        p0, t = _seq_pitch_onsets(x)
    elseif x isa Signal
        pf, _ = pitch(x)
        if isempty(pf)
            error("mus_pitch: no pitch found in the signal")
        end
        p0 = 69 .+ 12 .* log2.(pf ./ 440)
        t = zeros(length(pf))
    else
        error("mus_pitch: unsupported input type $(typeof(x))")
    end

    if inter
        if length(p0) < 2
            error("mus_pitch: 'Inter' needs at least two pitches")
        end
        p = diff(p0)
        t = t[1:end-1]
        yname = "Inter-Pitch"
    else
        p = p0
        yname = "Pitch"
    end

    if sampling === nothing
        return Data(p; xdata = t, xname = :time, yname = yname)
    end
    t2 = t[1]:Float64(sampling):t[end]
    p2 = _zero_order_hold(t, p, t2)
    return Data(p2; xdata = t2, sr = 1 / Float64(sampling), xname = :time,
                yname = yname)
end

"""chro / onset of each event of a symbolic sequence."""
function _seq_pitch_onsets(sq::SeqSequence)
    n = length(sq.content)
    p = zeros(n)
    t = zeros(n)
    for (i, ev) in enumerate(sq.content)
        chro = getfield(ev.parameter, "chro")
        ons = getfield(ev.parameter, "onset")
        if chro isa ParamVal && !isemptyval(chro.value)
            p[i] = Float64(chro.value)
        else
            error("mus_pitch: event $i has no chro parameter")
        end
        t[i] = Float64(getfield(ons, :value))
    end
    return p, t
end

"""Zero-order hold (MATLAB `interp1(t, p, t2, 'previous')`)."""
function _zero_order_hold(t, p, t2)
    n = length(t)
    out = similar(p)
    j = 1
    @inbounds for (k, xk) in enumerate(t2)
        while j < n && t[j+1] <= xk
            j += 1
        end
        out[k] = p[j]
    end
    return out
end

# ---------------------------------------------------------------------------
# mus.tempo (Pattern method)
# ---------------------------------------------------------------------------

"""
    mus_tempo(x) -> Data

`mus.tempo` (Pattern method) — estimate the tempo from a symbolic
sequence. For a [`SeqSequence`](@ref) the onset times of the events that
carry a non-empty `metre` parameter (metric anchors, as set by
`mus.score(x,'Metre')` in MATLAB) are used; if no event carries a metric
anchor all onsets are used. For a [`Sequence`](@ref) all onset times are
used. The tempo value at each step is `60 / Δt` (BPM) between two
consecutive onsets. Returns a [`Data`](@ref) with `yname = "Tempo"` and
`xname = :time` (the onset the value refers to).
"""
function mus_tempo(x)
    if x isa SeqSequence
        t = _seq_metre_onsets(x)
    elseif x isa Sequence
        t = copy(x.times)
    else
        error("mus_tempo: sequence input expected, got $(typeof(x))")
    end
    n = length(t)
    if n < 2
        error("mus_tempo: need at least two onsets")
    end
    dt = diff(t)
    ok = dt .> 0
    if !any(ok)
        error("mus_tempo: no positive onset interval")
    end
    tp = 60 ./ dt[ok]
    t2 = t[2:end][ok]
    return Data(tp; xdata = t2, xname = :time, yname = "Tempo")
end

"""
Onset times of the metrically anchored events of a symbolic sequence (all
onsets if no event carries a `metre` parameter).
"""
function _seq_metre_onsets(sq::SeqSequence)
    n = length(sq.content)
    anchored = Bool[]
    for ev in sq.content
        m = getfield(ev.parameter, "metre")
        push!(anchored, !(m isa ParamVal) || !isemptyval(m.value))
    end
    if any(anchored)
        return Float64[Float64(getfield(getfield(sq.content[i].parameter,
                                                  "onset"), :value))
                       for i in 1:n if anchored[i]]
    end
    return Float64[Float64(getfield(getfield(sq.content[i].parameter,
                                            "onset"), :value))
                   for i in 1:n]
end

# ---------------------------------------------------------------------------
# mus.spectrum
# ---------------------------------------------------------------------------

"""
    mus_spectrum(x::Signal; min=0.0, max=Inf, res=nothing, cent=false,
                 collapsed=false, reso="ToiviainenSnyder", normal=false,
                 window=:hamming) -> Data

`mus.spectrum` — spectral decomposition in the musical domain.

  1. magnitude spectrum of the whole signal (windowed FFT; FFT length is
     the next power of two of the signal length, or `ceil(sr/res)` when a
     frequency resolution `res` is given — as in `sig.spectrum`),
  2. optional resonance weighting. In this MiningSuite revision the
     MATLAB default `ToiviainenSnyder` is a no-op (the lazy `sig.data`
     `xdata` handed to the resonance step is a single start value, so the
     curve evaluates to zero and is skipped), hence the port defaults to
     `reso = "no"` to match the MATLAB output; passing
     `reso = "ToiviainenSnyder"` explicitly applies the published curve.
  3. extraction of the `[min, max]` frequency range and optional
     normalisation (`normal = true` divides by the L2 norm),
  4. optional conversion to the cent domain (`cent = true`): the spectrum
     is resampled linearly onto a 1-cent grid (A4 = 6900 cent, ±10
     octaves) and the x-axis becomes the cent index (with the axis
     `origin` in cents); `collapsed = true` further sums the spectrum over
     the 1200 cent classes (mod 1200), returning a 1200-bin vector.

When `min` is given without `res` and the cent domain is requested, the
FFT resolution is automatically set to `min * (2^(1/1200) - 1) * 0.9` as
in the MATLAB operator.

Returns a [`Data`](@ref) with `xname = :frequency`, `:cent` or (collapsed)
a 1-based 1200-bin axis.
"""
function mus_spectrum(x::Signal; min::Real = 0.0, max::Real = Inf,
                      res = nothing, cent::Bool = false,
                      collapsed::Bool = false,
                      reso = "no", normal::Bool = false,
                      window::Symbol = :hamming)
    sr = Float64(x.sr)
    N = length(x)
    # mus.spectrum.main: automatic resolution for the cent domain
    if min > 0 && res === nothing && (cent || collapsed)
        res = min * (2^(1/1200) - 1) * 0.9
    end
    # sig.spectrum.main: FFT length
    if res !== nothing && res > 0
        M = ceil(Int, sr / Float64(res))
    else
        M = numpow2(N)
    end
    # MATLAB `sig.spectrum` windows the *full* signal with a full-length
    # window and then calls `fft(x, Nfft)`: for `M < N` (e.g. the
    # auto-resolution cent domain of long signals) only the first M
    # windowed samples are transformed; for `M > N` the tail is zero.
    # (Writing past `xp` here corrupts the heap — the copy length is
    # `min(N, M)`, not `N`.)
    K = Base.min(N, M)    # `min` is shadowed by the keyword argument above
    w = _window(window, N)
    xp = zeros(M)
    @inbounds xp[1:K] = x.data[1:K] .* w[1:K]
    S = abs.(rfft(xp))                      # M/2 + 1 bins
    f = freqaxis(M, x.sr)

    # mus.spectrum.after: resonance weighting (before min/max extraction)
    r = string(reso)
    if r == "ToiviainenSnyder"
        S .= S .* _resonance_freq(f)
    elseif r != "no" && r != "None"
        error("mus_spectrum: unknown resonance $reso")
    end

    # aud.spectrum.after -> sig.spectrum.after1: min/max extraction, norm
    keep = (f .>= min) .& (f .<= max)
    S, f = S[keep], f[keep]
    if isempty(S)
        error("mus_spectrum: empty frequency range [$min, $max]")
    end
    if normal
        S = S ./ sqrt(sum(abs.(S) .^ 2))
    end

    if cent || collapsed
        S, cent_axis, origin = _mus_spectral_cents(S, f)
        if collapsed
            # MATLAB collapses over the actual cent values (xdata), so the
            # bin assignment depends on the origin, not on 1-based indices.
            S = _collapse_cents(S, cent_axis)
            return Data(S; xdata = 0:1199, xname = :cent, origin = 0.0,
                        yname = "collapsed cent-Spectrum")
        end
        return Data(S; xdata = cent_axis, xname = :cent, origin = origin,
                    yname = "cent-Spectrum")
    end
    return Data(S; xdata = f, xname = :frequency, yname = "Spectrum")
end

"""Toiviainen–Snyder resonance curve as a function of frequency (Hz)."""
function _resonance_freq(f)
    T = 1 ./ max.(f, 1e-12)
    T = max.(T, 1e-12)
    return max.(0.0, 1 .- 0.25 * (log2.(T ./ 0.5)) .^ 2)
end

"""
Resample a magnitude spectrum from Hz to the 1-cent grid (the cent block
of `mus.spectrum.after`): linear interpolation of the spectrum onto
`440 * 2^((c-6900)/1200)` for c in -69000..68999 (±10 octaves around
A4), restricted to the spectrum's frequency range. Returns the cent
spectrum, the cent axis (actual cent values, as MATLAB's xdata) and the
axis origin in cents.
"""
function _mus_spectral_cents(d, f)
    f2c = 440 * 2 .^ ((1/1200) * (-1200 * 10:1200 * 10 - 1))  # 24000
    cents = repeat(0:1199, 20)
    octaves = repeat(-10:9, inner = 1200)   # 24000: octaves -10..+9, each tiled 1200x
    # isgood: enough local frequency resolution for a 1-cent bin; bins
    # below good(1) are dropped (MATLAB: extract [good(1), good(end)]).
    good = f .* (2^(1/1200) - 1) .>= (f[2] - f[1])
    if !any(good)
        error("mus_spectrum: frequency resolution too coarse for the " *
              "cent domain")
    end
    g0 = findfirst(good)
    g = (g0 === nothing ? 1 : g0):length(f)
    d2, f2 = d[g], f[g]
    # cent range actually covered by the (truncated) spectrum
    sel = (f2c .> f2[1]) .& (f2c .< f2[end])
    f2c, cents, octaves = f2c[sel], cents[sel], octaves[sel]
    if isempty(f2c)
        error("mus_spectrum: cent decomposition needs the frequency range " *
              "to overlap 440 * 2^(-10:10) Hz")
    end
    d2c = _interp1_linear(d2, f2, f2c)
    origin = octaves[1] * 1200 + cents[1] + 6900
    # cent axis: the actual cent numbers covered by the grid
    return d2c, Float64.(origin .+ (0:length(f2c) - 1)), origin
end

"""
Linear interpolation of `y` (defined on the ascending grid `x`) at the
points `xq`, with linear extrapolation outside `[x[1], x[end]]`
(MATLAB `interp1` default).
"""
function _interp1_linear(y, x, xq)
    n = length(x)
    out = similar(xq)
    if n == 1
        fill!(out, y[1])
        return out
    end
    j = 1
    @inbounds for k in eachindex(xq)
        xk = xq[k]
        if xk <= x[1]
            out[k] = y[1] + (xk - x[1]) * (y[2] - y[1]) / (x[2] - x[1])
        elseif xk >= x[n]
            out[k] = y[n] + (xk - x[n]) * (y[n] - y[n-1]) / (x[n] - x[n-1])
        else
            while x[j+1] < xk
                j += 1
            end
            t = (xk - x[j]) / (x[j+1] - x[j])
            out[k] = y[j] + t * (y[j+1] - y[j])
        end
    end
    return out
end

"""
Sum a cent-domain spectrum over the 1200 cent classes
(`collapse` of `mus.spectrum`): `y[k] = sum(d[f ≡ k (mod 1200)])`,
`f` the 1-based cent axis.
"""
function _collapse_cents(d, f)
    # f = actual cent values; MATLAB: cc = rem(f,1200), y(k+1) = sum(cc==k)
    cc = mod.(Int.(f), 1200)
    y = fill(NaN, 1200)
    for k in 0:1199
        rows = findall(cc .== k)
        if !isempty(rows)
            y[k+1] = sum(d[rows])
        end
    end
    return y
end
