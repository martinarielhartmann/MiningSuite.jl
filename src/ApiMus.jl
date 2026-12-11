# ApiMus.jl — `mus` module: MATLAB-compatible music operators.
#
# The operator names and the option names/defaults match MATLAB MiningSuite
# (the `+mus` package, R2026a) exactly. See ApiCore.jl for the shared design:
#   * options use the MATLAB 'Key' names and MATLAB default values;
#   * an unsupported option set to a non-default value throws ArgumentError;
#   * operators accept a `Signal`, a `Sequence`/scored sequence, an nmat
#     matrix, or a file path.
#
# MATLAB counterparts implemented here:
#   mus.chromagram mus.keystrength mus.key mus.keysom mus.tempo
#   mus.pitch mus.spectrum mus.autocor mus.hcdf mus.majorness
#   mus.tonalcentroid mus.pulseclarity mus.score mus.group
#   mus.sequence mus.play mus.output mus.midi2nmat mus.pianoroll
#   mus.param mus.paramstruct mus.mode mus.scale mus.display
#   mus.features mus.emotion mus.emotionpt

"""
The `mus` namespace: music-theory operators (MATLAB `+mus` package, R2026a).

Operator names and option names/defaults match MATLAB exactly; options are
passed as Julia keyword arguments, and an option that is not yet implemented
throws `ArgumentError` when set to a non-default value. Operators accept a
[`Signal`](@ref), a [`Sequence`](@ref)/scored sequence, an `nmat` note
matrix, or a file path.

Implemented operators: `chromagram`, `keystrength`, `key`, `keysom`,
`tonalcentroid`, `majorness`, `hcdf`, `spectrum`, `autocor`, `pitch`,
`tempo`, `pulseclarity`, `score`, `group`, `sequence`, `mode`, `scale`,
`pianoroll`, `midi2nmat`, `play`, `output`, `display`, the MIRToolbox
feature battery `features`, the emotion predictors `emotion` /
`emotionpt`, and the parameter extraction/scoring entry points `param` /
`paramstruct`.
"""
module mus

using ..Miningsuite: Signal, Sequence, SeqSequence, loadwav,
                      as_signal, api_check, onoff,
                      # chroma / key
                      chromagram as _chromagram,
                      keystrength as _keystrength,
                      key as _key,
                      keysom as _keysom,
                      frame as _frame,
                      # theory
                      majorness as _majorness,
                      tonalcentroid as _tonalcentroid,
                      hcdf as _hcdf,
                      # sequence operators
                      mus_pitch as _mus_pitch,
                      mus_tempo as _mus_tempo,
                      mus_spectrum as _mus_spectrum,
                      mus_autocor as _mus_autocor,
                      enhance_autocor,
                      pitch as _pitch,
                      tempo as _tempo,
                      pulseclarity as _pulseclarity,
                      _pulseclarity_core,
                      # score engine / sequence
                      mus_score as _mus_score,
                      mus_group,
                      mus_sequence as _mus_sequence,
                      mus_modal,
                      # mode / scale
                      MusMode, mus_mode as _mus_mode,
                      MusScale, mus_scale as _mus_scale,
                      # MIDI
                      midi2nmat as _midi2nmat,
                      pianoroll as _pianoroll,
                      # playback / output / display
                      mus_play as _mus_play,
                      mus_output as _mus_output,
                      mus_display as _mus_display,
                      # MIRToolbox feature battery + emotion (miremotionPT)
                      features as _features,
                      emotion_pt as _emotion_pt,
                      # parameters
                      mus_paramstruct, aud_paramstruct,
                      mus_param, aud_param

# ---------------------------------------------------------------------------
# input adapter
# ---------------------------------------------------------------------------
function _sig(x)
    x isa Signal && return x
    if x isa AbstractString
        return loadwav(x)
    end
    return as_signal(x)
end

# ===========================================================================
# mus.chromagram
# ===========================================================================

"""
    chromagram(x; Center=0, Normal=Inf, Weight=0.5, Triangle=0, Wrap=1,
               Pitch=1, Threshold=20, Min=100, Max=5000, Res=12,
               Tuning=261.6256, Transpose=0,
               FrameSize=2, FrameHop=0.05)

Chromagram. MATLAB counterpart: `mus.chromagram`.

Returns `(chroma, times)` — the 12-value (wrapped, `Wrap=1`)
max-normalised chroma and the time axis. `Weight` is the weighting
applied to the pitch classes, `Min`/`Max` bound the pitch range (Hz)
and `Tuning` the reference A4 frequency (Hz).
"""
function chromagram(x; Center = 0, Normal = Inf, Weight = 0.5, Triangle = 0,
                    Wrap = 1, Pitch = 1, Threshold = 20, Min = 100,
                    Max = 5000, Res = 12, Tuning = 261.6256, Transpose = 0,
                    FrameSize = 2, FrameHop = 0.05)
    # Center, Normal, Triangle, Transpose now supported (no api_check)
    api_check("mus.chromagram", "Pitch", Pitch, 1)
    api_check("mus.chromagram", "Res", Res, 12)
    api_check("mus.chromagram", "FrameSize", FrameSize, 2)
    api_check("mus.chromagram", "FrameHop", FrameHop, 0.05)
    x = _sig(x)
    ch, _abs = _chromagram(x; wrap = onoff(Wrap), wth = float(Weight),
                           fmin = float(Min), fmax = float(Max),
                           thr = float(Threshold), origin = float(Tuning),
                           center = onoff(Center), transpose = Int(Transpose),
                           triangle = onoff(Triangle), normal = float(Normal))
    return ch
end

# ===========================================================================
# mus.keystrength
# ===========================================================================

"""
    keystrength(x; Weight=0.5, Triangle=0, Transpose=0)

Key strength. MATLAB counterpart: `mus.keystrength`. Returns the
24×1 strength of each of the 24 major/minor keys (max-normalised).
"""
function keystrength(x; Weight = 0.5, Triangle = 0, Transpose = 0)
    # Triangle and Transpose now fully supported
    x = _sig(x)
    return _keystrength(x; wth = float(Weight), triangle = onoff(Triangle),
                        transpose = Int(Transpose))
end

# ===========================================================================
# mus.key
# ===========================================================================

"""
    key(x; Total=1, Contrast=0.1, Weight=0.5, Triangle=0)

Key detection. MATLAB counterpart: `mus.key`.

Returns `(key, clarity, strength)` — the key (1–24; 1=C major, ..., 12=B
major, 13=C minor, ..., 24=b minor), the clarity and the strength of the
best key (`keyname(key)` gives the name).
"""
function key(x; Total = 1, Contrast = 0.1, Weight = 0.5, Triangle = 0)
    # Triangle now fully supported
    api_check("mus.key", "Total", Total, 1)
    x = _sig(x)
    return _key(x; contrast = float(Contrast), wth = float(Weight),
                triangle = onoff(Triangle))
end

# ===========================================================================
# mus.keysom
# ===========================================================================

"""
    keysom(x; Frame=false, FrameSize=2, FrameHop=0.05)

KeySOM. MATLAB counterpart: `mus.keysom`. Returns the 24×36 KeySOM
activation matrix; with `Frame=true` (MATLAB `FrameAuto`, fsize 2 s, fhop
0.05) the signal is framed and a per-frame 24×nframes×36 activation is
returned.
"""
function keysom(x; Frame = false, FrameSize = 2, FrameHop = 0.05)
    x = _sig(x)
    if onoff(Frame)
        F = _frame(x; fsize = FrameSize, fhop = FrameHop)
        nfr = size(F, 2)
        sr = x.sr
        z = zeros(24, nfr, 36)
        for i in 1:nfr
            z[:, i, :] = _keysom(Signal(F[:, i], sr))
        end
        return z
    end
    return _keysom(x)
end

# ===========================================================================
# mus.tempo
# ===========================================================================

"""
    tempo(x; Method="Signal", Min=40, Max=200,
          Enhanced=[2 3 4 5 6 7 8 9 10], Resonance="ToiviainenSnyder",
          Threshold=0, Contrast=0.1, ...)

Tempo estimation. MATLAB counterpart: `mus.tempo`.

MATLAB's `mus.tempo` accepts all the options of `aud.tempo` plus `Method`,
whose values are `"Signal"` (the default) and `"Pattern"`:

* `Method="Signal"`: the tempo is estimated from the audio signal —
  `x` is a `Signal` (or a WAV path). The pipeline is the `aud.tempo`
  one (gammatone filterbank → half-wave IIR envelopes → summed
  channel-difference novelty curve → autocorrelation in the `[Min, Max]`
  BPM range with MIRautocor enhancement and resonance weighting →
  strongest peak → `60/peak` BPM), with the resonance weighting
  *enabled* (`Resonance`, default `"ToiviainenSnyder"`) — this is the
  only difference from `aud.tempo`, which never applies resonance.
* `Method="Pattern"`: the tempo is estimated from the onset times of a
  scored sequence — `x` is a `Sequence` or `SeqSequence` (e.g. the
  output of `mus.score(x; Metre = 1)`). One tempo `60/Δt` (BPM) is
  returned for each gap between the onsets of the events that carry a
  non-empty `metre` parameter (all onsets if no event is anchored).

`Min`/`Max` (BPM, 40/200 by default), `Enhanced` (MIRautocor harmonic
factors, `2:10` by default; `0` disables it), `Resonance`
(`"ToiviainenSnyder"`, `"vanNoorden"`, or `0`/`"no"`/`"off"` to disable),
`Threshold` and `Contrast` (peak selection) are forwarded to the core
pipeline. All the other `aud.tempo` options are accepted with MATLAB's
default values and must be left at their defaults (the Julia core uses a
fixed feature pipeline).

Returns the tuple `(tempo, curve, lags)`:
  * `Method="Signal"`: the tempo (BPM; `NaN` if no peak is found —
    MATLAB returns an empty tempo signal in that case), the (enhanced,
    resonance-weighted) autocorrelation curve, and its lag axis (s).
  * `Method="Pattern"`: the per-gap tempos (BPM), the onset times the
    values refer to, and an empty lag axis.
"""
function tempo(x; Method = "Signal",
               Min = 40, Max = 200,
               Enhanced = [2, 3, 4, 5, 6, 7, 8, 9, 10],
               Resonance = "ToiviainenSnyder",
               Threshold = 0, Contrast = 0.1,
               # the remaining aud.tempo options: accepted for MATLAB
               # compatibility, must stay at their defaults
               Sum = "Before", Filterbank = 10, FilterbankType = "Gammatone",
               FilterType = "IIR", Band = "Freq", HalfwaveCenter = false,
               Diff = true, HalfwaveDiff = false, Lambda = 1, Mu = 0,
               Log = false, Center = false, Smooth = false, Sampling = false,
               Complex = false, Inc = true, Median = [0.2, 1.3],
               Halfwave = true, Gauss = false, Autocor = false,
               NormalWindow = false, Phase = false, Spectrum = false,
               ZeroPad = 10000, Prod = false, Total = 1, Track = false,
               TrackMem = false, Fuse = false, Pref = [0, 0.2],
               MinRes = 1, Fill = true, Mean = false,
               FrameSize = 3, FrameHop = 0.1)
    if Method != "Signal" && Method != "Pattern"
        throw(ArgumentError(
            "Miningsuite.mus.tempo: Method must be \"Signal\" or \"Pattern\", " *
            "got \"$Method\"."))
    end
    if x isa Sequence || x isa SeqSequence
        if Method != "Pattern"
            throw(ArgumentError(
                "Miningsuite.mus.tempo: sequence input requires Method=\"Pattern\"."))
        end
        d = _mus_tempo(x)
        return d.ydata, d.xdata, Float64[]
    end
    if Method == "Pattern"
        throw(ArgumentError(
            "Miningsuite.mus.tempo: Method=\"Pattern\" requires a Sequence input, " *
            "got $(typeof(x))."))
    end
    # Method == "Signal"
    api_check("mus.tempo", "Sum", Sum, "Before")
    api_check("mus.tempo", "Filterbank", Filterbank, 10)
    api_check("mus.tempo", "FilterbankType", FilterbankType, "Gammatone")
    api_check("mus.tempo", "FilterType", FilterType, "IIR")
    api_check("mus.tempo", "Band", Band, "Freq")
    api_check("mus.tempo", "HalfwaveCenter", HalfwaveCenter, false)
    api_check("mus.tempo", "Diff", Diff, true)
    api_check("mus.tempo", "HalfwaveDiff", HalfwaveDiff, false)
    api_check("mus.tempo", "Lambda", Lambda, 1)
    api_check("mus.tempo", "Mu", Mu, 0)
    api_check("mus.tempo", "Log", Log, false)
    api_check("mus.tempo", "Center", Center, false)
    api_check("mus.tempo", "Smooth", Smooth, false)
    api_check("mus.tempo", "Sampling", Sampling, false)
    api_check("mus.tempo", "Complex", Complex, false)
    api_check("mus.tempo", "Inc", Inc, true)
    api_check("mus.tempo", "Median", Median, [0.2, 1.3])
    api_check("mus.tempo", "Halfwave", Halfwave, true)
    api_check("mus.tempo", "Gauss", Gauss, false)
    # In MATLAB, Autocor=0 and Autocor=1 give the same pipeline when
    # Spectrum=0 (aud.tempo.init forces aut=1 when both are 0); accept
    # both values and ignore them (the core pipeline is the autocor one).
    if !(Autocor in (0, 1))
        throw(ArgumentError(
            "Miningsuite.mus.tempo: Autocor must be 0 or 1, got $(repr(Autocor))."))
    end
    api_check("mus.tempo", "NormalWindow", NormalWindow, false)
    api_check("mus.tempo", "Phase", Phase, false)
    api_check("mus.tempo", "Spectrum", Spectrum, false)
    api_check("mus.tempo", "ZeroPad", ZeroPad, 10000)
    api_check("mus.tempo", "Prod", Prod, false)
    api_check("mus.tempo", "Total", Total, 1)
    api_check("mus.tempo", "Track", Track, false)
    api_check("mus.tempo", "TrackMem", TrackMem, false)
    api_check("mus.tempo", "Fuse", Fuse, false)
    api_check("mus.tempo", "Pref", Pref, [0, 0.2])
    api_check("mus.tempo", "MinRes", MinRes, 1)
    api_check("mus.tempo", "Fill", Fill, true)
    api_check("mus.tempo", "Mean", Mean, false)
    # Resonance: MATLAB's choice list (mus.autocor); "New" (an R2026a
    # addition) is not implemented by the Julia port.
    if !(Resonance in (0, "no", "off")) &&
        !(Resonance in ("ToiviainenSnyder", "vanNoorden"))
        throw(ArgumentError(
            "Miningsuite.mus.tempo: Resonance must be \"ToiviainenSnyder\", " *
            "\"vanNoorden\", 0, \"no\" or \"off\", got $(repr(Resonance))."))
    end
    x = _sig(x)
    bpm, c, lags = _tempo(x; mi = float(Min), ma = float(Max), enh = Enhanced,
                          reso = Resonance,
                          threshold = float(Threshold), contrast = float(Contrast),
                          fallback = false)
    return bpm, c, lags
end

# ===========================================================================
# mus.pitch
# ===========================================================================

"""
    pitch(x; Inter=0, Sampling=0, kwargs...)

Pitch estimation. MATLAB counterpart: `mus.pitch`.

For a scored sequence (`Sequence` / `SeqSequence`) the pitch classes
are computed from the note events (`Inter` interpolates between
events); for an audio `Signal` the pitch operator is applied
(additional `aud.pitch` options may be passed).
"""
function pitch(x; Inter = 0, Sampling = 0, kwargs...)
    if x isa Sequence || x isa SeqSequence
        api_check("mus.pitch", "Sampling", Sampling, 0)
        return _mus_pitch(x; inter = onoff(Inter))
    end
    api_check("mus.pitch", "Inter", Inter, 0)
    api_check("mus.pitch", "Sampling", Sampling, 0)
    x = _sig(x)
    return _pitch(x)
end

# ===========================================================================
# mus.spectrum
# ===========================================================================

"""
    spectrum(x; Min=0, Max=Inf, Cents=0, Collapsed=0,
             Resonance=0, Band="Freq", Bands=0, log=0, dB=0, Power=0,
             Mask=0, Terhardt=0, Frame=false, FrameSize=0.05,
             FrameHop=0.5)

Spectrum (music domain). MATLAB counterpart: `mus.spectrum`.

The signal spectrum with the music-domain options: `Cents` maps the
frequency axis to cents (relative to A4=`Tuning`), `Collapsed` folds
the cents spectrum into one octave, and `Resonance` applies the
Toiviainen–Snyder resonance weighting (`"ToiviainenSnyder"`). Returns
the spectrum as a `Data` object (`.ydata`, `.xdata`).
"""
function spectrum(x; Min = 0, Max = Inf, Cents = 0, Collapsed = 0,
                  Resonance = 0, Band = "Freq", Bands = 0, log = 0,
                  dB = 0, Power = 0, Mask = 0, Terhardt = 0,
                  Frame = false, FrameSize = 0.05, FrameHop = 0.5)
    api_check("mus.spectrum", "Band", Band, "Freq")
    api_check("mus.spectrum", "Bands", Bands, 0)
    api_check("mus.spectrum", "log", log, 0)
    api_check("mus.spectrum", "dB", dB, 0)
    api_check("mus.spectrum", "Power", Power, 0)
    api_check("mus.spectrum", "Mask", Mask, 0)
    api_check("mus.spectrum", "Terhardt", Terhardt, 0)
    api_check("mus.spectrum", "Frame", Frame, false)
    x = _sig(x)
    reso = Resonance in (0, "no", "off") ? "no" : string(Resonance)
    # The MATLAB default (key absent) is 0 / no resonance; "ToiviainenSnyder"
    # is the implemented keydefault; the other choices are unsupported.
    if !(reso in ("no", "ToiviainenSnyder"))
        api_check("mus.spectrum", "Resonance", Resonance, 0)
    end
    return _mus_spectrum(x; min = float(Min), max = float(Max),
                         cent = onoff(Cents),
                         collapsed = onoff(Collapsed), reso = reso)
end

# ===========================================================================
# mus.autocor
# ===========================================================================

"""
    autocor(x; Min=0, Max=Inf, scale="coeff", Generalized=2, Halfwave=0,
            Enhanced=nothing, Freq=0, Window=NaN, NormalWindow="On",
            Resonance=0)

Autocorrelation (music domain). MATLAB counterpart: `mus.autocor`.
Returns the autocorrelation `c` and the lag axis `lags` (s).
`Resonance` applies the `"ToiviainenSnyder"` or `"vanNoorden"`
weighting.
"""
function autocor(x; Min = 0, Max = Inf, scale = "coeff", Generalized = 2,
                 Halfwave = 0, Enhanced = nothing, Freq = 0, Window = NaN,
                 NormalWindow = "On", Resonance = 0)
    api_check("mus.autocor", "Freq", Freq, 0)
    api_check("mus.autocor", "Window", Window, NaN)
    api_check("mus.autocor", "NormalWindow", NormalWindow, "On")
    x = _sig(x)
    coeff = lowercase(string(scale)) == "coeff"
    reso = Resonance in (0, "no", "off") ? 0 : string(Resonance)
    c, lags = _mus_autocor(x; tmin = Min, tmax = Max, gener = Generalized,
                           coeff = coeff, reso = reso)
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
    return c, lags
end

# ===========================================================================
# mus.hcdf / mus.majorness / mus.tonalcentroid
# ===========================================================================

"""
    hcdf(x)

Harmonic content descriptor (HCDF). MATLAB counterpart: `mus.hcdf`.
Returns the 24×1 HCDF (the sum of the energy of the partials of each
of the 24 keys).
"""
hcdf(x) = _hcdf(_sig(x))

"""
    majorness(x; Strategy="Best")

Majorness. MATLAB counterpart: `mus.majorness`. The ratio of the
major-key strength to the minor-key strength of the best key.
"""
function majorness(x; Strategy = "Best")
    api_check("mus.majorness", "Strategy", Strategy, "Best")
    x = _sig(x)
    return _majorness(x)
end

"""
    tonalcentroid(x)

Tonal centroid. MATLAB counterpart: `mus.tonalcentroid`. Returns the
6-value tonal centroid (the key profile of the chromagram).
"""
tonalcentroid(x) = _tonalcentroid(_sig(x))

# ===========================================================================
# mus.pulseclarity
# ===========================================================================

"""
    pulseclarity(x; Resonance="ToiviainenSnyder", Model=0,
                 Stratg="MaxAutocor", Fea="Envelope", Method="Spectro",
                 FilterType="IIR", Filterbank=20, FilterbankType="Scheirer",
                 Band="Freq", HalfwaveDiff=0, Lambda=1, Smooth=0, Log=0,
                 Mu=100, Inc=1, Median=[0 0], Halfwave=0, Slope="Diff",
                 Enhanced=[], Min=40, Max=200, Sum="Before", Total=1,
                 Contrast=0.01, FrameSize=0.1, FrameHop=0.1) -> Float64

Pulse clarity. MATLAB counterpart: `mus.pulseclarity` (the
`aud.pulseclarity` variant with the `Resonance` weighting of the
autocorrelation, `ToiviainenSnyder` by default).

See [`Miningsuite.aud.pulseclarity`](@ref) for the option description; `Resonance`
selects the weighting of the autocorrelation: `"ToiviainenSnyder"` (default),
`"vanNoorden"`, or `0` / `"no"` / `"off"` (none).
"""
function pulseclarity(x; Resonance = "ToiviainenSnyder", Model = 0,
                      Stratg = "MaxAutocor", Fea = "Envelope",
                      Method = "Spectro", FilterType = "IIR",
                      Filterbank = 20, FilterbankType = "Scheirer",
                      Band = "Freq", HalfwaveDiff = 0, Lambda = 1,
                      Smooth = 0, Log = 0, Mu = 100, Inc = 1,
                      Median = [0, 0], Halfwave = 0, Slope = "Diff",
                      Enhanced = Int[], Min = 40, Max = 200,
                      Sum = "Before", Total = 1, Contrast = 0.01,
                      FrameSize = 0.1, FrameHop = 0.1)
    # `Resonance` is the one option `mus.pulseclarity` adds over
    # `aud.pulseclarity`; accept MATLAB's choice values and forward it to the
    # autocorrelation (0 / "no" / "off" mean none).
    if !(Resonance in (0, "no", "off")) &&
        !(Resonance in ("ToiviainenSnyder", "vanNoorden"))
        throw(ArgumentError(
            "Miningsuite.mus.pulseclarity: Resonance must be " *
            "\"ToiviainenSnyder\", \"vanNoorden\", 0, \"no\" or \"off\", " * "got $(repr(Resonance))."))
    end
    # options the port does not (yet) implement: locked to MATLAB's default.
    api_check("mus.pulseclarity", "Model", Model, 0)
    api_check("mus.pulseclarity", "Stratg", Stratg, "MaxAutocor")
    api_check("mus.pulseclarity", "Fea", Fea, "Envelope")
    api_check("mus.pulseclarity", "FilterType", FilterType, "IIR")
    api_check("mus.pulseclarity", "Band", Band, "Freq")
    api_check("mus.pulseclarity", "Log", Log, 0)
    api_check("mus.pulseclarity", "Inc", Inc, 1)
    api_check("mus.pulseclarity", "Median", Median, [0, 0])
    api_check("mus.pulseclarity", "Halfwave", Halfwave, 0)
    api_check("mus.pulseclarity", "Slope", Slope, "Diff")
    api_check("mus.pulseclarity", "Sum", Sum, "Before")
    # the no-frame pipeline always analyses 0.1 s frames.
    api_check("mus.pulseclarity", "FrameSize", FrameSize, 0.1)
    api_check("mus.pulseclarity", "FrameHop", FrameHop, 0.1)
    # `Total` / `Contrast` are peak-detection options; the `MaxAutocor`
    # value does not use them — accept and ignore them, as MATLAB does.
    x = _sig(x)
    pc, _, _ = _pulseclarity_core(x; method = Method, fb = Int(Filterbank),
                                  fbtype = FilterbankType, mu = Int(Mu),
                                  hwd = Int(HalfwaveDiff),
                                  lambda = float(Lambda),
                                  smooth = Int(Smooth),
                                  fsize = float(FrameSize),
                                  fhop = float(FrameHop),
                                  mi = float(Min), ma = float(Max),
                                  enh = Enhanced, reso = Resonance)
    return pc
end

# ===========================================================================
# mus.score / mus.group
# ===========================================================================

# MATLAB key -> score_options field name
const _SCORE_OPTS = Dict(
    "Notes" => :notes, "StartTime" => :t1, "EndTime" => :t2,
    "StartMetre" => :m1, "EndMetre" => :m2, "Channel" => :chan,
    "Mode" => :mode, "Spell" => :spell, "Group" => :group,
    "FuseRepeat" => :fuserepeat, "Broderie" => :broderie,
    "Passing" => :passing, "Retention" => :retention,
    "MetricAnchor" => :metricanchor, "Motif" => :motif,
    "Contour" => :contour, "Octave" => :mod12, "Chro" => :chro,
    "Dia" => :dia, "Onset" => :onset, "Metre" => :metre,
    "Events" => :events)

"""
    score(arg; Notes=missing, StartTime=missing, EndTime=missing,
          StartMetre=missing, EndMetre=missing, Channel=missing, Mode=0,
          Spell=0, Group=0, FuseRepeat=0, Broderie=0, Passing=0,
          Retention=0, MetricAnchor=NaN, Motif=0, Contour=0, Octave=0,
          Chro=1, Dia=1, Onset=0, Metre=0, Events=missing)

Score a piece of music. MATLAB counterpart: `mus.score`. `arg` is a
MIDI file path (a `String`) or a vector of note dicts (`:chro`,
`:ons`, `:dur`, `:chan`). With `Group=1` the events are clustered into
rhythmic/melodic groups. Returns the scored sequence.
"""
function score(arg; Notes = missing, StartTime = missing, EndTime = missing,
               StartMetre = missing, EndMetre = missing, Channel = missing,
               Mode = 0, Spell = 0, Group = 0, FuseRepeat = 0, Broderie = 0,
               Passing = 0, Retention = 0, MetricAnchor = NaN, Motif = 0,
               Contour = 0, Octave = 0, Chro = 1, Dia = 1, Onset = 0,
               Metre = 0, Events = missing)
    vals = Dict("Notes" => Notes, "StartTime" => StartTime,
                "EndTime" => EndTime, "StartMetre" => StartMetre,
                "EndMetre" => EndMetre, "Channel" => Channel,
                "Mode" => Mode, "Spell" => Spell, "Group" => Group,
                "FuseRepeat" => FuseRepeat, "Broderie" => Broderie,
                "Passing" => Passing, "Retention" => Retention,
                "MetricAnchor" => MetricAnchor, "Motif" => Motif,
                "Contour" => Contour, "Octave" => Octave, "Chro" => Chro,
                "Dia" => Dia, "Onset" => Onset, "Metre" => Metre,
                "Events" => Events)
    kw = Dict{Symbol,Any}(_SCORE_OPTS[k] => v for (k, v) in vals)
    return _mus_score(arg; kw...)
end

"""
    group(from, ioi1, ioi0, options, note, p1, memo, chan, ...)

Rhythmic/melodic grouping. MATLAB counterpart: `mus.group`. The
grouping engine is activated with `score(..., Group=1)`; this function
exposes the low-level grouping step (see `Score.jl`).
"""
group(args...; kwargs...) = mus_group(args...; kwargs...)

# ===========================================================================
# mus.sequence
# ===========================================================================

"""
    sequence(in, reso=50)

Build a sequence of notes. MATLAB counterpart: `mus.sequence`.

`in` is an nmat matrix (7 columns: onset, duration, channel, pitch,
velocity, onset-s, duration-s) — one `Sequence` is returned per
channel. A `(onsets, pitches)` tuple, two plain vectors, or two 1×N
row vectors (MATLAB's natural `mus.sequence(onsets, pitches)` call) give
a single `Sequence`.
"""
function sequence(in::Matrix, reso = 50)
    api_check("mus.sequence", "reso", reso, 50)
    # nmat columns: 3 = channel, 4 = pitch, 6 = onset (s)
    chans = sort(unique(in[:, 3]))
    out = Sequence[]
    for c in chans
        sel = in[in[:, 3] .== c, :]
        push!(out, _mus_sequence(sel[:, 6], Int.(sel[:, 4])))
    end
    return out
end

"""Tuple form: `sequence((onsets, pitches), reso=50)`."""
sequence((onsets, pitches), reso = 50) = _mus_sequence(onsets, pitches)

"""Two-vector form: `sequence(onsets, pitches, reso=50)`."""
function sequence(onsets::AbstractVector, pitches::AbstractVector, reso = 50)
    api_check("mus.sequence", "reso", reso, 50)
    return _mus_sequence(onsets, pitches)
end

"""Two row-vector form (MATLAB's natural call): `sequence(onsets, pitches, reso=50)`
with `onsets` and `pitches` as 1×N row vectors."""
function sequence(onsets::Matrix, pitches::Matrix, reso = 50)
    api_check("mus.sequence", "reso", reso, 50)
    return _mus_sequence(vec(onsets), vec(pitches))
end

# ===========================================================================
# mus.play / mus.output
# ===========================================================================

"""
    play(seq, ind=1, scal=nothing)

Play a sequence. MATLAB counterpart: `mus.play`. `ind` selects the
channel/sequence to play (1-based), `scal` the (de)scaling factor.
Returns the rendered `Signal`.
"""
function play(seq, ind = 1, scal = nothing)
    api_check("mus.play", "scal", scal, nothing)
    return _mus_play(seq; ind = Int(ind))
end

"""
    output(seq, name, ind=1)

Output a sequence to a file (text note table). MATLAB counterpart:
`mus.output`. Returns the number of patterns found.
"""
function output(seq, name, ind = 1)
    return _mus_output(seq, name; ind = Int(ind))
end

# ===========================================================================
# mus.midi2nmat / mus.pianoroll
# ===========================================================================

"""
    midi2nmat(file, Microton=0)

MIDI to note matrix. MATLAB counterpart: `mus.midi2nmat`. Returns
`(nmat, tempo)` — the 7-column note matrix (onset/duration in
beats, channel, pitch, velocity, onset/duration in seconds) and the
tempo (µs/quarter-note).
"""
function midi2nmat(file, Microton = 0)
    api_check("mus.midi2nmat", "Microton", Microton, 0)
    return _midi2nmat(file; microton = Int(Microton))
end

"""
    pianoroll(notes, concept=0, h=nothing; fs=100, range=(21, 108))

Pianoroll display data. MATLAB counterpart: `mus.pianoroll` (the
figure handle `h` is not supported in the headless port). `notes` is
an nmat matrix; returns the (pitch × time) activity matrix.
"""
function pianoroll(notes, concept = 0, h = nothing; fs = 100,
                   range = (21, 108))
    api_check("mus.pianoroll", "concept", concept, 0)
    api_check("mus.pianoroll", "h", h, nothing)
    # nmat columns: 4 = pitch, 6 = onset (s), 7 = duration (s)
    return _pianoroll(notes[:, 6], Int.(notes[:, 4]), notes[:, 7];
                      fs = fs, range = range)
end

# ===========================================================================
# mus.param / mus.paramstruct
# ===========================================================================

"""
    paramstruct(fields=["onset", "offset"])

Parameter structure. MATLAB counterpart: `mus.paramstruct` (the music
parameter set: onset, offset — or the audio set via
`paramstruct("audio")`).
"""
function paramstruct(fields = ["onset", "offset"])
    if fields isa AbstractString
        return fields == "audio" ? aud_paramstruct() : mus_paramstruct()
    end
    return mus_paramstruct()
end

"""
    param(ps, onset, offset)

Music parameter. MATLAB counterpart: `mus.param` (onset, offset in s).
"""
param(ps, onset, offset) = mus_param(ps, onset, offset)

# ===========================================================================
# mus.mode / mus.scale
# ===========================================================================

"""
    mode(name)

Mode. MATLAB counterpart: `mus.mode`. `name` is `"major"`, `"minor"`
or a vector of pitch-class intervals.
"""
mode(name) = _mus_mode(name)

"""
    scale(mode, tonic)

Scale. MATLAB counterpart: `mus.scale`. `mode` is a mode name ("major"/
"minor") or a `MusMode`; `tonic` the root pitch (MIDI or 0–11).
"""
function scale(mode, tonic)
    mode isa MusMode || (mode = _mus_mode(mode))
    return _mus_scale(mode, tonic)
end

# ===========================================================================
# mus.display
# ===========================================================================

"""
    display(x)

Display. MATLAB counterpart: `mus.display`. Plots the signal /
sequence (see `display_sig`).
"""
display(x) = _mus_display(x)

# ===========================================================================
# mus.features / mus.emotion (MIRToolbox feature battery + emotion)
# ===========================================================================

"""
    features(x; Stat=false, Segment=nothing)

Feature battery. MATLAB counterpart: `mus.features` (MIRToolbox
`mirfeatures`): the dynamics / fluctuation / rhythm / spectral / timbre /
tonal groups as a nested dict. With `Stat=true` each curve is replaced by
its statistics, as `mirfeatures(x,'Stat')`; with `Segment` (a vector of
`[start end]` pairs or a segment curve) one feature tree is returned per
segment.
"""
function features(x; Stat = false, Segment = nothing)
    return _features(_sig(x); Stat = Stat, Segment = Segment)
end

"""
    emotion(x)

8-D emotion prediction. MATLAB counterpart: `mus.emotion`.

Model note: MATLAB R2026a's `mus.emotion` wraps the 2009 Eerola model
(`miremotion`); this port maps `mus.emotion` to the **miremotionPT**
model instead (Box-Cox + multiple linear regression on the 65-feature
`features(x; Stat=true)` vector) — the model recommended in the mirt
sources. The 2009 Eerola model remains available as top-level
[`Miningsuite.emotion`](@ref).

Returns an [`EmotionPT`](@ref): valence, energy arousal, tension arousal,
anger, fear, happiness, sadness, tenderness. As in MATLAB, a NaN feature
(e.g. `tempo.Mean` on very short signals) propagates to all dimensions.
"""
emotion(x) = _emotion_pt(_sig(x))

"""
    emotionpt(x)

Emotion (miremotionPT model): an alias of [`mus.emotion`](@ref).
"""
emotionpt(x) = _emotion_pt(_sig(x))

end # module mus
