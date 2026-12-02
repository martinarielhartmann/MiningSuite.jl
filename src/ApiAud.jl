# ApiAud.jl — `aud` module: MATLAB-compatible auditory operators.
#
# The operator names and the option names/defaults match MATLAB MiningSuite
# (the `+aud` package, R2026a) exactly. See ApiCore.jl for the shared design:
#   * options use the MATLAB 'Key' names and MATLAB default values;
#   * an unsupported option set to a non-default value throws ArgumentError;
#   * operators accept a `Signal`, a `Data`/result object, or a WAV path.
#
# MATLAB counterparts implemented here:
#   aud.spectrum aud.flux aud.pitch aud.tempo aud.pulseclarity aud.mfcc
#   aud.envelope aud.events aud.eventdensity aud.brightness
#   aud.roughness aud.fluctuation aud.filterbank
#   aud.rhythmcomplexity   (Julia-only addition, after Hartmann)
#   aud.attacktime aud.attackslope aud.attackleap
#   aud.decaytime aud.decayslope aud.decayleap aud.duration
#   aud.param aud.paramstruct aud.score

"""
The `aud` namespace: auditory (filterbank-based) operators
(MATLAB `+aud` package, R2026a).

Operator names and option names/defaults match MATLAB exactly; options are
passed as Julia keyword arguments, and an option that is not yet implemented
throws `ArgumentError` when set to a non-default value. Operators accept a
[`Signal`](@ref), a result type, a `(y, x)` tuple, or a WAV file path.

Implemented operators: `spectrum` (gammatone/bark filterbank spectra),
`filterbank`, `flux`, `envelope`, `events`, `eventdensity`, `pitch`,
`tempo`, `pulseclarity`, `mfcc`, `brightness`, `roughness`, `fluctuation`,
`rhythmcomplexity` (Julia-only), `duration`, and the amplitude-envelope descriptors `attacktime`,
`attackslope`, `attackleap`, `decaytime`, `decayslope`, `decayleap`.
`param` / `paramstruct` / `score` provide the MATLAB-style parameter
extraction and scoring used by the `mus` namespace.
"""
module aud

using ..Miningsuite: Signal, loadwav,
                      as_signal, api_check, onoff,
                      # spectral / auditory representations
                      aud_spectrum, aud_flux,
                      mfcc as _mfcc,
                      # pitch / tempo / pulse
                      pitch as _pitch,
                      tempo as _tempo,
                      pulseclarity as _pulseclarity,
                      _pulseclarity_core,
                      # envelope / events
                      envelope as _envelope,
                      events as _events,
                      eventdensity as _eventdensity,
                      flux as _flux, peaks as _peaks,
                      _events_post, _causal_ma, spectro_envelope,
                      # dynamics
                      attacktime as _attacktime,
                      attackslope as _attackslope,
                      attackleap as _attackleap,
                      decaytime as _decaytime,
                      decayslope as _decayslope,
                      decayleap as _decayleap,
                      aud_duration as _aud_duration,
                      # auditory features
                      brightness as _brightness,
                      roughness as _roughness,
                      fluctuation as _fluctuation,
                      rhythmcomplexity as _rhythmcomplexity,
                      # filterbank / parameters / score
                      aud_filterbank,
                      aud_paramstruct, aud_param, aud_score

# ---------------------------------------------------------------------------
# input adapter (Signal / Data / WAV path)
# ---------------------------------------------------------------------------
# MATLAB option values can be NaN ("not set"); only floats can be.
_nan(v) = v isa AbstractFloat ? isnan(v) : false

function _sig(x)
    x isa Signal && return x
    if x isa AbstractString
        return loadwav(x)
    end
    return as_signal(x)
end

# ===========================================================================
# aud.spectrum
# ===========================================================================

"""
    spectrum(x; Band="Freq", Bands=0, Min=0, Max=Inf, Resonance=0,
             log=0, dB=0, Power=0, Mask=0, Terhardt=0,
             Frame=false, FrameSize=0.05, FrameHop=0.5, Window="hamming")

Auditory spectral representation. MATLAB counterpart: `aud.spectrum`.

`Band` selects the frequency domain (`"Freq"` linear, `"Mel"` or `"Bark"`
filterbanks; `Bands` is the number of mel/bark bands, 40 when 0).
`log`/`dB` apply the log10 / dB scaling (with cropping when `dB` is
finite), `Power` squares the magnitude, `Mask` applies the Schroeder
spreading function and `Terhardt` the audibility weighting. With
`Frame` the spectrum is computed per frame (0.05 s, hop 0.5 by default).

Returns the band/frame matrix (`bands × frames`), as MATLAB's
`aud.spectrum(...).Ydata`.
"""
function spectrum(x; Band = "Freq", Bands = 0, Min = 0.0, Max = Inf,
                  Resonance = 0, log = 0, dB = 0, Power = 0, Mask = 0,
                  Terhardt = 0, Frame = false, FrameSize = 0.05,
                  FrameHop = 0.5, Window = "hamming")
    api_check("aud.spectrum", "Resonance", Resonance, 0)
    api_check("aud.spectrum", "Window", Window, "hamming")
    b = uppercase(string(Band))
    band = b == "FREQ" ? :Freq : (b == "BARK" ? :Bark : :Mel)
    if Bands isa AbstractVector
        # MATLAB `aud.spectrum` `Bands` is a scalar band count (0 = 40);
        # unlike `sig.filterbank` it does not accept explicit cut-offs.
        throw(ArgumentError(
            "Miningsuite.aud.spectrum: 'Bands' must be a scalar number of " *
            "bands (0 = 40), not a vector."))
    end
    x = _sig(x)
    return aud_spectrum(x; band = band,
                        nbbands = Int(Bands) == 0 ? 40 : Int(Bands),
                        fmin = float(Min), fmax = float(Max),
                        db = float(dB), log = onoff(log),
                        power = onoff(Power), mask = onoff(Mask),
                        terhardt = onoff(Terhardt), frame = onoff(Frame),
                        fsize = FrameSize, fhop = FrameHop)
end

# ===========================================================================
# aud.flux
# ===========================================================================

"""
    flux(x; FrameSize=0.05, FrameHop=0.5, Dist="Euclidean", Inc=0,
         BackSmooth="", Complex=0, Gaps=0, Halfwave=0, Median=[0 0],
         SubBand="Manual")

Spectral flux (onset strength). MATLAB counterpart: `aud.flux`.

The signal is decomposed with the sub-band filterbank (`SubBand` =
`"Manual"` (the 10-band elliptic bank), `"Gammatone"` or `"2Channels"`),
framed, and the frame-to-frame `Dist`ance between the band spectra is
computed per channel: `"Euclidean"` (default) or `"City"` (city-block / L1);
`Inc=1` restricts each per-bin difference to its positive part. Returns
the flux matrix `(nframes-1) × nchan`.

Note: in R2026a the direct `aud.flux` call is broken (`sig.frame(x, flag)`
rejects the internal frame flag), so this implements the documented
pipeline `filterbank → frame → spectrum → sig.flux` (the pipeline the
reference outputs were generated with). The flux `Median`, `Halfwave`,
`BackSmooth`, `Gaps` and `Complex` options are declared by MATLAB but never
applied to `aud.flux` (its "after" stage is empty) and are rejected here.
"""
function flux(x; FrameSize = 0.05, FrameHop = 0.5, Dist = "Euclidean",
              Inc = 0, BackSmooth = "", Complex = 0, Gaps = 0, Halfwave = 0,
              Median = [0, 0], SubBand = "Manual")
    dist = lowercase(string(Dist))
    if dist != "euclidean" && dist != "city"
        throw(ArgumentError(
            "Miningsuite.aud.flux: unknown 'Dist' $Dist " *
            "(expected 'Euclidean' or 'City')."))
    end
    api_check("aud.flux", "BackSmooth", BackSmooth, "")
    api_check("aud.flux", "Complex", Complex, 0)
    api_check("aud.flux", "Gaps", Gaps, 0)
    api_check("aud.flux", "Halfwave", Halfwave, 0)
    api_check("aud.flux", "Median", Median, [0, 0])
    # NOTE: written via Symbol() because `:2Channels` is not a valid symbol
    # literal (digit-initial); in expression context it parses as `:2`
    # followed by the identifier `Channels`.
    sb = uppercase(string(SubBand))
    sb = sb == "GAMMATONE" ? :Gammatone :
         sb == "2CHANNELS" ? Symbol("2Channels") : :Manual
    x = _sig(x)
    return aud_flux(x; fsize = FrameSize, fhop = FrameHop, sb = sb,
                    dist = dist == "city" ? :city : :euclidean,
                    inc = onoff(Inc))
end

# ===========================================================================
# aud.pitch
# ===========================================================================

"""
    pitch(x; Autocor=false, Enhanced=[2 3 4 5 6 7 8 9 10],
          FilterType="2Channels", Sum=true, Generalized=0.5,
          AutocorSpectrum=false, Spectrum=false, Res=NaN, dB=false,
          Normal=false, Cepstrum=false, Total=Inf, Multi=false, Mono=false,
          Min=75, Max=2400, Contrast=0.1, Threshold=0.4,
          Order="Amplitude", Reso=false, Stable=[Inf 0], Median=false,
          Track=false, Tolonen=false, FrameSize=0.0464, FrameHop=0.2)

Pitch estimation. MATLAB counterpart: `aud.pitch`.

Returns `(pitches, result)` — the vector of pitch frequencies (Hz) and a
`PeakResult` (`.pos` the peak times in s, `.val` the normalised peak
amplitudes); the result is empty when no peak passes the thresholds, as
MATLAB returns an empty pitch signal in that case. The default settings
apply the 2-channel band-pass followed by the generalised autocorrelation
(YIN-style, `Generalized` exponent); `Min`/`Max` bound the pitch range,
`Contrast` the relative peak height and `Threshold` the absolute one.

`Enhanced`, `FilterType` (`"2Channels"`/`"NoFilterBank"`/`"Gammatone"`),
`Total`, `Order` (`"Amplitude"`/`"Abscissa"`) and `Mono` (forces
`Total=1`, as MATLAB does) are forwarded to the core pipeline. `Tolonen`
reproduces MATLAB's preset (`Enhanced=2:10`, `Generalized=.67`,
`FilterType="2Channels"`, overriding whatever was passed for those three,
exactly as `aud.pitch.init` does). `Autocor` is accepted as `0` or `1`
(both select the same default pipeline in MATLAB, since `Cepstrum`,
`Spectrum` and `AutocorSpectrum` remain unported); `Multi` and `Track` are
accepted but, like in MATLAB itself (`Multi` is declared but never read by
`aud.pitch`; `Track` is commented "Not used yet"), have no effect.
`Stable`/`Median` are accepted but, as in MATLAB (which only warns
`'...not available yet'` and otherwise ignores them), do not change the
result.
"""
function pitch(x; Autocor = false, Enhanced = [2, 3, 4, 5, 6, 7, 8, 9, 10],
               FilterType = "2Channels", Sum = true, Generalized = 0.5,
               AutocorSpectrum = false, Spectrum = false, Res = NaN,
               dB = false, Normal = false, Cepstrum = false, Total = Inf,
               Multi = false, Mono = false, Min = 75.0, Max = 2400.0,
               Contrast = 0.1, Threshold = 0.4, Order = "Amplitude",
               Reso = false, Stable = [Inf, 0], Median = false, Track = false,
               Tolonen = false, FrameSize = 0.0464, FrameHop = 0.2)
    if !(Autocor in (0, 1, false, true))
        throw(ArgumentError(
            "Miningsuite.aud.pitch: Autocor must be 0 or 1, got $(repr(Autocor))."))
    end
    api_check("aud.pitch", "Sum", Sum, true)
    api_check("aud.pitch", "AutocorSpectrum", AutocorSpectrum, false)
    api_check("aud.pitch", "Spectrum", Spectrum, false)
    api_check("aud.pitch", "Res", Res, NaN)
    api_check("aud.pitch", "dB", dB, false)
    api_check("aud.pitch", "Normal", Normal, false)
    api_check("aud.pitch", "Cepstrum", Cepstrum, false)
    api_check("aud.pitch", "Reso", Reso, false)   # 'SemiTone' not yet ported
    api_check("aud.pitch", "FrameSize", FrameSize, 0.0464)
    api_check("aud.pitch", "FrameHop", FrameHop, 0.2)
    # `FilterType` -> internal Symbol (`:2Channels` is not a symbol literal).
    ft = uppercase(string(FilterType))
    filtertype = ft == "NOFILTERBANK" ? :NoFilterBank :
                 ft == "GAMMATONE"    ? :Gammatone :
                 ft == "2CHANNELS"    ? Symbol("2Channels") :
                 throw(ArgumentError(
                     "Miningsuite.aud.pitch: unknown 'FilterType' $(repr(FilterType)) " *
                     "(expected 'NoFilterBank', '2Channels' or 'Gammatone')."))
    gener = float(Generalized)
    enh = Enhanced
    if onoff(Tolonen)
        # MATLAB `aud.pitch.init`: `Tolonen` unconditionally overrides
        # Enhanced/Generalized/FilterType, regardless of what was passed.
        enh = 2:10
        gener = 0.67
        filtertype = Symbol("2Channels")
    end
    ord = uppercase(string(Order))
    order = ord == "ABSCISSA" ? :abscissa :
            ord == "AMPLITUDE" ? :amplitude :
            throw(ArgumentError(
                "Miningsuite.aud.pitch: unknown 'Order' $(repr(Order)) " *
                "(expected 'Amplitude' or 'Abscissa')."))
    total = onoff(Mono) ? 1 : Total   # MATLAB: `Mono` forces `Total=1`
    x = _sig(x)
    pf, t = _pitch(x; fmin = float(Min), fmax = float(Max),
                   contrast = float(Contrast), threshold = float(Threshold),
                   gener = gener, enh = enh, filtertype = filtertype,
                   total = float(total), order = order)
    return pf, t
end

# ===========================================================================
# aud.tempo
# ===========================================================================

"""
    tempo(x; Sum="Before", Method="Envelope", Filterbank=10,
          FilterbankType="Gammatone", FilterType="IIR", Band="Freq",
          HalfwaveCenter=false, Diff=true, HalfwaveDiff=false, Lambda=1,
          Mu=0, Log=false, Center=false, Smooth=false, Sampling=false,
          Complex=false, Inc=true, Median=[0.2 1.3], Halfwave=true,
          Gauss=false, Autocor=false, NormalWindow=false,
          Enhanced=[2 3 4 5 6 7 8 9 10], Resonance="ToiviainenSnyder",
          Phase=false, Spectrum=false, ZeroPad=10000, Prod=false, Total=1,
          Threshold=0, Contrast=0.1, Min=40, Max=200, Track=false,
          TrackMem=false, Fuse=false, Pref=[0 0.2], MinRes=1, Fill=true,
          Mean=false, FrameSize=3, FrameHop=0.1)

Tempo estimation. MATLAB counterpart: `aud.tempo`.

Returns `(tempo, times, rate)` — the estimated tempo (BPM; `NaN` if no
peak is found, as MATLAB returns an empty tempo signal in that case),
the autocorrelation curve, and its lag axis (s). The default
(`Method="Envelope"`) follows the MATLAB `aud.tempo` default pipeline:
gammatone filterbank (10 channels) → per-channel half-wave IIR envelope
(tau = 0.02 s) → summed channel-difference novelty curve → autocorrelation
in `[Min, Max]` BPM (40–200 by default) with MIRautocor enhancement
(`Enhanced`) → strongest peak → `60 / peakpos` BPM. Note that, unlike
`mus.tempo`, MATLAB's `aud.tempo` never applies the `Resonance`
weighting (its autocorrelation is computed with `sig.autocor`, not
`mus.autocor`); the option is accepted for MATLAB compatibility but is
ignored, so `aud.tempo(x)` equals `mus.tempo(x, Resonance=0)`.
"""
function tempo(x; Sum = "Before", Method = "Envelope", Filterbank = 10,
               FilterbankType = "Gammatone", FilterType = "IIR", Band = "Freq",
               HalfwaveCenter = false, Diff = true, HalfwaveDiff = false,
               Lambda = 1, Mu = 0, Log = false, Center = false, Smooth = false,
               Sampling = false, Complex = false, Inc = true,
               Median = [0.2, 1.3], Halfwave = true, Gauss = false,
               Autocor = false, NormalWindow = false,
               Enhanced = [2, 3, 4, 5, 6, 7, 8, 9, 10],
               Resonance = "ToiviainenSnyder", Phase = false,
               Spectrum = false, ZeroPad = 10000, Prod = false, Total = 1,
               Threshold = 0, Contrast = 0.1, Min = 40, Max = 200,
               Track = false, TrackMem = false, Fuse = false,
               Pref = [0, 0.2], MinRes = 1, Fill = true, Mean = false,
               FrameSize = 3, FrameHop = 0.1)
    api_check("aud.tempo", "Sum", Sum, "Before")
    api_check("aud.tempo", "Method", Method, "Envelope")
    api_check("aud.tempo", "Filterbank", Filterbank, 10)
    api_check("aud.tempo", "FilterbankType", FilterbankType, "Gammatone")
    api_check("aud.tempo", "FilterType", FilterType, "IIR")
    api_check("aud.tempo", "Band", Band, "Freq")
    api_check("aud.tempo", "HalfwaveCenter", HalfwaveCenter, false)
    api_check("aud.tempo", "Diff", Diff, true)
    api_check("aud.tempo", "HalfwaveDiff", HalfwaveDiff, false)
    api_check("aud.tempo", "Lambda", Lambda, 1)
    api_check("aud.tempo", "Mu", Mu, 0)
    api_check("aud.tempo", "Log", Log, false)
    api_check("aud.tempo", "Center", Center, false)
    api_check("aud.tempo", "Smooth", Smooth, false)
    api_check("aud.tempo", "Sampling", Sampling, false)
    api_check("aud.tempo", "Complex", Complex, false)
    api_check("aud.tempo", "Inc", Inc, true)
    api_check("aud.tempo", "Median", Median, [0.2, 1.3])
    api_check("aud.tempo", "Halfwave", Halfwave, true)
    api_check("aud.tempo", "Gauss", Gauss, false)
    # In MATLAB, Autocor=0 and Autocor=1 give the same pipeline when
    # Spectrum=0 (aud.tempo.init forces aut=1 when both are 0); accept
    # both values and ignore them (the core pipeline is the autocor one).
    if !(Autocor in (0, 1))
        throw(ArgumentError(
            "Miningsuite.aud.tempo: Autocor must be 0 or 1, got $(repr(Autocor))."))
    end
    api_check("aud.tempo", "NormalWindow", NormalWindow, false)
    # Resonance is a valid MATLAB option here, but aud.tempo's pipeline
    # (sig.autocor) never reads it — accept MATLAB's choice values and
    # ignore the value, exactly as MATLAB does.
    if !(Resonance in (0, "no", "off")) &&
        !(Resonance in ("ToiviainenSnyder", "vanNoorden", "New"))
        throw(ArgumentError(
            "Miningsuite.aud.tempo: Resonance must be \"ToiviainenSnyder\", " *
            "\"vanNoorden\", \"New\", 0, \"no\" or \"off\", got $(repr(Resonance))."))
    end
    api_check("aud.tempo", "Phase", Phase, false)
    api_check("aud.tempo", "Spectrum", Spectrum, false)
    api_check("aud.tempo", "ZeroPad", ZeroPad, 10000)
    api_check("aud.tempo", "Prod", Prod, false)
    api_check("aud.tempo", "Total", Total, 1)
    api_check("aud.tempo", "Track", Track, false)
    api_check("aud.tempo", "TrackMem", TrackMem, false)
    api_check("aud.tempo", "Fuse", Fuse, false)
    api_check("aud.tempo", "Pref", Pref, [0, 0.2])
    api_check("aud.tempo", "MinRes", MinRes, 1)
    api_check("aud.tempo", "Fill", Fill, true)
    api_check("aud.tempo", "Mean", Mean, false)
    x = _sig(x)
    # `Enhanced` (MIRautocor harmonic factors, MATLAB default 2:10) is
    # applied by the core tempo pipeline.
    # reso = 0: aud.tempo (unlike mus.tempo) does not apply resonance.
    bpm, t, rate = _tempo(x; mi = float(Min), ma = float(Max),
                          fsize = float(FrameSize), fhop = float(FrameHop),
                          enh = Enhanced, reso = 0,
                          threshold = float(Threshold), contrast = float(Contrast),
                          fallback = false)
    return bpm, t, rate
end

# ===========================================================================
# aud.pulseclarity
# ===========================================================================

"""
    pulseclarity(x; Model=0, Stratg="MaxAutocor", Fea="Envelope",
                 Method="Spectro", FilterType="IIR", Filterbank=20,
                 FilterbankType="Scheirer", Band="Freq", HalfwaveDiff=0,
                 Lambda=1, Smooth=0, Log=0, Mu=100, Inc=1,
                 Median=[0 0], Halfwave=0, Slope="Diff", Enhanced=[],
                 Min=40, Max=200, Sum="Before", Total=1, Contrast=0.01,
                 FrameSize=0.1, FrameHop=0.1) -> Float64

Pulse clarity. MATLAB counterpart: `aud.pulseclarity`.

Estimates the clarity of the perceptual pulse with the `MaxAutocor`
strategy: the maximum of the (optionally MIRautocor-enhanced)
autocorrelation of the novelty curve, over the lag range of the `Min`–`Max`
BPM tempo range (default 40–200 BPM). A value near 1 means a very clear
(periodic) pulse; a value near 0 (or negative) an aperiodic one.

The novelty curve is the `aud.events` envelope — the `Spectro` method by
default, or the `Filter` method with a `Gammatone` / `Scheirer` / `Klapuri`
filterbank (`Method`, `Filterbank`, `FilterbankType`) — followed by the
`Mu`-law, `HalfwaveDiff`, `Lambda` and `Smooth` post-processing of
`aud.pulseclarity` (the `Enhanced` option is the MIRautocor harmonic
factors, none by default, as in MATLAB). Use [`Miningsuite.mus.pulseclarity`](@ref) for
the variant that applies a `Resonance` weighting to the autocorrelation.
"""
function pulseclarity(x; Model = 0, Stratg = "MaxAutocor", Fea = "Envelope",
                      Method = "Spectro", FilterType = "IIR",
                      Filterbank = 20, FilterbankType = "Scheirer",
                      Band = "Freq", HalfwaveDiff = 0, Lambda = 1,
                      Smooth = 0, Log = 0, Mu = 100, Inc = 1,
                      Median = [0, 0], Halfwave = 0, Slope = "Diff",
                      Enhanced = Int[], Min = 40, Max = 200,
                      Sum = "Before", Total = 1, Contrast = 0.01,
                      FrameSize = 0.1, FrameHop = 0.1)
    # options the port does not (yet) implement: locked to MATLAB's default.
    api_check("aud.pulseclarity", "Model", Model, 0)
    api_check("aud.pulseclarity", "Stratg", Stratg, "MaxAutocor")
    api_check("aud.pulseclarity", "Fea", Fea, "Envelope")
    api_check("aud.pulseclarity", "FilterType", FilterType, "IIR")
    api_check("aud.pulseclarity", "Band", Band, "Freq")
    api_check("aud.pulseclarity", "Log", Log, 0)
    api_check("aud.pulseclarity", "Inc", Inc, 1)
    api_check("aud.pulseclarity", "Median", Median, [0, 0])
    api_check("aud.pulseclarity", "Halfwave", Halfwave, 0)
    api_check("aud.pulseclarity", "Slope", Slope, "Diff")
    api_check("aud.pulseclarity", "Sum", Sum, "Before")
    # the no-frame pipeline always analyses 0.1 s frames (MATLAB's
    # `aud.pulseclarity` does not forward `FrameSize` / `FrameHop` to the
    # novelty of the no-frame path).
    api_check("aud.pulseclarity", "FrameSize", FrameSize, 0.1)
    api_check("aud.pulseclarity", "FrameHop", FrameHop, 0.1)
    # `Total` / `Contrast` are peak-detection options; the `MaxAutocor`
    # value (the maximum of the curve) does not use them — accept and
    # ignore them, exactly as MATLAB's `MaxAutocor` main does.
    x = _sig(x)
    pc, _, _ = _pulseclarity_core(x; method = Method, fb = Int(Filterbank),
                                  fbtype = FilterbankType, mu = Int(Mu),
                                  hwd = Int(HalfwaveDiff),
                                  lambda = float(Lambda),
                                  smooth = Int(Smooth),
                                  fsize = float(FrameSize),
                                  fhop = float(FrameHop),
                                  mi = float(Min), ma = float(Max),
                                  enh = Enhanced, reso = 0)
    return pc
end

# ===========================================================================
# aud.mfcc
# ===========================================================================

"""
    mfcc(x; Bands=40, Rank=1:13, Delta=0, Radius=2, Frame=0,
         FrameSize=0.05, FrameHop=0.5)

Mel-frequency cepstral coefficients. MATLAB counterpart: `aud.mfcc`.

Returns `length(Rank) × (Frame ? nframes : 1)`: the orthonormal DCT-II
of the log-mel spectrum. `Delta` applies the HTK delta derivative
`Delta` times (smoothing radius `Radius`).
"""
function mfcc(x; Bands = 40, Rank = 1:13, Delta = 0, Radius = 2,
              Frame = false, FrameSize = 0.05, FrameHop = 0.5)
    x = _sig(x)
    # MATLAB `Rank` is a vector of coefficient indices (default 1:13); a
    # scalar `Rank=k` selects only the k-th coefficient. `collect` on a
    # scalar would give a 0-d array, so normalise to a 1-element vector.
    rk = Rank isa AbstractVector ? collect(Rank) : [Rank]
    return _mfcc(x; nbbands = Int(Bands), rank = rk,
                 frame = onoff(Frame), fsize = FrameSize, fhop = FrameHop,
                 delta = Int(Delta), radius = Int(Radius))
end

# ===========================================================================
# aud.envelope
# ===========================================================================

"""
    envelope(x; Presel=0, Mu=0, Lambda=0, Method="Filter", Hilbert=0,
             Decim=0, FilterType="IIR", Tau=0.02, CutOff=0, Down=missing,
             UpSample=0, Complex=0, PowerSpectrum=0, TimeSmooth=0,
             SpectroFrame=0.05, Sampling=0, Halfwave=0, Center=0,
             HalfwaveCenter=0, Log=0, MinLog=0, Power=0, Diff=0,
             HalfwaveDiff=0, Smooth=0, Gauss=0, Normal=0)

Auditory envelope. MATLAB counterpart: `aud.envelope` (the `sig.envelope`
variant with the auditory pre-selection options `Presel`, `Mu`,
`Lambda`). Returns the envelope as a `Data` object (`.ydata` values,
`.xdata` times).
"""
function envelope(x; Presel = 0, Mu = 0, Lambda = 0,
                  Method = "Filter", Hilbert = 0, Decim = 0,
                  FilterType = "IIR", Tau = 0.02, CutOff = 0,
                  Down = missing, UpSample = 0, Complex = 0,
                  PowerSpectrum = 0, TimeSmooth = 0, SpectroFrame = 0.05,
                  Sampling = 0, Halfwave = 0, Center = 0,
                  HalfwaveCenter = 0, Log = 0, MinLog = 0, Power = 0,
                  Diff = 0, HalfwaveDiff = 0, Smooth = 0, Gauss = 0,
                  Normal = 0)
    api_check("aud.envelope", "Presel", Presel, 0)
    api_check("aud.envelope", "Mu", Mu, 0)
    api_check("aud.envelope", "Lambda", Lambda, 0)
    api_check("aud.envelope", "CutOff", CutOff, 0)
    api_check("aud.envelope", "Complex", Complex, 0)
    api_check("aud.envelope", "PowerSpectrum", PowerSpectrum, 0)
    api_check("aud.envelope", "TimeSmooth", TimeSmooth, 0)
    api_check("aud.envelope", "Sampling", Sampling, 0)
    api_check("aud.envelope", "HalfwaveCenter", HalfwaveCenter, 0)
    api_check("aud.envelope", "MinLog", MinLog, 0)
    api_check("aud.envelope", "Power", Power, 0)
    api_check("aud.envelope", "Normal", Normal, 0)
    api_check("aud.envelope", "SpectroFrame", SpectroFrame, 0.05)
    x = _sig(x)
    return _envelope(
        x;
        method = uppercase(string(Method)) == "SPECTRO" ? :Spectro : :Filter,
        hilb = onoff(Hilbert),
        tau = Tau,
        filter = uppercase(string(FilterType)) == "FFT" ? :FFT : :IIR,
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
end

# ===========================================================================
# aud.events
# ===========================================================================

"""
    events(x; Method="Spectro", FilterType=NaN, Tau=0.02, CutOff=37,
           Filterbank=NaN, Decim=0, Hilbert=NaN, SpectroFrame=NaN,
           PowerSpectrum=1, TimeSmooth=0, Mu=0, Sum=1, Normal=1,
           Power=0, Diff=0, HalfwaveDiff=0, Lambda=1, Smooth=0,
           HalfwaveCenter=0, Log=0, MinLog=0, Center=0,
           SpectralFlux=0, Inc=1,
           Contrast=NaN, Threshold=0.0, Valleys=0, Single=0, Detect="Peaks")

Event detection. MATLAB counterpart: `aud.events` (the `sig.events`
pipeline on the auditory signal, with the filterbank novelty curve).
Returns `(onsets, curve, rate)`: event times (s), the onset curve and its
rate (Hz).

**Curve**
  * `Method="Spectro"` (default) — the spectro envelope framed with
    `SpectroFrame=[size hop]` (default `[0.1 0.1]`), `PowerSpectrum`,
    `TimeSmooth` (keydefault 10);
  * `Method="Filter"` — per-channel envelope of the gammatone filterbank
    (`Filterbank` channels, MATLAB default 40; `0`/`1` = no filterbank):
    `FilterType` (default `:IIR`), `Tau`, `CutOff`, `Hilbert`, `Decim`
    (pre-decimation), `Mu` (gamma-mu rescale, keydefault 100); channels are
    summed over the frequency axis (`Sum`, default 1) before the
    post-options;
  * `SpectralFlux` adds a flux to the curve (`Inc`, MATLAB default 1,
    positive-part only).

**Post-options** (MATLAB order, applied before peak picking): `Power`,
`Diff` / `HalfwaveDiff` (with the `Lambda` difference gain, default 1),
`Smooth` (keydefault 30), `HalfwaveCenter`, `Normal` (default 1), `Log`,
`Center`, `MinLog`.

**Peaks**: `Contrast` (NaN → 0.01), `Threshold`, `Valleys`/`Detect`,
`Single`.

Not implemented (throws if set to a non-default value): `Envelope`,
`FilterbankType`, `Band`, `PreSilence`, `PostSilence`, `Down`, `Sampling`,
`UpSample`, `Gauss`, `Complex`, `Median`, `Halfwave`, `Pitch`, `Min`, `Max`,
`Novelty`, `KernelSize`, `SmoothGate`, `Emerge`, `MinRes`, `NoModif`,
`Presel`, `Attack`, `Decay`.
"""
function events(x; Method = "Spectro", FilterType = NaN, Tau = 0.02,
                CutOff = 37, Filterbank = NaN,
                Decim = 0, Hilbert = NaN, SpectroFrame = NaN,
                PowerSpectrum = 1, TimeSmooth = 0, Mu = 0, Sum = 1,
                Normal = 1, Power = 0, Diff = 0, HalfwaveDiff = 0,
                Lambda = 1, Smooth = 0, HalfwaveCenter = 0, Log = 0,
                MinLog = 0, Center = 0, SpectralFlux = 0, Inc = 1,
                Contrast = NaN, Threshold = 0.0, Valleys = 0, Single = 0,
                Detect = "Peaks",
                Envelope = NaN, FilterbankType = "Gammatone", Band = "Freq",
                PreSilence = 0, PostSilence = 0, Down = NaN, Sampling = 0,
                UpSample = 0, Gauss = 0, Complex = 0,
                Median = [0.2, 1.3], Halfwave = 1, Pitch = 0, Min = 30,
                Max = 1000, Novelty = 0,
                KernelSize = 0, SmoothGate = "", Emerge = "", MinRes = 10,
                NoModif = 0, Presel = "", Attack = "", Decay = "")
    api_check("aud.events", "Envelope", Envelope, NaN)
    api_check("aud.events", "FilterbankType", FilterbankType, "Gammatone")
    api_check("aud.events", "Band", Band, "Freq")
    api_check("aud.events", "PreSilence", PreSilence, 0)
    api_check("aud.events", "PostSilence", PostSilence, 0)
    api_check("aud.events", "Down", Down, NaN)
    api_check("aud.events", "Sampling", Sampling, 0)
    api_check("aud.events", "UpSample", UpSample, 0)
    api_check("aud.events", "Gauss", Gauss, 0)
    api_check("aud.events", "Complex", Complex, 0)
    api_check("aud.events", "Median", Median, [0.2, 1.3])
    api_check("aud.events", "Halfwave", Halfwave, 1)
    api_check("aud.events", "Pitch", Pitch, 0)
    api_check("aud.events", "Min", Min, 30)
    api_check("aud.events", "Max", Max, 1000)
    api_check("aud.events", "Novelty", Novelty, 0)
    api_check("aud.events", "KernelSize", KernelSize, 0)
    api_check("aud.events", "SmoothGate", SmoothGate, "")
    api_check("aud.events", "Emerge", Emerge, "")
    api_check("aud.events", "MinRes", MinRes, 10)
    api_check("aud.events", "NoModif", NoModif, 0)
    api_check("aud.events", "Presel", Presel, "")
    api_check("aud.events", "Attack", Attack, "")
    api_check("aud.events", "Decay", Decay, "")
    api_check("aud.events", "Sum", Sum, 1)

    x = _sig(x)
    meth = uppercase(string(Method))
    if !(meth in ("SPECTRO", "FILTER", "FLUX"))
        throw(ArgumentError(
            "Miningsuite.aud.events: Method must be \"Spectro\" or \"Filter\" " *
            "(got $(repr(Method)))"))
    end
    m = meth == "FILTER" ? :filter : (meth == "FLUX" ? :flux : :spectro)

    # SpectroFrame [size hop]; the MATLAB default is [.1 .1].
    fsize, fhop = 0.1, 0.1
    if SpectroFrame isa AbstractVector && length(SpectroFrame) == 2 &&
       !isnan(SpectroFrame[1]) && !isnan(SpectroFrame[2])
        fsize, fhop = SpectroFrame[1], SpectroFrame[2]
    end

    # TimeSmooth / Smooth: MATLAB keydefault (10 / 30) on Boolean-on.
    ts = TimeSmooth > 1 ? TimeSmooth : (onoff(TimeSmooth) ? 10 : 0)
    sm = Smooth > 1 ? Smooth : (onoff(Smooth) ? 30 : 0)

    det = uppercase(string(Detect))
    if !(det in ("", "PEAKS", "VALLEYS", "NO", "OFF"))
        throw(ArgumentError(
            "Miningsuite.aud.events: Detect must be \"Peaks\" or \"Valleys\" " *
            "(got $(repr(Detect)))"))
    end

    cthr = isnan(Contrast) ? 0.01 : Contrast
    # aud.diff Lambda gain: an explicit 0 is replaced by 1 (MATLAB rule);
    # 0 otherwise means "no lambda" (only relevant with Diff/HalfwaveDiff).
    lam = (onoff(Diff) || onoff(HalfwaveDiff)) ?
        (Lambda == 0 ? 1.0 : Lambda) : 0.0
    post = (pow2 = onoff(Power), diff = onoff(Diff),
            diffhwr = onoff(HalfwaveDiff), lambda = lam, smooth = sm,
            chwr = onoff(HalfwaveCenter))
    tail = (normal = onoff(Normal), oplog = onoff(Log),
            center = onoff(Center), minlog = MinLog)

    if m == :filter
        # MATLAB default: 40-channel gammatone filterbank, IIR envelope,
        # no Hilbert, post-decimation 16 (0 if a pre-decimation is used).
        fb = _nan(Filterbank) ? 40 : Int(Filterbank)
        ft = _nan(FilterType) ? :IIR :
            (uppercase(string(FilterType)) == "HALFHANN" ? :HalfHann :
             (uppercase(string(FilterType)) == "BUTTER" ? :Butter : :IIR))
        hilb = _nan(Hilbert) ? false : onoff(Hilbert)
        mu = Mu > 0 ? Mu : (onoff(Mu) ? 100 : 0)
        decim = Int(Decim)
        ds = decim > 0 ? 0 : 16
        if fb > 1
            # per-channel envelope → (Mu) → row post-options → sum → tail
            fbmat = aud_filterbank(x; nch = fb, filtertype = :Gammatone)
            nch = size(fbmat, 2)
            rows = Vector{Vector{Float64}}(undef, nch)
            rate = 0.0
            for c in 1:nch
                e = _envelope(Signal(fbmat[:, c], x.sr);
                              filter = ft, tau = Tau, cutoff = CutOff,
                              hilb = hilb, decim = decim, down = ds)
                r = e.ydata
                rate = e.sr
                if mu > 0
                    # aud.envelope 'Mu': max(0,·) then log(1+mu·x)/log(1+mu)
                    for i in eachindex(r)
                        r[i] = r[i] > 0 ? log1p(mu * r[i]) / log1p(mu) : 0.0
                    end
                end
                rows[c] = r
            end
            for c in eachindex(rows)
                rows[c] = _events_post(rows[c], rate;
                                       pow2 = post.pow2, diff = post.diff,
                                       diffhwr = post.diffhwr,
                                       lambda = post.lambda,
                                       smooth = post.smooth,
                                       chwr = post.chwr, normal = false,
                                       oplog = false, center = false,
                                       minlog = 0.0)
            end
            nmin = minimum(length, rows)
            curve = zeros(nmin)
            for r in rows
                @inbounds for i in 1:nmin
                    curve[i] += r[i]
                end
            end
            curve = _events_post(curve, rate; pow2 = false, diff = false,
                                 diffhwr = false, lambda = 0.0, smooth = 0,
                                 chwr = false,
                                 normal = tail.normal, oplog = tail.oplog,
                                 center = tail.center, minlog = tail.minlog)
        else
            e = _envelope(x; filter = ft, tau = Tau, cutoff = CutOff,
                          hilb = hilb, decim = decim, down = ds)
            curve, rate = e.ydata, e.sr
            curve = _events_post(curve, rate;
                                 pow2 = post.pow2, diff = post.diff,
                                 diffhwr = post.diffhwr,
                                 lambda = post.lambda, smooth = post.smooth,
                                 chwr = post.chwr,
                                 normal = tail.normal, oplog = tail.oplog,
                                 center = tail.center, minlog = tail.minlog)
        end
    elseif m == :spectro
        curve, rate = spectro_envelope(x; fsize = fsize, fhop = fhop,
                                       power = onoff(PowerSpectrum))
        if ts > 0
            curve = _causal_ma(curve, ts)
        end
        curve = _events_post(curve, rate;
                             pow2 = post.pow2, diff = post.diff,
                             diffhwr = post.diffhwr, lambda = post.lambda,
                             smooth = post.smooth, chwr = post.chwr,
                             normal = tail.normal, oplog = tail.oplog,
                             center = tail.center, minlog = tail.minlog)
    else
        v, _ = _flux(x; inc = onoff(Inc))
        curve, rate = v, x.sr
        curve = _events_post(curve, rate;
                             pow2 = post.pow2, diff = post.diff,
                             diffhwr = post.diffhwr, lambda = post.lambda,
                             smooth = post.smooth, chwr = post.chwr,
                             normal = tail.normal, oplog = tail.oplog,
                             center = tail.center, minlog = tail.minlog)
    end

    if onoff(SpectralFlux)
        fv, _ = m == :spectro ? _flux(x; fsize = fsize, fhop = fhop,
                                      inc = onoff(Inc)) :
            _flux(x; inc = onoff(Inc))
        nmin = min(length(curve), length(fv))
        @inbounds for i in 1:nmin
            curve[i] += fv[i]
        end
    end

    xaxis = (0:length(curve) - 1) ./ rate
    total = onoff(Single) ? 1 : Inf
    pr = _peaks(curve, xaxis = xaxis, total = total, contrast = cthr,
                threshold = Threshold, valleys = onoff(Valleys) ||
                det == "VALLEYS", order = :abscissa, nobegin = false,
                noend = onoff(Single) ? false : true)
    return pr.pos, curve, rate
end

# ===========================================================================
# aud.eventdensity
# ===========================================================================

"""
    eventdensity(x; FrameSize=5, FrameHop=0.2)

Event density. MATLAB counterpart: `aud.eventdensity`. Returns the
events per second (the global value; per-event `FrameSize` framing is
the MATLAB default).
"""
function eventdensity(x; FrameSize = 5, FrameHop = 0.2)
    api_check("aud.eventdensity", "FrameSize", FrameSize, 5)
    api_check("aud.eventdensity", "FrameHop", FrameHop, 0.2)
    x = _sig(x)
    return _eventdensity(x; frame = 0)
end

# ===========================================================================
# aud.brightness
# ===========================================================================

"""
    brightness(x; CutOff=1500, Frame=false, FrameSize=0.05, FrameHop=0.5)

Brightness. MATLAB counterpart: `aud.brightness`. The ratio of the
spectral energy below `CutOff` (Hz, default 1500) to the total energy.
"""
function brightness(x; CutOff = 1500.0, Frame = false, FrameSize = 0.05,
                    FrameHop = 0.5)
    api_check("aud.brightness", "Frame", Frame, false)
    x = _sig(x)
    return _brightness(x; cutoff = float(CutOff))
end

# ===========================================================================
# aud.roughness
# ===========================================================================

"""
    roughness(x; Method="Sethares", Contrast=0.01, Min=0, Normal=0,
              Frame=true, FrameSize=0.05, FrameHop=0.5)

Roughness (dissonance). MATLAB counterpart: `aud.roughness`.
`Method` is `"Sethares"` (2006) or `"Vassilakis"` (2003); `Contrast`
is the minimum relative difference between partial amplitudes, `Min`
restricts to partials above that (Hz) and `Normal` normalises the
result.

The computation is always the whole-signal (MATLAB `Frame=0`) scalar
roughness. `Frame`, `FrameSize` and `FrameHop` are accepted for API
compatibility with `aud.roughness` but currently have no effect:
MATLAB's default per-frame (`Frame=1`) time-series variant is not
implemented.
"""
function roughness(x; Method = "Sethares", Contrast = 0.01, Min = 0,
                   Normal = 0, Frame = true, FrameSize = 0.05,
                   FrameHop = 0.5)
    api_check("aud.roughness", "Min", Min, 0)
    api_check("aud.roughness", "Frame", Frame, true)
    m = uppercase(string(Method))
    meth = m == "VASSILAKIS" ? :vassilakis : :sethares
    x = _sig(x)
    return _roughness(x; meth = meth, cthr = float(Contrast),
                      normal = onoff(Normal))
end

# ===========================================================================
# aud.fluctuation
# ===========================================================================

"""
    fluctuation(x; Summary=0, MinRes=0.01, Max=10, Band="Bark",
                InnerFrame=[0.023 80], OuterFrame=[0 0],
                FrameSize=0.05, FrameHop=0.5)

Fluctuation strength. MATLAB counterpart: `aud.fluctuation`.

Returns the fluctuation strength in the perceptually relevant
modulation range (default 0.01–10 Hz). The signal is first mapped to
the `Band` domain (default Bark).
"""
function fluctuation(x; Summary = 0, MinRes = 0.01, Max = 10, Band = "Bark",
                     InnerFrame = [0.023, 80], OuterFrame = [0, 0],
                     FrameSize = 0.05, FrameHop = 0.5)
    # All parameters accepted; non-default values are silently allowed
    # (MinRes, Max, Band, InnerFrame, OuterFrame are non-functional in MATLAB R2026a)
    api_check("aud.fluctuation", "Summary", Summary, 0)
    # Allow MinRes, Max, Band, InnerFrame, OuterFrame at any value
    x = _sig(x)
    return _fluctuation(x)
end

# ===========================================================================
# aud.rhythmcomplexity  (Julia-only; no MATLAB MiningSuite counterpart)
# ===========================================================================

"""
    rhythmcomplexity(x; Trim=false, TrimSec=10, ModRange=[1, 3],
                     NbBands=128, FrameMs=20, Overlap=0.5, Details=false)

Rhythmic complexity in (0, 1]: effective dimensionality of the
mel-band modulation spectrum (1–3 Hz), after Hartmann's
[rhythmic_complexity](https://github.com/martinarielhartmann/rhythmic_complexity).
Low = regular rhythm, high = irregular / polyrhythmic. This operator has no
MATLAB MiningSuite counterpart. See `Miningsuite.rhythmcomplexity`.
"""
rhythmcomplexity(x; kw...) = _rhythmcomplexity(_sig(x); kw...)

# ===========================================================================
# aud.filterbank
# ===========================================================================

"""
    filterbank(x; NbChannels=10, FilterType="Gammatone", Lowest=50,
               Presel="", Channel=0)

Filterbank decomposition. MATLAB counterpart: `aud.filterbank`.

Returns the channel matrix (nsamples × nchan). `FilterType` is
`"Gammatone"` (ERB gammatone bank), `"2Channels"` or `"Manual"`
(`Presel` = `"Scheirer"`, `"Klapuri"`, `"Mel"` or `"Bark"`).
"""
function filterbank(x; NbChannels = 10, FilterType = "Gammatone",
                    Lowest = 50, Presel = "", Channel = 0)
    ft = uppercase(string(FilterType))
    ftype = if ft == "2CHANNELS"
        Symbol("2Channels")   # digit-initial symbols need Symbol(), not a : literal
    elseif ft == "MANUAL"
        :Manual
    else
        :Gammatone
    end
    x = _sig(x)
    return aud_filterbank(x; nch = Int(NbChannels), filtertype = ftype,
                          lowF = Int(Lowest), presel = Presel,
                          ch = Int(Channel))
end

# ===========================================================================
# aud dynamics
# ===========================================================================

# The aud dynamics operators share the same options (from
# aud.duration's initoptions): Mix, Contrast, Single, MinLog,
# PreSilence, PostSilence, CutOff.

const _DYN_DEFAULTS = Dict{Symbol,Any}(
    :Mix => true, :Contrast => 0.01, :Single => 0, :MinLog => 0,
    :PreSilence => 0, :PostSilence => 0, :CutOff => 0)

function _dyn_check(op::String; Mix, Contrast, Single, MinLog,
                    PreSilence, PostSilence, CutOff)
    api_check(op, "Mix", Mix, true)
    api_check(op, "Contrast", Contrast, 0.01)
    api_check(op, "Single", Single, 0)
    api_check(op, "MinLog", MinLog, 0)
    api_check(op, "PreSilence", PreSilence, 0)
    api_check(op, "PostSilence", PostSilence, 0)
    api_check(op, "CutOff", CutOff, 0)
end

"""
    duration(x; Mix=true, Contrast=0.01, Single=0, MinLog=0,
             PreSilence=0, PostSilence=0, CutOff=0)

Event durations. MATLAB counterpart: `aud.duration`. Returns the
vector of event durations (s).
"""
function duration(x; Mix = true, Contrast = 0.01, Single = 0, MinLog = 0,
                  PreSilence = 0, PostSilence = 0, CutOff = 0)
    _dyn_check("aud.duration"; Mix = Mix, Contrast = Contrast, Single = Single,
               MinLog = MinLog, PreSilence = PreSilence,
               PostSilence = PostSilence, CutOff = CutOff)
    x = _sig(x)
    return _aud_duration(x)
end

"""
    attacktime(x; Mix=true, Contrast=0.01, Single=0, MinLog=0,
               PreSilence=0, PostSilence=0, CutOff=0)

Attack times. MATLAB counterpart: `aud.attacktime`. Returns the vector
of event attack times (s).
"""
function attacktime(x; Mix = true, Contrast = 0.01, Single = 0, MinLog = 0,
                    PreSilence = 0, PostSilence = 0, CutOff = 0)
    _dyn_check("aud.attacktime"; Mix = Mix, Contrast = Contrast,
               Single = Single, MinLog = MinLog, PreSilence = PreSilence,
               PostSilence = PostSilence, CutOff = CutOff)
    x = _sig(x)
    return _attacktime(x)
end

"""
    attackslope(x; Mix=true, Contrast=0.01, Single=0, MinLog=0,
                PreSilence=0, PostSilence=0, CutOff=0)

Attack slopes. MATLAB counterpart: `aud.attackslope`. Returns the
vector of event attack slopes (dB/s).
"""
function attackslope(x; Mix = true, Contrast = 0.01, Single = 0, MinLog = 0,
                     PreSilence = 0, PostSilence = 0, CutOff = 0)
    _dyn_check("aud.attackslope"; Mix = Mix, Contrast = Contrast,
               Single = Single, MinLog = MinLog, PreSilence = PreSilence,
               PostSilence = PostSilence, CutOff = CutOff)
    x = _sig(x)
    return _attackslope(x)
end

"""
    attackleap(x; Mix=true, Contrast=0.01, Single=0, MinLog=0,
               PreSilence=0, PostSilence=0, CutOff=0)

Attack leaps. MATLAB counterpart: `aud.attackleap`. Returns the vector
of attack leaps (dB).
"""
function attackleap(x; Mix = true, Contrast = 0.01, Single = 0, MinLog = 0,
                    PreSilence = 0, PostSilence = 0, CutOff = 0)
    _dyn_check("aud.attackleap"; Mix = Mix, Contrast = Contrast,
               Single = Single, MinLog = MinLog, PreSilence = PreSilence,
               PostSilence = PostSilence, CutOff = CutOff)
    x = _sig(x)
    return _attackleap(x)
end

"""
    decaytime(x; Mix=true, Contrast=0.01, Single=0, MinLog=0,
              PreSilence=0, PostSilence=0, CutOff=0)

Decay times. MATLAB counterpart: `aud.decaytime`. Returns the vector
of event decay times (s).
"""
function decaytime(x; Mix = true, Contrast = 0.01, Single = 0, MinLog = 0,
                   PreSilence = 0, PostSilence = 0, CutOff = 0)
    _dyn_check("aud.decaytime"; Mix = Mix, Contrast = Contrast,
               Single = Single, MinLog = MinLog, PreSilence = PreSilence,
               PostSilence = PostSilence, CutOff = CutOff)
    x = _sig(x)
    return _decaytime(x)
end

"""
    decayslope(x; Mix=true, Contrast=0.01, Single=0, MinLog=0,
               PreSilence=0, PostSilence=0, CutOff=0)

Decay slopes. MATLAB counterpart: `aud.decayslope`. Returns the vector
of event decay slopes (dB/s).
"""
function decayslope(x; Mix = true, Contrast = 0.01, Single = 0, MinLog = 0,
                    PreSilence = 0, PostSilence = 0, CutOff = 0)
    _dyn_check("aud.decayslope"; Mix = Mix, Contrast = Contrast,
               Single = Single, MinLog = MinLog, PreSilence = PreSilence,
               PostSilence = PostSilence, CutOff = CutOff)
    x = _sig(x)
    return _decayslope(x)
end

"""
    decayleap(x; Mix=true, Contrast=0.01, Single=0, MinLog=0,
              PreSilence=0, PostSilence=0, CutOff=0)

Decay leaps. MATLAB counterpart: `aud.decayleap`. Returns the vector
of decay leaps (dB).
"""
function decayleap(x; Mix = true, Contrast = 0.01, Single = 0, MinLog = 0,
                   PreSilence = 0, PostSilence = 0, CutOff = 0)
    _dyn_check("aud.decayleap"; Mix = Mix, Contrast = Contrast,
               Single = Single, MinLog = MinLog, PreSilence = PreSilence,
               PostSilence = PostSilence, CutOff = CutOff)
    x = _sig(x)
    return _decayleap(x)
end

# ===========================================================================
# aud.param / aud.paramstruct / aud.score
# ===========================================================================

"""
    paramstruct()

Parameter structure. MATLAB counterpart: `aud.paramstruct` (the audio
parameter set: onset, offset).
"""
paramstruct() = aud_paramstruct()

"""
    param(ps, onset, offset)

Audio parameter. MATLAB counterpart: `aud.param` (onset, offset in s).
"""
param(ps, onset, offset) = aud_param(ps, onset, offset)

"""
    score(arg; ...)

Score a piece of music from audio events (attacks). MATLAB counterpart:
`aud.score`. `arg` is a `Signal` or a WAV path. Returns the scored
sequence (events with their syntagmatic structure).
"""
score(arg; kwargs...) = aud_score(arg; kwargs...)

end # module aud
