# Miningsuite.jl — Julia port of the core MIR analysis algorithms from
# MiningSuite (Olivier Lartillot).
#
# This package reimplements the numerical analysis operators of MiningSuite
# (https://github.com/olivierlar/miningsuite) in idiomatic Julia:
#
#   * Signal I/O (WAV, downmixed to mono)
#   * Spectrum (full-signal FFT / STFT)
#   * Spectral features: centroid, roll-off, spread, flatness, RMS
#   * Spectral flux and onset detection (peak picking)
#   * MFCC (mel filterbank + DCT)
#   * Chromagram (wrapped and absolute)
#   * Key detection (Gomez keystrength + KeySOM)
#   * Autocorrelation, tempo and pitch estimation
#   * Sequences, patterns, motion capture, video and abstract structures
#     (namespaces `seq`, `pat`, `phy`, `vid`, `abst`)
#   * Headless Makie plotting (`plot`)
#
# The implementations are validated against outputs produced by the original
# MATLAB R2026a implementation (see `test/runtests.jl`, `test/test_core.jl` and `test/test_audref.jl`).

"""
Miningsuite — MIR analysis operators ported from MATLAB MiningSuite.

A Julia port of the numerical analysis operators of
[Miningsuite](https://github.com/olivierlar/miningsuite) (Olivier Lartillot;
MATLAB R2026a), written in idiomatic Julia while keeping the same operator
names and the same option names and default values.

The operators live in eight MATLAB-compatible namespace modules:

* [`sig`](@ref) — signal I/O and spectral/temporal features
* [`aud`](@ref) — auditory (filterbank-based) features
* [`mus`](@ref) — music theory: chroma, key, mode, scores
* [`seq`](@ref) — event sequences and their object model
* [`pat`](@ref) — pattern mining over sequences
* [`phy`](@ref) — physical (motion-capture) data
* [`vid`](@ref) — video frames
* [`abst`](@ref) — abstract concept structures

Quick example (load a WAV, look at the spectrum, detect the key):

```julia
using Miningsuite
x = loadwav("audio.wav")
sig.spectrum(x; Band = "Mel", Bands = 40)   # mel spectrogram
mus.key(x)                                  # key estimate (1..24)
```

Every operator is validated numerically against the MATLAB R2026a reference
implementation; see the *Validation* and *Benchmarks* pages of the manual.
"""
module Miningsuite

using FFTW
using LinearAlgebra
using Statistics
using WAV
# `Threads` is a submodule of Base (not a loadable package in Julia >= 1.9),
# so import the `@threads` macro through `Base` — `import Threads.@threads`
# would trigger a package load that does not exist.
import Base.Threads.@threads

# ---------------------------------------------------------------------------
# Data (Gomez key profiles, KeySOM weights) shipped with the package
# ---------------------------------------------------------------------------
const DATADIR = normpath(joinpath(@__DIR__, "..", "data"))

# ---------------------------------------------------------------------------
# Small numeric helpers
# ---------------------------------------------------------------------------
"""Smallest power of two >= n."""
numpow2(n::Integer) = 2 ^ Int(ceil(log2(max(n, 1))))

"""Symmetric Hamming window of length n (MATLAB `hamming(n)`)."""
hammingw(n::Integer) = n <= 1 ? ones(n) : 0.54 .- 0.46 .* cos.(2pi * (0:n-1) / (n-1))

"""Symmetric Hann window of length n (MATLAB `hann(n)` / `hanning`)."""
hannw(n::Integer) = n <= 1 ? ones(n) : 0.5 .* (1 .- cos.(2pi * (0:n-1) / (n-1)))

const PITCH_NAMES = ["C","C#","D","D#","E","F","F#","G","G#","A","A#","B",
                     "c","c#","d","d#","e","f","f#","g","g#","a","a#","b"]

# ---------------------------------------------------------------------------
# Modules
# ---------------------------------------------------------------------------
include("Framework.jl")
include("Signal.jl")
include("Spectrum.jl")
include("Features.jl")
include("Flux.jl")
include("Peaks.jl")
include("Onsets.jl")
include("FilterBank.jl")
include("MFCC.jl")
include("Chroma.jl")
include("Key.jl")
include("Autocor.jl")
include("Tempo.jl")
include("Pitch.jl")
include("SigStats.jl")
include("SigEnvelope.jl")
include("SigUtil.jl")
include("SigMore.jl")
include("SigEvents.jl")
include("MusTheory.jl")
include("Midi.jl")
include("Aud.jl")
include("RhythmComplexity.jl")  # aud.rhythmcomplexity (Hartmann)
include("AudDynamics.jl")
include("IIRDesign.jl")
include("AudFilterbank.jl")
include("AudSpectrum.jl")
include("Phy.jl")
include("PhyIO.jl")
include("SeqModel.jl")   # seq object model (param/event/syntagm/sequence)
include("SeqParam.jl")   # seq.paramdesc
include("Seq.jl")
include("Pat.jl")
include("PatModel.jl")   # pat object model (pattern/occurrence/memory)
include("PatLearn.jl")   # pat.memoparam / pattern-learning mechanism
include("PatternSeq.jl")
include("Score.jl")      # aud.score / mus.score / mus.group engine
include("MusSeq.jl")     # mus.pitch / mus.tempo / mus.spectrum / mode / scale
include("Vid.jl")
include("Abst.jl")
include("Framework2.jl")
include("Plot.jl")
include("SigFramework.jl")  # sig object model: unit/axis/data/options/operate/sync
include("PhyExtra.jl")      # phy.sync + phy.Point.record

# ---------------------------------------------------------------------------
# MATLAB-compatible API layer (names/options identical to MATLAB R2026a)
# ---------------------------------------------------------------------------
include("ApiCore.jl")
include("ApiSig.jl")
include("ApiAud.jl")
# ApiMus.jl is included after the MIRToolbox blocks below (it imports
# `features` / `emotion_pt` from MirFeatures.jl / EmotionPT.jl).
include("ApiSeq.jl")
include("ApiPat.jl")
include("ApiPhy.jl")
include("ApiVid.jl")
include("ApiAbst.jl")

# ---------------------------------------------------------------------------
# MIRtoolbox feature battery (novelty operators, emotion, ML, metre)
# ---------------------------------------------------------------------------
include("Novelty.jl")
include("Eerola.jl")
include("Ml.jl")
include("Metre.jl")
include("MirFeatures.jl")   # features (MIRtoolbox mirfeatures battery)
include("EmotionPT.jl")     # emotion_pt (miremotionPT: Box-Cox + MLR 8-D model)
include("ApiMus.jl")        # `mus` namespace (imports features / emotion_pt)

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
export Signal, loadwav, loadaudio, loadaudio_raw, duration,
       # MATLAB-compatible namespace modules (sig.* / aud.* / mus.* / ...)
       sig, aud, mus, seq, pat, phy, vid, abst,
       spectrum, stft, freqaxis, cqt, cqt_stft, fft_length,
       centroid, spectral_centroid, rolloff, spread, flatness, rms,
       flux, onsets, onset_curve,
       mfcc, mel_spectrum, mel_weights, bark_weights,
       chromagram, chroma_absolute, chromagram_l1,
       keystrength, key, keyname, keysom,
       PeakResult, peaks,
       # time-series result types (returned by sig.* / aud.* operators)
       Autocor, Cepstrum, Crosscor, Envelope, Flux, Peaks, Simmatrix,
       autocor, mus_autocor, enhance_autocor, resonance_weights,
       tempo, pitch,
       # mus sequence operators (mus.pitch / mus.tempo / mus.spectrum / mode / scale)
       mus_pitch, mus_tempo, mus_spectrum,
       mus_mode, mus_scale, MusMode, MusScale, MINOR_MODE, MAJOR_MODE,
       scale_origin, scale_degrees, scale_transposition,
       # framework
       Data, Design, evaluate, isdesign, sigcompute, clearcaches!,
       # sig object model (unit / subunit / axis / position / defaults /
       # options / operate / data / sync)
       SigUnit, sig_unit, unit_generate, unit_find,
       SigSubunit, sig_subunit, subunit_convert,
       SigAxis, sig_axis, axis_index, axis_data, axis_find,
       SigPosition, sig_position,
       SigDefaults, sig_defaults, defaults_get, defaults_set!, defaults_reset!,
       sig_options, sig_operate,
       SigData, sig_data, data_whichdim, data_size, data_rename,
       data_deframe, data_reframe, data_extract, data_select, data_concat,
       data_concat_sample, data_sum, data_mean, data_center, data_hwr,
       data_max, data_flip, data_apply, data_median,
       sig_channel, sigselectfile, sigsavel,
       SigSync, sig_sync, sync_display,
       PhySync, phy_sync, physync_display, point_record, vidselectfile,
       # seq.paramdesc / seq object model
       ParamDesc, seq_paramdesc,
       ParamStruct, ParamType, ParamVal, type2val,
       SeqSequence, SeqEvent, SeqSyntagm,
       # pat pattern-learning mechanism
       PatMemoParam, memoparam, memoparam_find, memoparam_learn,
       memostruct_find, memostruct_learn, patmemory_combine, pattern_link,
       # pat mining driver loop (pat.event / pat.syntagm / pat.occurrence)
       PatPattern, PatOccurrence, pat_pattern, pat_event, memory,
       PatMemoStruct, pat_syntagm, occurrence_memorize, pattern_remember,
       pattern_occurrence, event_occurrence!, event_first, event_overlaps,
       occurrence_parameter, occurrence_incompatible,
       # framework / I-O / introspection utilities
       sig_warning, sig_recent, savefile, evaleach, pat_val2field, phy_pref,
       aud_param, mus_param, aud_display, mus_display, vid_operate, vid_evaleach,
       # visualization (Makie) — Julia counterpart of MATLAB `display` methods
       plot, msdisplay, savefig, display_sig, note_name, NOTE_NAMES,
       plot_signal, plot_spectrogram, plot_spectrum, plot_envelope, plot_onsets,
       plot_data, plot_curve, plot_heatmap,
       plot_mfcc, plot_chromagram, plot_keystrength, plot_key,
       plot_keysom, plot_pianoroll, plot_midi,
       plot_video, plot_point, plot_segment, plot_mocap, plot_motionflux,
       plot_events, plot_sequence,
       # sig self-contained operators (cepstrum / crosscor / simmatrix / convolve2)
       chunklim, cepstrum, crosscor, simmatrix, convolve2, novelty,
       # sig events / segment
       spectro_envelope, events, segment,
       # sig statistics / shape
       sigmean, sigmedian, sigstd, signorm, sigcumsum, sigsum,
       spectralentropy, spectralkurtosis, spectralskewness,
       signalhistogram, zerocrossing,
       # sig envelope / framing / io
       envelope, frame, siglength, getflength, getfrate,
       getdata, sigread, sigsave, sigplay, filterbank,
       # sig.Signal waveform methods
       sig_center, sig_detrend, sig_halfwave, sig_fwr, sig_median,
       sig_sindex, sig_resample, sig_trim, sig_extract,
       # mus theory
       majorness, tonalcentroid, hcdf, brightness,
       # MIRtoolbox novelty battery (mirlowenergy / mirfdw / mirregularity /
       # mirbeatspectrum / mirharmonicity / mirinharmonicity / mironsets /
       # mirstat)
       lowenergy, fdw, regularity, beatspectrum, harmonicity, inharmonicity,
       mir_onsets, MirOnsets, stat_curve,
       # MIRtoolbox feature battery (mirfeatures) + spectral shape helper
       features, specmoments,
       # MIRtoolbox emotion (miremotion / mirfluctuation / mirhcdf /
       # mirtemporary / miremotionPT)
       Emotion, emotion, fluctuation_spectrum, temporary,
       EmotionPT, emotion_pt, EMOTIONPT_LABELS,
       # MIRtoolbox machine learning (mircluster / mirclassify / mirquery /
       # mirdist)
       KMeans, Gmm, Classify,
       kmeans_fit, cluster_fit, gmm_init, gmm_fit,
       dist_matrix, emd, classify_fit, predict, query,
       # MIRtoolbox metre (mirmetre / mirmetroid)
       Metre, metre, metroid,
       mus_play, mus_output,
       roughness, audenvelope,
       # aud.filterbank (MATLAB-faithful)
       aud_filterbank, gammatone_filter, twochannel_filter, aud_flux,
       aud_spectrum, mfcc_delta,
       # aud dynamics (attack / decay / duration / density)
       aud_events, attacktime, attackslope, attackleap,
       decaytime, decayslope, decayleap, aud_duration, eventdensity, fluctuation,
       rhythmcomplexity, rhythmcomplexity_melspec,
       pulseclarity,
       # phy / seq / pat / vid / abst namespaces
       Point, point, Segment, potenergy, mocap, point_diff, point_fill,
       Sequence, sequence, nnotes, seqduration, ioi, seqeventdensity, seqsegment,
       seq_options, seq_input, paramstruct, aud_paramstruct, mus_paramstruct,
       overlap, closed, verbose, findcycles,
       PatMemory, pat_creatememory, pat_analyze, pat_analyze_seq, pat_cyclic,
       group_chords, mus_sequence, mus_modal, score,
       # score engine (real mus.group / aud.score / mus.score)
       mus_group, aud_score, mus_score, ModeConcept,
       # MIDI (mus.midi2nmat / pianoroll)
       MidiNote, read_midi_file, midi2nmat, pianoroll, midi2hz,
       # motion-capture I/O (phy.mcread / segment)
       Mocap, mcread, positions, phy_segment, phy_evaleach,
       Video, nframes, vidduration, luminance, motionflux,
       Concept, setprop!, getprop, propnames, nchildren

end # module
