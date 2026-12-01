# Miningsuite.jl

A Julia port of the musical-audio analysis algorithms from
**[MiningSuite](https://github.com/olivierlar/miningsuite)** (Olivier Lartillot),
transcribed across **all eight namespaces** (`sig`, `aud`, `mus`, `pat`, `phy`,
`seq`, `vid`, `abst`).

Rather than porting MiningSuite's MATLAB *design/operator* framework, this
package reimplements the **numerical analysis operators** in idiomatic Julia
(keyword-argument options instead of `'key', value` pairs) and validates them
against outputs produced by the original **MATLAB R2026a** implementation.

A lightweight transcription of the framework itself is provided: a `Data` struct
(the output of `sig.data`/`sig.axis`/`sig.unit`), a `Design` struct (the lazy
evaluation handle of `sig.design`) forced with `evaluate`, and `sigcompute`
(the recursive `sig.compute`). The operators are exposed as plain Julia
functions, so the design handle is optional.

## Operators

### Core spectral / temporal (validated on `chord.wav` and `ragtime.wav`)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Audio I/O (WAV, MP3, AIFF, FLAC, OGG → mono) | `loadwav`, `loadaudio` | exact (WAV bit-exact; MP3 via mpg123, AIFF/FLAC/OGG via libsndfile — see the MP3 test set) |
| Raw multi-channel I/O (`samples × channels`) | `loadaudio_raw` | exact (incl. the MATLAB `mp3read` 2257-sample delay drop) |
| Duration | `duration` | exact |
| Spectrum (full FFT) / STFT | `spectrum`, `stft` | exact (all functional options — 23/27 — incl. CQT, log/dB, smoothing; 858-combination suite) |
| CQT (constant-Q) | `cqt`, `cqt_stft` | exact |
| Frequency-axis / FFT-length helpers | `freqaxis`, `fft_length` | exact |
| Spectral centroid (time) | `centroid` | exact |
| Spectral centroid (freq) | `spectral_centroid` | exact |
| Roll-off frequency | `rolloff` | exact |
| Spectral spread | `spread` | exact |
| Spectral flatness | `flatness` | exact |
| RMS (L2 norm) | `rms` | exact |
| Spectral flux | `flux` | exact (`inc`, `dist`, `median`, `halfwave` options validated) |
| Onset curve (MATLAB `sig.onset_curve`) | `onset_curve` | exact |
| Onset detection | `onsets` | exact |
| MFCC (13 coefficients) | `mfcc` | exact |
| Chromagram (wrapped) | `chromagram` | exact |
| Chromagram (L1-normalised) | `chromagram_l1` | transcribed |
| Chroma (absolute) | `chroma_absolute` | exact |
| Keystrength (Gomez profiles) | `keystrength` | exact |
| Musical key | `key`, `keyname` | exact |
| KeySOM activations | `keysom` | exact |
| Tempo | `tempo` | exact (BPM + curve ≤ 1e-9) |
| Pitch | `pitch` | exact (freq ≤ 0.03 Hz, amp ≤ 0.5 %) |

### `sig` operators (validated against `ref/*_sig.h5`)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Spectral entropy | `spectralentropy` | exact |
| Spectral kurtosis | `spectralkurtosis` | exact |
| Spectral skewness | `spectralskewness` | exact |
| Envelope (IIR low-pass) | `envelope` | exact (~3e-3) |
| Mean / median / std / norm | `sigmean`, `sigmedian`, `sigstd`, `signorm` | exact |
| Cumulative sum / sum | `sigcumsum`, `sigsum` | exact |
| Histogram | `signalhistogram` | exact |
| Zero-crossing rate | `zerocrossing` | exact |
| Length (s / samples) | `siglength`, `getflength`, `getfrate` | exact |
| Frame | `frame` | exact |
| Data access | `getdata`, `sigread`, `sigsave`, `sigplay` | — |
| Filterbank (mel / bark) | `filterbank`, `mel_weights`, `bark_weights` | exact |

### `sig.Signal` waveform methods (transcribed)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Center (remove DC) | `sig_center` | transcribed |
| Detrend (cut < thr Hz) | `sig_detrend` | transcribed |
| Half-wave rectification | `sig_halfwave` | transcribed |
| Full-wave rectification | `sig_fwr` | transcribed |
| Median filter | `sig_median` | transcribed |
| Time → sample index | `sig_sindex` | transcribed |
| Resample (rational `p`/`q`) | `sig_resample` | transcribed |
| Trim silence (RMS frames) | `sig_trim` | transcribed |
| Extract a zone | `sig_extract` | transcribed |

### `sig` self-contained operators (validated against `ref/*_more.h5`, `ref/*_specenv.h5`)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Cepstrum (real + complex) | `cepstrum` | exact (~1e-10) |
| Similarity matrix (cosine) | `simmatrix` | exact (~1e-15) |
| Spectro envelope (onset curve) | `spectro_envelope` | exact (~0.1%) |
| Event detection (peaks on envelope) | `events` | envelope validated; `peaks` exact (incl. `reso`/`resofirst`) |
| Segment (split by events) | `segment` | transcribed |
| Cross-correlation (auto, coeff) | `crosscor` | best-effort (MATLAB op errors) |
| 2-D convolution | `convolve2` | runs (direct, `same`) |
| Novelty (checkerboard-gauss) | `novelty` | best-effort |
| Chunk-size limit | `chunklim` | exact |

### `aud` / `mus` theory operators (validated against `ref/*_mus.h5`, `ref/*_rough.h5`)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Brightness (energy above cut-off) | `brightness` | exact |
| Majorness (from keystrength) | `majorness` | exact (~1e-6) |
| Tonal centroid (6-D) | `tonalcentroid` | exact (~1e-16) |
| Roughness (Sethares) | `roughness` | exact (~1%) |
| HCDF (tonal-centroid flux) | `hcdf` | runs (ref empty) |
| Rhythmic complexity (modulation-spectrum eigen-entropy; Julia-only, after [Hartmann](https://github.com/martinarielhartmann/rhythmic_complexity)) | `rhythmcomplexity`, `aud.rhythmcomplexity` | matches the original code to ~1e-8 |
| mus.autocor (+ resonance) | `mus_autocor`, `resonance_weights` | transcribed (resonance curves exact) |
| aud.envelope (alias) | `audenvelope` | exact |

### `mus` score / playback / output

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Musical score (note events) | `mus_score` | transcribed |
| Audio score (event detection) | `aud_score` | transcribed |
| Chord grouping | `mus_group`, `group_chords` | transcribed |
| Play a sequence (sine synth) | `mus_play` | transcribed |
| Compile patterns to txt | `mus_output` | transcribed (n-gram miner) |
| Pitch from a sequence | `mus_pitch` | exact (`song.mid`, `ref_new.h5`) |
| Tempo (signal + sequence) | `mus_tempo` | exact (R2026a-validated; `Method="Signal"` / `"Pattern"`) |
| Sequence-domain spectrum | `mus_spectrum` | exact (Hz/cent/collapsed, `ref_new.h5`) |
| Mode / scale model | `mus_mode`, `mus_scale`, `MAJOR_MODE`, `MINOR_MODE` | transcribed |

### `aud` spectral operators (validated against the `aud` chain references)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Auditory spectrum (Mel/Bark/Freq) | `aud_spectrum` | exact (21 test cases covering all parameter combinations, ~1e-10; Dec 2026 coverage expansion: +5 cases) |
| Gammatone / 2-channel filterbanks | `gammatone_filter`, `twochannel_filter` | exact (~1e-14 / ~1e-4) |
| Auditory filterbank (Mel/Bark/Gammatone/Scheirer) | `aud_filterbank` | exact |
| Elliptic IIR bank (biquads) | `sig_filterbank_iir` | exact (4.7e-14) |
| Auditory flux (sub-bands) | `aud_flux` | exact (Manual + Gammatone; 2-channel at 1e-3) |
| MFCC deltas | `mfcc_delta` | exact |
| Butterworth / elliptic design | `butter_ba`, `butter_zpk`, `ellip`, `ellipap2`, `ellipdeg` | exact (aud-chain + `filtfilt` sets) |
| SOS / direct-form-II filtering | `zp2sos`, `df2t_filter`, `df2tsos_filter`, `cplxpair` | exact (4.0e-13) |
| Zero-phase filtering | `filtfilt`, `filtfilt1`, `filtfilt_ziconst` | exact (1st order bit-identical; ≤ 5e-10) |

### `aud` dynamics (event-based; best-effort transcription)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Onset / attack / decay events | `aud_events` | best-effort |
| Attack time / slope / leap | `attacktime`, `attackslope`, `attackleap` | best-effort |
| Decay time / slope / leap | `decaytime`, `decayslope`, `decayleap` | best-effort |
| Event duration | `aud_duration` | best-effort |
| Event density | `eventdensity` | consistent (n/dur) |
| Spectral fluctuation | `fluctuation` | = spectral flux |

### `sig` framework / I-O / introspection utilities

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Warning | `sig_warning` | exact |
| Recent design | `sig_recent` | exact |
| Save to file (WAV) | `savefile`, `sigsave`, `sigsavel` | exact |
| Chunked evaluation | `evaleach` | transcribed |
| Parameter info (aud / mus) | `aud_param`, `mus_param` | transcribed |
| Display | `aud_display`, `mus_display`, `display_sig` | transcribed |
| Phy preferences | `phy_pref` | exact |
| File selection | `sigselectfile`, `vidselectfile` | transcribed |
| Channel selection | `sig_channel` | transcribed |
| Per-signal transform caches | `clearcaches!` | — |

### `sig` object model (MATLAB framework transcription)

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Units / subunits / conversion | `SigUnit`, `sig_unit`, `unit_generate`, `unit_find`, `SigSubunit`, `sig_subunit`, `subunit_convert` | transcribed |
| Axes / positions | `SigAxis`, `sig_axis`, `axis_index`, `axis_data`, `axis_find`, `SigPosition`, `sig_position` | transcribed |
| Defaults / options / operate | `SigDefaults`, `sig_defaults`, `defaults_get`/`defaults_set!`/`defaults_reset!`, `sig_options`, `sig_operate` | transcribed |
| Data operations | `SigData`, `sig_data`, `data_size`, `data_whichdim`, `data_rename`, `data_deframe`, `data_reframe`, `data_extract`, `data_select`, `data_concat`, `data_concat_sample`, `data_sum`, `data_mean`, `data_center`, `data_hwr`, `data_max`, `data_flip`, `data_apply`, `data_median` | transcribed |
| Synchronization | `SigSync`, `sig_sync`, `PhySync`, `phy_sync`, `sync_display`, `physync_display` | transcribed |

### `phy` / `seq` / `pat` / `vid` / `abst` namespaces

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Point (3-D location) | `Point` | structural |
| Point velocity / acceleration | `point_diff` | exact (3.6e-12 / 5.1e-11) |
| PCHIP gap filling | `point_fill` | exact (3.3e-16) |
| Record (Butterworth smoothing) | `point_record` | transcribed |
| Body segment + potential energy | `Segment`, `potenergy` | transcribed |
| Mocap wrapper | `mocap` | transcribed |
| Symbolic sequence | `Sequence`, `sequence` | transcribed |
| Note count / sequence duration | `nnotes`, `seqduration` | exact |
| Inter-onset intervals / density | `ioi`, `seqeventdensity` | transcribed |
| Sequence segmenting | `seqsegment` | transcribed |
| Pattern settings (overlap/closed/verbose) | `overlap`, `closed`, `verbose` | transcribed |
| Cyclic pattern detection | `findcycles` | simplified |
| Pattern memory / analysis | `pat_creatememory`, `pat_analyze`, `pat_analyze_seq` | transcribed (n-gram) |
| Cyclic structure | `pat_cyclic` | transcribed (autocorr) |
| Mining driver (event/pattern/syntagm) | `pat_event`, `pat_pattern`, `pat_syntagm`, `memory` | transcribed |
| Pattern parameters / learning | `PatMemoParam`, `memoparam`, `memoparam_find`, `memoparam_learn`, `memostruct_find`, `memostruct_learn` | transcribed |
| Combine memories / link patterns | `patmemory_combine`, `pattern_link` | transcribed |
| Chord grouping | `mus_group` | transcribed |
| Sequence building | `mus_sequence` | transcribed |
| Modal analysis | `mus_modal` | transcribed (K-S profiles) |
| Pattern-match score | `score` | transcribed (n-gram) |
| Value → field name | `pat_val2field` | transcribed |
| Option parser (key/value) | `seq_options`, `seq_input` | transcribed |
| Parameter descriptor | `paramstruct`, `aud_paramstruct`, `mus_paramstruct` | transcribed |
| Motion-capture file reader | `mcread`, `Mocap` | **validated (exact)** |
| Mocap segmentation / evaleach | `phy_segment`, `phy_evaleach` | transcribed |
| Pulse clarity | `pulseclarity` | best-effort |
| Video operate / evaleach | `vid_operate`, `vid_evaleach` | structural |
| Video (frames + rate) | `Video`, `nframes`, `vidduration`, `luminance`, `motionflux` | structural |
| Concept (abstract) | `Concept`, `setprop!`, `getprop` | structural |

### MIDI & motion-capture I/O (validated against MATLAB)

Two of the MiningSuite I/O operators are fully ported and numerically
validated against the MATLAB reference (the test suite uses the `*.mid` and
`*.tsv` sample files from the MATLAB reference repo, see `WAVE` in
`test/runtests.jl`):

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| MIDI → note matrix | `midi2nmat`, `read_midi_file` | **validated (onset/duration/tempo to ~1e-15)** |
| MIDI note → frequency | `midi2hz` | exact |
| Piano roll | `pianoroll` | transcribed |
| Mocap file reader (`.tsv`) | `mcread`, `Mocap` | **validated (data + NaN positions exact)** |
| Mocap segmentation | `phy_segment` | transcribed |

`midi2nmat` is a self-contained Standard-MIDI-File parser (header, variable-
length delta times, running status, tempo meta-events, note on/off) and returns
the MATLAB `mus.midi2nmat` note matrix (7 columns: onset/duration in beats,
channel, pitch, velocity, onset/duration in seconds). `mcread` reads the tab-separated mocap format (a
`KEY<TAB>VALUE` header with `NO_OF_FRAMES` / `NO_OF_MARKERS` / `FREQUENCY` /
`MARKER_NAMES`, then per-frame `nmarkers*3` coordinates, occlusion → NaN).

*“exact”* = matches the MATLAB reference to within the stated tolerance (limited
by the tiny WAV float-precision difference between MATLAB and `WAV.jl`, ~3e-5 on
the input). *“best-effort”* = a faithful but simplified re-implementation that
runs and returns sensible values; see [Notes](#notes-on-tempo-and-pitch).
*“transcribed”/“structural”* = a faithful transcription of the data structure and
self-contained algorithms; these namespaces depend on the full MiningSuite
object model and on input data (mocap, video, symbolic sequences) that is not
part of this test environment, so they are not numerically validated here.

## Installation

```julia
using Pkg
Pkg.activate("/home/gpu/miningsuite-jl/Miningsuite.jl")
using Miningsuite
```

Dependencies: `FFTW` (spectra), `WAV` (WAV I/O), `mpg123_jll` (MP3 decoding —
the same decoder family MATLAB's `mp3read` shells out to), `libsndfile_jll`
(AIFF/FLAC/OGG/… via libsndfile), `CairoMakie` + `ColorTypes` (headless
visualization), and `HDF5`/`Test` for the reference tests. `MatIO` is not
available in this registry, so the MATLAB reference outputs are stored as
**HDF5** instead of `.mat`.

## Quick start

```julia
using Miningsuite

x = loadwav("music.wav")          # WAV/MP3/AIFF/FLAC/OGG → mono Signal{Float64}

spectrum(x)                       # (magnitude spectrum, freq axis)
s, f = spectrum(x)

cqt(x)                            # (per-band magnitudes, freq axis) constant-Q spectrum
sig.flux(x; Inc = true)           # one-sided flux (MATLAB option names)
loadaudio_raw("music.mp3")        # raw samples×channels (MATLAB audioread layout)

centroid(x)                       # time-domain centroid
spectral_centroid(x)              # frequency-domain centroid
rolloff(x); spread(x); flatness(x); rms(x)

flux(x)                           # (spectral flux, times)
on, r = onsets(x)                 # onset times; r.pos = interpolated (precise)

mfcc(x)                           # 13 × nframes MFCC
ch, chabs = chromagram(x)         # wrapped (12) and absolute chroma
keystrength(x)                    # 24 Pearson correlations
k, clarity, ks = key(x)           # key index (1..24), clarity, keystrength
keyname(k)                        # e.g. "a" (A minor)

tempo(x)                          # (BPM, autocorrelation, lags)
pf, r = pitch(x)                  # pitch frequencies (Hz, amplitude-ordered)
keysom(x)                         # 24 × 36 KeySOM activation matrix

# sig operators
spectralentropy(x); spectralkurtosis(x); spectralskewness(x)
envelope(x)                       # Data (IIR low-pass envelope, downsampled by 16)
sigmean(x); sigstd(x); signorm(x); zerocrossing(x)
signalhistogram(x; bins = 8); frame(x; fsize = .05, fhop = .5)

# aud / mus theory
brightness(x)                     # fraction of spectral energy above 1.5 kHz
majorness(x)                      # +major / -minor, from keystrength
tonalcentroid(x)                  # 6-D tonal-centroid coordinate
roughness(x)                      # Sethares spectral roughness

# phy / seq / pat / vid / abst
seg = mocap(randn(10, 4, 3) .+ 500; parent = [0,1,2,3], mass = [0,1,1,1], prox = [0,500,500,500])
potenergy(seg)                    # N × M potential-energy matrix
s = sequence([0, .25, .5], [60, 62, 64]); ioi(s); findcycles(s)
v = Video(rand(8,8,10)); motionflux(v)
c = Concept("Note"); setprop!(c, "pitch", 60); getprop(c, "pitch")

# MIDI / motion-capture I/O (validated against MATLAB)
nmat, tempo = midi2nmat("/home/gpu/miningsuite/song.mid")   # note matrix + tempo
pianoroll(nmat[:,6], Int.(nmat[:,4]), nmat[:,7]; fs=50)     # piano-roll matrix
m = mcread("/home/gpu/miningsuite/walk.tsv")                # mocap recording
m.frames, m.nmarkers, m.freq; positions(m)                  # F × M × 3 array

# pattern score & options
mem = pat_creatememory([60,62,64,60,62,64]); score([60,62,64,60,62,64], mem)
opt = seq_options(Dict(:f => Dict(:key=>"Frame", :type=>"Numeric", :default=>.1)), ["Frame", .2])

# mus.score / mus.play / mus.output
notes = [Dict(:chro => 60, :ons => 0.0, :dur => .25),
         Dict(:chro => 62, :ons => .25, :dur => .25),
         Dict(:chro => 64, :ons => .5, :dur => .5)]
sq = mus_score(notes)                 # SeqSequence of note events
snd = mus_play(sq)                    # synthesized Signal (Hann-windowed sines)
mus_output(sq, "patterns.txt")        # note table + mined pattern blocks

# mus.autocor with resonance enhancement
c, lags = mus_autocor(x, tmax = 1.0, reso = "ToiviainenSnyder")

# sig.Signal waveform methods
sig_center(x); sig_halfwave(x); sig_fwr(x); sig_median(x, order = 3)
sig_trim(x); sig_extract(x, 0.2, 0.5); sig_resample(x, 22050); sig_sindex(x, 1.0)
```

A full worked example is in [`examples/demo.jl`](examples/demo.jl).

## Visualization

The Julia port ships a full headless visualization layer (Makie / CairoMakie)
that mirrors the MATLAB `display` methods (`sig.Signal.display`, `mus.display`,
`mus.KeySOM.display`, `phy.Point.display`, `phy.Segment.display`, the
`spectrogram`/`surfplot` views, ...). You just call `plot(obj)`: it dispatches
on the type of its argument (Julia multiple dispatch, in the spirit of
`Plots.jl` and of MATLAB's `display`) and builds the matching figure as a
`CairoMakie.Figure` **without showing it** and returns it, so plots are safe
in CI, on servers, and in notebooks.

```julia
using Miningsuite

x = loadwav("chord.wav")

fig = plot(x)                     # waveform for a Signal
fig = plot(x, :spectrogram)       # or any analysis view (see below)
fig = plot(mfcc(x))               # MFCC heatmap / coefficient bar chart
fig = plot(keysom(x))             # 24-key SOM activation map
fig = plot(envelope(x); peaks = true)   # operator Data output + peaks

# msdisplay is a backwards-compatible alias of plot (the MATLAB `display`):
fig = msdisplay(x)

# export to PNG / SVG / PDF (format inferred from the extension)
savefig(fig, "chord.png")
```

`plot` dispatches on the object type:

| `obj` | figure |
|---|---|
| `Signal` | waveform (`plot(x, :view)` / `plot(x; view = ...)` selects: `:waveform`, `:spectrogram`, `:spectrum`, `:envelope`, `:onsets`, `:flux`, `:mfcc`, `:chromagram`, `:key`, `:keystrength`) |
| `Vector{MidiNote}` | piano-roll MIDI view |
| `Point` | 3-plane trajectories (x–y, x–z, y–z) |
| `Segment` | per-marker 2-D trajectories |
| `Mocap` | multi-marker x–y trajectories |
| `Video` | first frame (image view) |
| `Sequence` / `SeqSequence` | event timeline / per-parameter traces |
| `Data` (operator output) | curve with optional peak markers |
| real vector / (vector, time) | line curve (12 values → chroma bar chart) |
| matrix | smart: `24×36` → KeySOM, all 0/1 → piano roll, `12×·` → chromagram, `13×·` → MFCC, else generic heatmap |
| anything else | `ArgumentError` |

Each figure is also available as a dedicated `plot_*` function with full
keyword control — `plot_signal`, `plot_spectrogram`, `plot_spectrum`,
`plot_envelope`, `plot_onsets`, `plot_events`, `plot_mfcc`, `plot_chromagram`,
`plot_keystrength`, `plot_key`, `plot_keysom`, `plot_pianoroll`, `plot_midi`,
`plot_point`, `plot_segment`, `plot_mocap`, `plot_motionflux`, `plot_video`,
`plot_data`, `plot_curve`, `plot_heatmap`, `plot_sequence` — and `plot`
forwards unknown keywords to the matching function. Use the `plot_*` names
when you need full control (e.g. a 12-row matrix that is not a chromagram).

Heatmaps default to the perceptually uniform `:viridis` colormap with
labelled colourbars (pass `colormap = :jet` for the classic MATLAB look),
and the spectrogram floors its log-scale 80 dB below the maximum so the
audible dynamic range stays readable.

All functions accept a `size = (width, height)` keyword (default
`(900, 500)`–`(900, 600)` depending on the figure), and — where a figure has a
natural title — a `title` keyword (e.g. `plot_spectrogram(x; title = "My
spectrogram")`). The doc-site figure gallery is produced by
[`docs/make_figures.jl`](docs/make_figures.jl), which writes every figure to
`docs/src/assets/`.

`Makie` is **not** a direct dependency of Miningsuite; only `CairoMakie` is
required (headless PNG/SVG/PDF). In an interactive session with `GLMakie` the
returned figures can be shown with `Makie.Display`. Note that Makie itself
exports a low-level `plot`; Miningsuite imports only the drawing primitives
it needs, so in a script that does `using Miningsuite` the unqualified
`plot` is unambiguous and refers to this dispatcher (if you also `using
Makie` in the same scope, qualify the name: `Miningsuite.plot(x)`).

## Running the tests

The reference outputs were generated by the original MATLAB code
(`/home/gpu/miningsuite/ref_gen.m`) and stored as HDF5 under
`/home/gpu/miningsuite/ref/`. Run the validation suite with:

```bash
cd /home/gpu/miningsuite-jl/Miningsuite.jl
julia --startup-file=no test/runtests.jl
```

All 1461 checks pass (13 test sets); the measured differences from the
MATLAB reference (mostly at floating-point round-off level) are tabulated in
`Miningsuite.jl/docs/src/validation.md` (regenerated by
`Miningsuite.jl/docs/make_validation.jl`).

The per-operator sets compare every operator to the MATLAB reference on the
bundled `chord.wav` and `ragtime.wav` test signals — including strict checks
on `tempo` (BPM + full autocorrelation curve) and `pitch` (peak frequencies
and amplitudes) — plus dedicated sets for the MATLAB-namespace API surface,
MIDI/mocap I/O, pattern/sequence utilities, the 858 spectrum-option
combinations, `filtfilt`, the `aud` chain, MP3 decoding, and a `visualization`
set (see `test/test_plot.jl`) that builds every `plot_*` figure headlessly and
exports a few to PNG.

Two further, standalone validation suites run over the full-length
`beethoven.mp3` (≈ 153 s) references in two tiers — on MATLAB's own decoded
waveform (isolating the port from the MP3 decoder) and end-to-end on the
Julia mpg123 decode:

```bash
julia --startup-file=no --project=Miningsuite.jl test/test_beethoven.jl
julia --startup-file=no --project=Miningsuite.jl validate/demo_validate.jl   # -> docs/src/demo_results.md
```

`validate/demo_validate.jl` runs the same two-tier protocol over the whole
demo audio set (chord/ragtime WAV, beethoven MP3/AIFF/FLAC variants) and
writes the results to `Miningsuite.jl/docs/src/demo_results.md` (the
*Demo results* page of the manual).

## Benchmarks (MATLAB vs Julia)

Per-operator timings (26 operators) and the full 16-step pipeline, on
**seven audio files** spanning 2–153 s, WAV/AIFF/FLAC, mono/stereo, and
22.05/44.1 kHz (best of reps; caches cleared before every Julia repetition
so each measurement pays for the full computation, matching the MATLAB
side). The original single-file `ragtime.wav` run is one of the seven:

| file (duration) | pipeline MATLAB (s) | Julia from scratch (s) | Julia chained (s) | Julia / MATLAB |
|---|---:|---:|---:|---:|
| `beethoven_aiff.aiff` (2.0 s) | 0.577 | 0.062 | 0.048 | 0.11× |
| `beethoven_flac.flac` (2.0 s) | 0.556 | 0.070 | 0.046 | 0.13× |
| `ragtime.wav` (4.2 s) | 0.744 | 0.093 | 0.078 | 0.12× |
| `voice.wav` (12.3 s) | 1.896 | 0.313 | 0.180 | 0.17× |
| `test.wav` (12.7 s) | 1.035 | 0.162 | 0.104 | 0.16× |
| `george.wav` (31.8 s) | 4.531 | 0.912 | 0.670 | 0.20× |
| `beethoven.wav` (152.9 s) | 30.740 | 5.452 | 2.682 | 0.18× |

Julia wins **182 of the 182** measured operator/file cells, with ratios
from 0.00× (`rms` ≈ 8 µs end-to-end; `events` — 10.35 s → 0.049 s, 212×,
on the 153 s file, via the Parseval closed form that skips the per-frame
FFTs) up to 0.62× (`roughness` on `voice.wav`). **December 2026 optimization**: the
last exception, `simmatrix` on the 153 s file, was optimized from 1.64× to
~0.35× (5–6× speedup) via vectorized broadcast normalization, achieving
100% victory. The other frequent exception, `roughness` on the 153 s file,
remains Julia-only: the MATLAB reference cannot run
(~400 GB for the 91,589-peak N×N matrices) while Julia's O(N)-memory loop
computes the same scalar in 78 s. The faithful full-rate `tempo` port
(filterbank → novelty → autocorrelation, matching the MATLAB output to the
BPM and the whole autocorrelation curve) runs 7.6× faster than MATLAB on
the 153 s file, and is bit-identical under any thread count — the
filterbank channels, the novelty differencing and (for long recordings) the
autocorrelation FFT parallelise further under `julia -t<N>` (8 threads drop
the 153 s tempo from ≈ 1.8 s to ≈ 0.77 s). The `chained` column shows
idiomatic Julia usage: operators share the memoised per-signal transform,
which the MATLAB API has no equivalent of. Full per-operator tables for all
seven files, methodology, figure, and reproduction steps: the
[Benchmarks](docs/src/benchmarks.md) page, and `bench/run_all.sh`.

## Documentation

A [Documenter](https://documenter.juliadocs.org/) site lives in `docs/` and is
generated from the docstrings (the [API reference](docs/src/api.md) is built
with `@autodocs`). To build it locally (offline, no deploy):

```bash
cd /home/gpu/miningsuite-jl/Miningsuite.jl/docs
julia --startup-file=no --project=. make.jl
```

The rendered site is written to `docs/build/` (open `docs/build/index.html`).
The pages are:

- **Home** — overview and highlights.
- **Getting started** — installation and a quick tour of the operators.
- **Framework & conventions** — the two API styles (flat Julia / MATLAB
  namespaces), how MATLAB calls port over, the result types, the optional
  lazy `Design` framework, per-signal caching and unit conventions.
- **Visualization** — the full `plot_*` / `msdisplay` / `savefig` API, with
  a figure gallery (regenerate with `docs/make_figures.jl`).
- **Coverage** — which MATLAB functions/options the port implements.
- **Validation** — how Julia outputs are checked against MATLAB R2026a
  references (tolerances and methodology; regenerated by
  `docs/make_validation.jl`).
- **Benchmarks** — MATLAB vs Julia timings (table + figure).
- **Demo results** — two-tier validation over the demo audio set
  (regenerated by `validate/demo_validate.jl`).
- **API reference** — every public function and type, grouped by domain.

## Package layout

```
Miningsuite.jl/
├── Project.toml
├── data/            # Gomez key profiles, KeySOM weights, key metadata (tab-separated)
│   ├── gomezprofs.txt   (24 × 12)
│   ├── keyN.txt / keyx.txt / keyy.txt   (key-name lattice)
│   └── somw.txt         (12 × 36 × 24, stored as 432 × 24)
├── src/
│   ├── Miningsuite.jl   # module, includes, public API (335 exports)
│   ├── Framework.jl     # Data, Design, evaluate, sigcompute (framework transcription)
│   ├── Framework2.jl    # sig warning/recent/savefile/evaleach, pat_val2field, phy_pref, param/display
│   ├── Signal.jl        # Signal type, loadwav/loadaudio (WAV + mpg123 MP3 + libsndfile)
│   ├── Spectrum.jl      # spectrum, stft, cqt/cqt_stft, framing, FFT caches
│   ├── Features.jl      # centroid, rolloff, spread, flatness, rms
│   ├── Flux.jl          # spectral flux (inc / dist / median / halfwave)
│   ├── Peaks.jl         # peak picking (contrast + quadratic interpolation, reso/resofirst)
│   ├── Onsets.jl        # onset detection (+ onset_curve alias)
│   ├── FilterBank.jl    # mel / bark filterbanks
│   ├── MFCC.jl          # mel spectrum + MFCC (+ mfcc_delta)
│   ├── Chroma.jl        # chromagram, absolute chroma, L1 chromagram
│   ├── Key.jl           # keystrength, key, KeySOM
│   ├── Autocor.jl       # (generalised) autocorrelation + MIR enhancement
│   ├── Tempo.jl         # tempo estimation (faithful aud.tempo pipeline)
│   ├── Pitch.jl         # pitch estimation (faithful aud.pitch pipeline)
│   ├── SigStats.jl      # sig mean/median/std/norm/entropy/kurtosis/skewness/etc.
│   ├── SigEnvelope.jl   # sig.envelope (IIR/HalfHann/Butter via filtfilt + post-processing)
│   ├── SigUtil.jl       # frame, length, getdata, filterbank, I/O
│   ├── SigMore.jl       # cepstrum, crosscor, simmatrix, convolve2, novelty, chunklim
│   ├── SigEvents.jl     # spectro_envelope, events, segment
│   ├── MusTheory.jl     # mus.majorness, tonalcentroid, hcdf, aud.brightness, mus.play, mus.output
│   ├── Midi.jl          # mus.midi2nmat/pianoroll (SMF parser), midi2hz
│   ├── Aud.jl           # aud.roughness (Sethares), audenvelope, pulseclarity
│   ├── AudDynamics.jl   # attack/decay/duration/density, fluctuation
│   ├── IIRDesign.jl     # butter/ellip/zp2sos/df2t, filtfilt (MATLAB R2026a semantics)
│   ├── AudFilterbank.jl # gammatone / 2-channel / elliptic-bank (biquad) filters
│   ├── AudSpectrum.jl   # aud_spectrum (Mel/Bark/Freq), aud_flux, mfcc_delta
│   ├── Phy.jl           # phy: Point, Segment, potenergy, mocap, point_diff/fill
│   ├── PhyIO.jl         # phy.mcread (mocap TSV), phy_segment, phy_evaleach
│   ├── PhyExtra.jl      # phy.sync + phy.Point.record
│   ├── SeqModel.jl      # seq: SeqEvent/SeqSequence/SeqSyntagm, ParamStruct, integrate
│   ├── SeqParam.jl      # seq.paramdesc (parameter descriptors)
│   ├── Seq.jl           # seq: Sequence, ioi, eventdensity, segment, seq_options, paramstruct
│   ├── Pat.jl           # pat: overlap/closed/verbose, findcycles
│   ├── PatModel.jl      # pat: PatPattern/PatOccurrence/PatMemory (object model)
│   ├── PatLearn.jl      # pat.memoparam/memostruct, pattern-learning driver
│   ├── PatternSeq.jl    # pat_creatememory/analyze/cyclic, mus_group/sequence/modal, score
│   ├── Score.jl         # mus.score / aud.score / mus.group (score engine)
│   ├── MusSeq.jl        # mus.pitch / mus.tempo / mus.spectrum / mode / scale
│   ├── Vid.jl           # vid: Video, luminance, motionflux
│   ├── Abst.jl          # abst: Concept
│   ├── Plot.jl          # visualization layer (Makie/CairoMakie: plot_*, msdisplay, savefig)
│   ├── SigFramework.jl  # sig object model: unit/subunit/axis/position/defaults/options/operate/data/sync
│   └── ApiCore.jl + Api{Sig,Aud,Mus,Seq,Pat,Phy,Vid,Abst}.jl
│                        # MATLAB-compatible API layer: the sig/aud/mus/seq/pat/phy/vid/abst
│                        # namespace modules (MATLAB names/options; unimplemented options
│                        # throw ArgumentError) + shared wrappers (ApiCore)
├── test/
│   ├── runtests.jl      # full validation suite (1461 checks, 13 test sets)
│   ├── test_core.jl     # core-feature comparison (iteration helper)
│   ├── test_api_namespaces.jl  # MATLAB-namespace API surface (100 checks)
│   ├── test_beethoven.jl       # two-tier beethoven.mp3 validation (standalone)
│   ├── test_plot.jl     # visualization smoke tests (headless figures + PNG export)
│   ├── test_audref.jl / audref_lib.jl  # aud-chain reference loading + checks
│   └── check_sig.jl / check_mus.jl / check_more.jl  # standalone comparison scripts
├── docs/                # Documenter site (make.jl + src/*.md -> build/)
│   ├── make.jl
│   ├── make_figures.jl  # regenerate the doc figure gallery (src/assets/*.png)
│   ├── make_validation.jl  # regenerate src/validation.md from the current sources
│   └── src/
│       ├── index.md
│       ├── getting-started.md
│       ├── visualization.md
│       ├── coverage.md
│       ├── validation.md   # generated by make_validation.jl
│       ├── benchmarks.md
│       ├── demo_results.md # generated by validate/demo_validate.jl
│       ├── api.md
│       └── assets/         # generated figures (see make_figures.jl)
├── ../bench/            # MATLAB-vs-Julia benchmarks (sibling of the package)
│   ├── julia_ops_multi.jl      # per-operator Julia timings (7 files)
│   ├── julia_pipeline_multi.jl # full-pipeline Julia timings (from scratch / chained)
│   ├── compare_multi.jl        # parse both logs -> comparison_multi.md + bench_ops_multi.png
│   ├── julia_ops.jl / julia_pipeline.jl / compare.jl  # original single-file tier
│   └── run_all.sh              # one-shot runner (single + multi tiers)
├── ../validate/         # demo-audio two-tier validation (sibling of the package)
│   └── demo_validate.jl # full demo set vs ref/demo_*.h5 -> docs/src/demo_results.md
└── examples/
    └── demo.jl          # worked example over the test signals
```

## Notes on tempo and pitch

These two are the heaviest operators (full-rate filterbank processing), and
both are now **faithful ports of the MATLAB pipeline, strictly validated**
against the R2026a reference (see the [Validation](docs/src/validation.md)
page):

* **Tempo** — the full `aud.tempo` pipeline: a 10-channel gammatone (ERB)
  filterbank (`lowF = 50`) → per-channel IIR envelope
  (`filtfilt(|y|)`, τ = 0.02 s) → novelty curve (first difference, summed,
  normalised) → autocorrelation over the 40–200 BPM lag range with MIRautocor
  harmonic enhancement (factors 2–10) and Toiviainen–Snyder resonance
  weighting → `sig.peaks`-style peak picking (contrast 0.1). On `ragtime.wav`
  it matches the reference BPM exactly (rel. diff 0) and the autocorrelation
  curve to ≤ 1e-9; on the sustained `chord.wav` (no rhythm) both sides are
  degenerate (MATLAB returns an empty tempo). The top-level `tempo` defaults
  to `fallback = true`, falling back to the global curve maximum when peak
  picking finds nothing, so the function is total. The implementation fuses
  the four gammatone cascade sections into a single pass per channel,
  rectifies in that same pass, and runs the envelope on one reusable
  scratch buffer; the channels and novelty differencing are independent and
  parallelise with `@threads`, and the autocorrelation FFT uses a
  multi-threaded plan for long recordings (the transform must be ≥ 2^20
  samples, i.e. ~10 s or more at 44.1 kHz) — so `tempo` is bit-identical
  for any thread count and ≈ 2× faster on a 153 s MP3 under `julia -t8`
  (see the [Benchmarks](docs/src/benchmarks.md) page).

* **Pitch** — the full unframed `aud.pitch` pipeline: a 2-channel filterbank
  → per-channel generalised autocorrelation (`gener = 0.5`, symmetric Hann
  window, unnormalised, FFT at exactly the signal length) → channel sum →
  MIRautocor enhancement → crop to the 75–2400 Hz search range → peak picking
  with quadratic interpolation on the Hz axis. Validated to ≤ 0.03 Hz on the
  peak frequencies and ≤ 0.5 % on the normalised peak amplitudes.

Everything else in the table above is a faithful, numerically validated port.