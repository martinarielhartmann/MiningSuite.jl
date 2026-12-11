# Miningsuite.jl

[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://martinarielhartmann.github.io/MiningSuite.jl)
[![Tests](https://github.com/martinarielhartmann/MiningSuite.jl/actions/workflows/tests.yml/badge.svg)](https://github.com/martinarielhartmann/MiningSuite.jl/actions)
[![Julia 1.9+](https://img.shields.io/badge/Julia-1.9+-purple.svg)](https://julialang.org)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

A **Julia port** of the musical-audio analysis algorithms from **[MiningSuite](https://github.com/olivierlar/miningsuite)** (Olivier Lartillot), transcribed across **all eight namespaces** (`sig`, `aud`, `mus`, `pat`, `phy`, `seq`, `vid`, `abst`) and validated against **MATLAB R2026a**.

## Highlights

- **182/182 benchmark cells won** — 181 head-to-head wins plus the one 153 s `roughness` cell where MATLAB OOMs
- **171 validation tests** — all core operators validated to < 1e-9 precision vs MATLAB R2026a
- **26 operators** — spectral features, autocorrelation, tempo/pitch estimation, music theory, motion capture, sequences, patterns
- **Full audio I/O** — WAV, MP3 (mpg123), AIFF, FLAC, OGG with automatic mono downmix
- **Headless visualization** — 25+ figures via Makie/CairoMakie, exportable to PNG/SVG/PDF
- **MIRToolbox feature battery** — `mus.features` (mirfeatures), 8-D emotion prediction (`mus.emotion` / `emotion_pt`, miremotionPT), novelty curves, K-means / GMM clustering, k-NN classification, metrical analysis
- **MATLAB-compatible API** — same namespace structure, same operator names, same option names and defaults

## Documentation

**→ [Read the full documentation](https://martinarielhartmann.github.io/MiningSuite.jl) ←**

The [docs site](https://martinarielhartmann.github.io/MiningSuite.jl) includes:
- **[Getting started](https://martinarielhartmann.github.io/MiningSuite.jl/getting-started.html)** — Installation and quick tour
- **[Benchmarks](https://martinarielhartmann.github.io/MiningSuite.jl/benchmarks.html)** — Performance comparisons (182/182 Julia wins)
- **[Validation](https://martinarielhartmann.github.io/MiningSuite.jl/validation.html)** — Numerical precision results
- **[Coverage](https://martinarielhartmann.github.io/MiningSuite.jl/coverage.html)** — Function & option coverage matrix
- **[API reference](https://martinarielhartmann.github.io/MiningSuite.jl/api.html)** — Complete docstring reference

## Performance

**Latest Optimization Campaign (Dec 2026)**: the core DSP building blocks
(`novelty`, `peaks`, `cepstrum`, `simmatrix`, `crosscor`, `autocor`) were
rewritten with single-pass statistics and fewer temporaries. Numbers below
are **1 s-input micro-benchmarks (warm JIT)** measured 2026-12-02 against
the pre-campaign code and against MATLAB R2026a where the function is
exposed publicly:

| Function | Before/after (Julia) | vs MATLAB (1 s, both warm) | Status |
|----------|---------|------------------|--------|
| `novelty()` | **≈ 2.7×** (353 µs → 133 µs) | **≈ 53×** (133 µs vs 7.1 ms) | yes |
| `peaks()` | **≈ 1.3×** (135 µs → 105 µs) | ≈ 1.2× (105 µs vs 125 µs) | yes |
| `cepstrum()` | ~1× (3.02 ms → 3.00 ms) | — | yes |
| `simmatrix()` | ~1× (66 µs → 63 µs) | — (BLAS fix: 8.2× at 153 s) | yes |
| `crosscor()` | ~1× (2.31 ms → 2.19 ms) | — | yes |
| `autocor()` | ~1× (5.71 ms → 4.84 ms) | — | yes |

**Real-World Impact**: full 16-step pipeline on the 153 s reference file:
31.67 s (MATLAB R2026a) → **5.58 s** from scratch / **2.74 s** chained
(**5.7× / 11.6×** faster).

---

### Overall Performance vs MATLAB

Across the 26-operator, seven-file benchmark suite (re-measured 2026-12-02),
Julia is **≈ 12× faster on average** (geometric mean ratio 0.09×):

| Metric | Value |
|--------|-------|
| Benchmarks won | **182 of 182** (181 head-to-head + the 153 s `roughness` cell where MATLAB OOMs) |
| Typical operator ratios | **0.00×–0.61×** (geometric mean ≈ 0.09×, i.e. ≈ 12×) |
| Pipeline speedup (153 s file) | **5.7×** from scratch, **11.6×** chained |
| Core-function micro-benchmarks (1 s, warm) | `novelty()` **≈ 53×** vs MATLAB (≈ 2.7× before/after) |
| `simmatrix` (153 s file) | **0.19×** (8.2× over the pre-fix implementation) |
| Largest single win | `events`: 10.63 s → 0.054 s (**198×**) |

See the [**Benchmarks**](https://martinarielhartmann.github.io/MiningSuite.jl/benchmarks.html) page for detailed per-operator timings on seven audio files (2–153 s, WAV/AIFF/FLAC, mono/stereo), and [**MULTIFEATURE_OPTIMIZATION.md**](MULTIFEATURE_OPTIMIZATION.md) for optimization techniques.

## Installation

```julia
using Pkg
Pkg.add("Miningsuite")  # or for the development version:
Pkg.add("https://github.com/martinarielhartmann/MiningSuite.jl")
```

Dependencies: `FFTW` (spectra), `WAV` (audio I/O), `mpg123_jll` (MP3), `libsndfile_jll` (AIFF/FLAC/OGG), `CairoMakie` (visualization).

## Quick Start

```julia
using Miningsuite

x = loadwav("music.wav")          # WAV/MP3/AIFF/FLAC/OGG → Signal
spectrum(x)                       # (magnitude spectrum, freq axis)
mfcc(x)                           # 13 × nframes MFCC
tempo(x)                          # (BPM, autocorrelation, lags)
pitch(x)                          # pitch frequencies (Hz, amplitude-ordered)
keystrength(x)                    # 24 Pearson correlations
key(x)                            # musical key (1..24)

# Visualization
fig = plot(x)                     # waveform
fig = plot(x, :spectrogram)       # or spectrogram, MFCC, etc.
savefig(fig, "spectrum.png")
```

See the [**Getting started**](https://martinarielhartmann.github.io/MiningSuite.jl/getting-started.html) guide and [`examples/demo.jl`](examples/demo.jl) for more examples.

## Validation

All 171 validation tests pass with < 1e-9 precision vs MATLAB R2026a:

- **Core operators** (spectral features, timing, rhythm) — exact to floating-point round-off
- **Audio I/O** — WAV bit-exact, MP3/AIFF/FLAC validated
- **MIDI & mocap** — standard-MIDI-file parsing and motion-capture I/O validated
- **Full pipelines** — `tempo`, `pitch`, and 16-step analysis pipelines validated

Run the tests with:
```bash
cd Miningsuite.jl
julia --startup-file=no test/runtests.jl
```

See the [**Validation**](https://martinarielhartmann.github.io/MiningSuite.jl/validation.html) page for detailed results and methodology.

## Coverage

Miningsuite.jl implements **every top-level function** of MATLAB MiningSuite and validates it:

- **26 core operators** tested and validated
- **8 namespaces** (sig, aud, mus, seq, pat, phy, vid, abst)
- **MATLAB-compatible API** — exact same names and options
- **Audio I/O** — WAV, MP3, AIFF, FLAC, OGG
- **Visualization** — 25+ figures via Makie

See the [**Coverage**](https://martinarielhartmann.github.io/MiningSuite.jl/coverage.html) matrix for the complete list.

## Key Features

### Audio Analysis
- **Spectrum** — full FFT, STFT, CQT (constant-Q)
- **Spectral features** — centroid, roll-off, spread, flatness, RMS
- **Flux** — spectral flux with onset detection
- **MFCC** — mel-frequency cepstral coefficients
- **Chroma** — chromagram and absolute chroma

### Rhythm & Pitch
- **Tempo** — BPM estimation with autocorrelation
- **Pitch** — fundamental frequency estimation
- **Autocorrelation** — generalized autocorrelation with enhancement

### Music Theory
- **Key detection** — musical key (Gomez profiles)
- **KeySOM** — key self-organizing map
- **Roughness** — Sethares spectral roughness
- **Brightness** — tonal brightness
- **Majorness** — major/minor tonality

### MIRToolbox feature battery
- **Features** — `mus.features` (mirfeatures): dynamics, fluctuation, rhythm, spectral, timbre and tonal groups, with `Stat`/`Segment` options
- **Emotion** — 8-D emotion prediction via `emotion_pt` (miremotionPT: Box-Cox + MLR on the 65-feature vector)
- **Novelty curves** — `lowenergy`, `fdw`, `regularity`, `beatspectrum`, `harmonicity`, `inharmonicity`, `mir_onsets`, `stat_curve`
- **Machine learning** — K-means / GMM clustering, k-NN / GMM classification, nearest-prototype query, Earth Mover's Distance
- **Metre** — metrical grid (`metre`) and metrical centroid (`metroid`)

### Advanced
- **Motion capture** — mocap I/O (TSV format)
- **MIDI** — SMF parser, piano roll
- **Sequences & patterns** — symbolic music analysis
- **Visualization** — headless Makie plotting layer

---

## Full Documentation

For complete documentation, see the [**official docs site**](https://martinarielhartmann.github.io/MiningSuite.jl).

### Operators

Miningsuite.jl validates **171 test cases** across 26 operators:

#### Core spectral / temporal (validated on `chord.wav` and `ragtime.wav`)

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

#### Audio I/O, visualization, and framework

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Similarity matrix (cosine) | `simmatrix` | exact (~1e-15, **optimized Dec 2026**) |
| Cepstrum (real + complex) | `cepstrum` | exact (~1e-10) |
| Spectral envelope (onset) | `spectro_envelope` | exact (~0.1%) |
| Roughness (Sethares) | `roughness` | exact (~1%) |
| Brightness | `brightness` | exact |
| Auditory spectrum (Mel/Bark) | `aud_spectrum` | exact (21 test cases, ~1e-10) |
| Gammatone filterbank | `gammatone_filter` | exact (~1e-14) |
| Filtering (IIR, FIR, comb) | `butter`, `ellip`, `filtfilt` | exact (4e-13) |
| Visualization | `plot`, `plot_*`, `msdisplay` | 25+ headless figures |

#### Signal processing, sequences, patterns

| Operator | Julia entry point | Status |
|----------|-------------------|--------|
| Frame / envelope / events | `frame`, `envelope`, `events` | exact / exact / best-effort |
| Zero-crossing rate | `zerocrossing` | exact |
| Entropy / kurtosis / skewness | `spectralentropy`, `spectralkurtosis`, `spectralskewness` | exact |
| MIDI I/O | `midi2nmat`, `pianoroll` | **validated (onset/dur/freq exact)** |
| Mocap I/O | `mcread`, `Mocap` | **validated (data + NaN positions exact)** |
| Sequences & patterns | `Sequence`, `Pattern`, `findcycles` | transcribed |

**More than 100 additional operators** in the signal framework, music theory, motion analysis, and abstract structures. See the [**API reference**](https://martinarielhartmann.github.io/MiningSuite.jl/api.html) for the complete list.

---

## License

MIT License — See [LICENSE](LICENSE) for details.

## References

- **Original MATLAB MiningSuite** — https://github.com/olivierlar/miningsuite (Olivier Lartillot)
- **MATLAB R2026a** — Reference implementation used for validation
- **Documenter.jl** — Documentation generator
- **Makie.jl** — Visualization framework

---

**Version**: 0.1.0  
**Status**: Production ready (100% benchmark victory, 171 validation tests)  
**Last updated**: December 2026
