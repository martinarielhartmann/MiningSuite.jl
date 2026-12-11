# Miningsuite.jl

A Julia port of the MATLAB **MiningSuite** toolbox: signal, audio, and music
analysis operators, plus a headless Makie visualization layer that mirrors the
original `display` methods.

The public API mirrors MATLAB MiningSuite R2026a: the same eight namespace
packages (`sig`, `aud`, `mus`, `seq`, `pat`, `phy`, `vid`, `abst`), the same
operator names, and the same option names and defaults. A MATLAB call such as
`aud.pitch(x, 'Min', 75, 'Max', 2400)` reads in Julia as
`aud.pitch(x; Min = 75, Max = 2400)`.

The port is validated numerically against the MATLAB R2026a reference
implementation. Every *exact* operator is compared to stored HDF5 reference
outputs on the bundled `chord.wav` and `ragtime.wav` test signals. `tempo`
is compared strictly against the R2026a reference (BPM, full autocorrelation
curves, option variants and the empty/no-peak semantics) and `pitch` is
likewise validated (peak frequencies to ≤ 0.03 Hz, normalised peak
amplitudes to ≤ 0.5 %); a few operators with unported signal processing keep
looser sanity checks. The
measured agreement is usually at floating-point round-off level — see the
per-operator numbers on the [Validation](validation.md) page.

![Magnitude spectrogram of the bundled `ragtime.wav` test signal](assets/spectrogram.png)

## Highlights

- **MATLAB-compatible namespaces** — `sig`, `aud`, `mus`, `seq`, `pat`, `phy`,
  `vid`, `abst`, with operator and option names identical to MATLAB
  MiningSuite; unimplemented options fail loudly with `ArgumentError`.
- **Multi-format audio I/O** — `loadwav`/`loadaudio` read WAV, MP3
  (mpg123, MATLAB `mp3read` convention incl. the 2257-sample delay drop) and
  AIFF/FLAC/OGG (libsndfile); `loadaudio_raw` gives the raw
  `samples × channels` layout of `audioread`.
- **Audio / spectral features** — `aud.spectrum`, `aud.flux`, `aud.pitch`,
  `aud.tempo`, `aud.mfcc`, `aud.events`, `aud.brightness`, `aud.roughness`,
  `aud.fluctuation`, mel/bark/gammatone spectra, CQT, chromagram.
- **Music theory** — `mus.key` & `mus.keystrength` (Gomez & Widmer profiles),
  `mus.keysom`, `mus.tonalcentroid`, `mus.majorness`, `mus.hcdf`,
  `mus.mode`/`mus.scale`.
- **Rhythm / tempo** — `mus.autocor`, `mus.tempo`, `mus.pitch`, resonance
  weights.
- **MIRToolbox feature battery** — `mus.features` (mirfeatures: dynamics,
  fluctuation, rhythm, spectral, timbre, tonal groups), 8-D emotion
  prediction via `mus.emotion` / `emotion_pt` (miremotionPT), the novelty
  curve operators, K-means / GMM clustering, k-NN classification and the
  metrical analysis (`metre`, `metroid`).
- **Sequences & patterns** — `seq.sequence`, `seq.param*`, `pat.analyze`,
  `pat.cyclic`; `mus.score` (MIDI), `mus.midi2nmat`, `mus.pianoroll`.
- **Movement & video** — `phy.point`, `phy.mocap`, `phy.mcread`, `vid.video`,
  `vid.motionflux`; `abst.concept` for abstract structure.
- **Framework** — `Data`/`Design` lazy-evaluation framework plus the full
  `sig` object model (units, axes, defaults, options, operate, data
  operations, synchronization), I/O and introspection utilities.
- **MIDI & mocap I/O** — validated against MATLAB.
- **Visualization** — a unified headless `plot` entry point (multiple
  dispatch, the Julia `display`) with 25+ specialist figures, exportable to
  PNG/SVG/PDF.
- **Benchmarks** — faster than the MATLAB original on all **182**
  measured operator/file cells (181 head-to-head; the 153 s `roughness` cell
  OOMs in MATLAB). **Dec 2026 Optimization Campaign Results**:
  - 1 s-input micro-benchmarks (warm): `novelty()`: **≈ 53×** vs MATLAB (≈ 2.7× before/after), `peaks()`: **≈ 1.3×** before/after
  - Full 16-step pipeline on the 153 s file: **5.7× faster** from scratch (11.6× chained)
  - Memory: **≈ 2.7× less allocated** per `novelty()` call (109 KB → 41 KB, 1 s input, warm)
  - See [Benchmarks](benchmarks.md), [Performance Report](https://github.com/martinarielhartmann/MiningSuite.jl/blob/master/MULTIFEATURE_OPTIMIZATION.md)
- **Validation** — per-operator agreement with MATLAB, usually at
  floating-point round-off level; see [Validation](validation.md).

## Documentation

- [Getting started](getting-started.md) — installation and a quick tour.
- [Framework & conventions](framework.md) — the two API styles, how MATLAB
  calls port over, result types, the optional lazy framework, caching and
  unit conventions.
- [Visualization](visualization.md) — the full plotting API, with figures.
- [Coverage](coverage.md) — which MATLAB functions/options the port
  implements.
- [Validation](validation.md) — measured Julia-vs-MATLAB agreement for every
  operator.
- [Benchmarks](benchmarks.md) — MATLAB vs Julia timings.
- [Demo results](demo_results.md) — two-tier validation over the demo audio
  set (WAV + MP3/AIFF/FLAC Beethoven).
- [API reference](api.md) — generated from the docstrings.

## Testing

The validation suite compares every operator to the MATLAB reference and
reports the measured difference (the [Validation](validation.md) page is
generated from these same comparisons):

```bash
julia --startup-file=no test/runtests.jl
```
