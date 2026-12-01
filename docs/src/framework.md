# Framework & conventions

The original MiningSuite is an object-oriented MATLAB toolbox: operators are
built with `sig.operate`, return lazy `sig.design` handles that you evaluate
with `.eval`, and exchange `sig.data` objects carrying axis and unit
metadata. The Julia port keeps the *same shape* of the API, expressed
idiomatically: operators are plain functions, options are keyword arguments,
and results are light structs. This page documents that correspondence and
the conventions used throughout.

## Two API styles, one implementation

Every operator is available in two styles that share the same underlying
implementation:

|                        | Flat Julia API                     | MATLAB namespace                        |
|------------------------|------------------------------------|-----------------------------------------|
| Example                | `flux(x; fsize = 0.05, inc = true)` | `sig.flux(x; FrameSize = 0.05, Inc = 1)` |
| Option names           | Julia style (`fsize`, `inc`, …)    | the MATLAB `'Key'` names, as keywords   |
| Option defaults        | identical to MATLAB R2026a         | identical to MATLAB R2026a              |
| Result                 | `(y, x)` tuples / plain arrays     | result types (`sig.Flux`, `sig.Spectrum`, …) |
| Option surface         | the common, functional options     | the full MATLAB surface                 |

The namespace API is a drop-in for MATLAB scripts: option names, semantics
and default values are the same as in MATLAB R2026a, so a MATLAB call

```matlab
y = aud.pitch(x, 'Min', 75, 'Max', 2400)
```

port almost verbatim to

```julia
y = aud.pitch(x; Min = 75, Max = 2400)
```

Two rules make the port safe:

* **Every functional option of MATLAB R2026a that the port implements works
  with MATLAB semantics** (see [Coverage](coverage.md) for the per-operator
  list).
* **An option the port does not implement throws `ArgumentError` when set to
  a non-default value** — passing MATLAB's own default is always accepted
  (and ignored). Nothing silently changes meaning.

Both styles accept the same inputs: a [`Signal`](@ref), a result type of
another operator (a `sig.Spectrum` where a spectrum is expected, a
`sig.Envelope` where a time series is expected, …), a plain `(S, f)` /
`(y, x)` tuple, or — for the I/O operators — a file path.

## The eight namespaces

The port transcribes all eight MATLAB namespace packages, not just the
audio ones:

| Namespace | Scope (MATLAB package) |
|---|---|
| `sig` | signal I/O + the spectral / temporal workhorses (spectrum, flux, peaks, envelope, cepstrum, …) |
| `aud` | auditory operators (filterbanks, `events`, `envelope`, `pitch`, `tempo`, `brightness`, `roughness`, …) |
| `mus` | music (chroma, key, `tempo`, `pitch`, `spectrum`, theory: `mode`/`scale`, MIDI, `score`/`play`) |
| `seq` | the event-sequence object model (`sequence`, `event`, `paramstruct`, `syntagm`) + analyses (`nnotes`, `duration`, `ioi`, `eventdensity`) |
| `pat` | pattern mining over event sequences (`analyze`, `cyclic`, `memory`, the event/pattern/syntagm driver) |
| `phy` | motion capture (`point`, `segment`, `mocap`, `mcread`, `potenergy`, `sync`) |
| `vid` | video over *decoded* frames (`video`, `luminance`, `motionflux`, `evaleach`; no video decoder — decode with e.g. ImageIO first) |
| `abst` | abstract structure (`concept` — the named property bundle that `mus` mode/scale concepts build on) |

Each namespace module is a drop-in for its MATLAB counterpart: the same
operator names and option semantics. The audio namespaces (`sig`/`aud`/
`mus`) are the numerically validated core; `seq`/`pat` are transcribed with
self-contained tests; `phy`/`vid`/`abst` are structural transcriptions of
the object models (their I/O operators `mcread`/`midi2nmat` are fully
validated).

## The `Signal` type

```julia
struct Signal
    data::Vector{Float64}   # mono samples
    sr::Int                 # sample rate (Hz)
end
```

* `loadwav(path)` / `loadaudio(path)` — WAV, MP3, AIFF, FLAC, OGG → mono
  `Signal`. Multi-channel files are averaged to mono (the MATLAB
  `sig.signal(..., 'Mix', 1)` behaviour used to generate the reference
  data). MP3 follows the MATLAB `mp3read` convention (the 2257-sample
  decoder warm-up is dropped).
* `loadaudio_raw(path; delay = 0)` — the un-mixed `samples × channels`
  matrix of `audioread` (the `delay` keyword restores the MP3 warm-up).
* `sig.signal(path; Center, Channel, …)` — the MATLAB `sig.signal`
  constructor with its full option set.

Handy accessors: `length(x)` (samples), `duration(x)` (seconds), `x.sr`
(Hz). `Signal` compares by object identity, which is what the per-signal
caches (below) rely on.

## Operator results: `Data` and the result types

A bare Julia function returns a tuple (`S, f = spectrum(x)`). The
namespace API wraps the same values in result types that mirror the MATLAB
`sig.*` data objects:

| Type | MATLAB counterpart | Fields |
|---|---|---|
| `Spectrum` | `sig.Spectrum` | `S` (freq×time, or a single freq vector), `f` (Hz), `sr`, optional `phase` |
| `Flux` | `sig.Flux` | `y` (flux values), `x` (times, s) |
| `Envelope` | `sig.Envelope` | `y`, `x` |
| `Peaks` | `sig.Peaks` | `index` (1-based), `x` (positions), `y` (values) |
| `Autocor` | `sig.Autocor` | `y`, `x` (lags) |
| `Cepstrum` | `sig.Cepstrum` | `y`, `x` (quefrency) |
| `Crosscor` | `sig.Crosscor` | `y`, `x` |
| `Simmatrix` | `sig.Simmatrix` | `S` (frame similarity matrix) |

The flat `peaks` / `onsets` return a [`PeakResult`](@ref) instead — the same
selection plus the refined values: `index`, `pos`, `val` (interpolated
position/value), `exact_pos`, `exact_val`, `raw_val` (the unprocessed curve
value at each peak, the MATLAB `peakval`).

Every result type supports the same access protocol, which is the direct
analogue of the MATLAB `sig.data` object:

```julia
d = sig.flux(x)
y, t = d            # iteration yields (values, abscissa)
d.y                 # values; d.x (or d.f for a Spectrum) the abscissa
d[i]                # element i
size(d)             # (1, nframes) or (nband, nframes)
ydata(d), xdata(d)  # explicit accessors
```

The lower-level [`Data`](@ref) container (fields `ydata`, `xdata`, `sr`,
`ssize`, `sstart`, `send`, `xname`, `yname`, `xstep`, …) is the transcription
of the raw `sig.data`/`sig.axis`/`sig.unit` triple and is what the flat
`envelope` operator returns directly.

## The lazy framework (optional)

MATLAB's `sig.design` handles and `sig.compute` recursion are transcribed
as:

* [`Design`](@ref) — an unevaluated operator call: `f`, `input`, `options`.
  Force it with [`evaluate(d)`](@ref) (or simply `d()`);
  [`isdesign(d)`](@ref) tests for it.
* [`sigcompute(algo, ydata)`](@ref) — apply `algo` to each column
  (the "element" dimension) of `ydata`; the workhorse behind the simple
  `sig` statistics operators (`mean`, `std`, `entropy`, …).
* [`sig_operate`](@ref) / [`sig_options`](@ref) — the `sig.operate` /
  `sig.options` transcription: build a named design with a MATLAB option
  list, and inspect an operator's option descriptors.

These are provided for API parity and for code that was written around the
MATLAB handle model. For ordinary Julia work the plain functions are all
you need — the design handle is optional and never required.

## Caching

The expensive per-signal transforms (full spectrum, STFT for the default
window) are memoised in `WeakKeyDict`s keyed by the `Signal`:

* Calling `spectrum(x)` or any STFT-based operator (`flux`, `mfcc`,
  `onsets`, …) on the *same* `Signal` object recomputes nothing the first
  time; subsequent calls reuse the stored transform.
* Entries die with the signal (weak keys) or with
  [`clearcaches!()`](@ref).
* This is what the *chained* column of the [Benchmarks](benchmarks.md) page
  measures — idiomatic Julia pipelines share the transform, while the
  MATLAB API re-derives inputs for every operator.

The caches are correctness-neutral (values are identical to a fresh
computation); `clearcaches!` is only needed to free memory or to time an
operator in isolation.

## Conventions

* **Units** — time in seconds, frequency in Hz, sample rate in Hz, tempo in
  BPM. A `Data.xname` (or the abscissa of a result type) tells you what the
  x-axis is (`:time`, `:frequency`, :quefrency, …).
* **Spectra** — one-sided magnitude by default; `power = true` squares the
  magnitude. `min`/`max` crop the frequency axis (bisection, exact).
* **Frames** — frame length/hop are *fractions of the sampling rate* in
  seconds (`fsize = 0.05`, `fhop = 0.5` → 50 ms frames, 50 % overlap at
  44.1 kHz), matching MATLAB.
* **MIDI** — note numbers are the standard MIDI pitch numbers (60 = C4);
  `note_name(60) == "C4"`, `NOTE_NAMES` are the pitch-class names
  (C..B).
* **Keys** — key estimates are indices 1..24 (1–12 major, 13–24 minor;
  1 = C major, 13 = C minor). `keyname(k)` gives the MATLAB-style name:
  uppercase for major (`keyname(1) == "C"`), lowercase for minor
  (`keyname(13) == "c"`, `keyname(22) == "a"`).
* **Empty results** — where MATLAB returns `[]` (e.g. `aud.tempo` on a
  signal with no detectable peak), the namespace `aud.tempo` / `mus.tempo`
  return `NaN` (the MATLAB empty semantics, `fallback = false`), while the
  flat [`tempo`](@ref) defaults to `fallback = true` and falls back to the
  global maximum of the autocorrelation curve, so it is total on any
  input. The [Validation](validation.md) page documents each case.
* **Display** — `plot(obj)` is the Julia `display`: it dispatches on the
  object type and returns a headless figure (see
  [Visualization](visualization.md)).
