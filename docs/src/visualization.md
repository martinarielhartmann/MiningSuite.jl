# Visualization

Miningsuite.jl includes a headless plotting layer built on
[Makie](https://makie.org/), using the `CairoMakie` backend. It is the Julia
counterpart of the MATLAB MiningSuite `display` methods (`sig.Signal.display`,
`mus.display`, `mus.KeySOM.display`, `phy.Point.display`,
`phy.Segment.display`, the `spectrogram`/`surfplot` views, and so on).

## Design

- **One entry point, `plot`.** `plot(obj)` dispatches on the type of its
  argument (Julia multiple dispatch, in the spirit of `Plots.jl` and of
  MATLAB's `display` methods) and builds the matching figure: a `Signal`
  gives a waveform (or any of its analysis views), an operator `Data`
  output gives a curve or matrix, an MFCC / chromagram / KeySOM matrix gives
  the specialist heatmap, a `MidiNote` vector gives a piano roll, and so on.
  See [the `plot` entry point](#the-plot-entry-point) for the full table.
- **Headless by default.** Every figure is built as a `CairoMakie.Figure`
  and *returned* instead of shown. Nothing is rendered until you explicitly
  save or display it, so the layer works on servers, in CI, and in batch
  scripts.
- **`plot_*` building blocks.** Each figure is also available as a
  dedicated `plot_*` function with full keyword control (`plot_signal`,
  `plot_spectrogram`, `plot_mfcc`, ...). `plot` is a thin dispatcher over
  these; use the `plot_*` names directly when you need options that the
  dispatcher does not forward (or to override the smart shape rules).
- **`msdisplay` is the `display` alias.** `msdisplay(obj)` is a
  backwards-compatible alias of `plot(obj)` (the same role as MATLAB's
  `display`).
- **`savefig` exports.** `savefig(fig, "file.png")` writes the figure to
  disk; the format (PNG, SVG, PDF) is inferred from the file extension.
- **Modern colours.** Heatmaps default to the perceptually uniform
  `:viridis` colormap with labelled colourbars; pass `colormap = :jet` for
  the classic MATLAB look. The spectrogram floors the colour scale 80 dB
  below the maximum so the audible dynamic range stays readable.

```julia
using Miningsuite

x = loadwav("chord.wav")
fig = plot(x, :spectrogram)     # build the figure (no window)
savefig(fig, "spectro.png")     # export it
```

In an interactive session with a GPU/OpenGL backend such as `GLMakie`, the
returned figure can be shown directly (e.g. `Makie.Display(fig)` or by
passing it to your backend's display function).

## Figure gallery

All figures below are produced headlessly by the `plot` entry point (or the
`plot_*` functions it dispatches to), from the bundled test signals
(`ragtime.wav`, `chord.wav`, `song.mid`, `walk.tsv`). Regenerate them with
`docs/make_figures.jl`.

### Audio / spectral

| | |
|---|---|
| `plot(x; rms = true)` | `plot(x, :spectrogram)` |
| ![](assets/signal.png) | ![](assets/spectrogram.png) |
| `plot(x, :spectrum; max = 8000)` | `plot(x, :envelope)` |
| ![](assets/spectrum.png) | ![](assets/envelope.png) |

### Rhythm

| | |
|---|---|
| `plot(x, :onsets)` | `plot(mfcc(x))` |
| ![](assets/onsets.png) | ![](assets/mfcc.png) |

### Harmony

| | |
|---|---|
| `plot(x, :chromagram)` | `plot(x, :key)` |
| ![](assets/chromagram.png) | ![](assets/key.png) |
| `plot(x, :keystrength)` (per-frame, 24 keys) | `plot(keysom(x))` (24 keys × 36 neurons) |
| ![](assets/keystrength.png) | ![](assets/keysom.png) |

### MIDI / motion capture

| | |
|---|---|
| `plot(notes)` from `song.mid` | `plot(m)` from `walk.tsv` |
| ![](assets/pianoroll.png) | ![](assets/mocap.png) |

## The `plot` entry point

```julia
plot(obj; kwargs...) -> Figure
plot(x::Signal, view::Symbol; kwargs...) -> Figure
```

`plot` dispatches on the type of its first argument and returns a headless
`CairoMakie.Figure` (export it with [`savefig`](#savefig)).

### Dispatch table

| First argument                          | Figure                            |
|-----------------------------------------|-----------------------------------|
| `Signal`                                | waveform                          |
| `Signal, :view` (or `view = :...`)      | one of the audio views below      |
| `Data` (operator output)                | curve, or matrix + optional peaks |
| `AbstractVector{<:Real}`                | curve over `1:length` (12 values → chroma bar chart) |
| `AbstractVector{<:Real}, t`             | curve of `v` over `t`             |
| `AbstractMatrix`                        | heatmap (smart, see below)        |
| `AbstractVector{<:MidiNote}`            | MIDI piano roll                   |
| `AbstractVector{<:SeqEvent}`            | event parameter panels            |
| `SeqSequence`                           | event parameter panels            |
| `Sequence`                              | onset-time / value curve          |
| `Point`                                 | 3-plane trajectory                |
| `Segment`                               | per-point x-y trajectories        |
| `Mocap`                                 | multi-marker x-y                  |
| `Video`                                 | first frame (2×2 stack)           |

### Audio views for `Signal`

`plot(x)` draws the waveform; the second argument (or the `view` keyword)
selects an analysis view. All keyword arguments of the matching `plot_*`
function are accepted and forwarded.

| `view`          | equivalent of         |
|-----------------|-----------------------|
| `:waveform`     | `plot_signal(x)`      |
| `:spectrogram`  | `plot_spectrogram(x)` |
| `:spectrum`     | `plot_spectrum(x)`    |
| `:envelope`     | `plot_envelope(x)`    |
| `:onsets`       | `plot_onsets(x)`      |
| `:flux`         | spectral-flux curve with peaks |
| `:mfcc`         | `plot_mfcc(mfcc(x))`  |
| `:chromagram`   | `plot_chromagram(x)`  |
| `:key`          | `plot_key(x)`         |
| `:keystrength`  | `plot_keystrength(x)` |

```julia
savefig(plot(x), "waveform.png")                 # waveform
savefig(plot(x, :spectrogram; fmax = 6000), "s.png")   # cropped spectrogram
savefig(plot(x; view = :mfcc), "mfcc.png")       # same, keyword form
```

### Smart shape dispatch

`plot(M)` for a matrix (and `plot(v)` for a real vector) inspects the shape
and picks the matching specialist view:

| Shape                    | View                              |
|--------------------------|-----------------------------------|
| `24 × 36` matrix         | KeySOM map (key names on the side)|
| all values 0/1           | piano roll                        |
| `12 × 1` matrix or 12-value vector | chroma bar chart (C..B) |
| `12 × N` matrix          | chromagram heatmap (pitch-class labels) |
| `13 × N` matrix          | MFCC (a single column → coefficient bar chart) |
| other matrix             | generic `plot_heatmap`            |
| other real vector        | curve over `1:length`             |

These are documented domain conventions. Call the `plot_*` functions
directly when you need full control (e.g. a 12-row matrix that is not a
chromagram: `plot_heatmap(M)`).

### Examples

```julia
x = loadwav("music.wav")
savefig(plot(x), "waveform.png")              # waveform
savefig(plot(x, :spectrogram), "spec.png")    # spectrogram
savefig(plot(mfcc(x)), "mfcc.png")            # MFCC (bar chart / heatmap)
savefig(plot(chromagram(x)[1]), "chroma.png") # chroma bar chart
savefig(plot(keysom(x)), "keysom.png")        # KeySOM map
savefig(plot(envelope(x); peaks = true), "env.png")  # Data output + peaks
notes = read_midi_file("song.mid").notes      # Vector{MidiNote}
savefig(plot(notes), "midi.png")              # MIDI piano roll
m = mcread("walk.tsv")
savefig(plot(m), "mocap.png")                 # mocap x-y trajectories
```

### Name collision note

Makie itself exports a low-level `plot` function. Miningsuite deliberately
imports only the drawing primitives it needs, so within a script that does
`using Miningsuite` (and nothing else) `plot` is unambiguous and refers to
this dispatcher. If you also load `Makie`/`CairoMakie` in the same scope,
qualify the name (`Miningsuite.plot(x)`) or `using` only one of the two.

## Generic figures

### `plot_curve(xdata, ydata; title, xlabel, ylabel, size)`

A single line plot. The workhorse for time series.

```julia
fig = plot_curve(t, v; title = "Spectral flux")   # v, t = flux(x)
fig = plot(v, t; title = "Spectral flux")         # same via plot()
```

### `plot_heatmap(Z; x, y, title, xlabel, ylabel, colormap, cmin, cmax, cbar_label, size)`

A 2-D matrix as a heatmap with a colourbar (default `:viridis`). `x`/`y`
give axis coordinates (defaulting to `1:size(Z,2)` / `1:size(Z,1)`);
`cmin`/`cmax` fix the colour range; `cbar_label` labels the colourbar.

### `plot_data(d::Data; peaks, size)`

Renders a [`Data`](api.md#data) object: its `ydata` (vector or matrix) as a
curve or heatmap, with optional peak markers when `peaks = true`. Peak
markers sit on the curve at each peak's original (un-normalised)
amplitude, not on the normalised peak scale.

## Audio figures

### `plot_signal(x::Signal; title, rms, fsize, fhop, size)`

Waveform display (the `sig.Signal.display` view). With `rms = true` an RMS
envelope (computed over `fsize`/`fhop` frames) is overlaid in red.

### `plot_spectrogram(x::Signal; fsize, fhop, log, fmax, dbfloor, colormap, size)`

Short-time Fourier magnitude spectrogram (the `surfplot` view).
`log = true` renders 20·log10(magnitude) with the colour scale floored
`dbfloor` dB below the maximum (default 80); `fmax` caps the displayed
frequency; `colormap` defaults to `:viridis`.

### `plot_spectrum(x::Signal; min, max, logy, logf, size)`

Single-frame magnitude spectrum over the frequency band `[min, max]`.

### `plot_envelope(x::Signal; method, hilb, contrast, threshold, size)`

Amplitude envelope with detected peaks marked by vertical lines. Markers
sit on the curve at each peak's actual envelope amplitude (the original,
un-normalised value), not on the normalised peak scale.

### `plot_onsets(x::Signal; fsize, fhop, contrast, threshold, size)`

Spectral-flux onset curve with the detected onsets drawn as vertical lines
(the `onsets` display). Markers sit on the curve at each onset's actual
flux amplitude (the original, un-normalised value), not on the
normalised peak scale.

## Music figures

### `plot_mfcc(C::AbstractMatrix; log, rank, colormap, size)`

MFCC coefficient heatmap (rows = coefficients, columns = frames). `rank`
selects which rows to show (default C0–C12). A single-column `C`
(`mfcc(x)` with the default `frame = 0`) is drawn as a coefficient bar
chart, matching the MATLAB `mfcc` display for the unframed case.

### `plot_chromagram(x::Signal; fsize, fhop, colormap, size)`

Time-varying chromagram as a 12-pitch-class heatmap.

### `plot_chromagram(C, t = nothing; colormap, size)`

A time-resolved chromagram matrix (`C[pitchclass, frame]`) as a heatmap
with the pitch-class names on the y-axis.

### `plot_chromagram(ch::AbstractVector, times = nothing; size)`

A single 12-element chroma vector as a bar chart (pitch classes C..B).

### `plot_keystrength(x::Signal; fsize, fhop, colormap, size)`

Per-frame key strength: two stacked heatmaps (major keys on top, minor
below) showing how the 24-key strength evolves over time. Correlations are
plotted on a fixed (−1, 1) colour range so the two panels are comparable.

### `plot_key(x::Signal; size)`

24-key strength bar chart with the estimated key highlighted (the `key`
display).

### `plot_keysom(Z; colormap, size)`

KeySOM 24×36 activation matrix as a heatmap (the `mus.KeySOM.display`
view), rows = 24 keys, columns = 36 SOM neurons.

### `plot_pianoroll(M; size)`

Piano-roll of a binary note matrix `M[n, t]` (note `n-1` sounds at time
`t`): black keys dark, white keys light, sounding notes blue.

### `plot_midi(notes; size, tmax)`

Piano-roll view of a `MidiNote` vector, with a black/white keyboard
backdrop.

## Sequence / pattern figures

### `plot_events(ev; size)`

Event / pattern track display (the MATLAB `seq`/`pat` `display` view). A
`Vector{SeqEvent}` is drawn as a panel per numeric parameter (event number
vs value); a matrix is drawn as one curve per column (the generic view
MATLAB uses for pattern data). The figure is sized automatically from the
number of panels; pass `size` to override.

```julia
fig = plot_events(evs)            # evs::Vector{SeqEvent}
fig = plot_events(pattern_matrix) # one curve per column
```

## Phy / motion figures

### `plot_point(p::Point; m, size)`

3-plane (x–y, x–z, y–z) trajectory of marker `m` (the `phy.Point.display`
view), start/end points marked.

### `plot_segment(s::Segment; size)`

Per-marker 2-D trajectories (the `phy.Segment.display` view).

### `plot_mocap(m::Mocap; size, markers)`

x–y trajectories of the selected markers (the `phy.Mocap.display` view).

### `plot_motionflux(mf; size)`

Motion-flux time series as a line plot with detected motion peaks marked by
vertical lines.
