# Getting started

## Performance Highlights

Miningsuite.jl is **significantly faster** than the MATLAB original, especially after Dec 2026 optimization campaign:

- **182 of 182 benchmark cells in Julia's favour** vs MATLAB R2026a (181 head-to-head, max ratio 0.61×, plus the 153 s `roughness` cell where MATLAB OOMs)
- **1 s-input micro-benchmarks (warm)**: `novelty()` ≈ 53× faster than MATLAB (≈ 2.7× vs the pre-campaign code), `peaks()` ≈ 1.3× vs the pre-campaign code
- **5.7× faster** on the 153 s reference pipeline from scratch (**11.6×** chained)
- **≈ 2.7× less allocated** per `novelty()` call (109 KB → 41 KB, 1 s input, warm)
- **Real-time capable** — `novelty()` runs in ≈ 160 µs per second of audio

See [Benchmarks](benchmarks.md) and [Performance Report](https://github.com/martinarielhartmann/MiningSuite.jl/blob/master/MULTIFEATURE_OPTIMIZATION.md) for details.

## Installation

Miningsuite is a local (path) package. From a Julia project:

```julia
using Pkg
Pkg.add(path = "/path/to/miningsuite-jl/Miningsuite.jl")
```

Its runtime dependencies are `FFTW` (spectra), `WAV` (WAV I/O),
`mpg123_jll` (MP3 decoding — the same decoder family MATLAB's `mp3read` uses),
`libsndfile_jll` (AIFF/FLAC/OGG/… via libsndfile), and (for the visualization
layer) `CairoMakie` and `ColorTypes`. `Makie` itself is **not** a direct
dependency — only the headless `CairoMakie` backend is required, so plots work
in CI and on machines without a display.

## Quick tour

The API mirrors MATLAB MiningSuite: operators live in the `sig`, `aud`,
`mus`, `seq`, `pat`, `phy`, `vid`, and `abst` namespaces and take MATLAB
option names as keyword arguments.

Load a signal and compute the usual features:

```julia
using Miningsuite

x = sig.signal("chord.wav")       # -> Signal (data, sr)
sig.length(x)                     # duration (seconds)
sig.spectrum(x)                   # magnitude spectrum
sig.flux(x)                       # spectral flux (time series)
aud.events(x)                     # (onsets, curve, rate)
mus.chromagram(x)                 # 12×T chromagram
mus.key(x)                        # (key 1..24, clarity, strength)
aud.pitch(x)                      # (pitches, PeakResult — .pos are the times)
```

A few operators worth knowing, with MATLAB-style options:

```julia
# spectral shape (sig)
mel_spectrum(x; nbbands = 40)               # 40-band mel spectrogram
sig.centroid(x)                             # time centroid (default Input="Direct")
spectral_centroid(x)                        # spectral centroid (Hz)
sig.rolloff(x)                              # 85 % energy cutoff
sig.flatness(x)                             # spectral flatness

# auditory features (aud)
aud.mfcc(x)                                 # 13×T MFCC matrix
aud.flux(x; SubBand = "Manual")             # 10-band spectral flux
aud.brightness(x)                           # brightness
aud.roughness(x)                            # roughness
aud.tempo(x)                                # (tempo, times, rate)

# key & tonality (mus)
mus.keystrength(x)                          # 24-vector (12 major + 12 minor)
mus.keysom(x)                               # 24×36 SOM activation
mus.tonalcentroid(x)                        # tonal centroid
mus.majorness(x)                            # major/minor degree

# sequence & pattern (seq / pat)
sq = seq.sequence([1.0, 2.0, 3.0], [60, 64, 67])
seq.nnotes(sq)
root, sseq = pat.analyze([1, 2, 3, 1, 2, 3, 1, 2])

# MIDI (mus)
score = mus.score("song.mid")
nmat, _ = mus.midi2nmat("song.mid")
pianoroll = mus.pianoroll(nmat)

# MIRToolbox feature battery
mus.features(x; Stat = true)           # mirfeatures battery → statistics
emotion_pt(x)                          # 8-D emotion (miremotionPT)
metre(x)                               # metrical grid (mirmetre)
```

The full operator list for every namespace is in the
[API reference](api.md).

## What the operators see

All figures below are produced headlessly by the [`plot` entry point](visualization.md)
from the bundled `ragtime.wav` test signal (the key figure uses `chord.wav`).

| | |
|---|---|
| Waveform with RMS envelope: `plot(x; rms = true)` | Magnitude spectrogram: `plot(x, :spectrogram)` |
| ![](assets/signal.png) | ![](assets/spectrogram.png) |
| Spectral flux with onset markers: `plot(x, :onsets)` | MFCC (13 coefficients): `plot(mfcc(x))` |
| ![](assets/onsets.png) | ![](assets/mfcc.png) |
| Chromagram: `plot(x, :chromagram)` | Key estimate: `plot(x, :key)` |
| ![](assets/chromagram.png) | ![](assets/key.png) |

Keystrength over time, the KeySOM activation map, the full spectrum,
the IIR envelope, the piano roll of a MIDI file and a mocap recording are
documented with figures in the [Visualization](visualization.md) page.

## Signal I/O

```julia
x   = loadwav("chord.wav")        # WAV/MP3/AIFF/FLAC/OGG → mono Signal
x   = loadaudio("chord.wav")      # alias of loadwav
y   = loadaudio_raw("music.mp3")  # raw samples×channels (audioread layout)
sigsave("out.wav", x)             # write it back (WAV)
sigplay(x)                        # play (requires a sound device)
siglength(x)                      # number of samples
duration(x)                       # duration (seconds)
x.sr                              # sample rate (Hz)
```

Multi-channel files are mixed to mono by channel averaging (the MATLAB
`Mix = 1` default); `loadaudio_raw` gives the un-mixed
`samples × channels` matrix instead. MP3 files are read with the MATLAB
`mp3read` convention — the first 2257 samples (the decoder warm-up delay)
are dropped; `loadaudio_raw(path; delay = 0)` keeps them.

`Signal` is a plain struct holding `data::Vector{Float64}` and `sr::Int`, so it
is easy to interoperate with the rest of the Julia ecosystem.
