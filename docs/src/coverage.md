# Function & option coverage

Miningsuite.jl implements **every top-level function** of the MATLAB
MiningSuite base (all eight namespaces: `sig`, `aud`, `mus`, `seq`, `pat`,
`phy`, `vid`, `abst`), plus additions for Julia users (the `plot_*` layer,
`read_midi_file`, and a few convenience helpers).

The MATLAB framework exposes a very large *option* surface per operator
(38 options for `aud.tempo`, 29 for `aud.pitch`, 27 for `sig.spectrum`, …).
The Julia port implements the **core options** of each operator; the
specialized variants are omitted. A full per-operator comparison against
MATLAB R2026a is in `AUDIT.md` at the repository root.

## Coverage summary

| Operator | Julia options | MATLAB options | Status |
|---|---|---|---|
| `spectrum` / `stft` | all functional options: window, min, max, frame/frameSize/frameHop, res/minRes/length/zeroPad, octaveRatio, ConstantQ (CQT), normal/normalLength, prod/sum, log, dB, power, smooth/gauss/timeSmooth, phase | 27 | ✅ 23/27 — every functional option (858-combination suite); only the options that R2026a itself does not apply are unported |
| `aud_spectrum` | band, nbbands, fmin, fmax, db, log, power, mask, terhardt, fsize, fhop | 31 | ✅ 11/31 core + **21 test cases** (all parameter combinations validated; the remaining options are non-functional in R2026a) |
| `flux` / `aud_flux` | fsize, fhop, dist, inc, median, halfwave / + cutoff, sb, nch, order | 8 / 14 | ✅ 5/8 + Manual & Gammatone sub-bands (the remaining options are non-functional in R2026a) |
| `envelope` | method, hilb, tau, filter, decim, hwr, center, oplog, norm, diff, smooth, gauss, cutoff, down, up | 25 | ✅ 18/25 (incl. `cutoff`, `down`/`up` and all filter types) |
| `mus_autocor` | tmin, tmax, window, gener, coeff, reso | 9 | ✅ |
| `peaks` | total, contrast, threshold, order, valleys, nobegin, noend, interpol, normalize, reso, resofirst | 13 | ✅ |
| `cepstrum` | min, max, complex | 4 | ✅ |
| `simmatrix` | fsize, fhop, distance, K, view, half, dissimilar, simf | 8 | ✅ |
| `events` / `aud_events` | method, fsize, fhop, power, contrast, threshold, valleys, single | 12 / 14 | ✅ 8/12 + 6/14 — every functional option (the rest are non-functional in R2026a) |
| `novelty` | fsize, fhop, distance, K, simf, view, half, normal | 8 | ✅ |
| `crosscor` | maxt, scale, hwr | 3 | ✅ |
| `pitch` | fmin, fmax, contrast, threshold, gener | 29 | 🟡 5/29 core (R2026a-validated; the rest are method variants or non-functional in R2026a) |
| `tempo` (aud/mus) | mi, ma, enh, reso, contrast, threshold, fsize, fhop | 38 | 🟡 8/38 core (R2026a-validated; the rest are feature-extraction options) |
| `pulseclarity` (aud/mus) | Method, Filterbank, FilterbankType, Mu, HalfwaveDiff, Lambda, Smooth, Enhanced, Min/Max, + `Resonance` (mus) | 21 (+1) | ✅ full port (R2026a-validated `MaxAutocor` pipeline; only the non-functional `Model`/`Stratg`/peak-detection options remain locked to MATLAB defaults) |
| `mfcc` | nbbands, rank, frame, delta, radius, window | ~5 | ✅ |
| `brightness` / `roughness` | cutoff / meth, cthr, normal, omin | 1 / 4 | ✅ |
| `fluctuation` | fsize, fhop, MinRes, Max, Band | 5 | ✅ |
| `rhythmcomplexity` | Trim, TrimSec, ModRange, NbBands, FrameMs, Overlap, Details | — | ✅ Julia-only (no MATLAB counterpart; port of [rhythmic_complexity](https://github.com/martinarielhartmann/rhythmic_complexity), agrees with the original DSP.jl code to ~1e-8) |
| `features` (MIRToolbox `mirfeatures`) | Stat, Segment | — | ✅ 6-group battery (dynamics, fluctuation, rhythm, spectral, timbre, tonal); `Stat` curve statistics and per-`Segment` trees; the `mirfluctuation` curve (incl. the `Power2` zero-padding) verified against MATLAB R2026a |
| novelty curves (`lowenergy`, `fdw`, `regularity`, `beatspectrum`, `harmonicity`, `inharmonicity`, `mir_onsets`, `stat_curve`) | per operator (fsize/fhop, method/order, min/max, strategy/method/frame/fbank/contrast/threshold/…) | — | ✅ mirt novelty operators (the ported subset of the MATLAB `mirlowenergy`/`mirfdw`/…/`mironsets`/`mirstat` option surface) |
| `emotion_pt` (MIRToolbox `miremotionPT`) | — | — | ✅ 8-D emotion model; model constants transcribed bit-exact from `miremotionPTmodels.mat` (17 significant digits); a deterministic prediction pinned to the MATLAB R2026a `miremotionPT` output on `ragtime.wav` (≤ 2 ulp) |
| ML (`kmeans_fit`/`cluster_fit`, `gmm_init`/`gmm_fit`, `classify_fit`, `predict`, `query`, `dist_matrix`, `emd`) | per operator (K, kind, ng, covar, …) | — | ✅ KMeans, Gmm (full/diag/spherical/indep), k-NN + GMM classification, nearest-prototype query, Earth Mover's Distance |
| `metre` / `metroid` (MIRToolbox `mirmetre`/`mirmetroid`) | FrameSize, FrameHop, Min, Max / Gate, Combine | — | ✅ |
| `chromagram` | wrap, origin, res, wth, fmin, fmax, thr, center, transpose, triangle, normal | 12 | ✅ |
| `keystrength` / `key` / `keysom` | wth, triangle, transpose / contrast, wth, triangle / wth, triangle, transpose | 3 / 4 / 3 | ✅ |
| `mus_spectrum` | min, max, res, cent, collapsed, reso, normal, window | ~8 | ✅ |
| `hcdf` / `majorness` / `tonalcentroid` | fsize, fhop / strategy / — | — | ✅ |
| `mus_pitch` (Sequence) | inter, sampling | 2 | ✅ |
| `mus_tempo` (Sequence) | method (Signal/Pattern via `mus.tempo`) | 1 (method) | ✅ |
| shape stats (centroid, rolloff, spread, flatness, rms, entropy, kurtosis, skewness) | see API | 0–2 | ✅ |
| `filterbank` / `aud_filterbank` | type, bands / nch, filtertype, lowF, presel, ch, order | 6 | ✅ |

🟡 = core options only; ✅ = fully covered.

## Most significant missing options

1. `sig.spectrum`: the unported options (`AlongBands`, `Collapsed`,
   `Rapid` — plus `Enhanced`, which R2026a does not even declare for
   `sig.spectrum`) are **non-functional in MATLAB R2026a as well** — every
   functional option (incl. `Res`/`Length`/`ZeroPad`, `OctaveRatio`, CQT,
   `log`/`dB`/`Power`, the smoothing family and `Phase`) is ported and
   validated (858 option combinations, see [Validation](validation.md)).
2. `aud.tempo`: feature-extraction options only (`Filterbank`, `Diff`,
   `Median`, …) — the core pipeline, the `Min`/`Max`/`Enhanced`/
   `Threshold`/`Contrast` options, the `Resonance` semantics (`mus.tempo`
   applies it, `aud.tempo` accepts-but-ignores it as MATLAB does) and the
   empty/no-peak behavior are verified against R2026a (chord + ragtime,
   including full autocorrelation curves).
3. `aud.pitch`: method variants (`Autocor`, `Tolonen`, `Track`, `Stable`,
   `Multi`/`Mono`, `Reso`).
4. `aud.pulseclarity` / `mus.pulseclarity`: now a full, R2026a-validated port
   of the `MaxAutocor` pipeline (`Method` Spectro/Filter, filterbanks, `Mu` /
   `HalfwaveDiff` / `Lambda` / `Smooth`, `Enhanced`, `Min`/`Max`, and
   `Resonance` for `mus.pulseclarity`); only the non-functional `Model` /
   `Stratg` / peak-detection options remain locked to MATLAB defaults.
5. `sig.flux`: `BackSmooth`, `Gaps`, `Complex` (non-functional in R2026a;
   `Dist`, `Median` and `Halfwave` are ported). `aud.flux`: `SubBand` methods
   other than `Manual` / `Gammatone` (non-functional in R2026a).
6. `sig.events` / `aud.events`: envelope control (`envmethod`, `filter`,
   `tau`, `cutoff`, `hilb`, `presilence`, `postsilence`).

## Recent improvements

**MIRToolbox feature battery (Dec 2026):** the `mirt` (MIRToolbox) feature
pipeline was ported as the `mus.features` / `features` battery (mirfeatures),
the 8-D emotion model `emotion_pt` (miremotionPT: Box-Cox + MLR on the
65-feature `Stat` vector), the novelty-curve operators (`lowenergy`, `fdw`,
`regularity`, `beatspectrum`, `harmonicity`, `inharmonicity`, `mir_onsets`,
`stat_curve`), the machine-learning primitives (K-means, GMM, k-NN /
GMM classification, EMD), and the metre analysis (`metre`, `metroid`).
The uncalibrated 2009 Eerola emotion model (MATLAB `miremotion`) is
intentionally not ported — `mus.emotion` maps to `emotion_pt` instead.

**`aud.spectrum` test coverage (Dec 2026):** expanded from 16 to 21 test cases
(+31%), now covering critical multi-feature parameter combinations:
• Mask + Terhardt combinations (single-frame and framed)
• Power spectrum variants with Mask and Terhardt in Mel band

All new cases validated against MATLAB R2026a with < 1e-9 precision
(see [Validation](validation.md) for the full 171-case suite).

## IIR / filter-design infrastructure (not MATLAB operators)

Several validated operators build on a faithful MATLAB-compatible IIR stack
added by the port: `butter_ba` / `butter_zpk` (R2026a `butter` semantics,
including the `fs` variant), `ellip` / `ellipap2` / `ellipdeg`, `zp2sos`,
`df2t_filter` / `df2tsos_filter`, and the zero-phase `filtfilt` /
`filtfilt_ziconst` family (used by `sig.envelope`'s IIR path, by
`sig.filterbank_iir` and by the `aud` chain). These are validated in the
aud-chain test set (≤ 4.7e-14) and the `filtfilt` test set (≤ 5e-10).
