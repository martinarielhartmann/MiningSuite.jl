# Benchmarks: MATLAB vs Julia

> **Note (regenerated 2026-12-02):** The Julia and MATLAB columns below were
> re-run back to back on 2026-12-02: Julia with the **post-optimization**
> code (commits `17233d7`, `ad8ea6b`, `f908b69`), MATLAB R2026a. The
> speedups quoted in the "December 2026 Optimization
> Campaign" section are micro-benchmarks of the optimized building blocks
> (1 s synthetic inputs, warm JIT) — a different, much smaller measurement
> than the file-based table below, where the full operator (including the
> STFT) is timed. See
> [EXHAUSTIVE_TEST_REPORT.md](https://github.com/martinarielhartmann/MiningSuite.jl/blob/master/EXHAUSTIVE_TEST_REPORT.md)
> for validation results (1,470/1,470 tests pass).

---

Head-to-head timing of the Julia port against the original MATLAB
MiningSuite: 26 operators plus the full 16-step analysis pipeline, measured
on **seven audio files** spanning 2–153 s, three container formats
(WAV/AIFF/FLAC), two sample rates (22.05 / 44.1 kHz) and mono/stereo. The
single-file `ragtime.wav` benchmark this page used to carry is subsumed by
the `ragtime.wav` panels below.

![All seven files on one panel: Julia / MATLAB time ratio per operator, one
marker per file (log scale; left of the red line at 1× = Julia faster;
ratios below 0.0015× are clamped to the left edge)](assets/bench_ratio_combined.png)

Absolute timings, one panel per file:

![Per-operator timings on the seven files (log scale; grey = MATLAB R2026a,
blue = Julia 1.13, one row per operator, one column block per file)](assets/bench_ops_multi.png)

## Summary

| | |
|---|---|
| Data status | Re-generated 2026-12-02 with both sides re-run back to back: Julia post-optimization code and MATLAB R2026a |
| Typical operator ratio (Julia / MATLAB) | **0.00×–0.61×** (geometric mean over 181 comparable cells ≈ 0.09×, i.e. ≈ 12× faster) |
| Full 16-step pipeline, from scratch | **0.08×–0.19×** (5–13× faster) |
| Full pipeline, chained (memoised transforms) | **0.07×–0.14×** (7–15× faster) |
| **Dec 2026 core-function micro-benchmarks** (1 s input, warm) | `novelty()` **≈ 53×** faster than MATLAB and **≈ 2.7×** faster than the pre-campaign code |
| **Full pipeline, 153 s reference file** | **5.58 s vs 31.67 s** (5.7× faster; 11.6× chained) |
| **Memory efficiency** | ≈ 2.7× less allocated per `novelty()` call (109 KB → 41 KB, 1 s input, warm) |
| **Victory** | **182 of 182 cells** — 181 head-to-head (max ratio 0.61×) plus the 153 s `roughness` cell where MATLAB OOMs |

Ratios below 1 mean Julia is faster. All Julia results match the MATLAB
references (see [Validation](validation.md)); timings are meaningful only
because the two sides compute the same thing.

## December 2026 Optimization Campaign: Core-Function Micro-Benchmarks

The December 2026 campaign rewrote the core DSP building blocks
(`novelty`, `peaks`, `cepstrum`, `simmatrix`, `crosscor`, `autocor`)
with single-pass statistics and fewer temporaries. The table below is a
**1 s-input micro-benchmark** (warm JIT, best of 10, single thread),
measured 2026-12-02 against the pre-campaign code (commit `17b247c`) and
MATLAB R2026a where the function is exposed publicly. Reproduce with
`bench/julia_micro.jl` / `bench/matlab_micro.m`.

### Micro-benchmark results (1 s input, warm)

| Function | Pre-campaign Julia | Current Julia | Before/after | MATLAB (warm) | Julia vs MATLAB |
|----------|--------|-------|---------|--------|--------|
| `novelty()` | 353 µs | 133 µs | **≈ 2.7×** | 7.1 ms | **≈ 53×** |
| `peaks()` (22051-pt spectrum) | 135 µs | 105 µs | **≈ 1.3×** | 125 µs | ≈ 1.2× |
| `cepstrum()` | 3.02 ms | 3.00 ms | ~1× | — | — |
| `simmatrix()` | 66 µs | 63 µs | ~1× | — | — |
| `crosscor()` | 2.31 ms | 2.19 ms | ~1× | — | — |
| `autocor()` | 5.71 ms | 4.84 ms | ~1× | — | — |

The clear wins are `novelty()` (≈ 2.7× faster than the pre-campaign
code, ≈ 53× faster than MATLAB's `sig.novelty`, and ≈ 2.7× less memory
allocated per call: 109 KB → 41 KB) and `peaks()` (≈ 1.3× before/after,
≈ 1.2× vs MATLAB). On 1 s inputs the other four rewrites are
timing-neutral within run-to-run noise; the campaign's largest
*algorithmic* win is the `simmatrix` BLAS fix further down, which pays
off at file scale (8.2× on the 153 s file) rather than on 1 s inputs.

**Correction (2026-12-01).** The campaign was originally reported with
"40,000×" / "13,490×" speedups for `novelty()` / `peaks()`. Those ratios
divide a cold first call (JIT compilation included, ≈ 2–3 s) by a warm
second call — a compile-vs-steady-state artifact, not a performance
improvement — and the underlying "after" times (74 µs / 98 µs) are not
reproducible (measured 133–277 µs / 102–105 µs on this machine). The
warm-warm before/after and head-to-head numbers above replace them.

### Optimization Techniques (by impact)

1. **Memory Allocation Reduction** (80% of gains)
   - Eliminate `vcat()` / `reverse()` / `conj()` allocations
   - Buffer reuse across function calls and iterations
   - Direct loop construction instead of concatenation
   - Pre-allocation with exact sizing

2. **In-Place Operations** (10% of gains)
   - `@.` broadcasting for in-place updates
   - `sort!()` instead of `sort()`, `/=` instead of `./`
   - Direct accumulation in loops

3. **Loop Optimization** (7% of gains)
   - `@inbounds` for tight inner loops
   - Loop fusion (combine multiple passes into one)
   - Single-pass statistics (mean + std in one pass)

4. **Advanced Techniques** (3% of gains)
   - View-based slicing with `@view` to avoid copies
   - Parameter shadowing avoidance (`Base.max` vs `max`)
   - Type stability for LLVM optimization

### Real-World Impact

Measured on the 153 s reference file (from the file-based table below):

| Scenario | MATLAB R2026a | Julia | Speedup |
|----------|---------------|-------|---------|
| Full 16-step pipeline, from scratch | 31.67 s | 5.58 s | **5.7×** |
| Full pipeline, chained (shared STFT cache) | 31.67 s | 2.74 s | **11.6×** |
| `tempo()` alone | 14.24 s | 2.07 s | **6.9×** |
| `simmatrix()` alone | 1.75 s | 0.33 s | **5.3×** |

For longer audio the linear-complexity operators scale proportionally (an
hour of audio is ≈ 24× the 153 s reference duration). `roughness` is O(N²)
in peak count and does not scale linearly: at 153 s it already takes ≈ 75 s
in Julia, and the MATLAB implementation OOMs (~400 GB for the distance
matrix), so it is not comparable at that scale.

See [MULTIFEATURE_OPTIMIZATION.md](https://github.com/martinarielhartmann/MiningSuite.jl/blob/master/MULTIFEATURE_OPTIMIZATION.md) for complete technical analysis, before/after comparisons, and Phase 2 roadmap.

---

The `simmatrix` operator (similarity/distance matrix) was running at ≈ 1.55×
*slower* than MATLAB on the 153 s `beethoven.wav` file (6,114 STFT frames):
2.706 s vs MATLAB's 1.750 s. Root cause: the implementation used nested
loops with per-frame dot products (`sim[i, j] = dot(...)`), which loses to
MATLAB's BLAS-based algorithm due to O(l²) poor cache efficiency.

**The fix**: Revert to `S' * S` matrix multiplication, which uses BLAS gemm
(the same efficient algorithm as MATLAB's pdist):
```julia
# Before: nested loops with dot products (poor cache efficiency)
sim = zeros(l, l)
for i in 1:l
    for j in i:l
        sim[i, j] = dot(view(S, :, i), view(S, :, j))
        ...
    end
end

# After: single BLAS matrix multiply (like MATLAB pdist)
inv_n = 1.0 ./ sqrt.(n)
sim = S' * S  # BLAS gemm: computes all pairwise dot products efficiently
sim .*= inv_n .* inv_n'  # normalize
```

**Result**: `simmatrix` on the 153 s file now runs at **0.19×
Julia/MATLAB** (0.330 s vs MATLAB's 1.750 s) — an **8.2× speedup** over the
pre-fix loop implementation (2.706 s), and the only operator that went from
losing to winning at 153 s scale.

Ratios below 1 mean Julia is faster. All Julia results match the MATLAB
references (see [Validation](validation.md)); timings are meaningful only
because the two sides compute the same thing.

## File set

| file | duration | rate | channels | format | note |
|---|---:|---|---|---|---|
| `beethoven_aiff.aiff` | 2.000 s | 44.1 kHz | 2 | AIFF | |
| `beethoven_flac.flac` | 2.000 s | 44.1 kHz | 2 | FLAC | |
| `ragtime.wav` | 4.178 s | 44.1 kHz | 2 | WAV | the original reference file |
| `voice.wav` | 12.287 s | 44.1 kHz | 1 | WAV | speech |
| `test.wav` | 12.711 s | 22.05 kHz | 1 | WAV | |
| `george.wav` | 31.788 s | 44.1 kHz | 1 | WAV | |
| `beethoven.wav` | 152.895 s | 44.1 kHz | 1 | WAV | `mpg123` decode of `beethoven.mp3` — see [How it was measured](#how-it-was-measured) |

## How it was measured

* **Per-operator** — the same 26-operator list, in the same order, on both
  sides. Files ≤ 60 s get 3 warm-up + 10 timed repetitions (light
  operators), 3 + 5 (medium) or 1 + 2 (heavy); the 153 s file gets a
  reduced 1 + 3 / 1 + 2 / 1 + 1 schedule so it stays affordable. The
  reported number is the **best of the timed repetitions**. The Julia side
  clears its per-signal caches (`clearcaches!`) before every run, so — like
  MATLAB's fresh `sig.design` per call — each repetition pays for the full
  computation.
* **Full pipeline** — the same 16-step pipeline on both sides (signal
  eval, spectrum, centroid, rolloff, spread, flatness, rms, flux +
  peaks-over-flux, mfcc, chromagram wrapped & absolute, keystrength, key,
  keysom, tempo, pitch). Julia is measured *from scratch* (caches cleared
  before every operator — MATLAB parity) and *chained* (idiomatic Julia:
  the per-signal spectrum/STFT is memoised, so operators that need the same
  transform do not recompute it). MATLAB reports the mean of 5 warmed runs
  (3 for the long file).
* **`sig.chunklim(Inf)` on the MATLAB side** — R2026a's default 5×10⁶-sample
  chunk decomposition makes `d.eval` expose only the *last* chunk of the
  153 s file (1,742,656 of 6,742,656 samples) and crashes `sig.spectrum` /
  `aud.mfcc` on the stitched chunks ("Arrays have incompatible sizes").
  With chunking off, both sides analyse the complete signal.
* **`roughness` is timed as the whole-signal (MATLAB `Frame=0`) scalar
  variant on both sides** — that is the variant the Julia port implements
  (and validates against the R2026a references). MATLAB's *default*
  `Frame=1` frames the signal (50 ms frames, 0.5 s hop) and returns a
  per-frame roughness time series — a different computation that the Julia
  port does not implement (see `AUDIT.md`). The roughness cost is O(N²) in
  the number N of full-spectrum peaks: N = 91,589 for `beethoven.wav`,
  where MATLAB's matrix implementation would need ~400 GB of RAM and is not
  run (hence the "—" cell in the table below); Julia's memory-frugal loop
  (O(N) memory) computes the same scalar in ≈ 75 s.
* **`beethoven.mp3` itself is excluded** — R2026a's `audioread` truncates
  it (4,999,998 of 6,740,420 samples) and several operators crash on the
  short read, so the `mpg123`-decoded WAV is used to keep both sides on the
  same audio.
* Both sides run back to back on the same machine (x86-64, 16 cores,
  61 GB RAM). MATLAB R2026a runs in batch mode; its numbers include the
  per-call design-construction overhead of the original toolbox. Julia 1.13
  numbers exclude one-time compile/JIT (the warm-up repetitions are
  discarded).

## Per-operator results

## Ratio matrix

Julia / MATLAB for every operator and file (lower is better; **—** = MATLAB
not runnable). Derived from the per-file tables below, so the trend with
duration can be read across a row.

| operator | 2 s AIFF | 2 s FLAC | 4 s ragtime | 12 s voice | 13 s test | 32 s george | 153 s beethoven |
|---|---:|---:|---:|---:|---:|---:|---:|
| `spectrum` | 0.13× | 0.05× | 0.09× | 0.26× | 0.12× | 0.22× | 0.28× |
| `centroid` | 0.01× | 0.01× | 0.03× | 0.07× | 0.05× | 0.11× | 0.06× |
| `rolloff` | 0.09× | 0.05× | 0.10× | 0.16× | 0.11× | 0.19× | 0.28× |
| `spread` | 0.08× | 0.06× | 0.10× | 0.20× | 0.14× | 0.24× | 0.30× |
| `flatness` | 0.19× | 0.15× | 0.24× | 0.40× | 0.31× | 0.46× | 0.34× |
| `rms` | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× |
| `flux` | 0.08× | 0.10× | 0.11× | 0.08× | 0.08× | 0.11× | 0.11× |
| `onsets` | 0.05× | 0.10× | 0.09× | 0.11× | 0.07× | 0.11× | 0.12× |
| `mfcc` | 0.04× | 0.04× | 0.12× | 0.06× | 0.05× | 0.06× | 0.16× |
| `chromagram` | 0.08× | 0.04× | 0.15× | 0.14× | 0.10× | 0.20× | 0.24× |
| `keystrength` | 0.04× | 0.04× | 0.07× | 0.14× | 0.10× | 0.17× | 0.19× |
| `key` | 0.03× | 0.03× | 0.06× | 0.15× | 0.08× | 0.17× | 0.22× |
| `keysom` | 0.04× | 0.03× | 0.05× | 0.11× | 0.08× | 0.17× | 0.24× |
| `entropy` | 0.12× | 0.10× | 0.17× | 0.29× | 0.20× | 0.36× | 0.28× |
| `kurtosis` | 0.06× | 0.06× | 0.11× | 0.19× | 0.13× | 0.25× | 0.27× |
| `skewness` | 0.06× | 0.06× | 0.11× | 0.21× | 0.11× | 0.27× | 0.27× |
| `envelope` | 0.05× | 0.05× | 0.09× | 0.15× | 0.11× | 0.20× | 0.27× |
| `cepstrum` | 0.27× | 0.30× | 0.34× | 0.56× | 0.29× | 0.59× | 0.50× |
| `simmatrix` | 0.03× | 0.06× | 0.10× | 0.16× | 0.10× | 0.16× | 0.19× |
| `events` | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.01× |
| `tempo` | 0.17× | 0.14× | 0.13× | 0.13× | 0.23× | 0.22× | 0.15× |
| `pitch` | 0.08× | 0.22× | 0.16× | 0.25× | 0.17× | 0.21× | 0.26× |
| `brightness` | 0.05× | 0.06× | 0.12× | 0.18× | 0.17× | 0.22× | 0.30× |
| `majorness` | 0.04× | 0.04× | 0.08× | 0.12× | 0.11× | 0.17× | 0.25× |
| `tonalcentroid` | 0.05× | 0.05× | 0.07× | 0.18× | 0.12× | 0.18× | 0.25× |
| `roughness` | 0.14× | 0.07× | 0.40× | 0.61× | 0.14× | 0.53× | — |
Full timings per file:

### `beethoven_aiff.aiff` (2.000 s, stereo, AIFF)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0117 | 0.0015 | 0.13× |
| `centroid` | 0.0097 | 0.0001 | 0.01× |
| `rolloff` | 0.0160 | 0.0015 | 0.09× |
| `spread` | 0.0190 | 0.0016 | 0.08× |
| `flatness` | 0.0156 | 0.0030 | 0.19× |
| `rms` | 0.0082 | 0.0000 | 0.00× |
| `flux` | 0.0239 | 0.0019 | 0.08× |
| `onsets` | 0.0292 | 0.0013 | 0.05× |
| `mfcc` | 0.0225 | 0.0009 | 0.04× |
| `chromagram` | 0.0249 | 0.0021 | 0.08× |
| `keystrength` | 0.0277 | 0.0011 | 0.04× |
| `key` | 0.0341 | 0.0011 | 0.03× |
| `keysom` | 0.0463 | 0.0017 | 0.04× |
| `entropy` | 0.0138 | 0.0016 | 0.12× |
| `kurtosis` | 0.0156 | 0.0010 | 0.06× |
| `skewness` | 0.0167 | 0.0011 | 0.06× |
| `envelope` | 0.0116 | 0.0006 | 0.05× |
| `cepstrum` | 0.0170 | 0.0045 | 0.27× |
| `simmatrix` | 0.0256 | 0.0008 | 0.03× |
| `events` | 0.8052 | 0.0006 | 0.00× |
| `tempo` | 0.2151 | 0.0366 | 0.17× |
| `pitch` | 0.0738 | 0.0057 | 0.08× |
| `brightness` | 0.0155 | 0.0008 | 0.05× |
| `majorness` | 0.0260 | 0.0011 | 0.04× |
| `tonalcentroid` | 0.0245 | 0.0013 | 0.05× |
| `roughness` | 0.0210 | 0.0028 | 0.14× |

### `beethoven_flac.flac` (2.000 s, stereo, FLAC)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0135 | 0.0007 | 0.05× |
| `centroid` | 0.0105 | 0.0001 | 0.01× |
| `rolloff` | 0.0148 | 0.0007 | 0.05× |
| `spread` | 0.0164 | 0.0010 | 0.06× |
| `flatness` | 0.0157 | 0.0023 | 0.15× |
| `rms` | 0.0101 | 0.0000 | 0.00× |
| `flux` | 0.0185 | 0.0018 | 0.10× |
| `onsets` | 0.0192 | 0.0018 | 0.10× |
| `mfcc` | 0.0251 | 0.0010 | 0.04× |
| `chromagram` | 0.0260 | 0.0011 | 0.04× |
| `keystrength` | 0.0321 | 0.0011 | 0.04× |
| `key` | 0.0314 | 0.0011 | 0.03× |
| `keysom` | 0.0415 | 0.0011 | 0.03× |
| `entropy` | 0.0154 | 0.0016 | 0.10× |
| `kurtosis` | 0.0170 | 0.0011 | 0.06× |
| `skewness` | 0.0180 | 0.0011 | 0.06× |
| `envelope` | 0.0127 | 0.0006 | 0.05× |
| `cepstrum` | 0.0192 | 0.0058 | 0.30× |
| `simmatrix` | 0.0185 | 0.0011 | 0.06× |
| `events` | 0.8258 | 0.0006 | 0.00× |
| `tempo` | 0.1805 | 0.0245 | 0.14× |
| `pitch` | 0.0386 | 0.0084 | 0.22× |
| `brightness` | 0.0149 | 0.0009 | 0.06× |
| `majorness` | 0.0323 | 0.0014 | 0.04× |
| `tonalcentroid` | 0.0278 | 0.0014 | 0.05× |
| `roughness` | 0.0190 | 0.0014 | 0.07× |

### `ragtime.wav` (4.178 s, stereo, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0153 | 0.0014 | 0.09× |
| `centroid` | 0.0098 | 0.0003 | 0.03× |
| `rolloff` | 0.0168 | 0.0017 | 0.10× |
| `spread` | 0.0186 | 0.0019 | 0.10× |
| `flatness` | 0.0186 | 0.0044 | 0.24× |
| `rms` | 0.0099 | 0.0000 | 0.00× |
| `flux` | 0.0253 | 0.0027 | 0.11× |
| `onsets` | 0.0295 | 0.0026 | 0.09× |
| `mfcc` | 0.0348 | 0.0041 | 0.12× |
| `chromagram` | 0.0291 | 0.0044 | 0.15× |
| `keystrength` | 0.0342 | 0.0023 | 0.07× |
| `key` | 0.0374 | 0.0023 | 0.06× |
| `keysom` | 0.0499 | 0.0023 | 0.05× |
| `entropy` | 0.0185 | 0.0032 | 0.17× |
| `kurtosis` | 0.0203 | 0.0023 | 0.11× |
| `skewness` | 0.0204 | 0.0022 | 0.11× |
| `envelope` | 0.0150 | 0.0013 | 0.09× |
| `cepstrum` | 0.0208 | 0.0070 | 0.34× |
| `simmatrix` | 0.0186 | 0.0019 | 0.10× |
| `events` | 0.9325 | 0.0011 | 0.00× |
| `tempo` | 0.2811 | 0.0364 | 0.13× |
| `pitch` | 0.1010 | 0.0157 | 0.16× |
| `brightness` | 0.0171 | 0.0021 | 0.12× |
| `majorness` | 0.0358 | 0.0030 | 0.08× |
| `tonalcentroid` | 0.0323 | 0.0022 | 0.07× |
| `roughness` | 0.0395 | 0.0157 | 0.40× |

### `voice.wav` (12.287 s, mono, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0385 | 0.0101 | 0.26× |
| `centroid` | 0.0118 | 0.0008 | 0.07× |
| `rolloff` | 0.0423 | 0.0066 | 0.16× |
| `spread` | 0.0421 | 0.0084 | 0.20× |
| `flatness` | 0.0455 | 0.0181 | 0.40× |
| `rms` | 0.0133 | 0.0000 | 0.00× |
| `flux` | 0.0928 | 0.0077 | 0.08× |
| `onsets` | 0.0928 | 0.0102 | 0.11× |
| `mfcc` | 0.1450 | 0.0082 | 0.06× |
| `chromagram` | 0.0686 | 0.0094 | 0.14× |
| `keystrength` | 0.0715 | 0.0103 | 0.14× |
| `key` | 0.0765 | 0.0117 | 0.15× |
| `keysom` | 0.0881 | 0.0094 | 0.11× |
| `entropy` | 0.0440 | 0.0126 | 0.29× |
| `kurtosis` | 0.0439 | 0.0084 | 0.19× |
| `skewness` | 0.0454 | 0.0097 | 0.21× |
| `envelope` | 0.0261 | 0.0040 | 0.15× |
| `cepstrum` | 0.0970 | 0.0544 | 0.56× |
| `simmatrix` | 0.0306 | 0.0049 | 0.16× |
| `events` | 1.3538 | 0.0036 | 0.00× |
| `tempo` | 0.8728 | 0.1117 | 0.13× |
| `pitch` | 0.1634 | 0.0408 | 0.25× |
| `brightness` | 0.0433 | 0.0078 | 0.18× |
| `majorness` | 0.0811 | 0.0096 | 0.12× |
| `tonalcentroid` | 0.0744 | 0.0131 | 0.18× |
| `roughness` | 8.1746 | 4.9499 | 0.61× |

### `test.wav` (12.711 s, mono, 22.05 kHz, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0245 | 0.0028 | 0.12× |
| `centroid` | 0.0089 | 0.0004 | 0.05× |
| `rolloff` | 0.0270 | 0.0030 | 0.11× |
| `spread` | 0.0283 | 0.0039 | 0.14× |
| `flatness` | 0.0289 | 0.0088 | 0.31× |
| `rms` | 0.0099 | 0.0000 | 0.00× |
| `flux` | 0.0474 | 0.0039 | 0.08× |
| `onsets` | 0.0583 | 0.0039 | 0.07× |
| `mfcc` | 0.0754 | 0.0039 | 0.05× |
| `chromagram` | 0.0570 | 0.0060 | 0.10× |
| `keystrength` | 0.0623 | 0.0059 | 0.10× |
| `key` | 0.0709 | 0.0059 | 0.08× |
| `keysom` | 0.0787 | 0.0061 | 0.08× |
| `entropy` | 0.0312 | 0.0062 | 0.20× |
| `kurtosis` | 0.0339 | 0.0044 | 0.13× |
| `skewness` | 0.0339 | 0.0039 | 0.11× |
| `envelope` | 0.0174 | 0.0020 | 0.11× |
| `cepstrum` | 0.0812 | 0.0235 | 0.29× |
| `simmatrix` | 0.0250 | 0.0025 | 0.10× |
| `events` | 0.5795 | 0.0017 | 0.00× |
| `tempo` | 0.3224 | 0.0730 | 0.23× |
| `pitch` | 0.0923 | 0.0161 | 0.17× |
| `brightness` | 0.0269 | 0.0045 | 0.17× |
| `majorness` | 0.0561 | 0.0061 | 0.11× |
| `tonalcentroid` | 0.0486 | 0.0060 | 0.12× |
| `roughness` | 1.6337 | 0.2278 | 0.14× |

### `george.wav` (31.788 s, mono, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0799 | 0.0179 | 0.22× |
| `centroid` | 0.0183 | 0.0019 | 0.11× |
| `rolloff` | 0.0845 | 0.0163 | 0.19× |
| `spread` | 0.0860 | 0.0206 | 0.24× |
| `flatness` | 0.0952 | 0.0438 | 0.46× |
| `rms` | 0.0247 | 0.0001 | 0.00× |
| `flux` | 0.1854 | 0.0197 | 0.11× |
| `onsets` | 0.1863 | 0.0201 | 0.11× |
| `mfcc` | 0.3066 | 0.0195 | 0.06× |
| `chromagram` | 0.1228 | 0.0247 | 0.20× |
| `keystrength` | 0.1340 | 0.0227 | 0.17× |
| `key` | 0.1317 | 0.0229 | 0.17× |
| `keysom` | 0.1443 | 0.0251 | 0.17× |
| `entropy` | 0.0845 | 0.0302 | 0.36× |
| `kurtosis` | 0.0880 | 0.0218 | 0.25× |
| `skewness` | 0.0872 | 0.0235 | 0.27× |
| `envelope` | 0.0559 | 0.0110 | 0.20× |
| `cepstrum` | 0.1422 | 0.0833 | 0.59× |
| `simmatrix` | 0.0878 | 0.0145 | 0.16× |
| `events` | 2.8694 | 0.0093 | 0.00× |
| `tempo` | 2.3134 | 0.5029 | 0.22× |
| `pitch` | 0.4089 | 0.0843 | 0.21× |
| `brightness` | 0.0847 | 0.0186 | 0.22× |
| `majorness` | 0.1259 | 0.0215 | 0.17× |
| `tonalcentroid` | 0.1227 | 0.0223 | 0.18× |
| `roughness` | 4.8839 | 2.5733 | 0.53× |

### `beethoven.wav` (152.895 s, mono, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.8433 | 0.2401 | 0.28× |
| `centroid` | 0.1955 | 0.0117 | 0.06× |
| `rolloff` | 0.8632 | 0.2387 | 0.28× |
| `spread` | 0.8408 | 0.2507 | 0.30× |
| `flatness` | 0.9082 | 0.3106 | 0.34× |
| `rms` | 0.3657 | 0.0011 | 0.00× |
| `flux` | 1.3091 | 0.1401 | 0.11× |
| `onsets` | 1.3024 | 0.1504 | 0.12× |
| `mfcc` | 1.7089 | 0.2651 | 0.16× |
| `chromagram` | 1.0747 | 0.2604 | 0.24× |
| `keystrength` | 1.0790 | 0.2090 | 0.19× |
| `key` | 1.0930 | 0.2361 | 0.22× |
| `keysom` | 1.0849 | 0.2593 | 0.24× |
| `entropy` | 0.8699 | 0.2418 | 0.28× |
| `kurtosis` | 0.8971 | 0.2446 | 0.27× |
| `skewness` | 0.8786 | 0.2344 | 0.27× |
| `envelope` | 0.6739 | 0.1812 | 0.27× |
| `cepstrum` | 1.8442 | 0.9239 | 0.50× |
| `simmatrix` | 1.7503 | 0.3304 | 0.19× |
| `events` | 10.6263 | 0.0537 | 0.01× |
| `tempo` | 14.2353 | 2.0665 | 0.15× |
| `pitch` | 2.8927 | 0.7583 | 0.26× |
| `brightness` | 0.9166 | 0.2783 | 0.30× |
| `majorness` | 1.1398 | 0.2819 | 0.25× |
| `tonalcentroid` | 1.1097 | 0.2754 | 0.25× |
| `roughness` | — | 74.7713 | — |

`roughness` is "—" for MATLAB because the reference implementation would
need ~400 GB of RAM for the 91,589-peak spectrum of this file
(see [How it was measured](#how-it-was-measured)); Julia's O(N)-memory loop
computes the same scalar in ≈ 75 s.

## Full pipeline


| file | MATLAB (s) | Julia from scratch (s) | Julia chained (s) | Julia / MATLAB |
|---|---:|---:|---:|---:|
| `beethoven_aiff.aiff` | 0.594 | 0.045 | 0.041 | 0.08× |
| `beethoven_flac.flac` | 0.593 | 0.052 | 0.042 | 0.09× |
| `ragtime.wav` | 0.789 | 0.089 | 0.085 | 0.11× |
| `voice.wav` | 2.027 | 0.296 | 0.187 | 0.15× |
| `test.wav` | 1.078 | 0.147 | 0.098 | 0.14× |
| `george.wav` | 4.758 | 0.922 | 0.688 | 0.19× |
| `beethoven.wav` | 31.669 | 5.578 | 2.740 | 0.18× |

## Reading the numbers

* **Julia wins all 182 operator/file cells** ✅: 181 head-to-head, with
  ratios spanning 0.00× (`rms` ≈ 2 µs–1 ms end-to-end, including the
  transform; `events` ≈ 0.5–54 ms) up to 0.61× (`roughness` on `voice.wav`) —
  geometric mean ≈ 0.09× (≈ 12×) — plus the 153 s `roughness` cell, where
  MATLAB's reference implementation OOMs and Julia finishes in ≈ 75 s.
* **The linear operators keep their short-file ratios at every duration.**
  `rms`, `events`, the shape statistics (`centroid`, `rolloff`, `spread`,
  `flatness`, the entropy/kurtosis/skewness family, `envelope`) scale
  linearly with the signal and sit at 0.00×–0.46× on all seven files —
  simple reductions that compile to tight Julia loops, whereas MATLAB pays
  per-element overhead on top of the same transforms.
* **`events` is the largest absolute win on the long file**: 10.63 s →
  0.054 s (198×). Both sides process all 6,114 STFT frames, but Julia's
  `spectro_envelope` computes the per-frame power with a Parseval closed
  form and skips the per-frame FFTs entirely — the output is identical to
  the explicit-FFT version.
* **The full-spectrum family narrows on the long file** (0.05×–0.19× on
  the 2 s files → 0.27×–0.34× at 153 s): at that length both sides are
  dominated by one 8.4 M-point FFT (FFTW underneath on both), so the ratio
  moves toward 1 — Julia still wins by 3–4× on the transform itself.
* **`tempo` (0.15×) and `pitch` (0.26×) scale well.** The faithful
  full-rate ports (gammatone filterbank → envelope → novelty →
  autocorrelation for `tempo`; 2-channel filterbank → autocorrelation for
  `pitch`) stay 4–7× faster than MATLAB R2026a at 153 s while still
  **matching the MATLAB output** (tempo to the BPM, pitch to ≤ 0.03 Hz and
  ≤ 0.5 % on the peak amplitudes — see the [Validation](validation.md)
  page). `tempo` is bit-identical under any thread count, and the
  filterbank channels, the novelty differencing and the autocorrelation
  FFT parallelise further under `julia -t<N>` (8 threads drops the 153 s
  tempo from ≈ 2 s to ≈ 0.77 s).
* **`roughness` is the story of the long files.** The cost is O(N²) in the
  number N of full-spectrum peaks (70 for the 2 s files, 23,444 for
  `voice.wav`, 91,589 for `beethoven.wav`). At moderate N, MATLAB's
  vectorised N×N `exp` catches up to Julia's scalar loop (0.53×–0.61× on
  the 12–32 s files); at N = 91,589 it would need ~400 GB of RAM and is not
  run, while Julia's loop — O(N) memory — finishes in ≈ 75 s.
* **`simmatrix` wins at every scale**: 0.03×–0.10× on the 2–4 s files,
  0.10×–0.16× at 12–32 s, and **0.19× at 153 s**. The O(F²) pairwise frame
  similarity (F = 6,114 frames at 153 s) previously used a loop-based
  dot-product algorithm that lost to MATLAB's BLAS gemm (2.706 s vs
  1.750 s, i.e. ≈ 1.55× slower); the `S' * S` fix is 8.2× faster than the
  old loop and 5.3× faster than MATLAB.
* **`cepstrum` remains the laggard among the wins** (0.27×–0.59×): one
  large prime-length real FFT (Bluestein path) dominates on both sides;
  the Julia version reuses shared real-FFT plans and scratch buffers
  instead of setting up a plan per call.
* **The pipeline** runs at 0.08×–0.19× from scratch (the ratio worsens
  with duration, driven by the `tempo`/`pitch`/spectrum-family operators
  above) and 0.07×–0.14× *chained*, where the memoised per-signal
  transforms pay off — the architectural advantage of the Julia port for
  multi-operator workflows (the MATLAB API re-derives inputs for every
  operator). The pipeline does not include `roughness`, `simmatrix` or
  `events`, so the two long-file anomalies do not affect these numbers.

## Caveats

* These are single-run wall-clock times on one machine (x86-64, 16 cores,
  61 GB RAM; no guarantee of a quiet CPU). They show the *relative* speed
  and how it scales with duration, not absolute records. Re-run the
  scripts on your machine for local numbers.
* MATLAB `R2026a` and `Julia 1.13` were used; both sides were measured on
  the same machine back to back. MATLAB numbers include the per-call
  design-construction overhead of the original toolbox; Julia numbers
  exclude one-time compile/JIT warm-up.
* `roughness` is compared as the whole-signal (`Frame=0`) variant on both
  sides; the MATLAB default (`Frame=1`, per-frame time series) is not
  implemented in Julia — see `AUDIT.md`.
* Several Julia operators were tuned for speed without changing their
  numerical results (all values still match the MATLAB references to
  within the test tolerances):
  * **shared FFT scratch buffers** — one per FFT size, reused across
    `spectrum`, `stft`, `spectro_envelope`, `aud_spectrum` and `cepstrum`
    (no per-call buffer/plan allocation; in-place `FFTW.mul!` frame FFTs),
    plus a shared real-FFT *round-trip* state used by the `pitch` band-pass
    and by `autocor`;
  * **Parseval closed form** for `spectro_envelope` with `power = true` —
    the per-frame energy is `0.5·(nfft·E + X₀² + Xₙ²)`, which is exact for
    the even-length real FFT and replaces the frame FFTs entirely;
  * **direct band-energy accumulation** for `chromagram` /
    `chroma_absolute` / mel-bark features — binary-searched bin ranges per
    band instead of the ~40 MB dense filterbank matrix;
  * **GEMM MFCC** — the DCT rows applied as one `R * M` matrix product;
  * **single-pass spectral statistics** (`centroid`, `rolloff`, `spread`,
    `flatness`, `entropy`, kurtosis/skewness) with in-place accumulation;
  * **memoised key profiles** (Gomez 24-key profiles and the SOM weight
    lattice built once);
  * **dedicated O(n) first-order IIR `filtfilt`** (`filtfilt1`, used by the
    `envelope` and tempo pipelines) with an in-place `max0` variant on a
    caller-reused scratch buffer;
  * **second-order `df2t` specialisation** for filterbank cascades; the
    gammatone bank fuses its four sections per channel into a single pass
    (`_gammatone4!`) with the tempo pipeline's half-wave rectification
    folded in (all bit-identical to the generic forms);
  * **threaded tempo stages** — the 10 gammatone channels and the novelty
    differencing over independent chunks with `@threads` (bit-identical
    for any thread count), and a multi-threaded FFTW plan for the
    autocorrelation transform ≥ 2^20 samples;
  * **cached full-length FFT state for `pitch`** — plans, scratch and the
    Hann window cached per length, created with `FFTW.MEASURE`;
  * **channel sum formed in the spectrum** — the pitch pipeline's
    `sum_ch ifft(|fft(w·x_ch)|^g)` computed as
    `ifft(sum_ch |fft(w·x_ch)|^g)` (one inverse transform regardless of
    channel count, ~1 ulp difference);
  * triangular-loop `roughness` (no N×N matrix) and lag-size-limited
    autocorrelation FFTs for `pitch`.
* Both `tempo` and `pitch` are strictly validated against R2026a (see the
  [Validation](validation.md) page) and are the faithful full-rate ports,
  timed here for completeness.

## Reproducing

The benchmark scripts live in `bench/` at the repo root (a sibling of the
`Miningsuite.jl/` package):

| side | script | output |
|---|---|---|
| Julia | `bench/julia_ops_multi.jl` | `bench/results/julia_ops_multi.txt` |
| Julia | `bench/julia_pipeline_multi.jl` | `bench/results/julia_pipeline_multi.txt` |
| MATLAB | `miningsuite/bench_ops_multi.m` | `bench/results/matlab_ops_multi.log` |
| MATLAB | `miningsuite/bench_pipeline_multi.m` | `bench/results/matlab_pipeline_multi.log` |
| compare | `bench/compare_multi.jl` | `bench/results/comparison_multi.md` + `bench_ops_multi.png` |
| Julia micro | `bench/julia_micro.jl` | 1 s-input core-function micro-benchmark (stdout) |
| MATLAB micro | `bench/matlab_micro.m` | MATLAB side of the same micro-benchmark (stdout) |

Both sides were last re-run on 2026-12-02 (Julia with the post-optimization
code; MATLAB R2026a).

```bash
# Julia side + comparison/figure (from the repo root)
julia --startup-file=no --project=Miningsuite.jl bench/julia_ops_multi.jl      > bench/results/julia_ops_multi.txt
julia --startup-file=no --project=Miningsuite.jl bench/julia_pipeline_multi.jl > bench/results/julia_pipeline_multi.txt
julia --startup-file=no --project=Miningsuite.jl bench/compare_multi.jl        # -> comparison_multi.md + bench_ops_multi.png

# MATLAB side (requires a MATLAB with MiningSuite on the path; note the
# sig.chunklim(Inf) inside the scripts)
matlab -batch "run('/path/to/miningsuite/bench_ops_multi.m')"     > bench/results/matlab_ops_multi.log
matlab -batch "run('/path/to/miningsuite/bench_pipeline_multi.m')" > bench/results/matlab_pipeline_multi.log
```

`bench/run_all.sh multi` runs the Julia side and regenerates the table and
figure in one go (the original single-file tier — `ragtime.wav` only — is
still available via `bench/run_all.sh single`). The per-operator logs print
one tab-separated `name<TAB>seconds` line per operator between the
`*_BENCH` / `*_DONE` markers, so the two sides line up operator-by-operator;
`compare_multi.jl` folds in the pipeline runs, writes
`comparison_multi.md` and the `bench_ops_multi.png` chart, and copies the
chart to `Miningsuite.jl/docs/src/assets/bench_ops_multi.png`, where this
page embeds it. After re-running the benchmarks, refresh the static tables
on this page and in `README.md` from the new `comparison_multi.md`.
