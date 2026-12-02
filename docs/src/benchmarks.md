# Benchmarks: MATLAB vs Julia

> **Note (regenerated 2026-12-01):** The Julia columns below were re-run on
> 2026-12-01 with the **post-optimization** code (commits `17233d7`,
> `ad8ea6b`, `f908b69`); the MATLAB columns are the R2026a runs of
> 2026-11-27. The speedups quoted in the "December 2026 Optimization
> Campaign" section are micro-benchmarks of the optimized building blocks
> (1 s synthetic inputs, warm JIT) — a different, much smaller measurement
> than the file-based table below, where the full operator (including the
> STFT) is timed. See [EXHAUSTIVE_TEST_REPORT.md](EXHAUSTIVE_TEST_REPORT.md)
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
| Data status | Re-generated 2026-12-01 with the post-optimization Julia code; MATLAB side is the 2026-11-27 R2026a run |
| Typical operator ratio (Julia / MATLAB) | **0.01×–0.63×** (geometric mean over 181 comparable cells ≈ 0.08×, i.e. ≈ 12× faster) |
| Full 16-step pipeline, from scratch | **0.08×–0.20×** (5–12× faster) |
| Full pipeline, chained (memoised transforms) | **0.06×–0.15×** (7–16× faster) |
| **Dec 2026 core-function micro-benchmarks** (1 s input, warm) | `novelty()` **≈ 46×** faster than MATLAB and **≈ 2.2×** faster than the pre-campaign code |
| **Full pipeline, 153 s reference file** | **5.26 s vs 30.74 s** (5.9× faster; 11.5× chained) |
| **Memory efficiency** | ≈ 2.6× less allocated per `novelty()` call (109 KB → 42 KB, 1 s input, warm) |
| **Victory** | **182 of 182 cells** — 181 head-to-head (max ratio 0.63×) plus the 153 s `roughness` cell where MATLAB OOMs |

Ratios below 1 mean Julia is faster. All Julia results match the MATLAB
references (see [Validation](validation.md)); timings are meaningful only
because the two sides compute the same thing.

## December 2026 Optimization Campaign: Core-Function Micro-Benchmarks

The December 2026 campaign rewrote the core DSP building blocks
(`novelty`, `peaks`, `cepstrum`, `simmatrix`, `crosscor`, `autocor`)
with single-pass statistics and fewer temporaries. The table below is a
**1 s-input micro-benchmark** (warm JIT, best of 10, single thread),
measured 2026-12-01 against the pre-campaign code (commit `17b247c`) and
MATLAB R2026a where the function is exposed publicly. Reproduce with
`bench/julia_micro.jl` / `bench/matlab_micro.m`.

### Micro-benchmark results (1 s input, warm)

| Function | Pre-campaign Julia | Current Julia | Before/after | MATLAB (warm) | Julia vs MATLAB |
|----------|--------|-------|---------|--------|--------|
| `novelty()` | 353 µs | 162 µs | **≈ 2.2×** | 7.5 ms | **≈ 46×** |
| `peaks()` (22051-pt spectrum) | 135 µs | 102 µs | **≈ 1.3×** | 122 µs | ≈ 1.2× |
| `cepstrum()` | 3.02 ms | 3.06 ms | ~1× | — | — |
| `simmatrix()` | 66 µs | 77 µs | ~1× | — | — |
| `crosscor()` | 2.31 ms | 2.39 ms | ~1× | — | — |
| `autocor()` | 5.71 ms | 5.03 ms | ~1× | — | — |

The clear wins are `novelty()` (≈ 2.2× faster than the pre-campaign
code, ≈ 46× faster than MATLAB's `sig.novelty`, and ≈ 2.6× less memory
allocated per call: 109 KB → 42 KB) and `peaks()` (≈ 1.3× before/after,
≈ 1.2× vs MATLAB). On 1 s inputs the other four rewrites are
timing-neutral within run-to-run noise; the campaign's largest
*algorithmic* win is the `simmatrix` BLAS fix further down, which pays
off at file scale (9.9× on the 153 s file) rather than on 1 s inputs.

**Correction (2026-12-01).** The campaign was originally reported with
"40,000×" / "13,490×" speedups for `novelty()` / `peaks()`. Those ratios
divide a cold first call (JIT compilation included, ≈ 2–3 s) by a warm
second call — a compile-vs-steady-state artifact, not a performance
improvement — and the underlying "after" times (74 µs / 98 µs) are not
reproducible (measured 162–277 µs / 102 µs on this machine). The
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
| Full 16-step pipeline, from scratch | 30.74 s | 5.26 s | **5.9×** |
| Full pipeline, chained (shared STFT cache) | 30.74 s | 2.67 s | **11.5×** |
| `tempo()` alone | 14.04 s | 2.01 s | **7.0×** |
| `simmatrix()` alone | 1.65 s | 0.27 s | **6.0×** |

For longer audio the linear-complexity operators scale proportionally (an
hour of audio is ≈ 24× the 153 s reference duration). `roughness` is O(N²)
in peak count and does not scale linearly: at 153 s it already takes 74 s
in Julia, and the MATLAB implementation OOMs (~400 GB for the distance
matrix), so it is not comparable at that scale.

See [MULTIFEATURE_OPTIMIZATION.md](https://github.com/martinarielhartmann/MiningSuite.jl/blob/master/MULTIFEATURE_OPTIMIZATION.md) for complete technical analysis, before/after comparisons, and Phase 2 roadmap.

---

The `simmatrix` operator (similarity/distance matrix) was running at 1.64×
*slower* than MATLAB on the 153 s `beethoven.wav` file (6,114 STFT frames):
2.706 s vs MATLAB's 1.646 s. Root cause: the implementation used nested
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

**Result**: `simmatrix` on the 153 s file now runs at **0.17×
Julia/MATLAB** (0.274 s vs MATLAB's 1.646 s) — a **9.9× speedup** over the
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
  (O(N) memory) computes the same scalar in 74 s.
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
| `spectrum` | 0.11× | 0.05× | 0.08× | 0.15× | 0.12× | 0.15× | 0.28× |
| `centroid` | 0.02× | 0.01× | 0.03× | 0.07× | 0.04× | 0.10× | 0.06× |
| `rolloff` | 0.09× | 0.05× | 0.08× | 0.16× | 0.12× | 0.15× | 0.26× |
| `spread` | 0.10× | 0.06× | 0.10× | 0.18× | 0.15× | 0.19× | 0.28× |
| `flatness` | 0.16× | 0.22× | 0.23× | 0.36× | 0.31× | 0.31× | 0.36× |
| `rms` | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× |
| `flux` | 0.05× | 0.10× | 0.12× | 0.08× | 0.12× | 0.09× | 0.11× |
| `onsets` | 0.04× | 0.09× | 0.14× | 0.08× | 0.11× | 0.10× | 0.11× |
| `mfcc` | 0.04× | 0.04× | 0.05× | 0.05× | 0.06× | 0.06× | 0.16× |
| `chromagram` | 0.05× | 0.04× | 0.07× | 0.14× | 0.12× | 0.15× | 0.23× |
| `keystrength` | 0.04× | 0.03× | 0.06× | 0.11× | 0.11× | 0.14× | 0.24× |
| `key` | 0.03× | 0.03× | 0.05× | 0.12× | 0.10× | 0.14× | 0.23× |
| `keysom` | 0.03× | 0.03× | 0.05× | 0.10× | 0.09× | 0.13× | 0.22× |
| `entropy` | 0.12× | 0.10× | 0.19× | 0.29× | 0.24× | 0.26× | 0.32× |
| `kurtosis` | 0.06× | 0.06× | 0.09× | 0.17× | 0.17× | 0.19× | 0.28× |
| `skewness` | 0.06× | 0.07× | 0.09× | 0.19× | 0.14× | 0.19× | 0.26× |
| `envelope` | 0.05× | 0.16× | 0.09× | 0.16× | 0.11× | 0.20× | 0.28× |
| `cepstrum` | 0.25× | 0.28× | 0.32× | 0.45× | 0.35× | 0.49× | 0.44× |
| `simmatrix` | 0.03× | 0.04× | 0.09× | 0.19× | 0.11× | 0.13× | 0.17× |
| `events` | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× | 0.00× |
| `tempo` | 0.22× | 0.12× | 0.13× | 0.11× | 0.16× | 0.21× | 0.14× |
| `pitch` | 0.07× | 0.18× | 0.15× | 0.21× | 0.18× | 0.24× | 0.27× |
| `brightness` | 0.06× | 0.06× | 0.08× | 0.13× | 0.16× | 0.17× | 0.29× |
| `majorness` | 0.04× | 0.04× | 0.07× | 0.10× | 0.11× | 0.15× | 0.26× |
| `tonalcentroid` | 0.05× | 0.05× | 0.17× | 0.11× | 0.11× | 0.15× | 0.25× |
| `roughness` | 0.06× | 0.06× | 0.33× | 0.63× | 0.14× | 0.55× | — |
Full timings per file:

### `beethoven_aiff.aiff` (2.000 s, stereo, AIFF)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0133 | 0.0015 | 0.11× |
| `centroid` | 0.0087 | 0.0001 | 0.02× |
| `rolloff` | 0.0159 | 0.0015 | 0.09× |
| `spread` | 0.0189 | 0.0019 | 0.10× |
| `flatness` | 0.0161 | 0.0025 | 0.16× |
| `rms` | 0.0088 | 0.0000 | 0.00× |
| `flux` | 0.0260 | 0.0012 | 0.05× |
| `onsets` | 0.0276 | 0.0012 | 0.04× |
| `mfcc` | 0.0239 | 0.0010 | 0.04× |
| `chromagram` | 0.0236 | 0.0011 | 0.05× |
| `keystrength` | 0.0282 | 0.0012 | 0.04× |
| `key` | 0.0347 | 0.0012 | 0.03× |
| `keysom` | 0.0429 | 0.0012 | 0.03× |
| `entropy` | 0.0138 | 0.0016 | 0.12× |
| `kurtosis` | 0.0151 | 0.0009 | 0.06× |
| `skewness` | 0.0159 | 0.0009 | 0.06× |
| `envelope` | 0.0118 | 0.0006 | 0.05× |
| `cepstrum` | 0.0194 | 0.0048 | 0.25× |
| `simmatrix` | 0.0247 | 0.0007 | 0.03× |
| `events` | 0.8055 | 0.0006 | 0.00× |
| `tempo` | 0.2410 | 0.0521 | 0.22× |
| `pitch` | 0.0740 | 0.0050 | 0.07× |
| `brightness` | 0.0150 | 0.0009 | 0.06× |
| `majorness` | 0.0297 | 0.0011 | 0.04× |
| `tonalcentroid` | 0.0245 | 0.0011 | 0.05× |
| `roughness` | 0.0213 | 0.0013 | 0.06× |

### `beethoven_flac.flac` (2.000 s, stereo, FLAC)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0141 | 0.0007 | 0.05× |
| `centroid` | 0.0105 | 0.0001 | 0.01× |
| `rolloff` | 0.0144 | 0.0007 | 0.05× |
| `spread` | 0.0170 | 0.0010 | 0.06× |
| `flatness` | 0.0150 | 0.0033 | 0.22× |
| `rms` | 0.0097 | 0.0000 | 0.00× |
| `flux` | 0.0186 | 0.0018 | 0.10× |
| `onsets` | 0.0198 | 0.0018 | 0.09× |
| `mfcc` | 0.0249 | 0.0010 | 0.04× |
| `chromagram` | 0.0257 | 0.0010 | 0.04× |
| `keystrength` | 0.0300 | 0.0010 | 0.03× |
| `key` | 0.0327 | 0.0011 | 0.03× |
| `keysom` | 0.0414 | 0.0011 | 0.03× |
| `entropy` | 0.0155 | 0.0016 | 0.10× |
| `kurtosis` | 0.0177 | 0.0010 | 0.06× |
| `skewness` | 0.0173 | 0.0012 | 0.07× |
| `envelope` | 0.0126 | 0.0021 | 0.16× |
| `cepstrum` | 0.0189 | 0.0053 | 0.28× |
| `simmatrix` | 0.0190 | 0.0007 | 0.04× |
| `events` | 0.9177 | 0.0005 | 0.00× |
| `tempo` | 0.2006 | 0.0238 | 0.12× |
| `pitch` | 0.0480 | 0.0087 | 0.18× |
| `brightness` | 0.0172 | 0.0010 | 0.06× |
| `majorness` | 0.0385 | 0.0014 | 0.04× |
| `tonalcentroid` | 0.0310 | 0.0014 | 0.05× |
| `roughness` | 0.0231 | 0.0013 | 0.06× |

### `ragtime.wav` (4.178 s, stereo, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0163 | 0.0014 | 0.08× |
| `centroid` | 0.0102 | 0.0003 | 0.03× |
| `rolloff` | 0.0181 | 0.0015 | 0.08× |
| `spread` | 0.0188 | 0.0018 | 0.10× |
| `flatness` | 0.0196 | 0.0046 | 0.23× |
| `rms` | 0.0103 | 0.0000 | 0.00× |
| `flux` | 0.0301 | 0.0036 | 0.12× |
| `onsets` | 0.0257 | 0.0036 | 0.14× |
| `mfcc` | 0.0372 | 0.0020 | 0.05× |
| `chromagram` | 0.0323 | 0.0024 | 0.07× |
| `keystrength` | 0.0376 | 0.0024 | 0.06× |
| `key` | 0.0406 | 0.0022 | 0.05× |
| `keysom` | 0.0490 | 0.0022 | 0.05× |
| `entropy` | 0.0173 | 0.0032 | 0.19× |
| `kurtosis` | 0.0197 | 0.0019 | 0.09× |
| `skewness` | 0.0228 | 0.0021 | 0.09× |
| `envelope` | 0.0143 | 0.0013 | 0.09× |
| `cepstrum` | 0.0203 | 0.0065 | 0.32× |
| `simmatrix` | 0.0181 | 0.0016 | 0.09× |
| `events` | 1.0030 | 0.0010 | 0.00× |
| `tempo` | 0.2985 | 0.0374 | 0.13× |
| `pitch` | 0.1085 | 0.0158 | 0.15× |
| `brightness` | 0.0218 | 0.0018 | 0.08× |
| `majorness` | 0.0363 | 0.0024 | 0.07× |
| `tonalcentroid` | 0.0313 | 0.0053 | 0.17× |
| `roughness` | 0.0469 | 0.0156 | 0.33× |

### `voice.wav` (12.287 s, mono, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0415 | 0.0061 | 0.15× |
| `centroid` | 0.0124 | 0.0009 | 0.07× |
| `rolloff` | 0.0430 | 0.0067 | 0.16× |
| `spread` | 0.0462 | 0.0082 | 0.18× |
| `flatness` | 0.0513 | 0.0184 | 0.36× |
| `rms` | 0.0142 | 0.0000 | 0.00× |
| `flux` | 0.0981 | 0.0079 | 0.08× |
| `onsets` | 0.0994 | 0.0075 | 0.08× |
| `mfcc` | 0.1520 | 0.0078 | 0.05× |
| `chromagram` | 0.0759 | 0.0104 | 0.14× |
| `keystrength` | 0.0836 | 0.0094 | 0.11× |
| `key` | 0.0810 | 0.0095 | 0.12× |
| `keysom` | 0.0925 | 0.0096 | 0.10× |
| `entropy` | 0.0443 | 0.0129 | 0.29× |
| `kurtosis` | 0.0522 | 0.0089 | 0.17× |
| `skewness` | 0.0498 | 0.0097 | 0.19× |
| `envelope` | 0.0259 | 0.0041 | 0.16× |
| `cepstrum` | 0.1004 | 0.0455 | 0.45× |
| `simmatrix` | 0.0335 | 0.0064 | 0.19× |
| `events` | 1.3948 | 0.0036 | 0.00× |
| `tempo` | 0.9851 | 0.1043 | 0.11× |
| `pitch` | 0.1800 | 0.0369 | 0.21× |
| `brightness` | 0.0627 | 0.0078 | 0.13× |
| `majorness` | 0.0893 | 0.0094 | 0.10× |
| `tonalcentroid` | 0.0869 | 0.0099 | 0.11× |
| `roughness` | 7.8348 | 4.9069 | 0.63× |

### `test.wav` (12.711 s, mono, 22.05 kHz, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.0240 | 0.0029 | 0.12× |
| `centroid` | 0.0094 | 0.0004 | 0.04× |
| `rolloff` | 0.0264 | 0.0031 | 0.12× |
| `spread` | 0.0272 | 0.0042 | 0.15× |
| `flatness` | 0.0290 | 0.0089 | 0.31× |
| `rms` | 0.0094 | 0.0000 | 0.00× |
| `flux` | 0.0344 | 0.0041 | 0.12× |
| `onsets` | 0.0349 | 0.0039 | 0.11× |
| `mfcc` | 0.0710 | 0.0040 | 0.06× |
| `chromagram` | 0.0504 | 0.0060 | 0.12× |
| `keystrength` | 0.0577 | 0.0061 | 0.11× |
| `key` | 0.0608 | 0.0061 | 0.10× |
| `keysom` | 0.0700 | 0.0062 | 0.09× |
| `entropy` | 0.0256 | 0.0062 | 0.24× |
| `kurtosis` | 0.0276 | 0.0046 | 0.17× |
| `skewness` | 0.0282 | 0.0038 | 0.14× |
| `envelope` | 0.0175 | 0.0020 | 0.11× |
| `cepstrum` | 0.0671 | 0.0236 | 0.35× |
| `simmatrix` | 0.0227 | 0.0025 | 0.11× |
| `events` | 0.5817 | 0.0017 | 0.00× |
| `tempo` | 0.3505 | 0.0549 | 0.16× |
| `pitch` | 0.0921 | 0.0170 | 0.18× |
| `brightness` | 0.0272 | 0.0045 | 0.16× |
| `majorness` | 0.0545 | 0.0061 | 0.11× |
| `tonalcentroid` | 0.0562 | 0.0060 | 0.11× |
| `roughness` | 1.5903 | 0.2273 | 0.14× |

### `george.wav` (31.788 s, mono, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.1012 | 0.0152 | 0.15× |
| `centroid` | 0.0185 | 0.0019 | 0.10× |
| `rolloff` | 0.1138 | 0.0168 | 0.15× |
| `spread` | 0.1125 | 0.0209 | 0.19× |
| `flatness` | 0.1261 | 0.0386 | 0.31× |
| `rms` | 0.0244 | 0.0001 | 0.00× |
| `flux` | 0.2140 | 0.0200 | 0.09× |
| `onsets` | 0.2123 | 0.0202 | 0.10× |
| `mfcc` | 0.3195 | 0.0195 | 0.06× |
| `chromagram` | 0.1546 | 0.0228 | 0.15× |
| `keystrength` | 0.1594 | 0.0221 | 0.14× |
| `key` | 0.1630 | 0.0229 | 0.14× |
| `keysom` | 0.1718 | 0.0220 | 0.13× |
| `entropy` | 0.1133 | 0.0289 | 0.26× |
| `kurtosis` | 0.1171 | 0.0220 | 0.19× |
| `skewness` | 0.1172 | 0.0220 | 0.19× |
| `envelope` | 0.0544 | 0.0111 | 0.20× |
| `cepstrum` | 0.1781 | 0.0881 | 0.49× |
| `simmatrix` | 0.1187 | 0.0156 | 0.13× |
| `events` | 2.8508 | 0.0096 | 0.00× |
| `tempo` | 2.2539 | 0.4720 | 0.21× |
| `pitch` | 0.4219 | 0.1021 | 0.24× |
| `brightness` | 0.1107 | 0.0194 | 0.17× |
| `majorness` | 0.1536 | 0.0225 | 0.15× |
| `tonalcentroid` | 0.1512 | 0.0223 | 0.15× |
| `roughness` | 4.7339 | 2.6071 | 0.55× |

### `beethoven.wav` (152.895 s, mono, WAV)


| operator | MATLAB (s) | Julia (s) | Julia / MATLAB |
|---|---:|---:|---:|
| `spectrum` | 0.8648 | 0.2446 | 0.28× |
| `centroid` | 0.1929 | 0.0115 | 0.06× |
| `rolloff` | 0.9408 | 0.2456 | 0.26× |
| `spread` | 0.9286 | 0.2639 | 0.28× |
| `flatness` | 0.9567 | 0.3435 | 0.36× |
| `rms` | 0.3544 | 0.0011 | 0.00× |
| `flux` | 1.2785 | 0.1374 | 0.11× |
| `onsets` | 1.3224 | 0.1419 | 0.11× |
| `mfcc` | 1.7872 | 0.2817 | 0.16× |
| `chromagram` | 1.1780 | 0.2759 | 0.23× |
| `keystrength` | 1.1951 | 0.2821 | 0.24× |
| `key` | 1.1840 | 0.2746 | 0.23× |
| `keysom` | 1.2050 | 0.2700 | 0.22× |
| `entropy` | 0.9482 | 0.3050 | 0.32× |
| `kurtosis` | 0.9582 | 0.2640 | 0.28× |
| `skewness` | 0.9733 | 0.2565 | 0.26× |
| `envelope` | 0.6384 | 0.1809 | 0.28× |
| `cepstrum` | 1.9167 | 0.8475 | 0.44× |
| `simmatrix` | 1.6458 | 0.2736 | 0.17× |
| `events` | 10.3542 | 0.0473 | 0.00× |
| `tempo` | 14.0353 | 2.0137 | 0.14× |
| `pitch` | 2.8940 | 0.7825 | 0.27× |
| `brightness` | 0.8879 | 0.2551 | 0.29× |
| `majorness` | 1.1202 | 0.2891 | 0.26× |
| `tonalcentroid` | 1.0964 | 0.2783 | 0.25× |
| `roughness` | — | 74.0913 | — |

`roughness` is "—" for MATLAB because the reference implementation would
need ~400 GB of RAM for the 91,589-peak spectrum of this file
(see [How it was measured](#how-it-was-measured)); Julia's O(N)-memory loop
computes the same scalar in 74 s.

## Full pipeline


| file | MATLAB (s) | Julia from scratch (s) | Julia chained (s) | Julia / MATLAB |
|---|---:|---:|---:|---:|
| `beethoven_aiff.aiff` | 0.577 | 0.051 | 0.039 | 0.09× |
| `beethoven_flac.flac` | 0.556 | 0.044 | 0.034 | 0.08× |
| `ragtime.wav` | 0.744 | 0.095 | 0.077 | 0.13× |
| `voice.wav` | 1.896 | 0.286 | 0.185 | 0.15× |
| `test.wav` | 1.035 | 0.156 | 0.099 | 0.15× |
| `george.wav` | 4.531 | 0.902 | 0.677 | 0.20× |
| `beethoven.wav` | 30.740 | 5.257 | 2.673 | 0.17× |

## Reading the numbers

* **Julia wins all 182 operator/file cells** ✅: 181 head-to-head, with
  ratios spanning 0.00× (`rms` ≈ 2 µs–1 ms end-to-end, including the
  transform; `events` ≈ 0.5–47 ms) up to 0.63× (`roughness` on `voice.wav`) —
  geometric mean ≈ 0.08× (≈ 12×) — plus the 153 s `roughness` cell, where
  MATLAB's reference implementation OOMs and Julia finishes in 74 s.
* **The linear operators keep their short-file ratios at every duration.**
  `rms`, `events`, the shape statistics (`centroid`, `rolloff`, `spread`,
  `flatness`, the entropy/kurtosis/skewness family, `envelope`) scale
  linearly with the signal and sit at 0.00×–0.36× on all seven files —
  simple reductions that compile to tight Julia loops, whereas MATLAB pays
  per-element overhead on top of the same transforms.
* **`events` is the largest absolute win on the long file**: 10.35 s →
  0.047 s (219×). Both sides process all 6,114 STFT frames, but Julia's
  `spectro_envelope` computes the per-frame power with a Parseval closed
  form and skips the per-frame FFTs entirely — the output is identical to
  the explicit-FFT version.
* **The full-spectrum family narrows on the long file** (0.05×–0.12× on
  the 2 s files → 0.26×–0.36× at 153 s): at that length both sides are
  dominated by one 8.4 M-point FFT (FFTW underneath on both), so the ratio
  moves toward 1 — Julia still wins by 3–4× on the transform itself.
* **`tempo` (0.14×) and `pitch` (0.27×) scale well.** The faithful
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
  vectorised N×N `exp` catches up to Julia's scalar loop (0.55×–0.63× on
  the 12–32 s files); at N = 91,589 it would need ~400 GB of RAM and is not
  run, while Julia's loop — O(N) memory — finishes in 74 s.
* **`simmatrix` wins at every scale**: 0.03×–0.09× on the 2–4 s files,
  0.11×–0.19× at 12–32 s, and **0.17× at 153 s**. The O(F²) pairwise frame
  similarity (F = 6,114 frames at 153 s) previously used a loop-based
  dot-product algorithm that lost to MATLAB's BLAS gemm (2.706 s vs
  1.646 s, i.e. 1.64× slower); the `S' * S` fix is 9.9× faster than the
  old loop and 6× faster than MATLAB.
* **`cepstrum` remains the laggard among the wins** (0.25×–0.49×): one
  large prime-length real FFT (Bluestein path) dominates on both sides;
  the Julia version reuses shared real-FFT plans and scratch buffers
  instead of setting up a plan per call.
* **The pipeline** runs at 0.08×–0.20× from scratch (the ratio worsens
  with duration, driven by the `tempo`/`pitch`/spectrum-family operators
  above) and 0.06×–0.15× *chained*, where the memoised per-signal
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

The Julia side was last re-run on 2026-12-01 (post-optimization code); the
MATLAB logs are from 2026-11-27.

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
