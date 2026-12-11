# MirFeatures.jl — port of the MIRtoolbox `mirfeatures` feature battery.
#
# `mirfeatures(x)` computes a large set of features from one audio file:
# dynamics (RMS), fluctuation spectrum, rhythm (onsets, tempo, attacks),
# spectral shape + MFCCs, timbre (zero crossings, low-energy, flux) and
# tonality (chroma, key, mode, hcdf). The operators are all MiningSuite /
# MIRtoolbox operators already ported here; this file only composes them,
# following the structure of the MATLAB `mirfeatures.m` reference.

"""
    features(x; Stat = false, Segment = nothing)

MIRtoolbox `mirfeatures`: compute a large battery of features from an audio
file name or a `Signal`.

The input is first normalised to unit RMS energy (MATLAB
`miraudio(x,'Normal')`) so that timbral features are independent of the
signal energy. The returned `Dict` mirrors the MATLAB struct tree:

    r["dynamics"]["rms"]                          framed RMS curve
    r["fluctuation"]["tmp"]["f"]                  fluctuation spectrum (Hz)
    r["fluctuation"]["peak"]                       dominant fluctuation (Hz)
    r["fluctuation"]["centroid"]                   centroid of the fluctuation spectrum
    r["rhythm"]["tmp"]["onsets"]                  onset novelty curve
    r["rhythm"]["tempo"]                           tempo (BPM)
    r["rhythm"]["attack"]["time" | "slope"]        per-event attack values
    r["spectral"]["tmp"]["s"]                      framed spectrum (freq × frames)
    r["spectral"]["centroid" | "brightness" | "spread" | "skewness" |
                 "kurtosis" | "rolloff95" | "rolloff85" | "spectentropy" |
                 "flatness" | "roughness" | "irregularity"]
                                                   per-frame spectral features
    r["spectral"]["mfcc" | "dmfcc" | "ddmfcc"]     MFCC matrix (coef × frames)
    r["timbre"]["zerocross" | "spectralflux"]            per-frame timbre curves
    r["timbre"]["lowenergy"]                              scalar (fraction of
                                                          sub-mean-RMS frames)
    r["tonal"]["tmp"]["chromagram"]                whole-signal chroma (12)
    r["tonal"]["chromagram"]["peak" | "centroid"]  pitch class / centroid (1..12)
    r["tonal"]["key" | "keyclarity" | "mode" | "hcdf"]

Options:

* `Stat = true` — replace every curve by its statistics (Mean, Std, Slope,
  PeriodFreq, PeriodAmp, PeriodEntropy; see [`stat_curve`](@ref)), as in
  MATLAB `mirfeatures(...,'Stat')`. Multi-channel data (the MFCC matrices)
  are stat-ified per channel over the frame axis, as in MATLAB `mirstat`.
  Scalars (tempo, key, mode, …) are left unchanged.
* `Segment = t` — restrict the analysis to the segments delimited by the
  times `t` (seconds) and return one feature tree per segment, as in MATLAB
  `mirfeatures(...,'Segment',t)`.

Adaptations relative to MATLAB `mirfeatures`:

* `tempo` is a single whole-signal estimate from the ported `tempo`
  pipeline (gammatone novelty → enhanced autocorrelation); MATLAB applies
  `mirtempo` to the onset curve with `Frame` and leaves a curve,
  summarised later by `mirstat`;
* `fluctuation` uses the summary (band-summed) spectrum, as with MATLAB's
  `Summary` option (the port's `fluctuation_spectrum` always summaries);
* `attack.time`/`attack.slope` are derived from the 50 %-crossing times of
  the onset novelty curve (the `_onset_ad` kernel), equivalent to MATLAB's
  `mirattacktime`/`mirattackslope` applied to the `mironsets(…, 'Attacks')`
  marked signal;
* the chromagram is computed over the whole signal (MATLAB's
  `mirchromagram(a,'Frame',...)` with default settings), so the tonal
  features are scalars;
* `brightness` (per-frame energy fraction above 1500 Hz) and `roughness`
  (per-frame Sethares) are computed directly on the framed spectrum, as in
  MATLAB, from the ported per-spectrum primitives;
* `hcdf` is computed on the signal with the `mirhcdf` defaults (0.743 s
  frame, 0.1 s hop: flux of the 6-D tonal centroid) rather than on the
  framed chromagram, so it stays informative for short signals where the
  default 2 s chromagram frame would degenerate;
* `timbre.spectralflux` replicates MATLAB `mirfeatures`/`mirfeatures2`
  exactly: `mirflux` applied to the *framed raw signal* `mirframe(a,.05,.5)`
  — `mirflux` first computes the per-frame spectrum of its framed input
  (`mirspectrum`, default options) and then the Euclidean distance between
  successive spectra, so this is the STFT spectral flux, as computed by the
  exported [`flux`](@ref);
* `timbre.lowenergy` is the *scalar* returned by MATLAB `mirlowenergy`
  applied to the framed signal: the fraction of frames whose RMS lies below
  the mean frame RMS (the exported [`lowenergy`](@ref) returns the related
  per-frame sample-fraction curve).
"""
function features(x; Stat = false, Segment = nothing)
    x = _feat_signal(x)
    if Segment !== nothing
        segs = _feat_segments(x, Segment)
        isempty(segs) && error("features: no non-empty segment in $(Segment)")
        return [_feat_one(s; stat = onoff(Stat)) for s in segs]
    end
    return _feat_one(x; stat = onoff(Stat))
end

function _feat_signal(x)
    if x isa AbstractString
        return loadwav(x)
    end
    if x isa Signal
        return x
    end
    error("features: input must be a Signal or an audio file name; got ",
          typeof(x))
end

"""Cut the signal at the times `t` (seconds); the first segment starts at 0
and the last one ends at the signal end (MATLAB `mirsegment`)."""
function _feat_segments(x::Signal, t)
    t = sort(Float64.(vec(t)))
    N = length(x.data)
    sr = x.sr
    cuts = vcat(0.0, t, N / sr)
    segs = Signal[]
    for i in 1:(length(cuts) - 1)
        a = max(1, round(Int, cuts[i] * sr) + 1)
        b = min(N, round(Int, cuts[i + 1] * sr))
        b > a && push!(segs, Signal(x.data[a:b], sr))
    end
    return segs
end

# time-series result -> plain value vector
_y(d::Envelope) = d.y
_y(d::Flux) = d.y
_y(v) = vec(v)

"""Per-frame spectral brightness of `S` (freq × frames): the fraction of
the frame energy above `cutoff` Hz (MATLAB `mirbrightness` on a framed
spectrum)."""
function _brightness_frames(S, f; cutoff::Real = 1500.0)
    nf = size(S, 2)
    hi = f .> cutoff
    # sum over the frequency axis (dims=1) per frame — MATLAB `mirbrightness`
    # is `sum(m(f > k)) ./ sum(m)` on each frame's magnitude spectrum.
    num = vec(sum(S[hi, :], dims = 1))
    den = vec(sum(S[:, :], dims = 1))
    v = Vector{Float64}(undef, nf)
    @inbounds for j in 1:nf
        v[j] = den[j] > 0 ? num[j] / den[j] : 0.0
    end
    return v
end

"""Per-frame Sethares roughness of `S` (freq × frames): peak-pick each
frame column (contrast `cthr`) and apply the Plomp kernel, as in MATLAB
`mirroughness` on a framed spectrum."""
function _roughness_frames(S, f; cthr::Real = 0.01)
    nf = size(S, 2)
    v = Vector{Float64}(undef, nf)
    @inbounds for j in 1:nf
        pr = peaks(S[:, j]; xaxis = f, contrast = cthr)
        v[j] = roughness_peaks(f[pr.index], S[pr.index])
    end
    return v
end

"""MATLAB `mirlowenergy(f)` on the framed signal `f = mirframe(a,.05,.5)`:
the input is first reduced to its framed RMS (`mirmrms`), and the result is
the *scalar* fraction of frames whose RMS lies below the mean frame RMS
(`Threshold` 1, `ASR` off)."""
function _mir_lowenergy(F::AbstractMatrix{<:Real})
    l, nf = size(F)
    nf <= 0 && return 0.0
    rm = zeros(nf)
    @inbounds for j in 1:nf
        rm[j] = sqrt(dot(F[:, j], F[:, j]) / l)
    end
    m = mean(rm)
    return count(r -> r < m, rm) / nf
end

"""Zero-crossing rate of every column of the frame matrix `F`
(samples × frames), with the default semantics of MATLAB `mirzerocross`
(`Per = 'Second'`, `Dir = 'One'`): the number of sign changes (strictly,
`x[j]·x[j+1] < 0`) in the frame divided by the number of samples, scaled
to per second, and halved (one crossing direction)."""
function _zcr_frame(F, sr)
    l, nf = size(F)
    v = Vector{Float64}(undef, nf)
    for i in 1:nf
        n = 0
        col = F[:, i]
        @inbounds for j in 2:l
            if col[j - 1] * col[j] < 0
                n += 1
            end
        end
        v[i] = n / l * sr / 2
    end
    return v
end

function _feat_one(x::Signal; stat::Bool = false)
    # normalise to unit RMS (MATLAB `miraudio(x,'Normal')`)
    e = sqrt(mean(abs2.(x.data)))
    x = Signal(x.data ./ max(e, 1e-16), x.sr)

    r = Dict{String,Any}()
    # parallel path -> time axis map, used by the Stat option
    tmap = Dict{Vector{String},Vector{Float64}}()

    # --- DYNAMICS (MATLAB `mirrms(a,'Frame')`) --------------------------
    rmsc = sig.rms(x; Frame = true)
    r["dynamics"] = Dict("rms" => _y(rmsc))
    tmap[["dynamics", "rms"]] = collect(Float64, rmsc.x)

    # --- FLUCTUATION (MATLAB `mirfluctuation(a,'Summary')`) -------------
    (fc, ff) = fluctuation_spectrum(x)
    ff = vec(Float64.(ff))
    fc = vec(Float64.(fc))
    pkf = sig.peaks(fc; xaxis = ff, Total = 1)
    r["fluctuation"] = Dict(
        "tmp" => Dict("f" => fc),
        "peak" => (isempty(pkf.x) ? NaN : pkf.x[1]),
        "centroid" => sum(fc .* ff) / max(sum(fc), 1e-16),
    )
    tmap[["fluctuation", "tmp", "f"]] = ff

    # --- RHYTHM ----------------------------------------------------------
    on = mir_onsets(x; attack = true)
    bpm = tempo(x)[1]
    # Attack time/slope from the onset detection itself (MATLAB applies
    # `mirattacktime`/`mirattackslope` to the attack envelope; here the 50 %
    # crossing times are already available from `_onset_ad`):
    #   time[k]  = onset[k] - attack-start[k]
    #   slope[k] = (curve[i_onset] - curve[i_attack-start]) / time[k]
    ncv = length(on.curve)
    m = length(on.times)
    atk_t = zeros(m)
    atk_s = zeros(m)
    for k in 1:m
        i_k = clamp(round(Int, on.times[k] * on.rate) + 1, 1, ncv)
        i_a = clamp(round(Int, on.attacks[k] * on.rate) + 1, 1, ncv)
        dt = on.times[k] - on.attacks[k]
        atk_t[k] = dt
        atk_s[k] = dt > 0 ? (on.curve[i_k] - on.curve[i_a]) / dt : 0.0
    end
    r["rhythm"] = Dict(
        "tmp" => Dict("onsets" => on.curve),
        "tempo" => bpm,
        "attack" => Dict("time" => atk_t, "slope" => atk_s),
    )
    tmap[["rhythm", "tmp", "onsets"]] = on.t

    # --- SPECTRAL (0.05 s frame, 0.5 hop — MATLAB `mirframe(a,.05,.5)`) --
    Sp = sig.spectrum(x; Frame = true, FrameSize = 0.05, FrameHop = 0.5)
    (Sm, fm) = as_spectrum(Sp)
    (ent, skw, kur) = specmoments(Sm, fm)
    ft = (0:size(Sm, 2) - 1) .* (0.05 * 0.5)
    M = aud.mfcc(x; Frame = true, FrameSize = 0.05, FrameHop = 0.5)
    Md = mfcc_delta(M, 2)
    Mdd = mfcc_delta(Md, 2)
    r["spectral"] = Dict(
        "tmp" => Dict("s" => Sm),
        "centroid" => _y(sig.centroid(Sp; Input = "Spectrum")),
        "brightness" => _brightness_frames(Sm, fm),
        "spread" => vec(_y(sig.spread(Sp))),
        "skewness" => skw,
        "kurtosis" => kur,
        "rolloff95" => vec(_y(sig.rolloff(Sp; Threshold = 95))),
        "rolloff85" => vec(_y(sig.rolloff(Sp; Threshold = 85))),
        "spectentropy" => ent,
        "flatness" => vec(_y(sig.flatness(Sp))),
        "roughness" => _roughness_frames(Sm, fm),
        "irregularity" => first(regularity((Sm, fm))),
        "mfcc" => M,
        "dmfcc" => Md,
        "ddmfcc" => Mdd,
    )
    for k in ("tmp/s", "centroid", "brightness", "spread", "skewness",
              "kurtosis", "rolloff95", "rolloff85", "spectentropy",
              "flatness", "roughness", "irregularity", "mfcc", "dmfcc",
              "ddmfcc")
        p = k == "tmp/s" ? ["spectral", "tmp", "s"] : ["spectral", k]
        tmap[p] = ft
    end

    # --- TIMBRE (framed signal — MATLAB applies these to `mirframe`) ----
    # `mirframe` frames the raw signal (no window): `window = false`
    F = frame(x; fsize = 0.05, fhop = 0.5, window = false)
    # `mirflux(f)` on the framed signal first computes `mirspectrum(f)`
    # (the per-frame STFT magnitude) and then the Euclidean distance
    # between successive spectra — i.e. the STFT spectral flux
    (fv, ftt) = flux(x; fsize = 0.05, fhop = 0.5)
    le = _mir_lowenergy(F)
    r["timbre"] = Dict(
        "zerocross" => _zcr_frame(F, x.sr),
        "lowenergy" => le,
        "spectralflux" => fv,
    )
    tmap[["timbre", "zerocross"]] = ft
    tmap[["timbre", "spectralflux"]] = vec(Float64.(ftt))

    # --- TONAL (whole-signal chroma, as `mirchromagram(a,'Frame',...)`) --
    (C, _abs) = chromagram(x)
    C = vec(Float64.(C))
    pkc = sig.peaks(C; xaxis = 1:12, Total = 1, Interpol = "")
    cl = C / max(sum(C), 1e-16)                # L1 normalisation
    G = gomezprofs()                           # 24 × 12
    ks = Vector{Float64}(undef, 24)
    for k in 1:24
        ks[k] = _pearson(cl, G[k, :])
    end
    rk = sig.peaks(ks; xaxis = 1:24, Total = 1, Contrast = 0.1,
                   Interpol = "")
    k = isempty(rk.index) ? argmax(ks) : rk.index[1]
    # Harmonic change detection: `mirhcdf` of the signal (0.743 s frame,
    # 0.1 hop — the `mirhcdf` defaults): flux of the 6-D tonal centroid
    hc = hcdf(x)
    r["tonal"] = Dict(
        "tmp" => Dict("chromagram" => C),
        "chromagram" => Dict(
            "peak" => (isempty(pkc.x) ? NaN : pkc.x[1]),
            "centroid" => sum(C .* (1:12)) / max(sum(C), 1e-16),
        ),
        "key" => k,
        "keyclarity" => ks[k],
        "mode" => (k <= 12 ? "major" : "minor"),
        "hcdf" => hc,
    )
    tmap[["tonal", "tmp", "chromagram"]] = vec(Float64.(1:12))
    tmap[["tonal", "hcdf"]] = (0:Base.max(length(hc) - 1, 0)) .* 0.1

    return stat ? _feat_stat(r, tmap) : r
end

# --- Stat option (MATLAB `mirstat`) ---------------------------------------

const _STAT_KEYS = (:Mean, :Std, :Slope, :PeriodFreq, :PeriodAmp,
                    :PeriodEntropy)

"""Recursively replace the leaves of the feature tree by their statistics
(MATLAB `mirstat`): 1-D curves via [`stat_curve`](@ref); matrices per row
over the frame axis (per band/coeff); scalars unchanged."""
function _feat_stat(r::Dict, tmap, path::Vector{String} = String[])
    out = Dict{String,Any}()
    for (kk, v) in r
        p = vcat(path, kk)
        if v isa Dict
            out[kk] = _feat_stat(v, tmap, p)
        else
            out[kk] = _feat_leaf(v, get(tmap, p, nothing))
        end
    end
    return out
end

function _feat_leaf(v, t)
    if t === nothing
        # no time axis recorded: fall back to unit sample spacing so that
        # period statistics stay computable (frequency in Hz of samples)
        n = v isa AbstractMatrix ? size(v, 2) : length(v)
        t = Float64.(0:n-1)
    end
    if v isa AbstractMatrix && eltype(v) <: Real
        # per-row (per band / per coefficient) statistics over the frames
        n = size(v, 1)
        out = Dict{String,Vector{Float64}}()
        for si in 1:length(_STAT_KEYS)
            col = Vector{Float64}(undef, n)
            for j in 1:n
                st = stat_curve(vec(v[j, :]), t)
                col[j] = st[si].second
            end
            out[string(_STAT_KEYS[si])] = col
        end
        return out
    end
    if v isa AbstractVector && eltype(v) <: Real
        # `stat_curve` returns a NamedTuple; this Julia build has no named
        # access on NamedTuples, so expose the statistics as a plain dict
        st = stat_curve(v, t)
        # (`st[i]` is a `Pair` in this Julia build, so take `.second`)
        return Dict(string(_STAT_KEYS[i]) => st[i].second
                    for i in 1:length(_STAT_KEYS))
    end
    return v
end
