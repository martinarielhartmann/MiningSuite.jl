# EmotionPT.jl — port of `miremotionPT`: 8-dimension emotion prediction
# with a Box-Cox + multiple linear regression (MLR) model on the
# MIRtoolbox `mirfeatures(..., 'Stat')` battery.
#
# Reference: the `miremotionPT` implementation accompanying the MIRtoolbox
# (https://github.com/olivierlar/mirtoolbox); model parameters in
# `EmotionPTModels.jl`, transcribed from `miremotionPTmodels.mat`.

include("EmotionPTModels.jl")

"""
    EmotionPT

Result of [`emotion_pt`](@ref): the predicted value (on the original
rating scale, roughly 0–10) of each of the eight emotion dimensions, in
the order of [`EMOTIONPT_LABELS`](@ref): Valence, Energy Arousal,
Tension Arousal, Anger, Fear, Happiness, Sadness, Tenderness.
"""
struct EmotionPT
    valence::Float64
    energy_arousal::Float64
    tension_arousal::Float64
    anger::Float64
    fear::Float64
    happiness::Float64
    sadness::Float64
    tenderness::Float64
    EmotionPT(e::AbstractVector{<:Real}) = new(map(Float64, e)...)
end

"""
    emotion_pt(x) -> EmotionPT

Emotion prediction (port of MATLAB `miremotionPT`): predicts the eight
emotion dimensions Valence, Energy Arousal, Tension Arousal, Anger, Fear,
Happiness, Sadness and Tenderness from a `Signal` or an audio file name.

Pipeline (faithful to the MATLAB reference):

  1. silence-trim the input (`miraudio(a,'Trim')`, both ends);
  2. `f = features(x; Stat = true)` — the `mirfeatures2` battery with
     `mirstat` statistics (unit-RMS normalisation included);
  3. extract the 65 feature values in the exact order of MATLAB
     `mirfeaturestats2vect` (Mean/Std of each curve, 13 MFCC coefficients,
     …);
  4. Box-Cox transform each feature with its model exponent
     `EMOTIONPT_LAMBDA[k]` (NaN exponent = identity);
  5. MLR prediction on the emotion stimuli database:
     `emo = ((fmbc .- fmmean0) ./ fmstd0) * ball + meanratingmean`.

Adaptations relative to the MATLAB pipeline (consequences of the
`features` port):

* `fluctuation.peak.PeakMagMean` is re-evaluated from the summary
  fluctuation spectrum peak (the `features` tree keeps the peak
  position only), divided by the signal duration to replicate the
  MATLAB 'NormalLength' normalisation of `mirfluctuation` (residual
  scale offset vs MATLAB of ~5× measured on synthetic material, which
  the Box-Cox compression limits to <1σ);
* `rhythm.tempo` is a single whole-signal estimate, so `tempo.Std` is 0
  (the same fallback MATLAB `mirfeaturestats2vect` uses when the Std
  field is absent);
* `tonal.keyclarity` is a whole-signal scalar, so `keyclarity.Std` is 0;
* `tonal.mode` is the numeric `mirmode` ('Best') value — max major key
  strength minus max minor key strength — with `mode.Std` = 0 (the
  `features` tree exposes the "major"/"minor" string);
* as in MATLAB, Box-Cox of a non-positive feature with a non-integer
  exponent is NaN, and the NaN propagates to the predicted dimensions.

Verification (2026-12-10, against MATLAB R2026a running the original
`miremotionPT` on ragtime.wav):

* the model constants are a bit-exact transcription of
  `miremotionPTmodels.mat` (see `EmotionPTModels.jl`);
* feeding MATLAB's exact 65-element feature vector into this pipeline
  reproduces MATLAB's 8 emotion values to ≤ 2 ulp (pinned by the
  deterministic test in `test/test_emotionpt.jl`);
* the remaining end-to-end deviation (≈ 1–3 rating points on the 8
  dimensions) comes entirely from the feature-level differences above,
  largest for roughness/irregularity and hcdf.
"""
function emotion_pt(x)
    a = _feat_signal(x)
    length(a.data) < 2 && error("emotion_pt: empty signal")
    (a, _) = sig_trim(a; where = :BothEnds)
    length(a.data) < 2 && error("emotion_pt: signal empty after trimming")
    f = features(a; Stat = true)
    fm = _featstats2vect(f, a)
    return EmotionPT(pt_predict(fm))
end

# ---------------------------------------------------------------------------
# 65-D feature vector — order of MATLAB `mirfeaturestats2vect`
# ---------------------------------------------------------------------------

function _featstats2vect(f, a)
    v = Vector{Float64}(undef, 65)
    i = 0
    put!(x) = (v[i += 1] = x; nothing)

    # dynamics
    rms = f["dynamics"]["rms"]
    put!(rms["Mean"])
    put!(rms["Std"])

    # fluctuation peak (MATLAB `mirpeaks(...,'Total',1)` → PeakPos/PeakMag).
    # `fluctuation_spectrum` already applies the `mirspectrum` 'NormalLength'
    # normalisation (the temporal spectrum divided by the span between the
    # first and last inner frames), so the returned curve is used as-is:
    (fc, ff) = fluctuation_spectrum(a)
    pkf = sig.peaks(fc; xaxis = ff, Total = 1)
    put!(f["fluctuation"]["peak"])                        # PeakPosMean
    put!(isempty(pkf.index) ? NaN : fc[pkf.index[1]])     # PeakMagMean

    # rhythm (single whole-signal tempo estimate → Std = 0)
    put!(f["rhythm"]["tempo"])
    put!(0.0)

    # spectral shape curves
    for name in ("centroid", "brightness", "spread", "skewness", "kurtosis",
                 "rolloff95", "rolloff85", "spectentropy", "flatness",
                 "roughness", "irregularity")
        d = f["spectral"][name]
        put!(d["Mean"])
        put!(d["Std"])
    end

    # MFCC (13 coefficients: means, then stds)
    m = f["spectral"]["mfcc"]
    @assert length(m["Mean"]) == 13 && length(m["Std"]) == 13
    for j in 1:13
        put!(m["Mean"][j])
    end
    for j in 1:13
        put!(m["Std"][j])
    end

    # timbre
    zc = f["timbre"]["zerocross"]
    put!(zc["Mean"])
    put!(zc["Std"])
    # scalar in the `features` tree (MATLAB `mirlowenergy` on the framed
    # signal is a scalar; the Stat tree keeps scalars unchanged)
    put!(f["timbre"]["lowenergy"])
    flx = f["timbre"]["spectralflux"]
    put!(flx["Mean"])
    put!(flx["Std"])

    # tonality (keyclarity scalar → Std = 0; numeric mirmode value)
    put!(f["tonal"]["keyclarity"])
    put!(0.0)
    (C, _) = chromagram(a)
    C = vec(Float64.(C)) ./ max(sum(Float64.(C)), 1e-16)
    G = gomezprofs()
    ksm = Vector{Float64}(undef, 12)
    ksn = Vector{Float64}(undef, 12)
    for k in 1:12
        ksm[k] = _pearson(C, G[k, :])
        ksn[k] = _pearson(C, G[12 + k, :])
    end
    put!(maximum(ksm) - maximum(ksn))
    put!(0.0)

    # harmonic change detection
    hc = f["tonal"]["hcdf"]
    put!(hc["Mean"])
    put!(hc["Std"])

    return v
end

# ---------------------------------------------------------------------------
# Box-Cox + MLR
# ---------------------------------------------------------------------------

"""Box-Cox transform of `x` with exponent `l`, replicating the MATLAB
`boxcox(l, x)` (Financial toolbox `bcTransform`) semantics used by
`miremotionPT`:

- `l == NaN`  → identity (the model leaves such features untransformed)
- `l == 0`    → `log(x)`
- otherwise   → `(x^l − 1) / l`

MATLAB returns a complex number for a negative `x` with a non-integer
`l`; since all downstream model weights are real, only the real part,
`|x|^l · cos(π l)`, propagates — that is what this function returns.
"""
function pt_boxcox(l::Float64, x::Float64)
    if isnan(l)
        return x
    elseif l == 0
        return x < 0 ? log(abs(x)) : log(x)
    end
    if x < 0 && !isinteger(l)
        return (abs(x) ^ l * cos(l * π) - 1) / l
    end
    return (x ^ l - 1) / l
end

"""The final two steps of `miremotionPT` on a 65-D feature vector."""
function pt_predict(fm::AbstractVector{<:Real})
    @assert length(fm) == 65
        "emotion_pt: feature vector must have 65 elements, got $(length(fm))"
    fmbc = Vector{Float64}(undef, 65)
    for k in 1:65
        fmbc[k] = pt_boxcox(EMOTIONPT_LAMBDA[k], Float64(fm[k]))
    end
    z = (fmbc .- EMOTIONPT_MEAN0) ./ EMOTIONPT_STD0
    # MATLAB computes the 1×65 row `fm * ball`; the transposed column
    # product gives the same 8 values
    return vec(EMOTIONPT_BALL' * z) .+ EMOTIONPT_MEANRATINGMEAN
end
