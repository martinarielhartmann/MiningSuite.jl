# Eerola.jl — MIRtoolbox emotion / fluctuation operators:
#   mirhcdf (hcdf), mirfluctuation (fluctuation_spectrum, the resonance
#   analysis of Pampalk et al.), miremotion (emotion, the Eerola,
#   Lartillot & Toiviainen 2009 MLR models), mirtemporary (temporary).
#
# The emotion model coefficients are transcribed verbatim from the
# MIRtoolbox source. As in MATLAB, the model is calibrated to the
# MIRtoolbox 1.3 feature pipeline; absolute values depend on the exact
# spectrum/banding implementation and should be used for relative
# comparisons, not absolute ones.

# ===========================================================================
# mirhcdf — harmonic change detection function
# ===========================================================================

"""
    tonal_centroid(C)

Tonal centroid of a 12×frames chromagram `C`: the pitch-class-weighted
mean position in semitones (MIRtoolbox `mirtonalcentroid`), in
[0, 12).
"""
function tonal_centroid(C::AbstractMatrix{<:Real})
    nf = size(C, 2)
    tc = Vector{Float64}(undef, nf)
    pc = 0:11
    for j in 1:nf
        c = Float64.(C[:, j])
        s = sum(c)
        tc[j] = s > 0 ? sum(pc .* c) / s : NaN
    end
    return tc
end

"""
    hcdf(x; fsize=0.05, fhop=0.5) -> (curve, t)

Harmonic change detection function (MIRtoolbox `mirhcdf`): the flux of
the tonal centroid. `x` is a 12×frames chromagram (the tonal centroid is
computed per frame, then the one-sided flux with frame `fsize`/`fhop`),
or a scalar curve (its one-sided flux is returned directly).
"""
function hcdf(C::AbstractMatrix{<:Real}; fsize::Real = 0.05,
              fhop::Real = 0.5, dt::Real = 0.1)
    tc = tonal_centroid(C)
    return _onset_flux_scalar(tc; fsize = fsize, fhop = fhop, dt = dt)
end

function hcdf(x::AbstractVector{<:Real}; fsize::Real = 0.05,
              fhop::Real = 0.5, dt::Real = 0.1)
    return _onset_flux_scalar(Float64.(vec(x)); fsize = fsize, fhop = fhop,
                              dt = dt)
end

# one-sided flux of a scalar curve (frame length `fsize`, hop ratio
# `fhop`, curve spacing `dt` seconds)
function _onset_flux_scalar(v; fsize, fhop, dt)
    n = round(Int, fsize / dt)
    h = max(1, round(Int, n * fhop))
    nfr = max(0, div(length(v) - n, h) + 1)
    out = zeros(max(nfr - 1, 0))
    for i in 1:max(nfr - 1, 0)
        a = @view v[(i-1)*h+1:(i-1)*h+n]
        b = @view v[i*h+1:i*h+n]
        out[i] = sum(max.(b .- a, 0))
    end
    t = (0:length(out)-1) .* (h * dt)
    return (out, t)
end

# ===========================================================================
# mirfluctuation — fluctuation strength (resonance analysis)
# ===========================================================================

# the MIRtoolbox 'Bark' preset band edges (Hz)
const _BARK_EDGES = [100, 200, 300, 400, 510, 630, 770, 920, 1080, 1270,
                     1480, 1720, 2000, 2320, 2700, 3150, 3700, 4400, 5300,
                     6400, 7700, 9500, 12000, 15500]

"""
    fluctuation_spectrum(x; minres=0.01, maxf=10.0, inframe=(0.023, 80.0),
                          summary=true) -> (curve, f)

Fluctuation strength (MIRtoolbox `mirfluctuation`, `Summary` mode):
the resonance analysis of Pampalk et al. (2003). The signal is framed
(default 23 ms frame, 80 Hz frame rate, fractional hop `sr/rate` as in
`mirframe(...,'Hz')`), each frame is transformed to a Hamming-windowed
power spectrum with the Terhardt outer-ear modulation (DC bin zeroed,
as in the `mirspectrum` `Terhardt` post step), mapped to the MIRtoolbox
`Bark` bands (band *b* covers `(edges[b−1], edges[b]]`; the number of
bands is the first edge above the Nyquist frequency), passed through the
Schroeder et al. (1979) spreading mask *in the linear power domain* and
then converted to dB (the `mirspectrum` post-step order). For each band,
the amplitude spectrum along time is computed (zero-padded to the next
power of two of the `minres` resolution, 0.01 Hz by default), restricted
to `maxf` (10 Hz) and weighted with the Fluctuation resonance curve
`max(0, min(f/4, 1 − 0.3·(f−4)/6))`; the bands are summed (the `Summary`
option, i.e. `mirsum` without `Mean`). Finally the curve is divided by
the span between the first and the last inner frame (the `NormalLength`
option). The FFTs are unnormalised, as in `mirspectrum`.

Returns the (summary) fluctuation spectrum and its frequency axis (Hz).
"""
function fluctuation_spectrum(x::Signal; minres::Real = 0.01,
                              maxf::Real = 10.0,
                              inframe::NTuple{2,Real} = (0.023, 80.0),
                              summary::Bool = true)
    if !summary
        error("fluctuation_spectrum: summary=false not implemented")
    end
    sr = x.sr
    fl, rate = inframe
    rate = max(rate, 2 * maxf)
    N = length(x.data)
    # inner frames (`mirframe(x, fl, 's', rate, 'Hz')`): the hop is the
    # *fractional* `sr/rate`; frame k starts at sample `floor(k·sr/rate)`
    l = max(1, floor(Int, fl * sr))
    h = sr / rate
    nfr = max(0, floor(Int, (N - l) / h) + 1)
    nfft = numpow2(l)
    nbin = nfft >> 1 + 1
    f = (0:nbin-1) .* (sr / nfft)
    # Terhardt (1979) outer-ear modulation (Pampalk MA toolbox); the DC
    # bin is zeroed by the `mirspectrum` `Terhardt` post step
    W = zeros(nbin)
    for k in 2:nbin
        fk = f[k] / 1000
        W[k] = 10^((-3.64 * fk^(-0.8) +
                     6.5 * exp(-0.6 * (fk - 3.3)^2) -
                     0.001 * fk^4) / 20)^2
    end
    # MIRtoolbox `Bark` preset: band b covers `(edges[b−1], edges[b]]`
    # (edges[0] = 0); the number of bands is the first edge above the
    # Nyquist frequency
    e_ = _BARK_EDGES
    iedge = findfirst(e_ .> sr / 2)
    nch = iedge === nothing ? length(e_) : iedge
    # Schroeder et al. (1979) spreading matrix over the Bark bands
    spr = Matrix{Float64}(undef, nch, nch)
    for i in 1:nch
        for j in 1:nch
            d = (i - j) + 0.474
            spr[i, j] = 10^((15.81 + 7.5d - 17.5 * sqrt(1 + d^2)) / 10)
        end
    end
    # bin → band assignment: bin k goes to the first band whose upper
    # edge is ≥ f[k] (the cumulative grouping of the `Bark` post step)
    bandof = zeros(Int, nbin)
    for k in 1:nbin
        b = findfirst(e_[1:nch] .>= f[k])
        bandof[k] = b === nothing ? 0 : b
    end
    bins = [Int[] for _ in 1:nch]
    for k in 1:nbin
        b = bandof[k]
        b > 0 && push!(bins[b], k)
    end
    M = Matrix{Float64}(undef, nch, nfr)
    stf = fft_state(nfft)
    xp = stf.xp
    out = stf.out
    w = _window(:hamming, l)
    fill!(view(xp, (l+1):nfft), 0.0)
    for j in 1:nfr
        st = floor(Int, (j - 1) * h)
        s = @view x.data[st+1 : st+l]
        @inbounds for k in 1:l
            xp[k] = s[k] * w[k]
        end
        FFTW.mul!(out, stf.plan, xp)
        # power · Terhardt, grouped into Bark bands (linear domain)
        for b in 1:nch
            P = 0.0
            @inbounds for k in bins[b]
                o = out[k]
                P += (o.re * o.re + o.im * o.im) * W[k]
            end
            M[b, j] = P
        end
    end
    # masking (spreading) in the linear power domain, then dB — the
    # `mirspectrum` post steps run `Mask` before `dB`
    for j in 1:nfr
        M[:, j] = spr * M[:, j]
    end
    M .= 10 .* log10.(M .+ 1e-16)
    # resonance analysis along time
    nres = numpow2(max(nfr, round(Int, rate / minres)))
    # keep the bins up to (and including) the last one at or below `maxf`
    # (mirspectrum drops from the first bin strictly above `Max`)
    kmax = 0
    while kmax < (nres >> 1) && (kmax + 1) * rate / nres <= maxf
        kmax += 1
    end
    v = zeros(kmax + 1)
    padded = Vector{Float64}(undef, nres)
    for b in 1:nch
        # zero-pad the band's time curve to `nres` before the FFT (Julia's
        # `rfft(x, n)` takes `n` as the *dimension*, so padding is explicit)
        copyto!(padded, M[b, 1:min(nfr, nres)])
        padded[min(nfr, nres)+1 : end] .= 0
        A = rfft(padded)
        # unnormalised FFT, as in mirspectrum (`transf = fft(dj,N)`, the
        # `/(length(dj))` is commented out in the source)
        for k in 0:kmax
            fk = k * rate / nres
            wk = max(0, min(fk / 4, 1 - 0.3 * (fk - 4) / 6))
            v[k+1] += abs(A[k+1]) * wk
        end
    end
    # `NormalLength`: mirspectrum divides by `lg/sr`, where `lg` is the
    # sample span from the first frame start to the last frame end
    if nfr >= 1
        dur = (floor(Int, (nfr - 1) * h) + l - 1) / sr
        v ./= max(dur, 1e-16)
    end
    ff = (0:kmax) .* (rate / nres)
    return (v, ff)
end

# ===========================================================================
# miremotion — Eerola, Lartillot & Toiviainen (2009) MLR models
# ===========================================================================

"""
    Emotion

Result of [`emotion`](@ref): the three dimensions (Activity, Valence,
Tension) and the five basic concepts (Happy, Sad, Tender, Anger, Fear),
each a scalar in roughly the 0–10 range of the original study (the
MATLAB model warns that it is not calibrated).
"""
struct Emotion
    activity::Float64
    valence::Float64
    tension::Float64
    happy::Float64
    sad::Float64
    tender::Float64
    anger::Float64
    fear::Float64
end

"""
    emotion(x; activity=true, valence=true, tension=true,
            happy=true, sad=true, tender=true, anger=true, fear=true)
        -> Emotion

Emotion prediction (MIRtoolbox `miremotion`): the five-best-predictor
multiple linear regression (MLR) models of Eerola, Lartillot &
Toiviainen (2009, ISMIR), with the normalization constants and
coefficients transcribed verbatim from the MIRtoolbox source.

Features (MATLAB `miremotion` pipeline):
  * `rm` — framed RMS (0.046 s, 50 % hop);
  * `at` — onset attack times (filterbank-15 onsets, contrast 0.1);
  * `fpv` — amplitude of the strongest peak of the summary fluctuation
    spectrum ([`fluctuation_spectrum`](@ref));
  * `sc`, `ss`, `rg` — centroid, spread and roughness of the framed
    spectrum (0.046 s, 50 % hop);
  * `cp` — strongest chroma peak position (semitones, unwrapped
    chromagram); `kc` — best key strength; `mo` — mode
    (max major − max minor key strength);
  * `hc` — harmonic change detection function (flux of the tonal
    centroid of the chromagram);
  * `se` — entropy of the octave-collapsed spectrum (Min 40 Hz,
    Smooth 70, 1.5 s / 50 % hop frames);
  * `ns` — novelty of the framed spectrum (0.1 s / 50 % hop, Max
    5000 Hz, no normalisation);
  * `nt`, `nr` — novelty of the framed chromagram (0.2 s / 25 % hop),
    wrapped and unwrapped.
"""
function emotion(x::Signal; activity::Bool = true, valence::Bool = true,
                 tension::Bool = true, happy::Bool = true, sad::Bool = true,
                 tender::Bool = true, anger::Bool = true, fear::Bool = true)
    sr = x.sr
    N = length(x.data)

    # --- rm: framed RMS (0.046 s, 50 % hop) --------------------------------
    l = max(1, round(Int, 0.046 * sr))
    h = max(1, div(l, 2))
    nfr = max(0, div(N - l, h) + 1)
    rm = Vector{Float64}(undef, nfr)
    for j in 1:nfr
        r = @view x.data[(j-1)*h+1:(j-1)*h+l]
        rm[j] = sqrt(mean(r .^ 2))
    end
    rm_mean = mean(rm)
    rm_std = nfr > 1 ? std(rm) : NaN

    # --- at: onset attack times (filterbank 15, contrast 0.1) --------------
    o = mir_onsets(x; strategy = "Envelope", method = "Filter", fbank = 15,
                   fbanktype = "Gammatone", detect = true, contrast = 0.1,
                   threshold = 0.0, attack = true, decay = false)
    at_vals = o.times
    at_mean = isempty(at_vals) ? NaN : mean(o.attacks[1:length(at_vals)])

    # --- fpv: strongest peak of the summary fluctuation spectrum -----------
    fl, _ = fluctuation_spectrum(x)
    if length(fl) > 2
        pr = peaks(fl; total = 1, order = :amplitude)
        fpv_val = isempty(pr.val) ? NaN : pr.val[1]
    else
        fpv_val = NaN
    end
    fpv_mean = fpv_val

    # --- sc/ss/rg: framed spectrum features (0.046 s, 50 % hop) ------------
    S, _ = stft(x; fsize = 0.046, fhop = 0.5)
    S = S isa Matrix{Float64} ? S : Matrix{Float64}(S)
    S = S'                            # frames × bins
    fb = (0:size(S, 2)-1) * (sr / (2 * size(S, 2)))
    sc = Vector{Float64}(undef, size(S, 1))
    ss = Vector{Float64}(undef, size(S, 1))
    rg = Vector{Float64}(undef, size(S, 1))
    for j in 1:size(S, 1)
        a = S[j, :]
        sa = sum(a)
        sc[j] = sa > 0 ? sum(fb .* a) / sa : NaN
        if sa > 0
            ss[j] = sqrt(sum(a .* (fb .- sc[j])^2) / sa)
        else
            ss[j] = NaN
        end
        rg[j] = _frame_roughness(a, fb; cthr = 0.01)
    end
    sc_mean = mean(sc[!isnan.(sc)])
    ss_mean = mean(ss[!isnan.(ss)])
    rg_vals = rg[!isnan.(rg)]
    rg_mean = isempty(rg_vals) ? NaN : mean(rg_vals)
    rg_std = length(rg_vals) > 1 ? std(rg_vals) : NaN

    # --- chromagram features ------------------------------------------------
    ch, _ = chromagram(x; wrap = false, wth = 0.5, fmin = 100.0,
                       fmax = 5000.0, thr = 20.0, normal = Inf,
                       center = false, triangle = false)
    chm = ch isa Matrix{Float64} ? ch : Matrix{Float64}(ch)
    # strongest peak position per frame (semitones), then std over frames
    cp = Float64[]
    for j in 1:size(chm, 2)
        c = chm[:, j]
        mx = maximum(c)
        if mx > 0
            push!(cp, (argmax(c) - 1))
        end
    end
    cp_std = length(cp) > 1 ? std(cp) : NaN
    kc = _keystrength(x; wth = 0.5, triangle = false, transpose = 0)
    kc_vec = kc isa AbstractMatrix ? Float64.(vec(kc)) : Float64.(vec(kc))
    kc_mean = isempty(kc_vec) ? NaN : mean(kc_vec)
    mo_val = isempty(kc_vec) ? NaN :
        maximum(kc_vec[1:12]) - maximum(kc_vec[13:24])

    # --- hc: harmonic change detection function (chroma flux) --------------
    # per-frame chromagram with the mirhcdf default frame (0.743 s, 10 % hop)
    lch = max(1, round(Int, 0.743 * sr))
    hch = max(1, round(Int, 0.1 * lch))
    nchfr = max(0, div(N - lch, hch) + 1)
    Cch = Matrix{Float64}(undef, 12, nchfr)
    for j in 1:nchfr
        seg = Signal(x.data[(j-1)*hch+1:min(N, (j-1)*hch+lch)], sr)
        cj, _ = chromagram(seg; wrap = false, wth = 0.5, fmin = 100.0,
                           fmax = 5000.0, thr = 20.0, normal = Inf,
                           center = false, triangle = false)
        cj = cj isa Matrix{Float64} ? cj : Matrix{Float64}(cj)
        Cch[:, j] = cj[:, 1]
    end
    hcv, _ = hcdf(Cch; dt = hch / sr)
    hc_vals = hcv[!isnan.(hcv)]
    hc_mean = isempty(hc_vals) ? NaN : mean(hc_vals)

    # --- se: entropy of the collapsed spectrum (Min 40, Smooth 70,
    #         1.5 s / 50 % hop frames) ----------------------------------------
    ls = max(1, round(Int, 1.5 * sr))
    hs = max(1, div(ls, 2))
    nfs = max(0, div(N - ls, hs) + 1)
    se = Float64[]
    nffts = numpow2(ls)
    stf = fft_state(nffts)
    xp = stf.xp
    out = stf.out
    ws = _window(:hamming, ls)
    fill!(view(xp, (ls+1):nffts), 0.0)
    fs = (0:(nffts >> 1)) .* (sr / nffts)
    nb = 100                      # bins of the folded [40, 80) octave
    for j in 1:nfs
        seg = @view x.data[(j-1)*hs+1:(j-1)*hs+ls]
        @inbounds for k in 1:ls
            xp[k] = seg[k] * ws[k]
        end
        FFTW.mul!(out, stf.plan, xp)
        col = zeros(nb)
        for k in eachindex(fs)
            fk = fs[k]
            fk >= 40 || continue
            a = abs(out[k])                    # magnitude
            # fold into the [40, 80) octave (log axis, energy conserving)
            while fk >= 80
                fk /= 2
                a *= 2
            end
            b = Int(floor((fk - 40) / 40 * nb)) + 1
            col[clamp(b, 1, nb)] += a
        end
        if length(col) > 70
            col = _moving_avg(col, 70)
        end
        sc_ = sum(col)
        if sc_ > 0
            p = col ./ sc_
            p = p[p .> 0]
            push!(se, -sum(p .* log.(p)))
        end
    end
    se_vals = se[!isnan.(se)]
    se_mean = isempty(se_vals) ? NaN : mean(se_vals)

    # --- ns: novelty of the framed spectrum (0.1 s / 50 % hop, Max 5000) ---
    ns = _framed_novelty(x; fsize = 0.1, fhop = 0.5, maxf = 5000.0,
                         chroma = false, wrap = false)
    ns_vals = ns[!isnan.(ns)]
    ns_mean = isempty(ns_vals) ? NaN : mean(ns_vals)

    # --- nt / nr: novelty of the framed chromagram (0.2 s / 25 % hop) ------
    nt = _framed_novelty(x; fsize = 0.2, fhop = 0.25, chroma = true,
                         wrap = true)
    nt_vals = nt[!isnan.(nt)]
    nt_mean = isempty(nt_vals) ? NaN : mean(nt_vals)
    nr = _framed_novelty(x; fsize = 0.2, fhop = 0.25, chroma = true,
                         wrap = false)
    nr_vals = nr[!isnan.(nr)]
    nr_mean = isempty(nr_vals) ? NaN : mean(nr_vals)

    # --- MLR models (MIRtoolbox `miremotion` coefficients) -----------------
    _n(v) = isnan(v) ? NaN : v
    E = Emotion(
        activity && _mlr_valid([rm_mean, fpv_mean, sc_mean, ss_mean,
                                se_mean]) ?
            0.6664 * _n((rm_mean - 0.0559) / 0.0337) +
            0.6099 * _n((fpv_mean - 13270.1836) / 10790.655) +
            0.4486 * _n((sc_mean - 1677.7) / 570.34) +
            (-0.4639) * _n((ss_mean - (250.5574 * 22.88)) /
                           (205.3147 * 22.88)) +
            0.7056 * _n((se_mean - 0.954) / 0.0258) + 5.4861 : NaN,
        valence && _mlr_valid([rm_std, fpv_mean, kc_mean, mo_val,
                               ns_mean]) ?
            (-0.3161) * _n((rm_std - 0.024254) / 0.015667) +
            0.6099 * _n((fpv_mean - 13270.1836) / 10790.655) +
            0.8802 * _n((kc_mean - 0.5123) / 0.091953) +
            0.4565 * _n((mo_val - (-0.0019958)) / 0.048664) +
            0.4015 * _n((ns_mean - 131.9503) / 47.6463) + 5.2749 : NaN,
        tension && _mlr_valid([rm_std, fpv_mean, kc_mean, hc_mean,
                               nr_mean]) ?
            0.5382 * _n((rm_std - 0.024254) / 0.015667) +
            (-0.5406) * _n((fpv_mean - 13270.1836) / 10790.655) +
            (-0.6808) * _n((kc_mean - 0.5124) / 0.092) +
            0.8629 * _n((hc_mean - 0.2962) / 0.0459) +
            (-0.5958) * _n((nr_mean - 71.8426) / 46.9246) + 5.4679 : NaN,
        happy && _mlr_valid([fpv_mean, ss_mean, cp_std, kc_mean,
                             mo_val]) ?
            0.7438 * _n((fpv_mean - 13270.1836) / 10790.655) +
            (-0.3965) * _n((ss_mean - 250.5574) / 205.3147) +
            0.4047 * _n((cp_std - 8.5321) / 2.5899) +
            0.7780 * _n((kc_mean - 0.5124) / 0.092) +
            0.6220 * _n((mo_val - (-0.002)) / 0.0487) + 2.6166 : NaN,
        sad && _mlr_valid([ss_mean, cp_std, mo_val, hc_mean, nt_mean]) ?
            0.4324 * _n((ss_mean - 250.5574) / 205.3147) +
            (-0.3137) * _n((cp_std - 8.5321) / 2.5899) +
            (-0.5201) * _n((mo_val - (-0.0020)) / 0.0487) +
            (-0.6017) * _n((hc_mean - 0.2962) / 0.0459) +
            0.4493 * _n((nt_mean - 42.2022) / 36.7782) + 2.9756 : NaN,
        tender && _mlr_valid([sc_mean, rg_std, kc_mean, hc_mean,
                              ns_mean]) ?
            (-0.2709) * _n((sc_mean - 1677.7106) / 570.3432) +
            (-0.4904) * _n((rg_std - 85.9387) / 106.0767) +
            0.5192 * _n((kc_mean - 0.5124) / 0.0920) +
            (-0.3995) * _n((hc_mean - 0.2962) / 0.0459) +
            0.3391 * _n((ns_mean - 131.9503) / 47.6463) + 2.9756 : NaN,
        anger && _mlr_valid([rg_mean, kc_mean, se_mean, nr_mean]) ?
            0.5517 * _n((rg_mean - 85.9387) / 106.0767) +
            (-0.5802) * _n((kc_mean - 0.5124) / 0.092) +
            0.2821 * _n((se_mean - 0.954) / 0.0258) +
            (-0.2971) * _n((nr_mean - 71.8426) / 46.9246) + 1.9767 : NaN,
        fear && _mlr_valid([rm_std, at_mean, fpv_mean, kc_mean,
                            mo_val]) ?
            0.4069 * _n((rm_std - 0.0243) / 0.0157) +
            (-0.6388) * _n((at_mean - 0.0707) / 0.015689218536423) +
            (-0.2538) * _n((fpv_mean - 13270.1836) / 10790.655) +
            (-0.9860) * _n((kc_mean - 0.5124) / 0.0920) +
            (-0.3144) * _n((mo_val - (-0.0019958)) / 0.048663550639094) +
            2.7847 : NaN,
    )
    return E
end

# true when all predictors are finite
function _mlr_valid(vs)
    return all(!isnan, vs)
end

# Sethares roughness of one spectrum frame (peak pairs, Plomp curve)
function _frame_roughness(a, f; cthr::Real = 0.01)
    rn = _local_norm(a)
    pk = findall(i -> i > 1 && i < length(rn) &&
                      rn[i] > rn[i-1] && rn[i] >= rn[i+1] &&
                      rn[i] > cthr, eachindex(rn))
    N = length(pk)
    N < 2 && return 0.0
    pf = f[pk]
    pv = a[pk]
    b1 = 3.51; b2 = 5.75; xstar = 0.24; s1 = 0.0207; s2 = 18.96
    rg = 0.0
    @inbounds for i in 1:(N - 1)
        fi = pf[i]; vi = pv[i]
        for j in (i + 1):N
            fj = pf[j]; vj = pv[j]
            Sij = xstar / (s1 * min(fi, fj) + s2)
            pd = exp(-b1 * Sij * abs(fj - fi)) -
                 exp(-b2 * Sij * abs(fj - fi))
            rg += vi * vj * pd
        end
    end
    return rg
end

# novelty of the framed spectrum (or framed chromagram)
function _framed_novelty(x::Signal; fsize::Real, fhop::Real,
                         maxf::Real = 5000.0, chroma::Bool = false,
                         wrap::Bool = false)
    sr = x.sr
    l = max(1, round(Int, fsize * sr))
    h = max(1, round(Int, fhop * l))
    N = length(x.data)
    nfr = max(0, div(N - l, h) + 1)
    if nfr < 3
        return Float64[]
    end
    if chroma
        V = Matrix{Float64}(undef, 12, nfr)
        for j in 1:nfr
            seg = Signal(x.data[(j-1)*h+1:min(N, (j-1)*h+l)], sr)
            cj, _ = chromagram(seg; wrap = wrap, wth = 0.5, fmin = 100.0,
                               fmax = 5000.0, thr = 20.0, normal = Inf,
                               center = false, triangle = false)
            cj = cj isa Matrix{Float64} ? cj : Matrix{Float64}(cj)
            V[:, j] = cj[:, 1]
        end
    else
        nfft = numpow2(l)
        stf = fft_state(nfft)
        xp = stf.xp
        out = stf.out
        ws = _window(:hamming, l)
        fill!(view(xp, (l+1):nfft), 0.0)
        nbin = nfft >> 1 + 1
        m = (0:nbin-1) .* (sr / nfft) .<= maxf
        V = Matrix{Float64}(undef, count(m), nfr)
        for j in 1:nfr
            seg = @view x.data[(j-1)*h+1:min(N, (j-1)*h+l)]
            @inbounds for k in 1:l
                xp[k] = seg[k] * ws[k]
            end
            FFTW.mul!(out, stf.plan, xp)
            V[:, j] = abs.(out[m])
        end
    end
    D = _simmatrix_core(V; distance = :cosine, K = Inf, view = :standard,
                        half = false, dissimilar = false,
                        simf = "exponential")
    sc = _algo_inf(D)
    return Float64.(vec(sc))
end

# moving average (MATLAB `smooth`/moving-average semantics)
function _moving_avg(v, n)
    m = length(v)
    out = similar(v)
    for i in 1:m
        a = max(1, i - div(n, 2))
        b = min(m, i + div(n, 2))
        out[i] = mean(v[a:b])
    end
    return out
end

# ===========================================================================
# mirtemporary
# ===========================================================================

const _MIR_TEMPORARY = Ref{Any}(nothing)

"""
    temporary(x)

Store `x` in the toolbox temporary (MIRtoolbox `mirtemporary`): a
persistent holder used to pass data between operators.

    temporary()

Retrieve the last stored value.
"""
function temporary(x)
    _MIR_TEMPORARY[] = x
    return x
end

temporary() = _MIR_TEMPORARY[]
