# Eerola.jl — MIRtoolbox fluctuation / tonal-change operators:
#   mirhcdf (hcdf), mirfluctuation (fluctuation_spectrum, the resonance
#   analysis of Pampalk et al.), mirtemporary (temporary).
#
# These feed the `features` (mirfeatures) battery. The 2009 Eerola
# emotion model (miremotion) is intentionally not ported — it is not
# calibrated; use `emotion_pt` (miremotionPT) instead.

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
