# AudFilterbank.jl — aud.filterbank (MATLAB-faithful port)
#
#  - Gammatone  : Patterson-Holdworth ERB filterbank (Slaney's ERBFilters,
#                 4 cascaded 2nd-order sections per channel)
#  - 2Channels  : butter(4,[70 1000]) bandpass  /  bandpass -> halfwave ->
#                 butter highpass/bandpass
#  - Manual     : presel variants Scheirer / Klapuri / Mel / Bark
#                 (elliptic filterbank via sig_filterbank_iir)

"""
    gammatone_filter(x, sr, nch; lowF=50, ch=0) -> y

Gammatone (ERB) filterbank — faithful port of the `ERBFilters` function in
MATLAB `+aud/filterbank.m` (Patterson-Holdworth, Slaney's Auditory Toolbox).

`cf` — center frequencies (descending, high→low) on the ERB scale between
`sr/2` and `lowF`; output channels are returned in ascending frequency
order (channel 1 = lowest `cf`), matching MATLAB's channel-order reversal.
Each output channel is a cascade of four second-order `df2t` sections that
all share the same *denominator* `[1 B1 B2]` (the resonant pole pair) and
use the numerators `[T/g A11/g 0]`, `[T A12 0]`, `[T A13 0]`, `[T A14 0]`
(the first section scaled by `1/gain`).

`halfwave=true` applies the half-wave rectification (absolute value) to the
output in the same pass — bit-identical to `abs.(gammatone_filter(...))`,
used by the tempo pipeline.
"""
function gammatone_filter(x::AbstractVector{Elt}, sr::Real, nch::Int;
                          lowF::Real = 50, ch::Int = 0,
                          halfwave::Bool = false) where Elt<:Real
    T = 1.0 / sr
    EarQ = 9.26449
    minBW = 24.7
    cf = -(EarQ * minBW) .+
         exp.(((1:nch) .* (-log(sr / 2 + EarQ * minBW) + log(lowF + EarQ * minBW))) / nch) *
         (sr / 2 + EarQ * minBW)
    ERB = cf / EarQ .+ minBW
    B = 1.019 * 2 * π * ERB
    BT = B * T
    c = cos.(2 * cf * π * T)
    s = sin.(2 * cf * π * T)
    eBT = exp.(BT)
    B1 = -2c ./ eBT
    B2 = exp.(-2BT)
    s1 = sqrt(3 + 2^1.5)
    s2 = sqrt(3 - 2^1.5)
    A11 = -(2T * c ./ eBT .+ 2s1 * T * s ./ eBT) / 2
    A12 = -(2T * c ./ eBT .- 2s1 * T * s ./ eBT) / 2
    A13 = -(2T * c ./ eBT .+ 2s2 * T * s ./ eBT) / 2
    A14 = -(2T * c ./ eBT .- 2s2 * T * s ./ eBT) / 2
    e4i = exp.(4im * cf * π * T)
    eB2i = exp.(-BT .+ 2im * cf * π * T)
    num1 = -2 * e4i * T .+ 2eB2i .* T .* (c .- s2 .* s)
    num2 = -2 * e4i * T .+ 2eB2i .* T .* (c .+ s2 .* s)
    num3 = -2 * e4i * T .+ 2eB2i .* T .* (c .- s1 .* s)
    num4 = -2 * e4i * T .+ 2eB2i .* T .* (c .+ s1 .* s)
    den = (-2 ./ exp.(2BT) .- 2 * e4i .+ 2(1 .+ e4i) ./ eBT) .^ 4
    gain = abs.(num1 .* num2 .* num3 .* num4 ./ den)
    chans = ch == 0 ? (1:nch) : ch
    y = zeros(length(x), length(chans))
    # Channels are independent; each one is a single fused 4-section pass
    # over the input, so the channel loop parallelises cleanly (the result
    # is bit-identical to the serial loop for any thread count).
    nt = Threads.nthreads()
    if nt > 1
        @sync @threads for i in 1:length(chans)
            # NB: the local below must not reuse a name assigned anywhere in
            # this function (e.g. `ci` in the serial branch) — such a name is
            # captured by the @threads task closure and shared between tasks,
            # which would be a data race.
            civ = nch - chans[i] + 1            # revert the channel order
            _gammatone4!(view(y, :, i), x, B1[civ], B2[civ],
                         A11[civ], A12[civ], A13[civ], A14[civ], gain[civ], T;
                         halfwave = halfwave)
        end
    else
        for (i, k) in enumerate(chans)
            ci = nch - k + 1                    # revert the channel order
            _gammatone4!(view(y, :, i), x, B1[ci], B2[ci],
                         A11[ci], A12[ci], A13[ci], A14[ci], gain[ci], T;
                         halfwave = halfwave)
        end
    end
    return y
end

# Single-pass, fused cascade of the four 2nd-order `df2t` sections of one
# gammatone channel, writing the (optionally half-wave rectified) output
# column in place. Bit-identical to the four sequential calls
# `df2t_filter(x, bb, aa1)`, `df2t_filter(., bb, aa2)`, `df2t_filter(., bb,
# aa3)`, `df2t_filter(., bb, aa4)` with `bb = [1 B1 B2]` and
# `aa1 = [T/g A11/g 0]`, `aa2 = [T A12 0]`, `aa3 = [T A13 0]`,
# `aa4 = [T A14 0]`: all four sections share the *denominator* `bb`
# (the resonant pole pair, a[1] = 1.0) and use the corresponding `aa*`
# vector as *numerator* (note the roles: in the Julia
# `df2t_filter(x, a, b)` call `bb` is `a` and `aa*` is `b`; the variable
# names follow the MATLAB `dfilt.df2t(b, a)` convention). The normalised
# coefficients are derived with exactly the arithmetic of
# `_df2t2_filter` — `a1 = B1/1.0`, `a2 = B2/1.0`, section 1: `b0 =
# (T/g)/1.0`, `b1 = (A11/g)/1.0`, sections 2-4: `b0 = T/1.0`,
# `b1 = A1j/1.0`, all `b2 = 0.0/1.0` (division by 1.0 is exact, so the
# only roundings are the array-element computations themselves) — and each
# sample runs through the same operations in the same association order.
# It streams the input once per channel instead of four times (five with
# the final column copy) and keeps one loop-carried dependency chain
# instead of four — hence the ~5x speedup.
function _gammatone4!(y, x::AbstractVector{Elt}, B1v, B2v, A11v, A12v, A13v,
                      A14v, g, Ts; halfwave) where Elt
    p1 = B1v                      # a[2] / a[1]  (a[1] = 1.0)
    p2 = B2v                      # a[3] / a[1]
    b01 = Ts / g                  # aa1[1] = T/gain[ci]
    b11 = A11v / g                # aa1[2] = A11[ci]/gain[ci]
    s11 = 0.0; s21 = 0.0
    s12 = 0.0; s22 = 0.0
    s13 = 0.0; s23 = 0.0
    s14 = 0.0; s24 = 0.0
    @inbounds for n in eachindex(x)
        xn = x[n]
        y1 = b01 * xn + s11
        s11 = b11 * xn - p1 * y1 + s21
        s21 = 0.0 * xn - p2 * y1 + 0.0
        y2 = Ts * y1 + s12
        s12 = A12v * y1 - p1 * y2 + s22
        s22 = 0.0 * y1 - p2 * y2 + 0.0
        y3 = Ts * y2 + s13
        s13 = A13v * y2 - p1 * y3 + s23
        s23 = 0.0 * y2 - p2 * y3 + 0.0
        y4 = Ts * y3 + s14
        s14 = A14v * y3 - p1 * y4 + s24
        s24 = 0.0 * y3 - p2 * y4 + 0.0
        y[n] = halfwave ? abs(y4) : y4
    end
    return y
end

"""
    twochannel_filter(x, sr; ch=0) -> y

`aud.filterbank` '2Channels' variant: channel 1 = 4th-order butter bandpass
[70 1000] Hz; channel 2 = same bandpass, half-wave rectified, then
highpass `butter(2, 1000 Hz, 'high')` (fs<20000) or bandpass
`butter(2, [1000 10000])` (fs>=20000).
"""
function twochannel_filter(x::AbstractVector{<:Real}, sr::Real; ch::Int = 0)
    bl, al = butter_ba(4, [70.0, 1000.0] / sr * 2, 3)
    if sr < 20000
        bh, ah = butter_ba(2, 1000.0 / sr * 2, 2)
    else
        bh, ah = butter_ba(2, [1000.0, 10000.0] / sr * 2, 3)
    end
    chans = ch == 0 ? (1:2) : ch
    y = zeros(length(x), length(chans))
    # Channels 1 and 2 share the 4th-order band-pass: compute it once and
    # reuse it (bit-identical to filtering each channel separately, saves
    # four IIR passes over the whole signal when both channels are asked).
    bp = nothing
    for (i, k) in enumerate(chans)
        # df2t_filter(x, a=denominator, b=numerator); butter_ba returns (b, a)
        if bp === nothing
            bp = df2t_filter(x, al, bl)
        end
        if k == 1
            y[:, i] = bp
        else
            yk = copy(bp)
            @. yk = max(yk, 0.0)
            y[:, i] = df2t_filter(yk, ah, bh)
        end
    end
    return y
end

"""
    aud_filterbank(x::Signal; nch=10, filtertype=:Gammatone, lowF=50,
                   presel="", ch=0, order=4) -> Matrix{Float64}

MATLAB-faithful `aud.filterbank`. Returns the unframed channel matrix
(nsamples × nchan).

- `filtertype=:Gammatone` — ERB gammatone bank, `nch` channels from `lowF`
  up to Nyquist (default 50 Hz, matching MATLAB).
- `filtertype=:2Channels` — the 2-channel variant.
- `presel` — preset cutoff banks routed to the manual (elliptic) filterbank:
  `"Scheirer"`, `"Klapuri"`, `"Mel"` (overlap 2), `"Bark"`.
"""
function aud_filterbank(x::Signal; nch::Int = 10, filtertype::Symbol = :Gammatone,
                        lowF::Int = 50, presel::AbstractString = "", ch::Int = 0,
                        order::Int = 4)
    sr = Float64(x.sr)
    if presel == "Scheirer"
        return sig_filterbank_iir(x.data, sr, [-Inf, 200.0, 400.0, 800.0,
                                               1600.0, 3200.0, Inf];
                                  order = order, overlap = 1, ch = ch)
    elseif presel == "Klapuri"
        freqi = 44 * (2.0 .^ vcat(0:2, (9 .+ (0:17)) / 3))
        return sig_filterbank_iir(x.data, sr, freqi; order = order, overlap = 1, ch = ch)
    elseif presel == "Mel"
        lowestFrequency = 133.3333
        linearFilters = 13
        linearSpacing = 66.66666666
        logFilters = 27
        logSpacing = 1.0711703
        totalFilters = linearFilters + logFilters
        freqi = lowestFrequency .+ (0:linearFilters-1) * linearSpacing
        freqi = [freqi; zeros(totalFilters + 2 - length(freqi))]
        freqi[linearFilters + 1:totalFilters + 2] =
            freqi[linearFilters] * logSpacing .^ (1:logFilters + 2)
        return sig_filterbank_iir(x.data, sr, freqi; order = order, overlap = 2, ch = ch)
    elseif presel == "Bark"
        freqi = [10, 20, 30, 40, 51, 63, 77, 92, 108, 127, 148, 172, 200, 232,
                 270, 315, 370, 440, 530, 640, 770, 950, 1200, 1550] * 10
        return sig_filterbank_iir(x.data, sr, freqi; order = order, overlap = 1, ch = ch)
    elseif filtertype == :Gammatone
        return gammatone_filter(x.data, sr, nch; lowF = lowF, ch = ch)
    elseif filtertype == Symbol("2Channels")   # digit-initial: `:2Channels` is not a symbol literal
        return twochannel_filter(x.data, sr; ch = ch)
    else
        error("aud.filterbank: unknown filtertype $filtertype")
    end
end

"""
    aud_flux(x::Signal; fsize=0.05, fhop=0.5, cutoff=[-Inf 50*2.^(0:1:8) Inf],
             order=2, sb=:Manual, nch=10, lowF=50, dist=:euclidean,
             inc=false) -> Matrix{Float64}

MATLAB `aud.flux`: sub-band decomposition (default: the 10-channel manual
elliptic filterbank `[-Inf 50*2.^(0:1:8) Inf]`, order 2; `sb` selects
`:Gammatone` or `:2Channels`), framing (Hamming applied in the spectrum
step), per-channel magnitude spectrum (Hamming, zero-padded to 2^nextpow2),
and the frame-to-frame spectral flux per channel.

`dist` (MATLAB `Dist`) is `:euclidean` (default, `pdist(...,'euclidean')`
semantics) or `:city` (city-block / L1); `inc` (MATLAB `Inc`) restricts
each per-bin difference to its positive part.
Returns `(nframes-1) × nchan`.
"""
function aud_flux(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
                  cutoff = vcat(-Inf, 50.0 * 2.0 .^ (0:1:8), Inf), order::Int = 2,
                  sb::Symbol = :Manual, nch::Int = 10, lowF::Int = 50,
                  dist::Symbol = :euclidean, inc::Bool = false)
    sr = Float64(x.sr)
    if sb == :Manual
        fb = sig_filterbank_iir(x.data, sr, cutoff; order = order)
    elseif sb == :Gammatone
        fb = gammatone_filter(x.data, sr, nch; lowF = lowF)
    else
        fb = twochannel_filter(x.data, sr)
    end
    # MATLAB `sig.frame`: hop from the *unfloored* frame length (see `frame`).
    h = fhop * (fsize * sr)
    l = floor(Int, fsize * sr)
    nfr = nframes(length(x.data), l, h)
    nfft = numpow2(l)
    w = _window(:hamming, l)
    nout = size(fb, 2)
    S = zeros(nfft >> 1 + 1, nfr, nout)
    starts = framestarts(nfr, h)
    xp = zeros(nfft)                       # one buffer, reused every frame
    @inbounds for (k, ch) in enumerate(1:nout)
        for i in 1:nfr
            st = starts[i]
            n = min(l, size(fb, 1) - st)      # zero-pad short frames
            for a in 1:n
                xp[a] = fb[st + a, ch] * w[a]
            end
            for a in (n + 1):nfft
                xp[a] = 0.0
            end
            S[:, i, k] = abs.(rfft(xp))
        end
    end
    nflux = nfr - 1
    nb = size(S, 1)
    v = zeros(nflux, nout)
    @inbounds @views for k in 1:nout
        for i in 1:nflux
            a, b = S[:, i, k], S[:, i+1, k]
            if inc
                # one-sided (positive-part) distance, per bin
                s = 0.0
                for j in 1:nb
                    d = b[j] - a[j]
                    s += d > 0 ? (dist == :city ? d : d * d) : 0.0
                end
                v[i, k] = dist == :city ? s : sqrt(s)
            elseif dist == :city
                s = 0.0
                for j in 1:nb
                    s += abs(b[j] - a[j])
                end
                v[i, k] = s
            else
                d = b .- a
                v[i, k] = sqrt(sum(d .^ 2))
            end
        end
    end
    return v
end
