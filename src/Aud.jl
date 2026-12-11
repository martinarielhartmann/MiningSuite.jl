# Aud.jl — audio operators (transcription of aud.* operators)

"""
    roughness(x; meth=:sethares, cthr=0.01, normal=false, omin=false)

Roughness (aud.roughness): the Sethares/Vassilakis spectral roughness.
Detects spectral peaks and accumulates the pairwise dissonance between all
peak pairs using the Plomp roughness curve:

    s_ij = xstar / (s1 * min(f_i, f_j) + s2)          (lower triangle only)
    d_ij = exp(-b1*s_ij*|f_i - f_j|) - exp(-b2*s_ij*|f_i - f_j|)

    Sethares:      R = sum_{i<j} v_i v_j d_ij
    Vassilakis:    R = sum_{i<j} (v_i v_j)^.1 * .5 * (2 v_j/(v_i+v_j))^3.11 * d_ij

Optionally normalised by the total spectral energy (`normal`).
"""
function roughness(x::Signal; meth::Symbol = :sethares, cthr::Real = 0.01,
                   normal::Bool = false, omin::Bool = false)
    S, f = spectrum(x)
    pr = peaks(S, xaxis = f, contrast = cthr)
    N = length(pr.index)
    if N < 2
        return 0.0
    end
    pf = f[pr.index]
    pv = S[pr.index]                       # original (linear) peak magnitudes
    rg = roughness_peaks(pf, pv; meth = meth, omin = omin)
    if normal
        rg = rg / sum(S .^ 2)
    end
    return rg
end

"""
    roughness_peaks(pf, pv; meth=:sethares, omin=false)

Sethares/Vassilakis roughness from a peak list (positions in Hz, linear
magnitudes). The core of [`roughness`](@ref), also used per-frame by the
`features` battery. MATLAB builds the N x N pairwise matrices and sums the
*lower* triangle (`tril`), so each unordered pair {i, j}, i < j, is counted
exactly once (the diagonal contributes exp(0) - exp(0) = 0). The vassilakis
term is asymmetric in (v1, v2) = (column value, row value): for the kept
entry (row j, col i) that is (v1, v2) = (pv[i], pv[j]). The explicit
O(N^2/2) loop reproduces sum(tril(rj)) without materialising the N x N
matrices (~7x faster, same result to rounding).
"""
function roughness_peaks(pf, pv; meth::Symbol = :sethares, omin::Bool = false)
    N = length(pf)
    N < 2 && return 0.0
    b1 = 3.51; b2 = 5.75; xstar = 0.24; s1 = 0.0207; s2 = 18.96
    rg = 0.0
    # The cost is dominated by the 2·(N-1) exp() calls per pair (libm-bound,
    # not vectorisable), so a plain scalar double loop over the lower triangle
    # is already optimal; no temporaries.
    @inbounds for i in 1:(N - 1)
        fi = pf[i]; vi = pv[i]
        for j in (i + 1):N
            fj = pf[j]; vj = pv[j]
            Sij = xstar / (s1 * min(fi, fj) + s2)
            pd  = exp(-b1 * Sij * abs(fj - fi)) - exp(-b2 * Sij * abs(fj - fi))
            if meth == :sethares
                rg += (omin ? min(vi, vj) : vi * vj) * pd
            else   # :vassilakis  (v1 = vi, v2 = vj, per the tril entry above)
                rg += (vi * vj)^0.1 * 0.5 * (2vj / (vi + vj))^3.11 * pd
            end
        end
    end
    return rg
end

"""
    audenvelope(x; ...)

aud.envelope: alias for [`envelope`](@ref) (the sig.envelope operator, which
aud.envelope delegates to).
"""
audenvelope(x; kw...) = envelope(x; kw...)

# ---------------------------------------------------------------------------
# pulseclarity — the MATLAB-faithful pipeline
# ---------------------------------------------------------------------------
#
# MATLAB `aud.pulseclarity` / `mus.pulseclarity` (R2026a) compute, with the
# default `MaxAutocor` strategy, the maximum of the autocorrelation curve
# produced by the `aud.tempo` pipeline on an `aud.events` novelty curve:
#
#  `Method='Spectro'` (the default):
#   1. `sig.spectrum(x, 'FrameSize', 0.1, 'FrameHop', 0.1, 'Window',
#      'hanning', 'dB', 'Power', 1)`: hanning-windowed, power-of-two
#      zero-padded short-time power spectrum. Note: in `sig/envelope/init.m`
#      the `'dB'` key sits on a line that itself starts with `...` after a
#      line ending in `...`; R2026a's parser swallows the first token of
#      such a line, so the inner `sig.spectrum` call is in fact made
#      *without* `'dB'` — the envelope holds the linear power spectrum and
#      the novelty is computed from it (verified to machine precision
#      against the R2026a `ref/*_pulse.h5` novelty curves);
#   2. the `aud.events` post-processing: the first difference per bin
#      (`Diff`, 1 — inherited from `aud.tempo`'s default), the `Lambda`
#      scaling, the optional `Smooth`, the sum over the frequency bins
#      (`Sum`, 'Before') and the normalisation to unit maximum absolute
#      value (`Normal`, 1);
#   3. the `sig.autocor` of the novelty curve over `[60/Max, 60/Min]` s
#      ('coeff' normalisation, no window) with the MIRautocor enhancement
#      (`Enhanced` — empty by default, i.e. no enhancement);
#   4. (mus.pulseclarity) the resonance weighting (`Resonance`, default
#      'ToiviainenSnyder');
#   5. the pulse clarity is the **maximum** of the (weighted) curve.
#
#  `Method='Filter'`:
#   1. the `aud.filterbank` (default 20-channel 'Scheirer' — the preset is
#      the 5-channel elliptic bank; 'Gammatone' uses `Filterbank` channels);
#   2. the per-channel envelope `max(0, filtfilt(|y|))` with the first-order
#      IIR (tau = 0.02 s, full rate);
#   3. the mu-law rescale `log(1+mu*x)/log(1+mu)` (`Mu`, default 100);
#   4. the per-channel first difference + `Lambda` scaling, the optional
#      `Smooth`, the sum over channels and the unit-max absolute value
#      normalisation;
#   5.-7. as above.
#
# Note: when both `Diff` and `HalfwaveDiff` are non-zero, MATLAB's second
# `aud.envelope(o,'HalfwaveDiff',...)` call is a no-op (the envelope already
# carries the `diff` flag set by the `Diff` call), so the rectification is
# dropped and the plain difference is used — reproduced here.

# `sig.envelope` `Smooth` (after.m): `filter(ones(1,n),1,[x;zeros(n,1)])`,
# keeping samples `ceil(n/2)+1 .. N+n-floor(n/2)` — the length is preserved;
# a causal moving *sum* (unnormalised) with centred alignment and a
# zero-padded tail, applied along the time axis of each frequency row
# (verified against R2026a, chord/ragtime `M_sm` novelty).
function _envelope_smooth(d::AbstractMatrix{<:Real}; n::Integer)
    nb, N = size(d)
    out = similar(d, Float64)
    cs = Vector{Float64}(undef, N + n)
    lo = n - n ÷ 2                        # ceil(n/2)
    for i in 1:nb
        @inbounds for j in 1:N
            cs[j] = d[i, j]
        end
        @inbounds for j in (N + 1):(N + n)
            cs[j] = 0.0
        end
        csum = 0.0
        @inbounds for k in 1:(N + n)
            csum += cs[k]
            cs[k] = csum
        end
        @inbounds for j in 1:N
            k = j + lo
            out[i, j] = cs[k] - (k >= n + 1 ? cs[k - n] : 0.0)
        end
    end
    return out
end

# The `aud.events` novelty curve for `Method='Spectro'` (see the module note
# above): returns the normalised novelty and its sampling rate (Hz).
function _pc_novelty_spectro(x::Signal; fsize::Real = 0.1, fhop::Real = 0.1,
                             diff::Integer = 1, hwd::Integer = 0,
                             lambda::Real = 1.0, smooth::Integer = 0)
    sr = Float64(x.sr)
    l = floor(Int, fsize * sr)
    l < 2 && return Float64[], sr
    # MATLAB `sig.frame`: hop from the *unfloored* frame length (see `frame`).
    h = fhop * (fsize * sr)
    h < 1 && return Float64[], sr
    S, _ = stft(x, fsize = fsize, fhop = fhop, window = :hann, power = true)
    # linear power spectrum (the 'dB' key is swallowed by R2026a's parser —
    # see the module note above); a global scale is irrelevant here because
    # every subsequent step (diff, sum) is linear and the curve is
    # normalised by its maximum absolute value
    d = copy(S)
    nfr = size(d, 2)
    if diff != 0 && nfr > 1
        if hwd != 0
            d = d[:, 2:end] .- d[:, 1:end - 1]   # rectification dropped (see note)
        else
            d = d[:, 2:end] .- d[:, 1:end - 1]
        end
    elseif hwd != 0 && nfr > 1
        d = max.(d[:, 2:end] .- d[:, 1:end - 1], 0.0)
    end
    # the Lambda scaling (a pure scale factor — cancelled by the normalisation)
    if lambda != 1
        d = d .* ((1 - lambda) + lambda * (sr / h) / 10)
    end
    if smooth > 0
        d = _envelope_smooth(d; n = Int(smooth))
    end
    nov = sum(d, dims = 1)[:]              # 'Sum', 'Before' (over the bins)
    rate = sr / h
    mx = maximum(abs.(nov))
    mx > 0 && (nov ./= mx)                 # 'Normal', 1
    return nov, rate
end

# The `aud.events` novelty curve for `Method='Filter'` (see the module note
# above).
function _pc_novelty_filter(x::Signal; fb::Integer = 20,
                            fbtype::AbstractString = "Scheirer",
                            mu::Integer = 100, diff::Integer = 1,
                            hwd::Integer = 0, lambda::Real = 1.0,
                            smooth::Integer = 0)
    sr = Float64(x.sr)
    if fbtype == "Gammatone"
        y = gammatone_filter(x.data, sr, fb; lowF = 50)
    else
        y = aud_filterbank(x; presel = fbtype)
    end
    # per-channel envelope: max(0, filtfilt(|y|)), first-order IIR, tau = 0.02 s
    tau = 0.02
    a2 = exp(-1 / (tau * sr))
    b1 = 1 - a2
    nch = size(y, 2)
    @inbounds for k in 1:nch
        y[:, k] = max.(filtfilt1(abs.(y[:, k]), a2, b1), 0.0)
    end
    # the filterbank output is (time x channels); transpose to (channels x
    # time) so the steps below follow the same convention as the Spectro path
    # (rows = channels, columns = time).
    y = y'
    # the mu-law rescale (aud.envelope `Mu`, default 100 in pulseclarity)
    if mu > 0
        @. y = log1p(mu * y) / log1p(mu)
    end
    n = size(y, 2)
    if diff != 0 && n > 1
        if hwd != 0
            y = y[:, 2:end] .- y[:, 1:end - 1]   # rectification dropped (see note)
        else
            y = y[:, 2:end] .- y[:, 1:end - 1]
        end
    elseif hwd != 0 && n > 1
        y = max.(y[:, 2:end] .- y[:, 1:end - 1], 0.0)
    end
    if lambda != 1
        y = y .* ((1 - lambda) + lambda * sr / 10)
    end
    if smooth > 0
        y = _envelope_smooth(y; n = Int(smooth))
    end
    nov = sum(y, dims = 1)[:]              # 'Sum', 'Before' (over the channels)
    mx = maximum(abs.(nov))
    mx > 0 && (nov ./= mx)                 # 'Normal', 1
    return nov, sr
end

"""
    _pulseclarity_core(x::Signal; method="Spectro", fb=20,
                       fbtype="Scheirer", mu=100, diff=1, hwd=0,
                       lambda=1.0, smooth=0, fsize=0.1, fhop=0.1,
                       mi=40, ma=200, enh=Int[], reso=0)
        -> (pc, ac, lags)

The MATLAB-faithful `aud.pulseclarity` / `mus.pulseclarity` pipeline (the
`MaxAutocor` strategy; see the module note above). `mi`/`ma` are the tempo
range in BPM (MATLAB `Min`/`Max`, default 40/200); `fhop` is the frame hop as
a ratio of the frame length (the MATLAB `FrameHop` default unit); `enh` is
the `Enhanced` option (a vector of factors, `1` for the MATLAB keydefault
`2:10`, `0`/empty for none); `reso` the `Resonance` option (`0`/`"no"`/`"off"`
for none, or `"ToiviainenSnyder"` / `"vanNoorden"`). Returns the pulse clarity
(`-Inf` when the autocorrelation is empty, as MATLAB's `max([])`), the
(weighted) autocorrelation curve and its lag axis (seconds).
"""
function _pulseclarity_core(x::Signal; method::AbstractString = "Spectro",
                            fb::Integer = 20,
                            fbtype::AbstractString = "Scheirer",
                            mu::Integer = 100, diff::Integer = 1,
                            hwd::Integer = 0, lambda::Real = 1.0,
                            smooth::Integer = 0, fsize::Real = 0.1,
                            fhop::Real = 0.1, mi::Real = 40, ma::Real = 200,
                            enh::Union{Nothing,Real,AbstractVector} = Int[],
                            reso::Union{Real,AbstractString} = 0)
    if method == "Spectro"
        nov, rate = _pc_novelty_spectro(x; fsize = fsize, fhop = fhop,
                                        diff = diff, hwd = hwd,
                                        lambda = lambda, smooth = smooth)
    elseif method == "Filter"
        nov, rate = _pc_novelty_filter(x; fb = fb, fbtype = fbtype, mu = mu,
                                       diff = diff, hwd = hwd,
                                       lambda = lambda, smooth = smooth)
    else
        throw(ArgumentError("pulseclarity: unknown method $(repr(method))"))
    end
    if isempty(nov)
        return -Inf, Float64[], Float64[]
    end
    c, lags = _mus_autocor(nov, rate; tmin = 60 / ma, tmax = 60 / mi,
                           window = :none, gener = 2.0, coeff = true,
                           enh = enh, reso = reso, normalwindow = false)
    pc = isempty(c) ? -Inf : maximum(c)
    return pc, c, lags
end

"""
    pulseclarity(x::Signal; fsize=0.1, fhop=0.1, tmin=0.2, tmax=1.5) -> Float64

Convenience wrapper around the pulse-clarity pipeline: estimates the clarity
of the pulsation by returning the maximum autocorrelation of the Spectro
envelope over the lag range `[tmin, tmax]` (seconds): a value near 1 means a
very periodic (clear) pulse, near 0 an aperiodic one. For the exact MATLAB
`aud.pulseclarity` / `mus.pulseclarity` semantics (including the per-bin dB
sum, the 40–200 BPM default range and the resonance weighting), use
[`Miningsuite.aud.pulseclarity`](@ref) / [`Miningsuite.mus.pulseclarity`](@ref) (the
`_pulseclarity_core` function).
"""
function pulseclarity(x::Signal; fsize::Real = 0.1, fhop::Real = 0.1,
                      tmin::Real = 0.2, tmax::Real = 1.5, enh = 2:10)
    curve, rate = spectro_envelope(x, fsize = fsize, fhop = fhop, power = true)
    if length(curve) < 8
        return 0.0
    end
    c, lags = autocor(curve, tmin = tmin, tmax = tmax, window = :rect,
                      sampling = 1 / rate, coeff = true)
    # MIRautocor harmonic enhancement (MATLAB `aud.pulseclarity` passes
    # `Enhanced` to `sig.autocor`)
    if !isempty(c) && length(c) > 2
        c = enhance_autocor(c, lags; e = enh)
    end
    return isempty(c) ? 0.0 : maximum(abs.(c))
end
