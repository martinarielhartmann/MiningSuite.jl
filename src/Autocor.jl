# Autocor.jl — (generalised) autocorrelation

"""
    autocor(x::AbstractVector; tmin=0.0, tmax=Inf, window=:hann,
            gener=2.0, sampling=1.0, coeff=true) -> (c, lags)

Generalised autocorrelation of a signal, port of MiningSuite `sig.autocor`.
  * `gener=2`  → classic normalised autocorrelation (Pearson 'coeff' style).
  * `gener≠2`  → ifft(|FFT(x)|^gener) (e.g. 0.5 for pitch, 0.67 default).
  * `gener=[p q ...]` → one autocorrelation column per exponent (MATLAB
    accepts a vector `Generalized` and returns a matrix).

`sampling` is the time between consecutive samples (seconds). The lag range
`[tmin, tmax]` (seconds) selects the part of the autocorrelation returned.
The signal is mean-centred and optionally windowed. Returns the autocorrelation
`c` and the corresponding lag values (seconds).
"""
function autocor(x::AbstractVector; tmin::Real = 0.0, tmax::Real = Inf,
                 window::Symbol = :hann, gener = 2.0,
                 sampling::Real = 1.0, coeff::Bool = true,
                 normalwindow::Bool = true)
    x = x isa Vector{Float64} ? x : Float64.(vec(x))
    x = x .- mean(x)                        # center
    l = length(x)

    # lag range in samples (`sampling` = seconds per sample). MATLAB's
    # `sig.autocor` computes `mint = floor(min.value * Srate) + 1` and
    # `maxt = ceil(max.value * Srate) + 1` — i.e. it multiplies by the
    # sample rate (the reciprocal of `sampling`). Dividing by `sampling`
    # instead can round the quotient just below an integer (e.g.
    # `(60/180)/(1/44100)` = 14699.999999999998) and shift the whole lag
    # grid by one sample.
    rate = 1 / sampling
    mint = isfinite(tmin) ? floor(Int, tmin * rate) + 1 : 1
    maxt = isfinite(tmax) ? ceil(Int, tmax * rate) + 1 : l
    maxt = min(maxt, ceil(Int, l / 2))
    mint = max(1, mint)

    w = nothing
    if window != :none && window != 0
        w = window == :hamming ? hammingw(l) :
            window == :rect    ? ones(l)    : hannw(l)
        x = x .* w
    end

    cfull = _autocor_full(x, gener, coeff, maxt)

    # MATLAB `sig.autocor` (with `NormalWindow` on) divides the (gener == 2)
    # autocorrelation by the autocorrelation of the window itself, which
    # cancels the taper bias at large lags; the generalised path (gener ≠ 2)
    # skips this step entirely (`w = []` in MATLAB), and `normalwindow =
    # false` disables it altogether (as in `sig.autocor(..., 
    # 'NormalWindow', 0)`).
    # slice `cfull` to the requested lag range exactly once. A single range
    # indexes a Matrix linearly, so slice rows explicitly when the (vector
    # `gener`) result is a matrix. (Descending ranges, i.e. `mint > maxt`,
    # yield empty results, as in MATLAB.)
    gens = gener isa AbstractVector ? Float64.(vec(gener)) : [float(gener)]
    if normalwindow && w !== nothing && all(g == 2 for g in gens)
        # Compute window autocorrelation and normalize in-place
        wfull = _autocor_full(w, 2, true, maxt)
        if cfull isa AbstractMatrix
            # In-place division for matrix: c[i,j] /= wfull[i]
            @inbounds for j in 1:size(cfull, 2)
                for i in mint:maxt
                    idx = i - mint + 1
                    cfull[i, j] /= wfull[i]
                end
            end
            c = @view cfull[mint:maxt, :]
        else
            # In-place division for vector
            @inbounds for i in mint:maxt
                cfull[i] /= wfull[i]
            end
            c = @view cfull[mint:maxt]
        end
    else
        c = cfull isa AbstractVector ? (@view cfull[mint:maxt]) : (@view cfull[mint:maxt, :])
    end
    # MATLAB labels element k (data lag k-1) with (mint+k-1) samples: the
    # x-axis starts at `mint`, i.e. one sample ahead of the data.
    lags = (mint:maxt) .* sampling
    return c, lags
end

# `gener` may be a scalar or a vector of exponents (MATLAB `sig.autocor`
# `Generalized` accepts a vector, returning one autocorrelation column per
# exponent). Returns a Vector for a scalar and a maxlag×k Matrix for a
# vector.
function _autocor_full(x, gener, coeff, maxlag)
    n = length(x)
    # The circular autocorrelation obtained from an M-point transform is the
    # true linear autocorrelation for every lag k <= M - n (beyond that,
    # wrap-around terms contaminate it). Size the transform for the largest
    # lag actually requested (`maxlag`) instead of always 2n: when only a
    # small lag range is needed this halves (or more) the FFT cost.
    M = numpow2(n + maxlag)
    st = real_fft_state(M)
    @inbounds for i in 1:n
        st.xpin[i] = x[i]
    end
    fill!(view(st.xpin, (n + 1):M), 0.0)   # explicit zero-pad (FFTW does not)
    FFTW.mul!(st.spec, st.plan_f, st.xpin)          # rfft

    gens = gener isa AbstractVector ? Float64.(vec(gener)) : [float(gener)]
    k = length(gens)
    if k == 1
        g = gens[1]
        # |spec|^gener in place (real, zero imaginary part), no temporaries;
        # `abs(z)` is `hypot(real(z), imag(z))`, matching the one-shot `abs.(X)`.
        @inbounds for kk in eachindex(st.spec)
            z = st.spec[kk]
            m = hypot(real(z), imag(z))
            st.spec[kk] = g == 2 ? ComplexF64(m * m, 0.0) : ComplexF64(m ^ g, 0.0)
        end
        FFTW.mul!(st.yout, st.plan_i, st.spec)          # irfft
        # only lags 1:maxlag are ever consumed by the caller — materialise
        # just those (a copy, so the shared buffer is not leaked) instead of
        # the full n-sample autocorrelation.
        ac = st.yout[1:maxlag]
        if g == 2
            if coeff
                e = ac[1]
                # In-place normalization
                if e > 0
                    @. ac = ac / e
                end
            end
            return ac
        else
            e = ac[1]
            if e > 0
                @. ac = ac / e
            end
            return ac
        end
    end

    # Vector of exponents: reuse the single forward transform and compute
    # one |spec|^g + irfft column per exponent (MATLAB `s.^gener` broadcast
    # followed by a column-wise ifft). Reuse st.spec buffer instead of allocating cbuf
    out = Matrix{Float64}(undef, maxlag, k)
    spec_original = copy(st.spec)  # Save original spectrum for reuse
    
    for (j, g) in enumerate(gens)
        # Restore and compute magnitude^g
        @inbounds for kk in eachindex(spec_original)
            z = spec_original[kk]
            m = hypot(real(z), imag(z))
            st.spec[kk] = g == 2 ? ComplexF64(m * m, 0.0) : ComplexF64(m ^ g, 0.0)
        end
        FFTW.mul!(st.yout, st.plan_i, st.spec)
        ac = st.yout[1:maxlag]
        e = ac[1]
        if g == 2 && !coeff
            @inbounds for i in 1:maxlag
                out[i, j] = ac[i]
            end
        else
            @inbounds for i in 1:maxlag
                out[i, j] = e > 0 ? ac[i] / e : ac[i]
            end
        end
    end
    return out
end

# ---------------------------------------------------------------------------
# MIRautocor enhancement (port of `sig.Autocor.enhance`)
# ---------------------------------------------------------------------------

"""
    enhance_autocor(y, t; e = 2:10) -> y

Harmonic (MIRautocor) enhancement of an autocorrelation, a faithful port of
the MATLAB `sig.Autocor.enhance` method. For each scaling factor `i` in `e`
(default `2:10`, i.e. MATLAB `Enhanced=1`), the half-wave rectified
`1/i`-compressed copy of the curve (linearly interpolated onto the
compressed abscissa) is subtracted from the curve and the result is
kept non-negative. This suppresses the harmonics of the dominant period,
sharpening the fundamental.

`y` is the autocorrelation values and `t` the time lags (seconds). The
abscissa must be strictly increasing and in time (frequency axes are
converted by the caller, as MATLAB does). Returns the enhanced curve on
the original abscissa.
"""
function enhance_autocor(y, t; e = 2:10)
    # a matrix (vector `Generalized`) is enhanced column by column, as
    # MATLAB's `apply` over the 'element' dimension
    if y isa AbstractMatrix
        out = similar(y)
        for j in 1:size(y, 2)
            out[:, j] = enhance_autocor(y[:, j], t; e = e)
        end
        return out
    end
    t = Float64.(vec(t))
    y = Float64.(vec(y))
    n = length(y)
    if n < 3
        return y
    end
    # `Enhanced=1` (the MATLAB keydefault) means the default `2:10`.
    e = e isa AbstractVector ? Int.(vec(e)) : (e == 1 ? (2:10) : [Int(e)])
    e = e[e .> 1]
    isempty(e) && return y

    # Baseline: subtract the highest valley that lies below the lowest
    # peak. MATLAB's `enhance` compares `p.peakval` / `v.peakval` — the
    # original, unprocessed curve values at the peak indices (the `peakval`
    # getter reads the object's Ydata, not the locally-normalised working
    # curve). The valleys call uses no NoBegin/NoEnd (unlike the peaks
    # call); valleys are returned sorted by amplitude (deepest first), so
    # `v(find(v<mp,1,'last'))` is the highest valley below the lowest peak.
    mv = 0.0
    have_mv = false
    p = peaks(y; nobegin = true, noend = true, contrast = 0.01,
              normalize = :local)
    v = peaks(y; valleys = true, contrast = 0.01, normalize = :local)
    if !isempty(p.index)
        mp = minimum(p.raw_val)
        below = findall(v.raw_val .< mp)
        if !isempty(below)
            mv = v.raw_val[below[end]]
            have_mv = true
            y .= y .- mv
        end
    end

    coef = y[2] - y[1]      # initial slope of the autocorrelation curve
    tcoef = t[2] - t[1]
    deter = 0               # points removed (initial descending slope)
    inter = 0               # points added (initial ascending slope)

    if coef < 0
        d = diff(y)
        idx = findfirst(d .> 0)
        deter = isnothing(idx) ? 0 : idx - 1
        if deter > 0
            y = y[(deter + 1):n]
            t = t[(deter + 1):n]
            coef = y[2] - y[1]
        end
    end

    if coef > 0
        # prolong the initial ascending slope to the left until it crosses
        # the x-axis (each step steepens it by 10%)
        while y[1] > 0
            coef *= 1.1
            inter += 1
            y = vcat(y[1] - coef, y)
            t = vcat(t[1] - tcoef, t)
        end
        y[1] = 0.0
    end

    # Enhancement loop: for each scale, subtract the rectified compressed
    # curve (zero before the first valid compressed abscissa).
    #
    # Two performance notes, both numerically inert:
    #  * The `findfirst` closure must not live inside this loop: capturing
    #    the loop variable `i` boxes it, which defeats the compiler for
    #    the inner interpolation loop below (~5x slower on a ragtime-sized
    #    signal). `_enhance_first_lag` computes the same index in its own
    #    (monomorphized) scope.
    #  * On a uniform abscissa (the common case — the pitch pipeline's
    #    `(0:m-1)/sr`, `mus.autocor`'s `(mint:maxt)*sampling`, and any
    #    sub-range or left extension of those), `searchsortedlast` reduces
    #    to a floor, ~2-3x faster per point. A non-uniform abscissa keeps
    #    the exact `searchsortedlast` path; a floating-point tie at a grid
    #    boundary can shift the floor index by one against
    #    `searchsortedlast`, changing the interpolated value by ~1 ulp of
    #    the local slope.
    m = length(y)
    dt0 = t[2] - t[1]
    uniform = dt0 > 0 && maximum(abs.(diff(t) .- dt0)) <= 1e-9 * max(1.0, dt0)
    for i in e
        be = _enhance_first_lag(t, i, m)
        be === nothing && continue
        ic = zeros(m)
        if uniform
            @inbounds for k in be:m
                q = t[k] / i
                j = min(max(floor(Int, (q - t[1]) / dt0) + 1, 1), m - 1)
                w = (q - t[j]) / dt0
                ic[k] = (1 - w) * y[j] + w * y[j + 1]
            end
        else
            @inbounds for k in be:m
                q = t[k] / i
                j = searchsortedlast(t, q)
                j = min(max(j, 1), m - 1)
                w = (q - t[j]) / (t[j + 1] - t[j])
                ic[k] = (1 - w) * y[j] + w * y[j + 1]
            end
        end
        ic = max.(ic, 0.0)
        y = max.(y .- ic, 0.0)
    end

    # Remove the temporary left-side modifications.
    if inter >= deter
        y = y[(inter - deter + 1):end]
        have_mv && (y .= y .+ mv)
    elseif m > 1
        y = vcat(zeros(deter - inter), y)
    end
    return y
end

# First lag index used by the enhancement loop above (kept in its own
# function so the closure does not capture the enhancement loop's scale
# variable `i` — see the note in `enhance_autocor`).
function _enhance_first_lag(t, i, m)
    return findfirst(k -> t[k] > 0 && t[k] / i >= t[1], 1:m)
end

# ---------------------------------------------------------------------------
# mus.autocor — resonance-enhanced autocorrelation
# ---------------------------------------------------------------------------
"""
    resonance_weights(lags, type) -> Vector{Float64}

The resonance weighting curve of `mus.autocor` as a function of the lag
(seconds):

  * `"ToiviainenSnyder"` — `max(0, 1 - 0.25*log2(f/0.5)^2)` (Toiviainen &
    Snyder, 1994), a single bump around 0.5 s;
  * `"vanNoorden"` — difference of two resonant curves (f0 = 2.193 Hz,
    b = 0.5) (van Noorden et al., 2005).
"""
function resonance_weights(lags::AbstractVector, type)
    t = String(type)
    f = lags isa Vector{Float64} ? lags : Float64.(vec(lags))
    if t == "ToiviainenSnyder"
        return max.(0.0, 1 .- 0.25 * (log2.(max.(f, 1e-12) ./ 0.5)) .^ 2)
    elseif t == "vanNoorden"
        f0 = 2.193; b = 0.5
        ff = 1 ./ f                     # lag (s) -> frequency (Hz)
        a1 = (f0 * f0 .- ff .* ff) .^ 2 .+ b .* ff .^ 2
        a2 = f0 ^ 4 .+ ff .^ 4
        return 1 ./ sqrt.(a1) .- 1 ./ sqrt.(a2)
    else
        throw(ArgumentError("unknown resonance type: $type"))
    end
end

"""
    mus_autocor(x::Signal; tmin=0.0, tmax=nothing, window=:hann, gener=2.0,
                coeff=true, enh=nothing, reso=0, normalwindow=true) -> (c, lags)

`mus.autocor` — the autocorrelation with an optional MIRautocor harmonic
enhancement and an optional resonance weighting.
Same options as [`autocor`](@ref) (plus `normalwindow`); `tmax` defaults to
0.05 s for audio-rate signals (as in the MATLAB operator); `enh` gives the
MIRautocor scaling factors (a vector like `2:10`, as in the MATLAB
`Enhanced` option; default: no enhancement); `reso` selects the resonance
weighting: `0`/`"no"`/`"off"` (default, none), `"ToiviainenSnyder"` or
`"vanNoorden"`. Returns the (enhanced, weighted) autocorrelation and the
lag values (seconds).
"""
function mus_autocor(x::Signal; tmin::Real = 0.0, tmax::Union{Real,Nothing} = nothing,
                     window::Symbol = :hann, gener = 2.0,
                     coeff::Bool = true, enh = nothing,
                     reso::Union{Real,String} = 0, normalwindow::Bool = true)
    tm = isnothing(tmax) ? (x.sr > 1000 ? 0.05 : Inf) : tmax
    return _mus_autocor(x.data, x.sr; tmin = tmin, tmax = tm, window = window,
                        gener = gener, coeff = coeff, enh = enh, reso = reso,
                        normalwindow = normalwindow)
end

# Core of [`mus_autocor`](@ref) on a plain vector (`sr` in Hz). `enh` may be
# a vector of scaling factors, `1` (the MATLAB `Enhanced` keydefault, i.e.
# `2:10`) or `nothing`/`0` (no enhancement).
function _mus_autocor(d, sr; tmin, tmax, window, gener, coeff, enh, reso,
                      normalwindow)
    c, lags = autocor(d; tmin = tmin, tmax = tmax, window = window,
                      gener = gener, sampling = 1 / sr, coeff = coeff,
                      normalwindow = normalwindow)
    if enh !== nothing && !(enh isa Real && iszero(enh)) && length(c) > 2
        e = enh isa AbstractVector ? Int.(vec(enh)) :
            (enh == 1 ? (2:10) : [Int(enh)])
        c = enhance_autocor(c, lags; e = e)
    end
    if !(reso isa Real && iszero(reso)) && !in(String(reso), ("no", "off"))
        w = resonance_weights(lags, reso)
        # `w` is empty when the signal is shorter than the shortest tempo
        # lag (empty `lags`): skip the weighting, as the (also empty)
        # product would be.
        if !isempty(w) && maximum(abs.(w)) > 0
            c = c .* w
        end
    end
    return c, lags
end
