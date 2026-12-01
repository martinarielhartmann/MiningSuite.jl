# FilterBank.jl — mel (and bark) filterbank weight matrices

"""
    _mel_band_edges(nbbands) -> (lower, center, upper)

Slaney mel band edges (shared by [`mel_weights`](@ref) and the single-frame
fast path in [`aud_spectrum`](@ref)): lowest = 133.3333 Hz, 13 linearly
spaced (66.6667) + 27 log spaced (×1.0711703). Returns the lower, centre
and upper edge of each of the `nbbands` triangles.
"""
function _mel_band_edges(nbbands::Integer)
    lowestFrequency = 133.3333
    linearFilters = min(13, nbbands)
    linearSpacing = 66.66666666
    logFilters = nbbands - linearFilters
    logSpacing = 1.0711703

    freqs = lowestFrequency .+ (0:linearFilters-1) * linearSpacing   # 13 values
    freqs = vcat(freqs, freqs[linearFilters] * logSpacing .^ (1:logFilters+2))
    # length = linearFilters + logFilters + 2 = nbbands + 2

    return freqs[1:nbbands], freqs[2:nbbands+1], freqs[3:nbbands+2]
end

# ---------------------------------------------------------------------------
# Filterbank weight-matrix cache
# ---------------------------------------------------------------------------
# A weight matrix is a pure function of the band parameters and the
# frequency axis; it is shared by every call with the same (axis, bands)
# and cached like the FFT plans / windows (survives `clearcaches!()`).
# Only matrices up to ~4 MiB are cached (a full-signal Mel matrix is tens
# of MiB and is rare: the single-column fast path avoids it).
const FBW_CACHE = Dict{Tuple, Matrix{Float64}}()
const FBW_ORDER = Vector{Tuple}()
const FBW_MAX_ELEM = 1_000_000             # ~8 MiB per matrix
const FBW_MAX_TOTAL = 32_000_000           # bytes
const FBW_BYTES = Ref(0)

"""Cache key for a frequency axis, or `nothing` if the axis is not a
uniform, zero-based grid (only then is it fully determined by
(length, first, last) — the key; arbitrary user axes are never cached)."""
function _fbw_axis_key(f)
    n = length(f)
    n >= 4 || return nothing
    f[1] == 0.0 || return nothing
    d = f[2] - f[1]
    d > 0.0 || return nothing
    isapprox(f[3] - f[2], d; rtol = 1e-12, atol = 0.0) || return nothing
    isapprox(f[end] - f[end - 1], d; rtol = 1e-12, atol = 0.0) || return nothing
    return (n, f[1], f[end])
end

"""Run `build()`; on a cache miss store the result if it is small enough,
otherwise return it uncached. Evicts the oldest entries past the budget.
(`build` is the do-block closure — do-blocks pass their closure first.)"""
function _fbw_cached(build, key, nelem)   # do-block closures come first
    got = get(FBW_CACHE, key, nothing)
    if got !== nothing
        return got
    end
    W = build()
    bytes = 8 * nelem
    if nelem <= FBW_MAX_ELEM && FBW_BYTES[] + bytes <= FBW_MAX_TOTAL
        FBW_CACHE[key] = W
        push!(FBW_ORDER, key)
        FBW_BYTES[] += bytes
        while !isempty(FBW_ORDER) && FBW_BYTES[] > FBW_MAX_TOTAL
            k = popfirst!(FBW_ORDER)
            Wk = pop!(FBW_CACHE, k, nothing)
            Wk === nothing || (FBW_BYTES[] -= 8 * length(Wk))
        end
    end
    return W
end

"""
    mel_weights(f; nbbands=40) -> W

Triangular mel filterbank weights `W` (nbbands × length(f)), a faithful port
of MiningSuite `aud.spectrum` 'Mel' band (Slaney parameters):
lowest = 133.3333 Hz, 13 linearly spaced (66.6667) + 27 log spaced
(×1.0711703). `f` is the frequency axis (Hz). Results are cached per
(axis, nbbands) (see the `FBW_CACHE` note above).
"""
function mel_weights(f; nbbands::Integer = 40)
    axis = _fbw_axis_key(f)
    if axis === nothing                       # arbitrary axis: no cache
        return _mel_weights_build(f, nbbands)
    end
    W = _fbw_cached((:mel, nbbands, axis), nbbands * length(f)) do
        _mel_weights_build(f, nbbands)
    end
    return W
end

function _mel_weights_build(f, nbbands::Integer)
    lower, center, upper = _mel_band_edges(nbbands)
    triHeight = 2.0 ./ (upper .- lower)

    # Each triangular band is non-zero only on its (l, u) support, and `f` is
    # increasing, so locate the support with a binary search and fill just
    # those bins (allocation-free; identical to the masked-vector form to
    # within one ulp). The triangle is split at its centre so that each half
    # is a branchless multiply-add, with the reciprocals precomputed per
    # band (no per-bin division).
    nf = length(f)
    W = zeros(nbbands, nf)
    @inbounds for c in 1:nbbands
        l, cc, u = lower[c], center[c], upper[c]
        i1 = searchsortedfirst(f, l)
        while i1 <= nf && f[i1] <= l; i1 += 1; end
        i2 = searchsortedlast(f, u)
        while i2 >= 1 && f[i2] >= u; i2 -= 1; end
        if i1 > i2
            continue
        end
        th = triHeight[c]
        il = th / (cc - l)                 # rising slope
        iu = th / (u - cc)                 # falling slope
        ic = searchsortedlast(f, cc)       # last bin at or below the centre
        for i in i1:min(ic, i2)
            W[c, i] = il * (f[i] - l)
        end
        for i in max(ic + 1, i1):i2
            W[c, i] = iu * (u - f[i])
        end
    end
    return W
end

# Upper edges of the 24 bark bands (Hz), shared by [`bark_weights`](@ref) and
# the single-frame fast path in [`aud_spectrum`](@ref).
bark_upper_edges() = [10 20 30 40 51 63 77 92 108 127 148 172 200 232 270 315 370 440 530 640 770 950 1200 1550] * 10

"""
    bark_weights(f) -> W

Bark-scale rectangular filterbank (MiningSuite 'Bark' band). Results are
cached per axis (see the `FBW_CACHE` note above).
"""
function bark_weights(f)
    axis = _fbw_axis_key(f)
    if axis === nothing                       # arbitrary axis: no cache
        return _bark_weights_build(f)
    end
    W = _fbw_cached((:bark, axis), 24 * length(f)) do
        _bark_weights_build(f)
    end
    return W
end

function _bark_weights_build(f)
    bark_upper = bark_upper_edges()
    # totalFilters = first bark upper edge above the highest freq, else all
    tf = findfirst(bark_upper .> f[end])
    totalFilters = isnothing(tf) ? length(bark_upper) : tf
    W = zeros(totalFilters, length(f))
    k = 1
    for c in 1:totalFilters
        # contiguous bins [k .. last] with f <= bark_upper[c] (f is increasing)
        last = k - 1
        for j in k:length(f)
            if f[j] <= bark_upper[c]
                last = j
            else
                break
            end
        end
        if last >= k
            W[c, k:last] .= 1
            k = last + 1
        end
    end
    return W
end

"""
    _mel_energy(f, S, nbbands) -> E

Single-column fast path for `mel_weights(f; nbbands) * S`: accumulates each
band's weighted energy directly over its non-zero support, without
materialising the (nbbands × length(f)) weight matrix (which is ~99 %
zeros and dominates the cost for a full-signal spectrum). `S` is the
(nf × 1) magnitude column; the result is (nbbands × 1), equal to the dense
product to within floating-point summation order.
"""
function _mel_energy(f, S, nbbands::Integer)
    lower, center, upper = _mel_band_edges(nbbands)
    nf = length(f)
    S1 = S[:, 1]
    out = zeros(nbbands)
    @inbounds for c in 1:nbbands
        l, cc, u = lower[c], center[c], upper[c]
        i1 = searchsortedfirst(f, l)
        while i1 <= nf && f[i1] <= l; i1 += 1; end
        i2 = searchsortedlast(f, u)
        while i2 >= 1 && f[i2] >= u; i2 -= 1; end
        if i1 > i2
            continue
        end
        th = 2.0 / (u - l)
        il = th / (cc - l)                 # rising slope
        iu = th / (u - cc)                 # falling slope
        ic = searchsortedlast(f, cc)       # last bin at or below the centre
        s = 0.0
        @inbounds for i in i1:min(ic, i2)
            s += il * (f[i] - l) * S1[i]
        end
        @inbounds for i in max(ic + 1, i1):i2
            s += iu * (u - f[i]) * S1[i]
        end
        out[c] = s
    end
    return reshape(out, :, 1)
end

"""
    _bark_energy(f, S) -> E

Single-column fast path for `bark_weights(f) * S` (see `_mel_energy`).
`S` is the (nf × 1) magnitude column; the result is (totalFilters × 1).
"""
function _bark_energy(f, S)
    bark_upper = bark_upper_edges()
    tf = findfirst(bark_upper .> f[end])
    totalFilters = isnothing(tf) ? length(bark_upper) : tf
    nf = length(f)
    S1 = S[:, 1]
    out = zeros(totalFilters)
    k = 1
    @inbounds for c in 1:totalFilters
        # contiguous bins [k .. last] with f <= bark_upper[c] (f increasing)
        last = k - 1
        @inbounds for j in k:nf
            if f[j] <= bark_upper[c]
                last = j
            else
                break
            end
        end
        if last >= k
            s = 0.0
            @inbounds for i in k:last
                s += S1[i]
            end
            out[c] = s
            k = last + 1
        end
    end
    return reshape(out, :, 1)
end
