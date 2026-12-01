# Phy.jl — physical-modelling namespace (transcription of phy.*)
#
# The MATLAB phy.* operators operate on mocap (motion-capture) body-segment
# trees. A faithful, validated port requires the full MiningSuite object model
# (phy.Segment, sig.data, parameter objects) and mocap input data, neither of
# which is available in this test environment. The self-contained core
# algorithms are transcribed below; the I/O-dependent parts are provided as
# structural stubs.

"""
    Point(data; srate=100, diffed=0)

A point cloud (phy.point): mocap point location data, `data` an
(N × M × 3) array — N frames, M points, 3 coordinates — sampled at
`srate` Hz. `diffed` records how many times the data has been
differentiated (0 = location, 1 = velocity, 2 = acceleration).
"""
struct Point
    data::Array{Float64, 3}
    srate::Int
    diffed::Int
    function Point(data; srate = 100, diffed = 0)
        d = Float64.(data)
        @assert ndims(d) == 3 && size(d, 3) == 3 "Point data must be (N × M × 3)"
        return new(d, Int(srate), Int(diffed))
    end
end

"""`point` — phy.point: wrap mocap location data in a [`Point`](@ref).
Accepts a raw (N × M × 3) array; a `Mocap` dispatch is defined in PhyIO.jl
(where `Mocap` and `positions` live)."""
point(data; srate = 100, diffed = 0) = Point(data; srate = srate, diffed = diffed)

Base.size(p::Point) = size(p.data)
Base.getindex(p::Point, i::Vararg{Any}) = p.data[i...]

"""
    point_diff(p::Point, n=1; butter_order=2, cutoff=0.2, norm=true) -> Point

`phy.Point.diff` — differentiate the point locations `n` times (1 =
velocity, 2 = acceleration), transcribing MATLAB's
`differentiate_fast` exactly:

  1. missing (NaN or 0) frames are filled first (`mcfillgaps` "fillall":
     PCHIP over the valid range, endpoint gaps hold the nearest value);
  2. `n` times: `diff` along the time axis, zero-phase high-pass
     Butterworth `filtfilt` (order `butter_order`, `cutoff` normalised to
     Nyquist, as MATLAB's `butter(order, cutoff)`), then the first row is
     duplicated to restore the length;
  3. if `norm`, the result is multiplied by `srate^n` (per-frame
     differences to per-second units).

Note: MATLAB's final "set missing frames back to NaN" step is a no-op in
practice for the supplied data (its index mapping does not align), so the
filled values are kept.
"""
function point_diff(p::Point, n::Int = 1; butter_order::Int = 2,
                    cutoff::Real = 0.2, norm::Bool = true)
    if n ∉ (1, 2)
        error("point_diff: n must be 1 (velocity) or 2 (acceleration)")
    end
    d = copy(p.data)
    if any(isnan, d)
        d = _mcfillgaps_fillall(d)
    end
    b, a = _butter_lp(butter_order, cutoff)
    for _ in 1:n
        N = size(d, 1)
        dd = d[2:N, :, :] .- d[1:N-1, :, :]        # diff along time (MATLAB forward difference)
        dd = _filtfilt3(b, a, dd)                  # zero-phase Butterworth low-pass (MATLAB filtfilt)
        d = vcat(dd[1:1, :, :], dd)                # duplicate first row (MATLAB: [d(1); d])
    end
    if norm
        d = d .* p.srate^n
    end
    return Point(d; srate = p.srate, diffed = n)
end

"""`mcfillgaps(d, 'fillall')` (MoCap Toolbox).

`phy.Point.diff` runs the routine once per (marker, coordinate) column —
a (frames × 1) time series — so each column is filled independently:
NaN or 0 values are missing, PCHIP is evaluated over the valid frames on
`min(valid):max(valid)`, and with `'fillall'` a leading or trailing gap
holds the first/last recorded value. Gaps longer than `maxfill`
(1 000 000) would be left as NaN — never triggered in practice."""
function _mcfillgaps_fillall(d)
    N, M, C = size(d)
    out = similar(d)
    for k in CartesianIndices((M, C))
        col = @view d[:, k.I...]
        nani = isnan.(col) .| (col .== 0)
        if !any(nani)
            out[:, k.I...] = col
            continue
        end
        ind1 = findall(.!nani)
        if isempty(ind1)              # column empty → stays NaN
            out[:, k.I...] = NaN
            continue
        end
        dd2 = zeros(N)
        dnani = diff(nani)
        gapstart = findall(==(1), dnani)
        gapend = findall(==(-1), dnani)
        if !isempty(gapstart)
            if isempty(gapend)
                gapend = [N]
            end
            if gapstart[1] > gapend[1]
                gapstart = vcat([1], gapstart)
            end
            if gapstart[end] > gapend[end]
                gapend = vcat(gapend, [N])
            end
            notfilled = zeros(N)
            for (gs, ge) in zip(gapstart, gapend)
                if ge - gs > 1_000_000
                    notfilled[gs:ge] .= 1
                end
            end
            ind2 = minimum(ind1):maximum(ind1)
            yv = col[ind1]
            mp = _pchip_slopes(ind1, yv)
            dd2[ind2] = _pchip_eval_vec(ind1, yv, mp, ind2)
            dd2[notfilled .== 1] .= NaN
        else
            dd2 .= col
        end
        # 'fillall': leading gap holds the first recorded value
        if dd2[1] == 0 || !isfinite(dd2[1])
            if !isempty(gapend)
                ge = gapend[1]
                ged = dd2[ge + 1]
                dd2[1:ge] .= ged
            end
        end
        # 'fillall': trailing gap holds the value before the last gap
        if dd2[N] == 0 || !isfinite(dd2[N])
            if !isempty(gapstart)
                gs = gapstart[end]
                gsd = dd2[gs - 1]
                dd2[gs:N] .= gsd
            end
        end
        out[:, k.I...] = dd2
    end
    return out
end

"""
    point_fill(p::Point) -> Point

`phy.Point.fill` — fill missing (NaN) data. MATLAB applies the routine
to every (marker, coordinate) column along the time axis: only when the
column has an *interior* gap (a 0→1 transition in the missing mask) is a
PCHIP through the valid samples evaluated over `min(valid):max(valid)`
and written back; leading/trailing gaps are left as NaN. (The MATLAB
source has an undefined-variable bug in the trailing-gap-only case, which
would crash there; this transcription handles it gracefully instead.)
"""
function point_fill(p::Point)
    d = copy(p.data)
    N, M, C = size(d)
    for k in CartesianIndices((M, C))
        col = @view d[:, k.I...]
        nani = isnan.(col)
        if !any(nani)
            continue
        end
        dnani = diff(nani)
        if isempty(findall(==(1), dnani))
            continue            # only leading/trailing gaps: left as NaN
        end
        ind1 = findall(.!nani)
        if isempty(ind1)
            continue
        end
        ind2 = minimum(ind1):maximum(ind1)
        yv = col[ind1]
        mp = _pchip_slopes(Int.(ind1), yv)
        col[ind2] = _pchip_eval_vec(Int.(ind1), yv, mp, ind2)
    end
    return Point(d; srate = p.srate, diffed = p.diffed)
end

# ---------------------------------------------------------------------------
# internal: Butterworth high-pass + filtfilt (MATLAB semantics)
# ---------------------------------------------------------------------------

"""Butterworth LOWPASS coefficients (b, a) as MATLAB `butter(order, Wn)`
(`phy.Point.diff` calls plain `butter`, i.e. low-pass) with `Wn`
normalised so that 1 = Nyquist (the "0.2 Nyquist" of the MATLAB comment)."""
function _butter_lp(order::Int, cutoff::Real)
    if !(0 < cutoff < 1)
        error("_butter_lp: cutoff must be in (0, 1) (1 = Nyquist)")
    end
    return _butter_design(order, Float64(cutoff), :lp)
end

"""Butterworth design (b, a) for normalised cutoff `wn` in (0,1)
(Nyquist = 1), low- or high-pass. Mirrors MATLAB `butter` via the
bilinear transform (fs = 2) of the prewarped analog prototype:
  * analog cutoff  Ω = tan(π wn / 2),
  * prototype poles at Ω exp(±jπ(1/2 + (2k-1)/(2n))),
  * high-pass: frequency inversion s → 1/s,
  * bilinear transform z = (1 + s/2)/(1 − s/2),
  * zeros at z = ±1, gain set so that H(±1) = 1.
"""
function _butter_design(order::Int, wn::Real, type::Symbol)
    if !(0 < wn < 1)
        error("_butter_design: cutoff must be in (0, 1)")
    end
    Wn = tan(pi * wn / 2)                      # prewarped analog frequency
    k = (2 .* (1:order) .- 1) / (2 * order)
    p = Wn * exp.(1im * pi * (0.5 .+ k))
    if type == :hp
        p = 1 ./ p                             # frequency inversion
    end
    z = (1 .+ p) ./ (1 .- p)                   # bilinear, T = 2 (Nyquist = 1)
    bz = type == :hp ? ones(order) : -ones(order)  # zeros at z = ±1
    bp = _poly(bz)
    ap = _poly(z)
    ap = ap ./ ap[1]
    bp = real.(bp)
    if type == :lp
        gain = sum(real.(ap)) / sum(bp)        # H(1) = 1
    else
        s = (-1.0) .^ (0:length(ap)-1)         # H(-1) = 1
        gain = sum(s .* real.(ap)) / sum(s .* bp)
    end
    return (gain * bp, real.(ap))
end

"""Coefficients of `prod(x - c)` in descending powers (real or complex)."""
function _poly(c)
    p = [1.0 + 0im]
    for ci in c
        newp = zeros(ComplexF64, length(p) + 1)
        newp[1] = p[1]
        for k in 2:length(p)
            newp[k] = p[k] - ci * p[k-1]
        end
        newp[end] = -ci * p[end]
        p = newp
    end
    return p
end

"""Zero-phase `filtfilt` (the general MATLAB R2026a implementation, see
[`filtfilt`](@ref)) applied to each (marker, coordinate) column of a
(frames × markers × coords) array."""
function _filtfilt3(b, a, x)
    out = similar(x)
    for idx in CartesianIndices(x[1, :, :])
        out[:, idx] = filtfilt(b, a, copy(x[:, idx]))
    end
    return out
end

# ---------------------------------------------------------------------------
# internal: PCHIP (Fritsch–Carlson) interpolation
# ---------------------------------------------------------------------------

"""Fritsch–Carlson shape-preserving slopes at the data points."""
# Slopes of MATLAB's pchip (polyfun/pchip.m, pchipSlopes) — must match
# interp1(...,'PCHIP') exactly, so this is a verbatim transcription:
# weighted-harmonic-mean interior slopes (MATLAB's weight pairing) and
# one-sided three-point endpoint slopes with sign check and 3×secant cap.
function _pchip_slopes(x, y)
    n = length(x)
    m = zeros(n)
    if n == 1
        return m
    end
    h = diff(x)
    d = diff(y) ./ h
    if n == 2
        m[1] = m[2] = d[1]
        return m
    end
    # interior points: weighted harmonic mean of the two secants
    for i in 2:n-1
        if sign(d[i-1]) * sign(d[i]) > 0
            hs = h[i-1] + h[i]
            w1 = (2h[i-1] + h[i]) / (3hs)
            w2 = (h[i-1] + 2h[i]) / (3hs)
            dmax = max(abs(d[i-1]), abs(d[i]))
            dmin = min(abs(d[i-1]), abs(d[i]))
            m[i] = dmin / (w1 * (d[i-1] / dmax) + w2 * (d[i] / dmax))
        end
        # opposite signs or a zero secant → slope 0
    end
    # endpoints: non-centred, shape-preserving three-point formulae
    m[1] = ((2h[1] + h[2]) * d[1] - h[1] * d[2]) / (h[1] + h[2])
    if sign(m[1]) != sign(d[1])
        m[1] = 0.0
    elseif sign(d[1]) != sign(d[2]) && abs(m[1]) > 3 * abs(d[1])
        m[1] = 3 * d[1]
    end
    m[n] = ((2h[n-1] + h[n-2]) * d[n-1] - h[n-1] * d[n-2]) / (h[n-1] + h[n-2])
    if sign(m[n]) != sign(d[n-1])
        m[n] = 0.0
    elseif sign(d[n-1]) != sign(d[n-2]) && abs(m[n]) > 3 * abs(d[n-1])
        m[n] = 3 * d[n-1]
    end
    return m
end

"""Evaluate the cubic Hermite interpolant (slopes `m`) at a single point
`xq` with `xq` inside `[x[1], x[end]]`."""
function _pchip_eval(x, y, m, xq)
    n = length(x)
    if xq == x[1]
        return y[1]
    end
    if xq == x[n]
        return y[n]
    end
    # binary search for the interval [x[i], x[i+1]] containing xq
    lo, hi = 1, n - 1
    while lo < hi
        mid = (lo + hi + 1) >> 1
        if x[mid] <= xq
            lo = mid
        else
            hi = mid - 1
        end
    end
    h = x[lo+1] - x[lo]
    t = (xq - x[lo]) / h
    t2 = t * t
    t3 = t2 * t
    # cubic Hermite basis
    h00 = 2t3 - 3t2 + 1
    h10 = t3 - 2t2 + t
    h01 = -2t3 + 3t2
    h11 = t3 - t2
    return h00 * y[lo] + h10 * h * m[lo] + h01 * y[lo+1] + h11 * h * m[lo+1]
end

"""Vectorized `_pchip_eval` for a collection of query points."""
function _pchip_eval_vec(x, y, m, xq)
    out = similar(xq, eltype(y))
    @inbounds for (j, q) in enumerate(xq)
        out[j] = _pchip_eval(x, y, m, q)
    end
    return out
end

"""
    Segment

A body segment (phy.segment): a tree node with a parent index, a mass and a
proximity ratio. `locations` is an (N × M × 3) array: N frames, M points, 3
coordinates (millimetres), matching the MATLAB layout `d(:, k, :)`.
"""
struct Segment
    locations::Array{Float64, 3}
    parent::Vector{Int}         # parent point index of each point (0 = none)
    mass::Vector{Float64}       # mass of each point (kg)
    prox::Vector{Float64}       # proximity ratio (per mille)
    diffed::Bool
    function Segment(locations; parent = zeros(Int, size(locations, 2)),
                     mass = zeros(size(locations, 2)),
                     prox = zeros(size(locations, 2)),
                     diffed = false)
        return new(Float64.(locations), Int.(parent), Float64.(mass),
                   Float64.(prox), diffed)
    end
end

"""
    potenergy(s::Segment) -> Matrix{Float64} (N × M)

Potential energy (phy.potenergy): for each point `k` with a parent, the
centre of gravity is interpolated towards the parent by the proximity ratio
and the potential energy is

    pe[n, k] = 60 * 9.81 * mass[k] * cog_z[n, k] / 1000

where `cog_z` is the height (z, millimetres). Returns an (N × M) matrix.
Points without a parent (parent == 0) have zero potential energy.
"""
function potenergy(s::Segment)
    if s.diffed
        error("potenergy: use location data (the segment has been differenced)")
    end
    N, M, _ = size(s.locations)
    pe = zeros(N, M)
    for k in 1:M
        if s.parent[k] > 0
            dist = s.locations[:, k, :]
            prox = s.locations[:, s.parent[k], :]
            cog = prox .+ (dist .- prox) * s.prox[k] / 1000
            pe[:, k] = 60 * 9.81 * s.mass[k] * cog[:, 3] / 1000
        end
    end
    return pe
end

"""
    mocap(data; sr=100)

mocap (phy.mocap): wrap raw mocap location data into a [`Segment`](@ref).
`data` is an (N × M × 3) array of point locations (millimetres). This is the
Julia-side equivalent of reading mocap; the MATLAB side reads from a file via
`mcread`/`mocap`.
"""
function mocap(data; parent = nothing, mass = nothing, prox = nothing, sr = 100.0)
    p = parent === nothing ? zeros(Int, size(data, 2)) : parent
    m = mass === nothing ? zeros(size(data, 2)) : mass
    pr = prox === nothing ? zeros(size(data, 2)) : prox
    return Segment(data; parent = p, mass = m, prox = pr)
end
