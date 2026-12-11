# Metre.jl — Metrical structure tracking ported from MIRtoolbox:
#   mirmetre (metre) and mirmetroid (metroid).
#
# `metre` detects periodicities in an onset curve with a frame decomposition
# (default: 5 s windows, 5 % hop, as in `mirmetre`) and tracks a broad set
# of metrical levels (1, 2, 3, 4, 6, 8 — 1 being the downbeat) over time,
# maintaining a global (downbeat) tempo per metrical hierarchy. `metroid`
# then reduces the tracked hierarchy to the metrical centroid (bpm) and its
# strength, with the `mirmetroid` gating of sub-levels.
#
# Reference: Lartillot, Cereghetti, Eliard, Trost, Rappaz, Grandjean,
# "Estimating tempo and metrical features by tracking the whole metrical
# hierarchy", ICME 2013.

"""
    Metre

Result of [`metre`](@ref) (MIRtoolbox `mirmetre`). Fields:

* `t` — frame centre positions (seconds);
* `hierid` — per frame, the metrical hierarchy index of each tracked level;
* `levels` — per frame, the tracked metrical level numbers (1, 2, 3, 4, 6,
  8; 1 is the fastest, the downbeat);
* `bpm` — per frame, the bpm of each tracked level;
* `score` — per frame, the (locally normalized) autocorrelation score of
  each tracked level;
* `globpm` — per frame, the global (downbeat) bpm of the strongest metrical
  hierarchy (NaN when no hierarchy is active);
* `beat` — per frame, the level-1 bpm of the strongest hierarchy (NaN when
  absent).
"""
struct Metre
    t::Vector{Float64}
    hierid::Vector{Vector{Int}}
    levels::Vector{Vector{Float64}}
    bpm::Vector{Vector{Float64}}
    score::Vector{Vector{Float64}}
    globpm::Vector{Float64}
    beat::Vector{Float64}
    frame_len::Float64
    frame_hop::Float64
    min_bpm::Float64
    max_bpm::Float64
end

"""
    metroid(m::Metre; gate=false, combine=true)

Metrical centroid of a [`Metre`](@ref) object (MIRtoolbox `mirmetroid`).

* `gate` — when `true`, a level contributes only if its score is strictly
  larger than the score of all its sub-levels (MATLAB `Gate` option);
  otherwise the contribution is `max(0, score - max sub-level score)`;
* `combine` — when `true` (default), the per-hierarchy centroids are
  combined into a single curve (MATLAB `Combine` option); when `false`,
  one `(centroid, strength)` pair is returned per metrical hierarchy.

Returns `(centroid, strength)` — two curves on `m.t` — or a vector of such
pairs when `combine = false`.
"""
function metroid(m::Metre; gate::Bool = false, combine::Bool = true)
    n = length(m.t)
    nh = isempty(m.hierid) ? 1 :
         maximum([maximum(hi) for hi in m.hierid if !isempty(hi)]; init = 1)
    out = Vector{Tuple{Vector{Float64},Vector{Float64}}}(undef, nh)
    for h in 1:nh
        mc = Vector{Float64}(undef, n)
        ms = Vector{Float64}(undef, n)
        for f in 1:n
            # entries of hierarchy h in frame f, sorted by level (ascending
            # level number = fastest first, as in mirmetroid)
            ent = [(m.levels[f][i], m.bpm[f][i], m.score[f][i])
                   for i in 1:length(m.hierid[f]) if m.hierid[f][i] == h]
            if isempty(ent)
                mc[f] = NaN
                ms[f] = 0.0
                continue
            end
            sort!(ent, by = e -> e[1])
            acc = 0.0
            tot = 0.0
            for (k, e) in enumerate(ent)
                lk, bk, sk = e
                submax = 0.0
                for (h2, e2) in enumerate(ent)
                    h2 >= k && break
                    lk % e2[1] == 0 && (submax = max(submax, e2[3]))
                end
                scork = gate ? (sk > submax ? sk : 0.0) : max(0.0, sk - submax)
                acc += bk * scork
                tot += scork
            end
            ms[f] = tot
            mc[f] = tot > 0 ? acc / tot : NaN
        end
        out[h] = (mc, ms)
    end
    if combine
        # MATLAB combine: m(isnan(m)) = 0; sum over hierarchies
        mcomb = zeros(n)
        mscomb = zeros(n)
        for (mc, ms) in out
            mc2 = copy(mc)
            mc2[isnan.(mc2)] .= 0
            mcomb .+= mc2 .* ms
            mscomb .+= ms
        end
        ok = mscomb .> 0
        mcomb[ok] ./= mscomb[ok]
        mcomb[.!ok] .= NaN
        return (mcomb, mscomb)
    end
    return out
end

# ===========================================================================
# Metrical level tracking (mirmetre main)
# ===========================================================================

const _METRE_LEVELS = (1.0, 2.0, 3.0, 4.0, 6.0, 8.0)

struct _MetreLevel
    lvl::Float64
    bpm::Float64
    score::Float64
    function_::Union{Nothing,NTuple{2,Int}}   # (reldiv, ref) when predicted
end

struct _MetreHier
    levels::Vector{_MetreLevel}
    globpm::Float64   # running global (downbeat) bpm
    active::Bool
end

"""
    metre(x; FrameSize=5.0, FrameHop=0.05, Min=24.0, Max=1000.0,
          Contrast=0.05, Threshold=0.0)

Metrical structure tracking (MIRtoolbox `mirmetre`).

`x` is an onset novelty curve (a [`Data`](@ref) with a time axis, or a
`(y, t)` / `(y, sr)` tuple) or an audio [`Signal`](@ref), in which case the
onset curve is computed first (the maximum of the spectral-flux novelty and
the short-time energy envelope, locally normalized — the default
`mironsets` strategy combination).

For each frame (default 5 s window, 5 % hop — `FrameHop` is a fraction of
the window length, as in MATLAB), the autocorrelation of the frame's onset
segment is analyzed (lags between `Min` and `Max` bpm, no window
normalization, local normalization, peak picking with `Contrast` /
`Threshold`, boundary peaks allowed) and the detected periodicities are
tracked across frames as metrical levels (1, 2, 3, 4, 6, 8 — 1 being the
downbeat) belonging to metrical hierarchies, each with a global tempo.

Returns a [`Metre`](@ref) object.
"""
function metre(x; FrameSize::Real = 5.0, FrameHop::Real = 0.05,
               Min::Real = 24.0, Max::Real = 1000.0,
               Contrast::Real = 0.05, Threshold::Real = 0.0)
    (y, t) = _metre_curve(x)
    if length(y) < 10
        return Metre(Float64[], Vector{Vector{Int}}[],
                     Vector{Vector{Float64}}[], Vector{Vector{Float64}}[],
                     Vector{Vector{Float64}}[], Float64[], Float64[],
                     FrameSize, FrameHop, Min, Max)
    end
    dt = t[2] - t[1]
    sr_c = 1 / dt
    fl = FrameSize
    fh = fl * FrameHop
    nframe = max(1, floor(Int, (length(y) / sr_c - fl) / fh) + 1)
    tmin = 60 / Max
    tmax = min(2 * 60 / Min, length(y) / sr_c / 2)
    tcent = Float64[]
    hierid_f = Vector{Vector{Int}}[]
    levels_f = Vector{Vector{Float64}}[]
    bpm_f = Vector{Vector{Float64}}[]
    score_f = Vector{Vector{Float64}}[]
    hier = Vector{_MetreHier}()

    for f in 1:nframe
        st = 1 + floor(Int, (f - 1) * fh * sr_c)
        en = min(length(y), st + floor(Int, fl * sr_c) - 1)
        en < st + 2 && continue
        seg = y[st:en]
        # local normalization (as mironsets does per frame segment)
        mn = minimum(seg)
        rg = maximum(seg) - mn
        if rg > 0
            seg = (seg .- mn) ./ rg
        end
        c, lags = autocor(seg; tmin = tmin, tmax = tmax, window = :rect,
                          sampling = dt, coeff = true, normalwindow = false)
        if isempty(c)
            continue
        end
        # local normalization (mirpeaks Normalize Local)
        cmax = maximum(c)
        cmin = minimum(c)
        crg = cmax - cmin
        cn = crg > 0 ? (c .- cmin) ./ crg : c
        # peak picking (NoBegin/NoEnd: boundary peaks allowed)
        pk = peaks(cn; xaxis = lags, total = Inf, contrast = Contrast,
                   threshold = Threshold, order = :amplitude,
                   nobegin = true, noend = true, interpol = true,
                   normalize = :none)
        # candidate peaks: (bpm, score)
        cands = Tuple{Float64,Float64}[]
        for i in eachindex(pk.pos)
            lag = pk.pos[i]
            (lag >= tmin && lag <= tmax) || continue
            b = 60 / lag
            (b >= Min && b <= Max) || continue
            push!(cands, (b, pk.val[i]))
        end
        push!(tcent, t[st] + fl / 2)
        _metre_track!(hier, cands, Min, Max, Contrast)
        hi = Int[]
        lv = Float64[]
        bp = Float64[]
        sc = Float64[]
        for (h, hh) in enumerate(hier)
            hh.active || continue
            for l in hh.levels
                push!(hi, h)
                push!(lv, l.lvl)
                push!(bp, l.bpm)
                push!(sc, l.score)
            end
        end
        push!(hierid_f, hi)
        push!(levels_f, lv)
        push!(bpm_f, bp)
        push!(score_f, sc)
    end
    n = length(tcent)
    globpm = Vector{Float64}(undef, n)
    beat = Vector{Float64}(undef, n)
    for f in 1:n
        if isempty(hierid_f[f])
            globpm[f] = NaN
            beat[f] = NaN
            continue
        end
        # strongest hierarchy: largest total score
        tot = Dict{Int,Float64}()
        for i in 1:length(hierid_f[f])
            h = hierid_f[f][i]
            tot[h] = get(tot, h, 0.0) + score_f[f][i]
        end
        hb = argmax(collect(values(tot)))
        # global bpm: strongest level of the strongest hierarchy, scaled by
        # its level number
        best = NaN
        bt = NaN
        for i in 1:length(hierid_f[f])
            hierid_f[f][i] == hb || continue
            l = levels_f[f][i]
            g = bpm_f[f][i] * l
            if l == 1.0
                bt = bpm_f[f][i]
            end
            if !isfinite(best) || score_f[f][i] > maximum(score_f[f]) * 0.5
                if !isfinite(best)
                    best = g
                elseif g > best && score_f[f][i] >= maximum(score_f[f]) * 0.9
                    best = g
                end
            end
        end
        if !isfinite(best)
            # fallback: bpm of the level-1 entry if present
            i1 = findfirst(==(1.0), levels_f[f])
            best = i1 !== nothing ? bpm_f[f][i1] : maximum(bpm_f[f])
        end
        globpm[f] = best
        beat[f] = bt
    end
    return Metre(tcent, hierid_f, levels_f, bpm_f, score_f, globpm, beat,
                 FrameSize, FrameHop, Min, Max)
end

# one frame of the tracking algorithm
function _metre_track!(hier::Vector{_MetreHier},
                       cands::Vector{Tuple{Float64,Float64}},
                       minbpm, maxbpm, contrast)
    for (b, s) in cands
        best_h, best_l, best_d = 0, 0, Inf
        for (hi, h) in enumerate(hier)
            h.active || continue
            for (li, l) in enumerate(h.levels)
                # distance to the level: against its own bpm and against
                # the bpm predicted from the hierarchy global tempo
                d = abs(log2(b / l.bpm))
                if isfinite(h.globpm)
                    d = min(d, abs(log2(b / (h.globpm / l.lvl))))
                end
                if d < best_d
                    best_d = d
                    best_h = hi
                    best_l = li
                end
            end
        end
        if best_h > 0 && best_d <= 0.07
            # continue an existing level
            l = hier[best_h].levels[best_l]
            l.bpm = b
            l.score = max(l.score, s)
            hier[best_h].active = true
        elseif s > 0.15
            # new hierarchy, level 1
            push!(hier, _MetreHier([_MetreLevel(1.0, b, s, nothing)], b, true))
        end
    end
    # sub-levels and global tempo refinement
    for h in hier
        if isempty(h.levels)
            h.active = false
            continue
        end
        # the strongest level defines the global tempo
        isort = sortperm([l.score for l in h.levels], rev = true)
        dom = h.levels[isort[1]]
        h.globpm = dom.bpm * dom.lvl
        # create subdivision levels l/r (2 <= r <= 8) when a peak close to
        # the predicted subdivision bpm was found in this frame
        for l in collect(h.levels)
            for r2 in 2:8
                nl = l.lvl / r2
                (nl in _METRE_LEVELS) || continue
                nb = h.globpm / nl
                (nb >= minbpm && nb <= maxbpm) || continue
                any(x -> abs(x.lvl - nl) < 1e-9, h.levels) && continue
                bp = findfirst(c -> abs(log2(c[1] / nb)) <= 0.2, cands)
                if bp !== nothing
                    push!(h.levels,
                          _MetreLevel(nl, nb, cands[bp][2], (r2, Int(l.lvl))))
                end
            end
        end
        # drop very weak levels; deactivate empty hierarchies
        h.levels = [l for l in h.levels if l.score > contrast]
        h.active = !isempty(h.levels)
    end
end

# ===========================================================================
# helpers
# ===========================================================================

# onset novelty curve (y, t) for an audio signal: the maximum of the
# one-sided spectral flux and the short-time energy envelope (the default
# mironsets strategy combination, Spectro + Envelope), sampled at the flux
# rate (100 Hz with the default 50 ms frame).
function _metre_curve(x)
    if x isa Signal
        fy, ft = flux(x; fsize = 0.05, fhop = 0.5, inc = true)
        fy = Float64.(fy)
        ft = Float64.(ft)
        # short-time energy envelope at the same rate
        w = max(1, round(Int, x.sr * (ft[2] - ft[1])))
        n = length(x.data)
        nf = div(n - w, w) + 1
        e = Vector{Float64}(undef, nf)
        for j in 1:nf
            s = @view x.data[(j-1)*w+1:(j-1)*w+w]
            e[j] = sqrt(mean(s.^2))
        end
        et = (0:nf-1) .* (w / x.sr) .+ w / (2x.sr)
        m = min(length(fy), length(e))
        y = max.(fy[1:m], e[1:m])
        t = ft[1:m]
        return (y, t)
    end
    if x isa Data
        return (Float64.(vec(x.ydata)), Float64.(x.xdata))
    end
    if x isa Tuple && length(x) == 2
        y, t = x
        y = Float64.(vec(y))
        if t isa Number
            return (y, (0:length(y) - 1) ./ t)
        end
        return (y, Float64.(vec(t)))
    end
    error("metre: unsupported input type $(typeof(x))")
end
