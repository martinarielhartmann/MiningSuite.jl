# ApiPhy.jl — `phy` module: MATLAB-compatible physical operators.
#
# The operator names match MATLAB MiningSuite (the `+phy` package,
# R2026a). MATLAB's `+phy` models physical points and segments in
# space-time (motion capture); the top-level entry points are
# `phy.point`, `phy.segment`, `phy.mocap`, `phy.mcread`,
# `phy.potenergy`, `phy.pref`, `phy.evaleach` and the classes `Point`,
# `Segment` and `sync`.
#
# MATLAB counterparts implemented here:
#   phy.point phy.segment phy.mocap phy.mcread phy.potenergy
#   phy.pref phy.evaleach phy.sync
#   phy.Point phy.Segment

"""
The `phy` namespace: physical (motion-capture) data operators
(MATLAB `+phy` package, R2026a).

Models physical points and segments in space-time. The `Point` and
`Segment` types hold the trajectory data; `mocap` / `mcread` read mocap
recordings (MATLAB `.mat` or binary), `potenergy` computes the potential /
kinetic energy of a point, and `sync` aligns several point/segment objects
in time.

Operators: `point`, `record`, `segment`, `mocap`, `mcread`, `potenergy`,
`pref`, `evaleach`, `sync`, `sync_display`.
"""
module phy

using ..Miningsuite: Point, Segment, Mocap,
                      point as _point,
                      point_diff as _point_diff,
                      point_fill as _point_fill,
                      phy_segment as _phy_segment,
                      phy_evaleach as _phy_evaleach,
                      mocap as _mocap,
                      potenergy as _potenergy,
                      mcread as _mcread,
                      phy_pref as _pref,
                      phy_sync as _sync,
                      physync_display as _sync_display,
                      point_record as _point_record,
                      api_check

# ===========================================================================
# phy.point
# ===========================================================================

"""
    point(data; Fill=0, Connect=nothing, Reduce=nothing,
          Extract=nothing, Velocity=0, Acceleration=0, Filter=2,
          CutOff=0.2, PerSecond=1)

Point (motion capture). MATLAB counterpart: `phy.point`. `data` is a
`(frames × markers × 3)` array (or a `Mocap` recording). `Velocity`
and `Acceleration` return the (low-pass filtered) first/second
derivative; `Fill` interpolates the occluded (NaN) samples (PCHIP).
Returns a `Point` object (`.data`, `.srate`).
"""
function point(data; Fill = 0, Connect = nothing, Reduce = nothing,
               Extract = nothing, Velocity = 0, Acceleration = 0,
               Filter = 2, CutOff = 0.2, PerSecond = 1)
    api_check("phy.point", "Connect", Connect, nothing)
    api_check("phy.point", "Reduce", Reduce, nothing)
    api_check("phy.point", "Extract", Extract, nothing)
    api_check("phy.point", "PerSecond", PerSecond, 1)
    if data isa Mocap
        p = _point(data)
    else
        p = _point(data)
    end
    if onoff01(Fill)
        p = _point_fill(p)
    end
    if onoff01(Velocity)
        p = _point_diff(p, 1; butter_order = Int(Filter), cutoff = CutOff)
    elseif onoff01(Acceleration)
        p = _point_diff(p, 2; butter_order = Int(Filter), cutoff = CutOff)
    end
    return p
end

# MATLAB booleans are 0/1 (not Julia Booleans): treat 0/1, true/false.
onoff01(v) = v == true || (v isa Integer && v != 0)

# ===========================================================================
# phy.segment
# ===========================================================================

"""
    segment(m; threshold=0.5)

Segmentation. MATLAB counterpart: `phy.segment`. Segments the motion
capture recording `m` (a `Mocap`) into stationary/moving blocks: a new
segment starts when the per-frame marker displacement exceeds
`threshold`. Returns the index ranges.
"""
function segment(m::Mocap; threshold = 0.5)
    return _phy_segment(m; threshold = threshold)
end

# ===========================================================================
# phy.mocap / phy.mcread / phy.potenergy
# ===========================================================================

"""
    mocap(data; parent=nothing, mass=nothing, prox=nothing, sr=100.0)

Mocap (motion capture object). MATLAB counterpart: `phy.mocap`.
"""
mocap(data; parent = nothing, mass = nothing, prox = nothing, sr = 100.0) =
    _mocap(data; parent = parent, mass = mass, prox = prox, sr = sr)

"""
    mcread(fn)

Read a motion-capture file. MATLAB counterpart: `phy.mcread`.
"""
mcread(fn) = _mcread(fn)

"""
    potenergy(s)

Potential energy. MATLAB counterpart: `phy.potenergy`.
"""
potenergy(s) = _potenergy(s)

# ===========================================================================
# phy.pref / phy.sync
# ===========================================================================

"""
    pref(; ...)

Preferences. MATLAB counterpart: `phy.pref`. Get/set the phy
preferences (without arguments, returns the current preferences
dictionary).
"""
pref(; kwargs...) = _pref(; kwargs...)

"""
    sync(...)

Synchronisation. MATLAB counterpart: `phy.sync`.
"""
sync(args...; kwargs...) = _sync(args...; kwargs...)

"""Display the synchronisation state (`phy.sync.display`)."""
sync_display(args...; kwargs...) = _sync_display(args...; kwargs...)

# ===========================================================================
# phy.evaleach
# ===========================================================================

"""
    evaleach(d, op)

Evaluate. MATLAB counterpart: `phy.evaleach`. Evaluate the function
`op` over the frames of the recording `d` (a `Mocap` or `Point`);
`op` is applied to each `(markers × 3)` frame.
"""
function evaleach(d, op)
    if d isa Mocap
        return _phy_evaleach(d, op)
    end
    P = getfield(d, :data)
    return [op(P[f, :, :]) for f in axes(P, 1)]
end

"""Record the motion of a `Point` to an animation (Julia convenience)."""
record(p::Point; path = "record.png", framerate = 10) =
    _point_record(p; path = path, framerate = framerate)

end # module phy
