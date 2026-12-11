# PhyIO.jl — phy.mcread / phy.segment / phy.evaleach
# (transcription of the motion-capture file reader and segmentation)

function _parsef(s::AbstractString)
    try
        return parse(Float64, s)
    catch
        return 0.0
    end
end

"""A motion-capture recording (phy.mcread): marker trajectories over frames."""
struct Mocap
    frames::Int
    nmarkers::Int
    freq::Float64
    marker_names::Vector{String}
    data::Matrix{Float64}      # (frames × nmarkers*3), zeros → NaN
    function Mocap(frames, nmarkers, freq, marker_names, data)
        return new(frames, nmarkers, freq, marker_names, data)
    end
end

# number of markers accessor (data has nmarkers*3 columns)
nmarkers(m::Mocap) = m.nmarkers
nframes(m::Mocap) = m.frames

"""Marker positions as a (frames × nmarkers × 3) array.

`m.data` is `(frames × nmarkers*3)` in file (marker-interleaved) order, so
the `(frames × nmarkers*3)` → `(frames, nmarkers, 3)` conversion is a
transposition plus reshape, not a plain reshape."""
positions(m::Mocap) =
    Base.permutedims(reshape(m.data', (3, m.nmarkers, m.frames)), (3, 2, 1))

"""`point(m)` — phy.point on a Mocap: wrap its (frames, markers, 3)
positions in a [`Point`](@ref) at the file's native sampling rate
(as MATLAB)."""
Miningsuite.point(m::Mocap; srate::Int = -1, diffed = 0) =
    Miningsuite.Point(positions(m); srate = srate < 0 ? m.freq : srate, diffed = diffed)

"""
    mcread(path) -> Mocap

Read a motion-capture file (phy.mcread). Supports the tab-separated
`.tsv`/`.c3d`-style format used by MiningSuite's sample data: a
`KEY<TAB>VALUE` header (NO_OF_FRAMES, NO_OF_MARKERS, FREQUENCY, MARKER_NAMES,
...) followed by one row per frame of `nmarkers*3` tab-separated coordinates.
Zero coordinates (occlusion) become NaN.
"""
function mcread(path::AbstractString)
    lines = readlines(path)
    nframes = 0; nmarkers = 0; freq = 60.0
    names = String[]
    data_start = 1
    for (i, ln) in enumerate(lines)
        if !occursin('\t', ln)
            data_start = i
            continue
        end
        parts = split(ln, '\t')
        key = strip(parts[1])
        if key == "NO_OF_FRAMES"
            nframes = parse(Int, parts[2])
        elseif key == "NO_OF_MARKERS"
            nmarkers = parse(Int, parts[2])
        elseif key == "FREQUENCY"
            freq = parse(Float64, parts[2])
        elseif key == "MARKER_NAMES"
            names = [strip(s) for s in parts[2:end] if !isempty(strip(s))]
        end
        # data rows are all-numeric; detect the first one
        if !isempty(names) || (nframes > 0 && nmarkers > 0)
            vals = [strip(s) for s in parts if !isempty(strip(s))]
            if !isempty(vals) && all(s -> occursin(r"^-?\d", s), vals) &&
               length(vals) >= nmarkers * 3
                data_start = i
                break
            end
        end
    end
    # parse data rows from data_start
    rows = Float64[]
    for ln in lines[data_start:end]
        vals = [strip(s) for s in split(ln, '\t') if !isempty(strip(s))]
        if length(vals) < nmarkers * 3
            continue
        end
        append!(rows, _parsef.(vals[1:nmarkers*3]))
    end
    data = reshape(rows, (nmarkers * 3, :))'
    data[data .== 0] .= NaN          # occlusion
    if isempty(names) && nmarkers > 0
        names = ["m$i" for i in 1:nmarkers]
    end
    return Mocap(size(data, 1), nmarkers, freq, names, data)
end

"""
    phy_segment(m; threshold=0.5) -> Vector{UnitRange}

Segment a mocap recording into stationary / moving blocks (phy.segment): a
new segment starts when the per-frame marker displacement (max over markers)
exceeds `threshold` (units of the recording). Returns the index ranges.
"""
function phy_segment(m::Mocap; threshold::Real = 0.5)
    P = positions(m)
    F = size(P, 1)
    if F < 2
        return 1:1
    end
    # per-frame max displacement over markers
    disp = zeros(F - 1)
    for f in 1:F - 1
        d = abs.(P[f+1] .- P[f])
        d = d[isfinite.(d)]
        disp[f] = isempty(d) ? 0.0 : maximum(d)
    end
    segs = UnitRange{Int}[]
    start = 1
    for f in 1:F - 1
        if disp[f] > threshold
            push!(segs, start:f)
            start = f + 1
        end
    end
    push!(segs, start:F)
    return segs
end

"""Evaluate a function over the frames of a mocap recording (phy.evaleach)."""
phy_evaleach(m::Mocap, op::Function) = [op(f) for f in eachrow(positions(m))]
