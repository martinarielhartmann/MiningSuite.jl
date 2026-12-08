# PhyExtra.jl — phy.sync (synchronised display) and phy.Point.record
# (the remaining phy.* pieces not covered by Phy.jl / PhyIO.jl)

# ---------------------------------------------------------------------------
# phy.sync — synchronised display of audio + mocap point data
# ---------------------------------------------------------------------------

"""
    PhySync

A synchronised audio/mocap display (the `phy.sync` class): an audio file
name plus a list of [`Point`](@ref) objects.
"""
mutable struct PhySync
    audiofilename::String
    data::Vector{Any}
end

"""
    phy_sync(args...) -> PhySync

Build a synchronised display (phy.sync): file names are taken as the audio
file, [`Point`](@ref) objects (or lazy designs evaluating to one) are taken
as mocap data.
"""
function phy_sync(args...)
    audiofilename = ""
    data = Any[]
    for a in args
        if a isa AbstractString
            audiofilename = a
        elseif a isa Point
            push!(data, a)
        elseif isdesign(a)
            push!(data, first(evaluate(a)))
        end
    end
    return PhySync(audiofilename, data)
end

"""
    physync_display(s; size=(900, 700)) -> Figure

Display the synchronised mocap data (the transcription of
phy.sync.display): one 3-D subplot per point cloud.
"""
function physync_display(s::PhySync; size = (900, 700))
    fig = Figure(size = size)
    for (j, p) in enumerate(s.data)
        ax = Axis3(fig[1, j], title = string(j), xlabel = "x (mm)",
                   ylabel = "y (mm)", zlabel = "z (mm)")
        N, M, _ = size(p)
        for k in 1:M
            lines!(ax, p[:, k, 1], p[:, k, 2], p[:, k, 3];
                   linewidth = 0.8, color = RGB(0.2, 0.4, 0.9))
        end
    end
    return fig
end

# ---------------------------------------------------------------------------
# phy.Point.record — render the point trajectory to a file
# ---------------------------------------------------------------------------

"""
    point_record(p::Point; path="record.png", framerate=10) -> path

`phy.Point.record` — record the point trajectory. MATLAB writes an animated
AVI (3-D view, one frame every `1/framerate` seconds); this transcription
renders the same 3-D view as a single static PNG (CairoMakie): each point is
drawn as a polyline over its frames (subsampled) and the last frame as
scatter markers. Returns the file path.
"""
function point_record(p::Point; path = "record.png", framerate = 10)
    fig = Figure(size = (900, 700))
    ax = Axis3(fig[1, 1], title = "phy.point record", xlabel = "x (mm)",
               ylabel = "y (mm)", zlabel = "z (mm)")
    N, M, _ = size(p)
    # subsample the frames (MATLAB plots every 1/framerate second)
    step_ = max(1, Base.div(N - 1, framerate) + 1)  # ceiling division
    for k in 1:M
        n = 1:step_:N
        lines!(ax, p[n, k, 1], p[n, k, 2], p[n, k, 3];
               linewidth = 1.0, color = RGB(0.3, 0.3, 0.9))
    end
    scatter!(ax, p[N, :, 1], p[N, :, 2], p[N, :, 3]; markersize = 3)
    savefig(fig, path)
    return path
end
