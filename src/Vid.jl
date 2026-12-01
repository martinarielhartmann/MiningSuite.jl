# Vid.jl — video namespace (transcription of vid.*)
#
# The MATLAB vid.* operators analyse video (vid.video). A faithful port
# requires a video decoder (e.g. to read frames), which is not available in
# this environment (no FFmpeg/video package in the curated registry). The data
# structure and the frame-level operators that operate on already-decoded
# frames are transcribed here.

"""
    Video

A decoded video (vid.video): a stack of grayscale frames plus the frame rate.
`frames` is an (H × W × N) array (or a vector of (H × W) matrices).
"""
struct Video
    frames::Any
    fps::Float64
    function Video(frames; fps = 25.0)
        return new(frames, Float64(fps))
    end
end

"""Number of frames in a video."""
nframes(v::Video) =
    v.frames isa Vector ? length(v.frames) : size(v.frames, 3)

"""Duration of a video in seconds."""
vidduration(v::Video) = nframes(v) / v.fps

"""
    luminance(frame) -> Matrix{Float64}

Luminance of a single RGB frame (H × W × 3) using ITU-R BT.601 weights,
normalised to [0, 1]. A grayscale (H × W) frame is returned scaled to [0, 1].
"""
function luminance(frame)
    if ndims(frame) == 3 && size(frame, 3) == 3
        L = 0.299 .* frame[:, :, 1] .+ 0.587 .* frame[:, :, 2] .+ 0.114 .* frame[:, :, 3]
        return L ./ (maximum(L) + 1e-9)
    end
    return frame ./ (maximum(frame) + 1e-9)
end

"""
    motionflux(v::Video) -> Vector{Float64}

Frame-to-frame motion (a video analogue of the spectral flux): the mean
absolute difference between consecutive luminance frames.
"""
function motionflux(v::Video)
    n = nframes(v)
    n < 2 && return Float64[]
    out = zeros(n - 1)
    getf(i) = v.frames isa Vector ? v.frames[i] : v.frames[:, :, i]
    for i in 1:(n - 1)
        out[i] = mean(abs.(luminance(getf(i + 1)) .- luminance(getf(i))))
    end
    return out
end

"""
    vidselectfile(v::Video, index) -> Video

Select the `index`-th file of a multi-file video (vid.Video.selectfile). A
multi-file video is one whose `frames` is a vector of per-file frame stacks
(each element a vector of frames); the `index`-th file is returned as a
fresh [`Video`](@ref). A single-file video is returned unchanged (an error
is raised for `index > 1`).
"""
function vidselectfile(v::Video, index)
    if v.frames isa Vector && !isempty(v.frames) &&
       all(f -> f isa Vector && all(x -> x isa AbstractMatrix, f), v.frames)
        return Video(v.frames[index], fps = v.fps)
    end
    index == 1 || error("vidselectfile: single-file video, index = $index")
    return v
end
