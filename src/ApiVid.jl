# ApiVid.jl — `vid` module: MATLAB-compatible video operators.
#
# The operator names match MATLAB MiningSuite (the `+vid` package,
# R2026a). MATLAB's `+vid` reads and analyses video (`vid.video`); the
# Julia port has no video decoder in the curated registry, so
# `vid.video` accepts already-decoded frames (a `(H × W × N)` array or a
# vector of `(H × W)` frames). The frame-level operators (`luminance`,
# `motionflux`) and the class `Video` are fully transcribed.
#
# MATLAB counterparts implemented here:
#   vid.video vid.operate vid.evaleach
#   vid.Video

"""
The `vid` namespace: video operators (MATLAB `+vid` package, R2026a).

The Julia port has no video decoder, so `video` accepts already-decoded
frames: either a `(H × W × N)` array or a vector of `(H × W)` frames. The
frame-level operators are fully transcribed from MATLAB.

Operators: `video`, `operate`, `evaleach`, `luminance` (per-frame luminance
curve), `motionflux` (frame-to-frame motion energy), `nframes`, `duration`,
`selectfile`.
"""
module vid

using ..Miningsuite: Video,
                      nframes as _nframes,
                      vidduration as _vidduration,
                      luminance as _luminance,
                      motionflux as _motionflux,
                      vid_operate as _operate,
                      vid_evaleach as _evaleach,
                      vidselectfile as _selectfile,
                      api_check

# ===========================================================================
# vid.video
# ===========================================================================

"""
    video(frames; fps=25.0)

Video. MATLAB counterpart: `vid.video`. `frames` are the decoded video
frames: an `(H × W × N)` array (or a vector of `(H × W)` frames) and the
frame rate `fps` (frames per second).

A file path is not supported in the Julia port (no video decoder in the
curated registry): decode the frames first (e.g. with ImageIO) and pass
them here. Returns a `Video` object (`.frames`, `.fps`).
"""
function video(frames; fps = 25.0)
    if frames isa AbstractString
        error("vid.video: file paths are not supported in the Julia port " *
              "(no video decoder in the curated registry); pass decoded " *
              "frames (H×W×N array or vector of H×W frames) instead")
    end
    return Video(frames; fps = fps)
end

# ===========================================================================
# vid.operate / vid.evaleach
# ===========================================================================

"""
    operate(v, op)

Operate. MATLAB counterpart: `vid.operate`. Applies the function `op`
to each frame of the video `v` (the MATLAB design/operate engine is
reduced to this functional form in the Julia port).
"""
operate(v::Video, op) = _operate(v, op)

"""
    evaleach(design, video, nargout=1)

Evaluate. MATLAB counterpart: `vid.evaleach`. Evaluates the design
function `design` (applied to each frame) over the video `video`.
"""
function evaleach(design, v::Video; nargout = 1)
    return _evaleach(v, f -> design(f))
end

# ===========================================================================
# Video query helpers (Julia conveniences mirroring the MATLAB Video
# class methods)
# ===========================================================================

"""Number of frames (`vid.Video.nframes`-style query)."""
nframes(v::Video) = _nframes(v)

"""Duration of the video in seconds."""
duration(v::Video) = _vidduration(v)

"""Luminance of a single frame (see `luminance`)."""
luminance(frame) = _luminance(frame)

"""Frame-to-frame motion (see `motionflux`)."""
motionflux(v::Video) = _motionflux(v)

"""Select the `index`-th file of a multi-file video (`vid.Video.selectfile`)."""
selectfile(v::Video, index) = _selectfile(v, index)

end # module vid
