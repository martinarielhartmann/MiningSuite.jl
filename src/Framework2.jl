# Framework2.jl — I/O, introspection, and preference utilities
# (transcription of sig.savefile / sig.warning / sig.recent / sig.evaleach,
#  pat.val2field, phy.pref, and the aud/mus param & display helpers).

# --- sig.warning -----------------------------------------------------------
"""Emit a MiningSuite-style warning (sig.warning)."""
function sig_warning(operator::AbstractString, message::AbstractString)
    @warn "!!! SigMinr Warning while calling $operator:" message
    return nothing
end

# --- sig.recent ------------------------------------------------------------
const _recent_design = Ref{Any}(nothing)

"""
    sig_recent([d])

Store (if `d` given) or retrieve the most recent design (sig.recent).
"""
function sig_recent(d = nothing)
    if d !== nothing
        _recent_design[] = d
    end
    return _recent_design[]
end

# --- sig.savefile ----------------------------------------------------------
"""
    savefile(path, x; ext=".wav")

Save a signal to a file (sig.savefile). WAV is the primary format here; the
`.mir` container of the original is not reproduced. The extension in `path`
selects the writer; unknown extensions fall back to WAV.
"""
function savefile(path::AbstractString, x::Signal)
    sigsave(path, x)          # WAV writer (the .mir container is not reproduced)
    return path
end

# --- sig.evaleach ----------------------------------------------------------
"""
    evaleach(design, x; chunk::Int = 0)

Evaluate a (lazy) design over `x`, optionally in `chunk`-sample blocks
(sig.evaleach). When `chunk` is 0 (the default) the whole signal is processed
at once; otherwise `x` is split into non-overlapping chunks, the design is
applied to each, and the results are concatenated.
"""
function evaleach(design::Design, x::Signal; chunk::Int = 0)
    if chunk <= 0 || chunk >= length(x.data)
        return evaluate(design)
    end
    parts = []
    n = length(x.data)
    for st in 1:chunk:n
        en = min(st + chunk - 1, n)
        xc = Signal(x.data[st:en], x.sr)
        y = design.f(xc; design.options...)
        push!(parts, y isa Data ? y.ydata : y)
    end
    return vcat(parts...)
end

# --- pat.val2field ---------------------------------------------------------
"""
    pat_val2field(value)

Convert a value to a field-name string (pat.val2field), used to build pattern
memory keys. Numbers are rendered compactly; vectors are joined with "_".
"""
function pat_val2field(value)
    if value isa AbstractVector
        return join(pat_val2field(v) for v in value)
    end
    if value isa Integer
        return string(value)
    end
    if value isa Float64
        return string(round(value, digits = 4))
    end
    return string(value)
end

# --- phy.pref --------------------------------------------------------------
const _phy_pref = Dict{Symbol,Any}(
    :displayIndex => 1,
    :dropFrame => 1,
)

"""
    phy_pref(; kw...)  /  phy_pref()

Get or set the physics preferences (phy.pref): `displayIndex`, `dropFrame`.
"""
function phy_pref(; kwargs...)
    if isempty(kwargs)
        return copy(_phy_pref)
    end
    for (k, v) in kwargs
        _phy_pref[Symbol(k)] = v
    end
    return copy(_phy_pref)
end

# --- aud / mus param & display (simplified introspection) ------------------
"""
    aud_param(kind)

Return the parameter type information for an auditory parameter (aud.param).
A simplified transcription: returns the canonical type symbol for `kind`
(`:onset`, `:offset`, `:attack`, `:decay`).
"""
function aud_param(kind)
    t = Symbol(lowercase(String(kind)))
    valid = (:onset, :offset, :attack, :decay)
    if !in(t, valid)
        throw(ArgumentError("unknown aud param kind: $kind"))
    end
    return (kind = t, type = :paramval, unit = :s)
end

"""
    mus_param(kind)

Return the parameter type information for a musical parameter (mus.param):
`:chro`, `:dia` (letter/accident/octave), `:onset`, `:offset`.
"""
function mus_param(kind)
    t = Symbol(lowercase(String(kind)))
    valid = (:chro, :dia, :onset, :offset)
    if !in(t, valid)
        throw(ArgumentError("unknown mus param kind: $kind"))
    end
    return (kind = t, type = :paramval)
end

"""
    display_sig(x; kwargs...) -> Figure

Display the waveform of a signal (see [`plot_signal`](@ref)). This is the
Julia counterpart of the MATLAB `display` methods for `sig.Signal`,
`aud` and `mus` objects.
"""
display_sig(x::Signal; kwargs...) = plot_signal(x; kwargs...)
const aud_display = display_sig
const mus_display = display_sig

"""Evaluate a video design over its frames (vid.operate / vid.evaleach)."""
function vid_operate(v::Video, op::Function)
    # iterate per frame (v.frames is either a Vector of frames or an H×W×N array)
    n = nframes(v)
    getf(i) = v.frames isa Vector ? v.frames[i] : v.frames[:, :, i]
    return [op(getf(i)) for i in 1:n]
end
"""
`vid_evaleach` — alias of [`vid_operate`](@ref): evaluate a function over
the frames of a [`Video`](@ref) (MATLAB counterpart: `vid.evaleach`).
"""
const vid_evaleach = vid_operate
