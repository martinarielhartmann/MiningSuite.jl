# Seq.jl — symbolic-sequence namespace (transcription of seq.*)
#
# The MATLAB seq.* operators build symbolic `seq.Sequence` objects from event
# data (onsets + parameters). Here the self-contained data structure and the
# basic operations are transcribed; the full operator (with the MiningSuite
# parameter model) is out of scope for this environment.

"""
    Sequence

A symbolic sequence (seq.sequence): an ordered list of events, each with an
onset time and a value (e.g. pitch, intensity). Extra per-event parameters can
be stored in the `parameters` dictionary.
"""
struct Sequence
    times::Vector{Float64}
    values::Vector{Float64}
    parameters::Dict{String, Vector{Any}}
    function Sequence(times, values; parameters = Dict{String, Vector{Any}}())
        t = Float64.(vec(times)); v = Float64.(vec(values))
        @assert length(t) == length(v) "times and values must have equal length"
        return new(t, v, parameters)
    end
end

"""
    sequence(times, values; parameters=Dict()) -> Sequence

Create a symbolic sequence from onset times and values (seq.sequence).
"""
sequence(times, values; parameters = nothing) =
    Sequence(times, values; parameters = parameters === nothing ? Dict{String,Vector{Any}}() : parameters)

"""Number of events in a sequence."""
nnotes(s::Sequence) = length(s.times)

"""Duration of a sequence (onset of the last event)."""
seqduration(s::Sequence) = isempty(s.times) ? 0.0 : s.times[end]

"""
    ioi(s::Sequence) -> Vector{Float64}

Inter-onset intervals (gaps between consecutive onsets).
"""
function ioi(s::Sequence)
    n = length(s.times)
    return n < 2 ? Float64[] : diff(s.times)
end

"""
    eventdensity(s::Sequence) -> Float64

Events per second (aud.eventdensity / seq event density).
"""
function seqeventdensity(s::Sequence)
    d = seqduration(s)
    return d <= 0 ? 0.0 : length(s.times) / d
end

"""
    segment(s::Sequence, t0, t1) -> Sequence

Return the sub-sequence of events with onsets in [t0, t1].
"""
function seqsegment(s::Sequence, t0, t1)
    keep = (s.times .>= t0) .& (s.times .<= t1)
    return Sequence(s.times[keep], s.values[keep])
end

# ---------------------------------------------------------------------------
# seq.options / seq.input — MATLAB-style key-value option parser
# ---------------------------------------------------------------------------

"""
    seq_options(spec, args) -> Dict

Faithful transcription of `seq.options`: parse MATLAB-style key/value pairs
`["key1", v1, "key2", v2, ...]` against an optionspec. `spec` maps each field
name to a `Dict` describing it:
- `:key`     — option name (string or vector of aliases)
- `:type`    — "String", "Boolean", "Numeric", "Unit" or "Integers"
- `:default` — value used when the key is present but no value follows
- `:choice`  — (optional) allowed string values
Fields without a `:default` default to `0`. Returns a `Dict` of field→value.
"""
function seq_options(spec::Dict, args)
    options = Dict{Any,Any}()
    fields = collect(keys(spec))
    for f in fields
        options[f] = haskey(spec[f], :default) ? spec[f][:default] : 0
    end
    i = 1
    n = length(args)
    while i <= n
        arg = args[i]
        matched = false
        for f in fields
            key = get(spec[f], :key, f)
            keylist = key isa AbstractVector ? key : [key]
            isalias = any(k -> arg isa AbstractString &&
                lowercase(arg) == lowercase(string(k)), keylist)
            if !isalias
                continue
            end
            matched = true
            typ = string(get(spec[f], :type, ""))
            if isempty(typ) || typ == "String"
                if i < n && (args[i+1] isa AbstractString || args[i+1] == 0)
                    i += 1
                    options[f] = args[i]
                else
                    options[f] = get(spec[f], :keydefault, get(spec[f], :default, ""))
                end
            elseif typ == "Boolean"
                if i < n && (args[i+1] isa Number || args[i+1] isa Bool)
                    i += 1; options[f] = args[i]
                elseif i < n && args[i+1] isa AbstractString &&
                    lowercase(args[i+1]) in ("on", "yes")
                    i += 1; options[f] = 1
                elseif i < n && args[i+1] isa AbstractString &&
                    lowercase(args[i+1]) in ("off", "no")
                    i += 1; options[f] = 0
                else
                    options[f] = 1
                end
            else  # Numeric / Unit / Integers
                if i < n && args[i+1] isa Number
                    i += 1; options[f] = args[i]
                else
                    options[f] = get(spec[f], :default, 0)
                end
            end
            break
        end
        matched || break          # a non-key ends the option list
        i += 1
    end
    return options
end

"""
    seq_input(args...; spec=Dict()) -> Dict

`seq.input` — thin wrapper over [`seq_options`](@ref) (as in MATLAB, where
`seq.input` just forwards to `seq.options`).
"""
function seq_input(args...; spec::Dict = Dict{Any,Any}())
    return seq_options(spec, collect(args))
end

# ---------------------------------------------------------------------------
# seq.paramstruct / aud.paramstruct / mus.paramstruct
# ---------------------------------------------------------------------------

"""
    paramstruct(domain, fields, n) -> Dict

`seq.paramstruct` (and its `aud`/`mus` specialisations) — describe the
parameters of an object. Returns a `Dict` with `:domain`, the parameter
`:fields`, and `:n` (best-effort transcription of the MiningSuite parameter
model).
"""
function paramstruct(domain, fields, n)
    return Dict(:domain => domain, :fields => collect(fields), :n => n)
end

"""`aud.paramstruct` — the audio parameter set (onset, offset)."""
aud_paramstruct() = paramstruct("audio", ("onset", "offset"), 1)

"""`mus.paramstruct` — the music parameter set (onset, offset)."""
mus_paramstruct() = paramstruct("music", ("onset", "offset"), 1)
