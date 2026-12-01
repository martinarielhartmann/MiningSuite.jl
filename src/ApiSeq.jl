# ApiSeq.jl — `seq` module: MATLAB-compatible sequence operators.
#
# The operator names match MATLAB MiningSuite (the `+seq` package,
# R2026a). MATLAB's `+seq` is mostly an object model (Sequence, event,
# param, paramstruct, paramval, syntagm, ...); the top-level entry
# points are `seq.sequence`, `seq.options` and `seq.input`.
#
# MATLAB counterparts implemented here:
#   seq.sequence seq.options seq.input
#   seq.paramstruct seq.param seq.paramval
#   seq.event seq.syntagm

"""
The `seq` namespace: event-sequence object model (MATLAB `+seq` package,
R2026a).

MATLAB's `+seq` is mostly an object model (`Sequence`, event, parameter,
parameter structure, syntagm); the entry points are `seq.sequence` (build a
sequence from event times + parameter values), `seq.options` and
`seq.input` (parse MATLAB-style option strings into sequences).

Operators: `sequence`, `options`, `input`, `event`, `syntagm`,
`paramstruct`, `param`, `paramval`, and the sequence analyses `nnotes`,
`duration`, `ioi` (inter-onset intervals), `eventdensity`, `segment`.
"""
module seq

using ..Miningsuite: Sequence, SeqSequence, SeqEvent, SeqSyntagm,
                      ParamStruct, ParamVal, ParamType,
                      sequence as _sequence,
                      seq_options, seq_input,
                      paramstruct as _paramstruct,
                      type2val,
                      pat_syntagm,
                      nnotes as _nnotes, seqduration, ioi as _ioi,
                      seqeventdensity, seqsegment

# ===========================================================================
# seq.sequence
# ===========================================================================

"""
    sequence(times, values; parameters=nothing)

Symbolic sequence. MATLAB counterpart: `seq.sequence`. `times` are the
event onsets (s) and `values` the event values; `parameters` an
optional parameter dictionary.
"""
sequence(times, values; parameters = nothing) =
    _sequence(times, values; parameters = parameters)

# ===========================================================================
# seq.options / seq.input
# ===========================================================================

"""
    options(spec, args)

Options parser. MATLAB counterpart: `seq.options`. Parses the
MATLAB-style key/value vector `args` against the optionspec `spec`
(see `seq_options`).
"""
options(spec, args) = seq_options(spec, args)

"""
    input(args...; spec=Dict())

Input parser. MATLAB counterpart: `seq.input`. Splits `args` into the
input `x` and the option vector (see `seq_input`).
"""
input(args...; spec) = seq_input(args...; spec = spec)

# ===========================================================================
# seq.paramstruct / seq.param / seq.paramval
# ===========================================================================

"""
    paramstruct(domain, fields, n)

Parameter structure. MATLAB counterpart: `seq.paramstruct`. `domain`
is the parameter domain (e.g. `"audio"`, `"music"`), `fields` the
field names and `n` the number of non-cell fields.
"""
paramstruct(domain, fields, n) = _paramstruct(domain, fields, n)

"""
    param(ps, vals...)

Parameter. MATLAB counterpart: `seq.param`. Builds a parameter value
object from the parameter structure `ps` (a `ParamStruct`) and the
field values `vals...` (one per field, in order).
"""
function param(ps::ParamStruct, vals...)
    p = type2val(ps)
    fields = getfield(p, :fields)
    for (i, v) in enumerate(vals)
        fields[i] = ParamVal(getfield(ps, :fields)[i], v)
    end
    return p
end

"""
    paramval(type, value)

Parameter value. MATLAB counterpart: `seq.paramval`.
"""
paramval(type, value) = ParamVal(type, value)

# ===========================================================================
# seq.event / seq.syntagm
# ===========================================================================

"""
    event(sequence, param, prev=missing, suffix=missing)

Event. MATLAB counterpart: `seq.event`. Creates a sequence event with
parameter `param`, appended to `sequence` (a `SeqSequence`) after the
previous event `prev`. Returns the `SeqEvent`.
"""
event(sequence, param, prev = missing, suffix = missing) =
    SeqEvent(sequence, param, prev, suffix)

"""
    syntagm(prev, next, root; memorize=1, options=nothing)

Syntagm. MATLAB counterpart: `seq.syntagm`. The pattern-mining driver
loop between the events `prev` and `next` (see `pat_syntagm`).
"""
syntagm(prev, next, root; memorize = 1, options = nothing) =
    pat_syntagm(prev, next, root; memorize = memorize, options = options)

# ===========================================================================
# sequence query helpers (Julia conveniences mirroring the MATLAB
# Sequence class methods)
# ===========================================================================

"""Number of events (`s.numberOfNotes`-style query)."""
nnotes(s::Sequence) = _nnotes(s)

"""Sequence duration (onset of the last event)."""
duration(s::Sequence) = seqduration(s)

"""Inter-onset intervals."""
ioi(s::Sequence) = _ioi(s)

"""Event density (events per second)."""
eventdensity(s::Sequence) = seqeventdensity(s)

"""Sub-sequence of the events with onsets in `[t0, t1]`."""
segment(s::Sequence, t0, t1) = seqsegment(s, t0, t1)

end # module seq
