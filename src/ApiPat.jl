# ApiPat.jl — `pat` module: MATLAB-compatible pattern-mining operators.
#
# The operator names match MATLAB MiningSuite (the `+pat` package,
# R2026a). MATLAB's `+pat` is mostly an object model (pattern,
# occurrence, memory, memostruct, event, syntagm, memoparam); the
# top-level entry points are `pat.analyze`, `pat.cyclic`,
# `pat.creatememory`, `pat.overlap`, `pat.val2field` and `pat.verbose`.
#
# MATLAB counterparts implemented here:
#   pat.analyze pat.cyclic pat.creatememory pat.overlap pat.val2field
#   pat.verbose
#   pat.event pat.pattern pat.occurrence pat.memory pat.memostruct
#   pat.memoparam pat.syntagm

"""
The `pat` namespace: pattern-mining operators (MATLAB `+pat` package,
R2026a).

MATLAB's `+pat` mines repeated patterns from event sequences: a `pattern`
is a node in a tree of overlapping patterns, an `occurrence` records where a
pattern happens, and a `memory` stores learned patterns for recognition.

Operators: `analyze` (mine patterns from a sequence, returning the root
pattern and the annotated sequence), `cyclic` (cyclic pattern analysis),
`creatememory`, and the object-model accessors `pattern`, `occurrence`,
`memory`, `memostruct`, `memoparam`, `event`, `syntagm`, `overlap`,
`closed`, `verbose`, `val2field`.
"""
module pat

using ..Miningsuite: Sequence, SeqSequence, SeqEvent, SeqSyntagm,
                      PatPattern, PatOccurrence, PatMemoStruct,
                      PatMemoParam, PatMemory,
                      ParamStruct, ParamType, ParamVal,
                      # top-level operators
                      pat_analyze_seq as _analyze_seq,
                      pat_analyze as _analyze_tokens,
                      pat_creatememory,
                      pat_cyclic,
                      overlap as _overlap,
                      closed as _closed,
                      verbose as _verbose,
                      pat_val2field as _val2field,
                      # object model
                      pat_event, pat_pattern,
                      pattern_occurrence,
                      memory as _memory,
                      memoparam as _memoparam,
                      pat_syntagm,
                      type2val

# ===========================================================================
# pat.analyze
# ===========================================================================

"""
    analyze(inputsequence; options=nothing)

Pattern analysis. MATLAB counterpart: `pat.analyze`. Mines the
recurring patterns of the symbolic sequence `inputsequence` (a
`Sequence`/`SeqSequence` or any iterable of tokens). Returns the
pattern tree `root` and the event sequence.
"""
function analyze(inputsequence; options = nothing)
    if inputsequence isa Sequence
        return _analyze_seq(inputsequence.times; options = options)
    end
    return _analyze_seq(inputsequence; options = options)
end

# ===========================================================================
# pat.cyclic
# ===========================================================================

"""
    cyclic(val; period=0)

Cyclic pattern detection. MATLAB counterpart: `pat.cyclic`. Returns
the cycles of the (token) sequence `val`: a vector of `(period,
strength)` pairs.
"""
cyclic(val; period = 0) = pat_cyclic(val; period = period)

# ===========================================================================
# pat.creatememory
# ===========================================================================

"""
    creatememory(param, pattern)

Pattern memory. MATLAB counterpart: `pat.creatememory`. Builds the
memory of the pattern `pattern` from the parameter `param` (a
`ParamStruct` — a `PatMemoStruct` — or a `ParamType` — a
`PatMemoParam`).

The token-based convenience form `creatememory(tokens; minlen, maxlen,
mincount)` memorises all recurring subsequences of `tokens`.
"""
creatememory(param, pattern) = _memory(param, pattern)

creatememory(tokens; minlen::Int = 2, maxlen::Int = 6, mincount::Int = 2) =
    pat_creatememory(tokens; minlen = minlen, maxlen = maxlen,
                     mincount = mincount)

# ===========================================================================
# pat.overlap / pat.closed / pat.verbose
# ===========================================================================

"""
    overlap(val=0)

Overlap mode. MATLAB counterpart: `pat.overlap`. `val` selects the
overlap mode of the pattern memorisation (0/1/2).
"""
overlap(val = 0) = _overlap(val)

"""
    closed(val=0)

Closed mode. MATLAB counterpart: `pat.closed`.
"""
closed(val = 0) = _closed(val)

"""
    verbose(v=0)

Verbosity. MATLAB counterpart: `pat.verbose`.
"""
verbose(v = 0) = _verbose(v)

# ===========================================================================
# pat.val2field
# ===========================================================================

"""
    val2field(value, value2=nothing)

Value to field. MATLAB counterpart: `pat.val2field`. Maps the value
`value` (and the sub-value `value2`) to the corresponding field name.
"""
function val2field(value, value2 = nothing)
    return _val2field(value)
end

# ===========================================================================
# object model (MATLAB classes of +pat)
# ===========================================================================

"""
    event(sequence, param, prev=missing, suffix=missing)

Pattern event. MATLAB counterpart: `pat.event` (class `pat.event`).
"""
event(sequence, param, prev = missing, suffix = missing) =
    pat_event(sequence, param, prev, suffix)

"""
    pattern(id, parent, parameter=missing, ps=missing)

Pattern. MATLAB counterpart: `pat.pattern` (class `pat.pattern`).
Creates/extends the pattern node `id` under `parent`.
"""
pattern(id, parent, parameter = missing, ps = missing) =
    pat_pattern(id, parent, parameter, ps)

"""
    occurrence(pattern, prefix=missing, suffix=missing)

Occurrence. MATLAB counterpart: `pat.occurrence` (class
`pat.occurrence`). Creates an occurrence of the pattern `pattern` and
registers it in `pattern.occurrence`.
"""
occurrence(pattern, prefix = missing, suffix = missing) =
    pattern_occurrence(pattern, prefix, suffix)

"""
    memory(param, pattern)

Memory. MATLAB counterpart: `pat.memory` (class `pat.memory`).
"""
memory(param, pattern) = _memory(param, pattern)

"""
    memostruct(ps[, pattern])

Memo structure. MATLAB counterpart: `pat.memostruct` (class
`pat.memostruct`).
"""
memostruct(ps, pattern = missing) =
    ismissing(pattern) ? PatMemoStruct(ps) : PatMemoStruct(ps, pattern)

"""
    memoparam(param, pattern)

Memo parameter. MATLAB counterpart: `pat.memoparam` (class
`pat.memoparam`).
"""
memoparam(param, pattern) = _memoparam(param, pattern)

"""
    syntagm(prev, next, root; memorize=1, options=nothing)

Syntagm. MATLAB counterpart: `pat.syntagm` (class `pat.syntagm`). The
pattern-mining driver loop between the events `prev` and `next`.
"""
syntagm(prev, next, root; memorize = 1, options = nothing) =
    pat_syntagm(prev, next, root; memorize = memorize, options = options)

end # module pat
