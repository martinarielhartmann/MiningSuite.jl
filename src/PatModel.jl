# PatModel.jl — transcription of the `pat` object model
# (pat.event / pat.syntagm / pat.pattern / pat.occurrence / pat.memory /
#  pat.memostruct). Events reuse the `SeqEvent` node type; the pattern
# memorisation engine is transcribed to a working degree.

"""`pat.event` (pat.event): create a pattern event node."""
function pat_event(sequence, param, prev = missing, suffix = missing)
    return SeqEvent(sequence, param, prev, suffix)
end

# `pat_syntagm` (pat.syntagm — the pattern-mining driver loop) is defined in
# PatLearn.jl (included after this file):
#   * the 5-positional-arg form `(prev, next, root, cyclic, options)` used by
#     mus.score returns `(syntagm, del)`;
#   * the 2-positional-arg form `(prev, next, root; memorize, options)`
#     returns the syntagm.

# ---------------------------------------------------------------------------
# Pattern node (pat.pattern)
# ---------------------------------------------------------------------------
"""
PatPattern — a node in the pattern tree returned by [`pat.analyze`](@ref).

MATLAB counterpart: `pat.pattern`. Each pattern is a node with a `parent`
and a `children` list (the patterns that extend it), the `parameter`
values shared by all of its occurrences, and bookkeeping used by the
mining algorithms: `occurrence` (the number of occurrences found so far),
`general` / `specific` (the event intervals the pattern generalizes /
matches), `root` (the root pattern of the tree), `closed` (whether the
pattern is closed, i.e. not a strict extension of a frequent pattern with
the same support) and `memory` (a learned-memory handle when the pattern
has been memorized via `pat.creatememory`).
"""
mutable struct PatPattern
    id
    parent
    children::Vector{Any}
    parameter
    general
    specific
    occurrence
    root
    children_count
    memory
    address
    specificmodel
    closed
    function PatPattern(id = missing, parent = missing, parameter = missing,
                        ps = missing, root = missing)
        o = new(id, parent, Any[], parameter, Any[], Any[], missing, missing,
                0, missing, 0, Any[], 1)
        if root === missing
            root = !isemptyval(parent) && parent isa PatPattern ?
                getfield(parent, :root, missing) : missing
        end
        # address bookkeeping (pat.pattern constructor)
        if isemptyval(root)
            if isemptyval(parent) || !(parent isa PatPattern)
                o.address = 0
            else
                o.address = 1
                parent.address = 1
            end
        else
            root.address = getfield(root, :address, 0) + 1
            o.address = root.address
        end
        if !isemptyval(parent) && parent isa PatPattern
            push!(parent.children, o)
        end
        # memory (pat.creatememory): from the paramstruct or the parameter
        if !isemptyval(ps)
            o.memory = memory(ps, o)
        elseif !isemptyval(parameter)
            o.memory = memory(parameter, o)
        end
        # link to the general / specific siblings (pat.pattern.connect2*)
        if !isemptyval(parent) && parent isa PatPattern &&
           !isemptyval(o.parameter)
            pattern_connect2general!(o, root)
            pattern_connect2specific!(o, root)
        end
        return o
    end
end

"""`pat.pattern` (pat.pattern): create/extend a pattern node."""
function pat_pattern(id, parent, parameter = missing, ps = missing)
    return PatPattern(id, parent, parameter, ps)
end

"""
    pattern_occurrence(p, prefix, suffix) -> PatOccurrence

`pat.pattern.occurrence` — create an occurrence of the pattern `p` and
register it in `p.occurrence` (resetting `closed` when the parent has the
same number of occurrences).
"""
function pattern_occurrence(p::PatPattern, prefix = missing, suffix = missing)
    occ = PatOccurrence(p, prefix, suffix)
    if isemptyval(p.occurrence)
        p.occurrence = Any[occ]
    else
        push!(p.occurrence, occ)
    end
    par = p.parent
    if !isemptyval(par) && par isa PatPattern
        po = getfield(par, :occurrence, Any[])
        if !isemptyval(po) && po isa AbstractVector &&
           length(po) == length(p.occurrence)
            p.closed = 0
        end
    end
    return occ
end

# ---------------------------------------------------------------------------
# Occurrence (pat.occurrence)
# ---------------------------------------------------------------------------
"""
PatOccurrence — one occurrence of a [`PatPattern`](@ref).

MATLAB counterpart: `pat.occurrence`. An occurrence records where in the
sequence a pattern happens: `prefix` (the event chain ending just before
the match) and `suffix` (the event chain matched by the pattern), plus the
`cycle` / `phase` / `round` / `length` fields used by cyclic pattern
analysis (`pat.cyclic`).
"""
mutable struct PatOccurrence
    id
    pattern
    prefix
    suffix
    specific
    general
    extensions::Vector{Any}
    cycle
    phase
    round
    length
    function PatOccurrence(pattern, prefix = missing, suffix = missing)
        o = new(missing, pattern, prefix, suffix, Any[], Any[], Any[],
                missing, missing, missing, 0)
        o.id = 1
        # the target event (a syntagm resolves to its `to` event)
        to = suffix isa SeqSyntagm ? getfield(suffix, :to, missing) : suffix
        param = getfield(pattern, :parameter, missing)
        o.length = isemptyval(prefix) ? 0 : getfield(prefix, :length, 0) + 1
        if !isemptyval(to) && to isa SeqEvent
            toocc = getfield(to, :occurrences, Any[])
            if isemptyval(toocc)
                toocc = Any[]
            else
                toocc = toocc isa AbstractVector ? toocc : Any[toocc]
            end
            if isemptyval(prefix) ||
               isemptyval(getfield(prefix, :prefix, missing))
                # link the generalisation lattice at the root level
                for o2 in toocc
                    p2 = getfield(o2.pattern, :parameter, missing)
                    if isemptyval(param) || isemptyval(p2)
                        continue
                    end
                    if _implies(p2, param)
                        push!(o2.general, o)
                        push!(o.specific, o2)
                    elseif isemptyval(getfield(o2, :prefix, missing)) &&
                           _implies(param, p2)
                        push!(o2.specific, o)
                        push!(o.general, o2)
                    end
                end
            else
                if prefix isa PatOccurrence
                    push!(prefix.extensions, o)
                end
                genocc = isempty(toocc) ? missing : toocc[1]
                if genocc isa PatOccurrence
                    gp = getfield(genocc.pattern, :parent, missing)
                    if isemptyval(gp)
                        push!(genocc.specific, o)
                        push!(o.general, genocc)
                    end
                end
            end
            # register this occurrence on the target event (pat.event.occurrence)
            event_occurrence!(to, o)
        end
        return o
    end
end

"""`track_cycle` on an occurrence (pat.occurrence.track_cycle) — working degree."""
function track_cycle(occ, syntagm, root, options)
    return occ
end

# ---------------------------------------------------------------------------
"""`pat.memostruct` (pat.memostruct): a memo structure over events."""
mutable struct PatMemoStruct
    root
    occ0
    fields::Vector{Any}
    v
    function PatMemoStruct(ps)
        # the initpattern form (mus/score.m initpattern)
        root = PatPattern([], [], [], ps)
        occ0 = PatOccurrence(root, missing, missing)
        PatPattern([], root, ps)
        v = root.children[1]
        v.general = [root]
        root.specific = [v]
        return new(root, occ0, Any[], v)
    end
    function PatMemoStruct(ps, pattern)
        # `pat.memostruct(param, pattern)`: sub-memory of each non-empty
        # field of `ps` (index 9 — the inter-onset field — is skipped).
        fields = Any[]
        pfields = getfield(ps, :fields, Any[])
        if pfields isa AbstractVector
            for (i, f) in enumerate(pfields)
                if i == 9
                    continue
                end
                if isemptyval(f)
                    push!(fields, missing)
                else
                    push!(fields, memory(f, pattern))
                end
            end
        end
        occ0 = PatOccurrence(pattern, missing, missing)
        return new(pattern, occ0, fields, missing)
    end
end

"""`initpattern` helper used by mus.score."""
function initpattern(ps, options = nothing)
    return PatMemoStruct(ps)
end
