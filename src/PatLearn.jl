# PatLearn.jl — the pattern-learning mechanism of the `pat` package
# (pat.memoparam, pat.memory, pat.memostruct learn, and a working-degree
#  transcription of pat.pattern.link).
#
# This is the core of the MiningSuite pattern-mining algorithm: as the
# sequence is parsed event by event, each parameter of each occurrence is
# *learned* against a pool of memory objects, which record, for every
# memorised value, the set of (prefix, suffix) occurrence pairs that have
# been observed for it. When a memorised value is followed by a new suffix,
# the closure is extended through `pattern_link` (working degree: the
# closure-test and `issuffix` bookkeeping of MATLAB are simplified).

# ---------------------------------------------------------------------------
# pat.memoparam — a memory for a single parameter
# ---------------------------------------------------------------------------

"""Internal: `implies` test normalised to a Bool (the `implies` methods
return a Bool with `nargout=1` and a `(test, param)` tuple otherwise)."""
function _implies(a, b)
    r = implies(a, b)
    return r isa Tuple ? r[1] : r
end

"""
    implies(a, b; nargout=1)

Fallback (working degree) for `implies` on missing / empty parameter
fields or mixed parameter types (the specific methods only cover
`(ParamType, ParamType)`, `(ParamVal, ParamVal)` and
`(ParamStruct, ParamStruct)`): an empty value implies only an empty
(empty-valued) counterpart, and a concrete value implies an empty
one. Follows `seq.paramval.implies`.
"""
function implies(a, b; nargout = 1)
    va = isemptyval(a) ? missing : getfield_val(a, :value)
    vb = isemptyval(b) ? missing : getfield_val(b, :value)
    if isemptyval(vb) || val_empty(vb)
        test = true
    elseif isemptyval(va) || val_empty(va)
        test = false
    else
        test = a === b ||
            (va isa Number && vb isa Number && abs(va - vb) < 0.02)
    end
    return nargout < 2 ? test : (test, b)
end

"""
    PatMemoParam

A parameter memory (the `pat.memoparam` class): for a parameter of a
pattern, it stores the memorised `values` and, for each value, the `content`
— a list of `(prefix, suffix)` occurrence pairs observed for that value —
plus optional `general` / `inter` sub-memories for derived and inter-onset
parameters.
"""
mutable struct PatMemoParam
    pattern
    values::Vector{Any}
    content::Vector{Any}
    general
    inter
end

"""
    memoparam(param, pattern) -> PatMemoParam

`pat.memoparam` — build a parameter memory for `pattern`: the general and
inter parameters (when present on a non-concrete `param`) get their own
sub-memory via [`memory`](@ref).
"""
function memoparam(param, pattern)
    o = PatMemoParam(pattern, Any[], Any[], missing, missing)
    gen = getfield_val(param, :general)
    if !(param isa ParamVal) && !isemptyval(gen)
        o.general = memory(gen[1], pattern)
    end
    inter = getfield_val(param, :inter)
    if !(param isa ParamVal) && !(param isa ParamDesc) &&
       !isemptyval(inter)
        o.inter = memory(inter[1], pattern)
    end
    return o
end

"""
    memory(param, pattern)

`pat.memory` — build the appropriate memory object for a parameter: a
[`PatMemoStruct`](@ref) for a parameter structure, a
[`PatMemoParam`](@ref) otherwise.
"""
function memory(param, pattern)
    if param isa ParamStruct
        return PatMemoStruct(param, pattern)
    end
    return memoparam(param, pattern)
end

"""
    memoparam_find(obj, param, specif) -> (idx, memo, value)

`pat.memoparam.find` — look up the (concrete) value of `param` in the
memory: an exact (±0.02) match in `obj.values` returns its index, memorised
content and canonical value; failing that, the same lookup is done in the
`sibling` memories of `specif`. `idx` is `0` when nothing matches.
"""
function memoparam_find(obj::PatMemoParam, param, specif = Any[])
    if param isa ParamType
        return (0, missing, missing)
    end
    value = param isa ParamVal ? param.value : param
    if value isa NamedTuple && haskey(value, :letter)
        value = value.letter
    end
    if isemptyval(value)
        return (0, missing, missing)
    end
    idx = 0
    memo = missing
    if !isempty(obj.values) && value isa Number
        bestd = Inf
        for (i, v) in enumerate(obj.values)
            if v isa Number
                d = abs(Float64(value) - Float64(v))
                if d < bestd
                    (bestd, idx) = (d, i)
                end
            end
        end
        if idx != 0 && bestd < 0.02
            value = obj.values[idx]
            memo = obj.content[idx]
        end
    end
    if idx == 0 && !isempty(specif) && value isa Number
        for spec in specif
            if isemptyval(spec) || !Base.isdefined(spec, :values)
                continue
            end
            bestd = Inf
            for (i, v) in enumerate(spec.values)
                if v isa Number
                    d = abs(Float64(value) - Float64(v))
                    if d < bestd
                        (bestd, idx) = (d, i)
                    end
                end
            end
            if idx != 0 && bestd < 0.02
                value = spec.values[idx]
                memo = spec.content[idx]
                break
            end
        end
    end
    if idx == 0
        idx = missing
        memo = missing
    end
    return (idx, memo, value)
end

"""
    memoparam_learn(obj, param, occ, succ, parent, specif=[];
                    cyclic=0, root=missing, options=nothing, detect=0)
    -> (obj, paramemo)

`pat.memoparam.learn` — learn the (concrete) value of `param` for the
occurrence `occ` followed by `succ`:

  * the value is looked up (or memorised) with the observed
    `(occ, succ)` pair;
  * when a memorised value is followed by a *new* suffix, the pattern
    closure is extended through [`pattern_link`](@ref) (when `detect ≠ 0`);
  * a concrete value whose memorised content is a parameter structure is
    extended the same way;
  * `general` / `inter` sub-memories are learned recursively (the `inter`
    sub-memory additionally triggers a closure extension when it resolves to
    a pattern);
  * finally, when `param` is a concrete value, the memory is combined with
    the sibling memories (`pat.memory.combine`, working degree).
"""
function memoparam_learn(obj::PatMemoParam, param, occ, succ, parent,
                         specif = Any[]; cyclic = 0, root = missing,
                         options = nothing, detect = 0)
    # MATLAB paramval / paramstruct are value classes: `paramemo = param`
    # copies, so the later `paramemo.value = memo` must not alias (and
    # corrupt) the caller's parameter.
    paramemo = param_copy(param)
    if param isa ParamType
        return (obj, paramemo)
    end
    (idx, memo, value) = memoparam_find(obj, param, specif)
    if !isemptyval(value)
        if !isemptyval(memo)
            if memo isa Vector && !isempty(memo) &&
               memo[1] isa Tuple && length(memo[1]) == 2
                # cell-like content: a list of (occ, succ) pairs
                mocc, msucc = memo[1]
                # (pat.memoparam.learn): a memorised suffix different from
                # the current one triggers the closure test / link
                cond = (msucc isa SeqSyntagm &&
                        getfield(succ, :to, missing) != getfield(msucc, :to, missing) &&
                        mocc != occ) ||
                       (msucc isa SeqEvent && succ != msucc)
                if cond
                    if detect != 0
                        pattern_link(parent, memo, occ, succ, cyclic, root,
                                     options)
                    end
                    if idx === missing
                        push!(obj.values, value)
                        push!(obj.content, Tuple[(occ, succ)])
                    elseif succ != memo[end][2]
                        push!(memo, (occ, succ))
                    end
                end
            elseif memo isa ParamStruct &&
                   !_implies(getfield(succ, :parameter, missing), memo)
                # paramstruct content: extend the closure when the suffix
                # does not imply the memorised structure
                if detect != 0
                    pattern_link(parent, idx === missing ? memo : memo,
                                 occ, succ, cyclic, root, options)
                end
                if idx === missing
                    push!(obj.values, value)
                    push!(obj.content, Tuple[(occ, succ)])
                elseif succ != memo[end][2]
                    push!(memo, (occ, succ))
                end
            else
                # plain content
                if idx === missing
                    push!(obj.values, value)
                    push!(obj.content, Tuple[(occ, succ)])
                elseif memo isa Vector && succ != memo[end][2]
                    push!(memo, (occ, succ))
                end
            end
        else
            # first observation of this value
            push!(obj.values, value)
            push!(obj.content, Tuple[(occ, succ)])
        end
        if paramemo isa ParamVal
            paramemo.value = memo
        end

        if param isa ParamVal
            # inter sub-memory: learn the inter-onset interval, and extend
            # the closure when it resolves to a pattern
            if !isemptyval(obj.inter) && !isemptyval(getfield(parent, :parent,
                                                             missing))
                # the `inter` sub-memories of the sibling memories
                specifi = Any[]
                for s in specif
                    if isemptyval(s)
                        push!(specifi, missing)
                    else
                        push!(specifi, getfield(s, :inter, missing))
                    end
                end
                inter = getfield(param, :inter, missing)
                (obj.inter, paramemo.inter) = memoparam_learn(
                    obj.inter, inter, occ, succ, parent,
                    specifi; cyclic = cyclic, root = root,
                    options = options, detect = detect)
                obj.inter = patmemory_combine(
                    obj.inter, :general, inter, occ, succ, parent,
                    specifi; cyclic = cyclic, root = root,
                    options = options, detect = detect)
                iv = getfield(getfield(paramemo, :inter, missing), :value,
                              missing)
                if !isemptyval(iv) && iv isa PatPattern
                    for c in getfield(parent, :children, Any[])
                        if _implies(getfield(c, :parameter, missing),
                                    getfield(iv, :parameter, missing))
                            return (obj, paramemo)
                        end
                    end
                    pattern_link(parent, Tuple[(occ, succ)], occ, succ,
                                 cyclic, root, options)
                end
            end
            # combine with the sibling memories (pat.memory.combine on the
            # `general` field, with the original — unmodified — param)
            obj = patmemory_combine(obj, :general, param, occ, succ,
                                    parent, specif; cyclic = cyclic,
                                    root = root, options = options,
                                    detect = detect)
        end
    end
    return (obj, paramemo)
end

# ---------------------------------------------------------------------------
# pat.memostruct — learn (the parametric description of an extension)
# ---------------------------------------------------------------------------

"""
    memostruct_find(obj, param, specif) -> (idx, memo, value)

`pat.memostruct.find` (working degree) — find on the first non-empty field
sub-memory (or `(0, [], [])` when none is built).
"""
function memostruct_find(obj::PatMemoStruct, param, specif = Any[])
    for f in getfield(obj, :fields, Any[])
        if f isa PatMemoParam
            return memoparam_find(f, param, specif)
        end
    end
    return (0, missing, missing)
end

"""
    memostruct_learn(obj, param, occ, succ, parent, specif=[];
                     cyclic=0, root=missing, options=nothing, detect=0)
    -> (obj, param)

`pat.memostruct.learn` — learn the parametric description of an extension:
the `fields` sub-memories are learned with [`patmemory_combine`](@ref)
(`pat.memory.combine` on the `'fields'` field).
"""
function memostruct_learn(obj::PatMemoStruct, param, occ, succ, parent,
                          specif = Any[]; cyclic = 0, root = missing,
                          options = nothing, detect = 0)
    if !(param isa SeqParam)
        error("memostruct_learn: param must be a seq parameter")
    end
    specifmemo = Any[]
    for s in specif
        push!(specifmemo, getfield(s, :memory, missing))
    end
    obj = patmemory_combine(obj, :fields, param, occ, succ, parent,
                            specifmemo; cyclic = cyclic, root = root,
                            options = options, detect = detect)
    return (obj, param)
end

# ---------------------------------------------------------------------------
# pat.memory.combine (working degree)
# ---------------------------------------------------------------------------

"""
    patmemory_combine(obj, field, param, occ, succ, parent, specif,
                      cyclic, root, options, detect)

`pat.memory.combine` (working degree): for each sub-memory of the field,
call `learn` on it with the matching sub-parameter. The `field` name of the
memory object and the parameter are looked up with `getfield`; fields that
are not present on either side are skipped.
"""
function patmemory_combine(obj, field, param, occ, succ, parent,
                           specif = Any[]; cyclic = 0, root = missing,
                           options = nothing, detect = 0)
    fieldname = field isa Symbol ? field : Symbol(field)
    objf = getfield_val(obj, fieldname)
    if isemptyval(objf)
        return obj
    end
    # a sub-memory may be a single memory (pat.memoparam.general) or an
    # array of them (pat.memostruct.fields)
    isvec = objf isa AbstractVector
    objvec = isvec ? objf : Any[objf]
    paramf = getfield_val(param, fieldname)
    if isemptyval(paramf)
        return obj
    end
    if !(paramf isa AbstractVector)
        paramf = Any[paramf]
    end
    # the corresponding fields of the sibling memories (pat.memory.combine)
    specifields = Any[]
    for s in specif
        f = getfield_val(s, fieldname)
        if isemptyval(f)
            continue
        end
        push!(specifields, f isa AbstractVector ? f : Any[f])
    end
    for (i, mem) in enumerate(objvec)
        if isemptyval(mem)
            continue
        end
        if i > length(paramf)
            break
        end
        parami = paramf[i]
        isemptyval(parami) && continue
        specifi = Any[]
        for sf in specifields
            if sf isa AbstractVector && i <= length(sf) && !isemptyval(sf[i])
                push!(specifi, sf[i])
            end
        end
        if mem isa PatMemoParam
            (newmem, _) = memoparam_learn(mem, parami, occ, succ, parent,
                                          specifi; cyclic = cyclic,
                                          root = root, options = options,
                                          detect = detect)
            isvec ? (objf[i] = newmem) : setfield!(obj, fieldname, newmem)
        elseif mem isa PatMemoStruct
            (newmem, _) = memostruct_learn(mem, parami, occ, succ, parent,
                                           specifi; cyclic = cyclic,
                                           root = root, options = options,
                                           detect = detect)
            isvec ? (objf[i] = newmem) : setfield!(obj, fieldname, newmem)
        end
    end
    return obj
end

# ---------------------------------------------------------------------------
# pat.pattern.link (working degree)
# ---------------------------------------------------------------------------

"""
    pattern_link(obj1, memo, pref, suff, cyclic, root, options) -> pattern

Working-degree transcription of `pat.pattern.link`: extend the pattern
`obj1` with the closure described by `memo` (a list of `(prefix, suffix)`
occurrence pairs), the prefix occurrence `pref` and the suffix occurrence
`suff`. The transcription keeps the core of the mechanism:

  1. the suffix event and the last events of the memorised suffixes are
     resolved (a syntagm resolves to its `to` event);
  2. the closure is rejected when the suffix event is already one of the
     memorised suffixes, or when `pref` matches a memorised prefix, or when
     a memorised prefix carries a cycle;
  3. the parameter of the extension is the `common` of the suffix
     parameter and the parameters of all memorised suffixes (the
     `nointer` form when `obj1` has no parent);
  4. the extension is rejected when the parameter is not defined on
     `obj1`, when a child of `obj1` already carries it, or when the prefix
     cycle is not implied by the parameter;
  5. otherwise a new child pattern is created and returned.

The MATLAB `closuretest` (closure-depth test) and the `issuffix` bookkeeping
are simplified away (working degree).
"""
function pattern_link(obj1::PatPattern, memo, pref, suff, cyclic, root,
                      options)
    # 1. resolve the suffix event (a syntagm resolves to its `to` event)
    last2 = suff isa SeqSyntagm ? suff.to : suff

    # 2. reject degenerate closures and collect the memorised suffix events
    last1 = Any[]
    for (mocc, msucc) in memo
        e = msucc isa SeqSyntagm ? msucc.to : msucc
        if isequal(e, last2)
            return missing
        end
        if isequal(mocc, pref) && getfield(pref, :length, 0) > 0
            return missing
        end
        if !isemptyval(getfield(mocc, :cycle, missing))
            # cyclic memorised prefix: drop the entry
            continue
        end
        push!(last1, e)
    end
    if isempty(last1)
        return missing
    end

    # 3. common parameter (a syntagm suffix resolves to its `paraminter`)
    param = suff isa SeqSyntagm ? syntagm_parameter(suff) :
        getfield(suff, :parameter, missing)
    if param === missing
        return missing
    end
    if isemptyval(getfield(obj1, :parent, missing))
        param = param_nointer(param)
    end
    # MATLAB: `param = memo{i}{2}.parameter.common(param, options)` — the
    # memorised event's parameter is the mutated result (obj1 of common)
    for e in last1
        pe = getfield(e, :parameter, missing)
        pe === missing && continue
        param = common(pe, param, options)
    end

    # 4. checks
    if !isdefined_param(param, obj1)
        return missing
    end
    for c in getfield(obj1, :children, Any[])
        if param_isequal(param, getfield(c, :parameter, missing), options)
            return missing
        end
    end
    precycle = getfield(pref, :cycle, missing)
    if !isemptyval(precycle) && cyclic != 0
        cyc = length(precycle) == 1 ? precycle : precycle[2]
        if !_implies(param, getfield(cyc, :parameter, missing))
            return missing
        end
    end

    # 5. create the child (the constructor appends it to obj1.children,
    #    allocates its address and links it to its general / specific
    #    siblings; `root` is the root of the pattern tree, as in MATLAB's
    #    pat.pattern(root, parent, param))
    root_ = !isemptyval(root) ? root : getfield(obj1, :root, missing)
    obj2 = PatPattern(missing, obj1, param, missing, root_)
    obj2.root = root_
    # record the occurrences of the new pattern (working degree)
    newocc = pattern_occurrence(obj2, pref, suff)
    return obj2
end

"""Shallow copy of a seq parameter (MATLAB value-class semantics)."""
function param_copy(p::ParamVal)
    pt = getfield(p, :type, missing)
    pv = ParamVal(pt === missing ? ParamType("") : pt,
                  getfield(p, :value, missing))
    pv.name = String(getfield(p, :name, ""))
    pv.inter = getfield(p, :inter, missing)
    pv.setgeneral = getfield(p, :setgeneral, missing)
    return pv
end
function param_copy(p::ParamStruct)
    ps2 = ParamStruct(String(getfield(p, :name, "")),
                      copy(getfield(p, :names, String[])),
                      getfield(p, :iscell, false),
                      getfield(p, :validfield, (i, o) -> true))
    ps2.fields = copy(getfield(p, :fields, Any[]))
    return ps2
end
param_copy(p) = p

"""`param.nointer` (in place, as in MATLAB: clears the inter-onset
interval of the fields and returns the same object)."""
function param_nointer!(p::ParamVal)
    p.inter = missing
    return p
end
function param_nointer!(p::ParamStruct)
    for i in 1:length(getfield(p, :fields, Any[]))
        f = p.fields[i]
        if f isa ParamVal
            p.fields[i] = param_nointer!(f)
        end
    end
    return p
end
param_nointer!(p) = p

"""`param.nointer` with MATLAB value-class semantics: returns a copy of
`p` with the inter-onset intervals cleared (the input is not mutated)."""
function param_nointer(p)
    c = param_copy(p)
    return param_nointer!(c)
end

"""`field.isdefined` of a paramval: the value is non-empty (struct values
must carry a non-empty number / letter / inbar entry)."""
function field_isdefined(f::ParamVal)
    v = getfield(f, :value, missing)
    if isemptyval(v)
        return false
    end
    if v isa NamedTuple
        for key in (:number, :letter, :inbar)
            if haskey(v, key)
                return !isemptyval(getfield(v, key, missing))
            end
        end
        return true
    end
    if v isa Dict
        for key in ("number", "letter", "inbar")
            if haskey(v, key)
                return !isemptyval(v[key])
            end
        end
        return true
    end
    return true
end

"""Internal: `param.isdefined(obj)` — true when at least one field of the
parameter carries a defined value (seq.paramstruct.isdefined)."""
function isdefined_param(param, obj1)
    if param isa ParamStruct
        for f in getfield(param, :fields, Any[])
            if !isemptyval(f) &&
               ((f isa ParamVal && field_isdefined(f)) ||
                !(f isa ParamVal))
                return true
            end
        end
        return false
    end
    if param isa ParamVal
        return field_isdefined(param)
    end
    return !isemptyval(param)
end

"""Internal: `param1.isequal(param2, options)` (working degree: name plus
numeric value with the usual 0.02 tolerance; struct parameters are
compared field by field)."""
function param_isequal(p1, p2, options = nothing)
    if isemptyval(p1)
        return isemptyval(p2)
    end
    if isemptyval(p2)
        return false
    end
    if p1 isa ParamStruct && p2 isa ParamStruct
        f1 = getfield(p1, :fields, Any[])
        f2 = getfield(p2, :fields, Any[])
        f1 = f1 isa AbstractVector ? f1 : Any[]
        f2 = f2 isa AbstractVector ? f2 : Any[]
        if length(f1) != length(f2)
            return false
        end
        for i = 1:length(f1)
            a = f1[i]; b = f2[i]
            if isemptyval(a) && isemptyval(b)
                continue
            end
            if a isa ParamType && b isa ParamType
                if getfield_val(a, :name) != getfield_val(b, :name)
                    return false
                end
                continue
            end
            if !param_isequal(a, b, options)
                return false
            end
        end
        return true
    end
    if p1 isa ParamVal && p2 isa ParamVal
        return _paramval_isequal(p1, p2)
    end
    return param_isequal(getfield_val(p1, :value), getfield_val(p2, :value),
                         options)
end

"""Internal: `paramval.isequal` — type name, then the value (numeric values
use the 0.02 tolerance)."""
function _paramval_isequal(p1::ParamVal, p2::ParamVal)
    if getfield(p1, :name, "") != getfield(p2, :name, "")
        return false
    end
    v1 = getfield(p1, :value, missing)
    v2 = getfield(p2, :value, missing)
    e1 = isemptyval(v1) || val_empty(v1)
    e2 = isemptyval(v2) || val_empty(v2)
    if e1
        return e2
    end
    if e2
        return false
    end
    if v1 isa Number && v2 isa Number
        return abs(v1 - v2) < 0.02
    end
    return isequal(v1, v2)
end

# ---------------------------------------------------------------------------
# pat.event / pat.syntagm / pat.occurrence — the mining driver loop
# (working-degree transcription)
# ---------------------------------------------------------------------------

"""
    event_occurrence!(ev, occ)

`pat.event.occurrence` — register the occurrence `occ` on the event `ev`:
when an occurrence whose pattern `specific` list already contains
`occ.pattern` exists, it is replaced; otherwise `occ` is appended.
"""
function event_occurrence!(ev::SeqEvent, occ)
    if isemptyval(ev.occurrences)
        ev.occurrences = Any[occ]
    else
        idx = 0
        for (i, o) in enumerate(ev.occurrences)
            spec = getfield(o.pattern, :specific, Any[])
            spec = spec isa AbstractVector ? spec : Any[spec]
            if any(p -> p === occ.pattern, spec)
                idx = i
                break
            end
        end
        if idx == 0
            push!(ev.occurrences, occ)
        else
            ev.occurrences[idx] = occ
        end
    end
    return ev
end

"""`pat.event.first` — the first event of the extension chain."""
function event_first(ev)
    ext = getfield(ev, :extends, missing)
    return isemptyval(ext) ? ev : event_first(ext)
end

"""`pat.event.overlaps` / `pat.syntagm.overlaps` (working degree)."""
function event_overlaps(e1, e2)
    if e2 isa PatOccurrence
        return event_overlaps(e1,
                              isemptyval(e2.prefix) ? e2.suffix : e2.prefix)
    end
    return e1 === e2
end
syntagm_overlaps(s::SeqSyntagm, e2) =
    event_overlaps(getfield(s, :to, missing), e2)

"""`pat.occurrence.get.parameter`."""
function occurrence_parameter(occ::PatOccurrence)
    if !isemptyval(occ.cycle)
        p = occ.pattern.parent
        if isemptyval(p)
            return getfield(occ.cycle[end], :parameter, missing)
        end
    end
    return occ.pattern.parameter
end

"""`pat.occurrence.incompatible` (working degree)."""
function occurrence_incompatible(occ::PatOccurrence, patt)
    if isemptyval(occ.cycle) && !isemptyval(getfield(patt, :parent, missing))
        presuf = occ.suffix isa SeqSyntagm ?
            getfield(occ.suffix, :to, missing) : occ.suffix
        if presuf isa SeqEvent && !isemptyval(presuf.occurrences)
            for o in presuf.occurrences
                isemptyval(o.cycle) && continue
                pi = (o.phase !== missing && o.phase != 0) ?
                    o.pattern : o.cycle[end]
                gen = getfield(o.pattern, :general, Any[])
                gen = gen isa AbstractVector ? gen : Any[gen]
                if pi !== patt && any(g -> g === patt, gen)
                    return true
                end
            end
        end
    end
    return false
end

"""Internal: append `addr` to `s.processed`; `false` when already present."""
function _processed_add!(s, addr)
    p = getfield(s, :processed, missing)
    if isemptyval(p)
        s.processed = Any[addr]
        return true
    end
    pv = p isa AbstractVector ? collect(p) : Any[p]
    if any(a -> a == addr, pv)
        return false
    end
    push!(pv, addr)
    s.processed = pv
    return true
end

"""
    pattern_connect2general!(obj, root)

`pat.pattern.connect2general` — link `obj` to the sibling patterns it
generalises (and to their generals, recursively): `obj.general` gains a
sibling `c` when `obj.parameter.implies(c.parameter)`; a general without
parent (the root) is added at the top level.
"""
function pattern_connect2general!(obj, root; g = missing, params = missing)
    recurse = params === missing
    if g === missing
        g = obj.parent
    end
    if !isemptyval(g) && g isa PatPattern
        for c in g.children
            c === obj && continue
            if isemptyval(c.parameter) || isemptyval(obj.parameter)
                continue
            end
            if _implies(obj.parameter, c.parameter)
                push!(obj.general, c)
                push!(c.specific, obj)
            end
        end
    end
    if recurse
        ggen = !isemptyval(g) && g isa PatPattern ?
            getfield(g, :general, Any[]) : Any[]
        ggen = ggen isa AbstractVector ? ggen : Any[ggen]
        for gg in ggen
            pattern_connect2general!(obj, root; g = gg)
            if isemptyval(getfield(gg, :parent, missing))
                push!(obj.general, gg)
                push!(gg.specific, obj)
            end
        end
    end
    if g === missing && !isemptyval(root)
        push!(obj.general, root)
    end
    return obj
end

"""
    pattern_connect2specific!(obj, root)

`pat.pattern.connect2specific` — link `obj` to the sibling patterns it is
more specific than (and to their specifics, recursively): `obj.specific`
gains a sibling `c` when `c.parameter.implies(obj.parameter)`.
"""
function pattern_connect2specific!(obj, root; s = missing, params = missing)
    recurse = params === missing
    if s === missing
        s = obj.parent
    end
    if !isemptyval(s) && s isa PatPattern
        for c in s.children
            c === obj && continue
            if isemptyval(c.parameter) || isemptyval(obj.parameter)
                continue
            end
            spec = getfield(obj, :specific, Any[])
            spec = spec isa AbstractVector ? spec : Any[spec]
            if c in spec
                continue
            end
            if _implies(c.parameter, obj.parameter)
                push!(obj.specific, c)
                push!(c.general, obj)
            end
        end
    end
    if recurse
        sspec = !isemptyval(s) && s isa PatPattern ?
            getfield(s, :specific, Any[]) : Any[]
        sspec = sspec isa AbstractVector ? sspec : Any[sspec]
        for ss in sspec
            pattern_connect2specific!(obj, root; s = ss)
        end
    end
    return obj
end

"""
    pattern_remember(obj, occ, succ, general, cycle, root, options)

`pat.pattern.remember` (working degree): pattern recognition — try to
extend the occurrence `occ` (ending at the previous event, to be extended
by `succ`) into an occurrence of one of the existing children of `obj`.
For each child whose parameter is implied by the suffix parameter, a new
occurrence of the child is created (and registered on the new event).
The MATLAB `child.generalize` (implicit generalisation of an existing
child), the `specific`-extension deduplication and the cycle bookkeeping
are simplified away (working degree).
"""
function pattern_remember(obj::PatPattern, occ, succ, general, cycle, root,
                          options)
    # address processing guard (one remember per pattern address per succ)
    addr = isemptyval(getfield(obj, :parent, missing)) ? 0 :
        getfield(obj, :address, 0)
    if !_processed_add!(succ, addr)
        return missing
    end
    to = succ isa SeqSyntagm ? getfield(succ, :to, missing) : succ
    succ_param = succ isa SeqSyntagm ? syntagm_parameter(succ) :
        getfield(succ, :parameter, missing)
    for child in obj.children
        param = child.parameter
        isemptyval(param) && continue
        # cycle filter (child must imply the cycle parameter)
        if cycle != 0 && !isemptyval(occ.cycle)
            cycl = length(occ.cycle) >= 2 ? occ.cycle[2] : occ.cycle[1]
            if !_implies(param, getfield(cycl, :parameter, missing))
                continue
            end
        end
        # generalising if necessary (MATLAB always calls the implies test;
        # the `param0` context argument is unused at the field level)
        if isemptyval(succ_param)
            (test, commonp) = (true, missing)
        else
            (test, commonp) = implies(succ_param, param; nargout = 2)
        end
        if !test
            isdefined_param(commonp, obj) || continue
            param = commonp
        end
        if !isemptyval(occ.cycle)
            cycl = length(occ.cycle) >= 2 ? occ.cycle[2] : occ.cycle[1]
            (test, commonp) =
                implies(getfield(cycl, :parameter, missing), param;
                        nargout = 2)
            if !test && cycle != 0
                isdefined_param(commonp, obj) || continue
                param = commonp
            end
        end
        if !isemptyval(occ)
            # don't go further if the extension already exists
            exts = getfield(occ, :extensions, Any[])
            exts = exts isa AbstractVector ? exts : Any[exts]
            found = false
            for e in exts
                ep = getfield(e, :parameter, missing)
                if !isemptyval(ep) && _implies(ep, param)
                    found = true
                    break
                end
            end
            found && continue
            # cyclic occurrences: the parameter must imply the cycle
            if !isemptyval(occ.cycle)
                cycl = length(occ.cycle) >= 2 ? occ.cycle[2] : occ.cycle[1]
                (test, commonp) =
                    implies(param, getfield(cycl, :parameter, missing);
                            nargout = 2)
                if !test
                    if !isemptyval(commonp) && isdefined_param(commonp, obj)
                        param = commonp
                    elseif getfield(occ, :pattern, missing) !== obj
                        return missing
                    end
                end
            end
        end
        # working degree: the child's parameter must match (no implicit
        # generalisation through `child.generalize`)
        if !param_isequal(param, child.parameter, options)
            continue
        end
        # skip when the extension already exists on the new event
        toocc = to isa SeqEvent ? getfield(to, :occurrences, Any[]) : Any[]
        if isemptyval(toocc)
            toocc = Any[]
        else
            toocc = toocc isa AbstractVector ? toocc : Any[toocc]
        end
        if any(o -> o isa PatOccurrence && o.pattern === child, toocc)
            continue
        end
        return pattern_occurrence(child, occ, succ)
    end
    return missing
end

"""
    occurrence_memorize(obj, succ, root, options, occs, detect)

`pat.occurrence.memorize` (working degree): the core of the pattern
mining loop. Pattern *recognition* — the occurrence `obj` is extended with
the new event through each existing child of its pattern (and of its
general patterns) with [`pattern_remember`](@ref). Pattern *discovery* —
the extension is then learned in the memory of the pattern (and, when not
exhaustive, of its general patterns) with `memostruct_learn` /
`memoparam_learn`, which in turn calls [`pattern_link`](@ref). The
`specificmodel` and cycle-phase bookkeeping of MATLAB are simplified away
(working degree).
"""
function occurrence_memorize(obj::PatOccurrence, succ, root, options,
                             occs, detect)
    cyclic = 0
    objpat = obj.pattern
    # recognition: known children of the pattern
    pattern_remember(objpat, obj, succ, missing, cyclic, root, options)
    # recognition: known children of the general patterns
    gen = getfield(objpat, :general, Any[])
    gen = gen isa AbstractVector ? gen : Any[gen]
    for g in gen
        if any(p -> p === g, occs) || occurrence_incompatible(obj, g)
            continue
        end
        pattern_remember(g, obj, succ, missing, cyclic, root, options)
    end
    if cyclic != 0
        return obj
    end
    # discovery: learn in the memory of the pattern (pat.memostruct.learn)
    succ_param = succ isa SeqSyntagm ? syntagm_parameter(succ) :
        getfield(succ, :parameter, missing)
    mem = getfield(objpat, :memory, missing)
    if !isemptyval(mem)
        if mem isa PatMemoStruct
            memostruct_learn(mem, succ_param, obj, succ, objpat, Any[];
                             cyclic = cyclic, root = root,
                             options = options, detect = detect)
        elseif mem isa PatMemoParam
            memoparam_learn(mem, succ_param, obj, succ, objpat, Any[];
                            cyclic = cyclic, root = root,
                            options = options, detect = detect)
        end
    end
    # discovery: learn in the memory of the general patterns (when not
    # exhaustive)
    exhaustive = options isa Dict ? get(options, "exhaustive", 0) : 0
    if exhaustive == 0
        for g in gen
            if any(p -> p === g, occs) || occurrence_incompatible(obj, g)
                continue
            end
            gmem = getfield(g, :memory, missing)
            isemptyval(gmem) && continue
            if gmem isa PatMemoStruct
                memostruct_learn(gmem, succ_param, obj, succ, g, Any[];
                                 cyclic = cyclic, root = root,
                                 options = options, detect = detect)
            elseif gmem isa PatMemoParam
                memoparam_learn(gmem, succ_param, obj, succ, g, Any[];
                                cyclic = cyclic, root = root,
                                options = options, detect = detect)
            end
        end
    end
    return obj
end

"""
    pat_syntagm(prev, next, root; memorize=true, options=nothing)

`pat.syntagm` (working degree): the pattern-mining driver. The link
`prev` -> `next` is created (a [`SeqSyntagm`](@ref)), and for every pattern
occurrence ending at `prev`, [`occurrence_memorize`](@ref) is called with
the pool of the more general occurrences (the `genpool` of MATLAB).
"""
function pat_syntagm(prev::SeqEvent, next, root, cyclic, options)
    # the mus.score form: returns `(syntagm, del)`; `del` is the deletion
    # flag of the memo chain (working degree: never set, the memo chain is
    # not pruned)
    obj = pat_syntagm(prev, next, root; memorize = cyclic != 0,
                      options = options)
    return (obj, 0)
end

function pat_syntagm(prev::SeqEvent, next, root; memorize = true,
                     options = nothing)
    obj = SeqSyntagm(prev, next)
    if !memorize
        return obj
    end
    occs = getfield(prev, :occurrences, missing)
    occs = isemptyval(occs) ? Any[] : (occs isa AbstractVector ? occs : Any[occs])
    isempty(occs) && return obj
    # tracking cyclic patterns (working degree: track_cycle is a no-op)
    for o in occs
        if !isemptyval(o.cycle)
            track_cycle(o, obj, root, options)
        end
    end
    # pool of all more general pattern occurrences
    n = length(occs)
    genpool = Vector{Any}(undef, n)
    genpool[n] = Any[]
    for i in (n - 1):-1:1
        pool = Any[]
        for j in (i + 1):n
            push!(pool, occs[j].pattern)
            g = getfield(occs[j].pattern, :general, Any[])
            if g isa AbstractVector
                append!(pool, g)
            end
        end
        genpool[i] = pool
    end
    for i in 1:n
        occurrence_memorize(occs[i], obj, root, options, genpool[i], 1)
    end
    return obj
end

"""
    pat_analyze_seq(inputsequence; options = nothing) -> (root, sequence)

`pat.analyze` — the working-degree transcription of the MATLAB mining
driver: build a one-dimensional parametrical space (`dimension`), a root
pattern, and its root occurrence, then process each value of
`inputsequence` successively as a `pat.event`, extending the pattern
occurrences ending at the previous event (`pat.syntagm`) and checking the
root occurrence (`pat.occurrence.memorize`).

(Named `pat_analyze_seq` to avoid clashing with the token-based
`pat_analyze` = `pat_creatememory` alias.)

Returns the pattern tree `root` and the created `SeqSequence`.
"""
function pat_analyze_seq(inputsequence; options = nothing)
    if options === nothing
        options = Dict("fuserepeat" => false, "exhaustive" => 1)
    end
    ps = ParamStruct("mystruct", ["dimension"])
    dimension = ParamType("dimension")
    ps.fields = [dimension]
    root = PatPattern(missing, missing, missing, ps)
    occ0 = pattern_occurrence(root)
    currentsequence = SeqSequence()
    previous = missing
    for (i, s) in enumerate(collect(inputsequence))
        p = type2val(ps)
        p.fields[1] = ParamVal(dimension, s)
        event = pat_event(currentsequence, p, previous)
        event.address = i
        if !ismissing(previous)
            pat_syntagm(previous, event, root, 1, options)
        end
        occurrence_memorize(occ0, event, root, options, Any[], 1)
        previous = event
    end
    return (root, currentsequence)
end
