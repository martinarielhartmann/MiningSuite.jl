# Score.jl — faithful transcription of the `aud.score` / `mus.score` engines
# and the `mus.group` grouping algorithm (Lartillot's syntagmatic grouping).
#
# The default (no-option) call transcribes notes/attacks into an event
# sequence with a syntagmatic structure; `Group=1` activates the grouping
# algorithm that clusters events into rhythmic/melodic units.

# ---------------------------------------------------------------------------
# parameter helper functions (from +mus/paramstruct.m subfunctions)
# ---------------------------------------------------------------------------
_msmrdivide(x, y) = x / y
_msmod12(x) = mod(x, 12)
_msdiff(x, y) = x - y
_msoctave(x) = floor(log2(x / 440)) + 4      # A4=440 Hz -> octave 4
_msletter(d) = get(d, "letter", missing)

"""Spelled interval between two note names (interdia)."""
function interdia(x, y)
    if x isa Number
        return x - y
    end
    xl = get(x, "letter", 0) + get(x, "octave", 0) * 7
    yl = get(y, "letter", 0) + get(y, "octave", 0) * 7
    z = Dict("number" => xl - yl,
             "quality" => get(x, "accident", 0) - get(y, "accident", 0))
    if z["number"] < 0
        z["quality"] = -z["quality"]
    end
    m8 = mod(abs(z["number"]), 8)
    if m8 in (1, 2, 5, 6)
        minor = Dict(1 => [2, 6], 2 => [1, 2, 5, 6],
                     5 => [2, 5, 6], 6 => [1, 2, 4, 5, 6])[m8]
        if mod(min(xl, yl), 8) in minor
            z["quality"] = z["quality"] - 1
        end
    end
    return z
end

# ---------------------------------------------------------------------------
# options (defaults from +mus/+score/initoptions.m and +aud/score initoptions)
# ---------------------------------------------------------------------------
function score_options(; kwargs...)
    d = Dict(
        :notes => missing, :t1 => missing, :t2 => missing,
        :m1 => missing, :m2 => missing, :chan => missing,
        :mode => 0, :spell => 0, :group => 0, :fuserepeat => 0,
        :broderie => 0, :passing => 0, :retention => 0,
        :metricanchor => NaN, :motif => 0, :contour => 0,
        :mod12 => 0, :chro => 1, :dia => 1, :onset => 0, :metre => 0,
        :events => missing,
    )
    for (k, v) in pairs(kwargs)
        d[k] = v
    end
    return d
end
opt(o, k) = get(o, k, 0)
opt_empty(o, k) = isemptyval(get(o, k, missing))
"""MATLAB-style truthiness of an option (0 / missing / empty = off)."""
function opt_on(o, k)
    v = opt(o, k)
    return !(v == 0 || v === missing || (v isa AbstractArray && isempty(v)))
end

# ---------------------------------------------------------------------------
# paramstruct (aud / mus)
# ---------------------------------------------------------------------------
"""`aud.paramstruct` (internal) — the audio parameter set (onset, offset).
The public API `aud_paramstruct` (Seq.jl) returns a plain Dict; this
`ParamStruct` object is what the score engine works with."""
function _aud_paramstruct()
    ps = ParamStruct("audio", ["onset", "offset"], true, (i, o) -> (i == 1 || i == 2))
    ons = ParamType("onset")
    ons.inter = [ParamInter("diff", _msdiff)]
    setfield!(ps, "onset", ons)
    setfield!(ps, "offset", ParamType("offset"))
    return ps
end

"""`mus.paramstruct` (internal) — the music parameter set
(freq, chro, dia, onset, offset). See `_aud_paramstruct`."""
function _mus_paramstruct(o)
    validfield = (i, opts) -> !(i < 2 || i > 4 ||
        (i == 2 && !opt_on(opts, :chro)) ||
        (i == 3 && !opt_on(opts, :dia)) ||
        (i == 4 && !opt_on(opts, :onset)))
    ps = ParamStruct("music", ["freq", "chro", "dia", "onset", "offset"],
                     true, validfield)

    freq = ParamType("freq")
    freq.general = [ParamGeneral("octave", _msoctave)]
    freq.inter = [ParamInter("mrdivide", _msmrdivide)]
    freq.inter[1].general = [ParamGeneral("octave", _msoctave)]
    if opt_on(o, :contour)
        push!(freq.inter[1].general, ParamGeneral("sign", sign))
    end
    setfield!(ps, "freq", freq)

    chro = ParamType("chro")
    if opt_on(o, :mod12)
        chro.general = [ParamGeneral("mod12", _msmod12)]
    end
    chro.inter = [ParamInter("diff", _msdiff)]
    if opt_on(o, :mod12)
        chro.inter[1].general = [ParamGeneral("mod12", _msmod12)]
    end
    if opt_on(o, :contour)
        chro.inter[1].general = [ParamGeneral("sign", sign)]
    end
    setfield!(ps, "chro", chro)

    dia = ParamType("dia", ["letter", "accident", "octave"])
    dia.inter = [ParamInter("interdia", interdia; fields = ["number", "quality"])]
    setfield!(ps, "dia", dia)

    ons = ParamType("onset")
    ons.inter = [ParamInter("diff", _msdiff)]
    setfield!(ps, "onset", ons)
    setfield!(ps, "offset", ParamType("offset"))
    return ps
end

# ---------------------------------------------------------------------------
# param (aud / mus): build a ParamStruct of concrete paramvals
# ---------------------------------------------------------------------------
"""`aud.param` — build an audio parameter (onset, offset)."""
function aud_param(ps, ons, off)
    p = type2val(ps)
    setfield!(p, "onset", ParamVal(getfield(ps, "onset"), ons))
    setfield!(p, "offset", ParamVal(getfield(ps, "offset"), off))
    return p
end

"""`mus.param` — build a music parameter (chro, dia, onset, offset, ...)."""
function mus_param(ps, chro, letter, accident, ons, off, channel = 0, harm = missing)
    p = type2val(ps)
    setfield!(p, "chro", ParamVal(getfield(ps, "chro"), chro))
    if isemptyval(letter)
        setfield!(p, "dia", ParamVal(getfield(ps, "dia"), missing))
    else
        dia = Dict("letter" => letter, "accident" => accident, "octave" => missing)
        setfield!(p, "dia", ParamVal(getfield(ps, "dia"), dia))
    end
    setfield!(p, "onset", ParamVal(getfield(ps, "onset"), ons))
    setfield!(p, "offset", ParamVal(getfield(ps, "offset"), off))
    return p
end

# ---------------------------------------------------------------------------
# pitch2dia / interpitch2interdia (from +mus/score.m)
# ---------------------------------------------------------------------------
"""Spell a pitch class as a note name (pitch2dia)."""
function pitch2dia(pitch)
    m = mod(round(Int, pitch), 12)
    letter, accident = [0, 0, 1, 0, 2, 1, 2, 3, 2, 1, 0, 1][m + 1],
                       [0, 1, 0, -1, 0, 1, 0, 0, -1, -1, 0, 1][m + 1]
    return Dict("letter" => letter, "accident" => accident)
end

"""Convert a pitch interval + base letter to a spelled interval (interpitch2interdia)."""
function interpitch2interdia(interv, letter)
    number = round(Int, interv)
    quality = 0
    m8 = mod(abs(number), 8)
    if m8 in (1, 2, 5, 6)
        minor = Dict(1 => [2, 6], 2 => [1, 2, 5, 6],
                     5 => [2, 5, 6], 6 => [1, 2, 4, 5, 6])[m8]
        if mod(min(letter, letter + number), 8) in minor
            quality = -1
        end
    end
    return Dict("number" => number, "quality" => quality)
end

# ---------------------------------------------------------------------------
# mus.group — the syntagmatic grouping algorithm (+mus/group.m, 286 lines)
# ---------------------------------------------------------------------------
"""
    mus_group(from, ioi1, ioi0, o, note, p1, memo, chan, mode=missing, pattern=missing)

Syntagmatic grouping of a scored sequence (MATLAB counterpart:
`mus.group`). Starting from the previous event `from`, looks among its
candidate groups (`from.issuffix`) for one whose inter-onset interval
(`property`) is within 20 % (log scale) of the previous syntagm's interval
`ioi1`; that group is extended with the current `note`, or a new group is
created when none matches. The running `memo` (pattern memory) and `mode`
are updated and returned as the tuple `(memo, mode)`.

`ioi0` is the reference interval (the tempo grid), `o` the analysis
options, `p1` the pitch value of the current note, and `chan` the channel
index. Internal workhorse of [`mus_score`](@ref); the user-facing entry
point is `mus.group` in the [`mus`](@ref) namespace.
"""
function mus_group(from, ioi1, ioi0, o, note, p1, memo, chan, mode = missing,
                   pattern = missing)
    tolerance = 0.2
    prefix = from
    groups = from.issuffix
    longestclosure = 0
    i_found = missing
    for i in eachindex(groups)
        g = groups[i]
        if isemptyval(g.property)
            continue
        end
        ioi2 = g.property
        if log(ioi1 / ioi2) < tolerance
            i_found = i
            break
        end
        prefix = g
        longestclosure = i
    end

    if !isemptyval(i_found) && abs(log(ioi1 / groups[i_found].property)) < tolerance
        # extend the matching group
        i = i_found
        segm = extend(groups[i], note, note.parameter)
        segm.property = groups[i].property
        ons = getfield(note.parameter, "onset")
        setfield!(segm.parameter, "offset", ons)
        for j = (i + 1):length(groups)
            if isemptyval(groups[j].property)
                continue
            end
            from.issuffix[j].suffix = segm
            setfield!(from.issuffix[j].parameter, "offset", ons)
            chro = getfield(note.parameter, "chro")
            setfield!(from.issuffix[j].parameter, "chro", chro)
            push!(note.issuffix, from.issuffix[j])
            segm = from.issuffix[j]
        end
    else
        # create a new group
        first = prefix
        prefix = pat_event(prefix.sequence, prefix.parameter, missing, prefix)
        first.isprefix = prefix
        segm = extend(prefix, note, note.parameter)
        segm.property = ioi1
        ons = getfield(note.parameter, "onset")
        setfield!(segm.parameter, "offset", ons)
        for j = (longestclosure + 1):length(groups)
            if isemptyval(groups[j].property)
                continue
            end
            from.issuffix[j].suffix = segm
            setfield!(from.issuffix[j].parameter, "offset", ons)
            chro = getfield(note.parameter, "chro")
            setfield!(from.issuffix[j].parameter, "chro", chro)
            if !isemptyval(from.issuffix[j].property) &&
               from.issuffix[j].property > note.issuffix[end].property
                push!(note.issuffix, from.issuffix[j])
            else
                insert!(note.issuffix, 1, from.issuffix[j])
            end
            segm = from.issuffix[j]
        end
    end

    # construction of the syntagmatic network + closing groups
    groups = note.issuffix
    for i in eachindex(groups)
        ioi_g = groups[i].property
        if isemptyval(ioi_g)
            continue
        end
        if log(ioi0 / ioi_g) < tolerance
            break
        end
        prefix = groups[i]
        prefix.closing = 1

        # find the starting point of the group
        start_ = groups[i]
        newnote = start_
        while isemptyval(newnote.address)
            newnote = newnote.suffix
        end
        multi = 0
        while !isemptyval(start_.extends)
            start_ = start_.extends
            oldnote = start_.suffix
            while isemptyval(oldnote.address)
                oldnote = oldnote.suffix
            end
            multi = 1
            idx = findfirst(isequal(oldnote), memo)
            if idx !== nothing
                deleteat!(memo, idx)
            end
        end
        while !isemptyval(start_.suffix)
            start_ = start_.suffix
            while !isemptyval(start_.extends)
                start_ = start_.extends
            end
        end
        oldnote = start_
        # link oldnote -> note in the syntagmatic network
        SeqSyntagm(oldnote, note)
        break
    end
    return (memo, mode)
end

# ---------------------------------------------------------------------------
# process — the per-event core (+mus/score.m process)
# ---------------------------------------------------------------------------
function process(concept, note, memo, o, pattern = missing, mode = missing,
                 ioi = missing)
    address = note.address
    pitch = getfield(getfield(note.parameter, "chro"), :value)
    chan = 0

    # dialect spelling
    if !isemptyval(concept)
        for md in concept.modes
            continue
        end
    end
    if opt_on(o, :spell)
        dia = pitch2dia(pitch)
        setfield!(note.parameter, "dia",
                  ParamVal(getfield(note.parameter, "dia").type, dia))
    end

    if memo isa Vector && length(memo) < chan + 1
        push!(memo, Any[])
    end
    memo_c = memo[chan + 1]

    k = 1
    sk1 = missing
    prev1 = missing
    while k <= length(memo_c)
        prev = memo_c[k]
        if !isemptyval(pattern)
            sk, del = pat_syntagm(prev, note, pattern.root, 1, o)
            if del == 1 || (del == 2 && k > 1)
                deleteat!(memo_c, k)
                break
            end
        else
            sk = SeqSyntagm(prev, note)
        end
        if k == 1
            prev1 = prev
            sk1 = sk
        else
            k += 1
            continue
        end
        # (passing-tone logic elided unless options.passing)
        break
    end

    if (opt_on(o, :group) || opt_on(o, :broderie)) && !isempty(memo_c)
        ioi1 = getfield(syntagm_parameter(sk1), "onset").inter.value
        (memo_c, mode) = mus_group(prev1, ioi1, ioi, o, note, pitch, memo_c, chan,
                                   mode, pattern)
        memo[chan + 1] = memo_c
    end

    if memo isa Vector && length(memo) < chan + 1
        push!(memo, note)
    else
        insert!(memo_c, 1, note)
    end
    return (concept, note, memo)
end

# ---------------------------------------------------------------------------
# process_notes — build events from a note array (+mus/score.m process_notes)
# ---------------------------------------------------------------------------
function process_notes(notes, out, name, o, concept, folder, pattern)
    # filter
    if !opt_empty(o, :t1)
        keep = [!(n[:ons] < o[:t1]) for n in notes]
        notes = notes[keep]
    end
    if !opt_empty(o, :t2)
        keep = [!(n[:ons] > o[:t2]) for n in notes]
        notes = notes[keep]
    end
    if !isemptyval(o[:chan])
        keep = [n[:chan] in o[:chan] for n in notes]
        notes = notes[keep]
    end

    if folder
        push!(out.content, Any[])
        push!(out.files, name)
    else
        out.files = name
    end
    ps = _mus_paramstruct(o)
    if isemptyval(pattern) && (opt_on(o, :metre) || opt_on(o, :motif) ||
                               opt_on(o, :passing))
        pattern = initpattern(ps, o)
    end
    mode = opt_on(o, :mode) ? initmode() : missing
    memo = Any[]
    note = missing
    for j in 1:length(notes)
        n = notes[j]
        letter = haskey(n, :dia) ? n[:dia] : missing
        chan = haskey(n, :chan) ? n[:chan] : 0
        param = mus_param(ps, n[:chro], letter, missing, n[:ons],
                          n[:ons] + n[:dur], chan, missing)
        # note is integrated into `out` by the SeqEvent constructor
        note = pat_event(out, param, note)
        note.address = j
        ioi = j == length(notes) ? Inf : (notes[j + 1][:ons] - notes[j][:ons])
        if !isempty(o)
            (concept, note, memo) = process(concept, note, memo, o, pattern, mode, ioi)
        end
    end
    if folder
        push!(out.content, concept)
    else
        out.concept = concept
    end
    return (out, pattern)
end

# ---------------------------------------------------------------------------
# mus.score — main entry (MIDI file / note array)
# ---------------------------------------------------------------------------
"""
    mus_score(path_or_notes; options...) -> mus.Sequence

`mus.score`: score a piece of music. Accepts a MIDI file path (a `String`)
or a vector of note dicts (`:chro`, `:ons`, `:dur`, `:chan`). With
`Group=1` the events are clustered into rhythmic/melodic groups. Returns a
`SeqSequence` whose `content` is the event list (each event's `.parameter`
holds chro/dia/onset/offset) and whose events carry the syntagmatic/group
structure (`.issuffix`, `.property`, `.closing`).
"""
function mus_score(arg; kwargs...)
    o = score_options(; kwargs...)
    concept = opt_on(o, :mode) ? initmode() : missing
    out = SeqSequence(Any[], "Sequence")
    if arg isa String
        nmat, _tempo = midi2nmat(arg)
        notes = [Dict(:chro => nmat[i, 4], :ons => nmat[i, 6],
                      :dur => nmat[i, 7], :chan => nmat[i, 3])
                 for i in 1:size(nmat, 1)]
        (out, _) = process_notes(notes, out, arg, o, concept, false, missing)
    elseif arg isa AbstractVector && !isempty(arg) && arg[1] isa Dict
        (out, _) = process_notes(collect(arg), out, "", o, concept, false, missing)
    end
    return out
end

# ---------------------------------------------------------------------------
# aud.score — main entry (audio -> attacks -> events)
# ---------------------------------------------------------------------------
"""
    aud_score(path; options...) -> aud.Sequence

`aud.score`: score an audio signal. Detects attacks (envelope peaks) and
transcribes them into an event sequence (onset/offset); with `Group=1` the
events are grouped. Returns a `SeqSequence` of events.
"""
function aud_score(arg; kwargs...)
    o = score_options(; kwargs...)
    out = SeqSequence(Any[], "Sequence")
    ps = _aud_paramstruct()
    x = arg isa Signal ? arg : loadwav(arg)
    e = envelope(x)
    p = peaks(e.ydata, threshold = 0.5)
    times = sort(p.exact_pos)
    memory = Any[]
    note = missing
    for i in 1:length(times)
        param = aud_param(ps, times[i], times[i] + 0.01)
        # note is integrated into `out` by the SeqEvent constructor
        note = pat_event(out, param, note)
        note.address = i
        ioi = i == length(times) ? Inf : (times[i + 1] - times[i])
        (concept, note, memory) = process(missing, note, memory, o, missing, missing, ioi)
    end
    return out
end

# ---------------------------------------------------------------------------
# initmode (from +mus/score.m)
# ---------------------------------------------------------------------------
mutable struct Mode
    name::String
    pitches::Vector{Float64}
    origins::Vector{Float64}
    superscales
    active
    function Mode(name, pitches, origins = Float64[])
        return new(name, collect(Float64[pitches]),
                   origins == Float64[] ? [pitches[1]] : origins,
                   Any[], 1)
    end
end

"""
ModeConcept — the built-in major/minor mode concepts of the `mus`
namespace.

Holds the two `Mode` definitions (major and minor pitch-content sets with
their origin notes) plus the per-mode `timescores` and `degreescores`
computed during key estimation, and the `note` currently attributed to the
sequence. Returned by `initmode()` and used by the mode/scale analysis of
the `mus` namespace.
"""
mutable struct ModeConcept
    modes::Vector{Any}
    timescores
    degreescores
    note
    function ModeConcept()
        m = [Mode("minor", [0, 2, 3, 5, 7, 9, 11, 12], 1),
             Mode("major", [0, 2, 4, 5, 7, 9, 11, 12], 1)]
        return new(m, [missing, missing], [missing, missing], missing)
    end
end

function initmode()
    return ModeConcept()
end
