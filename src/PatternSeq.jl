# PatternSeq.jl — pattern-recognition and musical-structure operators
#
# Transcribed from pat.analyze / pat.creatememory / pat.cyclic and
# mus.modal / mus.group / mus.sequence. The MATLAB originals rely on the full
# pat/seq object model (paramstruct, pattern, event, occurrence, memostruct,
# mode/scale/concept). Here we implement functional versions that capture the
# *algorithms* (pattern memorization & detection, chord grouping, modal
# analysis, sequence building) with self-contained data structures.

# --- pat.creatememory ------------------------------------------------------
"""A pattern memory entry: a pattern (tuple of tokens) and its occurrences."""
struct PatMemory
    pattern::Tuple
    count::Int
    positions::Vector{Int}
end

"""
    pat_creatememory(tokens; minlen=2, maxlen=6, mincount=2)

Create a pattern memory (pat.creatememory): memorize all recurring
subsequences (length `minlen`..`maxlen`) of `tokens` that occur at least
`mincount` times. Returns a `Vector{PatMemory}` sorted by frequency
(descending), with longer, more specific patterns first among equal counts.
"""
function pat_creatememory(tokens; minlen::Int = 2, maxlen::Int = 6,
                          mincount::Int = 2)
    n = length(tokens)
    cnt  = Dict{Tuple,Int}()
    pos  = Dict{Tuple,Vector{Int}}()
    K = min(maxlen, n)
    for k in minlen:K
        for i in 1:n - k + 1
            key = Tuple(tokens[i:i+k-1])
            c = get(cnt, key, 0) + 1
            cnt[key] = c
            (haskey(pos, key) || (pos[key] = Int[]))
            push!(pos[key], i)
        end
    end
    mem = PatMemory[]
    for (pat, c) in cnt
        if c >= mincount
            push!(mem, PatMemory(pat, c, sort(pos[pat])))
        end
    end
    sort!(mem; by = m -> (-m.count, -length(m.pattern)))
    return mem
end

"""
    pat_analyze(tokens; kw...) -> Vector{PatMemory}

Analyze a symbolic sequence for recurring patterns (pat.analyze). Returns the
memorized recurring patterns (see [`pat_creatememory`](@ref)); a simplified,
flat version of MiningSuite's hierarchical syntagm detection.
"""
pat_analyze(tokens; kw...) = pat_creatememory(tokens; kw...)

"""
    pat_cyclic(tokens; period=0, kw...) -> Vector{Tuple}

Detect cyclic (periodic) structure (pat.cyclic): for each candidate period `p`,
measure how well `tokens[i] == tokens[i+p]` holds; return the periods with the
highest autocorrelation (most cyclic). If `period` > 0 only that period is
tested.
"""
function pat_cyclic(tokens; period::Int = 0)
    n = length(tokens)
    pmax = period > 0 ? min(period, n - 1) : div(n, 2)
    out = Tuple[]
    for p in 1:pmax
        agree = 0
        tot = 0
        for i in 1:n - p
            tot += 1
            agree += (tokens[i] == tokens[i + p])
        end
        if tot > 0
            push!(out, (p, agree / tot))
        end
    end
    sort!(out; by = t -> -t[2])
    return out
end

# --- mus.group -------------------------------------------------------------
"""
    group_chords(onsets, pitches; tol=0.02) -> Vector{Vector}

Group notes into chords (mus.group): notes whose onsets are within `tol`
(seconds) belong to the same chord. `onsets` and `pitches` are equal-length
vectors (onsets in seconds, pitches as MIDI numbers or pitch classes). Returns
a vector of chords (each a vector of pitches).
"""
function group_chords(onsets, pitches; tol::Real = 0.02)
    n = length(onsets)
    @assert length(pitches) == n "onsets and pitches must match"
    if n == 0
        return Vector{Any}[]
    end
    idx = sortperm(onsets)
    chords = Vector{Any}[]
    cur = [idx[1]]
    for j in 2:n
        if onsets[idx[j]] - onsets[idx[j-1]] <= tol
            push!(cur, idx[j])
        else
            push!(chords, [pitches[i] for i in cur])
            cur = [idx[j]]
        end
    end
    push!(chords, [pitches[i] for i in cur])
    return chords
end

# --- mus.sequence ----------------------------------------------------------
"""
    mus_sequence(onsets, pitches) -> Sequence

Build a symbolic [`Sequence`](@ref) from onset times (seconds) and pitch
values (mus.sequence).
"""
function mus_sequence(onsets, pitches)
    @assert length(onsets) == length(pitches) "onsets and pitches must match"
    return sequence(onsets, pitches)
end

# --- mus.modal -------------------------------------------------------------
"""
    mus_modal(pitchclasses; weights=ones, modes=:major) -> NamedTuple

Estimate the mode (mus.modal): match weighted pitch-class content against the
major and/or minor scale profiles (Krumhansl–Schmuckler style) for all 12
tonics and return the best `(tonic, mode, score)`. `pitchclasses` are 0-11;
`weights` (e.g. durations) weight each occurrence.
"""
function mus_modal(pitchclasses; weights::Union{AbstractVector,Nothing} = nothing,
                   modes::Symbol = :both)
    w = isnothing(weights) ? ones(length(pitchclasses)) : Float64.(vec(weights))
    ms = if modes == :both
        [:major, :minor]
    elseif modes isa Symbol
        [modes]
    else
        Symbol.(vec(modes))
    end
    # Krumhansl-Schmuckler profiles (index 1..12 = C..B)
    major_prof = [6.35, 2.23, 3.48, 2.33, 4.38, 4.09, 2.52, 5.19, 2.39, 3.66, 2.29, 2.88]
    minor_prof = [6.33, 2.68, 3.52, 5.38, 2.60, 3.53, 2.54, 4.75, 3.98, 2.69, 3.34, 3.17]
    # aggregate weighted pitch-class histogram
    hist = zeros(12)
    for (pc, wt) in zip(pitchclasses, w)
        hist[Int(pc) % 12 + 1] += wt
    end
    best = (tonic = -1, mode = :none, score = -Inf)
    for m in ms
        prof = (m == :major) ? major_prof : minor_prof
        for t in 0:11
            s = 0.0
            for i in 1:12
                # pitch class (i-1) compared to the scale degree at that class
                # when the tonic is t: scale degree index = ((i-1) - t mod 12)
                idx = mod((i - 1) - t, 12) + 1
                s += hist[i] * prof[idx]
            end
            if s > best.score
                best = (tonic = t, mode = m, score = s)
            end
        end
    end
    return best
end

# ---------------------------------------------------------------------------
# mus.score / aud.score — pattern-match score (functional transcription)
# ---------------------------------------------------------------------------

"""
    score(events, memory; lengths=2:6) -> Float64

`mus.score` / `aud.score` — score how well a sequence of events matches a
memorized pattern set (functional best-effort transcription of the MiningSuite
concept-matching score). `events` is a vector of discrete values (e.g. MIDI
pitches) and `memory` a `Vector{PatMemory}` (from [`pat_creatememory`](@ref)).
Returns the fraction of the sequence's n-grams (lengths `lengths`) that appear
in the memory: 1.0 = every n-gram is memorized, 0.0 = none.
"""
function score(events, memory::Vector{PatMemory}; lengths::UnitRange{Int} = 2:6)
    ev = round.(Int, events)
    N = length(ev)
    if N == 0
        return 0.0
    end
    memset = Set{Tuple}()
    for m in memory
        push!(memset, m.pattern)
    end
    total = 0
    hits = 0
    for L in lengths
        L > N && break
        for i in 1:(N - L + 1)
            total += 1
            gram = tuple(ev[i:(i + L - 1)]...)
            if in(gram, memset)
                hits += 1
            end
        end
    end
    return total == 0 ? 0.0 : hits / total
end
