# MusTheory.jl — musical-theory operators
# (transcription of mus.majorness, mus.tonalcentroid, mus.hcdf, aud.brightness)

"""
    majorness(x; strategy=:best)

Majorness (mus.majorness): a scalar in [-1, 1]-ish range describing how
"major" (positive) or "minor" (negative) the detected key is, computed from
the 24-profile keystrength (profiles 1:12 are major, 13:24 minor).

Strategies (mus.majorness 'Strategy'):
  * `:best`    (default)  max(major) - max(minor)
  * `:sum`                  sum(abs(major - minor))
  * `:sumbest`             sum over (max(.5,ks)-.5) of major minus minor
  * `:major`               sum over (max(.5,ks)-.5) of the major profiles
"""
function majorness(x::Signal; strategy::Symbol = :best)
    ks = keystrength(x)          # 24 values
    M = ks[1:12]; m = ks[13:24]
    if strategy == :sum
        return sum(abs.(M .- m))
    elseif strategy == :best
        return maximum(M) - maximum(m)
    elseif strategy == :sumbest
        k = max.(0.5, ks) .- 0.5
        return sum(k[1:12]) - sum(k[13:24])
    else   # :major
        k = max.(0.5, ks) .- 0.5
        return sum(k[1:12])
    end
end

"""
    tonalcentroid(x) -> Vector{Float64} (6)

Tonal centroid (mus.tonalcentroid): projects the 12-value chromagram onto six
sinusoidal basis vectors (harmonics 7/6, 3/2 and 2/3) giving a 6-dimensional
tonal-centroid coordinate.
"""
function tonalcentroid(x::Signal)
    ch, _ = chromagram(x)        # 12-value (max-normalised) chroma
    m = ch
    x1 = sin.(pi * 7 * (0:11) / 6); y1 = cos.(pi * 7 * (0:11) / 6)
    x2 = sin.(pi * 3 * (0:11) / 2); y2 = cos.(pi * 3 * (0:11) / 2)
    x3 = 0.5 * sin.(pi * 2 * (0:11) / 3); y3 = 0.5 * cos.(pi * 2 * (0:11) / 3)
    C = [x1 y1 x2 y2 x3 y3]'      # 12 x 6
    return C * m                  # 6 x 1
end

"""
    hcdf(x) -> Vector{Float64}

Harmonic Chroma Deviation Flux (mus.hcdf): the spectral flux of the time-vary
tonal centroid. Frames the signal (0.743 s / 0.1 hop), computes the per-frame
tonal centroid (6-D) and returns its Euclidean flux.
"""
function hcdf(x::Signal; fsize::Real = 0.743, fhop::Real = 0.1)
    F = frame(x; fsize = fsize, fhop = fhop)
    nfr = size(F, 2)
    l = size(F, 1)
    tc = zeros(6, nfr)
    for i in 1:nfr
        fr = Signal(F[:, i], x.sr)
        tc[:, i] = tonalcentroid(fr)
    end
    # Euclidean flux between consecutive 6-D centroids
    v = zeros(nfr - 1)
    for i in 1:nfr - 1
        v[i] = norm6(tc[:, i+1] .- tc[:, i])
    end
    return v
end

norm6(v) = sqrt(sum(v .^ 2))

"""
    brightness(x; cutoff=1500)

Brightness (aud.brightness): the fraction of the total spectral energy that
lies above `cutoff` (Hz, default 1500).
"""
function brightness(x::Signal; cutoff::Real = 1500.0)
    S, f = spectrum(x)
    return sum(S[f .> cutoff]) / sum(S)
end

# ---------------------------------------------------------------------------
# mus.play — sine synthesis of a scored sequence
# ---------------------------------------------------------------------------
"""Read a parameter value by name from an event parameter (or a plain value)."""
function _param_val(p, name)
    if p isa ParamStruct
        f = getfield(p, name)
        return f isa ParamVal ? f.value : f
    end
    return p isa Dict ? get(p, Symbol(name), missing) : missing
end

"""
    _layer_events(seq, ind) -> Vector{SeqEvent}

The events of the `ind`-th content layer of a [`SeqSequence`](@ref).
Handles both the flat form (``content = [e1, e2, ...]``, a single layer)
and the layered form (``content = [[e1, e2], [e3, ...]]``, one cell per
file/layer, as in MATLAB's ``seq.content{ind}``).
"""
function _layer_events(seq, ind::Int)
    seq isa SeqSequence || throw(ArgumentError("_layer_events: needs a SeqSequence"))
    c = seq.content
    if isempty(c)
        return SeqEvent[]
    end
    if c[1] isa AbstractVector
        return collect(c[ind])
    else
        return collect(c)
    end
end

"""Collect the (onset, offset, pitch) triples of the `ind`-th content layer."""
function _mus_play_notes(seq, ind)
    out = Tuple{Float64,Float64,Float64}[]
    if seq isa SeqSequence
        for ev in _layer_events(seq, ind)
            p = ev.parameter
            t1 = _param_val(p, "onset")
            t2 = _param_val(p, "offset")
            pc = _param_val(p, "chro")
            if any(ismissing, (t1, t2, pc))
                continue
            end
            push!(out, (Float64(t1), Float64(t2), Float64(pc)))
        end
    elseif seq isa Sequence
        n = length(seq.times)
        for i in 1:n
            t2 = i < n ? seq.times[i + 1] : seq.times[i] + 0.5
            push!(out, (seq.times[i], t2, seq.values[i]))
        end
    else
        throw(ArgumentError("mus_play: unsupported sequence type $(typeof(seq))"))
    end
    return out
end

"""
    mus_play(seq; ind=1, sr=8192) -> Signal

`mus.play` — synthesize a sequence as a mono audio signal: each note is a
Hann-windowed sine at `midi2hz(pitch)`, sampled at `sr` (8192 Hz as in
MATLAB), and the notes are concatenated back-to-back (no gaps). `seq` is a
score sequence (`SeqSequence`) or a lightweight [`Sequence`](@ref) (values
are treated as MIDI pitches; the last note sounds for 0.5 s).
"""
function mus_play(seq; ind::Int = 1, sr::Int = 8192)
    synth = Float64[]
    for (t1, t2, p) in _mus_play_notes(seq, ind)
        f = midi2hz(p)
        d = floor(Int, (t2 - t1) * sr)
        if d < 1
            continue
        end
        t = (0:d) / sr
        append!(synth, sin.(2π * f * t) .* hannw(d + 1))
    end
    return Signal(synth, sr)
end

# ---------------------------------------------------------------------------
# mus.output — compile the mined patterns of a sequence to a txt file
# ---------------------------------------------------------------------------
"""Note addresses spanned by an occurrence (walk the prefix/suffix chain,
transcription of the address-collection loop in mus.output)."""
function _occ_addresses(occ, maxdepth::Int = 64)
    addrs = Int[]
    occk = occ
    patk = occ.pattern
    depth = 0
    while depth < maxdepth &&
          !isemptyval(patk.parent) && !isemptyval(patk.parent.parent)
        s = occk.suffix
        ev = s isa SeqSyntagm ? s.to : s
        if ev isa SeqEvent && !isemptyval(ev.address)
            unshift!(addrs, Int(ev.address))
        end
        occk = occk.prefix
        patk = patk.parent
        depth += 1
    end
    s = occk.suffix
    ev = s isa SeqSyntagm ? s.to : s
    if ev isa SeqEvent && !isemptyval(ev.address)
        unshift!(addrs, Int(ev.address))
    end
    return addrs
end

"""
    _mine_patterns(values, minlength) -> Vector{Tuple{Vector{Int},Vector{Int}}}

Lightweight repeated-n-gram miner used as the pattern source of
[`mus_output`](@ref) (the full `pat` engine of MiningSuite is a
best-effort transcription and does not populate `event.occurrences`).
Finds every n-gram of length >= `minlength` that occurs at least twice and
is not a strict prefix of another such n-gram ("maximal" repeated n-grams,
analogue of the closed pattern branches of the MiningSuite compiler).
Each result is a `(ngram, starts)` pair with 1-based start positions.
"""
function _mine_patterns(values::Vector{Int}, minlength::Int)
    n = length(values)
    counts = Dict{Tuple{Int,Vararg{Int}}, Vector{Int}}()
    for L in minlength:n
        for s in 1:(n - L + 1)
            g = Tuple(values[s:s + L - 1])
            if haskey(counts, g)
                push!(counts[g], s)
            else
                counts[g] = [s]
            end
        end
    end
    freq = filter(kv -> length(kv[2]) >= 2, counts)
    out = Tuple{Vector{Int},Vector{Int}}[]
    for (g, starts) in freq
        maximal = true
        for (h, _) in freq
            if length(h) > length(g) && h[1:length(g)] == g
                maximal = false
                break
            end
        end
        if maximal
            push!(out, (collect(g), starts))
        end
    end
    sort!(out, by = x -> (length(x[1]), x[2][1]))
    return out
end

"""
    mus_output(seq, name; ind=1, minlength=12, scheaf=true) -> Int

`mus.output` — compile the mined patterns of a scored sequence into a text
file. The notes of the `ind`-th content layer are written first as
`chro, onset, offset` lines, followed by the mined patterns as
`patternN` / `occurrenceK` blocks of `onset, chroma` pairs.

Pattern mining: if the events carry pattern occurrences from the `pat`
engine (long enough, no extensions, not cyclic), those are used; otherwise
a lightweight repeated-n-gram miner over the chroma values is used —
each maximal n-gram occurring at least twice becomes one `patternN`
block whose `occurrenceK` lines list the notes of its first instance
(simplification of the MiningSuite compiler: no `scheaf` sub-pattern
decomposition, which needs the full `pat` object model). Returns the
number of patterns written.
"""
function mus_output(seq, name; ind::Int = 1, minlength::Int = 12,
                    scheaf::Bool = true)
    println("Compiling the output in the txt file...")
    pats = 0
    open(name, "w") do fid
        notes = if seq isa SeqSequence
            _layer_events(seq, ind)
        else
            throw(ArgumentError("mus_output: needs a SeqSequence"))
        end
        nn = length(notes)
        println(fid, "# mus.output: $nn notes")
        chros = Int[]
        ons = Float64[]
        for i in 1:nn
            p = notes[i].parameter
            chr = _param_val(p, "chro")
            t1 = _param_val(p, "onset")
            t2 = _param_val(p, "offset")
            c = chr isa Integer ? Int(chr) : (chr isa Real ? round(Int, chr) : 0)
            push!(chros, c)
            push!(ons, t1 isa Real ? Float64(t1) : NaN)
            chrstr = chr isa Real && isnan(chr) ? "NaN" : string(chr)
            println(fid, "$chrstr, $t1, $t2")
        end

        # --- pattern section -------------------------------------------
        have_occ = false
        for i in 1:nn
            occs = notes[i].occurrences
            if !isemptyval(occs)
                have_occ = true
                break
            end
        end
        if have_occ
            # occurrences from the pat engine (full engine, when available)
            for i in 1:nn
                occs = notes[i].occurrences
                occs = occs isa Vector ? occs : Any[occs]
                for j in occs
                    j isa PatOccurrence || continue
                    if !isempty(j.extensions) || !isemptyval(j.cycle)
                        continue
                    end
                    l = getfield(j.pattern, :children_count)
                    if l < minlength
                        continue
                    end
                    pats += 1
                    println(fid, "pattern$pats")
                    k = 0
                    for addr in _occ_addresses(j)
                        if 1 <= addr <= nn
                            k += 1
                            p = notes[addr].parameter
                            println(fid, "occurrence$k: ",
                                    round(_param_val(p, "onset"), digits=5),
                                    ", ", _param_val(p, "chro"))
                        end
                    end
                end
            end
        else
            # lightweight fallback: maximal repeated chroma n-grams
            # (the O(n^2) n-gram scan is capped for very long sequences)
            mine = chros
            if length(chros) > 4000
                @warn "mus_output: sequence truncated to 4000 notes for pattern mining"
                mine = chros[1:4000]
            end
            for (g, starts) in _mine_patterns(mine, minlength)
                s = starts[1]
                pats += 1
                println(fid, "pattern$pats  # length $(length(g)), " *
                            "occurrences $(length(starts))")
                for (k, addr) in enumerate(s:s + length(g) - 1)
                    println(fid, "occurrence$k: ",
                            round(ons[addr], digits=5), ", ", chros[addr])
                end
            end
        end
        println(fid, "# patterns: $pats")
    end
    println("Done: $name")
    return pats
end
