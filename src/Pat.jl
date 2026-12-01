# Pat.jl — pattern namespace (transcription of pat.*)
#
# The MATLAB pat.* operators perform pattern memorisation and structural
# analysis of symbolic sequences (pat.creatememory, pat.analyze, pat.cyclic).
# They depend on the full MiningSuite sequence/parameter object model. The
# global settings (pat.overlap / pat.closed / pat.verbose) and the basic
# pattern primitives are transcribed here; the full memorisation engine is
# out of scope for this environment.

module PatState
    global OVERLAP = 1
    global CLOSED = 1
    global VERBOSE = 0
end

"""Set/get the maximum overlap (pat.overlap)."""
function overlap(v = PatState.OVERLAP)
    PatState.OVERLAP = v
    return PatState.OVERLAP
end

"""Set/get the "closed patterns" flag (pat.closed)."""
function closed(v = PatState.CLOSED)
    PatState.CLOSED = v
    return PatState.CLOSED
end

"""Set/get the verbosity flag (pat.verbose)."""
function verbose(v = PatState.VERBOSE)
    PatState.VERBOSE = v
    return PatState.VERBOSE
end

"""
    findcycles(s::Sequence; period=0) -> Vector{Int}

Cyclic pattern detection (pat.cyclic, simplified): return the candidate
periods (in number of events) of a sequence whose inter-onset-interval pattern
repeats. `period` optionally restricts the search to a single period.
"""
function findcycles(s::Sequence; period = 0)
    v = ioi(s)
    n = length(v)
    n < 2 && return Int[]
    out = Int[]
    lo = period > 0 ? period : 2
    hi = period > 0 ? period : n ÷ 2
    for p in lo:hi
        ok = true
        for i in 1:(n - p)
            if abs(v[i] - v[i + p]) > 0.02 * max(abs(v[i]), abs(v[i + p]), 1e-9)
                ok = false; break
            end
        end
        ok && push!(out, p)
    end
    return out
end
