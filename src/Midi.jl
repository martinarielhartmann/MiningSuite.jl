# Midi.jl — mus.midi2nmat / mus.pianoroll (Standard MIDI File parser)
#
# A faithful, self-contained SMF parser (transcription of mus.midi2nmat /
# Ken Schutte's readmidi + midiInfo). Parses the MThd header and every MTrk,
# decodes variable-length delta times, tempo meta-events, running status,
# note-on/off and pitch-bend, and returns the note matrix (nmat) plus tempo.

"""
    midi2hz(m) -> frequency in Hz

MIDI note number to frequency (Hz), A3 (MIDI 69) = 440 Hz (MIDI toolbox's
`midi2hz`).
"""
midi2hz(m) = 440 * 2 .^ ((m .- 69) / 12)

"""A single parsed note: onset/offset in seconds, pitch (MIDI), channel, velocity."""
struct MidiNote
    onset::Float64    # seconds
    offset::Float64   # seconds
    pitch::Int        # MIDI note number
    chan::Int         # MIDI channel (0-15)
    velocity::Int
end

"""
    read_midi_file(path) -> NamedTuple

Parse a Standard MIDI File. Returns `(notes, tempo, division, ntracks)` where
`notes` is a `Vector{MidiNote}` sorted by onset and `tempo` is the (initial)
microseconds-per-quarter-note.
"""
function read_midi_file(path::AbstractString)
    A = read(path)
    # ---- header ----
    @assert A[1] == 0x4d && A[2] == 0x54 && A[3] == 0x68 && A[4] == 0x64 "not a MIDI file (no MThd)"
    hdr_len = read_be32(A, 5)
    format   = read_be16(A, 9)
    ntrks    = read_be16(A, 11)
    division = read_be16(A, 13)          # ticks per quarter note
    pos = 8 + hdr_len + 1                # first byte of the first track (1-indexed)
    tempo = 500_000                        # default: 120 bpm
    notes = MidiNote[]
    for _ in 1:ntrks
        @assert A[pos] == 0x4d && A[pos+1] == 0x54 && A[pos+2] == 0x72 && A[pos+3] == 0x6b "expected MTrk"
        trk_len = read_be32(A, pos + 4)
        pos += 8
        trk_end = pos + trk_len
        ticks = 0
        us_per_qn = tempo
        running = 0x00
        cur_chan = 0
        open_notes = Dict{Tuple{Int,Int},Float64}()   # (chan, pitch) -> onset
        open_vel   = Dict{Tuple{Int,Int},Int}()
        while pos < trk_end
            dt, pos = read_vlq(A, pos)
            ticks += dt
            if A[pos] == 0xff              # meta event
                mtype = A[pos+1]
                mlen, pos2 = read_vlq(A, pos + 2)
                if mtype == 0x51 && mlen >= 3   # set tempo
                    us_per_qn = (Int(A[pos2]) << 16) | (Int(A[pos2+1]) << 8) | Int(A[pos2+2])
                    if ticks == 0
                        tempo = us_per_qn
                    end
                end
                pos = pos2 + mlen
                continue
            elseif A[pos] == 0xf0 || A[pos] == 0xf7   # sysex
                mlen, pos2 = read_vlq(A, pos + 1)
                pos = pos2 + mlen
                continue
            else                                    # channel event
                st = A[pos]
                if st >= 0x80
                    running = st
                    pos += 1
                end
                st = running
                hi = st & 0xf0
                if hi != 0xb0
                    cur_chan = st & 0x0f
                end
                if hi == 0x90 && pos + 2 <= trk_end && A[pos+1] >= 0  # note on/off
                    key    = (cur_chan, A[pos])
                    pitch  = A[pos]
                    vel    = A[pos+1]
                    tsec   = ticks2sec(ticks, us_per_qn, division)
                    if vel > 0
                        open_notes[key] = tsec
                        open_vel[key]   = vel
                    else
                        on = get(open_notes, key, tsec)
                        push!(notes, MidiNote(on, tsec, pitch, cur_chan, get(open_vel, key, 0)))
                        pop!(open_notes, key); pop!(open_vel, key)
                    end
                    pos += 2
                elseif hi == 0x80 && pos + 2 <= trk_end   # note off
                    key    = (cur_chan, A[pos])
                    pitch  = A[pos]
                    tsec   = ticks2sec(ticks, us_per_qn, division)
                    on = get(open_notes, key, tsec)
                    push!(notes, MidiNote(on, tsec, pitch, cur_chan, get(open_vel, key, 0)))
                    pop!(open_notes, key); pop!(open_vel, key)
                    pos += 2
                else
                    # other channel messages: consume their data bytes
                    n = (hi == 0xc0 || hi == 0xd0) ? 1 : 2
                    pos += n
                end
            end
        end
        # close any notes still open at the end of this track
        for ((c, pitch), on) in open_notes
            push!(notes, MidiNote(on, ticks2sec(ticks, us_per_qn, division),
                                  pitch, c, get(open_vel, (c, pitch), 0)))
        end
        pos = trk_end
    end
    sort!(notes; by = n -> (n.onset, n.chan, n.pitch))
    return (notes = notes, tempo = tempo, division = division,
            ntracks = ntrks, format = format)
end

# --- low-level big-endian / VLQ helpers -------------------------------------
function read_be16(A, p)
    return (Int(A[p]) << 8) | Int(A[p+1])
end

function read_be32(A, p)
    return (Int(A[p]) << 24) | (Int(A[p+1]) << 16) | (Int(A[p+2]) << 8) | Int(A[p+3])
end

function read_vlq(A, p)
    val = 0
    while true
        b = A[p]; p += 1
        val = (val << 7) | (b & 0x7f)
        if (b & 0x80) == 0
            break
        end
    end
    return val, p
end

function ticks2sec(ticks, us_per_qn, division)
    return ticks * (us_per_qn / 1e6) / division
end

"""
    midi2nmat(path; microton=0) -> (nmat, tempo)

Parse a MIDI file into the MIDI-toolbox note matrix (mus.midi2nmat).
Columns (7, as in MATLAB): 1 = onset (beats), 2 = duration (beats),
3 = channel, 4 = chro (MIDI note number), 5 = velocity (the MATLAB
version keeps the midiInfo 'vel' column in the position it documents as
'pitch'), 6 = onset (s), 7 = duration (s). Rows sorted by onset.
"""
function midi2nmat(path::AbstractString; microton::Int = 0)
    m = read_midi_file(path)
    notes = m.notes
    usq = m.tempo                      # microseconds per quarter note
    n = length(notes)
    nmat = zeros(n, 7)
    sec_per_beat = usq / 1e6
    for (i, nt) in enumerate(notes)
        dur = nt.offset - nt.onset
        nmat[i, 1] = nt.onset / sec_per_beat      # onset in beats
        nmat[i, 2] = dur / sec_per_beat           # duration in beats
        nmat[i, 3] = nt.chan
        nmat[i, 4] = nt.pitch                     # chro (MIDI note number)
        nmat[i, 5] = nt.velocity                  # (MATLAB quirk: 'pitch' slot)
        nmat[i, 6] = nt.onset
        nmat[i, 7] = dur
    end
    return nmat, usq
end

"""
    pianoroll(onsets, pitches, durations; fs=100, range=(21,108)) -> Matrix

Build a piano-roll matrix (mus.pianoroll): rows = pitch (low→high), columns =
time (at `fs` frames/s); a cell is 1 while its note is sounding.
"""
function pianoroll(onsets, pitches, durations; fs::Real = 100,
                   range::Tuple{Int,Int} = (21, 108))
    lo, hi = range
    nfr = isempty(onsets) ? 0 : Int(ceil((maximum(onsets .+ durations)) * fs))
    R = zeros(hi - lo + 1, nfr)
    for (t, p, d) in zip(onsets, pitches, durations)
        i = Int(p) - lo + 1
        if 1 <= i <= size(R, 1)
            a = Int(floor(t * fs)) + 1
            b = Int(ceil((t + d) * fs))
            R[i, a:min(b, nfr)] .= 1
        end
    end
    return R
end
