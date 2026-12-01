# Signal.jl — audio signal container and I/O

using libsndfile_jll: libsndfile
using mpg123_jll: libmpg123

"""
    Signal

A mono audio signal: a vector of samples plus a sampling rate in Hz.
Multi-channel files are downmixed to mono by averaging the channels
(matching the `sig.signal(..., 'Mix', 1)` behaviour used to generate the
reference data).

The struct is `mutable` (though callers should treat it as immutable) so
that it can be used as the weak key of the per-signal spectrum/STFT caches
(see Spectrum.jl).
"""
mutable struct Signal
    data::Vector{Float64}
    sr::Int

    function Signal(data::AbstractVector{<:Real}, sr::Integer)
        new(Float64.(vec(data)), Int(sr))
    end
end

Base.length(s::Signal) = length(s.data)
"""Duration of the signal in seconds."""
duration(s::Signal) = length(s) / s.sr

# MATLAB-style compact display: `sig.signal (38401 samples at 44.1 kHz)`.
# (The default struct show would print the full sample vector, which floods
# error messages and REPL output.)
function Base.show(io::IO, s::Signal)
    print(io, "sig.signal (", length(s), " samples at ", s.sr / 1000, " kHz)")
end

# `Signal` is compared by *object identity*: two signals are equal only when
# they are the same object. This keeps `hash`/`==` O(1) instead of a full
# sample-by-sample comparison, which is what the per-signal spectrum/STFT
# caches (see Spectrum.jl) rely on.
Base.:(==)(a::Signal, b::Signal) = a === b
Base.hash(s::Signal, h::UInt) = hash(pointer_from_objref(s), h)

# ---------------------------------------------------------------------------
# Raw audio reading (one reader per backend, both returning the same layout)
# ---------------------------------------------------------------------------

# little-endian UInt32 at 1-based offset `off` of a byte vector
_riff_u32(b::Vector{UInt8}, off::Int) =
    UInt32(b[off]) | (UInt32(b[off + 1]) << 8) | (UInt32(b[off + 2]) << 16) |
    (UInt32(b[off + 3]) << 24)

"""
    _wav_io(path) -> IO

Open a WAV file for reading and return an `IO` whose RIFF container ends
exactly at the end of the `data` chunk.

Some encoders append trailing padding (or other chunks) *after* the
data chunk while still counting it in the RIFF size field. The bundled
demo file `george.wav` is such a case: a 16-byte zero-padded trailer after
`data`, which makes WAV.jl's chunk loop try to read a "chunk" whose 4CC is
four NUL bytes and throw `ArgumentError: Symbol name may not contain \0`.
MATLAB `wavread` simply stops at the `data` chunk. We replicate that:
scan the top-level chunks, and when the `data` chunk ends before the end of
the declared RIFF container, serve the file truncated there with the RIFF
size field patched accordingly. Well-formed files are served through an
in-memory buffer unchanged.
"""
function _wav_io(path::AbstractString)
    bytes = read(path)
    if length(bytes) < 44 || bytes[1:4] != b"RIFF" || bytes[9:12] != b"WAVE"
        return IOBuffer(bytes)  # not a WAV: let WAV.jl report the error
    end
    riff_size = _riff_u32(bytes, 5)          # content after the "RIFF" tag
    declared_end = 8 + riff_size             # 1-based inclusive end
    pos = 13                                 # first chunk ("RIFF" + size + "WAVE")
    data_end = -1
    while pos + 8 <= min(declared_end, length(bytes))
        id = bytes[pos:pos + 3]
        sz = _riff_u32(bytes, pos + 4)
        if id == b"data"
            data_end = pos + 8 + sz          # 1-based exclusive end of data
            break
        end
        pos += 8 + sz + (isodd(sz) ? 1 : 0)  # chunks are word-aligned
    end
    if data_end < 0 || data_end - 1 > length(bytes)
        return IOBuffer(bytes)   # no data chunk / truncated: leave to WAV.jl
    end
    if data_end - 1 == min(declared_end, length(bytes))
        return IOBuffer(bytes)   # nothing after data: well-formed
    end
    out = copy(bytes[1:data_end - 1])
    # patch the RIFF size so the chunk loop terminates right after `data`
    newsize = UInt32(data_end - 1 - 8)
    out[5] = UInt8(newsize & 0xff)
    out[6] = UInt8((newsize >> 8) & 0xff)
    out[7] = UInt8((newsize >> 16) & 0xff)
    out[8] = UInt8((newsize >> 24) & 0xff)
    return IOBuffer(out)
end

"""
    loadaudio_raw(path; delay = -1) -> (data, sr)

Read an audio file and return `(data, sr)` where `data` is a `Float64`
matrix with one row per sample and one column per channel (samples ×
channels, the MATLAB `audioread` layout) and `sr` the sampling rate in Hz.

* WAV files are read with [WAV.jl](https://github.com/JuliaAudio/WAV.jl)
  (the numerically validated path);
* **MP3** files are decoded with [mpg123](https://www.mpg123.de/)
  (`mpg123_jll`), the same decoder family that the MATLAB `mp3read`
  shells out to; the output is 32-bit float (higher precision than the
  16-bit temporary WAV that MATLAB `mp3read` writes, at most
  `1/32768` away from the MATLAB values);
* all other formats (AIFF, FLAC, OGG, W64, …) are decoded with
  [libsndfile](https://libsndfile.github.io/libsndfile/) via
  `libsndfile_jll`.

This mirrors the MATLAB `sig.read` reader chain (`audioread` → `wavread`
→ `mp3read` → `aiffread`).

`delay` controls how many leading samples are dropped after decoding
(MATLAB `mp3read`'s `DELAY` argument). The default (`-1`) reproduces the
MATLAB behaviour: MP3 files have their first 2257 samples dropped (the
empirical warm-up delay of the lame/mpg123 loop, `mp3read`'s default),
other formats are read in full. Pass `delay = 0` to keep every decoded
sample.

WAV files are sanitised before decoding (see the internal `_wav_io`): encoders
sometimes append padding after the `data` chunk (e.g. `george.wav` in the
demo set carries a 16-byte zero trailer), which strict RIFF parsers choke
on; MATLAB `wavread` ignores everything after `data`, and so do we.
"""
function loadaudio_raw(path::AbstractString; delay::Int = -1)
    ext = lowercase(splitext(path)[2])
    if ext == ".wav"
        data, sr, bits, _chunks = wavread(_wav_io(path); format = "int")
        # Match MATLAB audioread normalisation: signed PCM scaled by
        # 2^(bits-1) (e.g. int16 / 32768), float PCM unchanged.
        if data isa AbstractArray{<:Signed}
            data = Float64.(data) / Float64(2) ^ (Int(bits) - 1)
        elseif data isa AbstractArray{UInt8}
            data = Float64.(data) ./ 255
        else
            data = Float64.(data)
        end
        data = data isa AbstractVector ? data : Matrix{Float64}(data)
        sr = Int(sr)
    elseif ext == ".mp3"
        data, sr = _load_mpg123(path)
    else
        data, sr = _load_sndfile(path)
    end
    d = delay < 0 ? (ext == ".mp3" ? 2257 : 0) : delay
    if d > 0 && size(data, 1) > d
        data = data isa AbstractVector ? data[d+1:end] : data[d+1:end, :]
    end
    return data, Int(sr)
end

# ── mpg123 (MP3) ────────────────────────────────────────────────────────────
# mpg123 ≥ 1.26 (API ≥ 45) status codes and output encodings. The encoding
# values are the "bit flag" codes of `fmt123.h` (e.g. SIGNED_16 =
# 0x40|0x80|0x10 = 208, FLOAT_32 = 0x200); a build's supported set is
# returned by `mpg123_encodings`.
const _MPG123_OK          = 0
const _MPG123_ERR         = -1
const _MPG123_NEED_MORE   = -10
const _MPG123_NEW_FORMAT  = -11
const _MPG123_DONE        = -12
const _MPG123_ENC_SIGNED_16 = 208
const _MPG123_ENC_FLOAT_32  = 512
const _MPG123_ANY_CHANNELS  = 3   # MPG123_MONO | MPG123_STEREO

"""
    _load_mpg123(path) -> (data, sr)

Decode an MP3 file with mpg123 (`mpg123_jll`). Returns a `Float64`
(samples × channels) matrix in the range [-1, 1] plus the file's native
sampling rate — the MATLAB `mp3read` convention (one channel per column,
double precision, original Fs). 32-bit float output is requested via
`mpg123_open_fixed`; if the build lacks it, signed 16-bit output is used
and scaled by `1/32768`.
"""
function _load_mpg123(path::AbstractString)
    h = ccall((:mpg123_new, libmpg123), Ptr{Cvoid}, (Cstring, Ptr{Cint}),
              C_NULL, C_NULL)
    h === C_NULL && throw(ArgumentError(
        "Miningsuite: failed to initialize the mpg123 decoder for " *
        "'$(path)'."))
    try
        # Request 32-bit float output at the file's native rate/channels;
        # fall back to the build default (signed 16-bit) if unavailable.
        rc = ccall((:mpg123_open_fixed, libmpg123), Cint,
                   (Ptr{Cvoid}, Cstring, Cint, Cint),
                   h, path, _MPG123_ANY_CHANNELS, _MPG123_ENC_FLOAT_32)
        if rc != _MPG123_OK
            rc = ccall((:mpg123_open, libmpg123), Cint,
                       (Ptr{Cvoid}, Cstring), h, path)
        end
        if rc != _MPG123_OK
            msg = unsafe_string(ccall((:mpg123_strerror, libmpg123),
                                      Cstring, (Cint,), rc))
            throw(ArgumentError(
                "Miningsuite: cannot open audio file '$path' (mpg123: $msg)."))
        end
        rate, ch, enc = Ref(Clong(0)), Ref(Cint(0)), Ref(Cint(0))
        rc = ccall((:mpg123_getformat, libmpg123), Cint,
                   (Ptr{Cvoid}, Ref{Clong}, Ref{Cint}, Ref{Cint}),
                   h, rate, ch, enc)
        rc != _MPG123_OK && throw(ArgumentError(
            "Miningsuite: cannot determine the format of '$path' (mpg123)."))
        sr  = Int(rate[])
        nch = Int(ch[])
        f32 = enc[] == _MPG123_ENC_FLOAT_32
        s16 = enc[] == _MPG123_ENC_SIGNED_16
        if !(f32 || s16)
            throw(ArgumentError(
                "Miningsuite: unsupported mpg123 output encoding $(enc[]) " *
                "for '$path'."))
        end
        ssize = f32 ? 4 : 2
        buf = f32 ? Vector{Float32}(undef, 4096 * nch) :
                      Vector{Int16}(undef, 4096 * nch)
        y = Float64[]
        while true
            done = Ref(Csize_t(0))
            rc = ccall((:mpg123_read, libmpg123), Cint,
                       (Ptr{Cvoid}, Ptr{Cvoid}, Csize_t, Ref{Csize_t}),
                       h, buf, length(buf) * ssize, done)
            n = Int(done[]) ÷ ssize
            if n > 0
                off = length(y)
                resize!(y, off + n)
                if f32
                    y[off+1:off+n] = buf[1:n]
                else
                    @. y[off+1:off+n] = buf[1:n] / 32768
                end
            end
            if rc == _MPG123_DONE
                break
            elseif rc == _MPG123_NEW_FORMAT
                # Variable-rate stream: re-query; the samples-×-channels
                # layout only makes sense for a fixed channel count.
                ccall((:mpg123_getformat, libmpg123), Cint,
                      (Ptr{Cvoid}, Ref{Clong}, Ref{Cint}, Ref{Cint}),
                      h, rate, ch, enc)
                newf32 = enc[] == _MPG123_ENC_FLOAT_32
                news16 = enc[] == _MPG123_ENC_SIGNED_16
                if Int(ch[]) != nch || newf32 != f32 || news16 != s16
                    throw(ArgumentError(
                        "Miningsuite: variable-format MP3 file not " *
                        "supported: '$path'."))
                end
            elseif rc == _MPG123_ERR
                msg = unsafe_string(ccall((:mpg123_strerror, libmpg123),
                                          Cstring, (Cint,), rc))
                throw(ArgumentError(
                    "Miningsuite: error while decoding '$path' (mpg123: $msg)."))
            elseif rc == _MPG123_NEED_MORE
                # File input should not run dry; guard against infinite loops.
                throw(ArgumentError(
                    "Miningsuite: unexpected end of decoded data in '$path'."))
            end
            if length(y) > 1_000_000_000
                throw(ArgumentError(
                    "Miningsuite: decoded size of '$path' is implausibly " * "large."))
            end
        end
        # De-interleave (L R L R …) -> (samples × channels).
        m = length(y)
        data = Matrix{Float64}(undef, m ÷ nch, nch)
        @inbounds @views for c in 1:nch
            data[:, c] = y[c:nch:m]
        end
        return data, sr
    finally
        ccall((:mpg123_delete, libmpg123), Cvoid, (Ptr{Cvoid},), h)
    end
end

# ── libsndfile (AIFF / FLAC / OGG / …) ──────────────────────────────────────
# Julia mirror of the C `SF_INFO` struct (sndfile.h, libsndfile 1.2.2):
# sf_count_t frames (int64); int samplerate, channels, format, sections,
# seekable. Field order and sizes must match exactly for the FFI below.
mutable struct _SFInfo
    frames::Int64
    samplerate::Int32
    channels::Int32
    format::Int32
    sections::Int32
    seekable::Int32
end

# libsndfile ≥ 1.2 open modes (SFM_READ moved from 0x00 to 0x10 in 1.2.0)
const _SFM_READ = 0x10

"""
    _load_sndfile(path) -> (data, sr)

Decode an audio file with libsndfile (AIFF, FLAC, OGG, W64, …; MP3 is
handled by [`_load_mpg123`](@ref) because the `libsndfile_jll` artifact is
built without MP3 support). Returns a `Float64` (samples × channels)
matrix in the range [-1, 1] plus the file's native sampling rate.
"""
function _load_sndfile(path::AbstractString)
    info = Ref(_SFInfo(0, 0, 0, 0, 0, 0))
    handle = ccall((:sf_open, libsndfile), Ptr{Cvoid},
                   (Cstring, Cint, Ref{_SFInfo}), path, _SFM_READ, info)
    if handle === C_NULL
        num  = ccall((:sf_error, libsndfile), Cint, (Ptr{Cvoid},), C_NULL)
        msg  = unsafe_string(ccall((:sf_error_number, libsndfile),
                                   Cstring, (Cint,), num))
        throw(ArgumentError(
            "Miningsuite: cannot open audio file '$path' (libsndfile: " *
            "$msg). Supported formats include wav, mp3, aiff, flac, ogg."))
    end
    try
        nch  = Int(info[].channels)
        sr   = Int(info[].samplerate)
        nreq = Int(info[].frames)
        y    = Vector{Float64}(undef, nreq * nch)
        nread = ccall((:sf_readf_double, libsndfile), Culong,
                      (Ptr{Cvoid}, Ptr{Cdouble}, Culong), handle, y, nreq)
        nread = min(Int(nread), nreq)
        # de-interleave (channels × frames) -> (frames × channels)
        data = Matrix{Float64}(transpose(reshape(y[1:nread * nch], nch, nread)))
        return data, sr
    finally
        ccall((:sf_close, libsndfile), Cint, (Ptr{Cvoid},), handle)
    end
end

"""
    loadwav(path) -> Signal

Read an audio file (WAV, MP3, AIFF, FLAC, OGG, …) and return a mono
[`Signal`](@ref). If the file has more than one channel the channels are
averaged (MiningSuite `Mix = 1` default). For full control over channel
handling see [`sig.signal`](@ref) / [`loadaudio_raw`](@ref).

MP3 files are read with the MATLAB `mp3read` convention: the first 2257
samples (the empirical warm-up delay of the lame/mpg123 loop) are
dropped; use [`loadaudio_raw(path; delay = 0)`](@ref) to keep them.
"""
function loadwav(path::AbstractString)
    data, sr = loadaudio_raw(path)
    if ndims(data) == 2 && size(data, 2) > 1
        data = sum(data; dims = 2)[:] / size(data, 2)   # 'Mix',1 = channel average
    else
        data = data[:]
    end
    Signal(Float64.(data), Int(sr))
end

"""`loadaudio(path)` — read any supported audio file (WAV, MP3, …) into a mono [`Signal`](@ref); alias of [`loadwav`](@ref)."""
loadaudio(path::AbstractString) = loadwav(path)

"""Sum of the samples (used internally, mirrors `sig.sum`)."""
sum_samples(x::Vector) = sum(x)
