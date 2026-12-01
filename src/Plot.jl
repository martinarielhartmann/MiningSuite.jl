# Plot.jl — visualization layer (Makie / CairoMakie)
#
# The Julia counterpart of the MATLAB `display` methods scattered across
# MiningSuite (sig.Signal.display, aud.display, mus.display,
# mus.KeySOM.display, phy.Point.display, phy.Segment.display, the `surfplot`
# spectrogram view of matrix-valued data, ...).
#
# Every `plot_*` function builds a Makie `Figure` **without showing it** and
# returns it, so all plots are headless-safe (CI, servers, notebooks).
# Export with `savefig(fig, "file.png")` (PNG / SVG / PDF from the
# extension). In an interactive GLMakie session the figures can be shown
# with `Makie.Display`.
#
# `msdisplay(obj)` is the direct analogue of MATLAB's `display(obj)`: it
# dispatches on the object type (Signal, Data, SeqSequence, Point, Segment,
# Mocap, Video, note matrix, ...) and builds the matching figure.

# Only the drawing primitives we need are imported — deliberately NOT
# `using CairoMakie`, so that Makie's own low-level `plot` function is not
# pulled into the namespace and our unified [`plot`](@ref) stays
# unambiguous (both for internal use and for users who don't load Makie).
import CairoMakie
import CairoMakie: Figure, Axis, lines!, scatter!, vlines!, heatmap!,
                   image!, barplot!, Colorbar
import ColorTypes: RGB

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

"""Pitch-class names (MIDI toolbox convention)."""
const NOTE_NAMES = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]

"""
    note_name(m) -> String

Name of a MIDI note number in scientific pitch notation
(`note_name(60) == "C4"`, `note_name(21) == "A0"`).
"""
note_name(m::Integer) = NOTE_NAMES[mod(m, 12) + 1] * string(m ÷ 12 - 1)

"""
    savefig(fig, path)

Save a Makie `Figure` to `path` (PNG, SVG or PDF; the format is inferred
from the file extension). This is the headless workhorse used by the test
suite and the example gallery.
"""
savefig(fig, path) = CairoMakie.save(path, fig)

"""Internal: a new figure with a single axis."""
function _fig_axis(title, xlabel, ylabel; size = (900, 500))
    fig = Figure(size = size)
    ax = Axis(fig[1, 1], title = title, xlabel = xlabel, ylabel = ylabel)
    return fig, ax
end

"""Internal: a new figure with a single heatmap axis (add the colourbar
to grid cell `fig[1, 2]` with `Colorbar`)."""
function _fig_heatmap(title, xlabel, ylabel; size = (900, 500))
    fig = Figure(size = size)
    ax = Axis(fig[1, 1], title = title, xlabel = xlabel, ylabel = ylabel)
    return fig, ax
end

"""
    plot_curve(xdata, ydata; title, xlabel, ylabel, size) -> Figure

Generic 1-D curve plot (the Julia `draw` of sig.Signal.display).
"""
function plot_curve(xdata, ydata; title = "Curve", xlabel = "x",
                    ylabel = "y", size = (900, 500))
    fig, ax = _fig_axis(title, xlabel, ylabel; size = size)
    lines!(ax, xdata, ydata; linewidth = 1.0, color = :black)
    return fig
end

"""
    plot_heatmap(Z; x, y, title, xlabel, ylabel, colormap=:viridis, cmin, cmax,
                 cbar_label, size) -> Figure

Generic matrix plot (the Julia `surfplot`/`drawmat` of sig.Signal.display:
surface viewed from above, low values at the bottom of the y-axis,
colourbar on the right). The default colormap is `:viridis` (perceptually
uniform; pass `colormap = :jet` for the classic MATLAB look).
"""
function plot_heatmap(Z::AbstractMatrix; x = nothing, y = nothing,
                      title = "Data", xlabel = "x", ylabel = "y",
                      colormap = :viridis, cmin = missing, cmax = missing,
                      cbar_label = "", size = (900, 500))
    nr, nc = Base.size(Z)
    x = x === nothing ? (1:nc) : x
    y = y === nothing ? (1:nr) : y
    fig, ax = _fig_heatmap(title, xlabel, ylabel; size = size)
    # apply cmin/cmax independently (previously both had to be given)
    cr = if !ismissing(cmin) && !ismissing(cmax)
        (cmin, cmax)
    elseif !ismissing(cmax)
        (minimum(Z), cmax)
    elseif !ismissing(cmin)
        (cmin, maximum(Z))
    else
        nothing
    end
    # `colorrange = missing` is rejected by Makie, so omit it when no bound is set
    hm = cr === nothing ?
         heatmap!(ax, x, y, Z; colormap = colormap) :
         heatmap!(ax, x, y, Z; colormap = colormap, colorrange = cr)
    Colorbar(fig[1, 2], hm; label = cbar_label)
    return fig
end

"""
    plot_data(d::Data; peaks=false, size) -> Figure

Display a [`Data`](@ref) container the way MATLAB's `sig.Signal.display`
displays operator output: a 1-D `ydata` is drawn as a curve over `xdata`
(optionally with detected peaks marked in red), a 2-D `ydata` is drawn as
a `sample × element` surface. With `peaks = true` the red markers sit on
the curve, at each peak's original amplitude (`PeakResult.raw_val`, the
MATLAB `peakval`) — not its normalised value.
"""
function plot_data(d::Data; peaks::Bool = false, size = (900, 500))
    y = d.ydata
    if y isa AbstractMatrix
        return plot_heatmap(y; x = d.xdata, y = 1:Base.size(y, 1),
                            title = d.yname,
                            xlabel = string(d.xname), ylabel = "element")
    end
    fig, ax = _fig_axis(d.yname, string(d.xname), "value"; size = size)
    lines!(ax, d.xdata, y; linewidth = 1.0, color = :black)
    if peaks
        r = Miningsuite.peaks(y; xaxis = d.xdata)
        # `r.val` is on the normalised working curve; the marker must sit on
        # the actual curve, so use the original value (`r.raw_val`, the
        # MATLAB `peakval`) at the detected peak.
        scatter!(ax, r.pos, r.raw_val; color = :red, markersize = 6)
        vlines!(ax, r.pos; ymin = minimum(y), ymax = maximum(y),
                color = :red, linewidth = 0.5, linestyle = :dash)
    end
    return fig
end

# ---------------------------------------------------------------------------
# Audio signal
# ---------------------------------------------------------------------------

"""
    plot_signal(x::Signal; title, rms=false, fsize=0.05, fhop=0.5, size)
        -> Figure

Waveform plot (the curve view of `sig.Signal.display`). With `rms=true` a
frame-based root-mean-square envelope is overlaid in red (useful for long
signals where the raw waveform is too dense to read).
"""
function plot_signal(x::Signal; title = "Waveform", rms::Bool = false,
                     fsize::Real = 0.05, fhop::Real = 0.5,
                     size = (900, 400))
    N = length(x)
    t = (0:N - 1) / x.sr
    fig, ax = _fig_axis(title, "Time (s)", "Amplitude"; size = size)
    lines!(ax, t, x.data; linewidth = 0.5, color = :black)
    if rms
        l = floor(Int, fsize * x.sr)
        h = round(Int, fhop * l)
        nfr = N > l ? floor(Int, (N - l) / h) + 1 : 0
        if nfr > 1
            tc = (0:nfr - 1) .* (h / x.sr) .+ l / 2 / x.sr
            rmsv = [sqrt(sum(x.data[st + 1:st + l] .^ 2) / l)
                    for st in (0:nfr - 1) .* h]
            lines!(ax, tc, rmsv; linewidth = 1.5, color = :red)
        end
    end
    return fig
end

"""
    plot_spectrogram(x::Signal; fsize=0.05, fhop=0.5, log=true, fmax=missing,
                     dbfloor=80.0, colormap=:viridis, title="Spectrogram", size)
        -> Figure

Short-time magnitude spectrogram, the Julia equivalent of the MATLAB
`surfplot` view (viridis colormap, low frequencies at the bottom, colourbar
on the right; pass `colormap = :jet` for the classic MATLAB look).
`log=true` plots 20·log10(magnitude) with the colour scale floored
`dbfloor` dB below the maximum (the default 80 dB keeps the audible
dynamic range readable instead of rendering almost everything as the
darkest colour); `fmax` (Hz) crops the frequency axis. Large signals are
automatically sub-sampled to keep the figure fast.
"""
function plot_spectrogram(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
                          log::Bool = true, fmax = missing,
                          dbfloor::Real = 80.0, colormap = :viridis,
                          title = "Spectrogram", size = (900, 500))
    S, f = stft(x; fsize = fsize, fhop = fhop)
    nfr = Base.size(S, 2)
    t = frame_centers(nfr, fsize, fhop)
    if !ismissing(fmax)
        keep = f .<= fmax
        S, f = S[keep, :], f[keep]
    end
    if nfr > 3000
        step = ceil(Int, nfr / 3000)
        t, S = t[step:step:end], S[:, step:step:end]
    end
    if length(f) > 2048
        step = ceil(Int, length(f) / 2048)
        S, f = S[step:step:end, :], f[step:step:end]
    end
    Z = log ? 20 .* log10.(S .+ 1e-9) : S
    if log && isfinite(dbfloor)
        # floor the colour scale so the lower `dbfloor` dB is visible
        Z = max.(Z, maximum(Z) - dbfloor)
    end
    fig, ax = _fig_heatmap(title, "Time (s)", "Frequency (Hz)"; size = size)
    hm = heatmap!(ax, t, f, Z; colormap = colormap)
    Colorbar(fig[1, 2], hm; label = log ? "Magnitude (dB)" : "Magnitude")
    return fig
end

"""
    plot_spectrum(x::Signal; min=0.0, max=Inf, logy=true, logf=false,
                  title="Spectrum", size) -> Figure

Full-signal magnitude spectrum (the curve view of `sig.spectrum`).
"""
function plot_spectrum(x::Signal; min::Real = 0.0, max::Real = Inf,
                       logy::Bool = true, logf::Bool = false,
                       title = "Spectrum", size = (900, 400))
    S, f = spectrum(x; min = min, max = max)
    y = logy ? 20 .* log10.(S .+ 1e-12) : S
    # a log-frequency axis cannot include 0 (log10(0) = -Inf): drop the DC bin
    if logf
        keep = f .> 0
        f, y = f[keep], y[keep]
    end
    fig, ax = _fig_axis(title, "Frequency (Hz)",
                        logy ? "Magnitude (dB)" : "Magnitude"; size = size)
    lines!(ax, f, y; linewidth = 0.8, color = :black)
    # LogScale is a Makie type that is not re-exported by CairoMakie
    logf && (ax.xscale = CairoMakie.Makie.LogScale())
    return fig
end

"""
    plot_envelope(x::Signal; method=:Filter, hilb=false, contrast=0.1,
                  threshold=NaN, title="Envelope", size) -> Figure

Amplitude envelope (sig.envelope) with the detected peaks marked in red —
the view MATLAB uses to inspect `sig.envelope` output. Each marker sits
on the curve, at the peak's actual envelope amplitude
(`PeakResult.raw_val`, the MATLAB `peakval`), not on the normalised
peak scale.
"""
function plot_envelope(x::Signal; method::Symbol = :Filter, hilb::Bool = false,
                       contrast::Real = 0.1, threshold::Real = NaN,
                       title = "Envelope", size = (900, 400))
    d = envelope(x; method = method, hilb = hilb)
    fig, ax = _fig_axis(title, "Time (s)", "Amplitude"; size = size)
    lines!(ax, d.xdata, d.ydata; linewidth = 1.0, color = :black)
    r = Miningsuite.peaks(d.ydata; xaxis = d.xdata, contrast = contrast,
                          threshold = threshold)
    if !isempty(r.index)
        # `r.val` is on the normalised working curve; the marker must sit on
        # the actual curve, so use the original value (`r.raw_val`, the
        # MATLAB `peakval`) at the detected peak.
        scatter!(ax, r.pos, r.raw_val; color = :red, markersize = 6)
        vlines!(ax, r.pos; ymin = minimum(d.ydata), ymax = maximum(d.ydata),
                color = :red, linewidth = 0.5, linestyle = :dash)
    end
    return fig
end

"""
    plot_onsets(x::Signal; fsize=0.05, fhop=0.5, contrast=0.1,
                threshold=NaN, title=missing, size) -> Figure

Spectral-flux onset curve with the detected onsets (vertical red lines at
the quadratic-interpolated times) — the view MATLAB uses for
`sig.flux`/`sig.peaks`. Each marker sits on the curve, at the onset's
actual flux amplitude (`PeakResult.raw_val`, the MATLAB `peakval`), not
on the normalised peak scale.
"""
function plot_onsets(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
                     contrast::Real = 0.1, threshold::Real = NaN,
                     title = missing, size = (900, 400))
    v, t = flux(x; fsize = fsize, fhop = fhop)
    on, r = onsets(x; fsize = fsize, fhop = fhop, contrast = contrast,
                   threshold = threshold)
    title = ismissing(title) ? "Onset detection ($(length(on)) onsets)" : title
    fig, ax = _fig_axis(title, "Time (s)", "Flux"; size = size)
    lines!(ax, t, v; linewidth = 0.8, color = :black)
    if !isempty(r.index)
        # `r.val` is on the normalised working curve; the marker must sit on
        # the actual curve, so use the original value (`r.raw_val`, the
        # MATLAB `peakval`) at the detected peak.
        scatter!(ax, r.pos, r.raw_val; color = :red, markersize = 6)
        vlines!(ax, r.pos; ymin = minimum(v), ymax = maximum(v),
                color = :red, linewidth = 0.8, linestyle = :dash)
    end
    return fig
end

# ---------------------------------------------------------------------------
# MFCC / chroma / key
# ---------------------------------------------------------------------------

"""
    plot_mfcc(C::AbstractMatrix; log=true, rank=1:13, colormap=:viridis,
              title="MFCC", size) -> Figure

MFCC heatmap (coefficient rows × time), as in the MATLAB MFCC display
(viridis by default; pass `colormap = :jet` for the classic look).
With `log = true` (the default) coefficients are plotted as 20·log10 and the
colour scale is floored `dbfloor` dB below the maximum (default 80 dB) so the
large C0 coefficient does not crush the rest of the coefficients to the
darkest colour of the map.
"""
function plot_mfcc(C::AbstractMatrix; log::Bool = true, rank = 1:13,
                   dbfloor::Real = 80.0, colormap = :viridis,
                   title = "MFCC", size = (900, 400))
    C = C[rank, :]
    if Base.size(C, 2) == 1
        # single frame (mfcc with frame = 0): bar chart of the coefficients,
        # the MATLAB `mfcc` display for the unframed case
        y = vec(C)
        fig = Figure(size = size)
        ax = Axis(fig[1, 1], title = title, xlabel = "Coefficient",
                  ylabel = "Value",
                  xticks = (1:length(y), ["C$(i - 1)" for i in 1:length(y)]))
        barplot!(ax, 1:length(y), y; width = 0.8, color = :black)
        return fig
    end
    Z = log ? 20 .* log10.(abs.(C) .+ 1e-9) : copy(C)
    if log
        # floor the colour scale `dbfloor` dB below the maximum: without it the
        # large C0 coefficient crushes every other coefficient to the darkest
        # colour of the map
        Z .-= maximum(Z) - dbfloor
    end
    fig, ax = _fig_heatmap(title, "Time (s)", "Coefficient"; size = size)
    hm = heatmap!(ax, 1:Base.size(C, 2), 1:Base.size(C, 1), Z;
                  colormap = colormap,
                  colorrange = log ? (minimum(Z), dbfloor) :
                                       (minimum(Z), maximum(Z)))
    Colorbar(fig[1, 2], hm; label = log ? "Coefficient (dB)" : "Coefficient")
    ax.yticks = (1:Base.size(C, 1), ["C$(i - 1)" for i in 1:Base.size(C, 1)])
    return fig
end

"""
    _chroma_time(x; fsize=0.05, fhop=0.5, ...) -> (C, t)

Time-resolved (wrapped) chromagram computed frame by frame with the same
binning as [`chroma_absolute`](@ref) (log2 binning around the origin
261.6256 Hz, 20 dB crop). `C` is (12 × nframes).
"""
function _chroma_time(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
                      origin::Real = 261.6256, res::Int = 12,
                      fmin::Real = 100.0, fmax::Real = 5000.0,
                      thr::Real = 20.0, wth::Real = 0.5)
    S, f = stft(x; fsize = fsize, fhop = fhop)
    nfr = Base.size(S, 2)
    t = frame_centers(nfr, fsize, fhop)
    freqmax = fmin * 2
    while freqmax < fmax
        freqmax *= 2
    end
    keep = (f .>= fmin) .& (f .<= freqmax)
    ff = f[keep]
    db = 20 .* log10.(S[keep, :] .+ 1e-16)
    db .= db .- maximum(db)
    db = max.(db, -thr) .+ thr
    minf = ff[1]
    maxf = minf * 2 ^ floor(Int, log2(ff[end] / minf))
    k2 = ff .<= maxf
    ff, db = ff[k2], db[k2, :]
    c = round.(Int, res * log2.(ff / origin))
    cc = minimum(c):maximum(c)
    sc = length(cc)
    fc = 2.0 .^ (cc / res) * origin
    fl = 2.0 .^ ((cc .- 1) / res) * origin
    fr = 2.0 .^ ((cc .+ 1) / res) * origin
    mat = zeros(length(ff), sc)
    for k in 1:sc
        lo = fc[k] - wth * (fc[k] - fl[k])
        hi = fc[k] - wth * (fc[k] - fr[k])
        rad = findall((ff .> lo) .& (ff .< hi))
        if !isempty(rad)
            mat[rad, k] .= 1 / length(rad)
        end
        if k == 1 || k == sc
            mat[:, k] ./= 2
        end
    end
    M = mat' * db                        # sc × nfr
    C = zeros(res, nfr)
    for k in 1:sc
        C[mod(cc[k], res) + 1, :] .+= M[k, :]
    end
    return C, t
end

"""
    plot_chromagram(x::Signal; fsize=0.05, fhop=0.5, colormap=:viridis,
                    title="Chromagram", size) -> Figure

Time-resolved chromagram heatmap (12 pitch-class rows, C at the bottom),
the Julia version of the `mus.chromagram` display (viridis by default).
"""
function plot_chromagram(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
                         colormap = :viridis,
                         title = "Chromagram", size = (900, 400))
    C, t = _chroma_time(x; fsize = fsize, fhop = fhop)
    return plot_chromagram(C, t; colormap = colormap, title = title, size = size)
end

"""
    plot_chromagram(C, t = nothing; colormap=:viridis, title="Chromagram", size)
        -> Figure

Time-resolved chromagram matrix (`C[pitchclass, frame]`, 12 rows, C at the
bottom) as a heatmap with the pitch-class names on the y-axis. `t` is the
frame-centre times (defaults to `1:size(C, 2)`).
"""
function plot_chromagram(C::AbstractMatrix, t = nothing; colormap = :viridis,
                         title = "Chromagram", size = (900, 400))
    nfr = Base.size(C, 2)
    t = t === nothing ? (1:nfr) : t
    fig, ax = _fig_heatmap(title, "Time (s)", "Pitch class"; size = size)
    hm = heatmap!(ax, t, 1:12, C; colormap = colormap)
    Colorbar(fig[1, 2], hm; label = "Chroma")
    ax.yticks = (1:12, NOTE_NAMES)
    return fig
end

"""
    plot_chromagram(ch::AbstractVector, times = nothing;
                    title="Chroma", size) -> Figure

A single chroma vector as a bar chart over the 12 pitch classes
(C, C#, ..., B). `times` is accepted for interface symmetry (unused).
"""
function plot_chromagram(ch::AbstractVector, times = nothing;
                         title = "Chroma", size = (900, 400))
    ch = vec(ch)
    n = min(length(ch), 12)
    fig = Figure(size = size)
    ax = Axis(fig[1, 1], title = title, xlabel = "Pitch class",
              ylabel = "Strength",
              xticks = (1:n, NOTE_NAMES[1:n]))
    barplot!(ax, 1:n, ch[1:n]; width = 0.8, color = :black)
    return fig
end


"""
    plot_keystrength(x::Signal; fsize=0.05, fhop=0.5,
                     title="Key strength", size=(950,700)) -> Figure

Time-resolved key-strength profile: for each STFT frame the 24 key
strengths (Pearson correlations between the L1-normalised wrapped
chromagram and the Gomez & Widmer profiles, as in
[`keystrength`](@ref)) are computed and stacked as two heatmaps — major
keys (top) and minor keys (bottom). The most informative view for
following key changes through a piece.
"""
function plot_keystrength(x::Signal; fsize::Real = 0.05, fhop::Real = 0.5,
                          colormap = :viridis,
                          title = "Key strength", size = (950, 700))
    C, t = _chroma_time(x; fsize = fsize, fhop = fhop)
    nfr = Base.size(C, 2)
    if nfr > 3000
        step = ceil(Int, nfr / 3000)
        C, t = C[:, step:step:end], t[step:step:end]
    end
    G = gomezprofs()                     # 24 × 12
    M = zeros(24, Base.size(C, 2))
    for j in 1:Base.size(C, 2)
        c = C[:, j]
        s = sum(c)
        s > 0 && (c = c / s)
        for k in 1:24
            M[k, j] = _pearson(c, G[k, :])
        end
    end
    fig = Figure(size = size)
    keys = [keyname(k) for k in 1:12]
    ax1 = Axis(fig[1, 1], title = title, xlabel = "Time (s)",
               ylabel = "Major key", yticks = (1:12, keys))
    h1 = heatmap!(ax1, t, 1:12, M[1:12, :]; colormap = colormap, colorrange = (-1, 1))
    ax2 = Axis(fig[2, 1], title = "", xlabel = "Time (s)",
               ylabel = "Minor key",
               yticks = (1:12, ["$(k) m" for k in keys]))
    h2 = heatmap!(ax2, t, 1:12, M[13:24, :]; colormap = colormap, colorrange = (-1, 1))
    Colorbar(fig[1, 2], h1; label = "Correlation")
    Colorbar(fig[2, 2], h2; label = "Correlation")
    return fig
end

# ---------------------------------------------------------------------------
# Music: key, KeySOM, piano roll, MIDI
# ---------------------------------------------------------------------------

"""
    plot_keysom(Z; title="KeySOM map (24 keys × 36 neurons)",
                size=(950,650)) -> Figure

KeySOM self-organising map: the 24×36 activation matrix returned by
[`keysom`](@ref) (`Z[key, neuron]`, keys 1–12 major, 13–24 minor) as a
heatmap with the key names along the side — the Julia version of
`mus.KeySOM.display`.
"""
function plot_keysom(Z; colormap = :viridis,
                     title = "KeySOM map (24 keys × 36 neurons)",
                     size = (950, 650))
    @assert Base.size(Z) == (24, 36) "plot_keysom: expected a 24×36 activation matrix"
    keys = [keyname(k) for k in 1:12]
    fig = Figure(size = size)
    ax = Axis(fig[1, 1], title = title,
              xlabel = "SOM neuron", ylabel = "Key",
              xticks = (1:36, ["$(i)" for i in 1:36]),
              yticks = (1:24, vcat(keys, ["$(k) m" for k in keys])))
    hm = heatmap!(ax, 1:36, 1:24, Z; colormap = colormap)
    Colorbar(fig[1, 2], hm; label = "Activation")
    return fig
end

"""
    plot_key(x::Signal; title=missing, size=(900,450)) -> Figure

Key estimate from [`key`](@ref): a bar chart of the 24 key strengths with
the detected key highlighted in red, and the key name with its clarity in
the title.
"""
function plot_key(x::Signal; title = missing, size = (900, 450))
    k, clarity, ks = key(x)
    names = [keyname(i) for i in 1:24]
    title = ismissing(title) ?
        "Key: $(keyname(k))  (clarity $(round(clarity, digits = 3)))" : title
    fig = Figure(size = size)
    ax = Axis(fig[1, 1], title = title,
              xlabel = "Key", ylabel = "Strength",
              xticks = (1:24, names))
    colors = [i == k ? RGB(1, 0.3, 0) : RGB(0.55, 0.55, 0.55) for i in 1:24]
    barplot!(ax, 1:24, ks; width = 0.8, color = colors)
    return fig
end

"""
    plot_pianoroll(M; title="Piano roll", size=(900,600)) -> Figure

Piano-roll view of a binary note matrix (`M[n, t] != 0` means the note
with MIDI number `n-1` sounds at column `t`), as in the MATLAB
`mus.pianoroll` display: black keys dark, white keys light, sounding
notes highlighted in blue.
"""
function plot_pianoroll(M; title = "Piano roll", size = (900, 600))
    nr, nc = Base.size(M)
    names = [note_name(i - 1) for i in 1:nr]
    isblack = [mod(i - 1, 12) in (1, 3, 6, 8, 10) for i in 1:nr]
    fig = Figure(size = size)
    # auto x ticks (labeling every column crowds the axis for wide rolls)
    xtickstep = max(1, round(Int, nc / 10))
    # label a subset of the notes for tall rolls (lowest note at the bottom)
    ystep = max(1, ceil(Int, nr / 16))
    ax = Axis(fig[1, 1], title = title, xlabel = "Time",
              ylabel = "Note",
              xticks = 1:xtickstep:nc,
              yticks = (1:ystep:nr, names[1:ystep:end]))
    # Makie's image! maps matrix dimension 1 to the x-axis and dimension 2 to
    # the y-axis (y = 1 at the bottom), so build the background as (time × note)
    # to get time horizontal and the lowest note at the bottom edge.
    bg = [M[i, j] != 0 ? RGB(0.0, 0.6, 1.0) :
              (isblack[i] ? RGB(0.25, 0.25, 0.25) : RGB(1, 1, 1))
          for j in 1:nc, i in 1:nr]
    image!(ax, bg)
    return fig
end

"""
    plot_midi(notes; title=missing, size=(900,500), tmax=missing) -> Figure

Piano-roll view of a MIDI note list: a `Vector{MidiNote}` as returned by
[`read_midi_file`](@ref) (each note carries `onset`, `offset`, `pitch`,
`chan`, `velocity`), the Julia version of the `mus.midi` display. `tmax`
(s) sets the right edge of the time axis.
"""
function plot_midi(notes; title = missing, size = (900, 500), tmax = missing)
    notes = collect(notes)
    isempty(notes) && error("plot_midi: empty MIDI note list")
    title = ismissing(title) ? "MIDI ($(length(notes)) notes)" : title
    t0 = minimum(n.onset for n in notes)
    t1 = ismissing(tmax) ? maximum(n.offset for n in notes) : tmax
    t1 <= t0 && (t1 = t0 + 1)
    lo = minimum(n.pitch for n in notes)
    hi = maximum(n.pitch for n in notes)
    lo, hi = min(lo, 21), max(hi, 108)
    nr, nc = hi - lo + 1, round(Int, (t1 - t0) * 20) + 1
    fig = Figure(size = size)
    names = [note_name(i) for i in lo:hi]
    isblack = [mod(i, 12) in (1, 3, 6, 8, 10) for i in lo:hi]
    # the x-axis is in columns (20 per second): convert the second grid to
    # column indices so the time labels land in the right place
    tt = 0:2:max(2, round(Int, t1 - t0))
    ax = Axis(fig[1, 1], title = title,
              xlabel = "Time (s)", ylabel = "Note",
              xticks = (round.(Int, tt * 20) .+ 1, [string(v) for v in tt]),
              yticks = (1:3:nr, names[1:3:end]))
    # the background's first matrix dimension must be time (Makie's image! maps
    # dimension 1 to x and dimension 2 to y with y = 1 at the bottom)
    bg = [isblack[i] ? RGB(0.25, 0.25, 0.25) : RGB(1, 1, 1) for j in 1:nc, i in 1:nr]
    image!(ax, bg)
    for n in notes
        i = n.pitch - lo + 1
        j0 = round(Int, (n.onset - t0) * 20) + 1
        j1 = max(round(Int, (n.offset - t0) * 20) + 1, j0 + 1)
        lw = max(2.0, 0.7 * (size[2] / nr) * 72 / 96)
        lines!(ax, [j0 - 0.5, j1 - 0.5], [i, i]; linewidth = lw,
               color = RGB(0.0, 0.6, 1.0), linestyle = :solid)
    end
    return fig
end

# ---------------------------------------------------------------------------
# Video / mocap
# ---------------------------------------------------------------------------

"""Internal: the first frame of a [`Video`](@ref) as a 2-D array."""
function _first_frame(v::Video)
    f = v.frames
    return f isa AbstractArray && ndims(f) == 3 ? f[:, :, 1] : f[1]
end

"""
    plot_video(v::Video; size=(800,500)) -> Figure

Video display: the first frame of a [`Video`](@ref) as an image (for a
multi-frame stack, a 2×2 grid of the first four frames), with frame count
and rate in the title — the Julia version of `vid.Video.display`.
"""
function plot_video(v::Video; size = (800, 500))
    n = nframes(v)
    title = "Video: $n frames @ $(v.fps) fps"
    f = v.frames
    if f isa AbstractArray && ndims(f) == 3 && Base.size(f, 3) > 4
        fig = Figure(size = size)
        for k in 1:4
            ax = Axis(fig[ceil(Int, (k - 1) / 2) + 1, mod(k - 1, 2) + 1],
                      title = k == 1 ? title : "",
                      xlabel = k == 3 ? "frame 1, channel $k" : "")
            image!(ax, _flip_frame(f[:, :, k]))
        end
        return fig
    end
    img = _first_frame(v)
    fig = Figure(size = size)
    ax = Axis(fig[1, 1], title = title, xlabel = "Video (first frame)")
    image!(ax, _flip_frame(img))
    return fig
end

"""Internal: orient a frame for Makie's `image!`, which maps matrix dimension 1
to x and dimension 2 to y (y = 1 at the bottom). Frames are stored as
(height × width) with row 1 at the top, so flip vertically and transpose."""
_flip_frame(img) = reverse(img, dims = 1)'

"""
    plot_point(p::Point; m=1, size=(800,500)) -> Figure

Motion-capture point display: the trajectory of point `m` (out of the
`M` points in `p.data`, shape `(N × M × 3)`) projected onto the x-y, x-z
and y-z planes, with the start of the trajectory in green and the end in
red — the Julia version of `phy.Point.display`.
"""
function plot_point(p::Point; m::Int = 1, size = (800, 500))
    N, M, _ = Base.size(p.data)
    m = clamp(m, 1, M)
    fig = Figure(size = size)
    titles = ["x–y", "x–z", "y–z"]
    pairs = [(1, 2), (1, 3), (2, 3)]
    for k in 1:3
        ax = Axis(fig[ceil(Int, (k - 1) / 2) + 1, mod(k - 1, 2) + 1],
                  title = "point $m: $(titles[k])",
                  xlabel = "axis $(pairs[k][1])",
                  ylabel = "axis $(pairs[k][2])")
        lines!(ax, p.data[:, m, pairs[k][1]], p.data[:, m, pairs[k][2]];
               linewidth = 1.0, color = :black)
        scatter!(ax, p.data[1, m, pairs[k][1]], p.data[1, m, pairs[k][2]];
                 color = :green, markersize = 8)
        scatter!(ax, p.data[N, m, pairs[k][1]], p.data[N, m, pairs[k][2]];
                 color = :red, markersize = 8)
    end
    return fig
end

"""
    plot_segment(s::Segment; title=missing, size=(800,500)) -> Figure

Segment display: the x-y trajectory of every point of a [`Segment`](@ref)
(`locations` has shape `(N × M × 3)`, N frames × M points), one colour per
point — the Julia version of `phy.Segment.display` (MATLAB draws a green
line through the 2-D positions of the segment).
"""
function plot_segment(s::Segment; title = missing, size = (800, 500))
    N, M, _ = Base.size(s.locations)
    title = ismissing(title) ? "Segment: $M points, $N frames" : title
    fig, ax = _fig_axis(title, "x (mm)", "y (mm)"; size = size)
    palette = [:blue, :red, :green, :magenta, :orange, :cyan, :purple, :brown]
    for k in 1:M
        lines!(ax, s.locations[:, k, 1], s.locations[:, k, 2];
               linewidth = 0.8, color = palette[mod(k - 1, 8) + 1])
    end
    return fig
end

"""
    plot_mocap(m::Mocap; title=missing, size=(800,500), markers=1:3) -> Figure

Multi-marker mocap display: the selected `markers` of a [`Mocap`](@ref)
recording projected onto the x-y plane (from [`positions`](@ref)), one
colour per marker.
"""
function plot_mocap(m::Mocap; title = missing, size = (800, 500),
                    markers = 1:3)
    P = positions(m)                     # (frames × nmarkers × 3)
    title = ismissing(title) ?
        "Mocap: $(m.nmarkers) markers, $(m.frames) frames" : title
    fig, ax = _fig_axis(title, "x (mm)", "y (mm)"; size = size)
    palette = [:blue, :red, :green, :magenta, :orange, :cyan, :purple, :brown]
    for (k, mk) in enumerate(markers)
        mk <= m.nmarkers || break
        lines!(ax, P[:, mk, 1], P[:, mk, 2];
               linewidth = 1.0, color = palette[mod(k - 1, 8) + 1])
    end
    return fig
end

"""
    plot_motionflux(mf; title="Motion flux", size=(900,400)) -> Figure

Motion flux curve: the frame-to-frame flux from [`motionflux`](@ref) (a
vector or a 1-row matrix) as a line plot with detected motion peaks marked
by red vertical lines — useful for spotting movement bursts.
"""
function plot_motionflux(mf; title = "Motion flux", size = (900, 400))
    v = mf isa AbstractVector ? mf : vec(mf)
    isempty(v) && error("plot_motionflux: empty flux")
    fig, ax = _fig_axis(title, "Frame", "Flux"; size = size)
    lines!(ax, 1:length(v), v; linewidth = 0.8, color = :black)
    r = Miningsuite.peaks(v)
    if !isempty(r.index)
        vlines!(ax, r.pos; ymin = minimum(v), ymax = maximum(v),
                color = :red, linewidth = 0.8, linestyle = :dash)
    end
    return fig
end

# ---------------------------------------------------------------------------
# Sequence events
# ---------------------------------------------------------------------------

"""Internal: the numeric (name, value) pairs of a SeqEvent's parameters."""
function _event_numbers(ev)
    pairs = Pair{String,Float64}[]
    p = ev.parameter
    if p isa ParamStruct
        for f in p.fields
            v = f.value
            v isa AbstractVector && !isempty(v) && (v = v[1])
            if v isa Real && !isnan(v)
                push!(pairs, f.name => Float64(v))
            end
        end
    end
    return pairs
end

"""Internal: flatten a SeqSequence's content (events or layers of events)."""
function _sequence_events(seq::SeqSequence)
    evs = SeqEvent[]
    for c in seq.content
        if c isa SeqEvent
            push!(evs, c)
        elseif c isa AbstractVector
            for e in c
                e isa SeqEvent && push!(evs, e)
            end
        end
    end
    return evs
end

"""
    plot_events(ev; size=missing) -> Figure

The figure is sized automatically from the number of panels (pass `size`
to override).

Event / pattern track display: a `Vector{SeqEvent}` is drawn as a panel
per numeric parameter (event number vs value); a matrix is drawn as one
curve per column (the generic view MATLAB uses for pattern data).
"""
function plot_events(ev; size = missing)
    if ev isa AbstractMatrix
        fig, ax = _fig_axis("Events", "Sample", "Value"; size = ismissing(size) ? (800, 500) : size)
        for j in 1:Base.size(ev, 2)
            lines!(ax, 1:Base.size(ev, 1), ev[:, j]; linewidth = 0.8,
                   color = :black, alpha = 0.6)
        end
        return fig
    end
    evs = ev isa AbstractVector ? ev : Any[ev]
    allnames = String[]
    for e in evs
        e isa SeqEvent || continue
        for pr in _event_numbers(e)
            pr.first in allnames || push!(allnames, pr.first)
        end
    end
    isempty(allnames) && error("plot_events: no numeric parameters found")
    n = length(allnames)
    rows = ceil(Int, sqrt(n))
    cols = ceil(Int, n / rows)
    # size the figure for the number of panels (unless the user fixed it)
    figsz = ismissing(size) ? (min(1400, 240 * cols + 100),
                               min(1200, 240 * rows + 140)) : size
    fig = Figure(size = figsz)
    for (j, nm) in enumerate(allnames)
        ax = Axis(fig[mod(j - 1, rows) + 1, ceil(Int, j / rows)],
                  title = j == 1 ? "Events" : "",
                  xlabel = j > rows ? "Event" : "",
                  ylabel = j <= rows ? nm : "")
        xs = Float64[]; ys = Float64[]
        for (i, e) in enumerate(evs)
            e isa SeqEvent || continue
            for pr in _event_numbers(e)
                pr.first == nm && (push!(xs, i), push!(ys, pr.second))
            end
        end
        !isempty(xs) && scatter!(ax, xs, ys; color = :black, markersize = 3)
    end
    return fig
end

"""
    plot_sequence(s::Sequence; title=missing, size=(800,500)) -> Figure

Simple symbolic sequence display (the `sequence(times, values)` object of
Seq.jl): onset times vs values with a marker at each event.
"""
function plot_sequence(s::Sequence; title = missing, size = (800, 500))
    title = ismissing(title) ? "Sequence ($(nnotes(s)) events)" : title
    fig, ax = _fig_axis(title, "Time (s)", "Value"; size = size)
    lines!(ax, s.times, s.values; linewidth = 0.8, color = :black)
    scatter!(ax, s.times, s.values; markersize = 5, color = :black)
    return fig
end

"""
    plot_sequence(seq::SeqSequence; size=missing) -> Figure

Sequence display: a grid panel per numeric parameter of the events in a
[`SeqSequence`](@ref) (event number vs value) — the Julia version of
`seq.Sequence.display`. The figure is sized automatically from the number
of panels (pass `size` to override).
"""
function plot_sequence(seq::SeqSequence; size = missing)
    evs = _sequence_events(seq)
    isempty(evs) && error("plot_sequence: sequence \"$(seq.name)\" has no events")
    allnames = String[]
    for e in evs
        for pr in _event_numbers(e)
            pr.first in allnames || push!(allnames, pr.first)
        end
    end
    isempty(allnames) && error("plot_sequence: no numeric parameters found")
    n = length(allnames)
    rows = ceil(Int, sqrt(n))
    cols = ceil(Int, n / rows)
    # size the figure for the number of panels (unless the user fixed it)
    figsz = ismissing(size) ? (min(1400, 240 * cols + 100),
                               min(1200, 240 * rows + 140)) : size
    fig = Figure(size = figsz)
    for (j, nm) in enumerate(allnames)
        ax = Axis(fig[mod(j - 1, rows) + 1, ceil(Int, j / rows)],
                  title = j == 1 ? seq.name : "",
                  xlabel = j > rows ? "Event" : "",
                  ylabel = j <= rows ? nm : "")
        xs = Float64[]; ys = Float64[]
        for (i, e) in enumerate(evs)
            for pr in _event_numbers(e)
                pr.first == nm && (push!(xs, i), push!(ys, pr.second))
            end
        end
        !isempty(xs) && scatter!(ax, xs, ys; color = :black, markersize = 3)
    end
    return fig
end

# ---------------------------------------------------------------------------
# plot — the unified entry point (multiple dispatch)
# ---------------------------------------------------------------------------

"""Internal: fetch `name` from a keyword bag (Vector{Pair} or Pairs),
with a default."""
_kw(kw, name, default) = haskey(kw, name) ? kw[name] : default

"""
    plot(obj; kwargs...) -> Figure
    plot(x::Signal, view::Symbol; kwargs...) -> Figure

Unified plotting entry point: one `plot` that dispatches on the type of its
first argument (Julia multiple dispatch, in the spirit of `Plots.jl`),
built on the same figures as the MATLAB MiningSuite `display` methods.
`plot` returns a headless `CairoMakie` `Figure` — export it with
[`savefig`](@ref) or show it with an interactive backend.

**Dispatch table**

| First argument                            | Figure                            |
|-------------------------------------------|-----------------------------------|
| `Signal`                                  | waveform                          |
| `Signal, :view` (or `view = :...`)        | one of the audio views below      |
| `Data`                                    | curve, or matrix + optional peaks |
| `AbstractVector{<:Real}`                  | 1-D curve over `1:length` (12 values → chroma bar chart) |
| `AbstractVector{<:Real}, t`               | curve of `v` over `t`             |
| `AbstractMatrix`                          | heatmap (smart, see below)        |
| `AbstractVector{<:MidiNote}`              | MIDI piano roll                   |
| `AbstractVector{<:SeqEvent}`              | event parameter panels            |
| `SeqSequence`                             | event parameter panels            |
| `Sequence`                                | onset-time / value curve          |
| `Point`                                   | 3-plane trajectory                |
| `Segment`                                 | per-point x-y trajectories        |
| `Mocap`                                   | multi-marker x-y                  |
| `Video`                                   | first frame (2×2 stack)           |

**Audio views for `Signal`** (all keyword arguments of the matching
`plot_*` function are accepted):

| `view`          | equivalent of         |
|-----------------|-----------------------|
| `:waveform`     | `plot_signal(x)`      |
| `:spectrogram`  | `plot_spectrogram(x)` |
| `:spectrum`     | `plot_spectrum(x)`    |
| `:envelope`     | `plot_envelope(x)`    |
| `:onsets`       | `plot_onsets(x)`      |
| `:flux`         | flux curve with peaks |
| `:mfcc`         | `plot_mfcc(mfcc(x))`  |
| `:chromagram`   | `plot_chromagram(x)`  |
| `:key`          | `plot_key(x)`         |
| `:keystrength`  | `plot_keystrength(x)` |

**Smart shape dispatch.** `plot(M)` inspects the shape of `M` (and `plot(v)`
of a real vector) and picks the matching specialist view, in this order:
24×36 matrix → KeySOM map; all values 0/1 → piano roll; 12×1 matrix or
12-value vector → chroma bar chart; 12×N matrix → chromagram heatmap with
pitch-class labels; 13×N matrix → MFCC (a single column is drawn as a
coefficient bar chart); any other matrix → generic [`plot_heatmap`](@ref);
any other real vector → curve over `1:length`. These are documented domain
conventions — call the `plot_*` functions directly when you need full control
(e.g. a 12-row matrix that is not a chromagram).

# Examples

```julia
using Miningsuite
x = loadwav("music.wav")
savefig(plot(x), "waveform.png")              # waveform
savefig(plot(x, :spectrogram), "spec.png")    # spectrogram
savefig(plot(x; view = :mfcc), "mfcc.png")    # MFCC
savefig(plot(mfcc(x)), "mfcc2.png")           # same, from the matrix
savefig(plot(keysom(x)), "keysom.png")        # KeySOM map
savefig(plot(envelope(x)), "env.png")         # operator Data output
savefig(plot(v, t), "curve.png")              # plain (t, v) curve
```
"""
function plot(obj; kwargs...)
    throw(ArgumentError("plot: no figure for $(typeof(obj)) — see the " *
                        "dispatch table in the docstring"))
end

function plot(x::Signal, view::Symbol; kwargs...)
    return plot(x; view = view, kwargs...)
end

function plot(x::Signal; view::Symbol = :waveform, kwargs...)
    if view == :waveform
        return plot_signal(x; title = _kw(kwargs, :title, "Waveform"),
                           rms = _kw(kwargs, :rms, false),
                           fsize = _kw(kwargs, :fsize, 0.05),
                           fhop = _kw(kwargs, :fhop, 0.5),
                           size = _kw(kwargs, :size, (900, 400)))
    elseif view == :spectrogram
        return plot_spectrogram(x; fsize = _kw(kwargs, :fsize, 0.05),
                                fhop = _kw(kwargs, :fhop, 0.5),
                                log = _kw(kwargs, :log, true),
                                fmax = _kw(kwargs, :fmax, missing),
                                dbfloor = _kw(kwargs, :dbfloor, 80.0),
                                colormap = _kw(kwargs, :colormap, :viridis),
                                title = _kw(kwargs, :title, "Spectrogram"),
                                size = _kw(kwargs, :size, (900, 500)))
    elseif view == :spectrum
        return plot_spectrum(x; min = _kw(kwargs, :min, 0.0),
                             max = _kw(kwargs, :max, Inf),
                             logy = _kw(kwargs, :logy, true),
                             logf = _kw(kwargs, :logf, false),
                             title = _kw(kwargs, :title, "Spectrum"),
                             size = _kw(kwargs, :size, (900, 400)))
    elseif view == :envelope
        return plot_envelope(x; method = _kw(kwargs, :method, :Filter),
                             hilb = _kw(kwargs, :hilb, false),
                             contrast = _kw(kwargs, :contrast, 0.1),
                             threshold = _kw(kwargs, :threshold, NaN),
                             title = _kw(kwargs, :title, "Envelope"),
                             size = _kw(kwargs, :size, (900, 400)))
    elseif view == :onsets
        return plot_onsets(x; fsize = _kw(kwargs, :fsize, 0.05),
                           fhop = _kw(kwargs, :fhop, 0.5),
                           contrast = _kw(kwargs, :contrast, 0.1),
                           threshold = _kw(kwargs, :threshold, NaN),
                           title = _kw(kwargs, :title, missing),
                           size = _kw(kwargs, :size, (900, 400)))
    elseif view == :flux
        v, t = flux(x; fsize = _kw(kwargs, :fsize, 0.05),
                    fhop = _kw(kwargs, :fhop, 0.5))
        return plot_data(Data(v; xdata = t, yname = "Flux");
                         peaks = _kw(kwargs, :peaks, true),
                         size = _kw(kwargs, :size, (900, 400)))
    elseif view == :mfcc
        C = mfcc(x; nbbands = _kw(kwargs, :nbbands, 40),
                 rank = _kw(kwargs, :rank, 1:13))
        return plot_mfcc(C; log = _kw(kwargs, :log, true),
                         colormap = _kw(kwargs, :colormap, :viridis),
                         title = _kw(kwargs, :title, "MFCC"),
                         size = _kw(kwargs, :size, (900, 400)))
    elseif view == :chromagram
        return plot_chromagram(x; fsize = _kw(kwargs, :fsize, 0.05),
                               fhop = _kw(kwargs, :fhop, 0.5),
                               colormap = _kw(kwargs, :colormap, :viridis),
                               title = _kw(kwargs, :title, "Chromagram"),
                               size = _kw(kwargs, :size, (900, 400)))
    elseif view == :key
        return plot_key(x; title = _kw(kwargs, :title, missing),
                        size = _kw(kwargs, :size, (900, 450)))
    elseif view == :keystrength
        return plot_keystrength(x; fsize = _kw(kwargs, :fsize, 0.05),
                                fhop = _kw(kwargs, :fhop, 0.5),
                                colormap = _kw(kwargs, :colormap, :viridis),
                                title = _kw(kwargs, :title, "Key strength"),
                                size = _kw(kwargs, :size, (950, 700)))
    end
    throw(ArgumentError("plot: unknown Signal view $(view); expected one of " *
                        ":waveform, :spectrogram, :spectrum, :envelope, " *
                        ":onsets, :flux, :mfcc, :chromagram, :key, :keystrength"))
end

function plot(d::Data; kwargs...)
    return plot_data(d; peaks = _kw(kwargs, :peaks, false),
                     size = _kw(kwargs, :size, (900, 500)))
end

function plot(v::AbstractVector{T}; kwargs...) where {T<:Real}
    y = vec(v)
    if length(y) == 12
        # domain convention: a 12-value real vector is a chroma vector
        # (chromagram output) — show it as a bar chart over the pitch classes
        return plot_chromagram(y; title = _kw(kwargs, :title, "Chroma"),
                               size = _kw(kwargs, :size, (900, 400)))
    end
    return plot_curve(1:length(y), y;
                      title = _kw(kwargs, :title, "Curve"),
                      xlabel = _kw(kwargs, :xlabel, "x"),
                      ylabel = _kw(kwargs, :ylabel, "y"),
                      size = _kw(kwargs, :size, (900, 500)))
end

function plot(v::AbstractVector{T}, t::AbstractVector{T2}; kwargs...) where {T<:Real, T2<:Real}
    return plot_curve(vec(t), vec(v);
                      title = _kw(kwargs, :title, "Curve"),
                      xlabel = _kw(kwargs, :xlabel, "x"),
                      ylabel = _kw(kwargs, :ylabel, "y"),
                      size = _kw(kwargs, :size, (900, 500)))
end

function plot(M::AbstractMatrix; kwargs...)
    nr, nc = Base.size(M)
    if nr == 24 && nc == 36
        return plot_keysom(M; colormap = _kw(kwargs, :colormap, :viridis),
                           title = _kw(kwargs, :title, "KeySOM map (24 keys × 36 neurons)"),
                           size = _kw(kwargs, :size, (950, 650)))
    end
    if all(v -> v == 0 || v == 1, M)
        # binary note matrix (checked before the shape rules so that a
        # 12- or 13-row piano roll is not mistaken for chroma / MFCC)
        return plot_pianoroll(M; title = _kw(kwargs, :title, "Piano roll"),
                              size = _kw(kwargs, :size, (900, 600)))
    end
    if nr == 12 && nc == 1
        return plot_chromagram(vec(M); title = _kw(kwargs, :title, "Chroma"),
                               size = _kw(kwargs, :size, (900, 400)))
    end
    if nr == 12 && nc > 1
        return plot_chromagram(M, _kw(kwargs, :x, nothing);
                               colormap = _kw(kwargs, :colormap, :viridis),
                               title = _kw(kwargs, :title, "Chromagram"),
                               size = _kw(kwargs, :size, (900, 400)))
    end
    if nr == 13
        # MFCC output (13 × frames; a single column is drawn as a bar chart)
        return plot_mfcc(M; log = _kw(kwargs, :log, true),
                         colormap = _kw(kwargs, :colormap, :viridis),
                         title = _kw(kwargs, :title, "MFCC"),
                         size = _kw(kwargs, :size, (900, 400)))
    end
    return plot_heatmap(M; x = _kw(kwargs, :x, nothing),
                        y = _kw(kwargs, :y, nothing),
                        title = _kw(kwargs, :title, "Data"),
                        xlabel = _kw(kwargs, :xlabel, "x"),
                        ylabel = _kw(kwargs, :ylabel, "y"),
                        colormap = _kw(kwargs, :colormap, :viridis),
                        cmin = _kw(kwargs, :cmin, missing),
                        cmax = _kw(kwargs, :cmax, missing),
                        cbar_label = _kw(kwargs, :cbar_label, ""),
                        size = _kw(kwargs, :size, (900, 500)))
end

function plot(notes::AbstractVector{T}; kwargs...) where {T<:MidiNote}
    return plot_midi(notes; title = _kw(kwargs, :title, missing),
                     size = _kw(kwargs, :size, (900, 500)),
                     tmax = _kw(kwargs, :tmax, missing))
end

function plot(evs::AbstractVector{T}; kwargs...) where {T<:SeqEvent}
    return plot_events(evs; size = _kw(kwargs, :size, missing))
end

function plot(seq::SeqSequence; kwargs...)
    return plot_sequence(seq; size = _kw(kwargs, :size, missing))
end

function plot(seq::Sequence; kwargs...)
    return plot_sequence(seq; title = _kw(kwargs, :title, missing),
                         size = _kw(kwargs, :size, (800, 500)))
end

function plot(p::Point; kwargs...)
    return plot_point(p; m = _kw(kwargs, :m, 1),
                      size = _kw(kwargs, :size, (800, 500)))
end

function plot(s::Segment; kwargs...)
    return plot_segment(s; title = _kw(kwargs, :title, missing),
                        size = _kw(kwargs, :size, (800, 500)))
end

function plot(m::Mocap; kwargs...)
    return plot_mocap(m; title = _kw(kwargs, :title, missing),
                      size = _kw(kwargs, :size, (800, 500)),
                      markers = _kw(kwargs, :markers, 1:3))
end

function plot(v::Video; kwargs...)
    return plot_video(v; size = _kw(kwargs, :size, (800, 500)))
end

# ---------------------------------------------------------------------------
# msdisplay — the Julia `display(obj)` (alias of `plot`)
# ---------------------------------------------------------------------------

"""
    msdisplay(obj; kwargs...) -> Figure

The Julia analogue of MATLAB's `display(obj)` — a backwards-compatible
alias of [`plot`](@ref) (which dispatches on the object type: Signal →
waveform, Data → curve/matrix, SeqSequence → event panels, Point /
Segment / Mocap → motion views, Video → first frame, `MidiNote` vector →
piano roll, matrix → heatmap / piano roll / MFCC / chromagram / KeySOM by
shape). All keyword arguments are forwarded to the underlying `plot` /
`plot_*` method.
"""
msdisplay(obj; kwargs...) = plot(obj; kwargs...)

# The classic MATLAB `display` name is a Base function; we expose the
# equivalent under `msdisplay` (and `plot` / `plot_signal` & co.).
# `display_sig` / `aud_display` / `mus_display` (defined in Framework2.jl)
# are kept as backwards-compatible aliases for the early port.
