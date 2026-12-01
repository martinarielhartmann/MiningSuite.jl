# test_plot.jl — smoke tests for the Makie/CairoMakie visualization layer.
#
# Every `plot_*` function must build a headless `CairoMakie.Figure` without
# showing it, and `savefig` must produce a real PNG file. These tests keep
# the CI honest when the plotting backend or its API changes.

# `import` (not `using`) so that the unqualified `plot` below refers to
# Miningsuite's unified entry point, not Makie's low-level plot function.
import CairoMakie

# Build a figure with a thunk, record it, and assert it is a Figure.
function takefig!(figs, name, f)
    fig = f()
    @test fig isa CairoMakie.Figure
    figs[name] = fig
    return fig
end

function test_visualization!(x)
    outdir = joinpath(mktempdir(), "msplot_tests")
    isdir(outdir) || mkdir(outdir)

    notes = [MidiNote(0.1, 0.5, 60, 0, 90),
             MidiNote(0.3, 0.9, 64, 0, 80),
             MidiNote(0.6, 1.2, 67, 0, 70)]

    @testset "visualization" begin
        figs = Dict{String, Any}()

        @testset "generic" begin
            takefig!(figs, "curve",     () -> plot_curve(1:10, sin.(1:10)))
            takefig!(figs, "heatmap",   () -> plot_heatmap(rand(8, 20)))
            d = Data(sin.(1:50))
            takefig!(figs, "data",      () -> plot_data(d))
            takefig!(figs, "data_peak", () -> plot_data(d; peaks = true))
        end

        @testset "audio" begin
            takefig!(figs, "waveform", () -> plot_signal(x))
            takefig!(figs, "rms",      () -> plot_signal(x; rms = true))
            takefig!(figs, "spectro",  () -> plot_spectrogram(x; fmax = 2000))
            takefig!(figs, "spectrum", () -> plot_spectrum(x))
            takefig!(figs, "spectrum_logf", () -> plot_spectrum(x; logf = true))
            takefig!(figs, "envelope", () -> plot_envelope(x))
            takefig!(figs, "onsets",   () -> plot_onsets(x))
        end

        @testset "music" begin
            takefig!(figs, "mfcc",        () -> plot_mfcc(mfcc(x)))
            takefig!(figs, "chroma_heat", () -> plot_chromagram(x))
            ch, _ = chromagram(x)
            takefig!(figs, "chroma_bar",  () -> plot_chromagram(vec(ch), nothing))
            takefig!(figs, "keystrength", () -> plot_keystrength(x))
            takefig!(figs, "key",         () -> plot_key(x))
            takefig!(figs, "keysom",      () -> plot_keysom(keysom(x)))
            M = (rand(30, 60) .> 0.85)
            takefig!(figs, "pianoroll",   () -> plot_pianoroll(M))
        end

        @testset "midi" begin
            takefig!(figs, "midi", () -> plot_midi(notes))
        end

        @testset "phy" begin
            N, Mp = 50, 4
            P = Miningsuite.Point(randn(N, Mp, 3))
            takefig!(figs, "point",  () -> plot_point(P))
            S = Segment(randn(N, Mp, 3))
            takefig!(figs, "segment", () -> plot_segment(S))
            Mm = Mocap(N, Mp, 100.0, ["m$i" for i in 1:Mp], rand(N, Mp * 3))
            takefig!(figs, "mocap", () -> plot_mocap(Mm))
            takefig!(figs, "motionflux", () -> plot_motionflux(abs.(randn(40))))
        end

        @testset "video / sequence" begin
            v = Video(rand(32, 32, 6); fps = 25.0)
            takefig!(figs, "video", () -> plot_video(v))
            s2 = sequence(0.1:0.1:0.5, [1.0, 2.0, 1.5, 3.0, 2.5])
            takefig!(figs, "seq_simple", () -> plot_sequence(s2))
        end

        @testset "msdisplay dispatch" begin
            @test msdisplay(x) isa CairoMakie.Figure
            @test msdisplay(MidiNote[notes[1]]) isa CairoMakie.Figure
            @test msdisplay(Miningsuite.Point(randn(10, 2, 3))) isa CairoMakie.Figure
            @test_throws ArgumentError msdisplay(42)
        end

        @testset "plot unified dispatch" begin
            # Signal: default view + every audio view, both call forms
            @test plot(x) isa CairoMakie.Figure
            for view in [:waveform, :spectrogram, :spectrum, :envelope,
                         :onsets, :flux, :mfcc, :chromagram, :key, :keystrength]
                takefig!(figs, "view_$view", () -> plot(x, view))
            end
            takefig!(figs, "view_kw", () -> plot(x; view = :spectrogram,
                                                 fmax = 2000))
            @test_throws ArgumentError plot(x, :bogus)
            # operator outputs and plain data
            takefig!(figs, "plot_data",     () -> plot(envelope(x); peaks = true))
            v, t = flux(x)
            takefig!(figs, "plot_vec",      () -> plot(v))
            takefig!(figs, "plot_vec_t",    () -> plot(v, t; title = "Flux"))
            takefig!(figs, "plot_mfcc_m",   () -> plot(mfcc(x)))
            takefig!(figs, "plot_keysom_m", () -> plot(keysom(x)))
            ch, _ = chromagram(x)
            takefig!(figs, "plot_chroma",   () -> plot(vec(ch)))
            # midi / piano roll
            takefig!(figs, "plot_midi",     () -> plot(notes))
            M = (rand(30, 60) .> 0.85)
            takefig!(figs, "plot_roll",     () -> plot(M))
            # phy / video / sequence
            takefig!(figs, "plot_point", () ->
                plot(Miningsuite.Point(randn(10, 2, 3))))
            Nm, Mpm = 50, 4
            Mpm_obj = Mocap(Nm, Mpm, 100.0, ["m$i" for i in 1:Mpm],
                            rand(Nm, Mpm * 3))
            takefig!(figs, "plot_mocap", () -> plot(Mpm_obj))
            takefig!(figs, "plot_video", () -> plot(Video(rand(32, 32, 4); fps = 25.0)))
            takefig!(figs, "plot_seq",   () -> plot(sequence(0.1:0.1:0.5,
                                                             [1.0, 2.0, 1.5, 3.0, 2.5])))
        end

        # headless rendering: save a handful of figures to PNG
        @testset "savefig" begin
            for k in ["waveform", "spectro", "onsets", "key", "keysom", "midi"]
                p = joinpath(outdir, k * ".png")
                savefig(figs[k], p)
                @test isfile(p)
                @test filesize(p) > 1000
            end
        end
    end
end
