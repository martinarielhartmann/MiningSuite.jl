# test_api_namespaces.jl — the MATLAB-compatible namespace modules
# (sig / aud / mus / seq / pat / phy / vid / abst).
#
# These operators have names and option names identical to MATLAB
# MiningSuite R2026a. The tests are self-contained (no reference data):
# they check that each operator runs on the shared fixtures and that
# unimplemented, non-default options throw a clear ArgumentError.

function test_api_namespaces!(x::Signal, wav)
    @testset "MATLAB namespaces" begin
        @testset "modules" begin
            for m in (:sig, :aud, :mus, :seq, :pat, :phy, :vid, :abst)
                @test isdefined(Miningsuite, m)
            end
        end

        @testset "sig" begin
            @test sig.signal(wav) isa Signal
            @test size(sig.spectrum(x))[1] > 0
            @test size(sig.flux(x))[1] > 0
            @test size(sig.envelope(x))[1] > 0
            @test size(sig.autocor(x))[1] > 0
            @test length(sig.events(x)[1]) >= 0
            @test sig.length(x) isa Real
            @test sig.rms(x) isa Real
            # ConstantQ branch (bins per octave; 1 => r = 2)
            @test size(sig.spectrum(x; ConstantQ = 1))[1] > 0
            @test size(sig.spectrum(x; ConstantQ = 12, Min = 50, Max = 2000))[1] > 0
            # declared-but-unused MATLAB option -> ArgumentError
            @test_throws ArgumentError sig.spectrum(x; Collapsed = 1)
        end

        @testset "aud" begin
            @test size(aud.spectrum(x))[1] > 0
            @test size(aud.flux(x))[2] > 0
            @test length(aud.pitch(x)[1]) > 0
            @test size(aud.mfcc(x), 1) > 0
            @test length(aud.events(x)[1]) >= 0
            @test length(aud.fluctuation(x)) > 0
            @test size(aud.filterbank(x))[2] > 0
            @test aud.duration(x) isa AbstractVector
            @test aud.brightness(x) isa Real
            @test aud.roughness(x) isa Real
            # rhythmic complexity (Hartmann): regular clicks < noise, in (0, 1]
            let sr = 22050, y = 0.01 .* sin.(1:sr*12)
                for t in 0.5:0.5:11; i = round(Int, t*sr) + 1; y[i:i+1000] .+= exp.(-(0:1000)/150); end
                rc = aud.rhythmcomplexity(Signal(y, sr))
                rn = aud.rhythmcomplexity(Signal(randn(sr*12), sr))
                @test 0 < rc < rn <= 1
                d = aud.rhythmcomplexity(Signal(y, sr); Details = true)
                @test d.complexity == rc && size(d.cov, 1) == length(d.freqs)
                @test isnan(aud.rhythmcomplexity(Signal(randn(sr), sr); ModRange = (1, 1.01)))
            end
            # unimplemented non-default options -> ArgumentError
            @test_throws ArgumentError aud.spectrum(x; Resonance = 1)
            @test_throws ArgumentError aud.flux(x; Complex = 1)
            # Autocor is accepted as 0/1 (MATLAB: both select the same
            # default pipeline, since Cepstrum/Spectrum/AutocorSpectrum are
            # unported); anything else is rejected. (Compare the frequency
            # vector — the full result contains a PeakResult, whose == is
            # identity, so a whole-tuple == would always fail.)
            @test aud.pitch(x; Autocor = 1)[1] == aud.pitch(x)[1]
            @test_throws ArgumentError aud.pitch(x; Autocor = 2)
            # aud.tempo: Threshold/Contrast are forwarded, Resonance is
            # accepted (MATLAB's aud.tempo never applies it)
            @test length(aud.tempo(x)) == 3
            @test length(aud.tempo(x, Threshold = 0.5)) == 3
            @test length(aud.tempo(x, Contrast = 0.2)) == 3
            @test length(aud.tempo(x, Resonance = "vanNoorden")) == 3
            @test length(aud.tempo(x, Autocor = 1)) == 3  # MATLAB: 0 == 1
            @test_throws ArgumentError aud.tempo(x, Autocor = 2)
            @test_throws ArgumentError aud.tempo(x, Resonance = "bogus")
        end

        @testset "mus" begin
            @test length(mus.chromagram(x)) == 12
            @test size(mus.keystrength(x), 1) == 24
            @test 1 <= mus.key(x)[1] <= 24
            @test mus.tempo(x) isa Tuple
            # tempo options (forwarded to the core pipeline)
            @test length(mus.tempo(x, Min = 50, Max = 180)) == 3
            @test length(mus.tempo(x, Resonance = "vanNoorden")) == 3
            @test length(mus.tempo(x, Resonance = 0)) == 3
            @test length(mus.tempo(x, Enhanced = 0)) == 3
            @test length(mus.tempo(x, Threshold = 0.5)) == 3
            @test length(mus.tempo(x, Contrast = 0.2)) == 3
            @test length(mus.tempo(x, Autocor = 1)) == 3  # MATLAB: 0 == 1
            @test_throws ArgumentError mus.tempo(x, Autocor = 2)
            # invalid Method value -> ArgumentError
            @test_throws ArgumentError mus.tempo(x, Method = "Envelope")
            # Method/Resonance validation
            @test_throws ArgumentError mus.tempo(x, Method = "Pattern")
            @test_throws ArgumentError mus.tempo(x, Resonance = "New")
            @test_throws ArgumentError mus.tempo(x, Filterbank = 20)
            @test length(mus.pitch(x)[1]) > 0
            @test size(mus.spectrum(x))[1] > 0
            @test length(mus.autocor(x)[1]) > 0
            @test mus.majorness(x) isa Real
            @test length(mus.tonalcentroid(x)) == 6
            @test size(mus.hcdf(x))[1] > 0
            @test mus.pulseclarity(x) isa Real
            @test mus.keysom(x) isa AbstractMatrix
            # MIRToolbox feature battery + emotion (miremotionPT); chord.wav
            # is short (tempo.Mean = NaN), so the emotion dimensions may be
            # NaN — assert structure, not finiteness (see test_emotionpt.jl
            # for the ragtime finite end-to-end check)
            let f = mus.features(x)
                @test f isa Dict
                for g in ("dynamics", "fluctuation", "rhythm", "spectral",
                          "timbre", "tonal")
                    @test haskey(f, g)
                end
            end
            @test haskey(mus.features(x; Stat = true), "dynamics")
            @test mus.emotion(x) isa Miningsuite.EmotionPT
            @test mus.emotionpt(x) isa Miningsuite.EmotionPT
            @test mus.mode("major") isa MusMode
            @test mus.scale("major", 60) isa MusScale
            # implemented resonance value is accepted ...
            @test size(mus.spectrum(x; Resonance = "ToiviainenSnyder"))[1] > 0
            # ... an unimplemented one throws
            @test_throws ArgumentError mus.spectrum(x; Resonance = "Fluctuation")
        end

        @testset "mus (sequence / MIDI)" begin
            mid = joinpath(WAVE, "song.mid")
            sq = mus.score(mid)
            @test !isempty(getfield(sq, :content))
            nmat, _ = mus.midi2nmat(mid)
            @test size(nmat, 2) == 7
            @test size(mus.pianoroll(nmat))[1] > 0
            @test length(mus.tempo(sq, Method = "Pattern")) > 0
            # Method must match the input domain
            @test_throws ArgumentError mus.tempo(sq, Method = "Signal")
            @test length(mus.pitch(sq)) > 0
            # two-vector form
            @test mus.sequence([1.0, 2.0, 3.0], [60, 64, 67]) isa Sequence
            # MATLAB row-vector form: mus.sequence(onsets, pitches) with 1×N rows
            @test mus.sequence([1.0 2.0 3.0], [60 64 67]) isa Sequence
            # tuple form
            @test mus.sequence(([1.0, 2.0, 3.0], [60, 64, 67])) isa Sequence
            # nmat matrix form returns one Sequence per channel
            @test mus.sequence(nmat) isa Vector{Sequence}
        end

        @testset "seq" begin
            sq = seq.sequence([1.0, 2.0, 3.0], [1, 2, 3])
            @test sq isa Sequence
            @test seq.nnotes(sq) == 3
            @test seq.duration(sq) == 3.0
            @test length(seq.ioi(sq)) == 2
            @test seq.paramstruct("audio", ("onset", "offset"), 1) isa Dict
            @test seq.paramval(ParamType("onset"), 1.0) isa ParamVal
            ss = SeqSequence()
            @test seq.event(ss, ParamVal(ParamType("onset"), 1.0)) isa SeqEvent
        end

        @testset "pat" begin
            root, sseq = pat.analyze([1, 2, 3, 1, 2, 3, 1, 2])
            @test root isa PatPattern
            @test sseq isa SeqSequence
            @test !isempty(pat.cyclic([1, 2, 3, 1, 2, 3, 1, 2, 3]))
            @test pat.overlap(0) == 0
            @test pat.verbose(0) == 0
        end

        @testset "phy" begin
            d = randn(100, 5, 3)
            @test phy.point(d) isa Point
            @test phy.point(d; Velocity = 1) isa Point
            @test_throws ArgumentError phy.point(d; Connect = [1])
        end

        @testset "vid" begin
            v = vid.video(rand(16, 16, 4); fps = 10)
            @test v isa Video
            @test vid.nframes(v) == 4
            @test length(vid.motionflux(v)) == 3
            @test length(vid.operate(v, f -> sum(f))) == 4
            @test_throws ErrorException vid.video("nofile.mp4")
        end

        @testset "abst" begin
            c = abst.concept("test")
            @test c isa Concept
            setprop!(c, "a", 1)
            @test getprop(c, "a") == 1
            @test "a" in propnames(c)
        end
    end
end
