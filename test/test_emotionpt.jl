# test_emotionpt.jl — self-contained unit tests for `emotion_pt`, the port of
# MATLAB `miremotionPT` (Box-Cox + multiple linear regression on the
# `mirfeatures(..., 'Stat')` 65-feature vector).
#
# Ground truth: MATLAB R2026a running the original `miremotionPT` on
# /home/gpu/miningsuite/ragtime.wav (model constants in
# src/EmotionPTModels.jl are a bit-exact transcription of
# `miremotionPTmodels.mat`; verified by parsing the .mat binary directly
# and cross-checking against MATLAB `load` at 17 significant digits).
#
# The deterministic model test below feeds the *exact* 65 features MATLAB
# computed for that file into `pt_predict` and checks the *exact* 8 emotion
# values MATLAB produced — so the Box-Cox + standardisation + MLR path is
# pinned without any audio processing.

using Test

const EPT = Miningsuite

function test_emotionpt!()
    @testset "emotion_pt (miremotionPT port)" begin

        # ---- model constants: shapes -------------------------------
        @test length(EPT.EMOTIONPT_LAMBDA) == 65
        @test length(EPT.EMOTIONPT_MEAN0) == 65
        @test length(EPT.EMOTIONPT_STD0) == 65
        @test size(EPT.EMOTIONPT_BALL) == (65, 8)
        @test length(EPT.EMOTIONPT_MEANRATINGMEAN) == 8
        @test length(EPT.EMOTIONPT_LABELS) == 8
        @test EPT.EMOTIONPT_LABELS[1] == "Valence"
        @test EPT.EMOTIONPT_LABELS[8] == "Tenderness"

        # ---- model constants: bit-exact spot checks -----------------
        # (values from miremotionPTmodels.mat, see src/EmotionPTModels.jl)
        @test EPT.EMOTIONPT_LAMBDA[1] == 7.952250000000009
        @test EPT.EMOTIONPT_LAMBDA[2] == 0.23300000000000018
        @test EPT.EMOTIONPT_LAMBDA[16] == 0.1575000000000001
        @test EPT.EMOTIONPT_MEAN0[2] == -0.8296822111782499
        @test EPT.EMOTIONPT_MEAN0[65] == -2.5050685107152564
        @test EPT.EMOTIONPT_STD0[2] == 0.2481386549373871
        @test EPT.EMOTIONPT_STD0[65] == 0.22952245843114993
        @test EPT.EMOTIONPT_BALL[1, 1] == -0.012990767447834995
        @test EPT.EMOTIONPT_BALL[1, 8] == 0.0
        @test EPT.EMOTIONPT_MEANRATINGMEAN[1] == 4.106527777777777
        @test EPT.EMOTIONPT_MEANRATINGMEAN[8] == 2.659861111111111

        # ---- Box-Cox exponents: 13 NaNs (identity transform) --------
        # features 30:41 = mfcc.Mean1..13, feature 62 = mode.Mean
        @test count(isnan, EPT.EMOTIONPT_LAMBDA) == 13
        @test findall(isnan, EPT.EMOTIONPT_LAMBDA) == [30:41..., 62]
        @test all(isfinite, EPT.EMOTIONPT_LAMBDA[1:29])
        @test all(isfinite, EPT.EMOTIONPT_LAMBDA[42:61])
        @test isfinite(EPT.EMOTIONPT_LAMBDA[63])

        # ---- regression matrix: 195 non-zeros, rest finite ----------
        @test count(!iszero, EPT.EMOTIONPT_BALL) == 195
        @test all(isfinite, EPT.EMOTIONPT_BALL)
        @test all(isfinite, EPT.EMOTIONPT_MEAN0)
        @test all(isfinite, EPT.EMOTIONPT_STD0)
        @test all(isfinite, EPT.EMOTIONPT_MEANRATINGMEAN)

        # ---- deterministic model test (MATLAB ground truth) ---------
        # The exact 65 features MATLAB R2026a computed for ragtime.wav
        # (mirfeatures2(a,'stat') + mirfeaturestats2vect), in the order of
        # MATLAB `mirfeaturestats2vect`:
                fm_ref = vec([
            0.9630237970100263 0.27940608752094576 6.443185444804298 2613.3938551953315 129.37461764941727 0.0428709778911883 1445.462768040033 185.16136705876195 0.25026611707840024 0.05003449078001361 2403.3053472771026 207.06935470694748 5.166941734668311 0.5754146871564352 35.59045880895051 6.9774426561366365 4344.6826171875 749.7481466013982 2256.1576704545455 476.49819447053324 0.6587160253695854 0.034931347810860915 0.0648818358851475 0.014350305350426385 28630.22738997462 24080.71960304102 0.8256270551251714 0.42062448801822827 3.8258181339493715 -0.43900607942687425 0.691116287453446 -0.2526800958361183 0.2200461883602353 -0.14862723916686246 0.1092558038205505 0.05651330907684605 0.09585893706198115 -0.13175039732381233 -0.2558841889614201 -0.239823438917436 -0.02582721482487663 0.417264468716085 0.3876299869110814 0.3478555148997533 0.2935202084642781 0.21733259253205758 0.2768559992569282 0.3374484395109582 0.36835326583780226 0.27734465538004893 0.34769832418650376 0.3643226630667107 0.31948792470183474 0.32302059596893795 761.3939393939394 138.8098232698818 0.5333333333333333 416.9809304893884 301.81164048743796 0.7654865614760797 0.08675441000742265 0.07542170867784691 0.13502938615487184 0.10204250561433688 0.07751001264670632
        ])
        # Emotion values the original MATLAB `miremotionPT` returned for
        # the same file (Valence, Energy Arousal, Tension Arousal, Anger,
        # Fear, Happiness, Sadness, Tenderness):
                emo_ref = vec([
            6.202187279279828, 4.9292590528585567, 2.1475473928811946, 0.33058955201335039, -0.011023300120709401, 6.4065902141935602, 0.61032073336848303, 4.3842683587150493,
        ])
        @test length(fm_ref) == 65
        out = EPT.pt_predict(fm_ref)
        @test length(out) == 8
        @test all(isapprox.(out, emo_ref; atol = 1e-9))

        # ---- EmotionPT struct ---------------------------------------
        e = EPT.EmotionPT(emo_ref)
        @test e.valence == emo_ref[1]
        @test e.energy_arousal == emo_ref[2]
        @test e.tension_arousal == emo_ref[3]
        @test e.anger == emo_ref[4]
        @test e.fear == emo_ref[5]
        @test e.happiness == emo_ref[6]
        @test e.sadness == emo_ref[7]
        @test e.tenderness == emo_ref[8]

        # ---- input validation ----------------------------------------
        @test_throws AssertionError EPT.pt_predict(ones(64))
        @test_throws AssertionError EPT.pt_predict(ones(66))

        # ---- end-to-end on ragtime.wav (if present) ------------------
        wav = joinpath(get(ENV, "MININGSUITE_WAVE", "/home/gpu/miningsuite"), "ragtime.wav")
        if isfile(wav)
            e = EPT.emotion_pt(wav)
            vals = (e.valence, e.energy_arousal, e.tension_arousal, e.anger,
                    e.fear, e.happiness, e.sadness, e.tenderness)
            @test all(isfinite, vals)
            # ragtime is a brisk, cheerful piece: happy and energetic
            @test e.happiness > e.sadness
            @test e.energy_arousal > 4
            @test all(-5 .< vals .< 12)
        else
            @info "emotion_pt e2e test skipped: $wav not found"
        end
    end
end
