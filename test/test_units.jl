# test_units.jl — self-contained unit tests for four core source files:
#
#   * src/SigFramework.jl : units / subunits / axes / positions / defaults /
#                           sig_options / SigData manipulation / channel
#                           selection / sigselectfile / sigsavel
#   * src/SigMore.jl      : chunklim, cepstrum, crosscor, simmatrix,
#                           convolve2, novelty
#   * src/Flux.jl         : flux options (dist / inc / median / halfwave)
#                           + flux_median
#   * src/SeqModel.jl     : the parameter model (Param / ParamVal /
#                           ParamStruct), paraminter / common / implies,
#                           and the event / sequence / syntagm model
#
# All tests are self-contained (synthetic signals, no reference data) and
# pin the MATLAB-compatible behaviour of the port, including quirks.

using Test
using Statistics
using Random
using FFTW

const M = Miningsuite

# local dot (top-level `dot`/`norm` are not in scope in this build)
_tu_dot(a, b) = sum(a .* b)

# Run `f` and check the error message contains `pattern`.
function _tu_throws_msg(f, pattern)
    try
        f()
        return false
    catch e
        return occursin(pattern, sprint(showerror, e))
    end
end

# NaN-aware element-wise equality (for NaN-padded outputs such as the
# TimeLag similarity view or the finite-K novelty curve).
function _tu_nan_same(a, b)
    length(a) == length(b) || return false
    for i in 1:length(a)
        x, y = a[i], b[i]
        isnan(x) != isnan(y) && return false
        !isnan(x) && x != y && return false
    end
    return true
end

# ---------------------------------------------------------------------------
# SigFramework.jl
# ---------------------------------------------------------------------------
function test_sigframework_units!()
    @testset "SigFramework (SigFramework.jl)" begin
        @testset "unit / subunit / axis / position" begin
            u = M.sig_unit("second", 0, 1/100)
            @test M.unit_generate(u, [1, 2, 3]) == [0.0, 0.01, 0.02]
            @test M.unit_find(u, 0.15) == 16.0
            uv = M.sig_unit("x", [0, 10], [1, 2])
            @test M.unit_generate(uv, [1, 2, 3]; segment = 2) == [20, 22, 24]
            uc = M.sig_unit("c", 0, 2, generator = (u, i, s) -> i .* 7)
            @test M.unit_generate(uc, [1, 2]) == [7, 14]
            uf = M.sig_unit("f", 0, 2, finder = (u, x) -> x .+ 5)
            @test M.unit_find(uf, [1, 2]) == [6, 7]

            su = M.sig_subunit("freq", "hz", v -> v / 12)
            @test M.subunit_convert(su, [12, 24]) == [1.0, 2.0]
            sup = M.sig_subunit("db", "amp", (v, p) -> v * p, parameter = 3.0)
            @test M.subunit_convert(sup, [1, 2]) == [3.0, 6.0]

            au = M.sig_unit("second", 0, 1/10)
            a = M.sig_axis("time", 0.0, unit = au)
            @test M.axis_index(a, 5) == [4.0]
            @test M.axis_index(a, [1, 3]) == [0.0, 2.0]
            @test M.axis_data(a, 5) ≈ [0.3]
            @test M.axis_data(a, 5, 2) == Float64[]
            @test M.axis_find(a, (value = 0.3, unit = "")) == [5]
            av = M.sig_axis("ch", [1.0, 2.0])
            @test M.axis_index(av, 3, 0, 2) == [4.0]   # segment 2
            asu = M.sig_subunit("time", "s", v -> v * 1000)
            a2 = M.sig_axis("time", 0.0, unit = au, subunit = asu)
            @test M.axis_data(a2, 5) ≈ [300.0]
            @test M.axis_find(a2, (value = 300.0, unit = "s");
                              unit = "s") == [3000002]

            p = M.sig_position(3)
            @test p.index == 3
        end

        @testset "defaults" begin
            M.sig_defaults()
            @test M.defaults_get("signal") == Dict("Mix" => 0, "Center" => 0)
            @test M.defaults_get("signal", "Mix") == 0
            M.defaults_set!("signal", "Mix", 1)
            @test M.defaults_get("signal", "Mix") == 1
            M.defaults_reset!()
            @test M.defaults_get("signal", "Mix") == 0
        end

        @testset "sig_options" begin
            spec = Dict(
                :frame  => Dict(:key => "Frame", :type => "Numeric",
                               :default => 0.1),
                :power  => Dict(:key => "Power", :type => "Boolean",
                               :default => 0),
                :name   => Dict(:key => "Name", :type => "String",
                               :default => "x"),
                :choice => Dict(:key => "Method", :type => "String",
                               :choice => ["A", "B"], :default => "A"),
                :min    => Dict(:key => ["Min", "Minimum"], :type => "Unit",
                               :unit => ["Hz", "s"], :defaultunit => "Hz",
                               :default => 100, :opposite => :max),
                :max    => Dict(:key => "Max", :type => "Unit",
                               :unit => ["Hz", "s"], :defaultunit => "Hz",
                               :default => 2000),
                :med    => Dict(:key => "Median", :type => "Numeric",
                               :number => 2, :default => [0.2 1.3]),
            )
            o, ex = M.sig_options(spec,
                                  ["in", "Frame", 0.2, "Power", 1,
                                   "Name", "y"], "test.op")
            @test o[:frame] == 0.2
            @test o[:power] == 1
            @test o[:name] == "y"
            @test o[:min] == (value = 100, unit = "Hz")
            @test o[:max] == (value = 2000, unit = "Hz")
            # `opposite` redirection: "Min 500 s" sets Max = 1/500 Hz
            o, _ = M.sig_options(spec, ["in", "MIN", 500, "s"], "test.op")
            @test o[:min] == (value = 100, unit = "Hz")
            @test o[:max] == (value = 0.002, unit = "Hz")
            # case-insensitive choice value
            o, _ = M.sig_options(spec, ["in", "Method", "b"], "test.op")
            @test o[:choice] == "b"
            # two-number Numeric
            o, _ = M.sig_options(spec, ["in", "Median", 0.1, 0.5], "test.op")
            @test o[:med] == [0.1, 0.5]
            # Boolean: bare flag on, "On" on, 0 off
            o, _ = M.sig_options(spec, ["in", "Power"], "test.op")
            @test o[:power] == 1
            o, _ = M.sig_options(spec, ["in", "Power", "On"], "test.op")
            @test o[:power] == 1
            o, _ = M.sig_options(spec, ["in", "Power", 0], "test.op")
            @test o[:power] == 0
            # bare String / Numeric parameters keep their defaults
            o, _ = M.sig_options(spec, ["in", "Name"], "test.op")
            @test o[:name] == "x"
            o, _ = M.sig_options(spec, ["in", "Frame"], "test.op")
            @test o[:frame] == 0.1
            # positional parameter (no competing key)
            specp = Dict(:pos => Dict(:position => 2, :type => "Numeric"),
                         :f2  => Dict(:key => "F2", :type => "Numeric",
                                      :default => 0))
            o, _ = M.sig_options(specp, ["in", 42, "F2", 7], "test.op")
            @test o[:pos] == 42
            @test o[:f2] == 7
            # errors
            @test _tu_throws_msg(
                () -> M.sig_options(spec, ["in", "Bogus"], "test.op"),
                "Unknown parameter 'Bogus'")
            @test _tu_throws_msg(
                () -> M.sig_options(spec, ["in", "Method", "C"], "test.op"),
                "Unknown parameter 'C'")
        end

        @testset "SigData" begin
            d = M.sig_data(reshape(1:24, 4, 6); dims = ["frame", "sample"])
            @test M.data_whichdim(d, "sample") == [2]
            @test M.data_whichdim(d, "frame") == [1]
            @test M.data_size(d, "sample") == [6]
            @test M.data_size(d, "nope") == [1]
            d2 = M.sig_data([1 2 3; 4 5 6; 7 8 9];
                            dims = ["freqband1", "freqband2", "freqband3"])
            @test M.data_whichdim(d2, "freqband") == [1, 2, 3]

            # rename / deframe / reframe
            dr = M.data_rename(d, "frame", "time")
            @test dr.dims == ["time", "sample"]
            @test M.data_deframe(dr).dims == ["time", "element"]
            dele = M.sig_data(reshape(1:12, 3, 4); dims = ["element", "sample"])
            drr = M.data_reframe(dele)
            @test drr.dims == ["sample", "frame"]
            @test M.data_deframe(drr).dims == ["element", "sample"]

            # extract
            de = M.data_extract(d, "sample" => 3)
            @test size(de.content) == (4,)
            @test de.content[1] == 9
            @test size(M.data_extract(d, "frame" => (2, 4)).content) == (3, 6)
            dd = M.sig_data(reshape(1:12, 3, 4); dims = ["frame", "sample"])
            ex = M.data_extract(dd, "sample" => 2:3)
            @test ex.content == [4 7; 5 8; 6 9]
            ex2 = M.data_extract(dd, "frame" => 2)
            @test ex2.content == [2, 5, 8, 11]

            # select (gather by position matrix)
            pos = M.sig_data([2 3 1; 3 1 2; 1 2 3]; dims = ["frame", "sample"])
            sel = M.data_select(dd, "sample", pos)
            @test size(sel.content) == (3, 1)
            @test vec(sel.content) == [4, 8, 3]
            @test sel.dims == ["frame", "sample"]

            # concat
            d1 = M.sig_data(reshape(1:12, 3, 4); dims = ["frame", "sample"])
            d2 = M.sig_data(reshape(100:111, 3, 4); dims = ["frame", "sample"])
            dc = M.data_concat(d1, d2, "sample")
            @test size(dc.content) == (3, 8)
            @test dc.content[:, 5] == d2.content[:, 1]
            # from=2: keep d1's first 2 samples, then d2's samples 3..end
            dc2 = M.data_concat(d1, d2, "sample"; from = 2)
            @test size(dc2.content) == (3, 4)
            @test dc2.content == [1 4 106 109; 2 5 107 110; 3 6 108 111]

            # sum / mean / center / hwr / max / flip
            ds = M.sig_data(reshape(1:12, 3, 4); dims = ["frame", "sample"])
            dsum = M.data_sum(ds, "sample")
            @test dsum.content == [22, 26, 30]
            @test dsum.dims == ["frame"]
            dsumf = M.data_sum(ds, "frame")
            @test dsumf.content == [6, 15, 24, 33]
            @test dsumf.dims == ["sample"]
            # adjacent=2: per-block sums, dim kept with size nc2 (MATLAB)
            dsum2 = M.data_sum(ds, "sample"; adjacent = 2)
            @test dsum2.content == [5 17; 7 19; 9 21]
            @test dsum2.dims == ["frame", "sample"]
            dsum3 = M.data_sum(M.sig_data(reshape(1:15, 3, 5);
                                          dims = ["frame", "sample"]),
                               "sample"; adjacent = 2)
            @test size(dsum3.content) == (3, 3)
            @test dsum3.content == [5 17 13; 7 19 14; 9 21 15]
            @test M.data_mean(ds, "sample").content == [5.5, 6.5, 7.5]
            @test M.data_center(ds, "sample").content ==
                [-4.5 -1.5 1.5 4.5; -4.5 -1.5 1.5 4.5; -4.5 -1.5 1.5 4.5]
            @test vec(M.data_hwr(M.sig_data([1.0 -2.0 3.0 -4.0])).content) ==
                [1.0, 0.0, 3.0, 0.0]
            @test M.data_max(ds, "sample").content == [10, 11, 12]
            @test M.data_max(ds, "frame").content == [3, 6, 9, 12]
            @test M.data_flip(ds, "sample").content ==
                [10 7 4 1; 11 8 5 2; 12 9 6 3]
            @test M.data_flip(ds, "frame").content ==
                [3 6 9 12; 2 5 8 11; 1 4 7 10]

            # median filter: content - offset*median along the named dim,
            # window radius `order`; integer content promotes to Float64
            dm = M.data_median(ds, "frame", 1, 1.0)
            @test dm.content ==
                [-0.5 -0.5 -0.5 -0.5; 0.0 0.0 0.0 0.0; 0.5 0.5 0.5 0.5]
            @test eltype(dm.content) == Float64

            # apply
            dap = M.data_apply(ds, sum, Any[]; dimfunc = ["frame"])
            @test dap.content == [22.0, 26.0, 30.0]
            @test dap.dims == ["frame"]
            @test M.data_apply(ds, sum, Any[]; dimfunc = ["sample"]).content ==
                [6.0, 15.0, 24.0, 33.0]
            @test M.data_apply(ds, mean, Any[]; dimfunc = ["frame"]).content ==
                [5.5, 6.5, 7.5]
        end

        @testset "channel / selectfile / savel" begin
            sr = 8000
            x = M.Signal(sin.(2pi * 220 * (0:7999) / sr), sr)
            cx, ch = M.sig_channel(x, 1)
            @test cx === x
            @test ch == Any[]
            @test _tu_throws_msg(() -> M.sig_channel(x, 2), "single channel")

            dd = M.sig_data(reshape(1:12, 3, 4); dims = ["channel", "sample"])
            cd, chd = M.sig_channel(dd, 2)
            @test cd.content == [2, 5, 8, 11]
            cd2, ch2 = M.sig_channel(dd, 2, keyword = "channel",
                                     channels = [1, 2, 3])
            @test ch2 == 2

            sx = M.sigselectfile(x, 1)
            @test sx === x
            @test _tu_throws_msg(() -> M.sigselectfile(x, 2),
                                 "single-file signal")
            dsig = M.Design("sig", "test", t -> t, [10.0, 20.0, 30.0])
            @test M.sigselectfile(dsig, 2).input == 20.0
            dsig1 = M.Design("sig", "test", t -> t, 5.0)
            @test M.sigselectfile(dsig1, 1).input == 5.0
            @test _tu_throws_msg(() -> M.sigselectfile(dsig1, 2),
                                 "single-file design")

            td = mktempdir()
            try
                p1 = joinpath(td, "sig.wav")
                M.sigsavel(x, Dict(); path = p1)
                @test isfile(p1) && filesize(p1) > 0
                ds1 = M.sig_data(1:100; dims = ["sample"])
                p2 = joinpath(td, "d.wav")
                M.sigsavel(ds1, Dict(); path = p2)
                @test isfile(p2)
                p3 = joinpath(td, "d.txt")
                M.sigsavel(dd, Dict(); path = p3)
                @test isfile(p3) && countlines(p3) == 3
            finally
                rm(td, force = true, recursive = true)
            end
        end
    end
end

# ---------------------------------------------------------------------------
# SigMore.jl
# ---------------------------------------------------------------------------
function test_sigmore_units!()
    @testset "SigMore (SigMore.jl)" begin
        @testset "chunklim" begin
            old = M.chunklim()
            @test M.chunklim(12345) == 12345
            @test M.chunklim() == 12345
            M.chunklim(old)   # restore
            @test M.chunklim() == old
            @test _tu_throws_msg(() -> M.chunklim("x"),
                                 "the argument should be a number")
        end

        sr = 8000
        N = 8000
        x = Signal(sin.(2pi * 440 * (0:N-1) / sr) .*
                   exp.(-0.0005 * (0:N-1)), sr)

        @testset "cepstrum" begin
            c = M.cepstrum(x)
            # reference: mirror the (real) spectrum to length 2L-1, FFT of
            # log|.|, extract the 0.2 ms .. 50 ms quefrency range
            S, _ = spectrum(x)
            L = length(S)
            x2 = [S[1:L-1]; reverse(S)]
            y = fft(log.(x2) .+ 1e-12)
            len = min(ceil(Int, 0.05 * sr), L - 1)
            st = max(1, ceil(Int, 0.0002 * sr) + 1)
            cref = abs.(y[st:len])
            @test length(c) == length(cref) == 398
            @test maximum(abs.(c .- cref)) < 1e-8
            # spectrum input must give the same result as the signal input
            @test M.cepstrum(S, sr) == c
            # complex cepstrum
            cm, cp = M.cepstrum(x; complex = true)
            @test length(cm) == length(cp)
            @test all(isfinite, cm) && all(isfinite, cp)
            # complex reference (windowed rfft mirror, same as MATLAB)
            M2 = M.numpow2(N)
            w = [0.54 - 0.46 * cos(2pi * k / (N - 1)) for k in 0:N-1]
            xp = zeros(M2); xp[1:N] = x.data .* w
            F = rfft(xp)
            Lc = length(F)
            nc = 2Lc - 1
            z2 = Vector{Complex{Float64}}(undef, nc)
            z2[1:Lc-1] = F[1:Lc-1]
            for i in 1:Lc
                z2[Lc - 1 + i] = conj(F[Lc - i + 1])
            end
            z2 .= log.(z2 .+ 1e-12)
            yc = fft(z2)
            lenc = min(ceil(Int, 0.05 * sr), floor(Int, length(yc) / 2))
            stc = max(1, ceil(Int, 0.0002 * sr) + 1)
            cmref = abs.(yc[stc:lenc])
            cpref = angle.(yc[stc:lenc])
            for i in 2:length(cpref)   # unwrap
                dph = cpref[i] - cpref[i-1]
                if dph > pi
                    cpref[i] -= 2pi
                elseif dph < -pi
                    cpref[i] += 2pi
                end
            end
            @test maximum(abs.(cm .- cmref)) < 1e-8
            @test maximum(abs.(cp .- cpref)) < 1e-8
            # complex=true on a real (spectrum) input errors
            @test _tu_throws_msg(() -> M.cepstrum(S, sr; complex = true),
                                 "complex=true requires a complex spectrum")
            # start clamp: `min >= max` (or a start beyond the usable
            # quefrency range) yields an empty result, as in MATLAB
            @test isempty(M.cepstrum(x; min = 0.01, max = 0.005))
            @test isempty(M.cepstrum(x; min = 0.5, max = 0.5))
            @test length(M.cepstrum(x; min = 0.5, max = 0.502)) == 16
            # `max` beyond the usable range is clamped to L-1
            @test length(M.cepstrum(x; max = 10.0)) == L - 1 - st + 1
            # Float32 input is promoted to Float64 (accuracy limited by the
            # f32 input rounding, not by the port)
            c32 = M.cepstrum(Signal(Float32.(x.data), sr))
            @test eltype(c32) == Float64
            @test maximum(abs.(c32 .- c)) < 1e-6 * maximum(abs.(c))
        end

        @testset "crosscor" begin
            xc, xl = M.crosscor(x)
            @test length(xc) == length(xl) == 4000
            @test xc[1] == 1.0          # lag 0 is normalised to 1
            @test xl[end] == 0.5        # half the signal length
            # naive mean-centred reference: xc[k] is data lag k-1
            d = x.data .- mean(x.data)
            nn = length(d)
            ref = Vector{Float64}(undef, nn)
            for tau in 0:nn-1
                s = 0.0
                for k in 1:nn-tau
                    s += d[k] * d[k+tau]
                end
                ref[tau+1] = s
            end
            L_ = min(length(xc), nn)
            @test maximum(abs.(xc[1:L_] .- ref[1:L_] ./ ref[1])) < 1e-8
            xc2, _ = M.crosscor(x; scale = :none)
            @test maximum(abs.(xc2[1:L_] .- ref[1:L_])) < 1e-6
            xh, _ = M.crosscor(x; hwr = true)
            @test minimum(xh) >= 0
            xmt, xlt = M.crosscor(x; maxt = 0.05)
            @test length(xmt) == 401
            @test isapprox(xlt[end], 0.050125; atol = 1e-9)
        end

        @testset "simmatrix" begin
            Random.seed!(1)
            V = rand(4, 6)
            # full cosine dissimilarity
            D = M.simmatrix(V; dissimilar = true)
            Dref = zeros(6, 6)
            for i in 1:6
                for j in i:6
                    ai, aj = V[:, i], V[:, j]
                    dij = 1 - _tu_dot(ai, aj) /
                          (sqrt(sum(abs2, ai)) * sqrt(sum(abs2, aj)))
                    Dref[i, j] = dij; Dref[j, i] = dij
                end
            end
            @test maximum(abs.(D .- Dref)) < 1e-12
            @test D[1, 1] == 0.0
            # default is oneminus similarity
            S1 = M.simmatrix(V)
            @test maximum(abs.(S1 .- (1 .- Dref))) < 1e-12
            # exponential similarity
            e1 = exp(-1.0)
            S2 = M.simmatrix(V; simf = "exponential")
            @test maximum(abs.(S2 .- ((exp.(.-Dref) .- e1) ./ (1 - e1)))) < 1e-12
            # arbitrary function similarity
            S3 = M.simmatrix(V; simf = d -> 2d)
            @test maximum(abs.(S3 .- 2 .* Dref)) < 1e-12

            # other metrics (full, dissimilar)
            for (mname, f) in [
                (:euclidean, (a, b) -> sqrt(sum(abs2, a .- b))),
                (:cityblock, (a, b) -> sum(abs.(a .- b))),
                (:chebychev, (a, b) -> maximum(abs.(a .- b))),
                (:correlation,
                 (a, b) -> 1 - _tu_dot(a .- mean(a), b .- mean(b)) /
                           (sqrt(sum(abs2, a .- mean(a))) *
                            sqrt(sum(abs2, b .- mean(b))))),
                (:hamming, (a, b) -> count(a .!= b) / length(a)),
                (:jaccard,
                 (a, b) -> let num = 0; den = 0
                     for i in 1:length(a)
                         if a[i] != 0 || b[i] != 0
                             a[i] != b[i] && (num += 1); den += 1
                         end
                     end
                     den == 0 ? NaN : num / den
                 end),
            ]
                Dm = M.simmatrix(V; distance = mname, dissimilar = true)
                Dr = zeros(6, 6)
                for i in 1:6
                    for j in (i+1):6
                        Dr[i, j] = f(V[:, i], V[:, j]); Dr[j, i] = Dr[i, j]
                    end
                end
                @test maximum(abs.(Dm .- Dr)) < 1e-12
            end
            # Jaccard is a *mismatch* count over the union support (MATLAB
            # `pdist2` `jac`), not `1 - dot/union` — distinguishable on
            # non-binary frames.
            Vn = [2 1 0;
                  1 0 0;
                  0 0 0;
                  1 1 1]
            Dn = M.simmatrix(Vn; distance = :jaccard, dissimilar = true)
            # f1=[2,1,0,1], f2=[1,0,0,1], f3=[0,0,0,1]:
            # (1,2): support {1,2,4}, mismatches at 1,2 -> 2/3
            # (1,3): support {1,2,4}, mismatches at 1,2 -> 2/3
            # (2,3): support {1,4}, mismatch at 1       -> 1/2
            @test isapprox(Dn[1, 2], 2 / 3; atol = 1e-15)
            @test isapprox(Dn[1, 3], 2 / 3; atol = 1e-15)
            @test Dn[2, 3] == 0.5
            # spearman (rank correlation)
            function _tu_rankavg(a)
                n = length(a); o = sortperm(a); r = zeros(n); i = 1
                while i <= n
                    j = i
                    while j < n && a[o[j+1]] == a[o[i]]
                        j += 1
                    end
                    avg = (i + j) / 2
                    for k in i:j
                        r[o[k]] = avg
                    end
                    i = j + 1
                end
                return r
            end
            Ds = M.simmatrix(V; distance = :spearman, dissimilar = true)
            Dr2 = zeros(6, 6)
            for i in 1:6
                for j in i:6
                    ra, rb = _tu_rankavg(V[:, i]), _tu_rankavg(V[:, j])
                    Dr2[i, j] = 1 - _tu_dot(ra .- mean(ra), rb .- mean(rb)) /
                                (sqrt(sum(abs2, ra .- mean(ra))) *
                                 sqrt(sum(abs2, rb .- mean(rb))))
                    Dr2[j, i] = Dr2[i, j]
                end
            end
            @test maximum(abs.(Ds .- Dr2)) < 1e-12
            # errors
            @test _tu_throws_msg(() -> M.simmatrix(V; distance = :bogus),
                                 "unknown distance")
            @test _tu_throws_msg(() -> M.simmatrix(V; simf = "bogus"),
                                 "unknown Similarity function")

            # finite-K banded (hann window on the band)
            Kv = 5
            Db = M.simmatrix(V; K = Kv, dissimilar = true)
            lK = 2 * floor(Int, Kv / 2) + 1
            hK2 = div(lK - 1, 2) + 1
            win = [0.5 - 0.5 * cos(2pi * (hK2 + k - 1) / (lK + 1))
                   for k in 1:hK2]
            Dbref = zeros(6, 6)
            for i in 1:6
                for k in 1:min(hK2, 6 - i + 1)
                    j = i + k - 1
                    dij = 1 - _tu_dot(V[:, i], V[:, j]) /
                          (sqrt(sum(abs2, V[:, i])) * sqrt(sum(abs2, V[:, j])))
                    Dbref[i, j] = dij * win[k]
                    Dbref[j, i] = dij * win[k]
                end
            end
            @test size(Db) == (6, 6)
            @test maximum(abs.(Db .- Dbref)) < 1e-12

            # half: upper triangle only
            Dh = M.simmatrix(V; half = true)
            Drefh = copy(Dref)
            for i in 1:6
                for r in (i+1):6
                    Drefh[r, i] = 0
                end
            end
            @test maximum(abs.(Dh .- (1 .- Drefh))) < 1e-12

            # timelag view: lags stacked above/below the diagonal. The last
            # column's lag-0 entry is never written (MATLAB `continue` quirk)
            # and stays NaN.
            Dt = M.simmatrix(V; view = :timelag, dissimilar = true)
            @test size(Dt) == (11, 6)
            hKt = div(2 * 6 - 2, 2) + 1
            for i in 1:6
                for j in i:6
                    dij = 1 - _tu_dot(V[:, i], V[:, j]) /
                          (sqrt(sum(abs2, V[:, i])) * sqrt(sum(abs2, V[:, j])))
                    if i == 6 && j == 6
                        @test isnan(Dt[hKt, 6])
                    else
                        @test isapprox(Dt[hKt + (j - i), j], dij; atol = 1e-12)
                    end
                    if j > i
                        @test isapprox(Dt[hKt - (j - i), i], dij; atol = 1e-12)
                    end
                end
            end
            Dth = M.simmatrix(V; view = :timelag, half = true,
                              dissimilar = true)
            @test size(Dth) == (6, 6)

            # K edge cases. The finite-K Standard path is the port's own
            # (MATLAB's is dead code with an undefined `g`), so these pin
            # the port behaviour.
            # K = 1: lK = 1, the band holds only the diagonal; the
            # all-zero distance matrix maps to simf(0) = 1 everywhere.
            @test all(M.simmatrix(V; K = 1) .== 1.0)
            T1 = M.simmatrix(V; K = 1, view = :timelag)
            @test size(T1) == (1, 6) && all(isnan, T1)
            # K truncation: K = 2 and K = 3 both give lK = 2*floor(K/2)+1 = 3
            @test M.simmatrix(V; K = 2) == M.simmatrix(V; K = 3)
            # zero-norm frame: NaN distances to/from it, self-distance 0
            Vz = copy(V); Vz[:, 2] .= 0
            Dz = M.simmatrix(Vz; dissimilar = true)
            for i in 1:6
                if i != 2
                    @test isnan(Dz[i, 2]) && isnan(Dz[2, i])
                end
            end
            @test Dz[2, 2] == 0.0
            local offok = true
            for i in 1:6
                for j in 1:6
                    if i != 2 && j != 2 && !isfinite(Dz[i, j])
                        offok = false
                    end
                end
            end
            @test offok
            # input type promotion: integer / Float32 → Float64, exact
            Vi = Matrix{Int64}(round.(V .* 1000))
            @test M.simmatrix(Vi) == M.simmatrix(Float64.(Vi))
            Vf = Float32.(V)
            @test M.simmatrix(Vf) == M.simmatrix(Float64.(Vf))
        end

        @testset "convolve2" begin
            Random.seed!(2)
            A = rand(4, 5)
            B = rand(3, 3)
            # Reference: direct 2-D convolution (== MATLAB conv2(A,B,'full'))
            function _tu_conv2_full(A, B)
                m, n = size(A); p, q = size(B)
                C = zeros(m + p - 1, n + q - 1)
                for i in 1:m
                    for j in 1:n
                        for a in 1:p
                            for b in 1:q
                                C[i + a - 1, j + b - 1] += A[i, j] * B[a, b]
                            end
                        end
                    end
                end
                return C
            end
            Cref = _tu_conv2_full(A, B)
            Cfull = M.convolve2(A, B; shape = :full)
            @test size(Cfull) == (6, 7)
            @test maximum(abs.(Cfull .- Cref)) < 1e-12
            # default "same": MATLAB crops at offset `size(B, d) ÷ 2 + 1`
            Csame = M.convolve2(A, B)
            r0 = 3 ÷ 2 + 1; c0 = 3 ÷ 2 + 1
            @test size(Csame) == (4, 5)
            @test maximum(abs.(Csame .- Cref[r0:r0+3, c0:c0+4])) < 1e-12
            # even kernel: the crop offset is `size(B, d) ÷ 2 + 1`, not
            # `(size(B, d) - 1) ÷ 2 + 1` (which differs for even sizes)
            Be = rand(4, 2)
            Ceref = _tu_conv2_full(A, Be)
            Ces = M.convolve2(A, Be)
            re0 = 4 ÷ 2 + 1; ce0 = 2 ÷ 2 + 1
            @test size(Ces) == (4, 5)
            @test maximum(abs.(Ces .- Ceref[re0:re0+3, ce0:ce0+4])) < 1e-12
            # a 1-D unit kernel is the identity
            @test M.convolve2(A, [1.0]) == A
            @test _tu_throws_msg(() -> M.convolve2(A, B; shape = :bogus),
                                 "unknown shape")
        end

        @testset "novelty" begin
            nv = M.novelty(x)
            @test length(nv) == 20
            @test all(isfinite, nv)
            @test minimum(nv) == 0.0
            # a pure decaying sine carries no background surprise
            @test maximum(nv) < 1e-12
            @test nv[1] == 0 && nv[2] == 0   # no past frames yet
            # `normal` is a no-op, as in MATLAB (the `after` routine is
            # empty); verified against the R2026a probe on chord.
            @test all(M.novelty(x; normal = false) .== nv)
            # finite K (the `algo_K` checkerboard-gauss path): NaN outside
            # the active region; verified against the R2026a probe on chord.
            nv3 = M.novelty(x; K = 10)
            @test length(nv3) == 20
            @test findall(isnan, nv3) == [1, 2, 19, 20]
            @test all(isfinite, nv3[3:18])
            @test isapprox(nv3[3], -0.026196258637313924; atol = 1e-12)
            @test isapprox(nv3[16], 0.12614321829412783; atol = 1e-12)
            @test isapprox(nv3[18], -0.1334913489271683; atol = 1e-12)
            # finite K forces half=false and the TimeLag view (MATLAB init)
            nv5 = M.novelty(x; K = 10, view = :timelag, half = false)
            @test _tu_nan_same(nv3, nv5)
            # other distances
            nv4 = M.novelty(x; distance = :euclidean)
            @test length(nv4) == 20 && all(isfinite, nv4)
            @test isapprox(maximum(nv4), 0.5271672271256117; atol = 1e-12)
        end
    end
end

# ---------------------------------------------------------------------------
# Flux.jl
# ---------------------------------------------------------------------------
function test_flux_units!()
    @testset "Flux (Flux.jl)" begin
        sr = 8000
        N = 8000
        t = (0:N-1) / sr
        d = sin.(2pi * 220 * t)
        d[N÷4:(N÷4+100)] .+= 0.8
        d[N÷2:(N÷2+50)] .+= 0.5
        x = Signal(d, sr)

        fsize, fhop = 0.05, 0.5
        S, _ = M.stft(x; fsize = fsize, fhop = fhop)
        nbin, nf = size(S)
        @test (nbin, nf) == (257, 39)

        # default euclidean flux (BLAS norm trick: ~1e-6 cancellation bound)
        v, tt = M.flux(x)
        vref = [sqrt(sum(abs2, S[:, i+1] .- S[:, i])) for i in 1:nf-1]
        @test length(v) == nf - 1
        @test maximum(abs.(v .- vref)) < 1e-5
        # time axis: first flux sample at fsize/2 + hop, spaced by 1/frate
        frate = sr / fhop / (fsize * sr)
        @test isapprox(frate, 40.0)
        s0 = (fsize / 2 + fhop * fsize) * frate
        @test maximum(abs.(tt .- ((0:nf-2) .+ s0) / frate)) < 1e-12

        # city-block distance
        vc, _ = M.flux(x; dist = :city)
        vcref = [sum(abs.(S[:, i+1] .- S[:, i])) for i in 1:nf-1]
        @test maximum(abs.(vc .- vcref)) < 1e-12

        # inc: positive part only
        vi, _ = M.flux(x; inc = true)
        viref = [sqrt(sum(abs2, max.(S[:, i+1] .- S[:, i], 0.0)))
                 for i in 1:nf-1]
        @test maximum(abs.(vi .- viref)) < 1e-12

        # inc + city
        vci, _ = M.flux(x; inc = true, dist = :city)
        vciref = [sum(max.(S[:, i+1] .- S[:, i], 0.0)) for i in 1:nf-1]
        @test maximum(abs.(vci .- vciref)) < 1e-12

        # median (window radius round(w*frate), scale s) then halfwave
        w, sc = 0.2, 1.3
        vm, tm = M.flux(x; median = (w, sc))
        lr = Int(round(w * frate))
        @test lr == 8
        vmedref = [vref[i] - sc *
                   Statistics.median(vref[max(1, i-lr):min(nf-1, i+lr)])
                  for i in 1:nf-1]
        @test maximum(abs.(vm .- vmedref)) < 1e-5
        @test tm == tt
        vh, _ = M.flux(x; median = (w, sc), halfwave = true)
        @test all(vh .>= 0)
        @test maximum(abs.(vh .- max.(vmedref, 0.0))) < 1e-5
        vh2, _ = M.flux(x; halfwave = true)
        @test maximum(abs.(vh2 .- max.(vref, 0.0))) < 1e-5

        # non-default framing
        v2, t2 = M.flux(x; fsize = 0.1, fhop = 0.25)
        S2, _ = M.stft(x; fsize = 0.1, fhop = 0.25)
        n2, nf2 = size(S2)
        v2ref = [sqrt(sum(abs2, S2[:, i+1] .- S2[:, i])) for i in 1:nf2-1]
        @test maximum(abs.(v2 .- v2ref)) < 1e-5
        frate2 = sr / 0.25 / (0.1 * sr)
        s02 = (0.1 / 2 + 0.25 * 0.1) * frate2
        @test t2[1] ≈ (0 + s02) / frate2
        @test t2[end] ≈ (nf2 - 2 + s02) / frate2

        # Median window gate: the subtraction only happens when the window
        # width is non-zero (MATLAB `if option.median(1)`), so a bare scale
        # factor is a no-op, and scale 0 with a real window is a no-op.
        v0, t0 = M.flux(x; median = (0.0, 1.3))
        @test all(v0 .== v)
        @test all(t0 .== tt)
        v00, _ = M.flux(x; median = (0.2, 0.0))
        @test all(v00 .== v)
        # Median window radius rounding: lr = round(w * frate), frate = 40
        for (w, lr) in [(0.21, 8), (0.175, 7), (0.125, 5)]
            vj, _ = M.flux(x; median = (w, 1.0))
            vr = [vref[i] -
                  Statistics.median(vref[max(1, i-lr):min(nf-1, i+lr)])
                  for i in 1:nf-1]
            @test maximum(abs.(vj .- vr)) < 1e-4
        end
        # halfwave without a median: distances are non-negative, so it is a
        # bit-exact no-op (pins that halfwave clips, it does not recompute)
        @test all(vh2 .== v)

        # flux_median directly
        yv = [1.0, 2.0, 100.0, 2.0, 1.0]
        y = M.flux_median(yv, 1, 1.0)
        @test y == [-0.5, 0.0, 98.0, 0.0, -0.5]
        @test M.flux_median(yv, 0, 2.0) == yv .- 2 .* yv
        @test _tu_throws_msg(() -> M.flux_median(yv, -1, 1.0),
                             "window radius")
        # window wider than the curve: a single (constant) median
        @test M.flux_median(yv, 10, 1.0) == yv .- Statistics.median(yv)
        # even window length: median = mean of the two middle values
        @test M.flux_median([1.0, 2.0, 3.0, 4.0], 1, 1.0) ==
              [-0.5, 0.0, 0.0, 0.5]
        # scale 0 is the identity; lr = 0 subtracts the sample itself
        @test M.flux_median(yv, 1, 0.0) == yv
        @test M.flux_median(yv, 0, 1.0) == zeros(5)
    end
end

# ---------------------------------------------------------------------------
# SeqModel.jl
# ---------------------------------------------------------------------------
function test_seqmodel_units!()
    @testset "SeqModel (SeqModel.jl)" begin
        @testset "param model" begin
            p = M.Param("onset")
            @test p.name == "onset" && p isa M.SeqParam
            pt = M.ParamType("freq")
            @test pt.name == "freq"
            pg = M.ParamGeneral("double", x -> 2x)
            @test pg.name == "double" && pg.func(3) == 6 && pg isa M.ParamType
            pi_ = M.ParamInter("diff", (a, b) -> a - b)
            @test pi_.name == "diff" && pi_.func(5, 3) == 2
            pif = M.ParamInter("diff2", (a, b) -> a - b; fields = ["x", "y"])
            @test pif.fields == Any[["x", "y"]]

            # general parameters
            freq = M.ParamType("freq")
            freq.general = [M.ParamGeneral("octave", x -> floor(log2(x/440)) + 4)]
            pv1 = M.ParamVal(freq, 440.0)
            g = M.general(pv1)
            @test [(x.name, x.value) for x in g] == [("octave", 4.0)]
            @test M.nogeneral(pv1) == false
            pv0 = M.ParamVal(freq, missing)
            @test M.general(pv0) == Any[]
            @test M.nogeneral(pv0) == true

            # inter parameters
            ons = M.ParamType("onset")
            ons.inter = [M.ParamInter("diff", (a, b) -> a - b)]
            a = M.ParamVal(ons, 1.0)
            b = M.ParamVal(ons, 2.5)
            c = M.paraminter(a, b)
            @test c.value == 2.5
            @test c.name == "onset"
            @test c.inter isa M.ParamVal && c.inter.value == 1.5
            @test a.inter === missing          # source untouched
            # a type without an inter function: the inter block is skipped
            # and a copy of p2 is returned (MATLAB: no error in this case)
            nofn = M.ParamType("plain")
            pno = M.paraminter(M.ParamVal(nofn, 1.0), M.ParamVal(nofn, 2.0))
            @test pno.value == 2.0
            @test pno.name == "plain"
            @test pno.inter === missing
            # a type whose inter entry carries no func: error
            badint = M.ParamType("badint")
            badint.inter = [M.ParamType("nofunc")]
            @test _tu_throws_msg(() -> M.paraminter(M.ParamVal(badint, 1.0),
                                                    M.ParamVal(badint, 2.0)),
                                 "no inter function")

            # common
            cm = M.common(a, b)
            @test cm.value === missing          # 1.0 vs 2.5: no common value
            a2 = M.ParamVal(ons, 1.01)
            @test M.common(a, a2).value == 1.0  # within the 0.02 tolerance
            dia = M.ParamType("dia")
            d1 = M.ParamVal(dia, Dict("letter" => 1, "accident" => 0,
                                      "octave" => 4))
            d2 = M.ParamVal(dia, Dict("letter" => 1, "accident" => 1,
                                      "octave" => 4))
            # NOTE: `==` on a Dict holding `missing` values propagates
            # `missing` (non-Boolean) on Julia >= 1.11, so compare by key.
            cv = M.common(d1, d2).value
            @test length(cv) == 3
            @test cv["letter"] == 1
            @test cv["octave"] == 4
            @test cv["accident"] === missing

            # implies / implies_fast
            @test M.implies(a, b) == false
            @test M.implies(a, a2) == true
            @test M.implies_fast(a, b) == false
            @test M.implies_fast(a, a2) == true
            ok2, prm = M.implies(a, b; nargout = 2)
            @test ok2 == false
            @test prm.value === missing
            # inter comparison (each inter value compared with the tolerance)
            oi1 = M.ParamVal(ons, 1.0)
            oi1.inter = M.ParamVal(M.ParamType("inter"), 0.5)
            oi2 = M.ParamVal(ons, 1.01)
            oi2.inter = M.ParamVal(M.ParamType("inter"), 0.5)
            @test M.implies(oi1, oi2) == true
            oi3 = M.ParamVal(ons, 1.01)
            oi3.inter = M.ParamVal(M.ParamType("inter"), 0.9)
            @test M.implies(oi1, oi3) == false
            oi4 = M.ParamVal(ons, 2.0)
            @test M.implies(oi1, oi4) == false   # value gap too large

            # isequal / isdefined
            @test M.isequal_pv(a, b) == false
            @test M.isequal_pv(a, a2) == true
            @test M.isequal_pv(d1, d2) == false
            @test M.isdefined(pv1) == true
            @test M.isvaldefined(pv0) == false
            @test M.isinterdefined(a) == false
            @test M.isdefined(M.ParamVal(M.ParamType("channel"), 1)) == false
        end

        @testset "ParamStruct" begin
            ons2 = M.ParamType("onset")
            ons2.inter = [M.ParamInter("diff", (x, y) -> x - y)]
            ps = M.ParamStruct("audio", ["onset", "offset"], true,
                               (i, o) -> (i == 1 || i == 2))
            M.setfield!(ps, "onset", ons2)
            M.setfield!(ps, "offset", M.ParamType("offset"))
            @test ps.names == ["onset", "offset"]
            @test length(ps.fields) == 2
            @test M.getfield(ps, "onset").name == "onset"
            @test M.getfield(ps, "nope") === missing
            tv = M.type2val(ps)
            @test tv.names == ["onset", "offset"]
            @test all(f -> f === missing, tv.fields)
            # non-cell struct: first field becomes a ParamVal with value 0
            psnc = M.ParamStruct("nc", ["a"], false)
            M.setfield!(psnc, "a", M.ParamType("a"))
            tv2 = M.type2val(psnc)
            @test tv2.fields[1].name == "a"
            @test tv2.fields[1].value == 0
            # setfield! appends beyond the current fields
            ps3 = M.ParamStruct("t", ["x"], true)
            M.setfield!(ps3, "x", 1)
            @test ps3.fields == [1]
            # tabulize
            @test M.tabulize(M.ParamVal(ons2, 123.0)) == [123.0]
            dia = M.ParamType("dia")
            d3 = M.ParamVal(dia, Dict("letter" => 1, "accident" => 0,
                                      "octave" => 4))
            @test M.tabulize(d3) == [4.0, 1.0, 0.0]

            # struct-level paraminter / common / implies
            pa = M.ParamStruct("s", ["onset", "offset"], true, (i, o) -> true)
            M.setfield!(pa, "onset", M.ParamVal(ons2, 1.0))
            M.setfield!(pa, "offset", M.ParamVal(M.ParamType("offset"), 2.0))
            pb = M.ParamStruct("s", ["onset", "offset"], true, (i, o) -> true)
            M.setfield!(pb, "onset", M.ParamVal(ons2, 2.0))
            M.setfield!(pb, "offset", M.ParamVal(M.ParamType("offset"), 2.0))
            pi_2 = M.paraminter(pa, pb)
            @test pi_2.fields[1].value == 2.0
            @test pi_2.fields[1].inter isa M.ParamVal &&
                  pi_2.fields[1].inter.value == 1.0
            cc = M.common(pa, pb)
            @test cc.fields[1].value === missing
            @test cc.fields[2].value == 2.0
            imp, prmp = M.implies(pa, pb; nargout = 2)
            @test imp == false
        end

        @testset "events / sequence / syntagm" begin
            ons2 = M.ParamType("onset")
            ons2.inter = [M.ParamInter("diff", (x, y) -> x - y)]
            seq = M.SeqSequence()
            e1 = M.SeqEvent(seq, M.ParamVal(ons2, 1.0))
            e2 = M.SeqEvent(seq, M.ParamVal(ons2, 2.0), e1)
            @test length(seq.content) == 2
            @test e2.previous === e1
            @test e1.next === e2
            # extend: insert an event between prefix and suffix
            sfx = M.SeqEvent(seq, M.ParamVal(ons2, 3.0))
            ex = M.extend(e1, sfx, M.ParamVal(ons2, 2.5))
            @test ex.extends === e1
            @test length(e1.extension) == 1
            # syntagm
            sg = M.SeqSyntagm(e1, e2)
            @test length(e1.from) >= 1
            @test length(e2.to) >= 1
            sp = M.syntagm_parameter(sg)
            @test sp.value == 2.0
            @test sp.inter isa M.ParamVal && sp.inter.value == 1.0
            # sequence with files
            seq2 = M.SeqSequence()
            seq2.files = ["a.wav"]
            M.SeqEvent(seq2, M.ParamVal(ons2, 1.0))
            @test length(seq2.content) == 1
            @test length(seq2.content[1]) == 1
        end
    end
end
