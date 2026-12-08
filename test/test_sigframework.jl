# test_sigframework.jl — deeper unit tests for src/SigFramework.jl
#
# Complements test_sigframework_units! (test_units.jl), which covers the
# value classes (unit / subunit / axis / position), defaults, the basic
# sig_options parsing and the basic SigData operators, with the branches it
# leaves uncovered:
#
#   * sig_operate : the operator dispatcher — every input branch
#                   (Signal / Design / string / SeqSequence / fallback,
#                   single-element vector unwrap, phy design eval,
#                   sig_recent bookkeeping)
#   * sig_options : the frame flag (fsize / fhop), extract (key / choice /
#                   position) and the remaining SYNTAX ERROR branches
#   * axis_find / axis_index : vector values, subunit reversal,
#                   sd2 stepping, vector starts / segments
#   * data_apply  : identity and array-valued results, "self",
#                   dimension-name and SigData argin entries,
#                   maxdimfunc = 0 / 1, virtual dimensions, single-slice
#                   scalars, layers == 2, cell-like and empty content
#   * data_whichdim : numeric ordering of numbered dimension names
#   * sig_sync  : audio / data parsing, design inputs, channel_ids,
#                 plotdelays, skipped plain Data
#   * defaults  : the Sequence class
#
# All tests are self-contained (synthetic signals, no reference data) and
# pin the MATLAB-compatible behaviour of the port, including quirks.

using Test

const MSF = Miningsuite

# Run `f` and check the error message contains `pattern`.
function _sf_throws_msg(f, pattern)
    try
        f()
        return false
    catch e
        return occursin(pattern, sprint(showerror, e))
    end
end

function test_sigframework_full!()
    @testset "SigFramework full (SigFramework.jl)" begin

        @testset "sig_operate dispatcher" begin
            sr = 8000
            x = MSF.Signal(sin.(2pi * 440 * (0:sr - 1) / sr), sr)
            spec = Dict(:shift => Dict(:key => "Shift", :type => "Numeric",
                                       :default => 0.0))
            init_id = (a, o) -> (a, "sig.Signal")
            main_shift = (a, o) -> MSF.Signal(a.data .+ o[:shift], a.sr)
            after_x2 = (y, o) -> MSF.Signal(y.data .* 2.0, y.sr)

            # Signal input: run immediately and record sig_recent
            out = MSF.sig_operate("sig", "testop", spec, init_id,
                                  main_shift, after_x2,
                                  [x, "Shift", 5.0])
            @test out isa MSF.Signal
            @test out.data ≈ (x.data .+ 5.0) .* 2.0
            @test MSF.sig_recent().name == "testop"
            @test MSF.sig_recent().input === x

            # single-element vector input is unwrapped (MATLAB arg{1})
            received = Ref{Any}(nothing)
            init_rec = (a, o) -> (received[] = a; (a, "sig.Signal"))
            out2 = MSF.sig_operate("sig", "testop", spec, init_rec,
                                   main_shift, after_x2,
                                   [[x], "Shift", 5.0])
            @test received[] === x
            @test out2.data ≈ out.data

            # Design input: compose a lazy design (evaluated on demand)
            init_d = (a, o) ->
                (MSF.Design("sig", "inner",
                            (s) -> [MSF.Signal(s.data .* 3.0, s.sr)], a),
                 "t")
            main_ev = (a, o) -> begin
                s = MSF.isdesign(a) ? first(MSF.evaluate(a)) : a
                MSF.Signal(s.data .+ 1.0, s.sr)
            end
            res = MSF.sig_operate("sig", "testop", spec, init_d, main_ev,
                                  after_x2, [x])
            @test res isa MSF.Design
            @test res.name == "testop"
            @test res.package == "sig"
            @test res.input isa MSF.Design
            @test res.input.name == "inner"
            @test MSF.evaluate(res).data ≈ (x.data .* 3.0 .+ 1.0) .* 2.0

            # string input: a lazy sig.signal design (file is not read)
            MSF.defaults_set!("signal", "Mix", 1)
            ress = MSF.sig_operate("sig", "testop", spec, init_id,
                                   main_ev, after_x2, ["dummy.wav"])
            @test ress isa MSF.Design
            @test ress.input isa MSF.Design
            @test ress.input.name == "signal"
            @test ress.input.package == "sig"
            @test ress.input.input == "dummy.wav"
            @test ress.input.options == [Pair(:mix, 1)]
            MSF.defaults_reset!()

            # SeqSequence input: run immediately on the sequence
            seq = MSF.SeqSequence([1, 2, 3])
            resq = MSF.sig_operate("mus", "testop", Dict(),
                                   (a, o) -> (a, "seq"),
                                   (a, o) -> length(a.content),
                                   (v, o) -> v + 1,
                                   [seq])
            @test resq == 4

            # phy design input: evaluated eagerly (first output), then run
            init_p = (a, o) ->
                (MSF.Design("phy", "phyop",
                            (a) -> [MSF.Signal(a.data .- 100.0, a.sr)], a),
                 "t")
            outp = MSF.sig_operate("sig", "testop", spec, init_p,
                                   main_shift, after_x2, [x])
            @test outp.data ≈ (x.data .- 100.0) .* 2.0

            # fallback: other inputs are returned as the arglist
            outx = MSF.sig_operate("sig", "testop", Dict(),
                                   (a, o) -> (42, "t"),
                                   main_shift, after_x2, [x])
            @test outx == [42]
        end

        @testset "sig_options (frame flag / extract / errors)" begin
            # fsize / fhop unit keys set the frame flag
            spec = Dict(:fsize => Dict(:key => "fsize", :type => "Unit",
                                       :unit => ["second", "sample"],
                                       :defaultunit => "second",
                                       :default => 0.05))
            o, _ = MSF.sig_options(spec, ["in", "fsize", 0.1], "t.op")
            @test o[:fsize] == (value = 0.1, unit = "second")
            @test o[:frame] == 1

            # extract via key
            o, ex = MSF.sig_options(
                Dict(:extract => Dict(:key => "extract", :type => "Numeric",
                                      :default => 0)),
                ["in", "extract", 5], "t.op")
            @test o[:extract] == 5
            @test ex == 5

            # extract via choice value
            o, ex = MSF.sig_options(Dict(:extract =>
                                         Dict(:choice => ["e1", "e2"])),
                                    ["in", "e1"], "t.op")
            @test o[:extract] == "e1"
            @test ex == "e1"

            # extract via position
            o, ex = MSF.sig_options(Dict(:extract => Dict(:position => 2)),
                                    ["in", "val"], "t.op")
            @test o[:extract] == "val"
            @test ex == "val"

            # remaining SYNTAX ERROR branches
            @test _sf_throws_msg(
                () -> MSF.sig_options(Dict(:name =>
                                           Dict(:key => "Name",
                                                :type => "String")),
                                      ["in", "Name"], "t.op"),
                "A string should follow the key 'Name'")
            @test _sf_throws_msg(
                () -> MSF.sig_options(Dict(:n =>
                                           Dict(:key => "N",
                                                :type => "Numeric")),
                                      ["in", "N"], "t.op"),
                "An integer should follow the key 'N'")
            @test _sf_throws_msg(
                () -> MSF.sig_options(
                    Dict(:m => Dict(:key => "M", :type => "Numeric",
                                    :number => 2)),
                    ["in", "M", 1], "t.op"),
                "Two integers should follow the key 'M'")
            @test _sf_throws_msg(
                () -> MSF.sig_options(Dict(:d => Dict(:key => "D")),
                                      ["in", "D"], "t.op"),
                "Data should follow the key 'D'")
        end

        @testset "axis_find / axis_index (vectors, subunits, steps)" begin
            au = MSF.sig_unit("second", 0, 1 / 10)
            a = MSF.sig_axis("time", 0.0, unit = au)

            # vector of values
            @test MSF.axis_find(a, (value = [0.1, 0.3], unit = "")) ==
                [3, 5]
            # non-integer start
            @test MSF.axis_find(MSF.sig_axis("time", 1.0, unit = au),
                                (value = 0.3, unit = "")) == [4]
            # a non-integer result is an InexactError (int conversion)
            @test_throws InexactError MSF.axis_find(MSF.sig_axis("time", 0.5, unit = au), (value = 0.5, unit = ""))

            # subunit conversion reverses vector values (MATLAB quirk)
            asu = MSF.sig_subunit("time", "s", v -> v * 1000)
            a2 = MSF.sig_axis("time", 0.0, unit = au, subunit = asu)
            @test MSF.axis_find(a2, (value = [100.0, 300.0], unit = "s");
                                unit = "s") == [3000002, 1000002]

            # sd2 stepping (MATLAB `sd:sd2` colon)
            @test MSF.axis_index(a, 1, 5) == [0.0, 1.0, 2.0, 3.0, 4.0]
            # an explicit multi-element sd is NOT re-stepped
            @test MSF.axis_index(a, [1, 3, 5], 2) == [0.0, 2.0, 4.0]
            # vector start: pick the requested segment
            av3 = MSF.sig_axis("ch", [1.0, 2.0, 3.0])
            @test MSF.axis_index(av3, 3, 0, 3) == [5.0]
        end

        @testset "data_apply (advanced)" begin
            ds = MSF.sig_data(reshape(1:12, 3, 4);
                              dims = ["frame", "sample"])

            # identity over both dims: content unchanged
            r = MSF.data_apply(ds, x -> x, Any[];
                               dimfunc = ["frame", "sample"])
            @test r.content == ds.content
            @test r.dims == ["frame", "sample"]

            # array-valued results are collected into a vector
            r = MSF.data_apply(ds, x -> [x, x], Any[];
                               dimfunc = ["frame", "sample"])
            @test length(r.content) == 12
            @test r.content[1] == [1, 1]
            @test r.content[12] == [12, 12]
            @test r.dims == ["frame", "sample"]

            # "self": func receives only the mapped argin entries (the
            # slice itself is not prepended)
            r = MSF.data_apply(ds, s -> 2s, ["self"];
                               dimfunc = ["frame", "sample"])
            @test r.content == 2 * ds.content

            # a dimension-name argin entry is replaced by the slice index
            r = MSF.data_apply(ds, (sl, f) -> sum(sl) * f, ["frame"];
                               dimfunc = ["frame"])
            @test r.content == [22.0, 52.0, 90.0]
            @test r.dims == ["frame"]

            # a SigData argin entry passes its content
            posd = MSF.sig_data([10.0, 20.0]; dims = ["sample"])
            r = MSF.data_apply(ds, (sl, p) -> sum(sl) * length(p), [posd];
                               dimfunc = ["frame"])
            @test r.content == [44.0, 52.0, 60.0]

            # maxdimfunc = 1: only the first dimfunc dim is iterated
            r = MSF.data_apply(ds, sum, Any[];
                               dimfunc = ["frame", "sample"],
                               maxdimfunc = 1)
            @test r.content == [22.0, 26.0, 30.0]
            @test r.dims == ["frame"]

            # maxdimfunc = 0: the whole (permuted) array is one slice
            r = MSF.data_apply(ds, sum, Any[];
                               dimfunc = ["frame", "sample"],
                               maxdimfunc = 0)
            @test r.content == 78
            @test r.dims == []

            # single slice: the scalar result is returned as-is
            d1 = MSF.sig_data(reshape(1:4, 1, 4);
                              dims = ["frame", "sample"])
            r = MSF.data_apply(d1, sum, Any[]; dimfunc = ["frame"])
            @test r.content == 10
            @test r.dims == ["frame"]

            # a missing dimfunc dim becomes a virtual size-1 dimension
            r = MSF.data_apply(ds, sum, Any[];
                               dimfunc = ["frame", "bogus"])
            @test size(r.content) == (3, 1)
            @test r.content == [22.0 26.0 30.0]'
            @test r.dims == ["frame", "bogus"]

            # layers == 2: apply per cell (Vector{Any} content, the
            # MATLAB cell analog)
            c1 = reshape(1:6, 2, 3)
            c2 = reshape(10:15, 2, 3)
            dl = MSF.sig_data(Any[c1, c2]; dims = ["frame", "sample"],
                              layers = 2)
            r = MSF.data_apply(dl, sum, Any[]; dimfunc = ["frame"])
            @test r.layers == 2
            @test r.content[1] isa MSF.SigData
            @test r.content[1].content == [9.0, 12.0]
            @test r.content[2].content == [36.0, 39.0]

            # cell-like (non-AbstractArray) content: apply elementwise
            dt = MSF.sig_data((10.0, 20.0, 30.0); dims = ["sample"])
            r = MSF.data_apply(dt, sum, Any[])
            @test r.content == [10.0, 20.0, 30.0]

            # empty content: returned unchanged
            de = MSF.sig_data(Float64[]; dims = ["sample"])
            @test MSF.data_apply(de, sum, Any[]) === de
        end

        @testset "data_whichdim (numeric ordering)" begin
            d = MSF.sig_data(ones(3);
                             dims = ["freqband1", "freqband10",
                                     "freqband2"])
            w = MSF.data_whichdim(d, "freqband")
            @test length(w) == 10
            @test w[1] == 1
            @test w[2] == 3
            @test w[10] == 2
            @test count(!iszero, w) == 3

            # an exact match wins over numbered matches
            d2 = MSF.sig_data(ones(2); dims = ["freqband", "freqband1"])
            @test MSF.data_whichdim(d2, "freqband") == [1]
        end

        @testset "sig_sync" begin
            # empty
            s = MSF.sig_sync()
            @test s.audiofilename == ""
            @test s.audiodelay == 0.0
            @test isempty(s.data)
            @test isempty(s.datadelays)
            @test s.channel_ids == zeros(Int, 0, 2)
            @test s.nbplots == 0
            @test isempty(s.plotdelays)

            s1 = MSF.Signal(ones(4), 100)
            s2 = MSF.Signal(ones(6), 100)

            # audio + two signals with per-data delays
            s = MSF.sig_sync("a.wav", 0.25, s1, 0.1, s2, 0.2)
            @test s.audiofilename == "a.wav"
            @test s.audiodelay == 0.25
            @test s.data == [s1, s2]
            @test s.datadelays == [0.1, 0.2]
            @test s.channel_ids == [1 1; 2 2]
            @test s.nbplots == 2
            @test s.plotdelays == [0.1, 0.2]

            # no audio, no delays: zero delays
            s = MSF.sig_sync(s1, s2)
            @test s.audiofilename == ""
            @test s.datadelays == [0.0, 0.0]
            @test s.channel_ids == [1 1; 2 2]
            @test s.nbplots == 2

            # a design input is evaluated immediately (first output)
            dsig = MSF.Design("sig", "op", (x) -> [s2], "in")
            s = MSF.sig_sync(dsig, 0.5)
            @test s.data == [s2]
            @test s.datadelays == [0.5]
            @test s.nbplots == 1

            # a design evaluating to a Data: one plot per fb channel
            d = MSF.Data(ones(3, 10); fbchannels = 3)
            dsg = MSF.Design("sig", "op", (x) -> [d], "in")
            s = MSF.sig_sync(dsg, 0.5)
            @test s.data == [d]
            @test s.channel_ids == [1 3]
            @test s.nbplots == 3
            @test s.plotdelays == [0.5, 0.5, 0.5]

            # a plain Data is not a valid data argument (MATLAB accepts
            # sig.Signal / sig.design only) — it is skipped
            s = MSF.sig_sync(d, s1)
            @test s.data == [s1]
            @test s.nbplots == 1
        end

        @testset "defaults (Sequence class)" begin
            @test MSF.defaults_get("Sequence") == Dict("Mix" => 0)
            @test MSF.defaults_get("Sequence", "Mix") == 0
            MSF.defaults_set!("Sequence", "Mix", 1)
            @test MSF.defaults_get("Sequence", "Mix") == 1
            MSF.defaults_reset!()
            @test MSF.defaults_get("Sequence", "Mix") == 0
        end
    end
end
