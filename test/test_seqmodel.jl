# test_seqmodel.jl — dedicated tests for src/SeqModel.jl (the `seq` object
# model: seq.param / paramtype / paramgeneral / paraminter / paramval /
# paramstruct / event / syntagm / Sequence).
#
# All tests are self-contained (no reference data) and pin the behaviour of
# the faithful port of the MATLAB MiningSuite `+seq` package, including:
#   * the 0.02 numeric tolerance for value comparison,
#   * the "gross contour" ±Inf handling in implies / isequal,
#   * MATLAB value-class (copy) semantics — the caller's parameter is never
#     mutated by paraminter / common / implies,
#   * the event linked-structure semantics (connect / extend /
#     extension_routine / extent / findstartmetanote).
#
# Complements the smaller SeqModel section of test_units.jl, which covers
# the basic parameter-model behaviour; this file exercises the full surface
# of the object model.
#
# Package root: normally the parent of this test directory. When executed
# through DaemonMode (pi-julia `julia_run_file`), `@__DIR__` is the client's
# cwd, so the root can be passed as the first argument instead.
function _sq_pkgroot()
    cands = String[!isempty(ARGS) ? ARGS[1] : "",
                   isfile(joinpath(@__DIR__, "..", "Project.toml")) ? dirname(@__DIR__) : ""]
    for c in cands
        c != "" && isfile(joinpath(c, "Project.toml")) && return c
    end
    error("test_seqmodel: cannot locate the package root (pass it as the first argument)")
end
const SQM_ROOT = _sq_pkgroot()
try
    using Pkg
    Pkg.activate(SQM_ROOT)
catch
end
using Test
using Miningsuite

const SQM = Miningsuite

# A fresh "onset" parameter type with a diff inter-onset function.
function _sq_onset_type()
    t = SQM.ParamType("onset")
    t.inter = [SQM.ParamInter("diff", (a, b) -> a - b)]
    return t
end

# A struct with one field left unassigned (for the 3-arg getfield probe).
mutable struct _SqProbe
    a
    b
    function _SqProbe(a)
        new(a)
    end
end

function test_seqmodel!()
    @testset "SeqModel (SeqModel.jl)" begin

        @testset "Param / ParamType" begin
            # seq.param: just a name
            @test SQM.Param().name == ""
            p = SQM.Param("onset")
            @test p.name == "onset" && p isa SQM.SeqParam

            # seq.paramtype
            pt = SQM.ParamType("freq")
            @test pt.name == "freq" && pt isa SQM.SeqParam
            @test SQM.ParamType("t", ["a", "b"]).fields == Any[["a", "b"]]
            @test SQM.ParamType().name == ""

            # seq.paramgeneral / seq.paraminter: ParamTypes carrying a func
            pg = SQM.ParamGeneral("double", x -> 2x)
            @test pg isa SQM.ParamType && pg.name == "double" && pg.func(3) == 6
            pi_ = SQM.ParamInter("diff", (a, b) -> a - b)
            @test pi_ isa SQM.ParamType
            @test pi_.name == "diff" && pi_.func(5, 3) == 2
            pif = SQM.ParamInter("diff2", (a, b) -> a - b; fields = ["x", "y"])
            @test pif.fields == Any[["x", "y"]]

            # seq.paramtype.type2val: an empty value of this type
            @test SQM.type2val(pt) === missing

            # seq.paramtype.common: returns the first type
            t1, t2 = SQM.ParamType("t1"), SQM.ParamType("t2")
            @test SQM.common(t1, t2) === t1

            # seq.paramtype.implies: the port always returns the full
            # (test, param) tuple, like MATLAB's [test, param] output
            ok, prm = SQM.implies(t1, t2)
            @test ok == true && prm === t2
            # mixed (type, paramval) goes through the generic fallback:
            # a type implies an empty value ...
            @test SQM.implies(t1, SQM.ParamVal(t2, missing)) == true
            # ... but not a defined one (and nargout=2 keeps p2 as the param)
            @test SQM.implies(t1, SQM.ParamVal(t2, 1.0)) == false
            ok, prm = SQM.implies(t1, SQM.ParamVal(t2, 1.0); nargout = 2)
            @test ok == false && prm isa SQM.ParamVal && prm.value == 1.0
            # seq.paramtype.implies_fast: a plain Bool, type-to-type only
            @test SQM.implies_fast(t1, t2) == true
            @test_throws MethodError SQM.implies_fast(t1, SQM.ParamVal(t2, 1.0))

            # undefined-ness of a bare type
            @test SQM.isdefined(t1) == false
            @test SQM.isvaldefined(t1) == false
            @test SQM.isinterdefined(t1) == false
            @test SQM.display_param(t1) == ""
        end

        @testset "ParamVal: constructor / general" begin
            # name is taken from the type
            ons = _sq_onset_type()
            pv = SQM.ParamVal(ons, 1.0)
            @test pv.name == "onset"
            @test pv.type === ons && pv.value == 1.0
            @test pv.inter === missing && pv.setgeneral === missing

            # general (dependent): the derived parameters
            freq = SQM.ParamType("freq")
            freq.general = [SQM.ParamGeneral("octave", x -> floor(log2(x / 440)) + 4),
                            SQM.ParamGeneral("x2", x -> 2x)]
            p1 = SQM.ParamVal(freq, 440.0)
            g = SQM.general(p1)
            @test length(g) == 2
            @test g[1].name == "octave" && g[1].value == 4.0
            @test g[2].name == "x2" && g[2].value == 880.0
            @test SQM.nogeneral(p1) == false

            # no general functions / empty value -> no derived parameters
            plain = SQM.ParamType("plain")
            @test SQM.general(SQM.ParamVal(plain, 1.0)) == Any[]
            @test SQM.nogeneral(SQM.ParamVal(plain, 1.0)) == true
            p0 = SQM.ParamVal(freq, missing)
            @test SQM.general(p0) == Any[]
            @test SQM.nogeneral(p0) == true

            # an explicit setgeneral takes precedence over the derived ones
            ps = SQM.ParamVal(freq, 440.0)
            ps.setgeneral = [SQM.ParamVal(SQM.ParamType("set"), 7.0)]
            @test SQM.general(ps) === ps.setgeneral
            @test SQM.nogeneral(ps) == false
        end

        @testset "ParamVal: paraminter" begin
            ons = _sq_onset_type()
            a = SQM.ParamVal(ons, 1.0)
            b = SQM.ParamVal(ons, 2.5)
            c = SQM.paraminter(a, b)
            @test c.value == 2.5 && c.name == "onset"
            @test c.inter isa SQM.ParamVal && c.inter.value == 1.5
            @test c.inter.name == "inter"
            # the inter type carries the inter function's derived parameters
            it = SQM.ParamInter("diff", (x, y) -> x - y)
            it.general = [SQM.ParamGeneral("sign", v -> sign(v))]
            ons.inter = [it]
            c2 = SQM.paraminter(a, b)
            @test c2.inter.type.general == it.general

            # MATLAB value-class semantics: the inputs are untouched
            @test a.inter === missing && b.inter === missing

            # a type without an inter function: a copy of p2, no inter
            nofn = SQM.ParamType("plain")
            pno = SQM.paraminter(SQM.ParamVal(nofn, 1.0), SQM.ParamVal(nofn, 2.0))
            @test pno.value == 2.0 && pno.name == "plain"
            @test pno.inter === missing

            # an inter entry without a func: error
            badint = SQM.ParamType("badint")
            badint.inter = [SQM.ParamType("nofunc")]
            @test_throws Exception SQM.paraminter(SQM.ParamVal(badint, 1.0),
                                                  SQM.ParamVal(badint, 2.0))
        end

        @testset "ParamVal: common" begin
            ons = _sq_onset_type()

            # an empty second argument is returned as-is
            a = SQM.ParamVal(ons, 1.0)
            @test SQM.common(a, missing) === missing

            # numeric: the 0.02 tolerance
            @test SQM.common(a, SQM.ParamVal(ons, 1.01)).value == 1.0
            @test SQM.common(a, SQM.ParamVal(ons, 1.5)).value === missing

            # non-numeric: exact equality
            s1 = SQM.ParamVal(SQM.ParamType("note"), "C")
            @test SQM.common(s1, SQM.ParamVal(SQM.ParamType("note"), "C")).value == "C"
            @test SQM.common(s1, SQM.ParamVal(SQM.ParamType("note"), "D")).value === missing

            # struct (dict) values: per-field common
            dia = SQM.ParamType("dia")
            d1 = SQM.ParamVal(dia, Dict("bar" => 1, "letter" => 2, "octave" => 4))
            d2 = SQM.ParamVal(dia, Dict("bar" => 9, "letter" => 2, "octave" => 4))
            cv = SQM.common(d1, d2).value
            @test cv["bar"] === missing        # "bar" is never common
            @test cv["letter"] == 2 && cv["octave"] == 4
            # a "letter" mismatch clears the whole value
            d3 = SQM.ParamVal(dia, Dict("letter" => 1, "accident" => 0))
            d4 = SQM.ParamVal(dia, Dict("letter" => 1, "accident" => 1))
            cv2 = SQM.common(d3, d4).value
            @test cv2["letter"] == 1 && cv2["accident"] === missing
            @test SQM.common(SQM.ParamVal(dia, Dict("letter" => 1)),
                             SQM.ParamVal(dia, Dict("letter" => 2))).value === missing
            # a "number" mismatch clears the whole value
            @test SQM.common(SQM.ParamVal(dia, Dict("number" => 5)),
                             SQM.ParamVal(dia, Dict("number" => 6))).value === missing
            # the inputs' dicts are untouched
            @test d2.value["bar"] == 9 && d4.value["accident"] == 1

            # inter common: struct, plain value, paramval
            a1 = SQM.ParamVal(ons, 1.0); a1.inter = Dict("a" => 1)
            a2 = SQM.ParamVal(ons, 1.0); a2.inter = Dict("a" => 1)
            @test SQM.common(a1, a2).inter == Dict("a" => 1)
            b1 = SQM.ParamVal(ons, 1.0); b1.inter = 5
            @test SQM.common(b1, SQM.ParamVal(ons, 1.0)).inter === missing
            b2 = SQM.ParamVal(ons, 1.0); b2.inter = 5
            @test SQM.common(b1, b2).inter == 5
            c1 = SQM.ParamVal(ons, 1.0)
            c1.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.5)
            c2 = SQM.ParamVal(ons, 1.0)
            c2.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.5)
            @test SQM.common(c1, c2).inter isa SQM.ParamVal
            @test SQM.common(c1, c2).inter.value == 0.5

            # setgeneral: common of the derived parameters
            freq = SQM.ParamType("freq")
            freq.general = [SQM.ParamGeneral("octave", x -> floor(log2(x / 440)) + 4)]
            f1 = SQM.ParamVal(freq, 440.0)
            f2 = SQM.ParamVal(freq, 442.0)     # same octave, different freq
            fc = SQM.common(f1, f2)
            @test fc.value === missing
            @test length(fc.setgeneral) == 1
            @test fc.setgeneral[1].value == 4.0
            # p2 without generals: setgeneral stays empty
            plain = SQM.ParamType("plain")
            pc = SQM.common(f1, SQM.ParamVal(plain, 440.0))
            @test pc.setgeneral === missing
        end

        @testset "ParamVal: implies" begin
            ons = _sq_onset_type()
            a = SQM.ParamVal(ons, 1.0)

            # an empty / type-only parameter is implied by anything
            @test SQM.implies(a, missing) == true
            @test SQM.implies(a, SQM.ParamType("any")) == true
            ok, prm = SQM.implies(a, missing; nargout = 2)
            @test ok == true

            # a defined parameter implies an empty one
            @test SQM.implies(a, SQM.ParamVal(ons, missing)) == true
            # ...but not vice versa
            @test SQM.implies(SQM.ParamVal(ons, missing), a) == false
            ok, prm = SQM.implies(SQM.ParamVal(ons, missing), a; nargout = 2)
            @test ok == false && prm.value === missing

            # numeric tolerance
            @test SQM.implies(a, SQM.ParamVal(ons, 1.01)) == true
            @test SQM.implies(a, SQM.ParamVal(ons, 1.5)) == false

            # struct values: per-field containment
            dia = SQM.ParamType("dia")
            d1 = SQM.ParamVal(dia, Dict("letter" => 1, "octave" => 4))
            d2 = SQM.ParamVal(dia, Dict("letter" => 1, "octave" => 4,
                                        "accident" => 0))
            d3 = SQM.ParamVal(dia, Dict("letter" => 1, "accident" => 1))
            @test SQM.implies(d1, d2) == true        # d1 is more general
            @test SQM.implies(d2, d3) == false       # accident 0 vs 1
            ok, prm = SQM.implies(d2, d3; nargout = 2)
            @test ok == false
            @test prm.value["accident"] === missing
            @test prm.value["letter"] == 1
            # the caller's parameter is untouched (value-class semantics)
            @test d3.value["accident"] == 1 && d2.value["accident"] == 0

            # gross contour: a finite value implies a same-sign ±Inf one
            num1 = SQM.ParamVal(SQM.ParamType("p"), Dict("number" => 5.0))
            num2 = SQM.ParamVal(SQM.ParamType("p"), Dict("number" => Inf))
            num3 = SQM.ParamVal(SQM.ParamType("p"), Dict("number" => -Inf))
            @test SQM.implies(num1, num2) == true
            @test SQM.implies(num1, num3) == false
            # the mismatched field is cleared in the returned parameter,
            # not in the caller's dict
            ok, prm = SQM.implies(num1, num3; nargout = 2)
            @test ok == false
            @test prm.value["number"] === missing
            @test num3.value["number"] == -Inf

            # "dia": an empty letter also clears accident / octave
            p1 = SQM.ParamVal(dia, Dict("letter" => 1))
            p2 = SQM.ParamVal(dia, Dict{String,Any}("letter" => missing,
                                                    "accident" => 1,
                                                    "octave" => 4))
            ok, prm = SQM.implies(p1, p2; nargout = 2)
            @test ok == true
            @test prm.value["accident"] === missing
            @test prm.value["octave"] === missing

            # general comparison: p1 without generals cannot imply p2 with
            fg = SQM.ParamType("freq")
            fg.general = [SQM.ParamGeneral("oct", x -> 4)]
            q1 = SQM.ParamVal(SQM.ParamType("plain1"), 1.0)
            q2 = SQM.ParamVal(fg, 1.0)
            @test SQM.implies(q1, q2) == false
            ok, prm = SQM.implies(q1, q2; nargout = 2)
            @test ok == false && prm.setgeneral === missing
            # matching generals: implied, with the common derived values
            q3 = SQM.ParamVal(fg, 1.0)
            ok, prm = SQM.implies(q3, q2; nargout = 2)
            @test ok == true
            @test length(prm.setgeneral) == 1 && prm.setgeneral[1].value == 4

            # inter comparison
            i1 = SQM.ParamVal(ons, 1.0)
            i1.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.5)
            i2 = SQM.ParamVal(ons, 1.0)
            i2.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.5)
            @test SQM.implies(i1, i2) == true
            ok, prm = SQM.implies(i1, i2; nargout = 2)
            @test ok == true && length(prm.inter) == 1
            @test prm.inter[1].value == 0.5
            i3 = SQM.ParamVal(ons, 1.0)
            i3.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.9)
            @test SQM.implies(i1, i3) == false
            # p1 without an inter cannot imply p2 with one
            @test SQM.implies(SQM.ParamVal(ons, 1.0), i2) == false
        end

        @testset "ParamVal: implies_fast" begin
            ons = _sq_onset_type()
            a = SQM.ParamVal(ons, 1.0)

            @test SQM.implies_fast(a, SQM.ParamType("any")) == true
            @test SQM.implies_fast(a, missing) == true
            @test SQM.implies_fast(a, SQM.ParamVal(ons, missing)) == true
            @test SQM.implies_fast(SQM.ParamVal(ons, missing), a) == false

            # the inter rule is one-sided
            i1 = SQM.ParamVal(ons, 1.0)
            i1.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.5)
            @test SQM.implies_fast(a, i1) == false
            @test SQM.implies_fast(i1, a) == true

            # numeric / dict / general / inter
            @test SQM.implies_fast(a, SQM.ParamVal(ons, 1.01)) == true
            @test SQM.implies_fast(a, SQM.ParamVal(ons, 2.0)) == false
            d1 = SQM.ParamVal(SQM.ParamType("d"), Dict("letter" => 1))
            d2 = SQM.ParamVal(SQM.ParamType("d"), Dict("letter" => 1,
                                                       "octave" => 4))
            d3 = SQM.ParamVal(SQM.ParamType("d"), Dict("letter" => 2))
            @test SQM.implies_fast(d1, d2) == true
            @test SQM.implies_fast(d2, d3) == false
            fg = SQM.ParamType("freq")
            fg.general = [SQM.ParamGeneral("oct", x -> 4)]
            @test SQM.implies_fast(SQM.ParamVal(SQM.ParamType("p"), 1.0),
                                   SQM.ParamVal(fg, 1.0)) == false
            @test SQM.implies_fast(SQM.ParamVal(fg, 1.0), SQM.ParamVal(fg, 1.0)) == true
        end

        @testset "ParamVal: isequal" begin
            ons = _sq_onset_type()
            a = SQM.ParamVal(ons, 1.0)

            # numeric tolerance
            @test SQM.isequal_pv(a, SQM.ParamVal(ons, 1.01)) == true
            @test SQM.isequal_pv(a, SQM.ParamVal(ons, 1.5)) == false

            # empty values
            @test SQM.isequal_pv(SQM.ParamVal(ons, missing),
                                 SQM.ParamVal(ons, missing)) == true
            @test SQM.isequal_pv(a, SQM.ParamVal(ons, missing)) == false
            @test SQM.isequal_pv(SQM.ParamVal(ons, missing), a) == false

            # struct values
            dia = SQM.ParamType("dia")
            d1 = SQM.ParamVal(dia, Dict("letter" => 1, "octave" => 4))
            d2 = SQM.ParamVal(dia, Dict("letter" => 1, "octave" => 4))
            d3 = SQM.ParamVal(dia, Dict("letter" => 1, "octave" => 5))
            @test SQM.isequal_pv(d1, d2) == true
            @test SQM.isequal_pv(d1, d3) == false
            # gross contour: ±Inf matches only ±Inf
            i1 = SQM.ParamVal(dia, Dict("number" => Inf))
            i2 = SQM.ParamVal(dia, Dict("number" => -Inf))
            i3 = SQM.ParamVal(dia, Dict("number" => 3.0))
            @test SQM.isequal_pv(i1, i2) == true
            @test SQM.isequal_pv(i1, i3) == false

            # inter comparison
            i4 = SQM.ParamVal(ons, 1.0)
            i4.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.5)
            i5 = SQM.ParamVal(ons, 1.0)
            i5.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.5)
            i6 = SQM.ParamVal(ons, 1.0)
            i6.inter = SQM.ParamVal(SQM.ParamType("inter"), 0.9)
            @test SQM.isequal_pv(i4, i5) == true
            @test SQM.isequal_pv(i4, i6) == false
            @test SQM.isequal_pv(i4, SQM.ParamVal(ons, 1.0)) == false
            @test SQM.isequal_pv(SQM.ParamVal(ons, 1.0), i4) == false
        end

        @testset "ParamVal: isdefined / isvaldefined / isinterdefined" begin
            dia = SQM.ParamType("dia")

            # plain values: defined unless the parameter is a "channel"
            @test SQM.isdefined(SQM.ParamVal(SQM.ParamType("onset"), 1.0)) == true
            @test SQM.isdefined(SQM.ParamVal(SQM.ParamType("channel"), 1.0)) == false

            # struct values: keyed on number / letter / inbar, in that
            # precedence (the first key present decides)
            @test SQM.isdefined(SQM.ParamVal(dia, Dict("number" => missing))) == false
            @test SQM.isdefined(SQM.ParamVal(dia, Dict("number" => 5))) == true
            @test SQM.isdefined(SQM.ParamVal(dia, Dict("letter" => "x"))) == true
            @test SQM.isdefined(SQM.ParamVal(dia, Dict("inbar" => missing,
                                                       "letter" => 1))) == true
            @test SQM.isdefined(SQM.ParamVal(dia, Dict("inbar" => missing))) == false
            @test SQM.isdefined(SQM.ParamVal(dia, Dict("x" => 1))) == true

            # empty value: fall back to the derived parameters
            plain = SQM.ParamType("plain")
            @test SQM.isdefined(SQM.ParamVal(plain, missing)) == false

            # ... or to the inter-onset interval
            e = SQM.ParamVal(plain, missing)
            e.inter = SQM.ParamVal(SQM.ParamType("onset"), 2.0)
            @test SQM.isdefined(e) == true
            @test SQM.isinterdefined(e) == true
            @test SQM.isinterdefined(SQM.ParamVal(_sq_onset_type(), 1.0)) == false

            @test SQM.isvaldefined(SQM.ParamVal(plain, 1.0)) == true
            @test SQM.isvaldefined(SQM.ParamVal(plain, missing)) == false
        end

        @testset "ParamVal: tabulize" begin
            ons = _sq_onset_type()
            @test SQM.tabulize(SQM.ParamVal(ons, 123.0)) == [123.0]
            t = SQM.tabulize(SQM.ParamVal(ons, missing))
            @test length(t) == 1 && isnan(t[1])
            t = SQM.tabulize(SQM.ParamVal(ons, "C"))   # non-numeric
            @test length(t) == 1 && isnan(t[1])
            # dict values: one entry per field (order = dict order)
            dia = SQM.ParamType("dia")
            t = SQM.ParamVal(dia, Dict("letter" => 1, "accident" => 0,
                                       "octave" => 4))
            @test sort(SQM.tabulize(t)) == [0.0, 1.0, 4.0]
            # the inter-onset interval is appended
            ti = SQM.ParamVal(ons, 1.0)
            ti.inter = SQM.ParamVal(SQM.ParamType("inter"), 2.5)
            @test SQM.tabulize(ti) == [1.0, 2.5]
        end

        @testset "ParamStruct" begin
            # constructor defaults
            ps = SQM.ParamStruct("audio", ["onset", "offset"], true)
            @test ps.name == "audio"
            @test ps.names == ["onset", "offset"]
            @test ps.iscell == true
            @test ps.validfield(1, nothing) == true
            @test ps.fields == Any[]

            # type2val (cell): empty values of each field's type
            ons2 = _sq_onset_type()
            ps = SQM.ParamStruct("s", ["a", "b", "c"], true, (i, o) -> true)
            SQM.setfield!(ps, "a", ons2)
            SQM.setfield!(ps, "b", 7)
            SQM.setfield!(ps, "c", Dict("k" => 1))
            tv = SQM.type2val(ps)
            @test tv.names == ["a", "b", "c"] && tv.iscell == true
            @test tv.fields[1] === missing && tv.fields[2] === missing
            @test tv.fields[3] == Dict()
            # type2val (non-cell): the first field becomes a 0-valued paramval
            psnc = SQM.ParamStruct("nc", ["a"], false)
            SQM.setfield!(psnc, "a", SQM.ParamType("a"))
            tv2 = SQM.type2val(psnc)
            @test tv2.fields[1] isa SQM.ParamVal
            @test tv2.fields[1].name == "a" && tv2.fields[1].value == 0

            # getfield: by name, unknown name, with a sub-field
            @test SQM.getfield(ps, "a").name == "onset"
            @test SQM.getfield(ps, "nope") === missing
            @test SQM.getfield(ps, "a"; sub = :name) == "onset"
            # getfield(o, name, default): dict lookup / struct field probe
            @test SQM.getfield(Dict("x" => 1), "x", 99) == 1
            @test SQM.getfield(Dict("x" => 1), "y", 99) == 99
            pr = _SqProbe(1)
            @test SQM.getfield(pr, :a, 99) == 1
            @test SQM.getfield(pr, :b, 99) === 99   # undefined field -> default

            # setfield!: assign / append / unknown name is a no-op
            ps3 = SQM.ParamStruct("t", ["x", "y"], true)
            SQM.setfield!(ps3, "x", 1)
            SQM.setfield!(ps3, "y", 2)
            @test ps3.fields == [1, 2]
            ps4 = SQM.ParamStruct("t2", ["x", "y"], true)
            SQM.setfield!(ps4, "y", 2)
            @test ps4.fields == [2]                 # "x" never assigned
            SQM.setfield!(ps4, "z", 3)              # not in names: no change
            @test ps4.fields == [2]
            @test SQM.setfield!(ps4, "z", 3) === ps4

            # paraminter: paramval fields are interpolated, others copied
            off = SQM.ParamType("offset")
            pc1 = SQM.ParamStruct("s", ["onset", "offset", "extra"], true)
            SQM.setfield!(pc1, "onset", SQM.ParamVal(ons2, 1.0))
            SQM.setfield!(pc1, "offset", SQM.ParamVal(off, 2.0))
            SQM.setfield!(pc1, "extra", 7)
            pc2 = SQM.ParamStruct("s", ["onset", "offset", "extra"], true)
            SQM.setfield!(pc2, "onset", SQM.ParamVal(ons2, 3.5))
            SQM.setfield!(pc2, "offset", SQM.ParamVal(off, 2.0))
            SQM.setfield!(pc2, "extra", 9)
            pi_ = SQM.paraminter(pc1, pc2)
            @test pi_.names == ["onset", "offset", "extra"]
            @test pi_.fields[1].value == 3.5
            @test pi_.fields[1].inter isa SQM.ParamVal
            @test pi_.fields[1].inter.value == 2.5
            @test pi_.fields[2].value == 2.0        # common offset
            @test pi_.fields[2].inter === missing   # no offset inter function
            @test pi_.fields[3] == 9                # plain field: p2's value
            @test pc1.fields[1].inter === missing   # inputs untouched

            # common: field-wise, honouring validfield
            pa = SQM.ParamStruct("s", ["onset", "offset"], true,
                                 (i, o) -> i != 1)   # field 1 is not common
            SQM.setfield!(pa, "onset", SQM.ParamVal(ons2, 1.0))
            SQM.setfield!(pa, "offset", SQM.ParamVal(off, 2.0))
            pb = SQM.ParamStruct("s", ["onset", "offset"], true)
            SQM.setfield!(pb, "onset", SQM.ParamVal(ons2, 1.0))
            SQM.setfield!(pb, "offset", missing)
            cc = SQM.common(pa, pb)
            @test cc.fields[1] === missing          # invalid field
            # NOTE: the port keeps the surviving field's value as-is (MATLAB
            # clears a lone paramval's value here) — pinned port behaviour.
            @test cc.fields[2] isa SQM.ParamVal && cc.fields[2].value == 2.0
            # both fields paramval: the common of the values
            pa2 = SQM.ParamStruct("s", ["onset"], true)
            SQM.setfield!(pa2, "onset", SQM.ParamVal(ons2, 1.0))
            pb2 = SQM.ParamStruct("s", ["onset"], true)
            SQM.setfield!(pb2, "onset", SQM.ParamVal(ons2, 1.0))
            @test SQM.common(pa2, pb2).fields[1].value == 1.0
            # both empty (present-but-missing fields): missing
            pa3 = SQM.ParamStruct("s", ["onset"], true)
            SQM.setfield!(pa3, "onset", missing)
            pb3 = SQM.ParamStruct("s", ["onset"], true)
            SQM.setfield!(pb3, "onset", missing)
            @test SQM.common(pa3, pb3).fields[1] === missing

            # implies: field-wise; an empty field in p2 is skipped
            @test SQM.implies(pa2, pb2) == true
            ok, prm = SQM.implies(pa2, pb2; nargout = 2)
            @test ok == true && prm.fields[1].value == 1.0
            pb4 = SQM.ParamStruct("s", ["onset"], true)
            SQM.setfield!(pb4, "onset", SQM.ParamVal(ons2, 5.0))
            @test SQM.implies(pa2, pb4) == false
            ok, prm = SQM.implies(pa2, pb4; nargout = 2)
            @test ok == false && prm.fields[1].value === missing
            pb5 = SQM.ParamStruct("s", ["onset"], true)   # empty field
            SQM.setfield!(pb5, "onset", missing)
            @test SQM.implies(pa2, pb5) == true

            # tabulize: only the paramval fields contribute
            @test SQM.tabulize(pc1) == [1.0, 2.0]
        end

        @testset "SeqEvent" begin
            ons = _sq_onset_type()
            seq = SQM.SeqSequence()

            # constructor: defaults + integration into the sequence
            e1 = SQM.SeqEvent(seq, SQM.ParamVal(ons, 1.0))
            @test e1.sequence === seq
            @test e1.parameter.value == 1.0
            @test e1.previous === missing && e1.next === missing
            @test e1.suffix === missing
            @test e1.address === missing
            @test e1.extends === missing && e1.extension == Any[]
            @test e1.isprefix === missing && e1.issuffix == Any[]
            @test e1.ornament == 0 && e1.closing == 0
            @test e1.occurrences === missing && e1.processed === missing
            @test seq.content == [e1]

            # a previous event is connected, a suffix is stored
            e2 = SQM.SeqEvent(seq, SQM.ParamVal(ons, 2.0), e1)
            @test e2.previous === e1 && e1.next === e2
            @test seq.content == [e1, e2]
            sfx = SQM.SeqEvent(seq, SQM.ParamVal(ons, 3.0))
            e3 = SQM.SeqEvent(seq, SQM.ParamVal(ons, 4.0), sfx, sfx)
            @test e3.suffix === sfx

            # connect: returns the previous event
            @test SQM.connect(e1, e2) === e1

            # extend: insert an event between prefix and suffix
            ex = SQM.extend(e1, e2, SQM.ParamVal(ons, 1.5))
            @test ex.extends === e1
            @test ex.parameter.value == 1.5
            @test ex.suffix === e2
            @test ex.previous === e1.previous     # missing
            @test ex.next === e2.next             # missing
            @test e1.extension == [ex]
            @test e2.issuffix == [ex]
            @test seq.content == [e1, e2, sfx, e3, ex]

            # extent: the last event of the (prefix) chain
            @test SQM.extent(e1, 1) === e1
            @test SQM.extent(e3, 1) === sfx
            e4 = SQM.SeqEvent()
            e4.isprefix = [e1]
            @test SQM.extent(e4, 1) == [e4, e1]

            # findstartmetanote: the topmost extended event
            @test SQM.findstartmetanote(e1) == Any[]
            ends = SQM.findstartmetanote(e2)
            @test length(ends) == 2
            @test ends[1] === e1
            @test isempty(ends[2])
        end

        @testset "SeqSyntagm" begin
            ons = _sq_onset_type()
            seq = SQM.SeqSequence()
            e1 = SQM.SeqEvent(seq, SQM.ParamVal(ons, 1.0))
            e2 = SQM.SeqEvent(seq, SQM.ParamVal(ons, 2.0), e1)

            # constructor: the link is recorded on both events
            sg = SQM.SeqSyntagm(e1, e2)
            @test sg.from === e1 && sg.to === e2
            @test last(e1.from) === sg && last(e2.to) === sg
            @test sg.weight === missing && sg.descript === missing

            # parameter: the inter-onset interval between the events
            sp = SQM.syntagm_parameter(sg)
            @test sp.value == 2.0
            @test sp.inter isa SQM.ParamVal && sp.inter.value == 1.0
            # an empty from-parameter falls back to the to-parameter
            e3 = SQM.SeqEvent()
            e4 = SQM.SeqEvent()
            e4.parameter = SQM.ParamVal(ons, 5.0)
            sg2 = SQM.SeqSyntagm(e3, e4)
            @test SQM.syntagm_parameter(sg2) === e4.parameter
        end

        @testset "SeqSequence" begin
            # constructor: the content is copied, defaults
            c = Any[1, 2]
            s = SQM.SeqSequence(c, "test", "2024", "1.0")
            push!(c, 3)
            @test s.content == Any[1, 2]
            @test s.name == "test" && s.date == "2024" && s.ver == "1.0"
            @test SQM.SeqSequence().name == "Sequence"
            @test SQM.SeqSequence().content == Any[]

            # integrate!: plain append ...
            seq = SQM.SeqSequence()
            e1 = SQM.SeqEvent(seq, SQM.ParamVal(_sq_onset_type(), 1.0))
            e2 = SQM.SeqEvent(seq, SQM.ParamVal(_sq_onset_type(), 2.0))
            @test seq.content == [e1, e2]
            SQM.integrate!(seq, e2)
            @test seq.content == [e1, e2, e2]

            # ... or into the last content layer when files are set
            seq2 = SQM.SeqSequence()
            seq2.files = ["a.wav"]
            ev1 = SQM.SeqEvent(seq2, SQM.ParamVal(_sq_onset_type(), 1.0))
            ev2 = SQM.SeqEvent(seq2, SQM.ParamVal(_sq_onset_type(), 2.0))
            @test seq2.content == [Any[ev1, ev2]]
            # further events are appended to the same (last) layer
            ev3 = SQM.SeqEvent(seq2, SQM.ParamVal(_sq_onset_type(), 3.0))
            @test seq2.content == [Any[ev1, ev2, ev3]]
        end

        @testset "seq namespace wrappers" begin
            seq_mod = SQM.seq
            pt = SQM.ParamType("onset")
            @test seq_mod.paramval(pt, 1.0) isa SQM.ParamVal
            ss = SQM.SeqSequence()
            ev = seq_mod.event(ss, SQM.ParamVal(pt, 1.0))
            @test ev isa SQM.SeqEvent
            @test ss.content == [ev]
            @test seq_mod.paramstruct("audio", ("onset", "offset"), 1) ==
                  Dict(:domain => "audio", :fields => ["onset", "offset"],
                       :n => 1)
        end
    end
end

# Run the tests when the file is executed directly (not merely included by
# a runner), including when loaded through DaemonMode (include_string
# reports the file name as the string "string"). The macro is captured in a
# local first: a bare `@__FILE__` followed by an operator does not parse in
# include_string's parser.
let sqfile = @__FILE__
    if abspath(sqfile) == abspath(PROGRAM_FILE) || sqfile == "string"
        test_seqmodel!()
    end
end
