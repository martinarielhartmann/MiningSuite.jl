# demo.jl — worked example of the Miningsuite.jl analysis operators.
#
# Run with:
#   julia --startup-file=no examples/demo.jl
#
# It analyses the bundled chord.wav and ragtime.wav test signals and prints the
# result of every public operator.

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using Miningsuite

const WAVDIR = "/home/gpu/miningsuite"

function analyse(name, wav)
    println("\n", "=" ^ 72)
    println("  $name  ($(wav))")
    println("=" ^ 72)

    x = loadwav(joinpath(WAVDIR, wav))
    println("sampling rate : ", x.sr, " Hz")
    println("samples       : ", length(x), "   (", round(duration(x), digits=2), " s)")

    # --- spectrum ---------------------------------------------------------
    S, f = spectrum(x)
    println("\n-- spectrum --")
    println("bins          : ", length(S), "   (0 .. ", round(f[end], digits=1), " Hz)")
    println("peak freq     : ", round(f[argmax(S)], digits=1), " Hz")

    # --- global spectral features ----------------------------------------
    println("\n-- global features --")
    println("time centroid : ", round(centroid(x), digits=4), " s")
    println("spec centroid : ", round(spectral_centroid(x), digits=1), " Hz")
    println("roll-off 85%  : ", round(rolloff(x), digits=1), " Hz")
    println("spectral spread: ", round(spread(x), digits=1), " Hz")
    println("spectral flat : ", round(flatness(x), digits=5))
    println("rms (L2)      : ", round(rms(x), digits=4))

    # --- flux + onsets ----------------------------------------------------
    v, t = flux(x)
    on, r = onsets(x)
    println("\n-- onsets --")
    println("onset times   : ", [round(o, digits=3) for o in on])
    println("precise times : ", [round(o, digits=4) for o in r.pos])

    # --- MFCC -------------------------------------------------------------
    C = mfcc(x)
    println("\n-- mfcc --")
    println("coefficients  : ", [round(c, digits=3) for c in C[:, 1]])

    # --- chromagram + key -------------------------------------------------
    ch, chabs = chromagram(x)
    ks = keystrength(x)
    k, clarity, _ = key(x)
    println("\n-- chroma / key --")
    println("chroma (12)   : ", [round(c, digits=3) for c in ch])
    println("key           : ", keyname(k), "   (clarity ", round(clarity, digits=3), ")")

    z = keysom(x)
    println("keysom        : ", size(z), " activation matrix, max ",
            round(maximum(z), digits=3))

    # --- tempo + pitch (best effort) -------------------------------------
    (bpm, _, _) = tempo(x)
    (pf, _) = pitch(x)
    println("\n-- tempo / pitch (best effort) --")
    println("tempo         : ", round(bpm, digits=1), " BPM")
    println("pitch (Hz)    : ", [round(p, digits=1) for p in sort(pf, rev = true)])

    # --- sig operators ----------------------------------------------------
    e = envelope(x)
    println("\n-- sig operators --")
    println("mean / std    : ", round(sigmean(x), digits=5), " / ", round(sigstd(x), digits=5))
    println("norm (L2)     : ", round(signorm(x), digits=4))
    println("entropy       : ", round(spectralentropy(x), digits=5))
    println("kurtosis      : ", round(spectralkurtosis(x), digits=4))
    println("skewness      : ", round(spectralskewness(x), digits=4))
    println("zero-crossing : ", round(zerocrossing(x), digits=1), " /s")
    println("envelope      : ", length(e.ydata), " pts @ ", round(e.sr, digits=1), " Hz, peak ",
            round(maximum(e.ydata), digits=4))

    # --- aud / mus theory -------------------------------------------------
    println("\n-- aud / mus theory --")
    println("brightness    : ", round(brightness(x), digits=4))
    println("majorness     : ", round(majorness(x), digits=4))
    println("tonal centroid: ", [round(v, digits=3) for v in tonalcentroid(x)])
    println("roughness     : ", round(roughness(x), digits=1))
end

analyse("Chord", "chord.wav")
analyse("Ragtime", "ragtime.wav")

# --- other namespaces (phy / seq / pat / vid / abst) ----------------------
println("\n", "=" ^ 72)
println("  other namespaces (phy / seq / pat / vid / abst)")
println("=" ^ 72)

# 10 frames x 3 points x 3 coords (millimetres): point k moves in z over time
loc = zeros(10, 3, 3)
for i in 1:10
    loc[i, 1, :] = [100.0, 200.0, 300.0 + 10i]
    loc[i, 2, :] = [110.0, 210.0, 300.0 + 8i]
    loc[i, 3, :] = [120.0, 220.0, 300.0 + 6i]
end
seg = mocap(loc; parent = [0, 1, 2], mass = [0, 1, 1], prox = [0, 500, 500])
println("\n-- phy --")
println("segment points  : ", size(seg.locations, 2), " over ", size(seg.locations, 1), " frames")
println("pot energy [10] : ", [round(v, digits=2) for v in potenergy(seg)[10, :]])

s = sequence([0, .25, .5, .75, 1.0], [60, 62, 64, 62, 60])
println("\n-- seq / pat --")
println("sequence        : ", nnotes(s), " notes over ", seqduration(s), " s")
println("ioi             : ", round.(ioi(s), digits=2))
println("event density   : ", seqeventdensity(s), " /s")
println("cycles          : ", findcycles(s))

v = Video([rand(8, 8) for _ in 1:6]; fps = 30)
println("\n-- vid --")
println("frames / dur    : ", nframes(v), " / ", round(vidduration(v), digits=3), " s")
println("motion flux     : ", [round(m, digits=3) for m in motionflux(v)])

root = Concept("Sound")
setprop!(root, "sr", 44100)
child = Concept("Note", parent = root)
setprop!(child, "pitch", 60)
println("\n-- abst --")
println("concept         : ", child.name, " (parent ", child.parent.name, ")")
println("inherited sr    : ", getprop(child, "sr"), "   own pitch: ", getprop(child, "pitch"))
println("props visible   : ", propnames(child))

if isfile("/home/gpu/miningsuite/song.mid")
    nmat, tempo = midi2nmat("/home/gpu/miningsuite/song.mid")
    R = pianoroll(nmat[:, 6], Int.(nmat[:, 4]), nmat[:, 7]; fs = 50)
    println("\n-- MIDI (mus.midi2nmat / pianoroll) --")
    println("notes           : ", size(nmat, 1))
    println("tempo           : ", round(tempo / 1e6, digits=4), " s/beat")
    println("piano roll      : ", size(R), "  (", sum(R), " sounding cells)")
end

if isfile("/home/gpu/miningsuite/walk.tsv")
    m = mcread("/home/gpu/miningsuite/walk.tsv")
    println("\n-- mocap (phy.mcread) --")
    println("frames / markers: ", m.frames, " / ", m.nmarkers, "  @ ", m.freq, " Hz")
    println("NaN coords      : ", count(isnan.(m.data)))
end

mem = pat_creatememory([60, 62, 64, 60, 62, 64, 67, 69, 71, 67, 69, 71])
xs = isfile(joinpath(WAVDIR, "chord.wav")) ? loadwav(joinpath(WAVDIR, "chord.wav")) :
     Signal(randn(44100), 44100)
println("\n-- score / pulseclarity --")
println("pattern score   : ", round(score([60, 62, 64, 60, 62, 64], mem), digits=3), " (memorized)")
println("pulse clarity   : ", round(pulseclarity(xs), digits=3), "  (", xs.sr, " Hz signal)")

# --- mus.score / mus.play / mus.output + waveform methods ----------------
xs2 = loadwav(joinpath(WAVDIR, "chord.wav"))
c, lags = mus_autocor(xs2, tmax = 1.0, reso = "ToiviainenSnyder")
println("\n-- mus.autocor (resonance) --")
println("lags            : ", round(lags[1], digits=4), " .. ", round(lags[end], digits=4), " s  (", length(lags), " lags)")
println("resonance peak  : ", round(resonance_weights([0.5], "ToiviainenSnyder")[1], digits=3), " @ 0.5 s")

motif = [60, 62, 64, 65, 67, 72]
notes = [Dict(:chro => motif[(i - 1) % 6 + 1], :ons => 0.2 * (i - 1),
              :dur => 0.2, :chan => 0) for i in 1:24]
sq = mus_score(notes)
snd = mus_play(sq)
println("\n-- mus.score / mus.play / mus.output --")
println("scored notes    : ", length(sq.content), "  (", length(unique(motif)), "-note motif x4)")
println("played duration : ", round(duration(snd), digits=2), " s")
println("midi2hz(69)     : ", round(midi2hz(69), digits=1), " Hz")
td = mktempdir()
try
    npat = mus_output(sq, joinpath(td, "patterns.txt"))
    println("patterns mined  : ", npat, " (maximal repeated n-grams, minlength=12)")
finally
    rm(td, force = true, recursive = true)
end

y = Signal([0.0, 1.0, 2.0, 1.0, 0.0, -1.0, -2.0, -1.0], 8)
println("\n-- sig.Signal waveform methods --")
println("center mean     : ", round(sum(sig_center(y).data), digits=10))
println("halfwave min    : ", minimum(sig_halfwave(y).data))
println("fwr min         : ", minimum(sig_fwr(y).data))
println("median[2]       : ", sig_median(y, order = 3, offset = 1.0).data[2])
println("sindex(0.25 s)  : ", sig_sindex(y, 0.25), "  (of ", length(y), ")")
println("extract(.25:.75): ", length(sig_extract(y, 0.25, 0.75)), " samples")

println("\n", "=" ^ 72)
println("  demo complete")
println("=" ^ 72)
