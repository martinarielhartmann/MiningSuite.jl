# make_figures.jl — regenerate the documentation figures in src/assets/.
#
# Run from the package root (or anywhere):
#   julia --startup-file=no --project=/home/gpu/miningsuite-jl/Miningsuite.jl \
#       /home/gpu/miningsuite-jl/Miningsuite.jl/docs/make_figures.jl
#
# Uses the bundled test signals from the MATLAB repo (chord.wav,
# ragtime.wav, song.mid). Figures are headless CairoMakie PNGs.

using Pkg
Pkg.activate("/home/gpu/miningsuite-jl/Miningsuite.jl")
using Miningsuite

const WAVE   = "/home/gpu/miningsuite"
const ASSETS = normpath(joinpath(@__DIR__, "src", "assets"))
isdir(ASSETS) || mkdir(ASSETS)

rag  = loadwav(joinpath(WAVE, "ragtime.wav"))
chord = loadwav(joinpath(WAVE, "chord.wav"))

function save!(name, fig)
    savefig(fig, joinpath(ASSETS, name))
    println("wrote ", joinpath(ASSETS, name))
    return nothing
end

# --- audio / spectral -------------------------------------------------------
save!("signal.png",      plot_signal(rag; rms = true,
    title = "Ragtime — waveform with RMS envelope"))
save!("spectrogram.png", plot_spectrogram(rag,
    title = "Ragtime — magnitude spectrogram (0.05 s, hop 0.5)"))
save!("spectrum.png",    plot_spectrum(rag; max = 8000,
    title = "Ragtime — magnitude spectrum"))
save!("envelope.png",    plot_envelope(rag,
    title = "Ragtime — IIR low-pass envelope"))

# --- rhythm -----------------------------------------------------------------
save!("onsets.png",      plot_onsets(rag,
    title = "Ragtime — spectral flux with onset markers"))
save!("mfcc.png",        plot_mfcc(mfcc(rag),
    title = "Ragtime — MFCC (13 coefficients)"))

# --- harmony ----------------------------------------------------------------
save!("chromagram.png",  plot_chromagram(rag,
    title = "Ragtime — chromagram (0.05 s frames)"))
save!("keystrength.png", plot_keystrength(rag,
    title = "Ragtime — keystrength (24 keys)"))
k, clarity, _ = key(rag)
save!("key.png",         plot_key(rag,
    title = "Ragtime — key estimate: $(keyname(k)) (clarity $(round(clarity, digits=3)))"))
save!("keysom.png",      plot_keysom(keysom(chord),
    title = "Chord — KeySOM activation (24 keys × 36 neurons)"))

# --- MIDI / symbolic ----------------------------------------------------------
nmat, _ = midi2nmat(joinpath(WAVE, "song.mid"))
R = pianoroll(nmat[:, 6], Int.(nmat[:, 4]), nmat[:, 7]; fs = 50)
save!("pianoroll.png",   plot_pianoroll(R,
    title = "song.mid — piano roll"))

# --- mocap ---------------------------------------------------------------------
m = mcread(joinpath(WAVE, "walk.tsv"))
save!("mocap.png",       plot_mocap(m,
    title = "walk.tsv — mocap marker positions (first frame)"))

println("all figures written to ", ASSETS)
