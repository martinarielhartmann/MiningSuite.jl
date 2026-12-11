# API Reference

The public API of `Miningsuite.jl`. The main-module sections list the
unqualified operators and types (the flat Julia API); the namespace
sections at the bottom list the MATLAB-compatible `sig.*`, `aud.*`, ...
wrappers. A final *Everything else* section catches any export that is
not listed in a curated section, so no public entry can disappear from
this reference silently.

## Main module

### Miningsuite

The package root: the flat, unqualified operator API (the MATLAB
`sig.*` / `aud.*` / ... names are re-exported at the top level).

```@autodocs
Modules = [Miningsuite]
Filter = x -> x === Miningsuite
```

### Core types

The model types users interact with: signals, sequences and their events, parameter structures, MIDI notes, motion-capture points and segments, concepts, and the mode/scale definitions.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.Signal, Miningsuite.Sequence, Miningsuite.SeqSequence, Miningsuite.SeqEvent, Miningsuite.SeqSyntagm, Miningsuite.ParamStruct, Miningsuite.ParamVal, Miningsuite.ParamDesc, Miningsuite.ParamType, Miningsuite.paramstruct, Miningsuite.MidiNote, Miningsuite.NOTE_NAMES, Miningsuite.keyname, Miningsuite.note_name, Miningsuite.Point, Miningsuite.Segment, Miningsuite.PhySync, Miningsuite.Mocap, Miningsuite.Concept, Miningsuite.nchildren, Miningsuite.propnames, Miningsuite.getprop, Miningsuite.setprop!, Miningsuite.MusMode, Miningsuite.MusScale, Miningsuite.MAJOR_MODE, Miningsuite.MINOR_MODE, Miningsuite.ModeConcept, Miningsuite.scale_degrees, Miningsuite.scale_origin, Miningsuite.scale_transposition))
```

### Result types

The time-series result types returned by the analysis operators (`Flux`, `Envelope`, `Peaks`, ...). Each supports iteration, yielding `(y, x)`.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.Autocor, Miningsuite.Cepstrum, Miningsuite.Crosscor, Miningsuite.Envelope, Miningsuite.Flux, Miningsuite.Simmatrix, Miningsuite.Peaks, Miningsuite.PeakResult))
```

### Spectral and temporal features

The numerical workhorses: spectra and their shapes, onset detection, autocorrelation, filterbanks, MFCC, pitch, tempo and the auditory amplitude descriptors.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.spectrum, Miningsuite.stft, Miningsuite.cqt, Miningsuite.cqt_stft, Miningsuite.freqaxis, Miningsuite.fft_length, Miningsuite.frame, Miningsuite.chunklim, Miningsuite.convolve2, Miningsuite.filterbank, Miningsuite.mel_weights, Miningsuite.bark_weights, Miningsuite.mel_spectrum, Miningsuite.gammatone_filter, Miningsuite.sig_filterbank_iir, Miningsuite.centroid, Miningsuite.spectral_centroid, Miningsuite.spectralentropy, Miningsuite.spectralkurtosis, Miningsuite.spectralskewness, Miningsuite.signalhistogram, Miningsuite.rolloff, Miningsuite.spread, Miningsuite.flatness, Miningsuite.zerocrossing, Miningsuite.rms, Miningsuite.flux, Miningsuite.novelty, Miningsuite.onset_curve, Miningsuite.onsets, Miningsuite.peaks, Miningsuite.events, Miningsuite.autocor, Miningsuite.cepstrum, Miningsuite.crosscor, Miningsuite.simmatrix, Miningsuite.envelope, Miningsuite.spectro_envelope, Miningsuite.segment, Miningsuite.mfcc, Miningsuite.mfcc_delta, Miningsuite.pitch, Miningsuite.tempo, Miningsuite.mus_autocor, Miningsuite.enhance_autocor, Miningsuite.resonance_weights, Miningsuite.brightness, Miningsuite.roughness, Miningsuite.fluctuation, Miningsuite.pulseclarity, Miningsuite.attacktime, Miningsuite.attackslope, Miningsuite.attackleap, Miningsuite.decaytime, Miningsuite.decayslope, Miningsuite.decayleap))
```

### Music theory

Key estimation (Gomez & Widmer profiles, KeySOM), tonal centroid, mode/scale analysis, chord grouping and the score engine, plus MIDI note-matrix utilities.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.key, Miningsuite.keysom, Miningsuite.keystrength, Miningsuite.tonalcentroid, Miningsuite.majorness, Miningsuite.hcdf, Miningsuite.chromagram, Miningsuite.chromagram_l1, Miningsuite.chroma_absolute, Miningsuite.mus_mode, Miningsuite.mus_scale, Miningsuite.mus_sequence, Miningsuite.mus_modal, Miningsuite.group_chords, Miningsuite.mus_score, Miningsuite.aud_score, Miningsuite.mus_group, Miningsuite.score, Miningsuite.midi2nmat, Miningsuite.pianoroll, Miningsuite.midi2hz, Miningsuite.read_midi_file))
```

### Auditory and music wrappers

Top-level aliases of the `aud.*` / `mus.*` namespace operators (the MATLAB `aud.score` / `mus.play` style entry points).

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.rhythmcomplexity, Miningsuite.rhythmcomplexity_melspec, Miningsuite.audenvelope, Miningsuite.aud_events, Miningsuite.aud_filterbank, Miningsuite.aud_flux, Miningsuite.aud_param, Miningsuite.aud_paramstruct, Miningsuite.aud_spectrum, Miningsuite.aud_duration, Miningsuite.mus_param, Miningsuite.mus_paramstruct, Miningsuite.mus_output, Miningsuite.mus_play, Miningsuite.mus_pitch, Miningsuite.mus_spectrum, Miningsuite.mus_tempo))
```

### Sequences and patterns

Sequence construction and the pattern-mining machinery of `pat` (pattern trees, occurrences, memories and their learning).

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.sequence, Miningsuite.seq_input, Miningsuite.seq_options, Miningsuite.seq_paramdesc, Miningsuite.seqduration, Miningsuite.seqeventdensity, Miningsuite.seqsegment, Miningsuite.nnotes, Miningsuite.ioi, Miningsuite.eventdensity, Miningsuite.type2val, Miningsuite.verbose, Miningsuite.pat_analyze, Miningsuite.pat_analyze_seq, Miningsuite.pat_cyclic, Miningsuite.findcycles, Miningsuite.pat_event, Miningsuite.pat_pattern, Miningsuite.pat_syntagm, Miningsuite.pat_val2field, Miningsuite.PatPattern, Miningsuite.PatOccurrence, Miningsuite.PatMemory, Miningsuite.PatMemoStruct, Miningsuite.PatMemoParam, Miningsuite.memory, Miningsuite.memoparam, Miningsuite.memoparam_find, Miningsuite.memoparam_learn, Miningsuite.memostruct_find, Miningsuite.memostruct_learn, Miningsuite.pat_creatememory, Miningsuite.patmemory_combine, Miningsuite.pattern_link, Miningsuite.pattern_occurrence, Miningsuite.pattern_remember, Miningsuite.occurrence_incompatible, Miningsuite.occurrence_memorize, Miningsuite.occurrence_parameter, Miningsuite.event_first, Miningsuite.event_occurrence!, Miningsuite.event_overlaps, Miningsuite.overlap, Miningsuite.closed))
```

### IIR filter design

Butterworth and elliptic filter design (the `butter`/`ellip` family) and the `filtfilt` family of zero-phase filtering; the `*de`/`*ne` helpers are the elliptic integral primitives.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.butter_ba, Miningsuite.butter_zpk, Miningsuite.ellip, Miningsuite.ellipap2, Miningsuite.ellipdeg, Miningsuite.ellipk_agm, Miningsuite.cplxpair, Miningsuite.zp2sos, Miningsuite.df2t_filter, Miningsuite.df2tsos_filter, Miningsuite.twochannel_filter, Miningsuite.filtfilt, Miningsuite.filtfilt1, Miningsuite.filtfilt_ziconst, Miningsuite.acde, Miningsuite.asne, Miningsuite.cde, Miningsuite.sne, Miningsuite.landen))
```

### I/O and utilities

File I/O (WAV, MIDI, mocap), signal manipulation (trim, center, detrend, resample, ...) and the small statistical helpers.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.loadwav, Miningsuite.sigread, Miningsuite.sigsave, Miningsuite.sigsavel, Miningsuite.sigplay, Miningsuite.sigselectfile, Miningsuite.siglength, Miningsuite.vidduration, Miningsuite.duration, Miningsuite.nframes, Miningsuite.mcread, Miningsuite.mocap, Miningsuite.point, Miningsuite.point_record, Miningsuite.point_diff, Miningsuite.point_fill, Miningsuite.potenergy, Miningsuite.phy_pref, Miningsuite.phy_sync, Miningsuite.phy_segment, Miningsuite.phy_evaleach, Miningsuite.physync_display, Miningsuite.sync_display, Miningsuite.savefile, Miningsuite.Video, Miningsuite.luminance, Miningsuite.motionflux, Miningsuite.vid_operate, Miningsuite.vid_evaleach, Miningsuite.vidselectfile, Miningsuite.sig_center, Miningsuite.sig_channel, Miningsuite.sig_detrend, Miningsuite.sig_extract, Miningsuite.sig_fwr, Miningsuite.sig_halfwave, Miningsuite.sig_resample, Miningsuite.sig_sindex, Miningsuite.sig_trim, Miningsuite.sigmean, Miningsuite.sig_median, Miningsuite.sigmedian, Miningsuite.sigstd, Miningsuite.signorm, Miningsuite.sigsum, Miningsuite.sigcumsum))
```

### Framework (Data/Design)

The lazy-evaluation `Data`/`Design` framework behind the operators, and the MATLAB-style option machinery (`unit`, `subunit`, `axis`, `defaults`, ...).

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.Data, Miningsuite.Design, Miningsuite.isdesign, Miningsuite.evaluate, Miningsuite.clearcaches!, Miningsuite.evaleach, Miningsuite.data_apply, Miningsuite.data_center, Miningsuite.data_concat, Miningsuite.data_concat_sample, Miningsuite.data_deframe, Miningsuite.data_extract, Miningsuite.data_flip, Miningsuite.data_hwr, Miningsuite.data_max, Miningsuite.data_mean, Miningsuite.data_median, Miningsuite.data_reframe, Miningsuite.data_rename, Miningsuite.data_select, Miningsuite.data_size, Miningsuite.data_sum, Miningsuite.data_whichdim, Miningsuite.sigcompute, Miningsuite.sig_operate, Miningsuite.sig_options, Miningsuite.sig_warning, Miningsuite.sig_recent, Miningsuite.getdata, Miningsuite.getflength, Miningsuite.getfrate, Miningsuite.axis_data, Miningsuite.axis_find, Miningsuite.axis_index, Miningsuite.sig_axis, Miningsuite.SigAxis, Miningsuite.sig_data, Miningsuite.SigData, Miningsuite.sig_defaults, Miningsuite.SigDefaults, Miningsuite.sig_position, Miningsuite.SigPosition, Miningsuite.sig_subunit, Miningsuite.SigSubunit, Miningsuite.sig_unit, Miningsuite.SigUnit, Miningsuite.sig_sync, Miningsuite.SigSync, Miningsuite.subunit_convert, Miningsuite.defaults_get, Miningsuite.defaults_set!, Miningsuite.defaults_reset!, Miningsuite.unit_find, Miningsuite.unit_generate))
```

### Visualization

The headless Makie plotting layer: the `plot` dispatcher and the `plot_*` figure builders (see the [Visualization](visualization.md) page for figures).

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.plot, Miningsuite.msdisplay, Miningsuite.display_sig, Miningsuite.savefig, Miningsuite.plot_curve, Miningsuite.plot_heatmap, Miningsuite.plot_data, Miningsuite.plot_signal, Miningsuite.plot_spectrogram, Miningsuite.plot_spectrum, Miningsuite.plot_envelope, Miningsuite.plot_onsets, Miningsuite.plot_events, Miningsuite.plot_mfcc, Miningsuite.plot_chromagram, Miningsuite.plot_key, Miningsuite.plot_keystrength, Miningsuite.plot_keysom, Miningsuite.plot_pianoroll, Miningsuite.plot_midi, Miningsuite.plot_mocap, Miningsuite.plot_point, Miningsuite.plot_segment, Miningsuite.plot_motionflux, Miningsuite.plot_video, Miningsuite.plot_sequence))
```

### Novelty curves (MIRToolbox)

The MIRToolbox novelty-curve battery (the `mir*` building blocks of the onset pipeline): the low-energy fraction, filter-dependent windowing, regularity, the beat spectrum, harmonic/inharmonic content, onset detection and per-curve statistics.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.lowenergy, Miningsuite.fdw, Miningsuite.regularity, Miningsuite.beatspectrum, Miningsuite.harmonicity, Miningsuite.inharmonicity, Miningsuite.mir_onsets, Miningsuite.MirOnsets, Miningsuite.stat_curve))
```

### Feature battery and emotion (MIRToolbox)

The `mirfeatures` battery (`features`: dynamics / fluctuation / rhythm / spectral / timbre / tonal groups, with the `Stat` and `Segment` options), per-frame spectral-shape statistics, the fluctuation / harmonic-change helpers feeding it, and the 8-D emotion model `emotion_pt` (miremotionPT: Box-Cox + multiple linear regression on the 65-feature `Stat` vector).

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.features, Miningsuite.specmoments, Miningsuite.fluctuation_spectrum, Miningsuite.temporary, Miningsuite.EmotionPT, Miningsuite.emotion_pt, Miningsuite.EMOTIONPT_LABELS))
```

### Machine learning (MIRToolbox)

Clustering, classification and feature-space queries ported from MIRToolbox: K-means and GMM clustering (`mircluster`), k-NN / GMM classification (`mirclassify`), nearest-prototype queries (`mirquery`) and distance measures incl. the Earth Mover's Distance (`mirdist`).

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.KMeans, Miningsuite.Gmm, Miningsuite.Classify, Miningsuite.kmeans_fit, Miningsuite.cluster_fit, Miningsuite.gmm_init, Miningsuite.gmm_fit, Miningsuite.dist_matrix, Miningsuite.emd, Miningsuite.classify_fit, Miningsuite.predict, Miningsuite.query))
```

### Metre (MIRToolbox)

Metrical analysis (MIRToolbox `mirmetre` / `mirmetroid`): the metrical grid with its tracked levels, and the metrical centroid.

```@autodocs
Modules = [Miningsuite]
Filter = x -> any(y -> x === y, (Miningsuite.Metre, Miningsuite.metre, Miningsuite.metroid))
```

### Everything else

Any remaining public export not listed in a curated section. The set is
computed from the module's exports at build time, so a newly exported
name (with a docstring) appears here automatically instead of vanishing
from the reference.

```@autodocs
Modules = [Miningsuite]
Filter = x -> x in (v for n in names(Miningsuite, all = false) if isdefined(Miningsuite, n) for v in [getfield(Miningsuite, n)]) && !any(y -> x === y, (Miningsuite, Miningsuite.lowenergy, Miningsuite.fdw, Miningsuite.regularity, Miningsuite.beatspectrum, Miningsuite.harmonicity, Miningsuite.inharmonicity, Miningsuite.mir_onsets, Miningsuite.MirOnsets, Miningsuite.stat_curve, Miningsuite.features, Miningsuite.specmoments, Miningsuite.fluctuation_spectrum, Miningsuite.temporary, Miningsuite.EmotionPT, Miningsuite.emotion_pt, Miningsuite.EMOTIONPT_LABELS, Miningsuite.KMeans, Miningsuite.Gmm, Miningsuite.Classify, Miningsuite.kmeans_fit, Miningsuite.cluster_fit, Miningsuite.gmm_init, Miningsuite.gmm_fit, Miningsuite.dist_matrix, Miningsuite.emd, Miningsuite.classify_fit, Miningsuite.predict, Miningsuite.query, Miningsuite.Metre, Miningsuite.metre, Miningsuite.metroid, Miningsuite.Signal, Miningsuite.Sequence, Miningsuite.SeqSequence, Miningsuite.SeqEvent, Miningsuite.SeqSyntagm, Miningsuite.ParamStruct, Miningsuite.ParamVal, Miningsuite.ParamDesc, Miningsuite.ParamType, Miningsuite.paramstruct, Miningsuite.MidiNote, Miningsuite.NOTE_NAMES, Miningsuite.keyname, Miningsuite.note_name, Miningsuite.Point, Miningsuite.Segment, Miningsuite.PhySync, Miningsuite.Mocap, Miningsuite.Concept, Miningsuite.nchildren, Miningsuite.propnames, Miningsuite.getprop, Miningsuite.setprop!, Miningsuite.MusMode, Miningsuite.MusScale, Miningsuite.MAJOR_MODE, Miningsuite.MINOR_MODE, Miningsuite.ModeConcept, Miningsuite.scale_degrees, Miningsuite.scale_origin, Miningsuite.scale_transposition, Miningsuite.Autocor, Miningsuite.Cepstrum, Miningsuite.Crosscor, Miningsuite.Envelope, Miningsuite.Flux, Miningsuite.Simmatrix, Miningsuite.Peaks, Miningsuite.PeakResult, Miningsuite.spectrum, Miningsuite.stft, Miningsuite.cqt, Miningsuite.cqt_stft, Miningsuite.freqaxis, Miningsuite.fft_length, Miningsuite.frame, Miningsuite.chunklim, Miningsuite.convolve2, Miningsuite.filterbank, Miningsuite.mel_weights, Miningsuite.bark_weights, Miningsuite.mel_spectrum, Miningsuite.gammatone_filter, Miningsuite.sig_filterbank_iir, Miningsuite.centroid, Miningsuite.spectral_centroid, Miningsuite.spectralentropy, Miningsuite.spectralkurtosis, Miningsuite.spectralskewness, Miningsuite.signalhistogram, Miningsuite.rhythmcomplexity, Miningsuite.rhythmcomplexity_melspec, Miningsuite.rolloff, Miningsuite.spread, Miningsuite.flatness, Miningsuite.zerocrossing, Miningsuite.rms, Miningsuite.flux, Miningsuite.novelty, Miningsuite.onset_curve, Miningsuite.onsets, Miningsuite.peaks, Miningsuite.events, Miningsuite.autocor, Miningsuite.cepstrum, Miningsuite.crosscor, Miningsuite.simmatrix, Miningsuite.envelope, Miningsuite.spectro_envelope, Miningsuite.segment, Miningsuite.mfcc, Miningsuite.mfcc_delta, Miningsuite.pitch, Miningsuite.tempo, Miningsuite.mus_autocor, Miningsuite.enhance_autocor, Miningsuite.resonance_weights, Miningsuite.brightness, Miningsuite.roughness, Miningsuite.fluctuation, Miningsuite.pulseclarity, Miningsuite.attacktime, Miningsuite.attackslope, Miningsuite.attackleap, Miningsuite.decaytime, Miningsuite.decayslope, Miningsuite.decayleap, Miningsuite.key, Miningsuite.keysom, Miningsuite.keystrength, Miningsuite.tonalcentroid, Miningsuite.majorness, Miningsuite.hcdf, Miningsuite.chromagram, Miningsuite.chromagram_l1, Miningsuite.chroma_absolute, Miningsuite.mus_mode, Miningsuite.mus_scale, Miningsuite.mus_sequence, Miningsuite.mus_modal, Miningsuite.group_chords, Miningsuite.mus_score, Miningsuite.aud_score, Miningsuite.mus_group, Miningsuite.score, Miningsuite.midi2nmat, Miningsuite.pianoroll, Miningsuite.midi2hz, Miningsuite.read_midi_file, Miningsuite.audenvelope, Miningsuite.aud_events, Miningsuite.aud_filterbank, Miningsuite.aud_flux, Miningsuite.aud_param, Miningsuite.aud_paramstruct, Miningsuite.aud_spectrum, Miningsuite.aud_duration, Miningsuite.mus_param, Miningsuite.mus_paramstruct, Miningsuite.mus_output, Miningsuite.mus_play, Miningsuite.mus_pitch, Miningsuite.mus_spectrum, Miningsuite.mus_tempo, Miningsuite.sequence, Miningsuite.seq_input, Miningsuite.seq_options, Miningsuite.seq_paramdesc, Miningsuite.seqduration, Miningsuite.seqeventdensity, Miningsuite.seqsegment, Miningsuite.nnotes, Miningsuite.ioi, Miningsuite.eventdensity, Miningsuite.type2val, Miningsuite.verbose, Miningsuite.pat_analyze, Miningsuite.pat_analyze_seq, Miningsuite.pat_cyclic, Miningsuite.findcycles, Miningsuite.pat_event, Miningsuite.pat_pattern, Miningsuite.pat_syntagm, Miningsuite.pat_val2field, Miningsuite.PatPattern, Miningsuite.PatOccurrence, Miningsuite.PatMemory, Miningsuite.PatMemoStruct, Miningsuite.PatMemoParam, Miningsuite.memory, Miningsuite.memoparam, Miningsuite.memoparam_find, Miningsuite.memoparam_learn, Miningsuite.memostruct_find, Miningsuite.memostruct_learn, Miningsuite.pat_creatememory, Miningsuite.patmemory_combine, Miningsuite.pattern_link, Miningsuite.pattern_occurrence, Miningsuite.pattern_remember, Miningsuite.occurrence_incompatible, Miningsuite.occurrence_memorize, Miningsuite.occurrence_parameter, Miningsuite.event_first, Miningsuite.event_occurrence!, Miningsuite.event_overlaps, Miningsuite.overlap, Miningsuite.closed, Miningsuite.butter_ba, Miningsuite.butter_zpk, Miningsuite.ellip, Miningsuite.ellipap2, Miningsuite.ellipdeg, Miningsuite.ellipk_agm, Miningsuite.cplxpair, Miningsuite.zp2sos, Miningsuite.df2t_filter, Miningsuite.df2tsos_filter, Miningsuite.twochannel_filter, Miningsuite.filtfilt, Miningsuite.filtfilt1, Miningsuite.filtfilt_ziconst, Miningsuite.acde, Miningsuite.asne, Miningsuite.cde, Miningsuite.sne, Miningsuite.landen, Miningsuite.loadwav, Miningsuite.sigread, Miningsuite.sigsave, Miningsuite.sigsavel, Miningsuite.sigplay, Miningsuite.sigselectfile, Miningsuite.siglength, Miningsuite.vidduration, Miningsuite.duration, Miningsuite.nframes, Miningsuite.mcread, Miningsuite.mocap, Miningsuite.point, Miningsuite.point_record, Miningsuite.point_diff, Miningsuite.point_fill, Miningsuite.potenergy, Miningsuite.phy_pref, Miningsuite.phy_sync, Miningsuite.phy_segment, Miningsuite.phy_evaleach, Miningsuite.physync_display, Miningsuite.sync_display, Miningsuite.savefile, Miningsuite.Video, Miningsuite.luminance, Miningsuite.motionflux, Miningsuite.vid_operate, Miningsuite.vid_evaleach, Miningsuite.vidselectfile, Miningsuite.sig_center, Miningsuite.sig_channel, Miningsuite.sig_detrend, Miningsuite.sig_extract, Miningsuite.sig_fwr, Miningsuite.sig_halfwave, Miningsuite.sig_resample, Miningsuite.sig_sindex, Miningsuite.sig_trim, Miningsuite.sigmean, Miningsuite.sig_median, Miningsuite.sigmedian, Miningsuite.sigstd, Miningsuite.signorm, Miningsuite.sigsum, Miningsuite.sigcumsum, Miningsuite.Data, Miningsuite.Design, Miningsuite.isdesign, Miningsuite.evaluate, Miningsuite.clearcaches!, Miningsuite.evaleach, Miningsuite.data_apply, Miningsuite.data_center, Miningsuite.data_concat, Miningsuite.data_concat_sample, Miningsuite.data_deframe, Miningsuite.data_extract, Miningsuite.data_flip, Miningsuite.data_hwr, Miningsuite.data_max, Miningsuite.data_mean, Miningsuite.data_median, Miningsuite.data_reframe, Miningsuite.data_rename, Miningsuite.data_select, Miningsuite.data_size, Miningsuite.data_sum, Miningsuite.data_whichdim, Miningsuite.sigcompute, Miningsuite.sig_operate, Miningsuite.sig_options, Miningsuite.sig_warning, Miningsuite.sig_recent, Miningsuite.getdata, Miningsuite.getflength, Miningsuite.getfrate, Miningsuite.axis_data, Miningsuite.axis_find, Miningsuite.axis_index, Miningsuite.sig_axis, Miningsuite.SigAxis, Miningsuite.sig_data, Miningsuite.SigData, Miningsuite.sig_defaults, Miningsuite.SigDefaults, Miningsuite.sig_position, Miningsuite.SigPosition, Miningsuite.sig_subunit, Miningsuite.SigSubunit, Miningsuite.sig_unit, Miningsuite.SigUnit, Miningsuite.sig_sync, Miningsuite.SigSync, Miningsuite.subunit_convert, Miningsuite.defaults_get, Miningsuite.defaults_set!, Miningsuite.defaults_reset!, Miningsuite.unit_find, Miningsuite.unit_generate, Miningsuite.plot, Miningsuite.msdisplay, Miningsuite.display_sig, Miningsuite.savefig, Miningsuite.plot_curve, Miningsuite.plot_heatmap, Miningsuite.plot_data, Miningsuite.plot_signal, Miningsuite.plot_spectrogram, Miningsuite.plot_spectrum, Miningsuite.plot_envelope, Miningsuite.plot_onsets, Miningsuite.plot_events, Miningsuite.plot_mfcc, Miningsuite.plot_chromagram, Miningsuite.plot_key, Miningsuite.plot_keystrength, Miningsuite.plot_keysom, Miningsuite.plot_pianoroll, Miningsuite.plot_midi, Miningsuite.plot_mocap, Miningsuite.plot_point, Miningsuite.plot_segment, Miningsuite.plot_motionflux, Miningsuite.plot_video, Miningsuite.plot_sequence))
```

## Namespaces

The eight MATLAB-compatible namespace packages. Each lists its public
operators (the MATLAB wrapper versions of the main-module workhorses).
Unimplemented MATLAB options throw `ArgumentError` when set to a
non-default value.

### sig
Signal I/O and spectral/temporal operators (WAV loading, `spectrum`, shape features, onsets, filterbanks, statistics, and the object-model entry points).

```@autodocs
Modules = [Miningsuite.sig]
```

### aud
Auditory (filterbank-based) operators: gammatone/bark spectra, `pitch`, `tempo`, `mfcc`, amplitude-envelope descriptors and the `aud.score` scoring.

```@autodocs
Modules = [Miningsuite.aud]
```

### mus
Music-theory operators: chromagram, key estimation, tonal centroid, mode/scale, tempo, `mus.score` and MIDI utilities.

```@autodocs
Modules = [Miningsuite.mus]
```

### seq
The event-sequence object model: `sequence` construction, event/syntagm types and the parameter machinery.

```@autodocs
Modules = [Miningsuite.seq]
```

### pat
Pattern mining over sequences: `analyze`, `cyclic`, pattern/occurrence/memory objects and their learning.

```@autodocs
Modules = [Miningsuite.pat]
```

### phy
Physical (motion-capture) data: `point`, `segment`, `mocap`/`mcread` I/O, energy and synchronization.

```@autodocs
Modules = [Miningsuite.phy]
```

### vid
Video operators on already-decoded frames: `video`, `luminance`, `motionflux`.

```@autodocs
Modules = [Miningsuite.vid]
```

### abst
Abstract-structure operators: the `concept` class.

```@autodocs
Modules = [Miningsuite.abst]
```
