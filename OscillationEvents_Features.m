%% OscillationEvents_Features.m
%
% Description: Runs oshkosh_detect_funct on every recording you pick for one
%   animal, then gives every probe event (prbEvent) one row of features, to
%   classify states or pick events for other analyses later. oshkosh decides
%   which events exist and which channels take part (a channel takes part if it
%   has its own chEvent inside the probe event). Everything else is measured
%   here, from the raw recording loaded again:
%     - each channel's Hilbert envelope of the fq_range band, as a robust z:
%       (envelope - median) / (MAD/0.6745) over the recording. z_thr follows
%       detect.lo_mad by default, the level oshkosh puts its event edges at
%       (median + 3 robust SD on its RMS envelope, unless changed)
%     - each taking-part channel's onset and offset = interpolated crossings of
%       z_thr around its own chEvent (first and last stretch above z_thr that
%       lasts min_run_ms, so spike blips don't count). The event's onset = earliest channel
%       onset, offset = latest channel offset
%     - timing between shanks and between probes = envelope cross-correlation (a
%       z_thr crossing comes earlier for bigger events, the best lag doesn't).
%       Shank envelope = mean z envelope of its participating channels. The
%       reference shank (highest envelope peak in the event) stays put over the
%       event +/- xc_pad_ms, every other shank gets shifted by -xc_max_lag_ms to
%       +xc_max_lag_ms in 1 ms steps, and the shift with the highest Pearson r is
%       its lag. V1 - S1: the same with the mean envelope of each probe's
%       participating channels, over the union of the two matched events (no pad)
%   Features (numbers match the plan):
%     timing: 1 duration, 2 inter-event interval, 3 rise and 4 decay time
%       (10-90% of the event's own envelope peak, largest-envelope channel and median of channels)
%     temporal shape (each channel's envelope between its own z_thr onset and
%       offset, negatives set to 0, then the median over channels): t_centroid =
%       envelope-weighted mean time (0 = onset, 1 = offset), t_crest = max / rms
%     position (each channel weighted by its envelope peak): shank and depth
%       centroid (mm), spatial_crest = biggest channel / rms over channels
%     participation: 5 channels (count + fraction of usable contacts),
%       6 shanks, 7 footprint along shanks and depth (mm)
%     amplitude: 8 max amplitude (peak_z) = the biggest difference between a
%       positive peak and the negative peak next to it (either order) on any
%       taking-part channel, 9 RMS sum (both: bandpassed LFP in robust SD units)
%     spectral: every channel's event spectrum is compared with its own quiet
%       periods in the same recording (no 1/f fit), then the median over channels.
%       10 peak frequency (biggest event / quiet ratio) and 11 half-max width
%       (octaves) of the power above quiet. Power of each pow_bands band, two ways:
%       bandpow = log10(event / quiet), keeps event size in, and bandshare =
%       part of the event's own total power (0-1), leaves event size out
%     propagation (shank axis, from the lags of shanks with r >= xc_min_r):
%       lag range (latest - earliest), 13 normalized curvature, 14 signed velocity
%       (mm/ms) + R^2 (13 and 14 are 0 with 1 passing shank or a range under
%       curv_min_range_ms), 15 earliest shank interior. Plus how alike the shanks'
%       envelopes are (median r, low ones included)
%     initiation (from the z_thr onsets): 12 onset of each shank, 16 initiating
%       shanks, 18 laminar source depth (mm). 17 last active shank (z_thr offsets)
%     cross-probe: 19 overlap with the other probe's events, 20 V1 - S1 lag and
%       its r, difference of the z_thr onsets for comparison,
%       V1 only / S1 only / both, simultaneous
%     MUA: 21 spike-rate z during the event (per channel then median, and
%       summed over the taking-part channels)
%     labels: stim during the event (pre_pad_ms before onset through offset), and
%       linear / diverging / converging (only with min_shanks_label or more).
%       Linear = small curvature and a clear velocity fit, diverging = curvature
%       > 0 and the earliest shank is interior, converging = curvature < 0 and
%       the latest shank is interior (interior = neither the
%       first nor the last passing shank has, or shares, the earliest / latest lag)
%   Stim split (V1 only, recordings matching split_conds): every V1 event with a
%     stim between its onset_ms and offset_ms (no pad) is split at the first such
%     stim, and the window before ([stim - split_win_ms, stim)) and after
%     ([stim, stim + split_win_ms)) each get: peak_z, rms_sum, n_ch, frac_ch,
%     n_shanks, foot_shank_mm, foot_depth_mm, depth_mm (depth of the active
%     channels, weighted by envelope peak z), s1_frac (share of the window S1 is in an event),
%     peak_hz, hm_width_oct. Active channel = above z_thr for min_run_ms inside
%     the window. Fake splits as a control: non-stim V1 events of the same
%     recording split at the same time into the event (t_in), see stimSplit.
%     For OscillationEvents_StimSplit_multianimal.m (normal vs TTX).
%   Saves one table per probe (.mat + .csv for R) if savefeatures = 1.
%   Run time (rough, 128 ch, 8 threads): ~5 min per 30 min recording with
%   MUA = 0. MUA = 1 adds ~13 min on a recording's first run (30 kHz filter),
%   then its spike times are cached and later runs load them (~5 min again).
%   Most of a MUA = 0 run is oshkosh reading the raw 30 kHz files, once per
%   recording (the 1 kHz LFP comes back from oshkosh). Only MUA = 1 without a
%   spike cache reads them a second time.
%
% Inputs:
%   animal (string) - animal ID, e.g. '20260423-p12'. Recording folder names
%     must contain <animal>-<condition> (oshkosh_detect_funct errors otherwise)
%   probeinfo_directory (string) - folder holding <animal>-ProbeInfo.mat
%   load_directory (string) - where uipickfiles starts looking for raw data
%   save_directory (string) - results go to <save_directory>\OscillationEvents\<animal>\
%   fq_range (double, 1x2, Hz) - detection band, used by oshkosh and for the envelope here
%   probes (int vector) - indices into ProbeInfo.ProbeIds/ProbeMaps to analyze
%   reorder (0/1) - pre-06/2024 channel remap (newchannelidx must be loaded)
%   stim_directory (string) - folder with the NNx_BaseAnalysis stim files
%     <animal>-<condition>-LFP.mat. Only their stim_times (double, trials x 1,
%     1 kHz samples of the recording) is loaded
%   nostim_conds (cell of strings) - recordings whose condition contains one of
%     these have no real stims, so their TTL is ignored
%   MUA (0/1, default 0) - run the spike part (filters the 30 kHz data the
%     first time, then uses the spike cache, see Outputs)
%   savefeatures (0/1) - save the tables
%   detect (struct) - event detection settings passed to oshkosh_detect_funct
%     (see its header): .rms_win_ms, .lo_mad, .pk_mad, .ch_merge_ms,
%     .min_dur_ms, .edge_s, .prb_merge_ms, .ext_ms, .line_hz. Defaults = the values
%     oshkosh always used, except both merge gaps (100 ms, was 500) and the 50 Hz notch
%     (.line_hz, new). .edge_s also trims the MUA baseline, .line_hz is also notched
%     out of the envelopes here (the spectra use the un-notched LFP minus line_excl)
%   z_thr (double) - crossing level of the robust z envelope (default detect.lo_mad)
%   chan_pad_ms (double, ms) - how far outside a channel's own chEvent to look for its crossings
%   min_run_ms (double, ms) - a stretch above z_thr has to last this long for its crossings to count
%   walk_ms (double, ms) - how far past the crossings to look for the 10% points of rise/decay
%   shank_pitch, depth_pitch (double, mm) - distance between shanks / contacts
%   init_tol_ms (double, ms) - shanks/contacts this close to the earliest onset count as initiating
%   curv_min_range_ms (double, ms) - shank lag range below this = near-simultaneous,
%     curvature / velocity / R^2 set to 0 (placeholder, choose it from xcReport)
%   range_cuts (double, 1 x cutoffs, ms) - cutoffs compared in xcReport
%   xc_max_lag_ms (double, ms) - largest shift tested in the cross-correlations
%   xc_pad_ms (double, ms) - envelope added on both sides of the event for the shanks
%   xc_min_r (double, r) - smallest correlation a shank needs to be used for
%     velocity, curvature and labels, and a V1 - S1 lag to be probe_lag_ok (placeholder)
%   pow_bands (double, bands x 2, Hz) - band power bands, [from, to)
%   pre_pad_ms (double, ms) - a stim this long before the onset still counts as during the event (default detect.ext_ms)
%   spec_range (double, 1x2, Hz), line_excl (double, 1x2, Hz) - peak search and
%     total power range (and the stim split's 1/f fit range), minus mains
%   welch_ms (double, ms) - Welch window length, also the length of the quiet bins
%   mua_band (double, 1x2, Hz), MUAthresh (double) - spike filter and MAD multiplier
%   mua_base_ms (double, ms) - baseline bin length for the MUA z
%   stim_reach (double, ms) - time after a stim left out of the quiet periods and the MUA baseline
%   v1_prb, s1_prb (int) - positions in probes of the V1 and S1 probe
%   split_conds (cell of strings) - recordings whose condition contains one of
%     these (case ignored) get stim splits, e.g. {'whisker'} = whisker + whiskerActive
%   ttx_tag (string) - conditions containing this (case ignored) are group "TTX", the rest "normal"
%   split_win_ms (double, ms) - length of the pre and the post window
%   min_shanks_label, curv_lin_max, r2_lin_min - propagation label settings
%   ProbeInfo (struct) - fields used: .ProbeMaps (cell, 1 x probenum, [rows x
%     shanks] raw channel IDs, 0 = empty site), .ProbeIds, .Ch_Remove, .TTLch
%   data_directory (cell of strings, picked via uipickfiles, Nfiles x 1) -
%     raw OpenEphys recording folders (OpenEphys Session reader, 30 kHz int16)
%
% Outputs:
%   oscillations (struct) - from oshkosh_detect_funct (snippets not kept);
%     .detect holds the detection settings it used
%   layout (struct) - per probe {1 x probes}: .chans (indices into
%     oscillations.chanals), .shank, .row (ProbeMaps column / row of each
%     channel), .depth_mm, .part ([events x channels] logical, oshkosh
%     participation), plus .usable and .nshank [1 x probes]
%   chFeat (cell, 1 x probes) - struct of [events x channels] doubles, NaN where a
%     channel doesn't take part: .on, .off (ms, interpolated crossings), .pk
%     (envelope peak, robust z), .pkt (ms), .rise, .decay (ms),
%     .t_centroid (0-1, fraction of .on to .off), .t_crest (1 or more), .amp (biggest
%     positive to negative peak difference, robust SD units, NaN if the event has
%     fewer than 2 peaks), .rms (robust SD units), .spikes (count in the event), .mua_z
%   psd_f (double, freqs x 1, Hz), psdEv (cell, 1 x probes) - [events x freqs]
%     mean Welch PSD of the taking-part channels over the event, uV^2/Hz
%   psdRel (cell, 1 x probes) - [events x freqs] event PSD / quiet PSD, median over
%     the taking-part channels (1 = same as quiet)
%   quietPsd (double, channels x freqs x files), quietPow (double, channels x
%     pow_bands x files) - each channel's quiet level, uV^2/Hz: median over the
%     welch_ms bins outside every probe's extended events, outside stims +
%     stim_reach and detect.edge_s from the ends. quietPsd is that median / ln 2
%     (see NOTE), quietPow isn't corrected. Rows like oscillations.chanals,
%     NaN if a recording has no quiet bin
%   eventFeatures (cell, 1 x probes) - table, one row per prbEvent:
%     file, condition, event (oshkosh per-file index), osh_start, osh_stop (ms),
%     onset_ms, offset_ms, dur_ms, iei_ms, rise_ms, decay_ms (peak channel),
%     rise_med_ms, decay_med_ms (median of channels), t_centroid (0-1) and
%     t_crest (1 or more, both median of channels), n_ch, frac_ch, n_shanks,
%     foot_shank_mm, foot_depth_mm, shank_centroid_mm (mm from shank 1),
%     depth_centroid_mm (mm below the first kept channel of each shank), spatial_crest (1 or more, 1 with
%     1 channel), peak_z (biggest positive to negative peak
%     difference, robust SD units; was the envelope's peak z, name kept for the
%     downstream scripts), rms_sum, peak_hz, hm_width_oct,
%     bandpow_4_8, bandpow_8_15, bandpow_15_25, bandpow_25_45 (log10 of
%     event / quiet band power, 1 = 10x quiet), bandshare_4_8, bandshare_8_15,
%     bandshare_15_25, bandshare_25_45 (band / total spec_range power, 0-1), shank_onset_ms ([events x shanks]
%     ms, earliest z_thr onset of the shank, NaN = shank not taking part, only used
%     for n_init_shanks and source_depth_mm), shank_lag_ms ([events x shanks] ms
%     after the reference shank, positive = later, reference = 0, NaN = shank not
%     taking part), shank_xc_r ([events x shanks] r at that lag, reference = 1, NaN =
%     shank not taking part), shank_xc_r_med (median over all taking-part shanks but
%     the reference, NaN with 1 shank), n_xc_shanks (shanks with r >= xc_min_r, the
%     reference counts), shank_lag_range_ms (latest - earliest of those, 0 with 1),
%     curvature, velocity_mm_ms, velocity_r2, earliest_interior, n_init_shanks,
%     last_shank, source_depth_mm, other_overlap, probe_lag_ms (V1 - S1
%     cross-correlation lag, positive = V1 later, NaN = no overlapping event),
%     probe_lag_r (r at that lag), probe_lag_ok (logical, r >= xc_min_r, false
%     without a pair), probe_onset_diff_ms (same pairs, V1 - S1 onset_ms),
%     probe_state ("both" / "V1 only" / "S1 only" / "n/a"), simultaneous (1 = |probe_lag_ms| <= 1 and
%     probe_lag_ok),
%     mua_z_med, mua_z_sum, stim_during, prop_label ("linear" / "diverging" /
%     "converging" / "other" / "too few shanks" / "no crossing").
%     Times are in ms from the recording start (1 kHz sample index, like oshkosh)
%   fileReport (table, Nfiles rows) - condition, length, stim pulses,
%     stim_source ("none" = nostim condition, "stim file", "TTL" = no stim
%     file so found on the 30 kHz TTL), MUA baseline bins, mua_cached (spike
%     times loaded from the cache), n_quiet_bins (welch_ms bins), quiet_time_s (s
%     the event vs quiet comparison took)
%   featureReport (table, probes rows) - counts of things to check after the run
%   xcReport (table, one row per probe x recording, file 0 = all of them) - n_lags
%     (shanks compared with a reference), n_at_limit (best lag = +/-xc_max_lag_ms),
%     n_low_r (r < xc_min_r), n_pairs, n_pairs_at_limit, n_pairs_low_r (the same for
%     V1 - S1), r_pct (percentiles 5 10 25 50 75 90 95 of the shank r's), and for
%     events with min_shanks_label passing shanks or more: n_events, n_set_to_0 and
%     frac_set_to_0 (lag range under curv_min_range_ms), range_pct_ms (same
%     percentiles, ms), frac_below_cut (fraction under each of range_cuts). Also
%     plotted at the end
%   stimSplit (table, one row per split, V1 only) - file, condition, group
%     ("normal" / "TTX"), kind ("stim" = a real stim inside the event, "fake" =
%     a non-stim event split at a real split's t_in), ev_row (row of
%     eventFeatures{v1_prb}), split_id (real: its own id, fake: the real split it
%     copies), split_ms (ms in the recording), t_in_ms (split - onset_ms),
%     n_stim_inside (stims between onset and offset, NaN for fake), remaining_ms
%     (offset_ms - split), ends_in_post (1 = event ended inside the post window),
%     then pre_<f> and post_<f> for f = peak_z (biggest positive to negative
%     peak difference in the window, any V1 channel, robust SD units), rms_sum
%     (robust SD units), n_ch, frac_ch, n_shanks, foot_shank_mm, foot_depth_mm, depth_mm (mm below the first kept channel of each shank), s1_frac (0-1), peak_hz (Hz), hm_width_oct (octaves).
%     A window with no active channel has n_ch 0, rms_sum 0 and NaN footprint /
%     depth / spectrum. Fake splits: V1 events with no stim from stim_reach before
%     onset through split_win_ms past offset, that lasted longer than the t_in
%   splitReport (table, Nfiles rows) - condition, group, n_stim_splits,
%     n_fake_splits, t_in_q25_med_q75_ms (of the real splits)
%   Saved (savefeatures = 1), in <save_directory>\OscillationEvents\<animal>\:
%     <animal>-EventFeatures.mat (eventFeatures, chFeat, psdEv, psdRel, quietPsd, quietPow, psd_f, layout,
%     oscillations, fileReport, featureReport, xcReport, stimSplit, splitReport, settings
%     incl. .detect and the split settings), <animal>-EventFeatures-probe<N>.csv,
%     one per probe, and <animal>-StimSplit-V1.csv
%   MUA spike cache (MUA = 1, always saved), same folder:
%     <animal>-<condition>-MUAspikes.mat - spk (cell, channels x 1, each
%     [spikes x 1] ms of every threshold crossing, rows like oscillations.chanals),
%     cache_chanals, cache_band, cache_thresh, cache_nms (what it was made from).
%     Only used again if chanals, mua_band and MUAthresh match; delete it to
%     force a new spike detection
%
% Dependencies: NNx_BaseAnalysis.m (builds ProbeInfo and the stim files),
%   NNx_editProbeInfo_ChRemove.m (Ch_Remove), oshkosh_detect_funct.m (its 4th
%   output rec_data gives the 1 kHz LFP, so each raw file is read only once),
%   uipickfiles, OpenEphys MATLAB tools (Session), Signal Processing Toolbox
%   (bandpass to design the filters once, filtfilt, hilbert, pwelch).
%
% NOTE (inferred data contracts, not verified on real recordings):
%   - ProbeMaps column order = physical shank order (column 1 = shank 1, the
%     velocity sign and earliest_interior depend on it), row 1 = the most
%     superficial contact, and 0
%     marks an empty site. Depths (layout.depth_mm, source_depth_mm,
%     depth_centroid_mm, depth_mm) start at the first channel of each shank that
%     wasn't removed, layout.row still counts from row 1.
%   - oshkosh_detect_funct's downsample has no anti-alias filter, and the 1 kHz
%     LFP here is made the same way so the timelines match. Anything above
%     500 Hz in the raw data folds into the PSD.
%   - Each recording piece is downsampled on its own (like oshkosh), so 30 kHz
%     sample -> ms mapping restarts at every piece.
%   - The Hilbert crossings can sit a little inside or outside oshkosh's own
%     (RMS) event edges, so onset_ms/offset_ms differ from osh_start/osh_stop.
%   - The stim split's pre/post peak_hz and hm_width_oct still use a 1/f fit to
%     their own window, so don't compare them with the event table's.
%   - The quiet level is a median over single welch_ms bins and an event's spectrum
%     a mean over its windows. At one frequency, a one-window spectrum of noise is
%     exponentially distributed, so its median sits ln 2 (~0.69x) under its mean:
%     quietPsd is divided by ln 2 to correct that (used for psdRel, peak_hz,
%     hm_width_oct). quietPow averages over a band's freqs first, which makes the
%     bias smaller and different per band, so it's left as is: an event that's just
%     like quiet scores slightly above 0 in bandpow, not exactly 0.
%   - n_shanks counts every participating shank (z_thr crossings), but the
%     propagation features and prop_label only use shanks with r >= xc_min_r, so an
%     event can have n_shanks = 3 and still be "too few shanks".
%   - Participating channels in the cross-correlations = the ones with a z_thr
%     crossing (same as n_ch), so oshkosh channels without one are left out.
%   - Stim files only hold onsets (stim_times, 1 kHz samples of the
%     recording, first kept sample at or after the 30 kHz onset), so each
%     stim counts as one ms point [onset onset]. Pulses are ~1 ms, so
%     stim_during and the MUA baseline cut barely change vs the TTL.
%     Recordings without a stim file fall back to the 30 kHz TTL (pulse
%     start to end, onsets at or before the true onset).
%   - Stim split: each stim is one ms (the onset), so "inside the event" =
%     onset_ms <= stim <= offset_ms. The stim's own response is not taken out,
%     so the post window holds any evoked response on top of the ongoing event.
%     The pre window can reach back before onset_ms when t_in < split_win_ms
%     (fake splits are matched on t_in, so they do the same).


%% NEEDS INPUT FIRST: SET UP ANALYSIS INFO

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data?
animal = '20260921-p8';

%Where is the ProbeInfo folder?
probeinfo_directory = 'E:\Roy\Processed Silicon Probe Data\ProbeInfo';

%Where is the raw data?
load_directory = 'E:\Roy\Silicon Probe Raw Data'; %don't change unless you're not Roy and have your data elsewhere

%Where should I, Matlab, put the results?
save_directory = 'E:\Roy\Processed Silicon Probe Data';

%Where are the stim files (NNx_BaseAnalysis <animal>-<condition>-LFP.mat, for the stim times)?
stim_directory = [save_directory '\LFP\' animal];

fq_range = [2 80]; %frequency band to check for oscillations in, Hz
probes = [1 2]; %which probes in the recording to look at?

%because you messed up the channel order for all pre 06-2024 animals
reorder = 0;
    % 0 = channels are fine
    % 1 = remap channels (load the matching re_index file first so newchannelidx exists)
%load 'pre202406_64_32_channel_re_index'
%load 'pre202406_64_32_channel_re_index_v2'
%load '202408_64_64_channel_re_index_v5.mat'
%load 20240708_64_32_channel_re_index.mat

%which recordings have no real stim? any condition name containing one of these words
nostim_conds = {'spon'};

%want the MUA rate during each event? (only feature 21, but filtering the 30 kHz data is ~80% of a first run.
%each recording's spike times are saved the first time, so re-runs load them instead of filtering again)
MUA = 0;
    % 0 = no
    % 1 = yes

%save the feature tables?
savefeatures = 1;
    % 0 = no, just keep them in the workspace
    % 1 = yes (.mat + one .csv per probe)

%%%Event detection (oshkosh_detect_funct)%%%
%these decide which events exist. The values here are the ones oshkosh always used, except the two merge gaps (100 instead of 500 ms) and the 50 Hz notch (new)
detect.rms_win_ms = 200; %ms, moving-RMS window of the envelope oshkosh detects on
detect.lo_mad = 3; %event edges: RMS above median + this many robust SDs (MAD/0.6745)
detect.pk_mad = 4; %and the event's RMS peak has to reach median + this many
detect.ch_merge_ms = 100; %ms, events on the same channel closer than this get merged (was 500)
detect.min_dur_ms = 500; %ms, shorter channel events are dropped
detect.edge_s = 10; %s, events this close to the recording start/end are dropped
detect.prb_merge_ms = 100; %ms, a probe event = its channels' events merged across gaps shorter than this (was 500)
detect.ext_ms = 1000; %ms, pad added on each side of every event
detect.line_hz = [48 52]; %Hz, 50 Hz mains, notched out before the bandpass. One row per notch, [] = no notch

%%%Analysis details%%%

%envelope crossings
z_thr = detect.lo_mad; %robust z of the Hilbert envelope, same level oshkosh uses for its event edges (set a number to unlink them)
chan_pad_ms = 0; %ms, how far outside a channel's own chEvent to start looking for its crossings. 0 is fine: oshkosh's RMS starts ~100 ms before the activity, and a stretch already above z_thr there is followed back anyway
min_run_ms = 20; %ms, a stretch above z_thr has to last this long to count (spikes leaking into the LFP make ~15 ms blips)
walk_ms = 1000; %ms, how far past the crossings to look for the 10% points of rise/decay

%probe geometry
shank_pitch = 0.2; %mm between shanks
depth_pitch = 0.1; %mm between contacts on a shank

%propagation
init_tol_ms = 1; %ms, shanks (and contacts) this close to the earliest onset count as initiating
curv_min_range_ms = 3; %ms, placeholder. Shank lags closer together than this (latest - earliest) = near-simultaneous, so curvature, velocity and R^2 are set to 0
range_cuts = [1 2 3 5 10 15 20 30]; %ms, cutoffs to compare in xcReport, to pick a proper curv_min_range_ms later (changes no feature)

%envelope cross-correlation (how much later is one shank than another, and V1 than S1?)
xc_max_lag_ms = 300; %ms, largest shift tested in both directions, 1 ms steps
xc_pad_ms = 200; %ms, how much envelope to add before the event onset and after the offset for the shanks
xc_min_r = 0.5; %placeholder. A shank needs at least this correlation at its best lag to be used for velocity, curvature and the labels

%stim label: a stim from this long before the onset through the offset counts as during the event
pre_pad_ms = detect.ext_ms; %ms, the pad oshkosh adds before each event (set a number to unlink them)

%spectrum
spec_range = [2 80]; %Hz, range of the peak search and the total power (and of the stim split's 1/f fit)
line_excl = [45 55]; %Hz, left out of all of those (50 Hz mains)
welch_ms = 500; %ms, Welch window (shorter events use their whole length), and the length of the quiet bins
pow_bands = [4 8; 8 15; 15 25; 25 45]; %Hz, [from, up to but not including]. Each band gets a bandpow_<from>_<to> and a bandshare_<from>_<to> column (new names also go in clust_feats and spec_feats of OscillationEvents_Classification)

%MUA
mua_band = [300 6000]; %Hz, same as NNx_BaseAnalysis
MUAthresh = 10; %MAD multiplier, same as NNx_BaseAnalysis
mua_base_ms = 500; %ms, baseline bin length (outside every event and stim)
stim_reach = 3000; %ms after a stim left out of the MUA baseline

%cross-probe: which position in probes is V1 and which is S1?
v1_prb = 1;
s1_prb = 2;

%%%Stim split (V1 events a stim lands in, pre vs post)%%%
%which recordings get split? any condition name containing one of these (capitals don't matter, so whiskerActive = whiskeractive)
split_conds = {'whisker'};
ttx_tag = 'TTX'; %condition names containing this go in the TTX group, the rest in the normal group
split_win_ms = 1000; %ms, pre window = [stim - this, stim), post window = [stim, stim + this)

%propagation labels (values still to be set)
min_shanks_label = 3; %events with fewer participating shanks get no label
curv_lin_max = 0.5; %|curvature| at or below this = linear (if the velocity fit is clear)
r2_lin_min = 0.8; %R^2 of the velocity fit at or above this = clear velocity

%%%nothing else to fill in%%%


%% Data Extraction: Pick recordings and detect oscillations
load(fullfile([probeinfo_directory '\' animal '-ProbeInfo.mat']))
fs = 1000; %oshkosh_detect_funct downsamples everything to 1kHz, so 1 sample = 1 ms

data_directory = uipickfiles('FilterSpec',load_directory,'Prompt', 'Choose Folders Containing Recordings you want to use [IMMEDIATE SUBFOLDERS SHOULD BE -Record Node ###-]');
data_directory = data_directory(:); %oshkosh counts files with size(x,1), so the list has to be a column or it only runs the first one

%this also makes the "all events" figure for each recording
%snippets not kept. rec_data = the 1 kHz LFP, 30 kHz TTL and piece lengths oshkosh already read, so the raw files don't get read twice
[oscillations, ~, ~, rec_data] = oshkosh_detect_funct(animal, data_directory, probes, fq_range, probeinfo_directory, reorder, ProbeInfo, detect);

%results folder (the MUA spike cache goes here too)
out_dir = [save_directory '\OscillationEvents\' animal];
if isfolder(out_dir) == false
    mkdir(out_dir)
end


%% Data PreProcessing: Where every channel sits on its probe
nfiles = numel(data_directory);
nprb = length(probes);
nch_all = numel(oscillations.chanals);

layout = struct();
layout.usable = zeros(1,nprb); %usable contacts on each probe (Ch_Remove and empty sites already left out by oshkosh)
layout.nshank = zeros(1,nprb);
nev_prb = zeros(1,nprb);
for prb = 1:nprb
    chans = find(oscillations.chan_probe == prb); %positions in oscillations.chanals
    ids = oscillations.chanals(chans);
    pm = ProbeInfo.ProbeMaps{probes(prb)}; % [rows x shanks] raw channel IDs
    layout.chans{prb} = chans;
    layout.usable(prb) = numel(chans);
    layout.nshank(prb) = size(pm,2);

    %shank = ProbeMaps column, row = ProbeMaps row (physical position, so removed channels don't shift anyone)
    layout.shank{prb} = zeros(1,numel(ids));
    layout.row{prb} = zeros(1,numel(ids));
    for i = 1:numel(ids)
        [r,col] = find(pm == ids(i));
        layout.shank{prb}(i) = col(1);
        layout.row{prb}(i) = r(1);
    end
    %depth of each channel, 0 = the first channel of its shank that wasn't removed
    %layout.depth_mm{prb} = (layout.row{prb}-1)*depth_pitch; %mm down from row 1  <- replaced: counted the removed channels at the top, so shanks with a different number removed didn't line up
    layout.depth_mm{prb} = zeros(1,numel(ids));
    for s = unique(layout.shank{prb})
        onshk = layout.shank{prb} == s;
        layout.depth_mm{prb}(onshk) = (layout.row{prb}(onshk) - min(layout.row{prb}(onshk)))*depth_pitch; %mm below the first kept channel
    end

    %which channels took part in each event, from oshkosh [events x channels]
    nev_prb(prb) = size(oscillations.prbEvent_timestamps{prb},1);
    layout.part{prb} = false(nev_prb(prb),numel(chans));
    for c = 1:numel(chans)
        layout.part{prb}(:,c) = oscillations.prbEvent_chParticipation{chans(c)};
    end
end

%which raw-data rows hold the analyzed channels (reorder remaps them, same as oshkosh). Only used to read the 30 kHz data for MUA
if reorder == 1
    rows = newchannelidx(oscillations.chanals);
else
    rows = oscillations.chanals;
end


%% Data PreProcessing: Envelopes, crossings, spectra (and MUA if on), one recording at a time
ds = 30; %30 kHz to 1 kHz, same as oshkosh
fs30 = 30000;
chblock = 16; %channels filtered at once (all CPU threads still get used, much less memory)
psd_f = (0:fs/2)'; %Hz, Welch frequencies (nfft = fs, so 1 Hz apart)
specfit = (psd_f >= spec_range(1) & psd_f <= spec_range(2)) & (psd_f < line_excl(1) | psd_f > line_excl(2)); %freqs used for the peak, the total power and the stim split's 1/f fit
fidx = find(specfit);
nband = size(pow_bands,1);
inband = psd_f >= pow_bands(:,1)' & psd_f < pow_bands(:,2)'; % [freqs x bands] which freqs belong to each band

%design each filter once: bandpass() builds a new one on every call, which was ~40% of its time.
%same filter, run with filtfilt like bandpass() does, so the results are identical
[~,lfp_filt] = bandpass(zeros(1000,1),fq_range,fs,'ImpulseResponse','iir'); %same filter as oshkosh
%line noise notch(es), same as oshkosh
nnotch = size(detect.line_hz,1); %0 = no notch
notch_sos = cell(1,nnotch);
notch_g = cell(1,nnotch);
for i = 1:nnotch
    [z,p,k] = butter(2, detect.line_hz(i,:)/(fs/2), 'stop');
    [notch_sos{i},notch_g{i}] = zp2sos(z,p,k);
end
if MUA == 1
    [~,mua_filt] = bandpass(zeros(30000,1),mua_band,fs30,'ImpulseResponse','iir'); %same filter as NNx_BaseAnalysis
end

%everything per event and channel goes here, filled in file by file
chFeat = cell(1,nprb);
psdEv = cell(1,nprb);
psdRel = cell(1,nprb); %[events x freqs] event spectrum / quiet spectrum, median over channels
bandpow = cell(1,nprb); %[events x bands] log10(event band power / quiet band power), median over channels
bandshare = cell(1,nprb); %[events x bands] band power / total power, median over channels
shank_lag = cell(1,nprb); %[events x shanks] ms each shank trails the reference shank
shank_r = cell(1,nprb); %[events x shanks] Pearson r at that lag
xc_ref = cell(1,nprb); %[events x 1] which shank was the reference
pair_row = cell(1,nprb); %[events x 1] row of the other probe's event it's matched with, NaN = no overlap
probe_lag = cell(1,nprb); %[events x 1] ms, V1 - S1
probe_r = cell(1,nprb);
ev_on = cell(1,nprb); %[events x 1] ms, earliest channel onset
ev_off = cell(1,nprb); %[events x 1] ms, latest channel offset
stim_during = cell(1,nprb);
mua_z_med = cell(1,nprb);
mua_z_sum = cell(1,nprb);
for prb = 1:nprb
    blank = nan(nev_prb(prb),layout.usable(prb)); % [events x channels]
    chFeat{prb} = struct('on',blank,'off',blank,'pk',blank,'pkt',blank,'rise',blank,'decay',blank,'t_centroid',blank,'t_crest',blank, ...
        'amp',blank,'rms',blank,'spikes',blank,'mua_z',blank);
    psdEv{prb} = nan(nev_prb(prb),numel(psd_f));
    psdRel{prb} = nan(nev_prb(prb),numel(psd_f));
    bandpow{prb} = nan(nev_prb(prb),nband);
    bandshare{prb} = nan(nev_prb(prb),nband);
    shank_lag{prb} = nan(nev_prb(prb),layout.nshank(prb));
    shank_r{prb} = nan(nev_prb(prb),layout.nshank(prb));
    xc_ref{prb} = nan(nev_prb(prb),1);
    pair_row{prb} = nan(nev_prb(prb),1);
    probe_lag{prb} = nan(nev_prb(prb),1);
    probe_r{prb} = nan(nev_prb(prb),1);
    ev_on{prb} = nan(nev_prb(prb),1);
    ev_off{prb} = nan(nev_prb(prb),1);
    stim_during{prb} = false(nev_prb(prb),1);
    mua_z_med{prb} = nan(nev_prb(prb),1);
    mua_z_sum{prb} = nan(nev_prb(prb),1);
end
stim_pulses = cell(nfiles,1); %{file} [pulses x 2] ms, first and last ms of each stim (the same ms twice if from a stim file)
stim_source = strings(nfiles,1); %"none" / "stim file" / "TTL"
file_condition = cell(nfiles,1);
rec_s = zeros(nfiles,1);
n_pulses = zeros(nfiles,1);
n_base_bins = nan(nfiles,1);
n_nocross = zeros(1,nprb); %oshkosh channels with no z_thr crossing (left out of everything)
n_mad0 = zeros(1,nprb); %event x channel MUA z's dropped because the baseline MAD was 0
mua_cached = false(nfiles,1); %spike times loaded from the cache instead of filtered

%quiet periods of each recording, what the event spectra get compared with
quietPsd = nan(nch_all,numel(psd_f),nfiles); % [channels x freqs x files] uV^2/Hz, median over the quiet bins / ln 2
quietPow = nan(nch_all,nband,nfiles); % [channels x bands x files] uV^2/Hz, mean over the band's freqs, median over the quiet bins
n_quiet_bins = zeros(nfiles,1);
quiet_time_s = zeros(nfiles,1); %how long the event vs quiet measure takes, printed for each recording

%stim split (V1), filled in file by file
nwf = 9; %window features measured here: peak_z, rms_sum, n_ch, frac_ch, n_shanks, foot_shank_mm, foot_depth_mm, depth_mm, s1_frac
splitRows = cell(nfiles,1); %{file} [splits x 9 + 2*nwf], columns listed where they're filled
splitPsd = cell(nfiles,1); %{file} [splits x freqs x 2 (pre, post)] mean Welch PSD of the window's active channels, uV^2/Hz
splitGroup = strings(nfiles,1); %"normal" / "TTX" / "" (not split)
n_split_id = 0; %running number of the real splits, fake splits point back to one of them

tic
for file = 1:nfiles
    %condition name, same way oshkosh gets it: everything after the last <animal>-
    occurrences = strfind(data_directory{file}, [animal '-']);
    file_condition{file} = data_directory{file}(occurrences(end)+numel(animal)+1:end);

    %saved spike times from an earlier run? only used if they were made from the same channels and MUA settings
    cache_file = [out_dir '\' animal '-' file_condition{file} '-MUAspikes.mat'];
    if MUA == 1 && isfile(cache_file) == true
        mc = load(cache_file);
        mua_cached(file) = isequal(mc.cache_chanals(:),oscillations.chanals(:)) && isequal(mc.cache_band,mua_band) && mc.cache_thresh == MUAthresh;
    end

    %the 1 kHz LFP oshkosh already read (int16 to uV), then empty it so memory drops file by file
    %(this used to read the whole 30 kHz recording a second time, just for the LFP and the TTL)
    lfp = double(rec_data.lfp1k{file})*0.1950; % [channels x ms in recording], uV
    rec_data.lfp1k{file} = [];
    len30 = rec_data.len30{file}; %30 kHz length of each recording piece
    nrec = numel(len30);
    nms = size(lfp,2);
    rec_s(file) = nms/fs;

    %MUA needs the 30 kHz channels, so only then (and with no spike cache) the raw data gets read again, piece by piece
    raw_parts = cell(1,nrec);
    if MUA == 1 && mua_cached(file) == false
        disp(['Features: Recording ' num2str(file) ' of ' num2str(nfiles) ', reading 30 kHz for MUA'])
        session = Session(data_directory{file});
        for i = 1:nrec
            datums = session.recordNodes{1,1}.recordings{1,i}.continuous('Acquisition_Board-100.acquisition_board').samples; % [raw channels x samples] int16, 30 kHz
            raw_parts{i} = datums(rows,:); %still int16, 4x smaller than double
            clear datums %before the next piece comes in
        end
        clear session
    else
        disp(['Features: Recording ' num2str(file) ' of ' num2str(nfiles) ' (1 kHz LFP from oshkosh, no second raw read)'])
    end

    %30 kHz sample -> ms. Each piece was downsampled on its own (keeps samples 1, 31, 61, ...), so the count restarts per piece
    start30 = cumsum([1 len30(1:end-1)]);
    start1k = cumsum([1 ceil(len30(1:end-1)/ds)]);
    s2ms = @(s) start1k(discretize(s,[start30 inf]))' + floor((s - start30(discretize(s,[start30 inf]))')/ds);

    %stim times: none for nostim conditions, else from the NNx_BaseAnalysis stim file, else from the 30 kHz TTL
    stim_file = [stim_directory '\' animal '-' file_condition{file} '-LFP.mat'];
    if any(contains(file_condition{file},nostim_conds)) == true
        stim_pulses{file} = zeros(0,2); %no real stim in this recording, so whatever is on the TTL channel is noise
        stim_source(file) = "none";
    elseif isfile(stim_file) == true
        sf = load(stim_file,'stim_times'); %only the stim times, not the trials
        stim_pulses{file} = [sf.stim_times(:) sf.stim_times(:)]; % [pulses x 2] ms, onsets only, so start = end
        stim_source(file) = "stim file";
        clear sf
    else
        %no stim file: stim pulses from the 30 kHz TTL, half-max, glitches under 10 samples ignored (same as NNx_BaseAnalysis)
        ttl30 = rec_data.ttl30{file}; % [1 x 30 kHz samples]
        ttl_high = ttl30' >= 0.5*max(ttl30); % [samples x 1] true = pulse on
        on30 = find(diff(ttl_high) > 0) + 1; %first high sample of each pulse
        ends30 = find(diff(ttl_high) < 0); %last high sample of each pulse
        last30 = numel(ttl_high)*ones(size(on30)); %if the recording ends mid-pulse
        for i = 1:numel(on30)
            nextend = ends30(find(ends30 >= on30(i),1));
            if isempty(nextend) == false
                last30(i) = nextend;
            end
        end
        keep = (last30 - on30 + 1) >= 10; %real pulses are ~30 samples (1 ms)
        stim_pulses{file} = [s2ms(on30(keep)) s2ms(last30(keep))]; % [pulses x 2] ms
        stim_source(file) = "TTL";
        clear ttl30 ttl_high on30 ends30 last30 keep
    end
    rec_data.ttl30{file} = [];
    n_pulses(file) = size(stim_pulses{file},1);

    %Hilbert envelope of the detection band as a robust z, plus the bandpassed signal in robust SD units (for the RMS sum)
    disp('Features: Bandpass + Hilbert envelopes')
    base = 5000:nms-5000; %baseline stretch, same as oshkosh (leaves out the first/last 5 s)
    z = zeros(nch_all,nms,'single'); % [channels x ms] robust z envelope, single halves the memory
    filtn = zeros(nch_all,nms,'single'); % [channels x ms] bandpassed LFP / its robust SD
    for b = 1:chblock:nch_all
        blk = b:min(b+chblock-1,nch_all);
        %filt = bandpass(lfp(blk,:)',fq_range,fs,'ImpulseResponse','iir');  <- replaced by the filter designed once above, same result
        filt = lfp(blk,:)'; % [ms x channels in block]
        for i = 1:nnotch
            filt = filtfilt(notch_sos{i},notch_g{i},filt); %line noise out first, lfp itself stays un-notched for the spectra
        end
        filt = filtfilt(lfp_filt,filt); %same filter as oshkosh
        env = abs(hilbert(filt)); %amplitude envelope, uV
        env_med = median(env(base,:),1);
        env_sd = median(abs(env(base,:) - env_med),1)/0.6745; %robust SD (MAD/0.6745), same formula as oshkosh
        z(blk,:) = single((env - env_med)./env_sd)';
        filt_sd = median(abs(filt(base,:) - median(filt(base,:),1)),1)/0.6745;
        filtn(blk,:) = single(filt./filt_sd)';
    end
    clear filt env

    %quiet time = ms outside every probe's extended events, outside stims + stim_reach, and away from the recording start/end (detect.edge_s, like oshkosh)
    %(the MUA baseline uses it too)
    disp('Features: Quiet period spectra')
    t_quiet = tic;
    okms = true(1,nms);
    okms([1:detect.edge_s*fs nms-detect.edge_s*fs+1:nms]) = false;
    for q = 1:nprb
        ext = oscillations.prbEvent_ext_timestamps{q}(oscillations.prbEvent_file_index{q} == file,:);
        for r = 1:size(ext,1)
            okms(max(ext(r,1),1):min(ext(r,2),nms)) = false;
        end
    end
    for r = 1:size(stim_pulses{file},1)
        okms(stim_pulses{file}(r,1):min(stim_pulses{file}(r,2) + stim_reach,nms)) = false;
    end

    %cut it into Welch-window long bins, keep the ones that are quiet all the way through
    nbq = floor(nms/welch_ms);
    quietbin = all(reshape(okms(1:nbq*welch_ms),welch_ms,nbq),1); % [1 x bins]
    n_quiet_bins(file) = sum(quietbin);

    %each channel's quiet spectrum and quiet band power: median over the bins, so a few odd bins don't matter
    if any(quietbin) == true %without quiet time this recording's event vs quiet features stay NaN
        for ch = 1:nch_all
            seg = reshape(lfp(ch,1:nbq*welch_ms),welch_ms,nbq); % [ms in bin x bins]
            pq = pwelch(seg(:,quietbin),hann(welch_ms),floor(welch_ms/2),fs,fs); % [freqs x quiet bins] uV^2/Hz, same settings as the events
            %quietPsd(ch,:,file) = median(pq,2)';  <- replaced: at a single frequency the median of one-window spectra sits ln 2 (~0.69x) under the mean
            quietPsd(ch,:,file) = median(pq,2)'/log(2); %log is the natural log, so this puts it at the mean level
            for b = 1:nband
                quietPow(ch,b,file) = median(mean(pq(inband(:,b),:),1));
            end
        end
        clear seg pq
    end
    quiet_time_s(file) = toc(t_quiet);

    %each event of this recording: every taking-part channel's crossings, peak, rise and decay
    disp('Features: Finding crossings in every event')
    for prb = 1:nprb
        chans = layout.chans{prb};
        for ev = find(oscillations.prbEvent_file_index{prb} == file)'
            ps = oscillations.prbEvent_timestamps{prb}(ev,:); %oshkosh's start and stop
            for c = find(layout.part{prb}(ev,:))
                ch = chans(c);
                %this channel's own chEvent(s) inside the probe event
                cts = oscillations.chEvent_timestamps{ch};
                cw = cts(oscillations.chEvent_file_index{ch} == file & cts(:,1) >= ps(1) & cts(:,2) <= ps(2),:);
                cs = min(cw(:,1));
                ce = max(cw(:,2));

                %step out of the chEvent until the envelope is below z_thr on both sides
                k1 = max(cs - chan_pad_ms,1);
                while k1 > 1 && z(ch,k1) >= z_thr
                    k1 = k1 - 1;
                end
                k2 = min(ce + chan_pad_ms,nms);
                while k2 < nms && z(ch,k2) >= z_thr
                    k2 = k2 + 1;
                end

                %local copy as double so sub-ms times keep their precision (single can't hold 3,600,000.37)
                a = max(k1 - walk_ms,1);
                zz = double(z(ch,a:min(k2 + walk_ms,nms)));
                lo = k1 - a + 1;
                hi = k2 - a + 1;
                cs_l = cs - a + 1;
                ce_l = ce - a + 1;

                %stretches above z_thr. Only ones lasting min_run_ms count, shorter ones are blips (e.g. a spike leaking into the 1 kHz LFP)
                above = zz >= z_thr;
                d = diff([false above false]);
                rs = find(d == 1); %first sample of each stretch
                re = find(d == -1) - 1; %last sample of each stretch
                long = re - rs + 1 >= min_run_ms;

                %onset = upward crossing of the first long stretch, offset = downward crossing of the last one, both interpolated between samples
                up = find(long & rs > lo & rs <= ce_l, 1);
                dn = find(long & re >= cs_l & re < hi, 1, 'last');
                if isempty(up) == true || isempty(dn) == true
                    n_nocross(prb) = n_nocross(prb) + 1;
                    continue
                end
                i = rs(up) - 1; %last sample below
                t_on = i + (z_thr - zz(i))/(zz(i+1) - zz(i)); %local sample
                i = re(dn); %last sample above
                t_off = i + (zz(i) - z_thr)/(zz(i) - zz(i+1));
                if t_off <= t_on
                    n_nocross(prb) = n_nocross(prb) + 1;
                    continue
                end

                %peak of the envelope between the crossings
                i1 = ceil(t_on);
                i2 = max(floor(t_off),i1);
                [pk,ip] = max(zz(i1:i2));
                pkt = i1 + ip - 1;

                %rise: last time below 10% of the peak before it, then the first time from there that it reaches 90%
                %(going for the 90% point first would catch little dips near the peak instead of the leading edge)
                lv10 = 0.1*pk;
                lv90 = 0.9*pk;
                rise = NaN;
                j = pkt;
                while j > 1 && zz(j) >= lv10
                    j = j - 1;
                end
                if zz(j) < lv10
                    t10 = j + (lv10 - zz(j))/(zz(j+1) - zz(j));
                    while zz(j) < lv90 %the peak is above 90%, so this always stops
                        j = j + 1;
                    end
                    t90 = (j-1) + (lv90 - zz(j-1))/(zz(j) - zz(j-1));
                    rise = t90 - t10;
                end

                %decay: first time below 10% after the peak, then the last time before that it was still at 90%
                decay = NaN;
                j = pkt;
                while j < numel(zz) && zz(j) >= lv10
                    j = j + 1;
                end
                if zz(j) < lv10
                    t10 = (j-1) + (zz(j-1) - lv10)/(zz(j-1) - zz(j));
                    while zz(j) < lv90
                        j = j - 1;
                    end
                    t90 = j + (zz(j) - lv90)/(zz(j) - zz(j+1));
                    decay = t10 - t90;
                end

                %temporal shape: this channel's envelope between its own z_thr crossings (t_on to t_off), negatives set to 0
                tin = i1:i2; %local samples between the crossings
                ze = max(zz(tin),0);
                t_cen = (sum(ze.*tin)/sum(ze) - t_on)/(t_off - t_on); %when the envelope's weight sits, 0 = at the onset, 0.5 = middle, 1 = at the offset
                t_cre = max(ze)/sqrt(mean(ze.^2)); %1 = flat, higher = one sharp peak

                chFeat{prb}.on(ev,c) = t_on + a - 1; %local to recording ms
                chFeat{prb}.off(ev,c) = t_off + a - 1;
                chFeat{prb}.pk(ev,c) = pk;
                chFeat{prb}.pkt(ev,c) = pkt + a - 1;
                chFeat{prb}.rise(ev,c) = rise; %NaN if the 10% point wasn't reached within walk_ms
                chFeat{prb}.decay(ev,c) = decay;
                chFeat{prb}.t_centroid(ev,c) = t_cen;
                chFeat{prb}.t_crest(ev,c) = t_cre;
            end

            %the combined event: earliest channel onset to latest channel offset
            ok = isnan(chFeat{prb}.on(ev,:)) == false;
            if any(ok) == false
                continue %no channel crossed, so the event gets NaN features
            end
            ev_on{prb}(ev) = min(chFeat{prb}.on(ev,ok));
            ev_off{prb}(ev) = max(chFeat{prb}.off(ev,ok));

            %envelope of each participating shank = mean z of its channels, over the event + xc_pad_ms on both sides,
            %plus xc_max_lag_ms more on both sides so there's data left to shift into
            shk = layout.shank{prb};
            shks = unique(shk(ok)); %participating shanks
            x1 = max(ceil(ev_on{prb}(ev)) - xc_pad_ms, 1 + xc_max_lag_ms); %first and last ms of the reference's stretch
            x2 = min(floor(ev_off{prb}(ev)) + xc_pad_ms, nms - xc_max_lag_ms);
            senv = zeros(numel(shks),x2 - x1 + 1 + 2*xc_max_lag_ms); % [shanks x ms]
            for s = 1:numel(shks)
                senv(s,:) = mean(double(z(chans(ok & shk == shks(s)),x1 - xc_max_lag_ms:x2 + xc_max_lag_ms)),1);
            end

            %reference = the shank whose envelope peaks highest inside the event, its lag is 0 and its r is 1
            inev = (ceil(ev_on{prb}(ev)):floor(ev_off{prb}(ev))) - (x1 - xc_max_lag_ms) + 1; %the event itself, in senv columns
            [~,ir] = max(max(senv(:,inev),[],2));
            xc_ref{prb}(ev) = shks(ir);
            shank_lag{prb}(ev,shks(ir)) = 0;
            shank_r{prb}(ev,shks(ir)) = 1;

            %every other shank: Pearson r with the reference at each shift, keep the best one (also if it's at the limit or low)
            x = senv(ir,xc_max_lag_ms+1:end-xc_max_lag_ms); % [1 x ms] the reference stays put
            nx = numel(x);
            for s = 1:numel(shks)
                if s == ir
                    continue
                end
                y = senv(s,:);
                r = conv(y,flip(x - mean(x)),'valid')./(nx*std(x,1)*movstd(y,[0 nx-1],1,'Endpoints','discard')); % [1 x lags] r at each shift, -xc_max_lag_ms first
                [shank_r{prb}(ev,shks(s)),im] = max(r);
                shank_lag{prb}(ev,shks(s)) = im - 1 - xc_max_lag_ms; %ms, positive = this shank is later than the reference
            end

            %stim during the event: any TTL-high ms from pre_pad_ms before the onset through the offset
            P = stim_pulses{file};
            stim_during{prb}(ev) = any(P(:,1) <= ev_off{prb}(ev) & P(:,2) >= ev_on{prb}(ev) - pre_pad_ms);

            w = ceil(ev_on{prb}(ev)):floor(ev_off{prb}(ev)); %ms inside the combined event
            if numel(w) < 3
                continue %a blip shorter than a few ms, nothing to take a spectrum of
            end

            %max amplitude and RMS of the normalized bandpassed signal over the combined event, each channel
            for c = find(ok)
                x = double(filtn(chans(c),w)); % [1 x ms in event] robust SD units
                tp = find(diff(sign(diff(x))) ~= 0) + 1; %every positive and negative peak, in order
                chFeat{prb}.amp(ev,c) = max([NaN abs(diff(x(tp)))]); %biggest difference between neighboring peaks, NaN if there are fewer than 2
                chFeat{prb}.rms(ev,c) = sqrt(mean(x.^2));
            end

            %mean Welch PSD of the taking-part channels, unfiltered 1 kHz LFP (so the bandpass edges don't bend the spectrum)
            nwin = min(welch_ms,numel(w));
            pxx = pwelch(lfp(chans(ok),w)',hann(nwin),floor(nwin/2),fs,fs); % [freqs x channels] uV^2/Hz
            psdEv{prb}(ev,:) = mean(pxx,2)';

            %band share: each band's part of the channel's total power in spec_range (minus mains), median over channels
            for b = 1:nband
                bandshare{prb}(ev,b) = median(sum(pxx(inband(:,b),:),1)./sum(pxx(specfit,:),1));
            end

            %event vs quiet: each channel against its own quiet periods in this recording, median over channels
            t_quiet = tic;
            psdRel{prb}(ev,:) = median(pxx./quietPsd(chans(ok),:,file)',2)'; %for the peak frequency and width
            for b = 1:nband
                bandpow{prb}(ev,b) = median(log10(mean(pxx(inband(:,b),:),1)./quietPow(chans(ok),b,file)'));
            end
            quiet_time_s(file) = quiet_time_s(file) + toc(t_quiet);
        end
    end
    fprintf('Features: event vs quiet band power took %.2f seconds (recording %d, %d quiet bins)\n', quiet_time_s(file), file, n_quiet_bins(file));

    %V1 vs S1: match every event with the other probe's event it overlaps most, then cross-correlate the two probes' envelopes
    if v1_prb <= nprb && s1_prb <= nprb && v1_prb ~= s1_prb
        for prb = [v1_prb s1_prb]
            if prb == v1_prb
                oth = s1_prb;
            else
                oth = v1_prb;
            end
            cand = find(oscillations.prbEvent_file_index{oth} == file & isnan(ev_on{oth}) == false); %the other probe's events in this recording
            for ev = find(oscillations.prbEvent_file_index{prb} == file & isnan(ev_on{prb}) == false)'
                ov = min(ev_off{oth}(cand),ev_off{prb}(ev)) - max(ev_on{oth}(cand),ev_on{prb}(ev)); %overlap of each, ms (negative = none)
                if any(ov > 0) == false
                    continue %no partner
                end
                [~,ib] = max(ov);
                pair_row{prb}(ev) = cand(ib);
                pr = zeros(1,nprb); %this pair's event row on each probe
                pr(prb) = ev;
                pr(oth) = cand(ib);

                %each probe's envelope = mean z of its participating channels, over the union of both events + room to shift
                x1 = max(ceil(min(ev_on{prb}(ev),ev_on{oth}(cand(ib)))), 1 + xc_max_lag_ms);
                x2 = min(floor(max(ev_off{prb}(ev),ev_off{oth}(cand(ib)))), nms - xc_max_lag_ms);
                chV = layout.chans{v1_prb}(isnan(chFeat{v1_prb}.on(pr(v1_prb),:)) == false);
                chS = layout.chans{s1_prb}(isnan(chFeat{s1_prb}.on(pr(s1_prb),:)) == false);
                x = mean(double(z(chS,x1:x2)),1); %S1 stays put, V1 gets shifted, so positive = V1 later
                y = mean(double(z(chV,x1 - xc_max_lag_ms:x2 + xc_max_lag_ms)),1);
                nx = numel(x);
                r = conv(y,flip(x - mean(x)),'valid')./(nx*std(x,1)*movstd(y,[0 nx-1],1,'Endpoints','discard')); % [1 x lags] same as for the shanks
                [probe_r{prb}(ev),im] = max(r);
                probe_lag{prb}(ev) = im - 1 - xc_max_lag_ms;
            end
        end
    end

    %stim split (V1 only): a stim that lands inside a V1 event (onset_ms to offset_ms, no pad), its window before vs after the stim,
    %plus fake splits in this recording's non-stim V1 events at the same time into the event (how much an event changes on its own)
    splitRows{file} = zeros(0,9 + 2*nwf);
    splitPsd{file} = zeros(0,numel(psd_f),2);
    if v1_prb <= nprb && contains(file_condition{file},split_conds,'IgnoreCase',true) == true
        disp('Features: Stim split windows (V1)')
        if contains(file_condition{file},ttx_tag,'IgnoreCase',true) == true
            splitGroup(file) = "TTX";
        else
            splitGroup(file) = "normal";
        end
        st = stim_pulses{file}(:,1); %stim onsets, ms
        evs = find(oscillations.prbEvent_file_index{v1_prb} == file & isnan(ev_on{v1_prb}) == false); %this recording's V1 events with a crossing
        on = ev_on{v1_prb}(evs);
        off = ev_off{v1_prb}(evs);

        %real splits: the first stim inside each event
        sl = zeros(0,6); % [splits x 6] event row, kind (1 = stim, 0 = fake), split id, split ms, t_in ms, stims inside
        for i = 1:numel(evs)
            inside = st(st >= on(i) & st <= off(i));
            if isempty(inside) == false
                n_split_id = n_split_id + 1;
                sl(end+1,:) = [evs(i) 1 n_split_id inside(1) inside(1) - on(i) numel(inside)]; %#ok<SAGROW>
            end
        end

        %fake splits: non-stim events (no stim from stim_reach before the onset through split_win_ms past the offset),
        %split at each real t_in if they lasted longer than it, so the fake stim is inside the event too
        nostim = true(numel(evs),1);
        for i = 1:numel(evs)
            nostim(i) = any(st >= on(i) - stim_reach & st <= off(i) + split_win_ms) == false;
        end
        nreal = size(sl,1);
        for h = 1:nreal
            fk = find(nostim & off - on > sl(h,5));
            sl = [sl; evs(fk) zeros(numel(fk),1) sl(h,3)*ones(numel(fk),1) on(fk) + sl(h,5) sl(h,5)*ones(numel(fk),1) nan(numel(fk),1)]; %#ok<AGROW>
        end

        %S1 events of this recording, for the share of each window S1 is in an event
        if s1_prb <= nprb
            s1sel = oscillations.prbEvent_file_index{s1_prb} == file & isnan(ev_on{s1_prb}) == false;
            s1on = ev_on{s1_prb}(s1sel); % [S1 events x 1] ms
            s1off = ev_off{s1_prb}(s1sel);
        end

        %pre and post window features of every split
        ns = size(sl,1);
        chV = layout.chans{v1_prb};
        shV = layout.shank{v1_prb};
        rowV = layout.row{v1_prb};
        depV = layout.depth_mm{v1_prb};
        nwin = min(welch_ms,split_win_ms);
        feat = nan(ns,nwf,2); % [splits x window features x pre/post]
        psdw = nan(ns,numel(psd_f),2); % [splits x freqs x pre/post]
        for s = 1:ns
            s0 = round(sl(s,4)); %first ms of the post window
            for wdw = 1:2
                idx = s0 - split_win_ms + (wdw-1)*split_win_ms + (0:split_win_ms-1); %pre = s0-W..s0-1, post = s0..s0+W-1
                if idx(1) < 1 || idx(end) > nms
                    continue %window runs off the recording, stays NaN
                end
                zw = double(z(chV,idx)); % [V1 channels x window ms] robust z envelope

                %active channel = a stretch above z_thr lasting min_run_ms inside the window (same rule as the crossings)
                act = false(1,numel(chV));
                for c = 1:numel(chV)
                    d = diff([false zw(c,:) >= z_thr false]);
                    act(c) = any(find(d == -1) - find(d == 1) >= min_run_ms);
                end

                %biggest positive to negative peak difference of each channel in the window (same as feature 8)
                amp = nan(1,numel(chV));
                for c = 1:numel(chV)
                    x = double(filtn(chV(c),idx));
                    tp = find(diff(sign(diff(x))) ~= 0) + 1; %every positive and negative peak, in order
                    amp(c) = max([NaN abs(diff(x(tp)))]);
                end

                %amplitude and participation, like features 5-9 but over the window
                %feat(s,1,wdw) = max(zw(:)); %peak_z  <- replaced: envelope peak, now the positive to negative peak difference
                feat(s,1,wdw) = max(amp); %peak_z
                feat(s,2,wdw) = sum(sqrt(mean(double(filtn(chV(act),idx)).^2,2))); %rms_sum, 0 if no channel is active
                feat(s,3,wdw) = sum(act); %n_ch
                feat(s,4,wdw) = sum(act)/layout.usable(v1_prb); %frac_ch
                feat(s,5,wdw) = numel(unique(shV(act))); %n_shanks
                if any(act) == true
                    feat(s,6,wdw) = (max(shV(act)) - min(shV(act)))*shank_pitch; %foot_shank_mm
                    feat(s,7,wdw) = (max(rowV(act)) - min(rowV(act)))*depth_pitch; %foot_depth_mm
                    pkc = max(zw(act,:),[],2)'; %peak z of each active channel
                    feat(s,8,wdw) = sum(pkc.*depV(act))/sum(pkc); %depth_mm, peak-z weighted depth of the active channels

                    %mean Welch PSD of the active channels, unfiltered LFP (the 1/f fit comes in the stim split section)
                    pxx = pwelch(lfp(chV(act),idx)',hann(nwin),floor(nwin/2),fs,fs); % [freqs x channels] uV^2/Hz
                    psdw(s,:,wdw) = mean(pxx,2)';
                end

                %share of the window the S1 probe is inside one of its events
                if s1_prb <= nprb
                    feat(s,9,wdw) = mean(any(idx >= s1on & idx <= s1off,1)); %s1_frac
                end
            end
        end

        %columns: file, event row, kind, split id, split ms, t_in ms, stims inside, remaining ms, ends in post, pre features, post features
        remaining = ev_off{v1_prb}(sl(:,1)) - sl(:,4); %ms of the event left after the split
        splitRows{file} = [file*ones(ns,1) sl remaining double(remaining <= split_win_ms) feat(:,:,1) feat(:,:,2)];
        splitPsd{file} = psdw;
        clear zw feat psdw
    end
    clear z filtn lfp pxx

    %MUA: threshold crossings of the 300-6000 Hz signal, then each event's rate as a z against quiet baseline bins
    if MUA == 1
        if mua_cached(file) == true
            %spike times saved by an earlier run
            if mc.cache_nms ~= nms
                error(['The MUA spike cache ' cache_file ' is from a recording of a different length. Delete it and run again.'])
            end
            disp('MUA: Loading saved spike times')
            spk = mc.spk;
        else
            %raw30 = horzcat(raw_parts{:}); % [channels x 30 kHz samples] int16  <- replaced: with more than one piece this held the 30 kHz data twice (~55 GB for an hour of 128 ch)
            %fill one int16 array piece by piece, emptying each piece as it goes in, so the 30 kHz data is only in memory once
            raw30 = zeros(nch_all,sum(len30),'int16'); % [channels x 30 kHz samples]
            for i = 1:nrec
                raw30(:,start30(i):start30(i)+len30(i)-1) = raw_parts{i};
                raw_parts{i} = [];
            end
            clear raw_parts
            spk = cell(nch_all,1); %{channel} [spikes x 1] ms of each threshold crossing
            for b = 1:chblock:nch_all
                blk = b:min(b+chblock-1,nch_all);
                disp(['MUA: Filtering and finding spikes on channels ' num2str(blk(1)) '-' num2str(blk(end))])
                %data_band = bandpass(double(raw30(blk,:)')*0.1950,mua_band,fs30,'ImpulseResponse','iir');  <- replaced by the filter designed once above, same result, ~1.7x faster
                data_band = filtfilt(mua_filt,double(raw30(blk,:)')*0.1950); % [samples x channels in block], uV
                MADb = -median(abs(data_band - median(data_band,1))/0.6745,1); %negative MAD of each channel, same as NNx_BaseAnalysis
                for c = 1:numel(blk)
                    over = data_band(:,c) <= MADb(c)*MUAthresh;
                    spk{blk(c)} = s2ms(find(diff(over) > 0) + 1); %crossing onsets, 30 kHz sample to ms
                end
            end
            clear raw30 data_band over

            %save the spike times so the next run can skip all that
            cache_chanals = oscillations.chanals;
            cache_band = mua_band;
            cache_thresh = MUAthresh;
            cache_nms = nms;
            save(cache_file,'spk','cache_chanals','cache_band','cache_thresh','cache_nms');
        end
        clear mc

        %baseline = the quiet time found above (okms), in mua_base_ms bins
        nb = floor(nms/mua_base_ms);
        okbin = all(reshape(okms(1:nb*mua_base_ms),mua_base_ms,nb),1); %bins that are baseline all the way through
        n_base_bins(file) = sum(okbin);
        edges = 0.5 + (0:nb)*mua_base_ms;
        baseRate = zeros(sum(okbin),nch_all); % [baseline bins x channels] spikes/s
        for ch = 1:nch_all
            cnt = histcounts(spk{ch},edges);
            baseRate(:,ch) = cnt(okbin)'/(mua_base_ms/1000);
        end

        %each event: per channel z (then median), and the z of all taking-part channels' spikes summed
        for prb = 1:nprb
            chans = layout.chans{prb};
            for ev = find(oscillations.prbEvent_file_index{prb} == file & isnan(ev_on{prb}) == false)'
                ok = find(isnan(chFeat{prb}.on(ev,:)) == false);
                dur_s = (ev_off{prb}(ev) - ev_on{prb}(ev))/1000;
                cnt = zeros(1,numel(ok));
                for k = 1:numel(ok)
                    st = spk{chans(ok(k))};
                    cnt(k) = sum(st >= ev_on{prb}(ev) & st <= ev_off{prb}(ev));
                end
                chFeat{prb}.spikes(ev,ok) = cnt;

                br = baseRate(:,chans(ok)); % [baseline bins x taking-part channels]
                bmed = median(br,1);
                bmad = 1.4826*median(abs(br - bmed),1); %robust SD
                zc = (cnt/dur_s - bmed)./bmad;
                zc(bmad == 0) = NaN; %quiet channel, no spread in its baseline
                n_mad0(prb) = n_mad0(prb) + sum(bmad == 0);
                chFeat{prb}.mua_z(ev,ok) = zc;
                mua_z_med{prb}(ev) = median(zc,'omitnan');

                bs = sum(br,2); %summed baseline rate of the same channels
                bsmad = 1.4826*median(abs(bs - median(bs)));
                if bsmad > 0
                    mua_z_sum{prb}(ev) = (sum(cnt)/dur_s - median(bs))/bsmad;
                end
            end
        end
        clear spk baseRate okms
    end
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);
fprintf('of which event vs quiet band power: %.2f seconds\n', sum(quiet_time_s));


%% Data PreProcessing: Event features
%one struct of [events x 1] columns per probe, turned into a table at the end
ef = cell(1,nprb);
pow_names = cell(1,nband); %column name of each band, e.g. bandpow_4_8 (event vs quiet)
share_names = cell(1,nband); %and bandshare_4_8 (share of the total power)
for b = 1:nband
    pow_names{b} = sprintf('bandpow_%d_%d',pow_bands(b,1),pow_bands(b,2));
    share_names{b} = sprintf('bandshare_%d_%d',pow_bands(b,1),pow_bands(b,2));
end
for prb = 1:nprb
    nev = nev_prb(prb);
    F = chFeat{prb};
    shank = layout.shank{prb};
    row = layout.row{prb};
    depth = layout.depth_mm{prb};

    %reshape so a probe with no events (oshkosh leaves those as []) still gives proper empty columns
    ts = reshape(oscillations.prbEvent_timestamps{prb},[],2);
    E = struct();
    E.file = reshape(oscillations.prbEvent_file_index{prb},[],1);
    E.condition = string(reshape(oscillations.prbEvent_condition{prb},[],1));
    E.event = reshape(oscillations.prbEvent_index{prb},[],1);
    E.osh_start = ts(:,1);
    E.osh_stop = ts(:,2);
    E.onset_ms = ev_on{prb};
    E.offset_ms = ev_off{prb};
    E.dur_ms = ev_off{prb} - ev_on{prb};
    E.iei_ms = nan(nev,1);
    E.rise_ms = nan(nev,1);
    E.decay_ms = nan(nev,1);
    E.rise_med_ms = nan(nev,1);
    E.decay_med_ms = nan(nev,1);
    E.t_centroid = nan(nev,1);
    E.t_crest = nan(nev,1);
    E.n_ch = zeros(nev,1);
    E.frac_ch = zeros(nev,1);
    E.n_shanks = zeros(nev,1);
    E.foot_shank_mm = nan(nev,1);
    E.foot_depth_mm = nan(nev,1);
    E.shank_centroid_mm = nan(nev,1);
    E.depth_centroid_mm = nan(nev,1);
    E.spatial_crest = nan(nev,1);
    E.peak_z = nan(nev,1);
    E.rms_sum = nan(nev,1);
    E.peak_hz = nan(nev,1);
    E.hm_width_oct = nan(nev,1);
    %both band power measures, already per event
    for b = 1:nband
        E.(pow_names{b}) = bandpow{prb}(:,b);
    end
    for b = 1:nband
        E.(share_names{b}) = bandshare{prb}(:,b);
    end
    E.shank_onset_ms = nan(nev,layout.nshank(prb)); % [events x shanks]
    E.shank_lag_ms = shank_lag{prb}; % [events x shanks]
    E.shank_xc_r = shank_r{prb}; % [events x shanks]
    E.shank_xc_r_med = nan(nev,1);
    E.n_xc_shanks = sum(shank_r{prb} >= xc_min_r,2); %the reference (r = 1) counts too
    E.shank_lag_range_ms = nan(nev,1);
    E.curvature = nan(nev,1);
    E.velocity_mm_ms = nan(nev,1);
    E.velocity_r2 = nan(nev,1);
    E.earliest_interior = nan(nev,1);
    E.n_init_shanks = nan(nev,1);
    E.last_shank = nan(nev,1);
    E.source_depth_mm = nan(nev,1);
    E.other_overlap = nan(nev,1); %filled in the cross-probe section
    E.probe_lag_ms = probe_lag{prb};
    E.probe_lag_r = probe_r{prb};
    E.probe_lag_ok = probe_r{prb} >= xc_min_r; %also false without a matched event
    E.probe_onset_diff_ms = nan(nev,1);
    E.probe_state = repmat("n/a",nev,1);
    E.simultaneous = nan(nev,1);
    E.mua_z_med = mua_z_med{prb};
    E.mua_z_sum = mua_z_sum{prb};
    E.stim_during = stim_during{prb};
    E.prop_label = repmat("no crossing",nev,1);

    for ev = 1:nev
        ok = isnan(F.on(ev,:)) == false; %taking part, with crossings
        if any(ok) == false
            continue
        end

        %1-2 timing: inter-event interval from the previous event in the same recording
        prev = find(E.file == E.file(ev) & E.onset_ms < E.onset_ms(ev));
        if isempty(prev) == true
            E.iei_ms(ev) = E.onset_ms(ev) - 1; %first event: from the recording start (ms 1)
        else
            [~,ip] = max(E.onset_ms(prev));
            E.iei_ms(ev) = E.onset_ms(ev) - E.offset_ms(prev(ip));
        end

        %8 max amplitude: biggest positive to negative peak difference on any taking-part channel
        E.peak_z(ev) = max(F.amp(ev,ok));

        %3-4 rise and decay: on the channel with the largest envelope, and the median over channels
        pkrow = F.pk(ev,:);
        pkrow(ok == false) = -inf;
        %[E.peak_z(ev),ipk] = max(pkrow); %8 peak normalized amplitude  <- replaced: envelope peak, now the peak difference above
        [~,ipk] = max(pkrow);
        E.rise_ms(ev) = F.rise(ev,ipk);
        E.decay_ms(ev) = F.decay(ev,ipk);
        E.rise_med_ms(ev) = median(F.rise(ev,ok),'omitnan');
        E.decay_med_ms(ev) = median(F.decay(ev,ok),'omitnan');

        %temporal shape: median over channels
        E.t_centroid(ev) = median(F.t_centroid(ev,ok));
        E.t_crest(ev) = median(F.t_crest(ev,ok));

        %5-7 participation and footprint
        E.n_ch(ev) = sum(ok);
        E.frac_ch(ev) = sum(ok)/layout.usable(prb);
        shks = unique(shank(ok)); %participating shanks, low to high
        nsh = numel(shks);
        E.n_shanks(ev) = nsh;
        E.foot_shank_mm(ev) = (max(shank(ok)) - min(shank(ok)))*shank_pitch;
        E.foot_depth_mm(ev) = (max(row(ok)) - min(row(ok)))*depth_pitch;

        %where the event sits on the probe and how focal it is, each channel weighted by its envelope peak
        pk = F.pk(ev,ok); % [1 x taking-part channels] robust z
        E.shank_centroid_mm(ev) = sum(pk.*(shank(ok)-1)*shank_pitch)/sum(pk);
        E.depth_centroid_mm(ev) = sum(pk.*depth(ok))/sum(pk);
        E.spatial_crest(ev) = max(pk)/sqrt(mean(pk.^2)); %1 = the same on every channel (or only 1 channel), higher = one hotspot

        %9 RMS sum
        E.rms_sum(ev) = sum(F.rms(ev,ok));

        %10-11 spectral: peak of the event / quiet spectrum, half-max width of the power above quiet
        %the 1/f fit to the event's own spectrum is replaced: a strong rhythm bends that line and hides part of itself
        %Pw = psdEv{prb}(ev,:)';
        %pf = polyfit(log10(psd_f(specfit)),log10(Pw(specfit)),1);
        %fitlog = polyval(pf,log10(psd_f));
        %res = log10(Pw) - fitlog;
        %[~,ip] = max(res(specfit));
        %R = Pw - 10.^fitlog; %power above the fit, linear
        %E.(pow_names{b})(ev) = log10(mean(Pw(inb))/mean(10.^fitlog(inb))); %band power, now from the recording loop
        R = psdRel{prb}(ev,:)' - 1; % [freqs x 1] power above quiet, in multiples of the quiet power
        if any(isnan(R(specfit))) == false %NaN = event too short for a spectrum, or a recording without quiet time
            [~,ip] = max(R(specfit));
            E.peak_hz(ev) = psd_f(fidx(ip));
            half = R(fidx(ip))/2;
            %walk down and up from the peak over the specfit freqs until it drops below half, interpolate on log2 f
            fl = NaN;
            for k = ip-1:-1:1
                if R(fidx(k)) < half
                    f1 = log2(psd_f(fidx(k)));
                    f2 = log2(psd_f(fidx(k+1)));
                    fl = 2^(f1 + (half - R(fidx(k)))/(R(fidx(k+1)) - R(fidx(k)))*(f2 - f1));
                    break
                end
            end
            fu = NaN;
            for k = ip+1:numel(fidx)
                if R(fidx(k)) < half
                    f1 = log2(psd_f(fidx(k-1)));
                    f2 = log2(psd_f(fidx(k)));
                    fu = 2^(f1 + (R(fidx(k-1)) - half)/(R(fidx(k-1)) - R(fidx(k)))*(f2 - f1));
                    break
                end
            end
            E.hm_width_oct(ev) = log2(fu/fl); %NaN if a side never dropped below half inside spec_range
        end

        %17 last active shank: latest z_thr offset, over every participating shank
        Toff = zeros(nsh,1);
        for s = 1:nsh
            Toff(s) = max(F.off(ev,ok & shank == shks(s)));
        end
        [~,il] = max(Toff);
        E.last_shank(ev) = shks(il);

        %12 shank onsets (z_thr crossings), only for the initiating shanks and the source depth
        Ton = zeros(1,nsh); %onset of each participating shank, ms
        for s = 1:nsh
            Ton(s) = min(F.on(ev,ok & shank == shks(s)));
        end
        E.shank_onset_ms(ev,shks) = Ton;
        [T0,ie] = min(Ton);

        %16 initiating shanks
        E.n_init_shanks(ev) = sum(Ton - T0 <= init_tol_ms);

        %18 laminar source depth: earliest contacts on the earliest shank, weighted by their peak z
        src = ok & shank == shks(ie) & F.on(ev,:) - T0 <= init_tol_ms;
        E.source_depth_mm(ev) = sum(F.pk(ev,src).*depth(src))/sum(F.pk(ev,src));

        %how alike the shanks' envelopes are: median r of every participating shank but the reference (its 1 would inflate it), low ones included
        others = shks(shks ~= xc_ref{prb}(ev));
        E.shank_xc_r_med(ev) = median(E.shank_xc_r(ev,others)); %NaN with 1 shank

        %timing between shanks: cross-correlation lags, only of the shanks that correlate well enough (the reference always does)
        pshks = find(E.shank_xc_r(ev,:) >= xc_min_r); %passing shanks, low to high
        npsh = numel(pshks);
        T = E.shank_lag_ms(ev,pshks)'; %ms after the reference shank
        X = (pshks(:)-1)*shank_pitch; %shank position, mm
        E.shank_lag_range_ms(ev) = max(T) - min(T); %0 with 1 shank

        %13-14 curvature and velocity. 1 shank or near-simultaneous lags: all 0. 2 shanks: curvature 0, velocity = slope
        if npsh == 1 || max(T) - min(T) < curv_min_range_ms
            E.curvature(ev) = 0;
            E.velocity_mm_ms(ev) = 0;
            E.velocity_r2(ev) = 0;
        else
            pv = polyfit(T,X,1); %X = a + v*T, so v is mm/ms, positive = toward higher shanks
            E.velocity_mm_ms(ev) = pv(1);
            E.velocity_r2(ev) = 1 - sum((X - polyval(pv,T)).^2)/sum((X - mean(X)).^2);
            if npsh == 2
                E.curvature(ev) = 0;
            else
                pc = polyfit(X,T,2); %T = p2*X^2 + p1*X + p0
                E.curvature(ev) = pc(1)*(max(X) - min(X))^2/max(max(T) - min(T),1);
            end
        end

        %15 earliest shank interior, and latest for the converging label. Lags are whole ms, so shanks can tie:
        %interior only if neither the first nor the last passing shank shares the earliest (latest) lag
        E.earliest_interior(ev) = double(T(1) > min(T) && T(end) > min(T));
        latest_interior = T(1) < max(T) && T(end) < max(T);

        %propagation label, only with enough shanks
        if npsh < min_shanks_label
            E.prop_label(ev) = "too few shanks";
        elseif abs(E.curvature(ev)) <= curv_lin_max && E.velocity_r2(ev) >= r2_lin_min
            E.prop_label(ev) = "linear";
        elseif E.curvature(ev) > 0 && E.earliest_interior(ev) == 1
            E.prop_label(ev) = "diverging";
        %elseif E.curvature(ev) < 0 && E.earliest_interior(ev) == 0  <- replaced: also caught waves that speed up or slow down along the shanks
        elseif E.curvature(ev) < 0 && latest_interior == true %a converging wave ends in the middle
            E.prop_label(ev) = "converging";
        else
            E.prop_label(ev) = "other";
        end
    end
    ef{prb} = E;
end


%% Data PreProcessing: Cross-probe overlap and lag
%only when both the V1 and the S1 probe were analyzed, otherwise these stay NaN / "n/a"
if v1_prb <= nprb && s1_prb <= nprb && v1_prb ~= s1_prb
    areaname = strings(1,nprb);
    areaname(v1_prb) = "V1";
    areaname(s1_prb) = "S1";
    for prb = [v1_prb s1_prb]
        if prb == v1_prb
            oth = s1_prb;
        else
            oth = v1_prb;
        end
        E = ef{prb};
        O = ef{oth};
        for ev = find(isnan(E.onset_ms) == false)'
            %the other probe's events in the same recording, clipped to this event
            cand = find(O.file == E.file(ev) & isnan(O.onset_ms) == false);
            ov = min(O.offset_ms(cand),E.offset_ms(ev)) - max(O.onset_ms(cand),E.onset_ms(ev)); %overlap of each, ms (negative = none)

            %19 fraction of this event covered by the other probe's events (merge them first so nothing counts twice)
            seg = [max(O.onset_ms(cand(ov > 0)),E.onset_ms(ev)) min(O.offset_ms(cand(ov > 0)),E.offset_ms(ev))];
            seg = sortrows(seg,1);
            covered = 0;
            if isempty(seg) == false
                cur = seg(1,:);
                for r = 2:size(seg,1)
                    if seg(r,1) <= cur(2)
                        cur(2) = max(cur(2),seg(r,2));
                    else
                        covered = covered + cur(2) - cur(1);
                        cur = seg(r,:);
                    end
                end
                covered = covered + cur(2) - cur(1);
            end
            E.other_overlap(ev) = covered/E.dur_ms(ev);

            %20 the other probe's event with the most overlap (matched in the recording loop, where probe_lag_ms was measured)
            ib = pair_row{prb}(ev);
            if isnan(ib) == false
                %difference of the z_thr onsets, for comparison, always V1 - S1
                if prb == v1_prb
                    E.probe_onset_diff_ms(ev) = E.onset_ms(ev) - O.onset_ms(ib);
                else
                    E.probe_onset_diff_ms(ev) = O.onset_ms(ib) - E.onset_ms(ev);
                end
                E.probe_state(ev) = "both";
                E.simultaneous(ev) = double(abs(E.probe_lag_ms(ev)) <= 1 && E.probe_lag_ok(ev) == true);
            else
                E.probe_state(ev) = areaname(prb) + " only";
                E.simultaneous(ev) = 0;
            end
        end
        ef{prb} = E;
    end
end


%% Data PreProcessing: Stim split features (V1)
%the window spectra still get a 1/f fit to themselves (features 10-11 now compare with quiet periods instead), then every split becomes one table row
sp = vertcat(splitRows{:}); % [splits x 9 + 2*nwf]
psd_sp = cat(1,splitPsd{:}); % [splits x freqs x 2 (pre, post)]
nsp = size(sp,1);
sp_hz = nan(nsp,2); % [splits x pre/post] peak_hz
sp_width = nan(nsp,2); % [splits x pre/post] hm_width_oct
for s = 1:nsp
    for wdw = 1:2
        Pw = psd_sp(s,:,wdw)';
        if any(isnan(Pw)) == true
            continue %no active channel in that window
        end

        %1/f fit in log-log, peak of what's left, half-max width in linear power
        pf = polyfit(log10(psd_f(specfit)),log10(Pw(specfit)),1);
        fitlog = polyval(pf,log10(psd_f));
        res = log10(Pw) - fitlog;
        [~,ip] = max(res(specfit));
        sp_hz(s,wdw) = psd_f(fidx(ip));
        R = Pw - 10.^fitlog; %power above the fit, linear
        half = R(fidx(ip))/2;
        fl = NaN;
        for k = ip-1:-1:1
            if R(fidx(k)) < half
                f1 = log2(psd_f(fidx(k)));
                f2 = log2(psd_f(fidx(k+1)));
                fl = 2^(f1 + (half - R(fidx(k)))/(R(fidx(k+1)) - R(fidx(k)))*(f2 - f1));
                break
            end
        end
        fu = NaN;
        for k = ip+1:numel(fidx)
            if R(fidx(k)) < half
                f1 = log2(psd_f(fidx(k-1)));
                f2 = log2(psd_f(fidx(k)));
                fu = 2^(f1 + (R(fidx(k-1)) - half)/(R(fidx(k-1)) - R(fidx(k)))*(f2 - f1));
                break
            end
        end
        sp_width(s,wdw) = log2(fu/fl); %NaN if a side never dropped below half inside spec_range
    end
end

%one row per split
split_feats = {'peak_z','rms_sum','n_ch','frac_ch','n_shanks','foot_shank_mm','foot_depth_mm','depth_mm','s1_frac'}; %same order as the nwf columns
cond_all = string(file_condition);
stimSplit = table();
stimSplit.file = sp(:,1);
stimSplit.condition = cond_all(sp(:,1));
stimSplit.group = splitGroup(sp(:,1));
stimSplit.kind = repmat("fake",nsp,1);
stimSplit.kind(sp(:,3) == 1) = "stim";
stimSplit.ev_row = sp(:,2); %row of eventFeatures{v1_prb}
stimSplit.split_id = sp(:,4); %real split: its own id, fake split: the id of the real split it copies t_in from
stimSplit.split_ms = sp(:,5); %stim onset (or fake one), ms in the recording
stimSplit.t_in_ms = sp(:,6); %split - event onset
stimSplit.n_stim_inside = sp(:,7); %NaN for fake splits
stimSplit.remaining_ms = sp(:,8); %event offset - split
stimSplit.ends_in_post = sp(:,9); %1 = the event ended inside the post window
for f = 1:nwf
    stimSplit.(['pre_' split_feats{f}]) = sp(:,9 + f);
    stimSplit.(['post_' split_feats{f}]) = sp(:,9 + nwf + f);
end
stimSplit.pre_peak_hz = sp_hz(:,1);
stimSplit.post_peak_hz = sp_hz(:,2);
stimSplit.pre_hm_width_oct = sp_width(:,1);
stimSplit.post_hm_width_oct = sp_width(:,2);

%per recording counts for the report
splitReport = table((1:nfiles)',cond_all,splitGroup,zeros(nfiles,1),zeros(nfiles,1),nan(nfiles,3), ...
    'VariableNames',{'file','condition','group','n_stim_splits','n_fake_splits','t_in_q25_med_q75_ms'});
for file = 1:nfiles
    isstim = stimSplit.file == file & stimSplit.kind == "stim";
    splitReport.n_stim_splits(file) = sum(isstim);
    splitReport.n_fake_splits(file) = sum(stimSplit.file == file & stimSplit.kind == "fake");
    if any(isstim) == true
        splitReport.t_in_q25_med_q75_ms(file,:) = prctile(stimSplit.t_in_ms(isstim),[25 50 75]);
    end
end
clear sp psd_sp


%% Data Extraction: Feature tables and save
eventFeatures = cell(1,nprb);
for prb = 1:nprb
    eventFeatures{prb} = struct2table(ef{prb});
end

fileReport = table((1:nfiles)', string(file_condition), rec_s, n_pulses, stim_source, n_base_bins, mua_cached, n_quiet_bins, quiet_time_s, ...
    'VariableNames', {'file','condition','rec_s','n_stim_pulses','stim_source','n_mua_base_bins','mua_cached','n_quiet_bins','quiet_time_s'});
featureReport = table(probes(:), nev_prb(:), zeros(nprb,1), zeros(nprb,1), n_nocross(:), n_mad0(:), zeros(nprb,1), zeros(nprb,1), ...
    'VariableNames', {'probe','n_events','n_no_crossing','n_too_few_shanks','n_ch_no_crossing','n_mua_mad0','n_spec_width_nan','n_near_simul'});
for prb = 1:nprb
    E = ef{prb};
    featureReport.n_near_simul(prb) = sum(E.n_xc_shanks >= 2 & E.shank_lag_range_ms < curv_min_range_ms);
    featureReport.n_no_crossing(prb) = sum(isnan(E.onset_ms));
    featureReport.n_too_few_shanks(prb) = sum(E.prop_label == "too few shanks");
    featureReport.n_spec_width_nan(prb) = sum(isnan(E.hm_width_oct) & isnan(E.onset_ms) == false);
end

%how did the envelope cross-correlation go? one row per probe and recording, plus one for all recordings together (file 0)
range_pcts = [5 10 25 50 75 90 95]; %percentiles for the r's and the lag ranges
nrow = nprb*(nfiles+1);
xcReport = table(zeros(nrow,1),zeros(nrow,1),strings(nrow,1),zeros(nrow,1),zeros(nrow,1),zeros(nrow,1),zeros(nrow,1),zeros(nrow,1),zeros(nrow,1), ...
    zeros(nrow,1),zeros(nrow,1),nan(nrow,1),nan(nrow,numel(range_pcts)),nan(nrow,numel(range_pcts)),nan(nrow,numel(range_cuts)), ...
    'VariableNames',{'probe','file','condition','n_lags','n_at_limit','n_low_r','n_pairs','n_pairs_at_limit','n_pairs_low_r', ...
    'n_events','n_set_to_0','frac_set_to_0','r_pct','range_pct_ms','frac_below_cut'});
row = 0;
for prb = 1:nprb
    E = ef{prb};
    isref = (1:layout.nshank(prb)) == xc_ref{prb}; % [events x shanks] the reference shanks, left out of the r and lag counts
    enough = E.n_xc_shanks >= max(min_shanks_label,2); %events whose lag range gets used
    for file = 0:nfiles
        row = row + 1;
        xcReport.probe(row) = probes(prb);
        xcReport.file(row) = file;
        if file == 0
            xcReport.condition(row) = "all";
            sel = true(nev_prb(prb),1);
        else
            xcReport.condition(row) = string(file_condition{file});
            sel = E.file == file;
        end

        %shanks against their reference shank
        used = isnan(E.shank_xc_r) == false & isref == false & sel; % [events x shanks]
        rr = E.shank_xc_r(used);
        xcReport.n_lags(row) = numel(rr);
        xcReport.n_at_limit(row) = sum(abs(E.shank_lag_ms(used)) == xc_max_lag_ms);
        xcReport.n_low_r(row) = sum(rr < xc_min_r);
        if isempty(rr) == false
            xcReport.r_pct(row,:) = prctile(rr,range_pcts);
        end

        %V1 - S1 pairs of this probe's events
        rr = E.probe_lag_r(sel & isnan(E.probe_lag_r) == false);
        xcReport.n_pairs(row) = numel(rr);
        xcReport.n_pairs_at_limit(row) = sum(abs(E.probe_lag_ms(sel)) == xc_max_lag_ms);
        xcReport.n_pairs_low_r(row) = sum(rr < xc_min_r);

        %how spread out are the shank lags, and what would each cutoff set to 0?
        rg = E.shank_lag_range_ms(enough & sel); % [events x 1] ms
        xcReport.n_events(row) = numel(rg);
        xcReport.n_set_to_0(row) = sum(rg < curv_min_range_ms);
        if isempty(rg) == false
            xcReport.frac_set_to_0(row) = mean(rg < curv_min_range_ms);
            xcReport.range_pct_ms(row,:) = prctile(rg,range_pcts);
            xcReport.frac_below_cut(row,:) = mean(rg < range_cuts,1);
        end
    end
end

if savefeatures == 1
    disp('Features: Saving feature tables')
    settings = struct('fq_range',fq_range,'probes',probes,'z_thr',z_thr,'chan_pad_ms',chan_pad_ms,'min_run_ms',min_run_ms,'walk_ms',walk_ms, ...
        'shank_pitch',shank_pitch,'depth_pitch',depth_pitch,'init_tol_ms',init_tol_ms,'pre_pad_ms',pre_pad_ms, ...
        'spec_range',spec_range,'line_excl',line_excl,'welch_ms',welch_ms,'MUA',MUA,'mua_band',mua_band, ...
        'MUAthresh',MUAthresh,'mua_base_ms',mua_base_ms,'stim_reach',stim_reach,'v1_prb',v1_prb,'s1_prb',s1_prb, ...
        'min_shanks_label',min_shanks_label,'curv_lin_max',curv_lin_max,'r2_lin_min',r2_lin_min);
    settings.detect = oscillations.detect; %event detection settings oshkosh used
    settings.files = data_directory;
    settings.nostim_conds = nostim_conds;
    settings.split_conds = split_conds; %stim split settings
    settings.ttx_tag = ttx_tag;
    settings.split_win_ms = split_win_ms;
    settings.curv_min_range_ms = curv_min_range_ms; %OscillationEvents_Classification uses this one for its null
    settings.xc_max_lag_ms = xc_max_lag_ms;
    settings.xc_pad_ms = xc_pad_ms;
    settings.xc_min_r = xc_min_r; %also used by OscillationEvents_Classification
    settings.range_cuts = range_cuts;
    settings.range_pcts = range_pcts;
    settings.pow_bands = pow_bands;
    fname = sprintf([animal '-EventFeatures']);
    save([out_dir '\' fname], 'eventFeatures','chFeat','psdEv','psdRel','quietPsd','quietPow','psd_f','layout','oscillations','fileReport','featureReport', ...
        'xcReport','stimSplit','splitReport','settings','-v7.3');
    for prb = 1:nprb
        writetable(eventFeatures{prb},[out_dir '\' fname '-probe' num2str(probes(prb)) '.csv']); %shank_onset_ms, shank_lag_ms and shank_xc_r split into one column per shank
    end
    writetable(stimSplit,[out_dir '\' animal '-StimSplit-V1.csv']);
    disp('saved')
end


%% Data Visualization: Shank correlations and lag ranges, to choose xc_min_r and curv_min_range_ms
%top: r of every shank with its reference. middle: how many events have each lag range (all recordings).
%bottom: fraction of events a range cutoff would set to 0, one line per recording. Same events as xcReport
figure()
for prb = 1:nprb
    E = ef{prb};
    isref = (1:layout.nshank(prb)) == xc_ref{prb};
    enough = E.n_xc_shanks >= max(min_shanks_label,2);

    subplot(3,nprb,prb)
    histogram(E.shank_xc_r(isnan(E.shank_xc_r) == false & isref == false),-1:0.05:1)
    xline(xc_min_r,'r','LineWidth',2)
    xlim([-1 1])
    xlabel('r with the reference shank')
    ylabel('shanks')
    title(['probe ' num2str(probes(prb))])

    subplot(3,nprb,nprb+prb)
    histogram(E.shank_lag_range_ms(enough),-0.5:1:100.5) %1 ms bins, ranges over 100 ms are off the plot
    xline(curv_min_range_ms - 0.5,'r','LineWidth',2) %lags are whole ms, so everything left of the line is under the cutoff
    xlim([-0.5 100.5])
    xlabel('shank lag range (ms)')
    ylabel('events')
    title([num2str(sum(E.shank_lag_range_ms(enough) > 100)) ' events over 100 ms'])

    subplot(3,nprb,2*nprb+prb)
    hold on
    leg = {};
    for file = 1:nfiles
        rg = E.shank_lag_range_ms(enough & E.file == file);
        if isempty(rg) == false
            plot(0:100,mean(rg < 0:100,1))
            leg{end+1} = strrep(file_condition{file},'_','\_'); %#ok<SAGROW>
        end
    end
    xline(curv_min_range_ms,'r','LineWidth',2)
    hold off
    xlim([0 100])
    ylim([0 1])
    xlabel('cutoff (ms)')
    ylabel('fraction of events below it')
    legend(leg,'Location','southeast')
end
sgtitle([animal ' shank cross-correlation, red = xc\_min\_r / curv\_min\_range\_ms'])


%% Post-run report
disp('---------- Event features report ----------')
disp(fileReport)
disp(featureReport)
disp('n_no_crossing = events where no channel''s envelope crossed z_thr (all NaN). n_ch_no_crossing = oshkosh channels left out for the same reason.')
disp('n_mua_mad0 = event x channel MUA z''s dropped because that channel''s baseline MAD was 0 (too quiet). n_spec_width_nan = half-max not reached inside spec_range.')
disp(['n_quiet_bins = ' num2str(welch_ms) ' ms bins outside events and stims, what bandpow, peak_hz and hm_width_oct get compared with (few bins = a shaky comparison). quiet_time_s = how long that took.'])
disp('n_near_simul = events with 2+ passing shanks and a lag range under curv_min_range_ms.')
disp('---------- Envelope cross-correlation ----------')
disp(xcReport(:,1:9))
disp(['n_lags = shanks compared with their reference shank, n_at_limit = best lag at +/-' num2str(xc_max_lag_ms) ' ms, n_low_r = r under xc_min_r (' num2str(xc_min_r) ', not used for velocity, curvature or labels).'])
disp('n_pairs = events matched with the other probe, and the same counts for their V1 - S1 lag. File 0 = all recordings.')
disp(xcReport(:,[1:3 10:12]))
disp(['n_set_to_0 = events with a lag range under curv_min_range_ms (' num2str(curv_min_range_ms) ' ms), out of n_events with ' num2str(min_shanks_label) '+ passing shanks.'])
%the wide columns print as "1x7 double" inside a table, so they get split up here
disp('Percentiles of the shank r''s, one row per row above:')
disp(array2table(xcReport.r_pct,'VariableNames',cellstr("pct_" + range_pcts)))
disp('Percentiles of the lag range (ms), one row per row above:')
disp(array2table(xcReport.range_pct_ms,'VariableNames',cellstr("pct_" + range_pcts)))
disp('Fraction of events each range cutoff would set to 0, one row per row above:')
disp(array2table(xcReport.frac_below_cut,'VariableNames',cellstr("under_" + range_cuts + "ms")))
disp('---------- Stim split (V1) ----------')
disp(splitReport)
disp('n_stim_splits = V1 events with a stim between their onset and offset. n_fake_splits = non-stim V1 events split at the same t_in (one per real split they lasted past).')
