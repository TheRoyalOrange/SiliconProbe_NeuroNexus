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
%     - each participating channel's onset and offset, from the z_thr crossings
%       around its own chEvent (first and last stretch above z_thr that lasts
%       min_run_ms, so spike blips don't count). Onset = the first 1 ms sample at or
%       above z_thr, offset = the last one, neither interpolated. The event's onset = earliest channel
%       onset, offset = latest channel offset, and the event window runs between them
%     - a shank's onset = the earliest channel onset on it
%     - how alike the shanks are = envelope cross-correlation. Shank envelope = mean
%       z envelope of its participating channels. The reference shank (highest
%       envelope peak in the event) stays put over the event +/- xc_pad_ms, every
%       other shank gets shifted by -xc_max_lag_ms to +xc_max_lag_ms in 1 ms steps,
%       and the shift with the highest Pearson r is its lag. V1 - S1: the same with
%       the mean envelope of each probe's participating channels, over the union of
%       the two matched events (no pad)
%   Features (* = picked for the clustering, the rest is only tracked. List of
%     2026-12-24, OscillationEvents_Classification isn't updated to it yet):
%     timing: duration*, inter-event interval* (first event: from the recording start)
%     time course, from the collective shape trace = every participating channel's
%       z envelope with negatives at 0, divided by its own peak in the event, then
%       averaged: t_centroid = trace-weighted mean time (0 = onset, 1 = offset),
%       t_crest* = max / rms, rise_ms (10-90% of its peak)
%       and decay_ms (90-10%), whose 10% points can lie up to walk_ms outside the event
%     participation: channels (count, and as a fraction* of the channels that joined
%       at least one event in all recordings of this run), shanks, footprint along
%       shanks and depth (mm), spatial_crest* = biggest channel / rms over channels,
%       shank and depth centroid (mm, weighted by each channel's envelope peak)
%     initiation: depth of the channels that start at the exact onset ms*, shanks that
%       start within initial_window_ms, last active shank
%     amplitude, from the collective activity trace = mean z of the participating
%       channels, then negatives set to 0: its peak* and its median*. Also saved:
%       peak_z = the biggest difference between a positive peak and the negative peak
%       next to it (either order) on any channel, and the RMS sum (both: bandpassed
%       LFP in robust SD units)
%     spectral: every channel's event spectrum is compared with its own quiet
%       periods in the same recording (no 1/f fit), then the median over channels.
%       Peak frequency* (biggest event / quiet ratio) and half-max width
%       (octaves) of the power above quiet. Power of each pow_bands band, two ways:
%       bandpow (* for 4-8, 55-80, 8-20 and 25-45 Hz) = log10(event / quiet), keeps
%       event size in, and bandshare =
%       part of the event's own total power (0-1), leaves event size out
%     travel along the shanks (oscillation_shankTravel_funct, from the shank
%       onsets): recruitment speed (signed, mm/ms), curvature*, R^2. Plus how alike
%       the shanks' envelopes are* (median r, 0 with 1 shank)
%     coherence* of the notched LFP in each of coh_bands: multitaper
%       magnitude-squared coherence over the event window, median over channel pairs.
%       within = same shank 200 um apart, between = same depth on the next shank
%       (200 um), within100 = same shank 100 um apart (saved only). Both channels have
%       to take part. No such pair: every participating channel with its neighbors at
%       that spacing, taking part or not (fallback flag). If that neighbor was
%       removed, the next kept channel further along the same way
%     the two bands' envelopes: correlation, best lag, and when each one's extra
%       amplitude (above its quiet median) sits in the event
%     cross-probe: overlap* with the other probe's events, V1 - S1 lag and
%       its r, difference of the z_thr onsets for comparison,
%       V1 only / S1 only / both, simultaneous
%     MUA: spike-rate z during the event (per channel then median, and
%       summed over the participating channels)
%     labels: stim during the event (pre_pad_ms before onset through offset), and
%       linear / diverging / converging (only with min_shanks_label or more), from
%       the shank onsets. Linear = small curvature and a clear velocity fit, diverging
%       = curvature > 0 and the earliest shank is interior, converging = curvature < 0
%       and the latest shank is interior (interior = neither the first nor the last
%       participating shank has, or shares, the earliest / latest onset)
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
%   initial_window_ms (double, ms) - shanks starting this close to the event onset
%     count as initiating
%   range_cuts (double, 1 x cutoffs, ms) - cutoffs compared in xcReport
%   xc_max_lag_ms (double, ms) - largest shift tested in the cross-correlations
%   xc_pad_ms (double, ms) - envelope added on both sides of the event for the shanks
%   xc_min_r (double, r) - smallest correlation a shank needs to count in n_xc_shanks
%     and shank_lag_range_ms, and a V1 - S1 lag to be probe_lag_ok (placeholder)
%   coh_bands (double, 2 x 2, Hz) - lower and upper band of the coherence and the
%     band envelopes, [from, to)
%   coh_nw, coh_ntap (double) - multitaper time-bandwidth product and number of tapers
%   env_max_lag_ms (double, ms) - largest shift tested between the two bands' envelopes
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
%     participation), plus .usable, .nshank and .n_active (channels with an onset in
%     at least one event) [1 x probes]
%   chFeat (cell, 1 x probes) - struct of [events x channels] doubles, NaN where a
%     channel doesn't take part: .on (ms, whole, first sample at or above z_thr),
%     .off (ms, whole, last sample at or above z_thr), .pk (envelope peak, robust z), .pkt (ms), .amp (biggest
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
%     onset_ms, offset_ms, dur_ms, iei_ms, t_centroid (0-1), t_crest (1 or more),
%     rise_ms, decay_ms (NaN = 10% point not reached within walk_ms), coll_peak_z,
%     coll_med_z (robust z, 0 or more), coh_<kind>_<from>_<to> (0-1, kind = within /
%     between / within100, unrelated channels give about 1/coh_ntap), n_pairs_<kind>,
%     band_env_r, band_env_r_shift (upper band shifted by half the event),
%     band_env_lag_ms (positive = upper band later), band_env_lag_r (all medians over
%     channels), t_centroid_8_20, t_centroid_25_45 (0-1), fallback_<kind> (logical, no
%     participating pair), n_ch, frac_ch (out of layout.n_active), n_shanks,
%     foot_shank_mm, foot_depth_mm, shank_centroid_mm (mm from shank 1),
%     depth_centroid_mm (mm below the first kept channel of each shank), spatial_crest (1 or more, 1 with
%     1 channel), peak_z (biggest positive to negative peak
%     difference, robust SD units; was the envelope's peak z, name kept for the
%     downstream scripts), rms_sum, peak_hz, hm_width_oct,
%     bandpow_<from>_<to> (log10 of event / quiet band power, 1 = 10x quiet) and
%     bandshare_<from>_<to> (band / total spec_range power, 0-1) for every pow_bands
%     row, shank_onset_ms ([events x shanks] ms, NaN = shank not taking part),
%     shank_lag_ms ([events x shanks] ms
%     after the reference shank, positive = later, reference = 0, NaN = shank not
%     taking part), shank_xc_r ([events x shanks] r at that lag, reference = 1, NaN =
%     shank not taking part), shank_xc_r_med (median over all participating shanks but
%     the reference, 0 with 1 shank), single_shank (logical), n_xc_shanks (shanks with
%     r >= xc_min_r, the reference counts), shank_lag_range_ms (latest - earliest of
%     those, 0 with 1), shank_onset_range_ms (latest - earliest shank onset),
%     recruit_speed_mm_ms (0 = no new shanks), n_added_shanks, added_lag_ms ([events x
%     shanks] ms per shank step, NaN = not a new shank), speed_tie (logical),
%     curvature, velocity_r2 (0-1, -1 with fewer than 3 shanks or identical onsets),
%     earliest_interior, n_init_shanks, init_ch_depth_mm,
%     last_shank, other_overlap, probe_lag_ms (V1 - S1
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
%     events with 3 participating shanks or more: n_events, n_set_to_0 and
%     frac_set_to_0 (shank onset range within initial_window_ms), range_pct_ms (same
%     percentiles of the onset range, ms), frac_below_cut (fraction within each of
%     range_cuts). Also plotted at the end
%   init_ch (cell, 1 x probes) - [events x channels] logical, channels whose onset is
%     the exact ms of the event onset. Columns like layout.chans
%   initReport (table, probes x (files + 1) x channels rows) - probe, file (0 = all),
%     channel (raw ID), shank, row (ProbeMaps), depth_mm (from the first kept channel), n_initiated, pct_initiated (% of that recording's
%     events; tied channels all count, so a probe can add up to more than 100)
%   dirBias (table, probes x (files + 1) rows) - probe, file (0 = all), n_pos, n_neg,
%     n_zero (sign of recruit_speed_mm_ms), bias = (n_pos - n_neg)/(n_pos + n_neg)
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
%     oscillations, fileReport, featureReport, xcReport, stimSplit, splitReport, init_ch, initReport, dirBias, settings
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
%   NNx_editProbeInfo_ChRemove.m (Ch_Remove), oscillation_shankTravel_funct.m
%   (speed and curvature), oshkosh_detect_funct.m (its 4th
%   output rec_data gives the 1 kHz LFP, so each raw file is read only once),
%   uipickfiles, OpenEphys MATLAB tools (Session), Signal Processing Toolbox
%   (bandpass to design the filters once, filtfilt, hilbert, pwelch, dpss).
%
% NOTE (inferred data contracts, not verified on real recordings):
%   - ProbeMaps column order = physical shank order (column 1 = shank 1, the
%     speed sign and earliest_interior depend on it), row 1 = the most
%     superficial contact, and 0
%     marks an empty site. Depths (layout.depth_mm, init_ch_depth_mm,
%     depth_centroid_mm, depth_mm) start at the first channel of each shank that
%     wasn't removed, and so do foot_depth_mm and the coherence pairs' "same depth".
%     layout.row and the stim split's foot_depth_mm still count from row 1.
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
%   - frac_ch counts out of the channels active in the recordings picked for this
%     run, so pick all of an animal's recordings. The stim split's frac_ch still
%     counts out of every usable contact.
%   - Speed 0 = no shank added after the initiating ones. It's a flag more than a
%     speed: an event where every shank starts together also gets 0.
%   - The tapers' frequency smoothing is coh_nw / event length on each side (3 Hz for
%     a 1 s event, 6 Hz for 0.5 s), so short events blur the coherence bands.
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
initial_window_ms = 5; %ms, shanks starting this close to the event onset count as initiating (all of them inside it = curvature and speed 0). Replaces init_tol_ms
range_cuts = [1 2 3 5 10 15 20 30]; %ms, cutoffs to compare in xcReport: how many events have all their shank onsets this close together? (changes no feature)

%envelope cross-correlation (how alike are the shanks, and how much later is V1 than S1?)
xc_max_lag_ms = 300; %ms, largest shift tested in both directions, 1 ms steps
xc_pad_ms = 200; %ms, how much envelope to add before the event onset and after the offset for the shanks
xc_min_r = 0.5; %placeholder. A shank needs at least this correlation at its best lag to count in n_xc_shanks and shank_lag_range_ms

%coherence and the two bands' envelopes
coh_bands = [8 20; 25 45]; %Hz, lower and upper band, [from, up to but not including]. Used for the coherence and for how the two bands' envelopes relate
coh_nw = 3; %multitaper time-bandwidth product, the same for every event
coh_ntap = 5; %number of tapers, the same for every event (coherence of unrelated channels sits around 1/this, not 0)
env_max_lag_ms = 100; %ms, largest shift tested between the two bands' envelopes, both directions

%stim label: a stim from this long before the onset through the offset counts as during the event
pre_pad_ms = detect.ext_ms; %ms, the pad oshkosh adds before each event (set a number to unlink them)

%spectrum
spec_range = [2 80]; %Hz, range of the peak search and the total power (and of the stim split's 1/f fit)
line_excl = [45 55]; %Hz, left out of all of those (50 Hz mains)
welch_ms = 500; %ms, Welch window (shorter events use their whole length), and the length of the quiet bins
pow_bands = [4 8; 8 13; 13 30; 30 45; 55 80; 8 20; 25 45]; %Hz, [from, up to but not including]. The five usual bands, then the two custom ones. Each band gets a bandpow_<from>_<to> and a bandshare_<from>_<to> column (new names also go in clust_feats and band_set of OscillationEvents_Classification, and in feat_list of OscillationEvents_FeatureCheck)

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

%channel pairs for the coherence: every channel and its neighbor a fixed step away, in both directions
coh_kinds = {'within','between','within100'}; %same shank 200 um apart, same depth on the next shank (200 um), same shank 100 um apart
coh_step = [2 0; 0 1; 1 0]; %depths and shanks between the two channels of each kind
coh_nb = cell(nprb,3); %{probe,kind} [channels x 2] neighbor toward lower / higher numbers, 0 = none
coh_pairs = cell(nprb,3); %{probe,kind} [pairs x 2] every pair at exactly that spacing, positions in layout.chans
for prb = 1:nprb
    site = zeros(size(ProbeInfo.ProbeMaps{probes(prb)})); % [depths x shanks] which kept channel sits where, row 1 = the first kept channel of each shank, 0 = removed or empty
    drow = round(layout.depth_mm{prb}/depth_pitch) + 1; % [1 x channels] depth as a row number, so the same row = the same depth on every shank
    for c = 1:layout.usable(prb)
        site(drow(c),layout.shank{prb}(c)) = c;
    end
    for k = 1:3
        coh_nb{prb,k} = zeros(layout.usable(prb),2);
        coh_pairs{prb,k} = zeros(0,2);
        for c = 1:layout.usable(prb)
            for d = 1:2
                way = 2*d - 3; %-1 = up / lower shank, 1 = down / higher shank
                r = drow(c) + way*coh_step(k,1);
                s = layout.shank{prb}(c) + way*coh_step(k,2);
                moved = 0;
                %if that site was removed, keep going the same way until there's a kept one (or the probe ends)
                while r >= 1 && r <= size(site,1) && s >= 1 && s <= size(site,2) && site(r,s) == 0
                    r = r + way*(coh_step(k,1) > 0);
                    s = s + way*(coh_step(k,2) > 0);
                    moved = 1;
                end
                if r >= 1 && r <= size(site,1) && s >= 1 && s <= size(site,2)
                    coh_nb{prb,k}(c,d) = site(r,s);
                    if moved == 0 && d == 2 %one direction only, so no pair counts twice
                        coh_pairs{prb,k}(end+1,:) = [c site(r,s)];
                    end
                end
            end
        end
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
%lower and upper band, for how the two bands' envelopes relate
band_filt = cell(1,2);
for b = 1:2
    [~,band_filt{b}] = bandpass(zeros(1000,1),coh_bands(b,:),fs,'ImpulseResponse','iir');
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
evFeat = cell(1,nprb); %struct of [events x 1] columns measured once per event in the loop below, they go straight into the event table

%names of the coherence columns, e.g. coh_within_8_20
coh_names = cell(3,2); %{kind,band}
for k = 1:3
    for b = 1:2
        coh_names{k,b} = sprintf('coh_%s_%d_%d',coh_kinds{k},coh_bands(b,1),coh_bands(b,2));
    end
end
tc_names = {sprintf('t_centroid_%d_%d',coh_bands(1,:)), sprintf('t_centroid_%d_%d',coh_bands(2,:))}; %centroid of each band's envelope
loop_feats = [{'t_centroid','t_crest','rise_ms','decay_ms','coll_peak_z','coll_med_z'} coh_names(:)' strcat('n_pairs_',coh_kinds) ...
    {'band_env_r','band_env_r_shift','band_env_lag_ms','band_env_lag_r'} tc_names];
for prb = 1:nprb
    for f = 1:numel(loop_feats)
        evFeat{prb}.(loop_feats{f}) = nan(nev_prb(prb),1);
    end
    for k = 1:3
        evFeat{prb}.(['fallback_' coh_kinds{k}]) = false(nev_prb(prb),1);
    end
    blank = nan(nev_prb(prb),layout.usable(prb)); % [events x channels]
    chFeat{prb} = struct('on',blank,'off',blank,'pk',blank,'pkt',blank,'amp',blank,'rms',blank,'spikes',blank,'mua_z',blank);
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
    lfpn = zeros(nch_all,nms,'single'); % [channels x ms] notched LFP, uV, for the coherence
    benv = {zeros(nch_all,nms,'single'), zeros(nch_all,nms,'single')}; %{lower, upper band} [channels x ms] Hilbert envelope, uV
    for b = 1:chblock:nch_all
        blk = b:min(b+chblock-1,nch_all);
        %filt = bandpass(lfp(blk,:)',fq_range,fs,'ImpulseResponse','iir');  <- replaced by the filter designed once above, same result
        filt = lfp(blk,:)'; % [ms x channels in block]
        for i = 1:nnotch
            filt = filtfilt(notch_sos{i},notch_g{i},filt); %line noise out first, lfp itself stays un-notched for the spectra
        end
        lfpn(blk,:) = single(filt)';
        for i = 1:2
            benv{i}(blk,:) = single(abs(hilbert(filtfilt(band_filt{i},filt))))';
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

    %each channel's typical quiet envelope in the lower and upper band
    benv_quiet = zeros(nch_all,2); % [channels x bands] uV, NaN without quiet time
    for b = 1:2
        benv_quiet(:,b) = median(benv{b}(:,okms),2);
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

    %each event of this recording: every taking-part channel's crossings and peak, then what the event as a whole looks like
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

                %onset = first ms at or above z_thr of the first long stretch, offset = last ms at or above z_thr of the last one
                up = find(long & rs > lo & rs <= ce_l, 1);
                dn = find(long & re >= cs_l & re < hi, 1, 'last');
                if isempty(up) == true || isempty(dn) == true
                    n_nocross(prb) = n_nocross(prb) + 1;
                    continue
                end
                %i = rs(up) - 1; %last sample below
                %t_on = i + (z_thr - zz(i))/(zz(i+1) - zz(i)); %local sample  <- replaced: whole ms now (= ceil of this), so channels starting together tie exactly
                t_on = rs(up); %local sample
                %i = re(dn); %last sample above
                %t_off = i + (zz(i) - z_thr)/(zz(i) - zz(i+1));  <- replaced: whole ms now, like the onset
                t_off = re(dn);
                if t_off <= t_on
                    n_nocross(prb) = n_nocross(prb) + 1;
                    continue
                end

                %peak of the envelope between the crossings
                [pk,ip] = max(zz(t_on:t_off));
                pkt = t_on + ip - 1;

                chFeat{prb}.on(ev,c) = t_on + a - 1; %local to recording ms
                chFeat{prb}.off(ev,c) = t_off + a - 1;
                chFeat{prb}.pk(ev,c) = pk;
                chFeat{prb}.pkt(ev,c) = pkt + a - 1;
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
            x1 = max(ev_on{prb}(ev) - xc_pad_ms, 1 + xc_max_lag_ms); %first and last ms of the reference's stretch
            x2 = min(ev_off{prb}(ev) + xc_pad_ms, nms - xc_max_lag_ms);
            senv = zeros(numel(shks),x2 - x1 + 1 + 2*xc_max_lag_ms); % [shanks x ms]
            for s = 1:numel(shks)
                senv(s,:) = mean(double(z(chans(ok & shk == shks(s)),x1 - xc_max_lag_ms:x2 + xc_max_lag_ms)),1);
            end

            %reference = the shank whose envelope peaks highest inside the event, its lag is 0 and its r is 1
            inev = (ev_on{prb}(ev):ev_off{prb}(ev)) - (x1 - xc_max_lag_ms) + 1; %the event itself, in senv columns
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

            w = ev_on{prb}(ev):ev_off{prb}(ev); %ms inside the combined event
            if numel(w) < 3
                continue %a blip shorter than a few ms, nothing to take a spectrum of
            end

            %envelopes of the participating channels, with walk_ms extra on both sides for the 10% points of rise and decay
            wa = max(w(1) - walk_ms,1);
            zw = double(z(chans(ok),wa:min(w(end) + walk_ms,nms))); % [participating channels x ms]
            in = w - wa + 1; %the event window, in zw columns

            %collective activity: mean z of the participating channels, negatives set to 0
            coll = max(mean(zw(:,in),1),0); % [1 x ms in event]
            evFeat{prb}.coll_peak_z(ev) = max(coll);
            evFeat{prb}.coll_med_z(ev) = median(coll);

            %collective shape: each channel's envelope with negatives at 0, as a fraction of its own peak in the event, then averaged
            chpk = max(zw(:,in),[],2); % [participating channels x 1]
            shp = mean(max(zw,0)./chpk,1); % [1 x ms], outside the event it's scaled the same way
            tr = shp(in);
            evFeat{prb}.t_centroid(ev) = sum(tr.*(0:numel(tr)-1))/sum(tr)/(numel(tr)-1); %when the weight sits, 0 = at the onset, 0.5 = middle, 1 = at the offset
            evFeat{prb}.t_crest(ev) = max(tr)/sqrt(mean(tr.^2)); %1 = flat, higher = one sharp peak

            %rise of that trace: last time below 10% of the peak before it, then the first time from there that it reaches 90%
            %(going for the 90% point first would catch little dips near the peak instead of the leading edge)
            [pk,ip] = max(tr);
            pkt = in(1) + ip - 1;
            lv10 = 0.1*pk;
            lv90 = 0.9*pk;
            j = pkt;
            while j > 1 && shp(j) >= lv10
                j = j - 1;
            end
            if shp(j) < lv10 %stays NaN if the 10% point wasn't reached within walk_ms
                t10 = j + (lv10 - shp(j))/(shp(j+1) - shp(j));
                while shp(j) < lv90 %the peak is above 90%, so this always stops
                    j = j + 1;
                end
                t90 = (j-1) + (lv90 - shp(j-1))/(shp(j) - shp(j-1));
                evFeat{prb}.rise_ms(ev) = t90 - t10;
            end

            %decay: first time below 10% after the peak, then the last time before that it was still at 90%
            j = pkt;
            while j < numel(shp) && shp(j) >= lv10
                j = j + 1;
            end
            if shp(j) < lv10
                t10 = (j-1) + (shp(j-1) - lv10)/(shp(j-1) - shp(j));
                while shp(j) < lv90
                    j = j - 1;
                end
                t90 = j + (shp(j) - lv90)/(shp(j) - shp(j+1));
                evFeat{prb}.decay_ms(ev) = t10 - t90;
            end

            %coherence: which channel pairs does this event get? the ones where both channels take part
            prs = cell(1,3); %{kind} [pairs x 2]
            for k = 1:3
                prs{k} = coh_pairs{prb,k};
                prs{k} = prs{k}(ok(prs{k}(:,1)) & ok(prs{k}(:,2)),:);
                if isempty(prs{k}) == true
                    %no such pair: every participating channel with its neighbors at that spacing, taking part or not
                    c = find(ok)';
                    prs{k} = [c coh_nb{prb,k}(c,1); c coh_nb{prb,k}(c,2)];
                    prs{k} = unique(sort(prs{k}(prs{k}(:,2) > 0,:),2),'rows');
                    evFeat{prb}.(['fallback_' coh_kinds{k}])(ev) = true;
                end
                evFeat{prb}.(['n_pairs_' coh_kinds{k}])(ev) = size(prs{k},1);
            end

            %multitaper spectra of every channel in those pairs (notched LFP), only the freqs of the two bands
            nfft = 2^nextpow2(max(numel(w),fs)); %1 Hz steps or finer
            fq = (0:nfft-1)*fs/nfft;
            infq = fq >= coh_bands(:,1) & fq < coh_bands(:,2); % [bands x freqs]
            fuse = any(infq,1);
            tap = dpss(numel(w),coh_nw,coh_ntap); % [ms x tapers]
            J = nan(sum(fuse),coh_ntap,numel(chans)); % [freqs x tapers x channels], complex once filled
            for c = unique(vertcat(prs{:}))'
                x = double(lfpn(chans(c),w))';
                sp1 = fft((x - mean(x)).*tap,nfft);
                J(:,:,c) = sp1(fuse,:);
            end

            %magnitude-squared coherence of each pair, mean over the band's freqs, then the median over pairs
            for k = 1:3
                coh = zeros(size(prs{k},1),2); % [pairs x bands]
                for i = 1:size(prs{k},1)
                    Ja = J(:,:,prs{k}(i,1));
                    Jb = J(:,:,prs{k}(i,2));
                    cxy = abs(sum(Ja.*conj(Jb),2)).^2./(sum(abs(Ja).^2,2).*sum(abs(Jb).^2,2)); % [freqs x 1] 0-1
                    coh(i,:) = [mean(cxy(infq(1,fuse))) mean(cxy(infq(2,fuse)))];
                end
                for b = 1:2
                    evFeat{prb}.(coh_names{k,b})(ev) = median(coh(:,b)); %NaN if there isn't a single neighbor to pair with
                end
            end

            %how do the lower and upper band's envelopes relate on each participating channel?
            chp = find(ok);
            brel = nan(numel(chp),4); % [channels x (r, r shifted, best lag, r at the best lag)]
            wl = max(w(1),1 + env_max_lag_ms):min(w(end),nms - env_max_lag_ms); %leaves room to shift
            for i = 1:numel(chp)
                x = double(benv{1}(chans(chp(i)),w))';
                y = double(benv{2}(chans(chp(i)),w))';
                brel(i,1) = corr(x,y);
                brel(i,2) = corr(x,circshift(y,floor(numel(y)/2))); %upper band shifted by half the event, wraps around
                x = double(benv{1}(chans(chp(i)),wl)); %lower band stays put, upper gets shifted, so positive = upper later
                y = double(benv{2}(chans(chp(i)),wl(1) - env_max_lag_ms:wl(end) + env_max_lag_ms));
                nx = numel(x);
                r = conv(y,flip(x - mean(x)),'valid')./(nx*std(x,1)*movstd(y,[0 nx-1],1,'Endpoints','discard')); % [1 x lags] same as for the shanks
                [brel(i,4),im] = max(r);
                brel(i,3) = im - 1 - env_max_lag_ms;
            end
            evFeat{prb}.band_env_r(ev) = median(brel(:,1));
            evFeat{prb}.band_env_r_shift(ev) = median(brel(:,2));
            evFeat{prb}.band_env_lag_ms(ev) = median(brel(:,3));
            evFeat{prb}.band_env_lag_r(ev) = median(brel(:,4));

            %and when does each band's extra power (above quiet) sit in the event?
            for b = 1:2
                tr = mean(max(double(benv{b}(chans(ok),w)) - benv_quiet(chans(ok),b),0),1); % [1 x ms in event] uV
                evFeat{prb}.(tc_names{b})(ev) = sum(tr.*(0:numel(tr)-1))/sum(tr)/(numel(tr)-1); %same as t_centroid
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
                x1 = max(min(ev_on{prb}(ev),ev_on{oth}(cand(ib))), 1 + xc_max_lag_ms);
                x2 = min(max(ev_off{prb}(ev),ev_off{oth}(cand(ib))), nms - xc_max_lag_ms);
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

                %biggest positive to negative peak difference of each channel in the window (same as peak_z of the events)
                amp = nan(1,numel(chV));
                for c = 1:numel(chV)
                    x = double(filtn(chV(c),idx));
                    tp = find(diff(sign(diff(x))) ~= 0) + 1; %every positive and negative peak, in order
                    amp(c) = max([NaN abs(diff(x(tp)))]);
                end

                %amplitude and participation, like the event table's but over the window (frac_ch out of every usable contact)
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
    clear z filtn lfp lfpn benv pxx J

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
init_ch = cell(1,nprb); %{probe} [events x channels] true = this channel started at the exact ms of the event onset
layout.n_active = zeros(1,nprb); %channels of each probe that took part in at least one event, over all recordings (frac_ch counts out of these)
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
    depth = layout.depth_mm{prb};
    layout.n_active(prb) = sum(any(isnan(F.on) == false,1));
    init_ch{prb} = F.on == ev_on{prb}; %onsets are whole ms, so this is exact. NaN never equals anything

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
    %timing and shape, collective activity, coherence and band relationships, already per event
    for f = 1:numel(loop_feats)
        E.(loop_feats{f}) = evFeat{prb}.(loop_feats{f});
    end
    for k = 1:3
        E.(['fallback_' coh_kinds{k}]) = evFeat{prb}.(['fallback_' coh_kinds{k}]);
    end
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
    E.single_shank = false(nev,1);
    E.n_xc_shanks = sum(shank_r{prb} >= xc_min_r,2); %the reference (r = 1) counts too
    E.shank_lag_range_ms = nan(nev,1);
    E.shank_onset_range_ms = nan(nev,1);
    E.recruit_speed_mm_ms = nan(nev,1);
    E.n_added_shanks = nan(nev,1);
    E.added_lag_ms = nan(nev,layout.nshank(prb)); % [events x shanks]
    E.speed_tie = false(nev,1);
    E.curvature = nan(nev,1);
    E.velocity_r2 = nan(nev,1);
    E.earliest_interior = nan(nev,1);
    E.n_init_shanks = nan(nev,1);
    E.init_ch_depth_mm = nan(nev,1);
    E.last_shank = nan(nev,1);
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

        %inter-event interval from the previous event in the same recording
        prev = find(E.file == E.file(ev) & E.onset_ms < E.onset_ms(ev));
        if isempty(prev) == true
            E.iei_ms(ev) = E.onset_ms(ev) - 1; %first event: from the recording start (ms 1)
        else
            [~,ip] = max(E.onset_ms(prev));
            E.iei_ms(ev) = E.onset_ms(ev) - E.offset_ms(prev(ip));
        end

        %max amplitude: biggest positive to negative peak difference on any taking-part channel
        %E.peak_z(ev) = max(F.pk(ev,ok)); %peak normalized amplitude  <- replaced: envelope peak, now the peak difference
        E.peak_z(ev) = max(F.amp(ev,ok));

        %participation and footprint
        E.n_ch(ev) = sum(ok);
        %E.frac_ch(ev) = sum(ok)/layout.usable(prb);  <- replaced: channels that never join any event made every fraction too small
        E.frac_ch(ev) = sum(ok)/layout.n_active(prb);
        shks = unique(shank(ok)); %participating shanks, low to high
        nsh = numel(shks);
        E.n_shanks(ev) = nsh;
        E.foot_shank_mm(ev) = (max(shank(ok)) - min(shank(ok)))*shank_pitch;
        E.foot_depth_mm(ev) = max(depth(ok)) - min(depth(ok)); %depth from the first kept channel of each shank, not the ProbeMaps row

        %where the event sits on the probe and how focal it is, each channel weighted by its envelope peak
        pk = F.pk(ev,ok); % [1 x taking-part channels] robust z
        E.shank_centroid_mm(ev) = sum(pk.*(shank(ok)-1)*shank_pitch)/sum(pk);
        E.depth_centroid_mm(ev) = sum(pk.*depth(ok))/sum(pk);
        E.spatial_crest(ev) = max(pk)/sqrt(mean(pk.^2)); %1 = the same on every channel (or only 1 channel), higher = one hotspot

        %RMS sum
        E.rms_sum(ev) = sum(F.rms(ev,ok));

        %spectral: peak of the event / quiet spectrum, half-max width of the power above quiet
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

        %last active shank: latest z_thr offset, over every participating shank
        Toff = zeros(nsh,1);
        for s = 1:nsh
            Toff(s) = max(F.off(ev,ok & shank == shks(s)));
        end
        [~,il] = max(Toff);
        E.last_shank(ev) = shks(il);

        %shank onsets = earliest channel onset on each shank
        Ton = nan(1,layout.nshank(prb)); % [1 x shanks] ms, NaN = shank not taking part
        for s = shks
            Ton(s) = min(F.on(ev,ok & shank == s));
        end
        E.shank_onset_ms(ev,:) = Ton;
        E.shank_onset_range_ms(ev) = max(Ton) - min(Ton); %0 with 1 shank

        %where did it start? shanks within initial_window_ms, and the depth of the channels at the exact onset ms
        E.n_init_shanks(ev) = sum(Ton - min(Ton) <= initial_window_ms);
        E.init_ch_depth_mm(ev) = mean(depth(init_ch{prb}(ev,:)));

        %how alike the shanks' envelopes are: median r of every participating shank but the reference (its 1 would inflate it), low ones included
        if nsh == 1
            E.shank_xc_r_med(ev) = 0; %nothing to correlate with
            E.single_shank(ev) = true;
        else
            others = shks(shks ~= xc_ref{prb}(ev));
            E.shank_xc_r_med(ev) = median(E.shank_xc_r(ev,others));
        end

        %spread of the cross-correlation lags, only of the shanks that correlate well enough (the reference always does)
        pshks = E.shank_xc_r(ev,:) >= xc_min_r;
        E.shank_lag_range_ms(ev) = max(E.shank_lag_ms(ev,pshks)) - min(E.shank_lag_ms(ev,pshks)); %0 with 1 shank

        %how it travels along the shanks: recruitment speed, curvature and R^2 from the shank onsets (used to be fits to the cross-correlation lags)
        [E.recruit_speed_mm_ms(ev), E.curvature(ev), E.velocity_r2(ev), E.added_lag_ms(ev,:), E.speed_tie(ev)] = ...
            oscillation_shankTravel_funct(Ton, initial_window_ms, shank_pitch); %the null of OscillationEvents_Classification uses the same function
        E.n_added_shanks(ev) = nsh - E.n_init_shanks(ev);

        %earliest shank interior, and latest for the converging label. Onsets are whole ms, so shanks can tie:
        %interior only if neither the first nor the last participating shank shares the earliest (latest) onset
        T = Ton(shks);
        E.earliest_interior(ev) = double(T(1) > min(T) && T(end) > min(T));
        latest_interior = T(1) < max(T) && T(end) < max(T);

        %propagation label, only with enough shanks
        if nsh < min_shanks_label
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

            %fraction of this event covered by the other probe's events (merge them first so nothing counts twice)
            seg = [max(O.onset_ms(cand(ov > 0)),E.onset_ms(ev)) min(O.offset_ms(cand(ov > 0)),E.offset_ms(ev))];
            covered = 0;
            if isempty(seg) == false
                seg = sortrows(seg,1); %in here, because sortrows fails on the empty seg of a recording where the other probe has 1 event and it doesn't overlap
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

            %the other probe's event with the most overlap (matched in the recording loop, where probe_lag_ms was measured)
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


%% Data PreProcessing: Initiating channels and direction bias
%initReport: how often does each channel start an event? one row per probe, recording (file 0 = all of them) and channel.
%channels that start at the same ms all count, so the percents of a probe can add up to more than 100
initReport = table();
dirBias = table(); %do new shanks get added toward higher (positive speed) or lower shanks? one row per probe and recording
for prb = 1:nprb
    E = ef{prb};
    crossed = isnan(E.onset_ms) == false; %events without a crossing have no initiating channel
    nch = layout.usable(prb);
    for file = 0:nfiles
        sel = crossed & (E.file == file | file == 0);
        n_start = sum(init_ch{prb}(sel,:),1)';
        initReport = [initReport; table(probes(prb)*ones(nch,1),file*ones(nch,1),oscillations.chanals(layout.chans{prb}(:)), ...
            layout.shank{prb}(:),layout.row{prb}(:),layout.depth_mm{prb}(:),n_start,100*n_start/sum(sel), ...
            'VariableNames',{'probe','file','channel','shank','row','depth_mm','n_initiated','pct_initiated'})]; %#ok<AGROW>

        n_pos = sum(E.recruit_speed_mm_ms(sel) > 0);
        n_neg = sum(E.recruit_speed_mm_ms(sel) < 0);
        n_zero = sum(E.recruit_speed_mm_ms(sel) == 0);
        dirBias = [dirBias; table(probes(prb),file,n_pos,n_neg,n_zero,(n_pos - n_neg)/(n_pos + n_neg), ...
            'VariableNames',{'probe','file','n_pos','n_neg','n_zero','bias'})]; %#ok<AGROW>
    end
end


%% Data PreProcessing: Stim split features (V1)
%the window spectra still get a 1/f fit to themselves (the event table's peak_hz and hm_width_oct now compare with quiet periods instead), then every split becomes one table row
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
    featureReport.n_near_simul(prb) = sum(E.n_shanks >= 2 & E.shank_onset_range_ms <= initial_window_ms);
    featureReport.n_active_ch(prb) = layout.n_active(prb);
    featureReport.n_speed_0(prb) = sum(E.recruit_speed_mm_ms == 0);
    featureReport.n_speed_tie(prb) = sum(E.speed_tie);
    featureReport.n_curvature_0(prb) = sum(E.curvature == 0);
    featureReport.n_single_shank(prb) = sum(E.single_shank);
    featureReport.n_fallback_within(prb) = sum(E.fallback_within);
    featureReport.n_fallback_between(prb) = sum(E.fallback_between);
    featureReport.n_no_pairs(prb) = sum(E.n_pairs_within == 0 | E.n_pairs_between == 0);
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
    enough = E.n_shanks >= 3; %events with enough shanks for a curvature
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

        %how spread out are the shank onsets, and what would each initial_window_ms set to 0?
        rg = E.shank_onset_range_ms(enough & sel); % [events x 1] ms
        xcReport.n_events(row) = numel(rg);
        xcReport.n_set_to_0(row) = sum(rg <= initial_window_ms);
        if isempty(rg) == false
            xcReport.frac_set_to_0(row) = mean(rg <= initial_window_ms);
            xcReport.range_pct_ms(row,:) = prctile(rg,range_pcts);
            xcReport.frac_below_cut(row,:) = mean(rg <= range_cuts,1);
        end
    end
end

if savefeatures == 1
    disp('Features: Saving feature tables')
    settings = struct('fq_range',fq_range,'probes',probes,'z_thr',z_thr,'chan_pad_ms',chan_pad_ms,'min_run_ms',min_run_ms,'walk_ms',walk_ms, ...
        'shank_pitch',shank_pitch,'depth_pitch',depth_pitch,'initial_window_ms',initial_window_ms,'pre_pad_ms',pre_pad_ms, ...
        'spec_range',spec_range,'line_excl',line_excl,'welch_ms',welch_ms,'MUA',MUA,'mua_band',mua_band, ...
        'MUAthresh',MUAthresh,'mua_base_ms',mua_base_ms,'stim_reach',stim_reach,'v1_prb',v1_prb,'s1_prb',s1_prb, ...
        'min_shanks_label',min_shanks_label,'curv_lin_max',curv_lin_max,'r2_lin_min',r2_lin_min);
    settings.detect = oscillations.detect; %event detection settings oshkosh used
    settings.files = data_directory;
    settings.nostim_conds = nostim_conds;
    settings.split_conds = split_conds; %stim split settings
    settings.ttx_tag = ttx_tag;
    settings.split_win_ms = split_win_ms;
    settings.xc_max_lag_ms = xc_max_lag_ms;
    settings.xc_pad_ms = xc_pad_ms;
    settings.xc_min_r = xc_min_r;
    settings.coh_bands = coh_bands;
    settings.coh_nw = coh_nw;
    settings.coh_ntap = coh_ntap;
    settings.env_max_lag_ms = env_max_lag_ms;
    settings.range_cuts = range_cuts;
    settings.range_pcts = range_pcts;
    settings.pow_bands = pow_bands;
    fname = sprintf([animal '-EventFeatures']);
    save([out_dir '\' fname], 'eventFeatures','chFeat','psdEv','psdRel','quietPsd','quietPow','psd_f','layout','oscillations','fileReport','featureReport', ...
        'xcReport','stimSplit','splitReport','init_ch','initReport','dirBias','settings','-v7.3');
    for prb = 1:nprb
        writetable(eventFeatures{prb},[out_dir '\' fname '-probe' num2str(probes(prb)) '.csv']); %shank_onset_ms, shank_lag_ms, shank_xc_r and added_lag_ms split into one column per shank
    end
    writetable(stimSplit,[out_dir '\' animal '-StimSplit-V1.csv']);
    disp('saved')
end


%% Data Visualization: Where do events start? (percent of events each channel initiates)
%one map per probe, all recordings together. Channels tied for the event onset all count, grey = no kept channel at that depth
figure()
for prb = 1:nprb
    pct = nan(size(ProbeInfo.ProbeMaps{probes(prb)})); % [depths x shanks] percent of events, row 1 = the first kept channel of each shank
    pct(sub2ind(size(pct),round(layout.depth_mm{prb}/depth_pitch) + 1,layout.shank{prb})) = initReport.pct_initiated(initReport.probe == probes(prb) & initReport.file == 0);
    subplot(1,nprb,prb)
    h = imagesc(pct);
    set(h,'AlphaData',isnan(pct) == false)
    set(gca,'Color',[0.6 0.6 0.6])
    clim([0 max([max(pct,[],'all') 1])]) %max skips NaN
    cb = colorbar;
    cb.Label.String = '% of events';
    axis square
    xticks(1:size(pct,2))
    yticks(1:size(pct,1))
    yticklabels((0:size(pct,1)-1)*depth_pitch*1000)
    xlabel('shank')
    ylabel('um below the first kept channel')
    title(['probe ' num2str(probes(prb)) ', ' num2str(sum(isnan(ef{prb}.onset_ms) == false)) ' events'])
end
sgtitle([animal ' initiating channels'])


%% Data Visualization: Shank correlations and onset ranges, to choose xc_min_r and initial_window_ms
%top: r of every shank with its reference. middle: how many events have each shank onset range (latest - earliest, all recordings).
%bottom: fraction of events an initial_window_ms would set curvature and speed to 0 for, one line per recording. Same events as xcReport
figure()
for prb = 1:nprb
    E = ef{prb};
    isref = (1:layout.nshank(prb)) == xc_ref{prb};
    enough = E.n_shanks >= 3;

    subplot(3,nprb,prb)
    histogram(E.shank_xc_r(isnan(E.shank_xc_r) == false & isref == false),-1:0.05:1)
    xline(xc_min_r,'r','LineWidth',2)
    xlim([-1 1])
    xlabel('r with the reference shank')
    ylabel('shanks')
    title(['probe ' num2str(probes(prb))])

    subplot(3,nprb,nprb+prb)
    histogram(E.shank_onset_range_ms(enough),0:25:3000) %25 ms bins, ranges over 3 s are off the plot
    xline(initial_window_ms,'r','LineWidth',2)
    xlim([0 3000])
    xlabel('shank onset range (ms)')
    ylabel('events')
    title([num2str(sum(E.shank_onset_range_ms(enough) > 3000)) ' events over 3 s'])

    subplot(3,nprb,2*nprb+prb)
    hold on
    leg = {};
    for file = 1:nfiles
        rg = E.shank_onset_range_ms(enough & E.file == file);
        if isempty(rg) == false
            plot(0:3000,mean(rg <= 0:3000,1))
            leg{end+1} = strrep(file_condition{file},'_','\_'); %#ok<SAGROW>
        end
    end
    xline(initial_window_ms,'r','LineWidth',2)
    hold off
    xlim([0 3000])
    ylim([0 1])
    xlabel('window (ms)')
    ylabel('fraction of events inside it')
    legend(leg,'Location','southeast')
end
sgtitle([animal ' shank correlations and onset ranges, red = xc\_min\_r / initial\_window\_ms'])


%% Post-run report
disp('---------- Event features report ----------')
disp(fileReport)
disp(featureReport)
disp('n_no_crossing = events where no channel''s envelope crossed z_thr (all NaN). n_ch_no_crossing = oshkosh channels left out for the same reason.')
disp('n_mua_mad0 = event x channel MUA z''s dropped because that channel''s baseline MAD was 0 (too quiet). n_spec_width_nan = half-max not reached inside spec_range.')
disp(['n_quiet_bins = ' num2str(welch_ms) ' ms bins outside events and stims, what bandpow, peak_hz and hm_width_oct get compared with (few bins = a shaky comparison). quiet_time_s = how long that took.'])
disp(['n_near_simul = events with 2+ shanks that all start within ' num2str(initial_window_ms) ' ms (speed and curvature 0). n_active_ch = channels in at least one event, what frac_ch counts out of.'])
disp('n_fallback_within / between = events without a single participating pair, so their coherence uses neighbors that don''t take part. n_no_pairs = not even a neighbor (coherence NaN).')
disp('---------- Direction of shank recruitment ----------')
disp(dirBias)
disp('bias = (n_pos - n_neg)/(n_pos + n_neg), 1 = always toward higher shanks. n_zero = no shank added after the initiating ones. File 0 = all recordings.')
disp('---------- Envelope cross-correlation ----------')
disp(xcReport(:,1:9))
disp(['n_lags = shanks compared with their reference shank, n_at_limit = best lag at +/-' num2str(xc_max_lag_ms) ' ms, n_low_r = r under xc_min_r (' num2str(xc_min_r) ', left out of n_xc_shanks and shank_lag_range_ms).'])
disp('n_pairs = events matched with the other probe, and the same counts for their V1 - S1 lag. File 0 = all recordings.')
disp(xcReport(:,[1:3 10:12]))
disp(['n_set_to_0 = events whose shanks all start within initial_window_ms (' num2str(initial_window_ms) ' ms), out of n_events with 3+ participating shanks.'])
%the wide columns print as "1x7 double" inside a table, so they get split up here
disp('Percentiles of the shank r''s, one row per row above:')
disp(array2table(xcReport.r_pct,'VariableNames',cellstr("pct_" + range_pcts)))
disp('Percentiles of the shank onset range (ms), one row per row above:')
disp(array2table(xcReport.range_pct_ms,'VariableNames',cellstr("pct_" + range_pcts)))
disp('Fraction of events each initial_window_ms would set to 0, one row per row above:')
disp(array2table(xcReport.frac_below_cut,'VariableNames',cellstr("within_" + range_cuts + "ms")))
disp('---------- Stim split (V1) ----------')
disp(splitReport)
disp('n_stim_splits = V1 events with a stim between their onset and offset. n_fake_splits = non-stim V1 events split at the same t_in (one per real split they lasted past).')
