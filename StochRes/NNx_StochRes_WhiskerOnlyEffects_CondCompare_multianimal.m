% NNx_StochRes_WhiskerOnlyEffects_CondCompare_multianimal.m
%
% Description: the whisker-only checks of NNx_StochRes_WhiskerOnlyEffects_multianimal.m, run on two conditions
%   (Normal vs TTX) of the same animals. Every recording is a "unit" = animal x condition (the files of one animal and
%   one condition pooled), units go animal by animal (A Normal, A TTX, B Normal, ...). Everything is computed per unit;
%   anything over animals is done per condition, the two conditions are never pooled.
%   Right now active: loading, the time course, the added-power spectrum vs a stim-free null (each condition its own
%   null), the TEMPORARY ShankRank-picked time course, the post-run report, the S1 loading, the pre-stim power
%   spectrum (Normal vs TTX, V1 + S1), the S1 shank pick + S1 trial
%   metrics, and the stacked-trials viewer. The rest (S1 / V1 ranking figures and correlations, per-frequency
%   correlation, envelope coupling, Normal vs TTX comparisons) is commented out, to bring back one at a time.
%   Then the condition-agnostic part (after the stacked trials): every trial of an animal, both conditions pooled, is
%   scored by its S1 negative peak (picked shanks, the rk_npkch channels with the most negative POOLED trial-mean peak)
%   and grouped as % of the animal's ceiling (mean of its 3 most negative peaks; quartile groups <25 / 25-50 / 50-75 /
%   >=75 %, as the StateEffects ceiling bins). On those groups instead of the conditions: the time course (3 figures),
%   the added-power spectrum vs a stim-free null (each group its own null), the TEMPORARY ShankRank time course, the
%   pre-stim power spectrum, and every trial of an animal stacked in one panel, sorted by the S1 peak (s = recording order).
%   Then S1 vs V1 on the same pooled trials, one result per animal and across animals with no condition split (as
%   NNx_StochRes_WhiskerOnlyEffects_multianimal.m, where an animal is one recording): the V1 trial ranking + S1 vs V1
%   rank correlations, the per-frequency trial correlation of the S1 vs V1 % change spectra (vs a stim-free null), the
%   same with S1 = its MUA (rate and rate spectrum of the peak whisker shank's top mua_ntop channels, do_s1mua). In the
%   correlation scatters each trial's dot is black (Normal) or red (TTX). The S1 vs V1 coherence / phase lag / Granger
%   per channel pair (do_coh) is there too but commented out for now. The by-condition versions of these
%   stay commented out further down.
%
% Inputs:
%   <animal>-<stim>-LFP.mat (picked by hand, one picker per condition), from NNx_BaseAnalysis.m:
%     stim_lfp_stimchunks (double, trials x samples x channels) - peri-stimulus LFP, uV, 1 kHz, stimulus at
%       stim_onset_lfp (both probes' channels, indexed by raw channel ID)
%     tr_keep (double, 1 x trials) - trial numbers kept upstream
%     tr_remove (double, 1 x numel(tr_keep)) - 0/1 mask over tr_keep, 1 = bad trial
%     tr_remove_conditional (table, optional) - .Name (string), .TrialIdx (tr_keep values), from
%       NNx_TrialRemove_Conditional.m, only read with tr_conditional_use
%   <animal>-S1shanks.mat in s1_shanks_dir (optional, written by an earlier run's S1 shank pick):
%     s1_shanks_pick (double, 1 x shanks) - picked S1 ProbeMaps columns; also s1_pick_shownfrom (string, the recording
%     the pick was made on), s1_pick_chanlist (double, kept S1 raw channel IDs then), s1_pick_date (string)
%   <animal>-ProbeInfo.mat: ProbeInfo (struct) - .Areas (cell of names), .ProbeMaps{probe} (rows x shanks, raw channel
%     IDs, 0 = no site), .Ch_Remove{probe} (raw channel IDs left out)
%     (do_s1mua) .ShankLabels{2}.(mua_s1_label) (1 x shanks) - S1 probe score; the highest = the S1 MUA shank
%   (do_s1mua) <lfp_dir>\..\Spiking\<animal>\<animal>-<stim>-spiking_results.mat, the spiking file of each picked LFP
%     file (path: \LFP\ -> \Spiking\, -LFP.mat -> -spiking_results.mat; saved -v7.3, read with matfile), variables:
%     stim_spike_stimchunks (double 0/1, trials x samples x channels) - 1 at each threshold crossing onset, 30 kHz,
%       stimulus onset at sample stim_onset_30k (150001) (NNx_BaseAnalysis.m)
%     tr_keep, tr_remove - must equal the LFP file's (checked)
%
% Outputs (workspace; the save section is commented out, the only file written is each animal's S1 shank pick,
%   <animal>-S1shanks.mat in s1_shanks_dir, right after a pick by eye):
%   s1_pickfrom (string, 1 x animals) - where each animal's S1 shanks came from: "Setup", "file" or "by eye"
%   umouse, ucond (double, 1 x units) - animal (index into mice) and condition (index into cond_names) of each unit
%   ulab (string, 1 x units) - unit labels, e.g. "20260508-p9 TTX"
%   lfp_raw (cell, 1 x units) [trials x t_lfp x kept V1 channels] - uV, single, no filter
%   trinfo (cell, 1 x units) [trials x 2] - file number within the unit, trial (tr_keep value)
%   ntrials (double, units x 1); chanlist / chrow / chshank / chorder / pmaps (cell, 1 x units) - kept channels
%   tc_t (ms), tc_f (Hz) - time course window centers and frequencies
%   tc_dlin (cell, 1 x units) [freqs x channels x times] - added power, % of median pre-stim power
%   tc_trdlin (cell, 1 x units) [freqs x channels x trials] - each trial's added power over null_post_ms, %
%   tc_psd (dB), tc_hflin / tc_lflin (%), tc_offset (dB), tc_exp, tc_r2 (cell, 1 x units) - see the time course section
%   null_f (Hz, freqs x 1); null_real_an (double, units x freqs) - each unit's added-power spectrum, %
%   null_real, null_mid, null_p (double, freqs x conditions) - mean over a condition's animals, its null median, p
%   null_spec (double, freqs x null_iter x conditions) - the stim-free null spectra; null_thr (1 x conditions);
%     null_sig (logical, freqs x conditions) - outside the null, max-statistic corrected
%   tmp_sel (cell, 1 x ShankRank scores){units} - place in chanlist{u} of the ShankRank-picked channels
%   lfp_s1 (cell, 1 x units) [trials x t_lfp x kept S1 channels] - uV, single, the same trials as lfp_raw
%   prepsd_f (double, freqs x 1) - Hz; prepsd_v1 / prepsd_s1 (cell, 1 x units) [freqs x kept V1 / S1 channels] -
%     pre-stim power spectrum (prepsd_ms), uV^2/Hz, mean over all trials
%   s1_shanks (cell, 1 x units) - picked S1 shanks (one pick per animal, the same in both its units);
%     s1_use (cell, 1 x units) [S1 channels x 1] logical - chanlist_s1 channels on those shanks
%   rk_pkch (cell, 1 x units) [rk_npkch x 1] - raw IDs of the S1 channels with the most negative trial-mean peak
%   stk_v1ch, stk_s1ch (double, units x 1) - the V1 / S1 channel each unit shows in the stacked trials;
%     stk_v1tr, stk_s1tr (cell, 1 x units) [shown samples x trials] uV, the bandpassed trials shown ([] = left out);
%     spacing (double) - uV between stacked trials the figure opened with, the same for every unit (the nearest of
%     stk_spacings; the i / o keys change it on the figure only)
%   report, run_notes (string) - the post-run report
%   S1-peak groups (condition-agnostic part; each animal's trials pooled over both conditions, group unit = animal x group):
%     grp_names (string, 1 x groups); grp_units (cell, 1 x animals) - the units pooled, in order; grp_src (cell, 1 x
%       animals) [pooled trials x 2] - unit, row of lfp_raw / lfp_s1; grp_cond (cell) [pooled trials x 1] - condition
%     grp_pkch (cell, 1 x animals) - raw IDs of the S1 channels the peak is measured on, most negative first
%     grp_peak (cell, 1 x animals) [pooled trials x 1] - uV, S1 negative peak; grp_ceiling (double, animals x 1) - uV,
%       sign flipped; grp_pct, grp_bin (cell) [pooled trials x 1] - % of the ceiling, group (index into grp_names)
%     gumouse, gugrp (double, 1 x group units), gulab (string); grp_ntrials (double, group units x 1); grp_ncond (double,
%       group units x conditions) - how many trials of each condition every group holds
%     grp_tc_psd, grp_tc_dlin, grp_tc_hflin, grp_tc_lflin, grp_tc_offset, grp_tc_exp, grp_tc_r2 (cell, 1 x group units) -
%       as the tc_* of the time course (no trdlin)
%     grp_null_real_an (double, group units x freqs); grp_null_real, grp_null_mid, grp_null_p, grp_null_sig (freqs x
%       groups); grp_null_spec (freqs x null_iter x groups); grp_null_thr (1 x groups) - as the null_*, per group
%     grp_prepsd_v1 / grp_prepsd_s1 (cell, 1 x group units) [freqs x kept V1 / S1 channels] - uV^2/Hz, mean over the group
%     grp_stk_v1ch, grp_stk_s1ch (double, animals x 1); grp_stk_v1tr, grp_stk_s1tr (cell, 1 x animals) [shown samples x
%       pooled trials] - uV, bandpassed
%     report_grp (string) - each animal's ceiling, S1 channels and group counts, added to the post-run report
%     pool_trdlin (cell, 1 x animals) [freqs x V1 channels x pooled trials] single - each trial's null_post_ms added
%       power, % of the median pre-stim power over ALL the animal's trials (tc_trdlin of the pooled trials)
%   S1 vs V1 on the pooled trials (per animal, trials in grp_src order; names as in the single-condition script):
%     ntrials_pool (double, animals x 1); pool_dlf, pool_plf (cell, 1 x animals) [pooled trials x 1] - uV^2/Hz, rk_dlf /
%       rk_plf stacked; pool_order (cell) [pooled trials x 3] - trials sorted strongest first by each S1 measure
%     v1rk_spec (cell, 1 x animals) [freqs x trials] %, v1rk_inc / v1rk_order [trials x V1 rankings]; rk_all,
%       rk_rhoall, rk_pvall; s1v1_rho (animals x 3 x 4), s1v1_n / s1v1_meanrho / s1v1_p / s1v1_psr / s1v1_pholm (3 x 4)
%     s1sp_spec (cell, 1 x animals) [freqs x trials] % - S1 % change; sp_rhoall (animals x freqs) Spearman; sp_meanrho,
%       sp_n (freqs x 1); spn_rho (animals x freqs x null_iter), spn_p, spn_popnull, spn_mid, spn_thr, spn_sig
%     mua_s1shank (animals x 1), mua_s1ch (cell) - S1 MUA shank and its raw channel IDs; s1mua_rate (cell) [trials x 1]
%       spikes/s; s1mua_spec (cell) [freqs x trials] (spikes/s)^2/Hz; mua_rho (animals x freqs x 2: rate spectrum,
%       rate); mua_meanrho, mua_n; muan_* - its stim-free null (as spn_*, per measure). mua_s1 itself not kept for save
%     (coherence sections commented out for now) coh_pair, coh_lagpair, coh_pairz, coh_pairp, coh_clsig, ... (cell, 1 x animals) [V1 ch x S1 signals x bands x 5]
%       - coherence, |imag|, Granger both ways, time-reversed net Granger: real post, z vs the pair's null, clusters
%     report_s1v1, report_sp, report_mua, report_coh (string) - printed at the end of their sections
%
% Dependencies: NNx_BaseAnalysis.m (LFP files, and the spiking files for do_s1mua), NNx_editProbeInfo_* (ProbeInfo),
%   NNx_TrialRemove_Conditional.m (only with tr_conditional_use). Local function animalslider_keypress at the end of
%   this file. The pooled S1 vs V1 sections need the S1-peak groups and the group time course (pool_trdlin) run first;
%   their nulls need the stim-free null section (do_null = 1: wst, bidx, pidx, t0s, nt0). matfile (base MATLAB),
%   tiedrank / corr / prctile (Statistics Toolbox).
%
% Inferred data contracts (not stated in the upstream headers):
%   - stim_lfp_stimchunks holds trial_ms around the stimulus at 1 kHz, with the stimulus at sample stim_onset_lfp
%   - its 3rd dimension is indexed by raw channel ID (the ProbeMaps values), both probes in one file
%   - the Normal and TTX files of one animal are the same session: same ProbeInfo channels (and later the same S1 shanks)
%   - the S1-peak groups pool both conditions, so they assume the S1 peak means the same in both (if a condition changes
%     S1 itself, the groups partly follow the condition: grp_ncond shows how each group splits)
%   - the pooled S1 vs V1 analyses take the V1 % change with one baseline over both conditions (pool_trdlin), so a
%     condition that shifts V1 power on its own also shows up as a trial-to-trial difference; the S1 side is per trial
%   - (do_s1mua) the spiking file covers the same stretch as the LFP file at 30 samples per ms from stim_onset_30k
%     (checked only that t_lfp doesn't run off the end), dim 3 of stim_spike_stimchunks holds both probes' raw channel
%     IDs like the LFP; ShankLabels{2} has one score per S1 ProbeMaps column

%% Setup: Specify Animals, Conditions, and Analysis Info

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data? (exactly how their LFP file names start: <animal>-<stim>-LFP.mat; animals with both a Normal and a
%TTX whisker recording)
%mice = ["20260508-p9", "20260509-p10", "20261129-p11_1", "20261129-p11_2"];
mice = ["20260616-p7", "20260820-p8", "20260921-p8", "20261011-p7"]
%which probe should I analyze? (must match an entry of ProbeInfo.Areas for every mouse, or a probe number like "1")
region = "V1";

%which two conditions? (you'll pick each one's files next, every animal at once: e.g. whisker + whisker_2 for Normal,
%whisker_TTX + whisker_TTX_2 for TTX; whiskerActive where an animal only has that. Files of one animal and one condition
%are pooled. The comparisons are the 2nd condition minus the 1st)
cond_names = ["Normal","TTX"];

%leave out trials flagged under these conditional trial set names? (made with NNx_TrialRemove_Conditional.m,
%e.g. {"whisker_twitch_artifact"}). {} = no, only tr_remove
tr_conditional_use = {};

%where are the LFP and ProbeInfo files?
lfp_dir = 'E:\Roy\Processed Silicon Probe Data\LFP';
probeinfo_dir = 'E:\Roy\Processed Silicon Probe Data\ProbeInfo';

%Where should I, Matlab, put the results?
save_directory = 'C:\Users\rmissa\Desktop\StochRes_CondCompare_test'; %results in \StochRes_multi, figures in \Figures_StochResMulti
% save_directory = 'E:\Roy\Processed Silicon Probe Data\StochRes';

%%%Windows%%%
stim_onset_lfp = 5001; %sample of stimulus onset (0 ms) in stim_lfp_stimchunks, 1 kHz
trial_ms = [-5000 10000]; %ms, what the LFP files hold around the stimulus (NNx_BaseAnalysis: 5 s before, 10 s after)
pre_ms = [-1300 -300]; %ms, the pre-stim window (the time course baseline)
post_ms = [50 1050; 1050 2050]; %ms, post-stim windows, one per row (only drawn as bars on the time courses)
win_names = ["Pre","Post50","Post1000"]; %names of pre + each post window, in that order
line_hz = [48 52]; %Hz, mains line noise (50 Hz), left out of the 1/f line

%%%Time course (sliding windows, descriptive: where and when does V1 change?)%%%
%run the time course? (spectrum + 1/f background in short sliding windows, no tests)
do_tc = 1;
    % 0 = no
    % 1 = yes
tc_range_ms = [-2000 3000]; %ms, the first window starts here, the last one ends here
tc_win_ms = 500; %ms, window length
tc_step_ms = 100; %ms, step between windows
tc_nw = 2; %multitaper time-halfbandwidth (smooths each spectrum over +/- tc_nw/window length, 4 Hz for 500 ms)
tc_hz = [5 80]; %Hz, the spectrum kept + the range the 1/f line is fit on (no knee; line_hz left out)
tc_lf_hz = [5 45]; %Hz, low band power (rhythms INCLUDED)
hf_hz = [55 80]; %Hz, high band power (above the line noise, mostly background)

%%%Null spectrum (the summary figure: post-stim added power vs stim-free stretches of the same trials)%%%
%compare the post-stim added-power spectrum with a stim-free null? (needs do_tc = 1; keeps the whole trial in memory)
do_null = 1;
    % 0 = no
    % 1 = yes
null_post_ms = [400 1000]; %ms post stimulus, the stretch whose added-power spectrum is compared
null_excl_ms = [0 4000]; %ms, never used for the null (stimulus + its response); the null uses the rest of the trial
null_iter = 1000; %how many null spectra (also the number of trial shuffles in the Normal vs TTX comparisons)
null_alpha = 0.05; %frequencies outside the null, corrected over all frequencies (max statistic)

%%%S1 (probe 2, for the S1 vs V1 trial-by-trial analysis)%%%
%load the S1 probe (the 2nd probe in ProbeInfo) and pick its shanks by eye? (only some shanks sit in the right spot;
%you get one figure per animal, from its 1st condition, and type in the shanks to use for both conditions)
do_s1 = 1;
    % 0 = no
    % 1 = yes
s1_plot_ms = [-100 500]; %ms, the stretch of each channel's trial mean shown for the shank pick
s1_shanks_set = {}; %S1 shanks per mice entry, to skip the pick by eye (e.g. {[2 3], [1 2], ...}; an empty entry = pick
    %that animal by eye); {} = pick every animal by eye
s1_shanks_dir = [save_directory '\S1ShankPicks']; %where each animal's S1 shank pick is saved (<animal>-S1shanks.mat) and
    %loaded from on a rerun or follow-up analysis: an animal with a file skips the pick by eye (delete it to pick again)
%ranking the S1 trials (picked shanks only): which metric, and how much do the rankings agree?
rk_peak_ms = [0 200]; %ms, window for each trial's largest negative peak
rk_psd_ms = null_post_ms; %ms, window for each trial's spectrum (multitaper, psd_nw); the post window, so S1 and V1 trials are ranked on the same stretch
psd_nw = 2; %multitaper time-halfbandwidth of that spectrum
rk_lf_hz = [3 45]; %Hz, low band power
rk_pre_ms = [-300-diff(rk_psd_ms) -300]; %ms, each trial's own baseline for the 3-45 Hz change (same length as rk_psd_ms, ending 300 ms before the stimulus)
rk_psd_hz = [3 80]; %Hz, the spectrum kept and shown in the example plots
rk_npkch = 3; %the negative peak uses only this many picked channels: those with the most negative trial-mean peak
rk_next = 1; %how many trials at each end (weakest / strongest) are averaged for the example plots
%mean TF picture of each animal and condition (S1, picked shanks)
tf_frex = 1:80; %Hz, Morlet wavelet frequencies (wavelets as in NNx_BaseAnalysis / NNx_ITPC_PhaseReset_singleanimal)
tf_cycles = [3 5]; %wavelet cycles at the lowest / highest frequency (fewer cycles = better time resolution)
tf_plot_ms = [-500 2500]; %ms, TF picture range
tf_raw = 0;
    % 0 = dB change from the pre-stim baseline (pre_ms)
    % 1 = raw dB (1/f dominates, the change over time is hard to see)
%ranking the V1 trials (every kept V1 channel; needs do_tc = 1): each trial's null_post_ms % change per frequency
%(time course, null_post_ms windows), median over channels, summed over each range's frequencies
v1rk_bands = [8 20; 25 45; 3 45]; %Hz, one ranking per row
v1rk_sum = [1 2]; %rows of v1rk_bands added together for the 4th ranking (8-20 + 25-45)

%%%S1 vs V1 coherence + Granger%%% (sections commented out for now, the pooled and the by-condition versions)
%coherence, |imaginary coherency|, phase lag and spectral Granger between every kept V1 channel and every S1 signal in
%the post segment, each pair vs its own stim-free null. Needs do_s1 = 1 and do_null = 1 (slow)
do_coh = 0;
    % 0 = no
    % 1 = yes
coh_bands = [8 20; 25 45]; %Hz, one row per band
coh_s1_mode = "channel"; %how S1 goes in:
    % "channel" = each channel of the picked shanks on its own
    % "shank" = the mean LFP of each picked shank
    % "mean" = one mean LFP over all the picked channels
gc_bin_ms = 5; %ms, both signals averaged into bins this long for Granger (5 ms -> 200 Hz: frequencies up to 100 Hz)
gc_order = 26; %how many bins of history the Granger model looks back (26 x 5 ms = 130 ms, about one 8 Hz cycle)
coh_clust_z = 1.645; %cluster-forming threshold: only pairs with a z above this (time-reversed Granger: or below minus this) can join a cluster
coh_clust_mode = "depth"; %which pairs are neighbors (can join one cluster), as env_clust_mode:
    % "depth" = S1 and V1 both: same ProbeMaps row, next shank
    % "s1shank" = S1: same shank, next row; V1: same row, next shank

%%%S1 MUA vs V1 per frequency (do trials with more S1 spiking, or more rhythmic S1 spiking, have more V1 power?)%%%
%the per-frequency trial correlation again (pooled trials per animal), but S1 = its MUA (spiking file, the peak whisker
%shank only) instead of its LFP: each trial's S1 rate and the spectrum of that rate in the post segment (no pre-stim
%baseline: S1 spiking can be 0 without a stimulus) vs the V1 % change (v1rk_spec), vs the same stim-free null. Needs
%do_s1 = 1, do_tc = 1, do_null = 1
do_s1mua = 1;
    % 0 = no
    % 1 = yes
mua_s1_label = "Whisker"; %ShankLabels score on the S1 probe: only the shank with the highest one is used
mua_ntop = 3; %and only the top this many kept channels of that shank (ProbeMaps row 1 = top; fewer = all it has); [] = all its kept channels
stim_onset_30k = 150001; %sample of stimulus onset (0 ms) in stim_spike_stimchunks, 30 kHz (5 s pre-stim)
mua_blk_ms = 200; %ms of trial read from the spiking file at a time (all picked S1 channels at once, ~100-300 MB per read)

%%%S1 vs V1 band-power envelope coupling (do S1 and V1 power go up and down together after the stimulus, at any phase?)%%%
%envelope correlation (plain + orthogonalized) between every kept V1 channel and every S1 channel of the picked shanks,
%in the post segment (null_post_ms), minus what the stimulus-locked power time course gives on its own (trial-shuffle
%predictor), each pair vs its own stim-free null, corrected over pairs with clusters. Needs do_s1 = 1 and do_null = 1
do_env = 1;
    % 0 = no
    % 1 = yes
env_bands = [8 20; 25 45]; %Hz, one row per band
env_bin_ms = 5; %ms, the envelopes are averaged into bins this long
env_lag_ms = 100; %ms, the envelope cross-correlation looks this far each way for the lead / lag (descriptive)
env_edge_ms = 500; %ms, stim-free segments stay this far from the trial ends (filter + Hilbert edges)
env_clust_z = 1.645; %cluster-forming threshold: only pairs with a z above this can join a cluster
env_clust_mode = "depth"; %which pairs are neighbors (can join one cluster):
    % "depth" = S1 and V1 both: same ProbeMaps row, next shank
    % "s1shank" = S1: same shank, next row; V1: same row, next shank

%%%Normal vs TTX (the comparison sections at the end)%%%
%compare the two conditions within each animal (trial shuffles between them) and across animals (paired)?
do_cmp = 1;
    % 0 = no
    % 1 = yes
cmp_clust_z = 1.645; %envelope comparison: only pairs with |z| above this can join a cluster (two-sided)

%%%Statistics (across animals)%%%
min_animals = 3; %fewest animals for a test across animals

%%%Plotting details%%%
%time course pictures? (grand average, each animal, each channel's frequency x time map; needs do_tc = 1)
plot_tc = 1;
%colour each animal's points? (otherwise all grey)
color_animals = 1;
%save the figures?
plotsave = 0;

rng_seed = 1; %fixes the null draws and the shuffles, so a re-run gives the same numbers

%%%nothing else to fill in%%%


%% Data PreProcessing: windows, units and bookkeeping

%windows in one list (pre first), and the stretch of each trial to load
mice = string(mice); %string array, easier to compare
nmice = numel(mice);
cond_names = string(cond_names);
ncond = numel(cond_names);
if ncond ~= 2
    error('cond_names needs exactly two conditions (the comparisons are the 2nd minus the 1st)')
end
winms = [pre_ms; post_ms]; % [windows x 2] ms
nwin = size(winms,1);
if numel(win_names) ~= nwin
    error('win_names needs one name for the pre window and each post window')
end
fs = 1000; %Hz, LFP sampling rate (the spectra)

%units = animal x condition, animal by animal (animal 1 cond 1, animal 1 cond 2, animal 2 cond 1, ...), so the
%sliders and arrow keys flip between the two conditions of one animal. Everything per recording is kept per unit
nunit = nmice*ncond;
umouse = repelem(1:nmice, ncond); % [1 x units] animal of each unit (index into mice)
ucond = repmat(1:ncond, 1, nmice); % [1 x units] condition of each unit (index into cond_names)
ulab = mice(umouse) + " " + cond_names(ucond); % [1 x units] labels, e.g. "20260508-p9 TTX"

%what's kept: the windows, the time course stretch, and with do_null the whole trial
keep_ms = [winms(1,1) max(winms(:,2))]; %ms, the stored stretch
if do_tc == 1
    keep_ms = [min(keep_ms(1), tc_range_ms(1)) max(keep_ms(2), tc_range_ms(2))]; %also covers the time course
end
if do_null == 1
    keep_ms = trial_ms; %the whole trial (the null draws its fake trials from the stim-free parts)
end
loadsamp = stim_onset_lfp + (keep_ms(1):keep_ms(2)-1); %samples of stim_lfp_stimchunks
inkeep = 1:numel(loadsamp); %(all of the loaded stretch is kept; the S1 loading uses loadsamp(inkeep) like the original)
t_lfp = keep_ms(1):keep_ms(2)-1; % [1 x samples] ms, 0 = stimulus onset (lfp_raw)

run_notes = strings(0,1); %problems for the report at the end


%% Data Extraction: pick the LFP files (all animals at once, one picker per condition)

%one file picker per condition, every animal's files at once
superCondis_dir = cell(1,ncond);
for con = 1:ncond
    superCondis_dir{con} = uipickfiles('FilterSpec',lfp_dir,'Prompt',['Choose ' char(cond_names(con)) ' whisker LFP files (all animals)'],'REFilter','-LFP\.mat$');
    if iscell(superCondis_dir{con}) == false
        error(['No files picked for ' char(cond_names(con))])
    end
end

%which mouse is each file from? (file names start with animal-)
condiFileMice = cell(1,ncond); %per file, index into mice
for con = 1:ncond
    for file = 1:numel(superCondis_dir{con})
        [~,fname] = fileparts(superCondis_dir{con}{file});
        m = [];
        for i = 1:nmice
            if startsWith(fname, mice(i) + "-")
                m(end+1) = i; %#ok<SAGROW>
            end
        end
        if numel(m) ~= 1
            error([char(cond_names(con)) ': file "' fname '" matches ' num2str(numel(m)) ' of the listed mice (needs exactly 1)'])
        end
        condiFileMice{con}(file) = m;
    end
end

%are both conditions of an animal the same stimulus? (file name minus the animal, -LFP, _TTX and the _2 / _3 repeat
%number, lowercase: whisker vs whiskerActive would not match)
stimtype = cell(nmice,ncond); %{animals x conditions} string list of the stimulus names picked
for con = 1:ncond
    for file = 1:numel(superCondis_dir{con})
        m = condiFileMice{con}(file);
        [~,fname] = fileparts(superCondis_dir{con}{file});
        st = lower(extractAfter(string(fname), mice(m) + "-"));
        st = regexprep(st, '-lfp$', '');
        st = regexprep(st, '_ttx', '');
        st = regexprep(st, '_\d+$', '');
        stimtype{m,con} = unique([stimtype{m,con}; st]);
    end
end
for m = 1:nmice
    if isempty(stimtype{m,1}) == false && isempty(stimtype{m,2}) == false && isequal(stimtype{m,1}, stimtype{m,2}) == false
        run_notes(end+1) = mice(m) + ": the two conditions are different stimuli (" + cond_names(1) + " " + ...
            strjoin(stimtype{m,1}, "/") + ", " + cond_names(2) + " " + strjoin(stimtype{m,2}, "/") + ")"; %#ok<SAGROW>
    end
end


%% Data Extraction: each animal's probe and kept channels (ProbeInfo)

%load each animal's ProbeInfo, find the probe of the region, and its kept channels (probe minus Ch_Remove). One load
%per animal, then copied to both its units (same session, same probe)
mouseProbe = zeros(nmice,1); %probe index used per animal
pmaps = cell(1,nmice); %{animals} [rows x shanks] raw channel IDs, 0 = no site
chanlist = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
chrow = cell(1,nmice); %{animals} ProbeMaps row of each kept channel
chshank = cell(1,nmice); %{animals} ProbeMaps column (shank)
chorder = cell(1,nmice); %{animals} channel order shank by shank, top to bottom
for m = 1:nmice
    pf = fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat");
    if isfile(pf) == false
        error(['No ProbeInfo file for ' char(mice(m)) ': ' char(pf)])
    end
    pinfo = load(pf,'ProbeInfo');
    pinfo = pinfo.ProbeInfo;
    prb = find(strcmp(string(pinfo.Areas), region));
    if isempty(prb) %region can also be a probe number
        prb = str2double(region);
    end
    if numel(prb) ~= 1 || isnan(prb)
        error([char(mice(m)) ': region "' char(region) '" does not pick exactly one probe in ProbeInfo.Areas'])
    end
    mouseProbe(m) = prb;

    %kept channels and where they sit on the probe
    pmaps{m} = pinfo.ProbeMaps{prb};
    chremove = [];
    if numel(pinfo.Ch_Remove) >= prb
        chremove = pinfo.Ch_Remove{prb};
    end
    chanlist{m} = setdiff(nonzeros(pmaps{m}), chremove(:)); %sorted column of raw channel IDs
    nch = numel(chanlist{m});
    chrow{m} = zeros(nch,1);
    chshank{m} = zeros(nch,1);
    for ch = 1:nch
        [chrow{m}(ch), chshank{m}(ch)] = find(pmaps{m} == chanlist{m}(ch)); %where this channel sits on the probe
    end
    [~,chorder{m}] = sortrows([chshank{m} chrow{m}]);
end
clear pinfo

%from here on everything is per unit: copy each animal's probe to both its units
mouseProbe = mouseProbe(umouse); % [units x 1]
pmaps = pmaps(umouse); %{units}
chanlist = chanlist(umouse);
chrow = chrow(umouse);
chshank = chshank(umouse);
chorder = chorder(umouse);


%% Data Extraction: load the good trials of every file (V1 LFP)

lfp_raw = cell(1,nunit); %{units} [trials x t_lfp x kept channels] uV, single, no filter
trinfo = cell(1,nunit); %{units} [trials x 2] file number within the unit, trial (tr_keep value)
filesused = strings(0,4); %animal, condition, file, trials left out by tr_conditional_use (for the report)
filenum = zeros(nunit,1); %files loaded so far per unit

tic
for con = 1:ncond
    for file = 1:numel(superCondis_dir{con})
        m = condiFileMice{con}(file);
        u = (m-1)*ncond + con; %this animal's unit of this condition
        [~,fname] = fileparts(superCondis_dir{con}{file});
        disp(['Loading: ' fname])
        d = load(superCondis_dir{con}{file},'stim_lfp_stimchunks','tr_keep','tr_remove');
        if numel(d.tr_remove) ~= numel(d.tr_keep)
            error([fname ': tr_remove is not a 0/1 mask over tr_keep (old format). Run the file through NNx_TrialRemove_Conditional first'])
        end
        if loadsamp(1) < 1 || loadsamp(end) > size(d.stim_lfp_stimchunks,2)
            error([fname ': the windows run off the end of the trials (' num2str(size(d.stim_lfp_stimchunks,2)) ' samples)'])
        end
        trs = d.tr_keep(d.tr_remove == 0); %good trials
        trs = trs(:);

        %leave out the trials flagged under tr_conditional_use (TrialIdx = tr_keep values)
        nexcl = 0;
        if isempty(tr_conditional_use) == false
            if any(strcmp(who('-file',superCondis_dir{con}{file}),'tr_remove_conditional'))
                tc = load(superCondis_dir{con}{file},'tr_remove_conditional');
                tc = tc.tr_remove_conditional;
            else
                tc = table('Size',[0,2],'VariableTypes',{'string','double'},'VariableNames',{'Name','TrialIdx'});
            end
            for i = 1:numel(tr_conditional_use)
                namerows = strcmp(tc.Name, tr_conditional_use{i});
                if any(namerows) == false
                    run_notes(end+1) = string(fname) + ": never evaluated for " + tr_conditional_use{i} + ", none of its trials left out"; %#ok<SAGROW>
                    continue
                end
                flagged = ismember(trs, tc.TrialIdx(namerows));
                nexcl = nexcl + sum(flagged);
                trs = trs(flagged == false);
            end
        end

        %the stored copy (no filter, the kept stretch), pooled with the unit's other files
        lfp_raw{u} = cat(1, lfp_raw{u}, single(d.stim_lfp_stimchunks(trs, loadsamp, chanlist{u}))); %[good trials x t_lfp x kept channels] uV
        clear d

        filenum(u) = filenum(u) + 1;
        trinfo{u} = cat(1, trinfo{u}, [repmat(filenum(u),numel(trs),1) trs]);
        filesused(end+1,:) = [mice(m) cond_names(con) string(superCondis_dir{con}{file}) string(nexcl)]; %#ok<SAGROW>
    end
end
elapsed_time = toc;
fprintf('loading execution time: %.2f seconds\n', elapsed_time);

%trial counts, and units without any files
ntrials = zeros(nunit,1);
for u = 1:nunit
    ntrials(u) = size(lfp_raw{u},1);
    if ntrials(u) == 0
        run_notes(end+1) = ulab(u) + ": no trials (no file picked?), left out of everything"; %#ok<SAGROW>
    end
end


%% Data Analysis: time course of the spectrum and the 1/f background (sliding windows)

%Descriptive, to see WHEN and at which frequencies V1 changes after the whisker stimulus, so the Pre / Post windows can
%be chosen (once, from the grand average). tc_win_ms windows every tc_step_ms over tc_range_ms, and in each one, per
%channel: the multitaper spectrum (tc_nw) of every trial (its mean taken out); the added power (each trial's power
%minus the median of its own pre_ms windows, median over trials, as % of the typical pre-stim power) per frequency
%and for the mean power over hf_hz and tc_lf_hz; and the 1/f background WITHOUT a knee (a straight line in log-log:
%log10 power = b - exponent*log10(f), short windows can't pin a knee down) on the trial-median spectrum, fit in the same
%two passes as above (every point, then only the points on or under that line), line_hz left out. Each window is
%labelled by its centre, so a change at 0 ms starts to show from -tc_win_ms/2
if do_tc == 1
    disp('Time course: sliding-window spectra and 1/f background')
    tic

    %window starts and centres, the tapers (made once), and the frequencies kept
    tc_starts = tc_range_ms(1) : tc_step_ms : tc_range_ms(2) - tc_win_ms; %ms
    tc_t = tc_starts + tc_win_ms/2; % [1 x times] ms, window centres
    ntc = numel(tc_t);
    tc_tapers = dpss(tc_win_ms, tc_nw, 2*tc_nw - 1); % [window samples x tapers]
    tc_ntap = size(tc_tapers,2);
    tc_nfft = 2^nextpow2(tc_win_ms);
    tc_fall = (0:tc_nfft/2)' * fs/tc_nfft; %Hz
    tc_fkeep = tc_fall >= tc_hz(1) & tc_fall <= tc_hz(2);
    tc_f = tc_fall(tc_fkeep); % [freqs x 1] Hz
    tc_nf = numel(tc_f);
    tc_notline = true(tc_nf,1); %frequencies the line is fit on
    for b = 1:size(line_hz,1)
        tc_notline(tc_f >= line_hz(b,1) & tc_f <= line_hz(b,2)) = false;
    end
    tc_logf = log10(tc_f(tc_notline)); %log10 Hz of the fit points
    tc_hfmask = tc_f >= hf_hz(1) & tc_f <= hf_hz(2) & tc_notline; %the band powers (line noise out)
    tc_lfmask = tc_f >= tc_lf_hz(1) & tc_f <= tc_lf_hz(2) & tc_notline;
    tc_base = tc_starts >= pre_ms(1) & tc_starts + tc_win_ms <= pre_ms(2); %windows that lie fully inside pre_ms = the baseline in the pictures
    tc_post = tc_starts >= null_post_ms(1) & tc_starts + tc_win_ms <= null_post_ms(2); %windows fully inside null_post_ms (kept per trial for the V1 ranking)
    if any(tc_post) == false
        error(['null_post_ms (' num2str(null_post_ms) ' ms) has to hold at least one whole tc_win_ms window (' num2str(tc_win_ms) ' ms) inside tc_range_ms'])
    end

    tc_psd = cell(1,nunit); %{units} [freqs x channels x times] dB, median over trials (the 1/f line is fit on it)
    tc_dlin = cell(1,nunit); %{units} [freqs x channels x times] added power (linear, trial minus its own pre_ms, median over trials), % of median pre-stim power
    tc_trdlin = cell(1,nunit); %{units} [freqs x channels x trials] the same % change for each trial, mean over the tc_post windows
    tc_hflin = cell(1,nunit); %{units} [channels x times] the same for the mean linear power over hf_hz, %
    tc_lflin = cell(1,nunit); %{units} [channels x times] the same over tc_lf_hz, %
    tc_bandmask = [tc_hfmask tc_lfmask]; % [freqs x 2] the two bands (line noise out)
    tc_offset = cell(1,nunit); %{units} [channels x times] the line's power at 1 Hz, dB
    tc_exp = cell(1,nunit); %{units} [channels x times] exponent (minus the slope, bigger = steeper)
    tc_r2 = cell(1,nunit); %{units} [channels x times] R^2 of the line on every fit point
    for u = 1:nunit
        ntr = ntrials(u);
        nch = numel(chanlist{u});
        if ntr == 0
            continue
        end
        disp(['Time course: ' char(ulab(u))])

        %spectra, channel by channel, window by window
        tc_psd{u} = nan(tc_nf,nch,ntc);
        tc_dlin{u} = nan(tc_nf,nch,ntc);
        tc_trdlin{u} = zeros(tc_nf,nch,ntr,'single');
        tc_hflin{u} = nan(nch,ntc);
        tc_lflin{u} = nan(nch,ntc);
        for ch = 1:nch
            PtrL = zeros(tc_nf,ntr,ntc,'single'); %[freqs x trials x times] uV^2/Hz, every trial's own window spectra
            for it = 1:ntc
                X = double(lfp_raw{u}(:, t_lfp >= tc_starts(it) & t_lfp < tc_starts(it) + tc_win_ms, ch))'; %[window samples x trials] uV
                X = X - mean(X,1); %each trial's own mean out
                P = zeros(tc_nfft/2+1, ntr);
                for j = 1:tc_ntap
                    Y = fft(X .* tc_tapers(:,j), tc_nfft);
                    P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                end
                P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz
                P(2:end-1,:) = 2*P(2:end-1,:);
                tc_psd{u}(:,ch,it) = 10*log10(median(P(tc_fkeep,:),2)); %dB of the trial-median power (the typical trial)
                PtrL(:,:,it) = P(tc_fkeep,:);
            end

            %added power, linear (uV^2/Hz): each trial minus its own pre-stim (median of its pre_ms windows), median
            %over trials, as % of the typical pre-stim power (median over trials, one number per frequency or band)
            trbaseL = median(PtrL(:,:,tc_base),3); % [freqs x trials]
            tc_dlin{u}(:,ch,:) = 100 * median(PtrL - trbaseL, 2) ./ median(trbaseL, 2);
            tc_trdlin{u}(:,ch,:) = reshape(100 * mean(PtrL(:,:,tc_post) - trbaseL, 3) ./ median(trbaseL, 2), tc_nf, 1, ntr); %each trial, null_post_ms
            for b = 1:2
                bandL = mean(PtrL(tc_bandmask(:,b),:,:),1); % [1 x trials x times] mean linear power over the band
                bandbase = median(bandL(:,:,tc_base),3); % [1 x trials]
                bandadd = 100 * median(bandL - bandbase, 2) / median(bandbase); % [1 x 1 x times] %
                if b == 1
                    tc_hflin{u}(ch,:) = bandadd(:);
                else
                    tc_lflin{u}(ch,:) = bandadd(:);
                end
            end
        end

        %the 1/f line of each channel and window: every point, then only the points on or under that first line
        tc_offset{u} = nan(nch,ntc);
        tc_exp{u} = nan(nch,ntc);
        tc_r2{u} = nan(nch,ntc);
        for ch = 1:nch
            for it = 1:ntc
                lp = tc_psd{u}(tc_notline,ch,it) / 10; %log10 power
                c = polyfit(tc_logf, lp, 1); %first pass, every point
                under = lp - polyval(c, tc_logf) <= 0;
                c = polyfit(tc_logf(under), lp(under), 1); %second pass, the rhythm bumps left out
                tc_offset{u}(ch,it) = 10*c(2); %dB at 1 Hz (log10 f = 0)
                tc_exp{u}(ch,it) = -c(1);
                tc_r2{u}(ch,it) = 1 - sum((lp - polyval(c,tc_logf)).^2) / sum((lp - mean(lp)).^2);
            end
        end
    end
    clear X P Y PtrL trbaseL bandL
    elapsed_time = toc;
    fprintf('execution time: %.2f seconds\n', elapsed_time);
end


%% Data Analysis: added-power spectrum vs a stim-free null

%Is the post-stim added power (tc_dlin, averaged over the windows inside null_post_ms) more than what the same
%pipeline gives with no stimulus at all? The null takes fake trials from the stim-free parts of the same trials (the
%whole trial minus null_excl_ms; stims are >= 15 s apart, so no other stimulus is in there): each real trial gets a
%random fake onset t0 there, with its fake baseline and fake post windows at exactly the real offsets (the pre_ms
%windows and the null_post_ms windows, shifted by t0). Then exactly the real steps: each fake trial's power minus the
%median of its own fake baseline windows, median over trials, / median over trials of the baselines, x 100; mean over
%the post windows; median over channels; mean over the animals OF ONE CONDITION = one null spectrum, null_iter times,
%each condition its own (the conditions are never pooled). The window spectra are made once (every 500 ms window on
%the tc_step_ms grid in the stim-free parts), the iterations only pick windows.
%Test, per condition: per frequency, how far the real spectrum is from the null median; corrected over all frequencies
%with the max statistic (each null spectrum's largest distance over frequencies; its 1 - null_alpha percentile = null_thr)
if do_null == 1 && do_tc == 1
    disp('Null: stim-free fake trials through the same added-power steps')
    tic
    rng(rng_seed) %the same null on a re-run

    %the real windows (starts, ms): baseline = the time course baseline, post = fully inside null_post_ms
    base_st = tc_starts(tc_base);
    post_st = tc_starts(tc_starts >= null_post_ms(1) & tc_starts + tc_win_ms <= null_post_ms(2));
    nbase = numel(base_st);
    npost = numel(post_st);

    %every window in the stim-free parts (same grid as the time course), and the fake onsets that fit all their windows
    nullstretch = [t_lfp(1) null_excl_ms(1); null_excl_ms(2) t_lfp(end)+1]; %ms, the two stim-free parts
    wst = []; %window starts, ms
    for b = 1:2
        wst = [wst, nullstretch(b,1) : tc_step_ms : nullstretch(b,2) - tc_win_ms]; %#ok<AGROW>
    end
    nw = numel(wst);
    t0all = unique(wst - base_st(1)); %candidate fake onsets
    t0ok = false(size(t0all));
    for v = 1:numel(t0all)
        t0ok(v) = all(ismember(base_st + t0all(v), wst)) && all(ismember(post_st + t0all(v), wst)); %all its windows stim-free
    end
    t0s = t0all(t0ok); %ms, the usable fake onsets
    nt0 = numel(t0s);
    bidx = zeros(nt0,nbase); %which of the wst windows are each fake onset's baseline windows
    pidx = zeros(nt0,npost); %and its post windows
    for v = 1:nt0
        [~,bidx(v,:)] = ismember(base_st + t0s(v), wst);
        [~,pidx(v,:)] = ismember(post_st + t0s(v), wst);
    end

    %the real spectrum: per unit, mean of tc_dlin over the post windows, median over channels; per condition the mean
    %over its animals
    null_f = tc_f; % [freqs x 1] Hz
    nulluse = find(ntrials > 0)'; %units with data
    null_real_an = nan(nunit,tc_nf); %[units x freqs] % added
    realpost = ismember(tc_starts, post_st);
    for u = nulluse
        null_real_an(u,:) = median(mean(tc_dlin{u}(:,:,realpost),3),2,'omitnan')';
    end
    null_real = nan(tc_nf,ncond); % [freqs x conditions] mean over the animals of each condition
    for con = 1:ncond
        null_real(:,con) = mean(null_real_an(ucond == con,:),1,'omitnan')';
    end

    %each animal's window spectra (linear) and every fake onset's baseline (median of its baseline windows), made once
    PLr = cell(1,nunit); %{units} [(freqs*channels) x (trials*windows)] uV^2/Hz, column = trial + (window-1)*trials
    Br = cell(1,nunit); %{units} [(freqs*channels) x (trials*fake onsets)] the baselines, column = trial + (onset-1)*trials
    for u = nulluse
        ntr = ntrials(u);
        nch = numel(chanlist{u});
        PL = zeros(tc_nf,nch,ntr,nw,'single'); %[freqs x channels x trials x windows]
        for ch = 1:nch
            for iw = 1:nw
                X = double(lfp_raw{u}(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms, ch))'; %[window samples x trials] uV
                X = X - mean(X,1); %each trial's own mean out
                P = zeros(tc_nfft/2+1, ntr);
                for j = 1:tc_ntap
                    Y = fft(X .* tc_tapers(:,j), tc_nfft);
                    P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                end
                P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz (same as the time course)
                P(2:end-1,:) = 2*P(2:end-1,:);
                PL(:,ch,:,iw) = reshape(P(tc_fkeep,:), tc_nf, 1, ntr);
            end
        end
        B = zeros(tc_nf,nch,ntr,nt0,'single');
        for v = 1:nt0
            B(:,:,:,v) = median(PL(:,:,:,bidx(v,:)),4);
        end
        PLr{u} = reshape(PL, tc_nf*nch, ntr*nw);
        Br{u} = reshape(B, tc_nf*nch, ntr*nt0);
    end
    clear PL B X P Y

    %the null spectra: every unit draws one fake onset per real trial, then the real steps; the mean per condition
    null_spec = nan(tc_nf,null_iter,ncond); % [freqs x iterations x conditions] % added, mean over the animals of each condition
    for it = 1:null_iter
        if mod(it,100) == 0
            disp(['Null: draw ' num2str(it) ' of ' num2str(null_iter)])
        end
        itspec = nan(nunit,tc_nf);
        for u = nulluse
            ntr = ntrials(u);
            nch = numel(chanlist{u});
            pick = randi(nt0, ntr, 1); %each trial's fake onset
            bas = Br{u}(:, (1:ntr)' + (pick-1)*ntr); % [(freqs*channels) x trials] each fake trial's baseline
            den = median(bas,2); %typical baseline power
            addm = zeros(tc_nf*nch,1);
            for k = 1:npost
                pw = PLr{u}(:, (1:ntr)' + (pidx(pick,k)-1)*ntr); % [(freqs*channels) x trials] that post window
                addm = addm + 100 * median(pw - bas, 2) ./ den / npost; %mean over the post windows
            end
            itspec(u,:) = median(reshape(addm, tc_nf, nch),2,'omitnan')'; %median over channels
        end
        for con = 1:ncond
            null_spec(:,it,con) = mean(itspec(ucond == con,:),1,'omitnan')';
        end
    end
    clear PLr Br

    %the test, per condition: distance from the null median, corrected over frequencies by the largest distance of each
    %null spectrum
    null_mid = nan(tc_nf,ncond); % [freqs x conditions]
    null_p = nan(tc_nf,ncond); % [freqs x conditions] two-sided, uncorrected
    null_thr = nan(1,ncond); %% added
    null_sig = false(tc_nf,ncond); % [freqs x conditions] outside the null, corrected
    for con = 1:ncond
        ns_c = null_spec(:,:,con); % [freqs x iterations]
        null_mid(:,con) = median(ns_c,2);
        null_p(:,con) = (1 + sum(abs(ns_c - null_mid(:,con)) >= abs(null_real(:,con) - null_mid(:,con)), 2)) / (null_iter + 1);
        null_thr(con) = prctile(max(abs(ns_c - null_mid(:,con)),[],1), 100*(1 - null_alpha));
        null_sig(:,con) = abs(null_real(:,con) - null_mid(:,con)) > null_thr(con);
    end
    clear ns_c
    if nt0 < 10
        run_notes(end+1) = "Null: only " + nt0 + " possible fake onsets per trial (null_excl_ms / trial_ms leave little stim-free time)";
    end
    elapsed_time = toc;
    fprintf('null execution time: %.2f seconds\n', elapsed_time);
end


%% Data Visualization: time course (grand average, each animal, each channel)

%Descriptive, no tests. The maps and the two band powers are the ADDED power (linear: each trial's power minus the
%median of its own pre_ms windows, median over trials, as % of the typical pre-stim power): red = activity added,
%blue = activity removed, white = none. The 1/f offset and exponent (fit on the trial-median spectrum) have no linear
%form: they are the change from the mean of the pre_ms windows. Window centres between -tc_win_ms/2 and +tc_win_ms/2
%still mix pre and post data (shaded / dashed lines). The current Pre / Post windows are drawn as coloured bars at the
%top of the time courses, for reference.
%  figure 1: all animals (map = mean over animals of each animal's channel median; thin line = one animal, thick = mean)
%  figure 2: each animal (slider): its channel-median map, and its channels' time courses (grey) with the median (black)
%  figure 3: each animal (slider): every channel's own map, placed like the probe
if do_tc == 1 && plot_tc == 1
    disp('Time course: Making some pictures for you')
    if plotsave == 1 && isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    wincols = [0.45 0.45 0.45; 0.85 0.10 0.10; 0.93 0.55 0.10]; %Pre grey, then one colour per post window
    wincols = wincols(1 + mod(0:nwin-1, size(wincols,1)),:);
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
        anicols = anicols(umouse,:); %per unit: both conditions of an animal in its colour
    else
        anicols = repmat([0.5 0.5 0.5],nunit,1);
    end
    tcuse = find(ntrials > 0)'; %animals with data
    tcmeas = {tc_offset, tc_exp, tc_hflin, tc_lflin}; %the four time courses
    tcnames = ["1/f offset (dB at 1 Hz)", "1/f exponent (no knee)", hf_hz(1) + "-" + hf_hz(2) + " Hz added power", ...
        tc_lf_hz(1) + "-" + tc_lf_hz(2) + " Hz added power (rhythms incl.)"];
    linelabels = ["change from pre-stim (dB)", "change from pre-stim", "added, % of pre-stim band power", ...
        "added, % of pre-stim band power"]; %y label of each line plot
    maplabel = '% of pre-stim power (added)';
    modetxt = "added power (linear, each trial minus its own pre-stim, median over trials, % of median pre-stim power)";

    %each animal's channel median of the added power, and of the four time courses (offset / exponent as change from pre_ms)
    tc_dpsd = cell(1,nunit); %{units} [freqs x channels x times] added power, %
    tcmap = nan(tc_nf,ntc,nunit); %[freqs x times x animals] channel median
    tcdmeas = cell(1,numel(tcmeas)); %{measures}{units} [channels x times]
    tcline = cell(1,numel(tcmeas)); %{measures} [units x times] channel median
    for i = 1:numel(tcmeas)
        tcdmeas{i} = cell(1,nunit);
        tcline{i} = nan(nunit,ntc);
    end
    for u = tcuse
        tc_dpsd{u} = tc_dlin{u};
        tcmap(:,:,u) = reshape(median(tc_dpsd{u},2,'omitnan'), tc_nf, ntc);
        for i = 1:numel(tcmeas)
            if i <= 2
                tcdmeas{i}{u} = tcmeas{i}{u} - mean(tcmeas{i}{u}(:,tc_base),2); %offset / exponent: change from pre_ms
            else
                tcdmeas{i}{u} = tcmeas{i}{u}; %band powers: already the added power
            end
            tcline{i}(u,:) = median(tcdmeas{i}{u},1,'omitnan');
        end
    end
    maplim = max(prctile(abs(tcmap(:)),99), eps); %colour limit of the maps (99th percentile, so one outlier doesn't wash it out)
    mixband = [-tc_win_ms/2 tc_win_ms/2]; %window centres that still mix pre and post

    %--- figure 1: all animals, one block of rows per condition (each the mean over that condition's animals only) ---
    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(2*ncond,numel(tcmeas),'TileSpacing','compact');
    title(tl, char(region + "-Probe time course, whisker only, all animals, each condition on its own (" + tc_win_ms + ...
        " ms windows every " + tc_step_ms + " ms, " + modetxt + ")"), 'Interpreter','none')
    for con = 1:ncond
        cuse = tcuse(ucond(tcuse) == con); %this condition's units with data

        %the map: mean over this condition's animals of each animal's channel-median change
        ax = nexttile(tl, [1 numel(tcmeas)]);
        imagesc(ax, tc_t, tc_f, mean(tcmap(:,:,cuse),3,'omitnan'))
        axis(ax,'xy')
        colormap(ax, bwr)
        clim(ax, [-maplim maplim])
        cb = colorbar(ax);
        cb.Label.String = maplabel;
        xline(ax, 0, 'k', 'LineWidth',1.5)
        xline(ax, mixband, '--k')
        xlabel(ax, 'window centre (ms)')
        ylabel(ax, 'Hz')
        title(ax, cond_names(con) + ": spectrum, per-trial baseline (median of its pre-stim windows), median over trials, mean of " + ...
            numel(cuse) + " animals (dashed: windows mixing pre and post)", 'FontSize',9)

        %the four time courses: one thin line per animal, the mean thick (same y range in both conditions)
        for i = 1:numel(tcmeas)
            ax = nexttile(tl);
            hold(ax,'on')
            patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none', 'HandleVisibility','off')
            for u = cuse
                plot(ax, tc_t, tcline{i}(u,:), '-', 'Color',anicols(u,:), 'LineWidth',0.8, 'DisplayName',mice(umouse(u)))
            end
            plot(ax, tc_t, mean(tcline{i}(cuse,:),1,'omitnan'), 'k-', 'LineWidth',2.5, 'DisplayName','mean')
            yline(ax, 0, ':k', 'HandleVisibility','off')
            xline(ax, 0, 'k', 'HandleVisibility','off')
            hold(ax,'off')
            xlim(ax, [tc_t(1) tc_t(end)])
            yl = [min(tcline{i}(:)) max(tcline{i}(:))];
            if all(isfinite(yl)) && yl(2) > yl(1)
                ylim(ax, yl + [-0.1 0.25]*diff(yl)) %room at the top for the window bars
            end
            %the current analysis windows as bars at the top
            yl = ylim(ax);
            hold(ax,'on')
            for w = 1:nwin
                plot(ax, winms(w,:), yl(2) - w*0.05*diff(yl)*[1 1], '-', 'Color',wincols(w,:), 'LineWidth',3, 'HandleVisibility','off')
            end
            hold(ax,'off')
            xlabel(ax, 'window centre (ms)')
            ylabel(ax, linelabels(i))
            title(ax, cond_names(con) + ": " + tcnames(i), 'FontSize',9)
        end
    end
    lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';
    if plotsave == 1
        savefig(gcf,[save_directory '\Figures_StochResMulti\TimeCourse_allanimals_' char(region)],'compact')
    end

    %--- figure 2: each animal (slider) ---
    tcfig = figure();
    set(tcfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(tcuse)
        u = tcuse(a);
        pan = uipanel(tcfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan,2,numel(tcmeas),'TileSpacing','compact');
        title(tl, char(ulab(u) + " " + region + "-Probe time course, " + numel(chanlist{u}) + " channels, " + ntrials(u) + ...
            " trials (" + modetxt + ")"), 'Interpreter','none')

        %its channel-median map
        ax = nexttile(tl, [1 numel(tcmeas)]);
        imagesc(ax, tc_t, tc_f, tcmap(:,:,u))
        axis(ax,'xy')
        colormap(ax, bwr)
        clim(ax, [-maplim maplim])
        cb = colorbar(ax);
        cb.Label.String = maplabel;
        xline(ax, 0, 'k', 'LineWidth',1.5)
        xline(ax, mixband, '--k')
        xlabel(ax, 'window centre (ms)')
        ylabel(ax, 'Hz')
        title(ax, 'spectrum, per-trial baseline (median of its pre-stim windows), median over trials, median over channels', 'FontSize',9)

        %its channels' time courses (grey) and their median (black)
        for i = 1:numel(tcmeas)
            ax = nexttile(tl);
            hold(ax,'on')
            patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none')
            plot(ax, tc_t, tcdmeas{i}{u}', '-', 'Color',[0.7 0.7 0.7])
            plot(ax, tc_t, tcline{i}(u,:), 'k-', 'LineWidth',2)
            yline(ax, 0, ':k')
            xline(ax, 0, 'k')
            hold(ax,'off')
            xlim(ax, [tc_t(1) tc_t(end)])
            yl = [min(tcdmeas{i}{u}(:)) max(tcdmeas{i}{u}(:))];
            if all(isfinite(yl)) && yl(2) > yl(1)
                ylim(ax, yl + [-0.1 0.25]*diff(yl))
            end
            yl = ylim(ax);
            hold(ax,'on')
            for w = 1:nwin
                plot(ax, winms(w,:), yl(2) - w*0.05*diff(yl)*[1 1], '-', 'Color',wincols(w,:), 'LineWidth',3)
            end
            hold(ax,'off')
            xlabel(ax, 'window centre (ms)')
            ylabel(ax, linelabels(i))
            title(ax, tcnames(i) + ", per channel", 'FontSize',9)
        end
    end

    %--- figure 3: each animal (slider), every channel's own map in the probe layout ---
    chfig = figure();
    set(chfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(tcuse)
        u = tcuse(a);
        pan = uipanel(chfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        nrow = size(pmaps{u},1);
        nshank = size(pmaps{u},2);
        chlim = max(prctile(abs(tc_dpsd{u}(:)),99), eps); %this animal's colour limit, all its channels
        tl = tiledlayout(pan, nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
        title(tl, char(ulab(u) + " " + region + "-Probe, every channel: spectrum " + modetxt + ", each trial vs its own pre-stim (median), median over trials (" + maplabel + ", +/- " + ...
            round(chlim,1) + ")"), 'Interpreter','none')
        for ch = 1:numel(chanlist{u})
            ax = nexttile(tl, (chrow{u}(ch) - 1)*nshank + chshank{u}(ch)); %this channel's place on the probe (tiles run along the rows)
            imagesc(ax, tc_t, tc_f, reshape(tc_dpsd{u}(:,ch,:), tc_nf, numel(tc_t)))
            axis(ax,'xy')
            colormap(ax, bwr)
            clim(ax, [-chlim chlim])
            xline(ax, 0, 'k')
            set(ax, 'FontSize',6)
            title(ax, "ch" + chanlist{u}(ch), 'FontSize',7)
            if chrow{u}(ch) == max(chrow{u}(chshank{u} == chshank{u}(ch))) %bottom channel of its shank
                xlabel(ax, 'ms')
            end
            if chshank{u}(ch) == min(chshank{u}) %left-most shank
                ylabel(ax, 'Hz')
            end
        end
        cb = colorbar(ax);
        cb.Layout.Tile = 'east';
        cb.Label.String = maplabel;
    end

    %the sliders (find the panels by their Tag, so they still work in the saved figures)
    npan = numel(tcuse);
    for sfig = [tcfig chfig]
        if npan > 1
            uicontrol(sfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
                'String','animal / condition:', 'HorizontalAlignment','right')
            set(sfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right arrow keys step the slider too
            uicontrol(sfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
                'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
                'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
                num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
        end
    end
    drawnow %show them now; the script doesn't wait, it carries on

    if plotsave == 1
        savefig(tcfig,[save_directory '\Figures_StochResMulti\TimeCourse_peranimal_' char(region)],'compact')
        savefig(chfig,[save_directory '\Figures_StochResMulti\TimeCourse_perchannel_' char(region)],'compact')
    end
end


%% Data Visualization: added-power spectrum vs the stim-free null (summary figure)

%One panel per condition, side by side on the same y axis: that condition's grand-average added power over
%null_post_ms (bold black; each animal thin) on top of its own null from stim-free stretches of the same trials (grey:
%median and 2.5-97.5 percentile band); red marks = frequencies outside the null, corrected over all frequencies
if do_null == 1 && do_tc == 1
    disp('Null: Making the summary picture for you')
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
        anicols = anicols(umouse,:); %per unit: both conditions of an animal in its colour
    else
        anicols = repmat([0.5 0.5 0.5],nunit,1);
    end

    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(1,ncond,'TileSpacing','compact');
    title(tl, {char(region + "-Probe, whisker only: added power " + null_post_ms(1) + "-" + null_post_ms(2) + ...
        " ms post stim vs stim-free null, each condition on its own"), char("each trial minus its own pre-stim (" + pre_ms(1) + ...
        " to " + pre_ms(2) + " ms), median over trials, median over channels; null = same steps on stim-free stretches, " + ...
        "max-statistic corrected over frequencies")}, 'Interpreter','none', 'FontSize',9)
    nax = gobjects(1,ncond);
    for con = 1:ncond
        cuse = nulluse(ucond(nulluse) == con); %this condition's units with data
        nlo = prctile(null_spec(:,:,con),2.5,2);
        nhi = prctile(null_spec(:,:,con),97.5,2);
        ax = nexttile(tl);
        nax(con) = ax;
        hold(ax,'on')
        patch(ax, [null_f; flipud(null_f)], [nlo; flipud(nhi)], [0.85 0.85 0.85], 'EdgeColor','none', ...
            'DisplayName',"null 95% (stim-free, " + null_iter + " draws)")
        plot(ax, null_f, null_mid(:,con), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
        for u = cuse
            plot(ax, null_f, null_real_an(u,:), '-', 'Color',anicols(u,:), 'LineWidth',0.75, 'DisplayName',mice(umouse(u)))
        end
        plot(ax, null_f, null_real(:,con), 'k-', 'LineWidth',3, 'DisplayName',"mean of " + numel(cuse) + " animals")
        yline(ax, 0, ':k', 'HandleVisibility','off')
        hold(ax,'off')
        xlim(ax, [null_f(1) null_f(end)])
        xlabel(ax, 'Hz')
        ylabel(ax, 'added power, % of pre-stim power')
        title(ax, cond_names(con), 'FontSize',10)
    end
    linkaxes(nax, 'y') %the same y range, so the two conditions compare by eye
    %the significance marks along the bottom (after linkaxes, so they sit at the shared bottom)
    for con = 1:ncond
        yl = ylim(nax(con));
        hold(nax(con),'on')
        plot(nax(con), null_f(null_sig(:,con)), (yl(1) + 0.03*diff(yl))*ones(nnz(null_sig(:,con)),1), 's', 'Color',[0.85 0.1 0.1], ...
            'MarkerFaceColor',[0.85 0.1 0.1], 'MarkerSize',6, 'DisplayName',"outside the null (corrected, alpha = " + null_alpha + ")")
        hold(nax(con),'off')
        legend(nax(con), 'Location','northeast', 'Interpreter','none', 'FontSize',7)
    end
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(gcf,[save_directory '\Figures_StochResMulti\NullSpectrum_' char(region)],'compact')
    end
end


%% TEMPORARY: whisker time course on the ShankRank-picked channels only (by Whisker, Light, LightWhisker rank)

%Does the grand-average time course (figure 1 of the time course pictures) still look the same when each animal only
%gives the channels its ShankRank picks, instead of every kept channel? Same whisker data (tc_psd etc., from the time
%course section, so run that first). For each ShankLabels score: the shank with ShankRank 1 (highest score) +/- 2
%shanks, and the top tmp_maxdepth kept channels of each (ShankRank and Chan_Depth made like
%NNx_SummaryAnalysis_MultiMouse_allChannels.m). One figure per score, built like figure 1. Delete when done.

%settings for this section only
tmp_ranklabels = ["Whisker","Light","LightWhisker"]; %ShankLabels scores, one figure each
tmp_maxdepth = 3; %top this-many kept channels of each shank

disp('ShankRank time course: Making some pictures for you')
nlab = numel(tmp_ranklabels);

%each animal's channels picked by each score
tmp_sel = cell(1,nlab); %{scores}{units} [picked channels x 1] place in chanlist{u}
for k = 1:nlab
    tmp_sel{k} = cell(1,nunit);
end
for u = 1:nunit
    pinfo = load(fullfile(probeinfo_dir, mice(umouse(u)) + "-ProbeInfo.mat"),'ProbeInfo'); %this unit's animal
    pinfo = pinfo.ProbeInfo;
    pmap = pinfo.ProbeMaps{mouseProbe(u)};
    chremove = [];
    if numel(pinfo.Ch_Remove) >= mouseProbe(u)
        chremove = pinfo.Ch_Remove{mouseProbe(u)};
    end

    %Chan_Depth: kept channels numbered 1..n from the top of each shank
    depthmap = nan(size(pmap));
    for s = 1:size(pmap,2)
        kept = pmap(:,s) > 0 & ismember(pmap(:,s), chremove) == false;
        depthmap(kept,s) = 1:nnz(kept);
    end
    chdep = depthmap(sub2ind(size(pmap), chrow{u}, chshank{u})); % [kept channels x 1] Chan_Depth

    %ShankRank of each score: highest score = 1, NaN score -> NaN rank, ties -> lower shank number first
    SL = [];
    if isfield(pinfo,'ShankLabels') && numel(pinfo.ShankLabels) >= mouseProbe(u)
        SL = pinfo.ShankLabels{mouseProbe(u)};
    end
    for k = 1:nlab
        lab = char(tmp_ranklabels(k));
        if isstruct(SL) == false || isfield(SL, lab) == false || numel(SL.(lab)) ~= size(pmap,2)
            if ucond(u) == 1 %one note per animal, not per unit
                run_notes(end+1) = mice(umouse(u)) + ": no ShankLabels." + lab + ", left out of that ShankRank time course"; %#ok<SAGROW>
            end
            continue
        end
        score = double(SL.(lab));
        shankrank = nan(1,numel(score));
        valid = find(isnan(score) == false);
        [~,ord] = sort(score(valid),'descend');
        shankrank(valid(ord)) = 1:numel(valid);
        topshank = find(shankrank == 1);
        tmp_sel{k}{u} = find(abs(chshank{u} - topshank) <= 2 & chdep >= 1 & chdep <= tmp_maxdepth); %peak shank +/- 2, top channels
    end
end
clear pinfo SL

%the same pieces as the time course pictures
bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
wincols = [0.45 0.45 0.45; 0.85 0.10 0.10; 0.93 0.55 0.10]; %Pre grey, then one colour per post window
wincols = wincols(1 + mod(0:nwin-1, size(wincols,1)),:);
if color_animals == 1
    anicols = lines(nmice); %one colour per animal
    anicols = anicols(umouse,:); %per unit: both conditions of an animal in its colour
else
    anicols = repmat([0.5 0.5 0.5],nunit,1);
end
tcmeas = {tc_offset, tc_exp, tc_hflin, tc_lflin};
tcnames = ["1/f offset (dB at 1 Hz)", "1/f exponent (no knee)", hf_hz(1) + "-" + hf_hz(2) + " Hz added power", ...
    tc_lf_hz(1) + "-" + tc_lf_hz(2) + " Hz added power (rhythms incl.)"];
linelabels = ["change from pre-stim (dB)", "change from pre-stim", "added, % of pre-stim band power", ...
    "added, % of pre-stim band power"]; %y label of each line plot
maplabel = '% of pre-stim power (added)';
modetxt = "added power (linear, each trial minus its own pre-stim, median over trials, % of median pre-stim power)";
mixband = [-tc_win_ms/2 tc_win_ms/2];

%one figure per score
for k = 1:nlab
    %each animal's picked channels: added power (offset / exponent: change from pre_ms), median over them
    kuse = []; %animals with picked channels
    kmap = nan(tc_nf,ntc,nunit); %[freqs x times x animals]
    kline = cell(1,numel(tcmeas)); %{measures} [units x times]
    for i = 1:numel(tcmeas)
        kline{i} = nan(nunit,ntc);
    end
    for u = 1:nunit
        sel = tmp_sel{k}{u};
        if ntrials(u) == 0 || isempty(sel)
            continue
        end
        kuse(end+1) = u; %#ok<SAGROW>
        dp = tc_dlin{u}(:,sel,:); %added power, %
        kmap(:,:,u) = reshape(median(dp,2,'omitnan'), tc_nf, ntc);
        for i = 1:numel(tcmeas)
            if i <= 2
                dm = tcmeas{i}{u}(sel,:) - mean(tcmeas{i}{u}(sel,tc_base),2); %offset / exponent: change from pre_ms
            else
                dm = tcmeas{i}{u}(sel,:); %band powers: already the added power
            end
            kline{i}(u,:) = median(dm,1,'omitnan');
        end
    end
    maplim = max(prctile(abs(kmap(:)),99), eps);

    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(2*ncond,numel(tcmeas),'TileSpacing','compact');
    title(tl, char(region + "-Probe time course, whisker only, channels by " + tmp_ranklabels(k) + " ShankRank (peak shank +/- 2, top " + ...
        tmp_maxdepth + " channels), all animals, each condition on its own (" + modetxt + ")"), 'Interpreter','none')
    for con = 1:ncond
        cuse = kuse(ucond(kuse) == con); %this condition's units with picked channels

        %the map: mean over this condition's animals of each animal's median over its picked channels
        ax = nexttile(tl, [1 numel(tcmeas)]);
        imagesc(ax, tc_t, tc_f, mean(kmap(:,:,cuse),3,'omitnan'))
        axis(ax,'xy')
        colormap(ax, bwr)
        clim(ax, [-maplim maplim])
        cb = colorbar(ax);
        cb.Label.String = maplabel;
        xline(ax, 0, 'k', 'LineWidth',1.5)
        xline(ax, mixband, '--k')
        xlabel(ax, 'window centre (ms)')
        ylabel(ax, 'Hz')
        title(ax, cond_names(con) + ": spectrum, per-trial baseline (median of its pre-stim windows), median over trials, mean of " + ...
            numel(cuse) + " animals (dashed: windows mixing pre and post)", 'FontSize',9)

        %the four time courses: one thin line per animal, the mean thick (same y range in both conditions)
        for i = 1:numel(tcmeas)
            ax = nexttile(tl);
            hold(ax,'on')
            patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none', 'HandleVisibility','off')
            for u = cuse
                plot(ax, tc_t, kline{i}(u,:), '-', 'Color',anicols(u,:), 'LineWidth',0.8, 'DisplayName',mice(umouse(u)))
            end
            plot(ax, tc_t, mean(kline{i}(cuse,:),1,'omitnan'), 'k-', 'LineWidth',2.5, 'DisplayName','mean')
            yline(ax, 0, ':k', 'HandleVisibility','off')
            xline(ax, 0, 'k', 'HandleVisibility','off')
            hold(ax,'off')
            xlim(ax, [tc_t(1) tc_t(end)])
            yl = [min(kline{i}(:)) max(kline{i}(:))];
            if all(isfinite(yl)) && yl(2) > yl(1)
                ylim(ax, yl + [-0.1 0.25]*diff(yl)) %room at the top for the window bars
            end
            %the current analysis windows as bars at the top
            yl = ylim(ax);
            hold(ax,'on')
            for w = 1:nwin
                plot(ax, winms(w,:), yl(2) - w*0.05*diff(yl)*[1 1], '-', 'Color',wincols(w,:), 'LineWidth',3, 'HandleVisibility','off')
            end
            hold(ax,'off')
            xlabel(ax, 'window centre (ms)')
            ylabel(ax, linelabels(i))
            title(ax, cond_names(con) + ": " + tcnames(i), 'FontSize',9)
        end
    end
    lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';
end
drawnow



%% Data Extraction: S1 probe channels + its LFP (same files, same trials as V1)

%S1 = the probe at index 2 of ProbeInfo for now (not picked by its ProbeInfo.Areas name: that can be refined once the
%upstream labels are ready). Its kept channels (probe minus Ch_Remove), once per animal and copied to both its units,
%then the same trials of the same files as V1
if do_s1 == 1
    %each animal's kept S1 channels and where they sit on the probe
    pmaps_s1 = cell(1,nmice); %{animals} [rows x shanks] raw channel IDs, 0 = no site
    chanlist_s1 = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
    chrow_s1 = cell(1,nmice); %{animals} ProbeMaps row of each kept channel
    chshank_s1 = cell(1,nmice); %{animals} ProbeMaps column (shank)
    for m = 1:nmice
        pinfo = load(fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat"),'ProbeInfo');
        pinfo = pinfo.ProbeInfo;
        if numel(pinfo.ProbeMaps) < 2
            error([char(mice(m)) ': ProbeInfo has no 2nd probe (S1)'])
        end
        pmaps_s1{m} = pinfo.ProbeMaps{2};
        chremove = [];
        if numel(pinfo.Ch_Remove) >= 2
            chremove = pinfo.Ch_Remove{2};
        end
        chanlist_s1{m} = setdiff(nonzeros(pmaps_s1{m}), chremove(:)); %sorted column of raw channel IDs
        nch = numel(chanlist_s1{m});
        chrow_s1{m} = zeros(nch,1);
        chshank_s1{m} = zeros(nch,1);
        for ch = 1:nch
            [chrow_s1{m}(ch), chshank_s1{m}(ch)] = find(pmaps_s1{m} == chanlist_s1{m}(ch)); %where this channel sits on the probe
        end
    end
    clear pinfo
    pmaps_s1 = pmaps_s1(umouse); %{units}, both conditions of an animal the same
    chanlist_s1 = chanlist_s1(umouse);
    chrow_s1 = chrow_s1(umouse);
    chshank_s1 = chshank_s1(umouse);

    %load the S1 channels of every file, only the trials V1 kept (read back from trinfo, so S1 and V1 are paired
    %trial by trial), the same time stretch as lfp_raw. Files go in the same order as the V1 loading, so the file
    %numbers match trinfo
    lfp_s1 = cell(1,nunit); %{units} [trials x t_lfp x kept S1 channels] uV, single, same trials as lfp_raw
    filenum_s1 = zeros(nunit,1); %files loaded so far per unit
    tic
    for con = 1:ncond
        for file = 1:numel(superCondis_dir{con})
            u = (condiFileMice{con}(file)-1)*ncond + con; %this file's unit
            [~,fname] = fileparts(superCondis_dir{con}{file});
            disp(['S1: Loading ' fname])
            filenum_s1(u) = filenum_s1(u) + 1;
            trs = trinfo{u}(trinfo{u}(:,1) == filenum_s1(u), 2); %the trials V1 kept from this file (tr_keep values)
            d = load(superCondis_dir{con}{file},'stim_lfp_stimchunks'); %the whole file for a moment (both probes, double)
            lfp_s1{u} = cat(1, lfp_s1{u}, single(d.stim_lfp_stimchunks(trs, loadsamp(inkeep), chanlist_s1{u})));
            clear d
        end
    end
    elapsed_time = toc;
    fprintf('S1 loading execution time: %.2f seconds\n', elapsed_time);

    %the trial counts should match V1's exactly
    for u = 1:nunit
        if size(lfp_s1{u},1) ~= ntrials(u)
            run_notes(end+1) = ulab(u) + ": S1 has " + size(lfp_s1{u},1) + " trials, V1 " + ntrials(u) + " (should be the same)"; %#ok<SAGROW>
        end
    end
end


%% Data Visualization: pre-stim power spectrum, Normal vs TTX (mean over all trials)

%how do the two conditions differ before any stimulus? Each recording's power spectrum over the whole pre-stim stretch
%that's loaded (prepsd_ms: -5000 to 0 ms with do_null = 1), every channel, multitaper (each trial's own mean out),
%mean over all its trials. Two figures:
%  1) one axis per animal: Normal vs TTX, V1 = mean over its kept channels (solid), S1 = mean over all its kept S1
%     channels (dashed; the shank pick comes after this section)
%  2) one panel per animal (slider, or the left / right arrow keys): every kept V1 channel in its place on the probe,
%     Normal vs TTX
%Needs the V1 and S1 loading only

%settings for this section only
prepsd_ms = [t_lfp(1) 0]; %ms, the whole pre-stim stretch that's loaded (with do_null = 0 it starts at min(tc_range_ms, pre_ms))
prepsd_nw = 4; %multitaper time-halfbandwidth (+/- 0.8 Hz smoothing over 5000 ms)
prepsd_hz = [1 100]; %Hz, frequencies kept and shown
condcols = [0 0 0; 0.85 0.33 0.1]; %Normal, TTX

disp('Pre-stim spectrum: Normal vs TTX')

%the tapers and frequencies of the pre-stim stretch
psidx = find(t_lfp >= prepsd_ms(1) & t_lfp < prepsd_ms(2)); %samples of the pre-stim stretch
nps = numel(psidx);
ps_tapers = dpss(nps, prepsd_nw, 2*prepsd_nw - 1); % [samples x tapers]
ps_ntap = size(ps_tapers,2);
ps_nfft = 2^nextpow2(nps);
ps_fall = (0:ps_nfft/2)' * fs/ps_nfft; %Hz
ps_fkeep = ps_fall >= prepsd_hz(1) & ps_fall <= prepsd_hz(2);
prepsd_f = ps_fall(ps_fkeep); % [freqs x 1] Hz

%each recording, each channel: every trial's multitaper spectrum, mean over the trials (V1, and S1 if loaded)
prepsd_v1 = cell(1,nunit); %{units} [freqs x kept V1 channels] uV^2/Hz, mean over all trials
prepsd_s1 = cell(1,nunit); %{units} [freqs x kept S1 channels] uV^2/Hz, mean over all trials
for u = 1:nunit
    if ntrials(u) == 0
        continue
    end
    for ar = 1:2
        if ar == 1
            X = lfp_raw{u}; % [trials x t_lfp x kept V1 channels] uV, single
        elseif do_s1 == 1
            X = lfp_s1{u}; % [trials x t_lfp x kept S1 channels] uV, single
        else
            continue
        end
        nch = size(X,3);
        P = zeros(nnz(ps_fkeep), nch);
        for ch = 1:nch
            Y0 = double(X(:, psidx, ch))'; % [samples x trials] uV
            Y0 = Y0 - mean(Y0,1); %each trial's own mean out
            Pch = zeros(ps_nfft/2+1, size(Y0,2));
            for j = 1:ps_ntap
                Y = fft(Y0 .* ps_tapers(:,j), ps_nfft);
                Pch = Pch + abs(Y(1:ps_nfft/2+1,:)).^2;
            end
            Pch = Pch / ps_ntap / fs; %one-sided power spectral density, uV^2/Hz
            Pch(2:end-1,:) = 2*Pch(2:end-1,:);
            P(:,ch) = mean(Pch(ps_fkeep,:),2); %mean over all trials
        end
        if ar == 1
            prepsd_v1{u} = P;
        else
            prepsd_s1{u} = P;
        end
    end
end
clear X Y0 Y Pch P

%plain Hz ticks on the log frequency axes
psfreqticks = [1 2 4 8 15 30 60 100];
psfreqticks = psfreqticks(psfreqticks >= prepsd_hz(1) & psfreqticks <= prepsd_hz(2));

%--- figure 1: one axis per animal, Normal vs TTX, V1 solid, S1 dashed ---
psfig = figure();
set(psfig, 'Position', get(0, 'Screensize'));
tl = tiledlayout(psfig, 'flow', 'TileSpacing','compact');
title(tl, "Pre-stim power spectrum (" + prepsd_ms(1) + " to " + prepsd_ms(2) + " ms), mean over all trials and channels: " + ...
    "V1 solid, S1 dashed (all kept S1 channels)")
for m = 1:nmice
    ax = nexttile(tl);
    hold(ax,'on')
    for con = 1:ncond
        u = (m-1)*ncond + con;
        if isempty(prepsd_v1{u}) == false
            plot(ax, prepsd_f, 10*log10(mean(prepsd_v1{u},2)), '-', 'Color',condcols(con,:), 'LineWidth',1.5, ...
                'DisplayName',"V1 " + cond_names(con) + " (" + ntrials(u) + " trials)")
        end
        if isempty(prepsd_s1{u}) == false
            plot(ax, prepsd_f, 10*log10(mean(prepsd_s1{u},2)), '--', 'Color',condcols(con,:), 'LineWidth',1.5, ...
                'DisplayName',"S1 " + cond_names(con))
        end
    end
    hold(ax,'off')
    set(ax, 'XScale','log')
    xlim(ax, prepsd_hz)
    xticks(ax, psfreqticks)
    xticklabels(ax, string(psfreqticks))
    xlabel(ax, 'Hz')
    ylabel(ax, 'dB (uV^2/Hz)')
    title(ax, mice(m), 'Interpreter','none')
    legend(ax, 'Location','southwest', 'FontSize',7)
end
drawnow

%--- figure 2: each animal's V1 channels in probe layout, Normal vs TTX ---
psuse = find(any(reshape(ntrials,ncond,nmice) > 0, 1)); %animals with trials in either condition
psfig2 = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
set(psfig2, 'Position', get(0, 'Screensize'));
for a = 1:numel(psuse)
    m = psuse(a);
    us = (m-1)*ncond + (1:ncond); %the animal's units
    u1 = us(1); %the probe is the same in both
    nrow = size(pmaps{u1},1);
    nshank = size(pmaps{u1},2);

    %same y range on every channel of the animal (both conditions)
    allp = [];
    for u = us
        allp = [allp; 10*log10(prepsd_v1{u}(:))]; %#ok<AGROW>
    end
    pan = uipanel(psfig2, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
        'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
    for ch = 1:numel(chanlist{u1})
        ax = subplot(nrow, nshank, (chrow{u1}(ch) - 1)*nshank + chshank{u1}(ch), 'Parent',pan); %this channel's place on the probe
        hold(ax,'on')
        for con = 1:ncond
            u = us(con);
            if isempty(prepsd_v1{u}) == false
                plot(ax, prepsd_f, 10*log10(prepsd_v1{u}(:,ch)), '-', 'Color',condcols(con,:), 'LineWidth',1, ...
                    'DisplayName',cond_names(con))
            end
        end
        hold(ax,'off')
        set(ax, 'XScale','log', 'FontSize',6)
        xlim(ax, prepsd_hz)
        ylim(ax, [min(allp) max(allp)])
        xticks(ax, psfreqticks)
        xticklabels(ax, string(psfreqticks))
        title(ax, "ch" + chanlist{u1}(ch) + " (shank " + chshank{u1}(ch) + ")", 'FontSize',7)
    end
    legend(ax, 'Location','southwest', 'FontSize',6) %on the last channel
    sgtitle(pan, mice(m) + " " + region + "-Probe: pre-stim power spectrum (" + prepsd_ms(1) + " to " + prepsd_ms(2) + ...
        " ms), mean over all trials, dB (uV^2/Hz); " + strjoin(cond_names + " " + ntrials(us)' + " trials", ", "), ...
        'Interpreter','none')
end

%the slider (finds the panels by their Tag, so it still works in the saved figure)
npan = numel(psuse);
if npan > 1
    uicontrol(psfig2, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
        'String','animal:', 'HorizontalAlignment','right')
    uicontrol(psfig2, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
        'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
        'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
        num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
end
drawnow

if plotsave == 1
    if isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    savefig(psfig,[save_directory '\Figures_StochResMulti\PreStimSpectrum_animals'],'compact')
    savefig(psfig2,[save_directory '\Figures_StochResMulti\PreStimSpectrum_V1probe'],'compact')
end


%% Data Visualization: pick the S1 shanks (each channel's trial mean, probe layout)

%one figure per ANIMAL (not per unit: both conditions are the same session and probe placement, so they get the same
%shanks): every kept S1 channel's trial mean around the stimulus in its 1st condition (the 2nd if the 1st has no
%trials), placed like the probe (rows = depth, columns = shanks). Look at which shanks respond like they're in the
%right spot, then type them in. When every animal is done you get the list to confirm or redo, and the picks are
%saved in s1_shanks_dir (one file per animal). Animals set in s1_shanks_set, or with a saved pick from an earlier run,
%skip this. Rerun this section alone to pick again (it only needs the S1 loading; delete an animal's file to repick it)
if do_s1 == 1
    s1_plotidx = find(t_lfp >= s1_plot_ms(1) & t_lfp <= s1_plot_ms(2)); %samples of the plotted stretch
    s1_shanks_an = cell(1,nmice); %{animals} [1 x shanks] the chosen shanks (ProbeMaps columns)
    s1_pickfrom = strings(1,nmice); %{animals} where each pick came from: "Setup", "file" or "by eye" (for the report)
    s1_byeye = false(1,nmice); %animals picked by eye in this run (saved after the pick)
    s1figs = gobjects(1,nmice); %one figure per animal

    %the unit each animal's pick is shown from: its 1st condition, or the 2nd if the 1st has no trials
    pickunit = zeros(1,nmice);
    for m = 1:nmice
        us = find(umouse == m & ntrials' > 0);
        if isempty(us) == false
            pickunit(m) = us(1);
        end
    end

    %animals set by hand take their shanks now, then animals with a saved pick (s1_shanks_dir), the rest get picked by eye
    redo = []; %animals to (re)pick
    for m = 1:nmice
        u1 = (m-1)*ncond + 1; %the animal's probe info is the same in both its units
        pickfile = fullfile(s1_shanks_dir, mice(m) + "-S1shanks.mat");
        if numel(s1_shanks_set) >= m && isempty(s1_shanks_set{m}) == false
            s1_shanks_an{m} = intersect(s1_shanks_set{m}(:)', unique(chshank_s1{u1})'); %only shanks that have kept channels
            s1_pickfrom(m) = "Setup";
        elseif isfile(pickfile)
            sp = load(pickfile,'s1_shanks_pick');
            s1_shanks_an{m} = intersect(sp.s1_shanks_pick(:)', unique(chshank_s1{u1})'); %only shanks that have kept channels
            s1_pickfrom(m) = "file";
        else
            redo(end+1) = m; %#ok<SAGROW>
        end
    end
    ishsokay = 0;
    if isempty(redo)
        ishsokay = 1; %nothing to pick = nothing to confirm
    end
    while ishsokay == 0
        for m = redo
            u = pickunit(m);
            if u == 0
                continue
            end
            if isgraphics(s1figs(m)) %an old pick's figure, make it fresh
                close(s1figs(m))
            end

            %each channel's trial mean, same y range on every channel of the animal
            nrow = size(pmaps_s1{u},1);
            nshank = size(pmaps_s1{u},2);
            erp = reshape(mean(lfp_s1{u}(:,s1_plotidx,:),1), numel(s1_plotidx), []); % [samples x channels] uV
            ylo = min(erp(:));
            yhi = max(erp(:));
            s1figs(m) = figure();
            set(gcf, 'Position', get(0, 'Screensize'));
            tl = tiledlayout(nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
            title(tl, char(ulab(u) + " S1-Probe (probe 2), trial mean of " + ntrials(u) + " trials (the shanks you pick are used for both conditions)"), ...
                'Interpreter','none')
            for ch = 1:numel(chanlist_s1{u})
                ax = nexttile(tl, (chrow_s1{u}(ch) - 1)*nshank + chshank_s1{u}(ch)); %this channel's place on the probe (tiles run along the rows)
                plot(ax, t_lfp(s1_plotidx), erp(:,ch), 'k')
                xline(ax, 0)
                xlim(ax, s1_plot_ms)
                ylim(ax, [ylo yhi])
                set(ax, 'FontSize',6)
                if chrow_s1{u}(ch) == min(chrow_s1{u}(chshank_s1{u} == chshank_s1{u}(ch))) %top channel of its shank
                    title(ax, "shank " + chshank_s1{u}(ch) + ", ch" + chanlist_s1{u}(ch), 'FontSize',7)
                else
                    title(ax, "ch" + chanlist_s1{u}(ch), 'FontSize',7)
                end
                if chrow_s1{u}(ch) == max(chrow_s1{u}(chshank_s1{u} == chshank_s1{u}(ch))) %bottom channel of its shank
                    xlabel(ax, 'ms')
                end
                if chshank_s1{u}(ch) == min(chshank_s1{u}) %left-most shank
                    ylabel(ax, 'uV')
                end
            end
            drawnow

            %which shanks? (all shanks with kept channels to start with)
            dlgtitle = 'S1 shank pick';
            promt = {['Which SHANKS of ' char(mice(m)) ' should I use? (ProbeMaps columns, e.g. 2 3; used for both conditions)']};
            fieldsize = [1 60];
            definput = {num2str(unique(chshank_s1{u})')};
            opts.Resize = 'on';
            opts.WindowStyle = 'normal';
            shk = inputdlg(promt,dlgtitle,fieldsize,definput,opts);
            shk = str2num(shk{1}); %#ok<ST2NM>
            s1_shanks_an{m} = intersect(shk(:)', unique(chshank_s1{u})'); %only shanks that have kept channels
            s1_pickfrom(m) = "by eye";
            s1_byeye(m) = true;
        end

        %are you happy with the picks? if yes, continue. If no, pick those animals again
        picks = strings(nmice,1);
        for m = 1:nmice
            u1 = (m-1)*ncond + 1;
            picks(m) = mice(m) + ": shanks " + strjoin(string(s1_shanks_an{m}), " ") + " (" + ...
                sum(ismember(chshank_s1{u1}, s1_shanks_an{m})) + " channels)";
        end
        quest = ['Happy with these S1 shanks?' newline newline char(join(picks, newline))];
        btn1 = 'Yes, happy as a clam';
        btn2 = 'Redo some animals';
        btn3 = 'Redo them all';
        answer = questdlg(quest, 'S1 shanks', btn1, btn2, btn3, btn1);
        switch answer
            case btn1
                ishsokay = 1;
            case btn2
                redo = listdlg('ListString',cellstr(mice), 'SelectionMode','multiple', ...
                    'PromptString','Which animals should I redo?', 'ListSize',[250 200]);
            case btn3
                redo = 1:nmice;
            otherwise %dialog closed, just ask again
                redo = [];
        end
    end

    %save the shanks picked by eye, one file per animal, so a rerun or follow-up analysis loads them and skips the pick
    if any(s1_byeye)
        if isfolder(s1_shanks_dir) == false
            mkdir(s1_shanks_dir)
        end
        for m = find(s1_byeye)
            s1_shanks_pick = s1_shanks_an{m}; % [1 x shanks] ProbeMaps columns of the S1 probe
            s1_pick_shownfrom = ulab(pickunit(m)); %which recording the pick was made on
            s1_pick_chanlist = chanlist_s1{pickunit(m)}; %kept S1 channels at the time (raw IDs)
            s1_pick_date = string(datetime('now','Format','yyyy-MM-dd HH:mm'));
            save(fullfile(s1_shanks_dir, mice(m) + "-S1shanks.mat"), 's1_shanks_pick','s1_pick_shownfrom','s1_pick_chanlist','s1_pick_date')
        end
        disp(['S1: shank picks saved in ' s1_shanks_dir])
    end

    %each animal's pick goes to both its units
    s1_shanks = s1_shanks_an(umouse); %{units} [1 x shanks] the chosen shanks (ProbeMaps columns)
    s1_use = cell(1,nunit); %{units} [channels x 1] logical, chanlist_s1 channels on the chosen shanks
    for u = 1:nunit
        s1_use{u} = ismember(chshank_s1{u}, s1_shanks{u});
    end

    %one .fig per animal
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        for m = 1:nmice
            if isgraphics(s1figs(m))
                savefig(s1figs(m),[save_directory '\Figures_StochResMulti\S1shankpick_' char(mice(m))],'compact')
            end
        end
    end
end


%% Data Analysis: S1 trial metrics for ranking (ERP negative peak, band power) + mean TF

%which S1 trials respond most? Two kinds of measure, each trial on the channels of the picked shanks (s1_use) only:
%  1) ERP: only the rk_npkch picked channels with the most negative trial-mean peak in rk_peak_ms (so shanks with a
%     positive response don't cancel it out); the trial's mean over those channels (its own -100 to 0 ms mean taken
%     out, so slow offsets don't move it), the most negative value in rk_peak_ms
%  2) band power: each channel's multitaper spectrum over rk_psd_ms (linear), mean over the picked channels, then the
%     mean over rk_lf_hz, as the change from the same trial's rk_pre_ms power (post minus pre, linear, not a ratio)
%  3) absolute power: the same 3-45 Hz power in rk_psd_ms, not baselined (picks up overall differences between trials,
%     like brain state)
%rank 1 = the strongest response (most negative peak, highest power). Plus each animal's mean TF picture: Morlet
%wavelet power, linear mean over the picked channels and the trials, then dB (averaging dB values would lean toward
%the quiet trials)
if do_s1 == 1
    disp('S1: trial metrics for ranking + mean TF')
    tic

    %the spectrum's tapers and frequencies, made once (same steps as the time course)
    rk_win = rk_psd_ms(2) - rk_psd_ms(1); %ms = samples at 1 kHz
    rk_tapers = dpss(rk_win, psd_nw, 2*psd_nw - 1); % [window samples x tapers]
    rk_ntap = size(rk_tapers,2);
    rk_nfft = 2^nextpow2(rk_win);
    rk_fall = (0:rk_nfft/2)' * fs/rk_nfft; %Hz
    rk_fkeep = rk_fall >= rk_psd_hz(1) & rk_fall <= rk_psd_hz(2);
    rk_f = rk_fall(rk_fkeep); % [freqs x 1] Hz
    rk_inlf = rk_f >= rk_lf_hz(1) & rk_f <= rk_lf_hz(2); %the low band within rk_f

    %samples of each stretch within t_lfp
    psdidx = find(t_lfp >= rk_psd_ms(1) & t_lfp < rk_psd_ms(2)); %spectrum window
    preidx = find(t_lfp >= rk_pre_ms(1) & t_lfp < rk_pre_ms(2)); %each trial's own baseline window
    if numel(preidx) ~= numel(psdidx)
        error('rk_pre_ms and rk_psd_ms need the same length')
    end
    erpidx = find(t_lfp >= s1_plot_ms(1) & t_lfp <= s1_plot_ms(2)); %ERP stretch kept (the shank-pick range)
    blidx = find(t_lfp >= -100 & t_lfp < 0); %each trial's ERP baseline
    t_rkerp = t_lfp(erpidx); % [1 x samples] ms
    pkin = find(t_rkerp >= rk_peak_ms(1) & t_rkerp <= rk_peak_ms(2)); %negative peak window within t_rkerp

    %the wavelets (as in NNx_ITPC_PhaseReset_singleanimal.m): every trial of a channel, end to end, through one FFT
    %convolution. Each trial is cut with tf_pad ms of real data on both sides, so the wavelet edges and the joins
    %between trials stay outside the kept times (the 1 Hz wavelet reaches ~1.4 s)
    tf_pad = 1500; %ms
    segidx = find(t_lfp >= min(pre_ms(1), tf_plot_ms(1)) - tf_pad & t_lfp < tf_plot_ms(2) + tf_pad);
    t_seg = t_lfp(segidx);
    nseg = numel(segidx);
    tf_tin = t_seg >= tf_plot_ms(1) & t_seg <= tf_plot_ms(2); %the times kept for the picture
    tf_t = t_seg(tf_tin); % [1 x times] ms
    tf_bin = t_seg >= pre_ms(1) & t_seg < pre_ms(2); %the pre-stim baseline times
    nfrex = numel(tf_frex);
    wavtime = -2:1/fs:2; %s
    half_wave = (numel(wavtime) - 1)/2;
    tf_s = logspace(log10(tf_cycles(1)), log10(tf_cycles(end)), nfrex) ./ (2*pi*tf_frex); %Gaussian width, s

    rk_pkch = cell(1,nunit); %{units} [channels x 1] raw IDs of the rk_npkch channels used for the negative peak
    rk_erp = cell(1,nunit); %{units} [samples x trials] uV, each trial's mean over the rk_pkch channels (t_rkerp)
    rk_peak = cell(1,nunit); %{units} [trials x 1] uV, most negative value in rk_peak_ms
    rk_peak_t = cell(1,nunit); %{units} [trials x 1] ms, its time
    rk_psd = cell(1,nunit); %{units} [freqs x trials] uV^2/Hz, mean over the picked channels (rk_f)
    rk_psdpre = cell(1,nunit); %{units} [freqs x trials] uV^2/Hz, the same over rk_pre_ms
    rk_dlf = cell(1,nunit); %{units} [trials x 1] uV^2/Hz, rk_lf_hz power post minus the trial's own pre
    rk_plf = cell(1,nunit); %{units} [trials x 1] uV^2/Hz, absolute rk_lf_hz power post (not baselined)
    rk_order = cell(1,nunit); %{units} [trials x 3] trial numbers sorted strongest first: peak, low band, full
    rk_rho = cell(1,nunit); %{units} [3 x 3] Spearman between the 3 strengths (-peak, low band, full), + = same order
    tf_db = cell(1,nunit); %{units} [freqs x times] dB, mean TF (change from pre_ms, or raw with tf_raw = 1)
    for u = 1:nunit
        if ntrials(u) == 0 || any(s1_use{u}) == false
            continue
        end
        ntr = ntrials(u);
        X = lfp_s1{u}(:,:,s1_use{u}); % [trials x t_lfp x picked channels] uV, single
        nch = size(X,3);

        %1) ERP: the rk_npkch picked channels with the most negative trial-mean peak in rk_peak_ms, then each trial's
        %mean over only those channels, its own baseline out, and its negative peak
        Xe = X(:,erpidx,:) - mean(X(:,blidx,:),2); % [trials x samples x picked channels] each trial's baseline out
        chpk = reshape(min(mean(Xe(:,pkin,:),1),[],2), 1, nch); % [1 x channels] uV, negative peak of each channel's trial mean
        [~,pkord] = sort(chpk,'ascend'); %most negative first
        pkch = pkord(1:min(rk_npkch, nch)); %the channels used, within the picked ones
        pickedch = chanlist_s1{u}(s1_use{u});
        rk_pkch{u} = pickedch(pkch); %their raw channel IDs
        w = mean(Xe(:,:,pkch),3); % [trials x samples]
        clear Xe
        rk_erp{u} = double(w)'; % [samples x trials]
        [pk, ipk] = min(rk_erp{u}(pkin,:),[],1); %the negative peak
        rk_peak{u} = pk';
        rk_peak_t{u} = t_rkerp(pkin(ipk))';

        %2) + 3) band power: multitaper spectrum of each channel in the post and the pre window, mean over the picked
        %channels; the 3-45 Hz power post minus pre (2) and post as it is (3)
        P = zeros(numel(rk_f), ntr); %post
        Ppre = zeros(numel(rk_f), ntr); %each trial's own baseline
        for ch = 1:nch
            for w = 1:2
                if w == 1
                    Y0 = double(X(:,psdidx,ch))'; % [window samples x trials]
                else
                    Y0 = double(X(:,preidx,ch))';
                end
                Y0 = Y0 - mean(Y0,1); %each trial's own mean out
                Pch = zeros(rk_nfft/2+1, ntr);
                for j = 1:rk_ntap
                    Y = fft(Y0 .* rk_tapers(:,j), rk_nfft);
                    Pch = Pch + abs(Y(1:rk_nfft/2+1,:)).^2;
                end
                Pch = Pch / rk_ntap / fs; %one-sided power spectral density, uV^2/Hz
                Pch(2:end-1,:) = 2*Pch(2:end-1,:);
                if w == 1
                    P = P + Pch(rk_fkeep,:) / nch; %mean over the picked channels
                else
                    Ppre = Ppre + Pch(rk_fkeep,:) / nch;
                end
            end
        end
        rk_psd{u} = P;
        rk_psdpre{u} = Ppre;
        rk_plf{u} = mean(P(rk_inlf,:),1)';
        rk_dlf{u} = rk_plf{u} - mean(Ppre(rk_inlf,:),1)'; %post minus the trial's own pre, linear

        %the rankings, strongest first, and how much they agree
        [~,o1] = sort(rk_peak{u},'ascend'); %most negative first
        [~,o2] = sort(rk_dlf{u},'descend');
        [~,o3] = sort(rk_plf{u},'descend');
        rk_order{u} = [o1 o2 o3];
        rk_rho{u} = corr([-rk_peak{u} rk_dlf{u} rk_plf{u}], 'type','Spearman');

        %3) mean TF: wavelet power of every picked channel and trial, linear mean over both, then dB
        nConv = numel(wavtime) + nseg*ntr - 1;
        dataX = complex(zeros(nConv, nch)); % [convolution length x channels]
        for ch = 1:nch
            dataX(:,ch) = fft(reshape(double(X(:,segidx,ch))', [], 1), nConv); %trials end to end
        end
        pw = zeros(nfrex, nseg); % [freqs x times] linear power, mean over trials and channels
        for fi = 1:nfrex
            wavelet = exp(2*1i*pi*tf_frex(fi).*wavtime) .* exp(-wavtime.^2./(2*tf_s(fi)^2));
            wX = fft(wavelet, nConv).';
            wX = wX ./ max(abs(wX)); %normalize gain only
            as = ifft(wX .* dataX); % [convolution length x channels]
            as = as(half_wave+1:end-half_wave,:); % [(times*trials) x channels]
            pw(fi,:) = mean(reshape(abs(as).^2, nseg, ntr*nch), 2)'; %mean over trials and channels
        end
        if tf_raw == 1
            tf_db{u} = 10*log10(pw(:,tf_tin));
        else
            tf_db{u} = 10*log10(pw(:,tf_tin) ./ median(pw(:,tf_bin),2)); %dB change from the pre-stim median
        end
        clear X dataX as
    end
    elapsed_time = toc;
    fprintf('S1 metrics + TF execution time: %.2f seconds\n', elapsed_time);
end



%% Data Visualization: every trial stacked, V1 (Whisker shank, 2nd channel) vs S1 (biggest negative peak)

%every good trial of one animal, each a fixed distance below the last (trial 1 at the top, recording order = rows of
%lfp_raw / lfp_s1, the same trial numbers as rk_order), bandpassed. Two channels:
%  V1 = the stk_v1_row-th kept channel from the top of the V1 shank with the highest ShankLabels.(stk_v1_label) score
%       (the same rule as NNx_StochRes_MUA_singleanimal.m)
%  S1 = the picked-shank channel with the most negative trial-mean peak in rk_peak_ms (rk_pkch{u}(1), S1 metrics section)
%one slider steps through the animals, a 2nd one shows V1, probe 2 (S1) or both on the same axes (same spacing, so a
%trial's two traces sit at the same height). Every unit (animal x condition) has the same spacing and the same y range
%(room for the unit with the most trials), so a uV is the same height in all of them and they compare. Keys: left /
%right = unit, up / down = view, i / o = bigger / smaller spacing (steps through stk_spacings, every panel at once).
%Needs the S1 sections (loading, shank pick, metrics) run first

%settings for this section only
stk_hz = [3 80]; %Hz, bandpass for the plotted trials (zero-phase Butterworth)
stk_plot_ms = [-500 1500]; %ms, stretch shown
stk_spacing_uv = []; %uV between stacked trials to start at (the nearest of stk_spacings); [] = 4 x the median trial SD over all units (auto)
stk_spacings = [100 200 300 400 500]; %uV, the spacings the i / o keys step through
% stk_v1_label = "Light"; %commented out: whisker-only experiment, so the V1 shank is picked by its whisker score, not light
stk_v1_label = "Whisker"; %ShankLabels score: the V1 shank with the highest one ("Whisker", "Light" or "LightWhisker")
stk_v1_row = 2; %its 2nd kept channel from the top

if exist('rk_pkch','var') == false || exist('lfp_s1','var') == false
    error('The stacked trials need lfp_s1 and rk_pkch: run the S1 loading, shank pick and S1 metrics sections first')
end
disp('Stacked trials: stacking every trial like pancakes')

%the bandpass, second-order sections (stable at low cutoffs), run forward and backward on the whole stored stretch
%(t_lfp), so the shown stretch has real data on both sides for the filter to settle
[z,p,k] = butter(2, stk_hz/(fs/2), 'bandpass');
[stk_sos,stk_g] = zp2sos(z,p,k);
stkidx = find(t_lfp >= stk_plot_ms(1) & t_lfp <= stk_plot_ms(2)); %samples shown
t_stk = t_lfp(stkidx); %ms

%each unit: pick its two channels and filter their trials (all units first, so they can share one spacing)
stk_v1ch = nan(nunit,1); %raw channel ID shown per animal (NaN = animal left out)
stk_s1ch = nan(nunit,1);
stk_v1shank = nan(nunit,1); %their shanks, for the titles
stk_s1shank = nan(nunit,1);
stk_v1tr = cell(1,nunit); %{units} [shown samples x trials] uV, bandpassed V1 channel
stk_s1tr = cell(1,nunit); %{units} [shown samples x trials] uV, bandpassed S1 channel
stk_notes = strings(0,1); %animals left out and why (for the report)
stkuse = []; %animals with a panel
for u = 1:nunit
    ntr = ntrials(u);
    if ntr == 0 || isempty(rk_pkch{u})
        stk_notes(end+1) = ulab(u) + ": no trials or no picked S1 channels, left out"; %#ok<SAGROW>
        continue
    end
    if size(lfp_s1{u},1) ~= ntr
        stk_notes(end+1) = ulab(u) + ": S1 and V1 trial counts differ, left out"; %#ok<SAGROW>
        continue
    end

    %V1 channel: the shank with the highest stk_v1_label score, its kept channels top to bottom, the stk_v1_row-th
    pinfo = load(fullfile(probeinfo_dir, mice(umouse(u)) + "-ProbeInfo.mat"),'ProbeInfo'); %this unit's animal
    pinfo = pinfo.ProbeInfo;
    lab = char(stk_v1_label);
    if isfield(pinfo,'ShankLabels') == false || numel(pinfo.ShankLabels) < mouseProbe(u) ...
            || isstruct(pinfo.ShankLabels{mouseProbe(u)}) == false || isfield(pinfo.ShankLabels{mouseProbe(u)}, lab) == false
        stk_notes(end+1) = ulab(u) + ": no ShankLabels." + stk_v1_label + " on the V1 probe, left out"; %#ok<SAGROW>
        continue
    end
    [~,v1shank] = max(pinfo.ShankLabels{mouseProbe(u)}.(lab)); %shank with the highest score
    keptv = pmaps{u}(:,v1shank); %that shank, top to bottom
    keptv = keptv(keptv > 0 & ismember(keptv, chanlist{u})); %its kept channels only, still top to bottom
    if numel(keptv) < stk_v1_row
        stk_notes(end+1) = ulab(u) + ": V1 shank " + v1shank + " has only " + numel(keptv) + " kept channels, left out"; %#ok<SAGROW>
        continue
    end
    stk_v1ch(u) = keptv(stk_v1_row);
    stk_v1shank(u) = v1shank;

    %S1 channel: most negative trial-mean peak of the picked shanks (rk_pkch is sorted most negative first)
    stk_s1ch(u) = rk_pkch{u}(1);
    stk_s1shank(u) = chshank_s1{u}(chanlist_s1{u} == stk_s1ch(u));

    %both channels' trials, bandpassed on the whole stored stretch, then cut to the shown stretch
    v1tr = filtfilt(stk_sos, stk_g, double(lfp_raw{u}(:,:,chanlist{u} == stk_v1ch(u)))'); % [t_lfp samples x trials] uV
    s1tr = filtfilt(stk_sos, stk_g, double(lfp_s1{u}(:,:,chanlist_s1{u} == stk_s1ch(u)))');
    stk_v1tr{u} = v1tr(stkidx,:); % [shown samples x trials] uV
    stk_s1tr{u} = s1tr(stkidx,:);
    stkuse(end+1) = u; %#ok<SAGROW>
end
clear pinfo v1tr s1tr

% %how far apart, and each trial's height (trial 1 at the top)
% %commented out: worked out per unit, so the units didn't compare. Now one spacing for all of them (below)
% if isempty(stk_spacing_uv) == true
%     spacing = 4*median([std(v1tr,0,1) std(s1tr,0,1)]); %auto: 4 x the typical trial SD (both channels)
% else
%     spacing = stk_spacing_uv;
% end

%how far apart, the same for every unit: set by hand, or 4 x the typical trial SD of every unit's trials (both channels)
sds = [];
maxtr = 1; %the most trials of any unit, sets every panel's y range
for u = stkuse
    sds = [sds std(stk_v1tr{u},0,1) std(stk_s1tr{u},0,1)]; %#ok<AGROW>
    maxtr = max(maxtr, ntrials(u));
end
if isempty(stk_spacing_uv) == true
    spacing = 4*median(sds); %auto, one value for every unit
else
    spacing = stk_spacing_uv;
end
[~,spi] = min(abs(stk_spacings - spacing)); %start at the nearest of the i / o key options
spacing = stk_spacings(spi);

%one panel per unit, every trial at its own height (trial 1 at the top)
stkfig = figure();
set(stkfig, 'Position', get(0, 'Screensize'));
for a = 1:numel(stkuse)
    u = stkuse(a);
    ntr = ntrials(u);
    offs = -(0:ntr-1)*spacing; % [1 x trials] uV

    pan = uipanel(stkfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
        'Tag','stkpanel', 'UserData',a, 'Visible', a == 1);
    ax = axes(pan, 'Tag','stkax'); %a new axes in each panel
    hold(ax,'on')
    hv = plot(ax, t_stk, stk_v1tr{u} + offs, 'k-', 'LineWidth',0.5, 'Tag','stkline');
    hs = plot(ax, t_stk, stk_s1tr{u} + offs, 'r-', 'LineWidth',0.5, 'Tag','stkline');
    %each line remembers [probe (1 = V1, 2 = S1, for the view slider), its height (for the i / o keys)]
    for tr = 1:ntr
        hv(tr).UserData = [1 offs(tr)];
        hs(tr).UserData = [2 offs(tr)];
    end
    xline(ax, 0, 'b', 'LineWidth',1) %stim onset
    hold(ax,'off')
    xlim(ax, stk_plot_ms)
    ylim(ax, [-(maxtr-1)*spacing - 2*spacing, 2*spacing]) %the same for every unit, so they compare
    tickstep = max(1, round(ntr/25)); %don't label every trial when there are hundreds
    yticks(ax, fliplr(offs(1:tickstep:ntr))) %yticks has to go low to high
    yticklabels(ax, string(fliplr(1:tickstep:ntr)))
    xlabel(ax, 'ms')
    ylabel(ax, 'trial (row of lfp\_raw / lfp\_s1)')
    legend(ax, [hv(1) hs(1)], ["V1 ch" + stk_v1ch(u), "S1 ch" + stk_s1ch(u)], 'Location','northeastoutside')
    title(ax, {char(ulab(u) + ": all " + ntr + " trials, " + stk_hz(1) + "-" + stk_hz(2) + " Hz bandpass"), ...
        char("V1 (black): ch" + stk_v1ch(u) + ", shank " + stk_v1shank(u) + " (highest " + stk_v1_label + " score), kept channel " + ...
        stk_v1_row + " from the top   |   S1 (red): ch" + stk_s1ch(u) + ", shank " + stk_s1shank(u) + ...
        " (most negative trial-mean peak, " + rk_peak_ms(1) + "-" + rk_peak_ms(2) + " ms)")}, 'Interpreter','none')
end

%the animal slider (finds the panels by their Tag, so it still works in the saved figure)
npan = numel(stkuse);
if npan > 1
    uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.02 0.008 0.08 0.03], ...
        'String','animal / condition:', 'HorizontalAlignment','right')
    uicontrol(stkfig, 'Style','slider', 'Units','normalized', 'Position',[0.11 0.01 0.35 0.03], ...
        'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
        'Callback', @(src,evt) set(findobj(src.Parent,'Tag','stkpanel'), {'Visible'}, ...
        num2cell(cell2mat(get(findobj(src.Parent,'Tag','stkpanel'),'UserData')) == round(src.Value))));
end

%the view slider: 1 = V1, 2 = probe 2 (S1), 3 = both. The probe hidden is 3 - view (view 3 hides none)
uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.5 0.008 0.2 0.03], ...
    'String','view (1 = V1, 2 = probe 2, 3 = both):', 'HorizontalAlignment','right')
uicontrol(stkfig, 'Style','slider', 'Units','normalized', 'Position',[0.71 0.01 0.2 0.03], ...
    'Min',1, 'Max',3, 'Value',3, 'SliderStep',[0.5 0.5], 'Tag','viewslider', ...
    'Callback', @(src,evt) set(findobj(src.Parent,'Tag','stkline'), {'Visible'}, ...
    num2cell(cellfun(@(u) u(1), get(findobj(src.Parent,'Tag','stkline'),'UserData')) ~= 3 - round(src.Value))));

%the spacing, top left, stepped by the i / o keys (UserData: the options, the current one, the unit)
uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.005 0.96 0.2 0.03], 'Tag','spacinglabel', ...
    'UserData',struct('opts',stk_spacings, 'i',spi, 'unit','uV'), 'HorizontalAlignment','left', ...
    'String',"spacing: " + spacing + " uV, every panel (i / o = more / less)")
set(stkfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right = animal, up / down = view, i / o = spacing, no click on the bars needed
drawnow

if plotsave == 1
    if isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    savefig(stkfig,[save_directory '\Figures_StochResMulti\StackedTrials_V1vsS1'],'compact')
end

%which channels each animal showed, and who got left out
report_stk = strings(0,1);
report_stk(end+1) = "Stacked trials (" + stk_hz(1) + "-" + stk_hz(2) + " Hz), channels shown:";
for u = stkuse
    report_stk(end+1) = "   " + ulab(u) + ": V1 ch " + stk_v1ch(u) + ", S1 ch " + stk_s1ch(u); %#ok<SAGROW>
end
report_stk = [report_stk(:); "   " + stk_notes(:)]; %(:) = both columns, (end+1) grows them into rows
disp(join(report_stk, newline))




%Now beginning the condition-agnostic part: every trial of an animal (both conditions pooled), grouped by the size of its
%S1 negative peak, then the same analyses as above on those groups instead of the conditions


%% Data PreProcessing: pool each animal's trials (both conditions) and group them by S1 negative peak

%Which V1 effects follow the size of the S1 response, whatever the condition? Every trial of an animal (its 1st
%condition's trials, then its 2nd's) is scored by its S1 negative peak, made as in the S1 metrics section (picked shanks
%only, each trial's own -100 to 0 ms mean out, mean over the rk_npkch channels with the most negative trial-mean peak,
%most negative value in rk_peak_ms), except that those channels are picked on the trial mean of ALL the animal's
%trials, so every trial is scored on the same channels. Then, as the ceiling bins of
%NNx_StochRes_StateEffects_multianimal.m: ceiling = the mean peak of the animal's grp_ntop most negative trials, every
%trial's peak as % of it, fixed bins (grp_edges, quartiles of the ceiling). No group is left out for its trial count.
%From here on a "group unit" = animal x group, animal by animal (A <25%, A 25-50%, ..., B <25%, ...), so the sliders
%flip between the groups of one animal. Needs the S1 sections (loading, shank pick, metrics) run first

%settings for this section only
grp_ntop = 3; %trials whose mean peak is the ceiling (100%)
grp_edges = [0 25 50 75 Inf]; %percent of the ceiling, bin edges (the lowest group also takes anything <= 0)

if exist('rk_peak','var') == false || exist('s1_use','var') == false
    error('The S1-peak groups need rk_peak and s1_use: run the S1 loading, shank pick and S1 metrics sections first')
end
disp('Groups: pooling each animal''s trials and grouping them by their S1 negative peak')

%the group names and colours
ngrp = numel(grp_edges) - 1;
grp_binedges = [-Inf grp_edges(2:end)]; %as grp_edges, but the lowest group open to the left
grp_names = strings(1,ngrp);
for g = 1:ngrp
    if g == 1
        grp_names(g) = "<" + grp_edges(2) + "%";
    elseif isinf(grp_edges(g+1))
        grp_names(g) = ">=" + grp_edges(g) + "%";
    else
        grp_names(g) = grp_edges(g) + "-" + grp_edges(g+1) + "%";
    end
end
grpcols = interp1([0 0.5 1], [0.13 0.40 0.67; 0.60 0.60 0.60; 0.70 0.09 0.17], linspace(0,1,ngrp)); %blue (weakest group) through grey to red (strongest), as the StateEffects ceiling bins

%each animal: pool its trials, score them, group them
grp_units = cell(1,nmice); %{animals} [1 x units] the animal's units pooled, in this order
grp_src = cell(1,nmice); %{animals} [pooled trials x 2] unit, row of lfp_raw{unit} / lfp_s1{unit}
grp_cond = cell(1,nmice); %{animals} [pooled trials x 1] condition of each trial (index into cond_names)
grp_pkch = cell(1,nmice); %{animals} [channels x 1] raw IDs of the S1 channels the peak is measured on, most negative first
grp_peak = cell(1,nmice); %{animals} [pooled trials x 1] uV, S1 negative peak
grp_ceiling = nan(nmice,1); %uV, sign flipped (positive), the ceiling (100%)
grp_pct = cell(1,nmice); %{animals} [pooled trials x 1] each trial's peak as % of the ceiling
grp_bin = cell(1,nmice); %{animals} [pooled trials x 1] each trial's group (index into grp_names)
for m = 1:nmice
    %the animal's units with trials and picked S1 channels (and the same trials in V1 and S1)
    us = find(umouse == m);
    us = us(ntrials(us)' > 0);
    keep = false(size(us));
    for k = 1:numel(us)
        keep(k) = any(s1_use{us(k)}) && size(lfp_s1{us(k)},1) == ntrials(us(k));
    end
    us = us(keep);
    if isempty(us)
        run_notes(end+1) = mice(m) + ": no trials with picked S1 channels, left out of the S1-peak groups"; %#ok<SAGROW>
        continue
    end
    grp_units{m} = us;

    %every trial of the animal, unit after unit: picked S1 channels, each trial's own baseline out
    Xe = [];
    for u = us
        Xe = cat(1, Xe, lfp_s1{u}(:,erpidx,s1_use{u}) - mean(lfp_s1{u}(:,blidx,s1_use{u}),2)); % [pooled trials x samples x picked channels] uV
        grp_src{m} = [grp_src{m}; repmat(u,ntrials(u),1) (1:ntrials(u))'];
        grp_cond{m} = [grp_cond{m}; repmat(ucond(u),ntrials(u),1)];
    end

    %the rk_npkch channels with the most negative peak of the POOLED trial mean, each trial's mean over them, its peak
    nch = size(Xe,3);
    chpk = reshape(min(mean(Xe(:,pkin,:),1),[],2), 1, nch); % [1 x channels] uV
    [~,pkord] = sort(chpk,'ascend'); %most negative first
    pkch = pkord(1:min(rk_npkch, nch)); %the channels used, within the picked ones
    pickedch = chanlist_s1{us(1)}(s1_use{us(1)}); %(the same channels in both units of an animal)
    grp_pkch{m} = pickedch(pkch); %their raw channel IDs
    grp_peak{m} = min(double(mean(Xe(:,pkin,pkch),3)),[],2); %each trial's most negative value in rk_peak_ms
    clear Xe

    %the ceiling (mean of the grp_ntop most negative peaks), every trial as % of it, and its group
    srt = sort(-grp_peak{m},'descend');
    grp_ceiling(m) = mean(srt(1:min(grp_ntop,numel(srt))));
    grp_pct{m} = 100 * -grp_peak{m} / grp_ceiling(m);
    grp_bin{m} = discretize(grp_pct{m}, grp_binedges);
    if grp_ceiling(m) <= 0
        run_notes(end+1) = mice(m) + ": S1-peak ceiling is " + grp_ceiling(m) + " uV (no negative peak), its groups mean little"; %#ok<SAGROW>
    end
end

%group units = animal x group, animal by animal, and how many trials of each condition every group holds
ngu = nmice*ngrp;
gumouse = repelem(1:nmice, ngrp); % [1 x group units] animal of each group unit (index into mice)
gugrp = repmat(1:ngrp, 1, nmice); % [1 x group units] group of each group unit (index into grp_names)
gulab = mice(gumouse) + " " + grp_names(gugrp); % [1 x group units] labels, e.g. "20260616-p7 <25%"
guu1 = (gumouse-1)*ncond + 1; % [1 x group units] the animal's 1st unit (its probe and channels are the same in both units)
grp_ntrials = zeros(ngu,1); %trials in each group unit
grp_ncond = zeros(ngu,ncond); %of those, how many from each condition
gucondtxt = strings(1,ngu); %e.g. "Normal 40, TTX 12", for the titles
for gu = 1:ngu
    m = gumouse(gu);
    if isempty(grp_bin{m}) == false
        ing = grp_bin{m} == gugrp(gu);
        grp_ntrials(gu) = nnz(ing);
        for con = 1:ncond
            grp_ncond(gu,con) = nnz(ing & grp_cond{m} == con);
        end
    end
    gucondtxt(gu) = strjoin(cond_names + " " + grp_ncond(gu,:), ", ");
end

%for the post-run report
report_grp = strings(0,1);
report_grp(end+1) = "S1-peak groups, both conditions pooled (ceiling = mean of the " + grp_ntop + " most negative peaks, " + ...
    rk_peak_ms(1) + "-" + rk_peak_ms(2) + " ms):";
for m = 1:nmice
    if isempty(grp_bin{m})
        continue
    end
    cnttxt = strings(1,ngrp); %each group's trial count
    for g = 1:ngrp
        gu = (m-1)*ngrp + g;
        cnttxt(g) = grp_names(g) + " " + grp_ntrials(gu) + " (" + gucondtxt(gu) + ")";
    end
    report_grp(end+1) = "   " + mice(m) + ": ceiling " + compose("%.1f",grp_ceiling(m)) + " uV, S1 ch " + ...
        strjoin(string(grp_pkch{m}(:)'), " ") + " | " + strjoin(cnttxt, ", "); %#ok<SAGROW>
end
report_grp = report_grp(:); %a column, to stack under the report


%% Data Analysis: time course by S1-peak group

%the time course section's steps on each S1-peak group (both conditions pooled) instead of each condition. Per channel,
%every pooled trial's window spectra and its own pre_ms baseline are made once, then each group takes the same medians
%over only its own trials (the trial-median dB spectrum, the added power per frequency and per band), and the 1/f line
%is fit on the group's dB spectrum. Reuses the windows, tapers and frequency masks of the time course section
if do_tc == 1
    disp('Groups: sliding-window spectra and 1/f background, by S1-peak group')
    tic
    grp_tc_psd = cell(1,ngu); %{group units} [freqs x channels x times] dB, median over the group's trials
    grp_tc_dlin = cell(1,ngu); %{group units} [freqs x channels x times] added power, % of median pre-stim power
    grp_tc_hflin = cell(1,ngu); %{group units} [channels x times] the same for the mean linear power over hf_hz, %
    grp_tc_lflin = cell(1,ngu); %{group units} [channels x times] the same over tc_lf_hz, %
    grp_tc_offset = cell(1,ngu); %{group units} [channels x times] the line's power at 1 Hz, dB
    grp_tc_exp = cell(1,ngu); %{group units} [channels x times] exponent (minus the slope, bigger = steeper)
    grp_tc_r2 = cell(1,ngu); %{group units} [channels x times] R^2 of the line on every fit point
    pool_trdlin = cell(1,nmice); %{animals} [freqs x channels x pooled trials] each trial's null_post_ms % change (as tc_trdlin, but the baseline median over ALL the animal's trials), kept for the S1 vs V1 part
    for m = 1:nmice
        if isempty(grp_bin{m})
            continue
        end
        disp(['Groups time course: ' char(mice(m))])
        us = grp_units{m};
        ntr = numel(grp_bin{m}); %pooled trials
        nch = numel(chanlist{us(1)});
        gus = (m-1)*ngrp + (1:ngrp);
        gus = gus(grp_ntrials(gus) > 0); %the animal's groups with trials
        pool_trdlin{m} = zeros(tc_nf,nch,ntr,'single');
        for gu = gus
            grp_tc_psd{gu} = nan(tc_nf,nch,ntc);
            grp_tc_dlin{gu} = nan(tc_nf,nch,ntc);
            grp_tc_hflin{gu} = nan(nch,ntc);
            grp_tc_lflin{gu} = nan(nch,ntc);
        end

        %spectra, channel by channel: every pooled trial once, then each group's medians
        for ch = 1:nch
            Xch = [];
            for u = us
                Xch = cat(1, Xch, lfp_raw{u}(:,:,ch)); % [pooled trials x t_lfp] uV, single, in grp_src order
            end
            PtrL = zeros(tc_nf,ntr,ntc,'single'); %[freqs x trials x times] uV^2/Hz, every trial's own window spectra
            for it = 1:ntc
                X = double(Xch(:, t_lfp >= tc_starts(it) & t_lfp < tc_starts(it) + tc_win_ms))'; %[window samples x trials] uV
                X = X - mean(X,1); %each trial's own mean out
                P = zeros(tc_nfft/2+1, ntr);
                for j = 1:tc_ntap
                    Y = fft(X .* tc_tapers(:,j), tc_nfft);
                    P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                end
                P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz
                P(2:end-1,:) = 2*P(2:end-1,:);
                PtrL(:,:,it) = P(tc_fkeep,:);
            end
            trbaseL = median(PtrL(:,:,tc_base),3); % [freqs x trials] each trial's own pre-stim
            pool_trdlin{m}(:,ch,:) = reshape(100 * mean(PtrL(:,:,tc_post) - trbaseL, 3) ./ median(trbaseL, 2), tc_nf, 1, ntr); %every pooled trial, null_post_ms

            %each group: the time course's medians over only its trials
            for gu = gus
                ing = grp_bin{m} == gugrp(gu);
                grp_tc_psd{gu}(:,ch,:) = 10*log10(median(PtrL(:,ing,:),2)); %dB of the trial-median power (the typical trial)
                grp_tc_dlin{gu}(:,ch,:) = 100 * median(PtrL(:,ing,:) - trbaseL(:,ing), 2) ./ median(trbaseL(:,ing), 2);
                for b = 1:2
                    bandL = mean(PtrL(tc_bandmask(:,b),ing,:),1); % [1 x trials x times] mean linear power over the band
                    bandbase = median(bandL(:,:,tc_base),3); % [1 x trials]
                    bandadd = 100 * median(bandL - bandbase, 2) / median(bandbase); % [1 x 1 x times] %
                    if b == 1
                        grp_tc_hflin{gu}(ch,:) = bandadd(:);
                    else
                        grp_tc_lflin{gu}(ch,:) = bandadd(:);
                    end
                end
            end
        end

        %the 1/f line of each group, channel and window: every point, then only the points on or under that first line
        for gu = gus
            grp_tc_offset{gu} = nan(nch,ntc);
            grp_tc_exp{gu} = nan(nch,ntc);
            grp_tc_r2{gu} = nan(nch,ntc);
            for ch = 1:nch
                for it = 1:ntc
                    lp = grp_tc_psd{gu}(tc_notline,ch,it) / 10; %log10 power
                    c = polyfit(tc_logf, lp, 1); %first pass, every point
                    under = lp - polyval(c, tc_logf) <= 0;
                    c = polyfit(tc_logf(under), lp(under), 1); %second pass, the rhythm bumps left out
                    grp_tc_offset{gu}(ch,it) = 10*c(2); %dB at 1 Hz (log10 f = 0)
                    grp_tc_exp{gu}(ch,it) = -c(1);
                    grp_tc_r2{gu}(ch,it) = 1 - sum((lp - polyval(c,tc_logf)).^2) / sum((lp - mean(lp)).^2);
                end
            end
        end
    end
    clear Xch X P Y PtrL trbaseL bandL
    elapsed_time = toc;
    fprintf('execution time: %.2f seconds\n', elapsed_time);
end


%% Data Analysis: added-power spectrum vs a stim-free null, by S1-peak group

%the null section's steps on each S1-peak group instead of each condition: the real spectrum of a group unit = mean of
%grp_tc_dlin over the post windows, median over channels; per group the mean over its animals. The null: every trial of
%a group gets a random fake onset in the stim-free parts of its own trial, then exactly the real steps, mean over the
%group's animals = one null spectrum, null_iter times, each group its own. The window spectra and the fake baselines
%are made once per animal (all its pooled trials), each group only picks its own trials' columns. Same test (max
%statistic over frequencies). Reuses the fake-onset bookkeeping of the null section (wst, t0s, bidx, pidx, realpost)
if do_null == 1 && do_tc == 1
    disp('Groups: stim-free null, by S1-peak group')
    tic
    rng(rng_seed) %the same null on a re-run

    %the real spectrum: per group unit, mean over the post windows, median over channels; per group the mean over animals
    grp_nulluse = find(grp_ntrials > 0)'; %group units with trials
    grp_null_real_an = nan(ngu,tc_nf); %[group units x freqs] % added
    for gu = grp_nulluse
        grp_null_real_an(gu,:) = median(mean(grp_tc_dlin{gu}(:,:,realpost),3),2,'omitnan')';
    end
    grp_null_real = nan(tc_nf,ngrp); % [freqs x groups] mean over the animals of each group
    for g = 1:ngrp
        grp_null_real(:,g) = mean(grp_null_real_an(gugrp == g,:),1,'omitnan')';
    end

    %each animal's window spectra (linear, every pooled trial) and every fake onset's baseline, made once
    PLr = cell(1,nmice); %{animals} [(freqs*channels) x (trials*windows)] uV^2/Hz, column = trial + (window-1)*trials
    Br = cell(1,nmice); %{animals} [(freqs*channels) x (trials*fake onsets)] the baselines, column = trial + (onset-1)*trials
    for m = 1:nmice
        if isempty(grp_bin{m})
            continue
        end
        us = grp_units{m};
        ntr = numel(grp_bin{m}); %pooled trials
        nch = numel(chanlist{us(1)});
        PL = zeros(tc_nf,nch,ntr,nw,'single'); %[freqs x channels x trials x windows]
        for ch = 1:nch
            Xch = [];
            for u = us
                Xch = cat(1, Xch, lfp_raw{u}(:,:,ch)); % [pooled trials x t_lfp] uV, single
            end
            for iw = 1:nw
                X = double(Xch(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms))'; %[window samples x trials] uV
                X = X - mean(X,1); %each trial's own mean out
                P = zeros(tc_nfft/2+1, ntr);
                for j = 1:tc_ntap
                    Y = fft(X .* tc_tapers(:,j), tc_nfft);
                    P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                end
                P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz (same as the time course)
                P(2:end-1,:) = 2*P(2:end-1,:);
                PL(:,ch,:,iw) = reshape(P(tc_fkeep,:), tc_nf, 1, ntr);
            end
        end
        B = zeros(tc_nf,nch,ntr,nt0,'single');
        for v = 1:nt0
            B(:,:,:,v) = median(PL(:,:,:,bidx(v,:)),4);
        end
        PLr{m} = reshape(PL, tc_nf*nch, ntr*nw);
        Br{m} = reshape(B, tc_nf*nch, ntr*nt0);
    end
    clear PL B Xch X P Y

    %the null spectra: every group unit draws one fake onset per trial of its group, then the real steps; the mean per group
    grp_null_spec = nan(tc_nf,null_iter,ngrp); % [freqs x iterations x groups] % added, mean over the animals of each group
    for it = 1:null_iter
        if mod(it,100) == 0
            disp(['Groups null: draw ' num2str(it) ' of ' num2str(null_iter)])
        end
        itspec = nan(ngu,tc_nf);
        for gu = grp_nulluse
            m = gumouse(gu);
            ntra = numel(grp_bin{m}); %the animal's pooled trials (the column step of PLr / Br)
            trg = find(grp_bin{m} == gugrp(gu)); % [group trials x 1] place among the pooled trials
            ntr = numel(trg);
            nch = numel(chanlist{guu1(gu)});
            pick = randi(nt0, ntr, 1); %each trial's fake onset
            bas = Br{m}(:, trg + (pick-1)*ntra); % [(freqs*channels) x trials] each fake trial's baseline
            den = median(bas,2); %typical baseline power
            addm = zeros(tc_nf*nch,1);
            for k = 1:npost
                pw = PLr{m}(:, trg + (pidx(pick,k)-1)*ntra); % [(freqs*channels) x trials] that post window
                addm = addm + 100 * median(pw - bas, 2) ./ den / npost; %mean over the post windows
            end
            itspec(gu,:) = median(reshape(addm, tc_nf, nch),2,'omitnan')'; %median over channels
        end
        for g = 1:ngrp
            grp_null_spec(:,it,g) = mean(itspec(gugrp == g,:),1,'omitnan')';
        end
    end
    clear PLr Br

    %the test, per group: distance from the null median, corrected over frequencies by the largest distance of each
    %null spectrum
    grp_null_mid = nan(tc_nf,ngrp); % [freqs x groups]
    grp_null_p = nan(tc_nf,ngrp); % [freqs x groups] two-sided, uncorrected
    grp_null_thr = nan(1,ngrp); %% added
    grp_null_sig = false(tc_nf,ngrp); % [freqs x groups] outside the null, corrected
    for g = 1:ngrp
        ns_g = grp_null_spec(:,:,g); % [freqs x iterations]
        grp_null_mid(:,g) = median(ns_g,2);
        grp_null_p(:,g) = (1 + sum(abs(ns_g - grp_null_mid(:,g)) >= abs(grp_null_real(:,g) - grp_null_mid(:,g)), 2)) / (null_iter + 1);
        grp_null_thr(g) = prctile(max(abs(ns_g - grp_null_mid(:,g)),[],1), 100*(1 - null_alpha));
        grp_null_sig(:,g) = abs(grp_null_real(:,g) - grp_null_mid(:,g)) > grp_null_thr(g);
    end
    clear ns_g
    elapsed_time = toc;
    fprintf('groups null execution time: %.2f seconds\n', elapsed_time);
end


%% Data Visualization: time course by S1-peak group (grand average, each animal, each channel)

%the three time course figures with the S1-peak groups in place of the conditions (each group = its trials from both
%conditions; descriptive, no tests):
%  figure 1: all animals, one row per group, 2 columns: the map (mean over animals of each animal's channel median), and
%            the 55-80 Hz and 3-45 Hz added power stacked next to it (thin line = one animal, thick = mean)
%  figure 2: each animal x group (slider): its channel-median map, and its channels' time courses (grey) with the median (black)
%  figure 3: each animal x group (slider): every channel's own map, placed like the probe
if do_tc == 1 && plot_tc == 1
    disp('Groups time course: Making some pictures for you')
    if plotsave == 1 && isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end

    %the same pieces as the time course pictures
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    wincols = [0.45 0.45 0.45; 0.85 0.10 0.10; 0.93 0.55 0.10]; %Pre grey, then one colour per post window
    wincols = wincols(1 + mod(0:nwin-1, size(wincols,1)),:);
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
        anicols = anicols(gumouse,:); %per group unit: every group of an animal in its colour
    else
        anicols = repmat([0.5 0.5 0.5],ngu,1);
    end
    tcnames = ["1/f offset (dB at 1 Hz)", "1/f exponent (no knee)", hf_hz(1) + "-" + hf_hz(2) + " Hz added power", ...
        tc_lf_hz(1) + "-" + tc_lf_hz(2) + " Hz added power (rhythms incl.)"];
    linelabels = ["change from pre-stim (dB)", "change from pre-stim", "added, % of pre-stim band power", ...
        "added, % of pre-stim band power"]; %y label of each line plot
    maplabel = '% of pre-stim power (added)';
    modetxt = "added power (linear, each trial minus its own pre-stim, median over trials, % of median pre-stim power)";
    mixband = [-tc_win_ms/2 tc_win_ms/2]; %window centres that still mix pre and post

    %each group unit's channel median of the added power, and of the four time courses (offset / exponent as change from pre_ms)
    gtcuse = find(grp_ntrials > 0)'; %group units with trials
    gtcmeas = {grp_tc_offset, grp_tc_exp, grp_tc_hflin, grp_tc_lflin}; %the four time courses
    gtcmap = nan(tc_nf,ntc,ngu); %[freqs x times x group units] channel median
    gtcdmeas = cell(1,numel(gtcmeas)); %{measures}{group units} [channels x times]
    gtcline = cell(1,numel(gtcmeas)); %{measures} [group units x times] channel median
    for i = 1:numel(gtcmeas)
        gtcdmeas{i} = cell(1,ngu);
        gtcline{i} = nan(ngu,ntc);
    end
    for gu = gtcuse
        gtcmap(:,:,gu) = reshape(median(grp_tc_dlin{gu},2,'omitnan'), tc_nf, ntc);
        for i = 1:numel(gtcmeas)
            if i <= 2
                gtcdmeas{i}{gu} = gtcmeas{i}{gu} - mean(gtcmeas{i}{gu}(:,tc_base),2); %offset / exponent: change from pre_ms
            else
                gtcdmeas{i}{gu} = gtcmeas{i}{gu}; %band powers: already the added power
            end
            gtcline{i}(gu,:) = median(gtcdmeas{i}{gu},1,'omitnan');
        end
    end
    maplim = max(prctile(abs(gtcmap(:)),99), eps); %colour limit of the maps (99th percentile)

    %--- figure 1: all animals, one block of rows per group (each the mean over that group's animals only) ---
    %one row per group: the map on the left half (2 of the 4 grid columns), then 3-45 Hz, then 55-80 Hz
    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    % tl = tiledlayout(2*ngrp,numel(gtcmeas),'TileSpacing','compact'); %commented out: 4 line plots a row was too busy, now 2 columns
    % tl = tiledlayout(2*ngrp,2,'TileSpacing','compact'); %commented out: the band powers were stacked in one right column, now side by side
    tl = tiledlayout(ngrp,4,'TileSpacing','compact');
    title(tl, char(region + "-Probe time course, whisker only, all animals, trials grouped by S1 negative peak (% of each animal's ceiling), " + ...
        "both conditions pooled (" + tc_win_ms + " ms windows every " + tc_step_ms + " ms, " + modetxt + ")"), 'Interpreter','none')
    for g = 1:ngrp
        cuse = gtcuse(gugrp(gtcuse) == g); %this group's units with trials
        gtxt = grp_names(g) + " of the S1-peak ceiling (" + strjoin(cond_names + " " + sum(grp_ncond(cuse,:),1), ", ") + " trials)";

        %the map: mean over this group's animals of each animal's channel-median change (left half)
        % ax = nexttile(tl, [1 numel(gtcmeas)]); %commented out: was a full-width row, now the left column
        % ax = nexttile(tl, (2*g-2)*2 + 1, [2 1]); %commented out: was the left column of a 2-column grid
        ax = nexttile(tl, (g-1)*4 + 1, [1 2]); %grid columns 1-2 of the group's row = half the figure
        imagesc(ax, tc_t, tc_f, mean(gtcmap(:,:,cuse),3,'omitnan'))
        axis(ax,'xy')
        colormap(ax, bwr)
        clim(ax, [-maplim maplim])
        cb = colorbar(ax);
        cb.Label.String = maplabel;
        xline(ax, 0, 'k', 'LineWidth',1.5)
        xline(ax, mixband, '--k')
        xlabel(ax, 'window centre (ms)')
        ylabel(ax, 'Hz')
        title(ax, gtxt + ": spectrum, per-trial baseline, median over trials, mean of " + numel(cuse) + ...
            " animals (dashed: windows mixing pre and post)", 'FontSize',9)

        %the two band powers (3-45 Hz in column 3, 55-80 Hz in column 4): one thin line per animal, the mean thick
        %(same y range in every group)
        % for i = 1:numel(gtcmeas) %commented out: the 1/f offset and exponent dropped from this figure (too busy; still in figure 2)
        %     ax = nexttile(tl);
        for i = [4 3] %the band powers in gtcmeas: 3-45 Hz (4th), then 55-80 Hz (3rd)
            % row = 2*(g-1) + (i-2); %commented out: the band powers were stacked in one right column
            % ax = nexttile(tl, (row-1)*2 + 2);
            col = 7 - i; %grid column: 3-45 Hz -> 3, 55-80 Hz -> 4
            ax = nexttile(tl, (g-1)*4 + col);
            hold(ax,'on')
            patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none', 'HandleVisibility','off')
            for gu = cuse
                plot(ax, tc_t, gtcline{i}(gu,:), '-', 'Color',anicols(gu,:), 'LineWidth',0.8, 'DisplayName',mice(gumouse(gu)))
            end
            plot(ax, tc_t, mean(gtcline{i}(cuse,:),1,'omitnan'), 'k-', 'LineWidth',2.5, 'DisplayName','mean')
            yline(ax, 0, ':k', 'HandleVisibility','off')
            xline(ax, 0, 'k', 'HandleVisibility','off')
            hold(ax,'off')
            xlim(ax, [tc_t(1) tc_t(end)])
            yl = [min(gtcline{i}(:)) max(gtcline{i}(:))];
            if all(isfinite(yl)) && yl(2) > yl(1)
                ylim(ax, yl + [-0.1 0.25]*diff(yl)) %room at the top for the window bars
            end
            %the current analysis windows as bars at the top
            yl = ylim(ax);
            hold(ax,'on')
            for w = 1:nwin
                plot(ax, winms(w,:), yl(2) - w*0.05*diff(yl)*[1 1], '-', 'Color',wincols(w,:), 'LineWidth',3, 'HandleVisibility','off')
            end
            hold(ax,'off')
            xlabel(ax, 'window centre (ms)')
            ylabel(ax, linelabels(i))
            title(ax, grp_names(g) + ": " + tcnames(i), 'FontSize',9)
        end
    end
    lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';
    if plotsave == 1
        savefig(gcf,[save_directory '\Figures_StochResMulti\TimeCourse_S1groups_allanimals_' char(region)],'compact')
    end

    %--- figure 2: each animal x group (slider) ---
    gtcfig = figure();
    set(gtcfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(gtcuse)
        gu = gtcuse(a);
        u1 = guu1(gu); %the animal's probe and channels
        pan = uipanel(gtcfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan,2,numel(gtcmeas),'TileSpacing','compact');
        title(tl, char(gulab(gu) + " of the S1-peak ceiling, " + region + "-Probe time course, " + numel(chanlist{u1}) + ...
            " channels, " + grp_ntrials(gu) + " trials (" + gucondtxt(gu) + "; " + modetxt + ")"), 'Interpreter','none')

        %its channel-median map
        ax = nexttile(tl, [1 numel(gtcmeas)]);
        imagesc(ax, tc_t, tc_f, gtcmap(:,:,gu))
        axis(ax,'xy')
        colormap(ax, bwr)
        clim(ax, [-maplim maplim])
        cb = colorbar(ax);
        cb.Label.String = maplabel;
        xline(ax, 0, 'k', 'LineWidth',1.5)
        xline(ax, mixband, '--k')
        xlabel(ax, 'window centre (ms)')
        ylabel(ax, 'Hz')
        title(ax, 'spectrum, per-trial baseline (median of its pre-stim windows), median over trials, median over channels', 'FontSize',9)

        %its channels' time courses (grey) and their median (black)
        for i = 1:numel(gtcmeas)
            ax = nexttile(tl);
            hold(ax,'on')
            patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none')
            plot(ax, tc_t, gtcdmeas{i}{gu}', '-', 'Color',[0.7 0.7 0.7])
            plot(ax, tc_t, gtcline{i}(gu,:), 'k-', 'LineWidth',2)
            yline(ax, 0, ':k')
            xline(ax, 0, 'k')
            hold(ax,'off')
            xlim(ax, [tc_t(1) tc_t(end)])
            yl = [min(gtcdmeas{i}{gu}(:)) max(gtcdmeas{i}{gu}(:))];
            if all(isfinite(yl)) && yl(2) > yl(1)
                ylim(ax, yl + [-0.1 0.25]*diff(yl))
            end
            yl = ylim(ax);
            hold(ax,'on')
            for w = 1:nwin
                plot(ax, winms(w,:), yl(2) - w*0.05*diff(yl)*[1 1], '-', 'Color',wincols(w,:), 'LineWidth',3)
            end
            hold(ax,'off')
            xlabel(ax, 'window centre (ms)')
            ylabel(ax, linelabels(i))
            title(ax, tcnames(i) + ", per channel", 'FontSize',9)
        end
    end

    %--- figure 3: each animal x group (slider), every channel's own map in the probe layout ---
    gchfig = figure();
    set(gchfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(gtcuse)
        gu = gtcuse(a);
        u1 = guu1(gu);
        pan = uipanel(gchfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        nrow = size(pmaps{u1},1);
        nshank = size(pmaps{u1},2);
        chlim = max(prctile(abs(grp_tc_dlin{gu}(:)),99), eps); %this group unit's colour limit, all its channels
        tl = tiledlayout(pan, nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
        title(tl, char(gulab(gu) + " of the S1-peak ceiling (" + gucondtxt(gu) + " trials), " + region + "-Probe, every channel: " + ...
            "spectrum " + modetxt + " (" + maplabel + ", +/- " + round(chlim,1) + ")"), 'Interpreter','none')
        for ch = 1:numel(chanlist{u1})
            ax = nexttile(tl, (chrow{u1}(ch) - 1)*nshank + chshank{u1}(ch)); %this channel's place on the probe (tiles run along the rows)
            imagesc(ax, tc_t, tc_f, reshape(grp_tc_dlin{gu}(:,ch,:), tc_nf, numel(tc_t)))
            axis(ax,'xy')
            colormap(ax, bwr)
            clim(ax, [-chlim chlim])
            xline(ax, 0, 'k')
            set(ax, 'FontSize',6)
            title(ax, "ch" + chanlist{u1}(ch), 'FontSize',7)
            if chrow{u1}(ch) == max(chrow{u1}(chshank{u1} == chshank{u1}(ch))) %bottom channel of its shank
                xlabel(ax, 'ms')
            end
            if chshank{u1}(ch) == min(chshank{u1}) %left-most shank
                ylabel(ax, 'Hz')
            end
        end
        cb = colorbar(ax);
        cb.Layout.Tile = 'east';
        cb.Label.String = maplabel;
    end

    %the sliders (find the panels by their Tag, so they still work in the saved figures)
    npan = numel(gtcuse);
    for sfig = [gtcfig gchfig]
        if npan > 1
            uicontrol(sfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
                'String','animal / group:', 'HorizontalAlignment','right')
            set(sfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right arrow keys step the slider too
            uicontrol(sfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
                'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
                'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
                num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
        end
    end
    drawnow %show them now; the script doesn't wait, it carries on

    if plotsave == 1
        savefig(gtcfig,[save_directory '\Figures_StochResMulti\TimeCourse_S1groups_peranimal_' char(region)],'compact')
        savefig(gchfig,[save_directory '\Figures_StochResMulti\TimeCourse_S1groups_perchannel_' char(region)],'compact')
    end
end


%% Data Visualization: added-power spectrum vs the stim-free null, by S1-peak group (summary figure)

%one panel per S1-peak group, side by side on the same y axis: that group's grand-average added power over null_post_ms
%(bold black; each animal thin) on top of its own null from stim-free stretches of the same trials (grey: median and
%2.5-97.5 percentile band); red marks = frequencies outside the null, corrected over all frequencies
if do_null == 1 && do_tc == 1
    disp('Groups null: Making the summary picture for you')
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
        anicols = anicols(gumouse,:); %per group unit: every group of an animal in its colour
    else
        anicols = repmat([0.5 0.5 0.5],ngu,1);
    end

    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(1,ngrp,'TileSpacing','compact');
    title(tl, {char(region + "-Probe, whisker only: added power " + null_post_ms(1) + "-" + null_post_ms(2) + ...
        " ms post stim vs stim-free null, trials grouped by S1 negative peak (% of each animal's ceiling), both conditions pooled"), ...
        char("each trial minus its own pre-stim (" + pre_ms(1) + " to " + pre_ms(2) + " ms), median over trials, median over " + ...
        "channels; null = same steps on stim-free stretches, max-statistic corrected over frequencies")}, 'Interpreter','none', 'FontSize',9)
    nax = gobjects(1,ngrp);
    for g = 1:ngrp
        cuse = grp_nulluse(gugrp(grp_nulluse) == g); %this group's units with trials
        nlo = prctile(grp_null_spec(:,:,g),2.5,2);
        nhi = prctile(grp_null_spec(:,:,g),97.5,2);
        ax = nexttile(tl);
        nax(g) = ax;
        hold(ax,'on')
        patch(ax, [null_f; flipud(null_f)], [nlo; flipud(nhi)], [0.85 0.85 0.85], 'EdgeColor','none', ...
            'DisplayName',"null 95% (stim-free, " + null_iter + " draws)")
        plot(ax, null_f, grp_null_mid(:,g), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
        for gu = cuse
            plot(ax, null_f, grp_null_real_an(gu,:), '-', 'Color',anicols(gu,:), 'LineWidth',0.75, ...
                'DisplayName',mice(gumouse(gu)) + " (" + grp_ntrials(gu) + ")")
        end
        plot(ax, null_f, grp_null_real(:,g), 'k-', 'LineWidth',3, 'DisplayName',"mean of " + numel(cuse) + " animals")
        yline(ax, 0, ':k', 'HandleVisibility','off')
        hold(ax,'off')
        xlim(ax, [null_f(1) null_f(end)])
        xlabel(ax, 'Hz')
        ylabel(ax, 'added power, % of pre-stim power')
        title(ax, grp_names(g) + " of the S1-peak ceiling (" + strjoin(cond_names + " " + sum(grp_ncond(cuse,:),1), ", ") + ...
            " trials)", 'FontSize',10)
    end
    linkaxes(nax, 'y') %the same y range, so the groups compare by eye
    %the significance marks along the bottom (after linkaxes, so they sit at the shared bottom)
    for g = 1:ngrp
        yl = ylim(nax(g));
        hold(nax(g),'on')
        plot(nax(g), null_f(grp_null_sig(:,g)), (yl(1) + 0.03*diff(yl))*ones(nnz(grp_null_sig(:,g)),1), 's', 'Color',[0.85 0.1 0.1], ...
            'MarkerFaceColor',[0.85 0.1 0.1], 'MarkerSize',6, 'DisplayName',"outside the null (corrected, alpha = " + null_alpha + ")")
        hold(nax(g),'off')
        legend(nax(g), 'Location','northeast', 'Interpreter','none', 'FontSize',7)
    end
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(gcf,[save_directory '\Figures_StochResMulti\NullSpectrum_S1groups_' char(region)],'compact')
    end
end


%% TEMPORARY: whisker time course on the ShankRank-picked channels only, by S1-peak group

%the TEMPORARY ShankRank figure above with the S1-peak groups in place of the conditions: for each ShankLabels score,
%each animal only gives the channels its ShankRank picks (tmp_sel, from the TEMPORARY section above: run it first; the
%same channels in both units of an animal). One figure per score. Delete when done, with the one above
if exist('tmp_sel','var') == false
    error('The ShankRank time course by S1-peak group needs tmp_sel: run the TEMPORARY ShankRank section first')
end
disp('Groups ShankRank time course: Making some pictures for you')

%the same pieces as the time course pictures
bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
wincols = [0.45 0.45 0.45; 0.85 0.10 0.10; 0.93 0.55 0.10]; %Pre grey, then one colour per post window
wincols = wincols(1 + mod(0:nwin-1, size(wincols,1)),:);
if color_animals == 1
    anicols = lines(nmice); %one colour per animal
    anicols = anicols(gumouse,:); %per group unit: every group of an animal in its colour
else
    anicols = repmat([0.5 0.5 0.5],ngu,1);
end
gtcmeas = {grp_tc_offset, grp_tc_exp, grp_tc_hflin, grp_tc_lflin};
tcnames = ["1/f offset (dB at 1 Hz)", "1/f exponent (no knee)", hf_hz(1) + "-" + hf_hz(2) + " Hz added power", ...
    tc_lf_hz(1) + "-" + tc_lf_hz(2) + " Hz added power (rhythms incl.)"];
linelabels = ["change from pre-stim (dB)", "change from pre-stim", "added, % of pre-stim band power", ...
    "added, % of pre-stim band power"]; %y label of each line plot
maplabel = '% of pre-stim power (added)';
modetxt = "added power (linear, each trial minus its own pre-stim, median over trials, % of median pre-stim power)";
mixband = [-tc_win_ms/2 tc_win_ms/2];

%one figure per score
for k = 1:numel(tmp_ranklabels)
    %each group unit's picked channels: added power (offset / exponent: change from pre_ms), median over them
    kuse = []; %group units with picked channels
    kmap = nan(tc_nf,ntc,ngu); %[freqs x times x group units]
    kline = cell(1,numel(gtcmeas)); %{measures} [group units x times]
    for i = 1:numel(gtcmeas)
        kline{i} = nan(ngu,ntc);
    end
    for gu = 1:ngu
        sel = tmp_sel{k}{guu1(gu)}; %the animal's picked channels (place in chanlist)
        if grp_ntrials(gu) == 0 || isempty(sel)
            continue
        end
        kuse(end+1) = gu; %#ok<SAGROW>
        kmap(:,:,gu) = reshape(median(grp_tc_dlin{gu}(:,sel,:),2,'omitnan'), tc_nf, ntc);
        for i = 1:numel(gtcmeas)
            if i <= 2
                dm = gtcmeas{i}{gu}(sel,:) - mean(gtcmeas{i}{gu}(sel,tc_base),2); %offset / exponent: change from pre_ms
            else
                dm = gtcmeas{i}{gu}(sel,:); %band powers: already the added power
            end
            kline{i}(gu,:) = median(dm,1,'omitnan');
        end
    end
    maplim = max(prctile(abs(kmap(:)),99), eps);

    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(2*ngrp,numel(gtcmeas),'TileSpacing','compact');
    title(tl, char(region + "-Probe time course, whisker only, channels by " + tmp_ranklabels(k) + " ShankRank (peak shank +/- 2, top " + ...
        tmp_maxdepth + " channels), trials grouped by S1 negative peak, both conditions pooled (" + modetxt + ")"), 'Interpreter','none')
    for g = 1:ngrp
        cuse = kuse(gugrp(kuse) == g); %this group's units with picked channels

        %the map: mean over this group's animals of each animal's median over its picked channels
        ax = nexttile(tl, [1 numel(gtcmeas)]);
        imagesc(ax, tc_t, tc_f, mean(kmap(:,:,cuse),3,'omitnan'))
        axis(ax,'xy')
        colormap(ax, bwr)
        clim(ax, [-maplim maplim])
        cb = colorbar(ax);
        cb.Label.String = maplabel;
        xline(ax, 0, 'k', 'LineWidth',1.5)
        xline(ax, mixband, '--k')
        xlabel(ax, 'window centre (ms)')
        ylabel(ax, 'Hz')
        title(ax, grp_names(g) + " of the S1-peak ceiling (" + strjoin(cond_names + " " + sum(grp_ncond(cuse,:),1), ", ") + ...
            " trials): spectrum, per-trial baseline, median over trials, mean of " + numel(cuse) + " animals", 'FontSize',9)

        %the four time courses: one thin line per animal, the mean thick (same y range in every group)
        for i = 1:numel(gtcmeas)
            ax = nexttile(tl);
            hold(ax,'on')
            patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none', 'HandleVisibility','off')
            for gu = cuse
                plot(ax, tc_t, kline{i}(gu,:), '-', 'Color',anicols(gu,:), 'LineWidth',0.8, 'DisplayName',mice(gumouse(gu)))
            end
            plot(ax, tc_t, mean(kline{i}(cuse,:),1,'omitnan'), 'k-', 'LineWidth',2.5, 'DisplayName','mean')
            yline(ax, 0, ':k', 'HandleVisibility','off')
            xline(ax, 0, 'k', 'HandleVisibility','off')
            hold(ax,'off')
            xlim(ax, [tc_t(1) tc_t(end)])
            yl = [min(kline{i}(:)) max(kline{i}(:))];
            if all(isfinite(yl)) && yl(2) > yl(1)
                ylim(ax, yl + [-0.1 0.25]*diff(yl)) %room at the top for the window bars
            end
            %the current analysis windows as bars at the top
            yl = ylim(ax);
            hold(ax,'on')
            for w = 1:nwin
                plot(ax, winms(w,:), yl(2) - w*0.05*diff(yl)*[1 1], '-', 'Color',wincols(w,:), 'LineWidth',3, 'HandleVisibility','off')
            end
            hold(ax,'off')
            xlabel(ax, 'window centre (ms)')
            ylabel(ax, linelabels(i))
            title(ax, grp_names(g) + ": " + tcnames(i), 'FontSize',9)
        end
    end
    lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';
end
drawnow


%% Data Visualization: pre-stim power spectrum by S1-peak group (mean over each group's trials)

%the pre-stim spectrum section with the S1-peak groups in place of the conditions: each animal's pooled trials, every
%channel's multitaper spectrum over prepsd_ms (each trial's own mean out), then the mean over each group's trials (the
%per-trial spectra aren't kept by the pre-stim section, so they're redone here). Reuses its tapers and frequencies.
%  figure 1: one axis per animal, its groups (blue weakest to red strongest): V1 = mean over its kept channels (solid),
%            S1 = mean over all its kept S1 channels (dashed), as the pre-stim section
%  figure 2: one panel per animal (slider, or the left / right arrow keys): every kept V1 channel in its place on the
%            probe, one line per group
disp('Groups: pre-stim spectrum by S1-peak group')

grp_prepsd_v1 = cell(1,ngu); %{group units} [freqs x kept V1 channels] uV^2/Hz, mean over the group's trials
grp_prepsd_s1 = cell(1,ngu); %{group units} [freqs x kept S1 channels] uV^2/Hz, mean over the group's trials
for m = 1:nmice
    if isempty(grp_bin{m})
        continue
    end
    us = grp_units{m};
    gus = (m-1)*ngrp + (1:ngrp);
    gus = gus(grp_ntrials(gus) > 0); %the animal's groups with trials
    for ar = 1:2
        %V1 (ar = 1) or S1 (ar = 2): the animal's kept channels
        if ar == 1
            nch = numel(chanlist{us(1)});
        else
            nch = numel(chanlist_s1{us(1)});
        end
        for gu = gus
            if ar == 1
                grp_prepsd_v1{gu} = zeros(nnz(ps_fkeep), nch);
            else
                grp_prepsd_s1{gu} = zeros(nnz(ps_fkeep), nch);
            end
        end

        %each channel: every pooled trial's spectrum, then the mean over each group's trials
        for ch = 1:nch
            Y0 = [];
            for u = us
                if ar == 1
                    Y0 = [Y0 double(lfp_raw{u}(:, psidx, ch))']; %#ok<AGROW> [samples x pooled trials] uV
                else
                    Y0 = [Y0 double(lfp_s1{u}(:, psidx, ch))']; %#ok<AGROW>
                end
            end
            Y0 = Y0 - mean(Y0,1); %each trial's own mean out
            Pch = zeros(ps_nfft/2+1, size(Y0,2));
            for j = 1:ps_ntap
                Y = fft(Y0 .* ps_tapers(:,j), ps_nfft);
                Pch = Pch + abs(Y(1:ps_nfft/2+1,:)).^2;
            end
            Pch = Pch / ps_ntap / fs; %one-sided power spectral density, uV^2/Hz
            Pch(2:end-1,:) = 2*Pch(2:end-1,:);
            for gu = gus
                ing = grp_bin{m} == gugrp(gu);
                if ar == 1
                    grp_prepsd_v1{gu}(:,ch) = mean(Pch(ps_fkeep,ing),2); %mean over the group's trials
                else
                    grp_prepsd_s1{gu}(:,ch) = mean(Pch(ps_fkeep,ing),2);
                end
            end
        end
    end
end
clear Y0 Y Pch

%--- figure 1: one axis per animal, its groups, V1 solid, S1 dashed ---
gpsfig = figure();
set(gpsfig, 'Position', get(0, 'Screensize'));
tl = tiledlayout(gpsfig, 'flow', 'TileSpacing','compact');
title(tl, "Pre-stim power spectrum (" + prepsd_ms(1) + " to " + prepsd_ms(2) + " ms) by S1-peak group (% of each animal's " + ...
    "ceiling, both conditions pooled), mean over the group's trials and all channels: V1 solid, S1 dashed (all kept S1 channels)")
for m = 1:nmice
    if isempty(grp_bin{m})
        continue
    end
    ax = nexttile(tl);
    hold(ax,'on')
    for g = 1:ngrp
        gu = (m-1)*ngrp + g;
        if grp_ntrials(gu) == 0
            continue
        end
        plot(ax, prepsd_f, 10*log10(mean(grp_prepsd_v1{gu},2)), '-', 'Color',grpcols(g,:), 'LineWidth',1.5, ...
            'DisplayName',"V1 " + grp_names(g) + " (" + gucondtxt(gu) + ")")
        plot(ax, prepsd_f, 10*log10(mean(grp_prepsd_s1{gu},2)), '--', 'Color',grpcols(g,:), 'LineWidth',1.5, ...
            'DisplayName',"S1 " + grp_names(g))
    end
    hold(ax,'off')
    set(ax, 'XScale','log')
    xlim(ax, prepsd_hz)
    xticks(ax, psfreqticks)
    xticklabels(ax, string(psfreqticks))
    xlabel(ax, 'Hz')
    ylabel(ax, 'dB (uV^2/Hz)')
    title(ax, mice(m), 'Interpreter','none')
    legend(ax, 'Location','southwest', 'FontSize',7)
end
drawnow

%--- figure 2: each animal's V1 channels in probe layout, one line per group ---
gpsuse = find(cellfun(@isempty, grp_bin) == false); %animals with groups
gpsfig2 = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
set(gpsfig2, 'Position', get(0, 'Screensize'));
for a = 1:numel(gpsuse)
    m = gpsuse(a);
    gus = (m-1)*ngrp + (1:ngrp);
    gus = gus(grp_ntrials(gus) > 0); %the animal's groups with trials
    u1 = guu1(gus(1)); %the animal's probe
    nrow = size(pmaps{u1},1);
    nshank = size(pmaps{u1},2);

    %same y range on every channel of the animal (all its groups)
    allp = [];
    for gu = gus
        allp = [allp; 10*log10(grp_prepsd_v1{gu}(:))]; %#ok<AGROW>
    end
    pan = uipanel(gpsfig2, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
        'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
    for ch = 1:numel(chanlist{u1})
        ax = subplot(nrow, nshank, (chrow{u1}(ch) - 1)*nshank + chshank{u1}(ch), 'Parent',pan); %this channel's place on the probe
        hold(ax,'on')
        for gu = gus
            plot(ax, prepsd_f, 10*log10(grp_prepsd_v1{gu}(:,ch)), '-', 'Color',grpcols(gugrp(gu),:), 'LineWidth',1, ...
                'DisplayName',grp_names(gugrp(gu)))
        end
        hold(ax,'off')
        set(ax, 'XScale','log', 'FontSize',6)
        xlim(ax, prepsd_hz)
        ylim(ax, [min(allp) max(allp)])
        xticks(ax, psfreqticks)
        xticklabels(ax, string(psfreqticks))
        title(ax, "ch" + chanlist{u1}(ch) + " (shank " + chshank{u1}(ch) + ")", 'FontSize',7)
    end
    legend(ax, 'Location','southwest', 'FontSize',6) %on the last channel
    sgtitle(pan, mice(m) + " " + region + "-Probe: pre-stim power spectrum (" + prepsd_ms(1) + " to " + prepsd_ms(2) + ...
        " ms) by S1-peak group, mean over the group's trials, dB (uV^2/Hz); " + strjoin(grp_names(gugrp(gus)) + " " + ...
        grp_ntrials(gus)' + " trials", ", "), 'Interpreter','none')
end

%the slider (finds the panels by their Tag, so it still works in the saved figure)
npan = numel(gpsuse);
if npan > 1
    uicontrol(gpsfig2, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
        'String','animal:', 'HorizontalAlignment','right')
    uicontrol(gpsfig2, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
        'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
        'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
        num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
end
drawnow

if plotsave == 1
    if isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    savefig(gpsfig,[save_directory '\Figures_StochResMulti\PreStimSpectrum_S1groups_animals'],'compact')
    savefig(gpsfig2,[save_directory '\Figures_StochResMulti\PreStimSpectrum_S1groups_V1probe'],'compact')
end


%% Data Visualization: every trial of an animal stacked (both conditions), sorted by S1 negative peak

%as the stacked trials above, but one panel per ANIMAL with all its trials (both conditions pooled). It opens sorted by
%the S1 negative peak (grp_peak, the most negative on top); press s for recording order (the 1st condition's trials,
%then the 2nd's), s again = sorted. The coloured bar at the left of each trial = its S1-peak group (blue weakest to red
%strongest), the dot at the right = its condition. Channels:
%  V1 = the same channel as the stacked trials above (stk_v1ch)
%  S1 = the channel with the most negative peak of the animal's POOLED trial mean (grp_pkch{m}(1), the groups' first channel)
%Same bandpass, stretch, spacing and spacing options as the stacked trials above (run that section first). Keys:
%left / right = animal, up / down = view, i / o = spacing, s = sorted / recording order
if exist('stk_v1ch','var') == false || exist('grp_bin','var') == false
    error('The pooled stacked trials need the stacked trials section and the S1-peak groups section run first')
end
disp('Groups: stacking every trial of each animal like pancakes, both conditions, sorted by the S1 peak')

%each animal: its two channels, every pooled trial bandpassed (unit by unit, the same order as grp_src)
grp_stk_v1ch = nan(nmice,1); %raw channel ID shown per animal (NaN = animal left out)
grp_stk_s1ch = nan(nmice,1);
grp_stk_v1tr = cell(1,nmice); %{animals} [shown samples x pooled trials] uV, bandpassed V1 channel
grp_stk_s1tr = cell(1,nmice); %{animals} [shown samples x pooled trials] uV, bandpassed S1 channel
grpstkuse = []; %animals with a panel
for m = 1:nmice
    us = grp_units{m};
    if isempty(us)
        continue
    end
    v1ch = stk_v1ch(us);
    v1ch = v1ch(isnan(v1ch) == false); %(the same channel in both units of an animal)
    if isempty(v1ch)
        run_notes(end+1) = mice(m) + ": no V1 channel in the stacked trials, left out of the pooled stacked trials"; %#ok<SAGROW>
        continue
    end
    grp_stk_v1ch(m) = v1ch(1);
    grp_stk_s1ch(m) = grp_pkch{m}(1);
    for u = us
        v1tr = filtfilt(stk_sos, stk_g, double(lfp_raw{u}(:,:,chanlist{u} == grp_stk_v1ch(m)))'); % [t_lfp samples x trials] uV
        s1tr = filtfilt(stk_sos, stk_g, double(lfp_s1{u}(:,:,chanlist_s1{u} == grp_stk_s1ch(m)))');
        grp_stk_v1tr{m} = [grp_stk_v1tr{m} v1tr(stkidx,:)]; % [shown samples x pooled trials] uV
        grp_stk_s1tr{m} = [grp_stk_s1tr{m} s1tr(stkidx,:)];
    end
    grpstkuse(end+1) = m; %#ok<SAGROW>
end
clear v1tr s1tr

%every panel the same y range: room for the animal with the most trials (the same spacing as the stacked trials above)
maxtr = 1;
for m = grpstkuse
    maxtr = max(maxtr, numel(grp_bin{m}));
end
xmark = stk_plot_ms(1) + [0; 0.02*diff(stk_plot_ms)]; %ms, the group bars' stretch at the left
xcond = (stk_plot_ms(2) + 0.01*diff(stk_plot_ms))*[1; 1]; %ms, the condition dots at the right

grpstkfig = figure();
set(grpstkfig, 'Position', get(0, 'Screensize'));
for a = 1:numel(grpstkuse)
    m = grpstkuse(a);
    ntr = numel(grp_bin{m});
    offs = -(0:ntr-1)*spacing; % [1 x trials] uV, recording order

    %the heights when sorted: the most negative S1 peak on top
    [~,ord] = sort(grp_peak{m}, 'ascend'); %trials, most negative first
    rk = zeros(1,ntr);
    rk(ord) = 1:ntr; %each trial's place in the sorted stack
    offs_s = -(rk-1)*spacing; % [1 x trials] uV, sorted

    %every trial at its sorted height (how the figure opens), with its group bar and condition dot
    pan = uipanel(grpstkfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
        'Tag','stkpanel', 'UserData',a, 'Visible', a == 1);
    ax = axes(pan); %#ok<LAXES> a new axes in each panel
    hold(ax,'on')
    hv = plot(ax, t_stk, grp_stk_v1tr{m} + offs_s, 'k-', 'LineWidth',0.5, 'Tag','stkline');
    hs = plot(ax, t_stk, grp_stk_s1tr{m} + offs_s, 'r-', 'LineWidth',0.5, 'Tag','stkline');
    hg = plot(ax, xmark, [offs_s; offs_s], '-', 'LineWidth',4, 'Tag','stkline'); %one bar per trial
    hc = plot(ax, xcond, [offs_s; offs_s], 'o', 'MarkerSize',4, 'Tag','stkline'); %one dot per trial
    %each line remembers [probe (1 = V1, 2 = S1, 0 = the marks, for the view slider), its recording-order height, its sorted height]
    for tr = 1:ntr
        hv(tr).UserData = [1 offs(tr) offs_s(tr)];
        hs(tr).UserData = [2 offs(tr) offs_s(tr)];
        hg(tr).UserData = [0 offs(tr) offs_s(tr)];
        hc(tr).UserData = [0 offs(tr) offs_s(tr)];
        hg(tr).Color = grpcols(grp_bin{m}(tr),:);
        hc(tr).Color = condcols(grp_cond{m}(tr),:);
        hc(tr).MarkerFaceColor = condcols(grp_cond{m}(tr),:);
    end
    xline(ax, 0, 'b', 'LineWidth',1) %stim onset
    hold(ax,'off')
    xlim(ax, [stk_plot_ms(1) stk_plot_ms(2) + 0.02*diff(stk_plot_ms)])
    ylim(ax, [-(maxtr-1)*spacing - 2*spacing, 2*spacing]) %the same for every animal, so they compare

    %trial labels for both orders ("Normal 12" = row 12 of that condition's lfp_raw / lfp_s1), kept in the axes for the
    %s key (yticks has to go low to high)
    trlab = cond_names(grp_cond{m})' + " " + grp_src{m}(:,2); % [trials x 1]
    tickstep = max(1, round(ntr/25)); %don't label every trial when there are hundreds
    tk = struct();
    tk.ticks = {fliplr(offs(1:tickstep:ntr)), fliplr(-((1:tickstep:ntr)-1)*spacing)};
    tk.labels = {flipud(trlab(1:tickstep:ntr)), flipud(trlab(ord(1:tickstep:ntr)))};
    tk.ylabels = {'trial (condition, row of lfp\_raw / lfp\_s1), recording order', ...
        'trial (condition, row of lfp\_raw / lfp\_s1), sorted by the S1 negative peak, most negative on top'};
    set(ax, 'Tag','stkax', 'UserData',tk)
    yticks(ax, tk.ticks{2})
    yticklabels(ax, tk.labels{2})
    ylabel(ax, tk.ylabels{2})
    xlabel(ax, 'ms')

    %legend: the two channels, each group and each condition present
    hleg = [hv(1) hs(1)];
    legtxt = ["V1 ch" + grp_stk_v1ch(m), "S1 ch" + grp_stk_s1ch(m)];
    for g = 1:ngrp
        first = find(grp_bin{m} == g, 1);
        if isempty(first) == false
            hleg(end+1) = hg(first); %#ok<SAGROW>
            legtxt(end+1) = "S1 peak " + grp_names(g) + " of the ceiling"; %#ok<SAGROW>
        end
    end
    for con = 1:ncond
        first = find(grp_cond{m} == con, 1);
        if isempty(first) == false
            hleg(end+1) = hc(first); %#ok<SAGROW>
            legtxt(end+1) = cond_names(con); %#ok<SAGROW>
        end
    end
    legend(ax, hleg, legtxt, 'Location','northeastoutside')
    gus = (m-1)*ngrp + (1:ngrp);
    title(ax, {char(mice(m) + ": all " + ntr + " trials, both conditions (" + strjoin(cond_names + " " + sum(grp_ncond(gus,:),1), ", ") + ...
        "), " + stk_hz(1) + "-" + stk_hz(2) + " Hz bandpass"), ...
        char("V1 (black): ch" + grp_stk_v1ch(m) + ", as the stacked trials above   |   S1 (red): ch" + grp_stk_s1ch(m) + ...
        " (most negative peak of the pooled trial mean, " + rk_peak_ms(1) + "-" + rk_peak_ms(2) + " ms; ceiling " + ...
        compose("%.1f",grp_ceiling(m)) + " uV)")}, 'Interpreter','none')
end

%the animal slider (finds the panels by their Tag, so it still works in the saved figure)
npan = numel(grpstkuse);
if npan > 1
    uicontrol(grpstkfig, 'Style','text', 'Units','normalized', 'Position',[0.02 0.008 0.08 0.03], ...
        'String','animal:', 'HorizontalAlignment','right')
    uicontrol(grpstkfig, 'Style','slider', 'Units','normalized', 'Position',[0.11 0.01 0.35 0.03], ...
        'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
        'Callback', @(src,evt) set(findobj(src.Parent,'Tag','stkpanel'), {'Visible'}, ...
        num2cell(cell2mat(get(findobj(src.Parent,'Tag','stkpanel'),'UserData')) == round(src.Value))));
end

%the view slider: 1 = V1, 2 = probe 2 (S1), 3 = both. The probe hidden is 3 - view (view 3 hides none, the marks never)
uicontrol(grpstkfig, 'Style','text', 'Units','normalized', 'Position',[0.5 0.008 0.2 0.03], ...
    'String','view (1 = V1, 2 = probe 2, 3 = both):', 'HorizontalAlignment','right')
uicontrol(grpstkfig, 'Style','slider', 'Units','normalized', 'Position',[0.71 0.01 0.2 0.03], ...
    'Min',1, 'Max',3, 'Value',3, 'SliderStep',[0.5 0.5], 'Tag','viewslider', ...
    'Callback', @(src,evt) set(findobj(src.Parent,'Tag','stkline'), {'Visible'}, ...
    num2cell(cellfun(@(u) u(1), get(findobj(src.Parent,'Tag','stkline'),'UserData')) ~= 3 - round(src.Value))));

%the spacing (i / o keys) and the order (s key), top left
uicontrol(grpstkfig, 'Style','text', 'Units','normalized', 'Position',[0.005 0.96 0.2 0.03], 'Tag','spacinglabel', ...
    'UserData',struct('opts',stk_spacings, 'i',spi, 'unit','uV'), 'HorizontalAlignment','left', ...
    'String',"spacing: " + spacing + " uV, every panel (i / o = more / less)")
uicontrol(grpstkfig, 'Style','text', 'Units','normalized', 'Position',[0.21 0.96 0.2 0.03], 'Tag','sortlabel', ...
    'UserData',1, 'HorizontalAlignment','left', 'String','order: sorted (s = back)') %UserData 1 = sorted, 0 = recording order
set(grpstkfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right = animal, up / down = view, i / o = spacing, s = order
drawnow

if plotsave == 1
    if isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    savefig(grpstkfig,[save_directory '\Figures_StochResMulti\StackedTrials_S1groups_V1vsS1'],'compact')
end






%Now beginning the S1 vs V1 part of the condition-agnostic part: every trial of an animal (both conditions) as one
%set, one result per animal (copied from NNx_StochRes_WhiskerOnlyEffects_multianimal.m, where an animal is one
%recording). The by-condition versions further down stay commented out (they'd use the same variable names)


%% Data PreProcessing: each animal's pooled trials for the S1 vs V1 analyses

%the S1 vs V1 sections below run per ANIMAL on all its trials (its 1st condition's, then its 2nd's: the grp_src order of
%the S1-peak groups). What they need per animal: the trial count, the S1 rankings and the V1 % change of the pooled
%trials. The S1 negative peak is grp_peak (picked on the pooled trial mean, as the groups), the S1 3-45 Hz change and
%absolute power are per trial with no across-trial baseline, so the units' values just stack; the V1 % change is
%pool_trdlin (group time course section: its baseline median is over all the animal's trials, not each condition's).
%The LFP and MUA themselves are stacked inside each section, one channel at a time (no pooled copy kept in memory)
if exist('grp_bin','var') == false || exist('pool_trdlin','var') == false
    error('The S1 vs V1 part needs the S1-peak groups and the group time course sections (do_tc = 1) run first')
end
ntrials_pool = zeros(nmice,1); %pooled trials per animal
pool_dlf = cell(1,nmice); %{animals} [pooled trials x 1] uV^2/Hz, S1 rk_lf_hz power post minus the trial's own pre (rk_dlf stacked)
pool_plf = cell(1,nmice); %{animals} [pooled trials x 1] uV^2/Hz, S1 absolute rk_lf_hz power post (rk_plf stacked)
pool_order = cell(1,nmice); %{animals} [pooled trials x 3] trial numbers sorted strongest first: peak, low band change, absolute (as rk_order)
for m = 1:nmice
    ntrials_pool(m) = numel(grp_bin{m});
    for u = grp_units{m}
        pool_dlf{m} = [pool_dlf{m}; rk_dlf{u}];
        pool_plf{m} = [pool_plf{m}; rk_plf{u}];
    end
    if ntrials_pool(m) > 0
        [~,o1] = sort(grp_peak{m},'ascend'); %most negative first
        [~,o2] = sort(pool_dlf{m},'descend');
        [~,o3] = sort(pool_plf{m},'descend');
        pool_order{m} = [o1 o2 o3];
    end
end


%% Data Analysis: V1 trial ranking + S1 vs V1 rank correlations (pooled trials per animal)

%rank the V1 trials (every kept V1 channel): each trial's null_post_ms % change per frequency (pool_trdlin, the time
%course's added power averaged over the null_post_ms windows), median over channels, summed over the frequencies of
%each v1rk_bands range; the 4th ranking adds the v1rk_sum ranges together. Then every S1 ranking (3) against every V1
%ranking (4) within each animal, on trial ranks only (Spearman: the trial numbers are just labels). Across animals:
%mean Fisher z per S1 x V1 pair, tested against 0 (descriptive: S1 and V1 also co-vary without a stimulus, the
%stim-free null comes next)
if do_s1 == 1
    % if exist('tc_trdlin','var') == false %commented out: the pooled version uses pool_trdlin, checked in the section above
    %     error('The V1 ranking needs tc_trdlin: run the time course section (do_tc = 1) first')
    % end
    disp('S1 vs V1: V1 trial ranking + rank correlations (pooled trials per animal)')

    %the names, and the frequencies (tc_f) of each V1 range
    s1rk_names = "S1 " + ["neg peak", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz change", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz absolute"];
    nvb = size(v1rk_bands,1);
    nS = numel(s1rk_names); %S1 rankings
    nV = nvb + 1; %V1 rankings
    v1rk_fin = false(numel(tc_f), nvb); % [freqs x ranges] frequencies summed for each range
    v1rk_names = strings(1,nV);
    for b = 1:nvb
        v1rk_fin(:,b) = tc_f >= v1rk_bands(b,1) & tc_f <= v1rk_bands(b,2);
        v1rk_names(b) = "V1 " + v1rk_bands(b,1) + "-" + v1rk_bands(b,2) + " Hz";
    end
    v1rk_names(nV) = "V1 " + strjoin(string(v1rk_bands(v1rk_sum,1))' + "-" + string(v1rk_bands(v1rk_sum,2))', " + ") + " Hz";
    rk_names_all = [s1rk_names v1rk_names];

    %each animal: the V1 ranking values, then all 7 rankings against each other
    v1rk_spec = cell(1,nmice); %{animals} [freqs x trials] % change per frequency, median over the V1 channels
    v1rk_inc = cell(1,nmice); %{animals} [trials x 4] % change summed over each range's frequencies
    v1rk_order = cell(1,nmice); %{animals} [trials x 4] trial numbers sorted largest increase first
    rk_all = cell(1,nmice); %{animals} [trials x 7] S1 (-peak, change, absolute) then V1 values, bigger = stronger
    rk_rhoall = cell(1,nmice); %{animals} [7 x 7] Spearman between every pair of rankings
    rk_pvall = cell(1,nmice); %{animals} [7 x 7] their p-values
    s1v1_rho = nan(nmice,nS,nV); %S1 x V1 block of rk_rhoall per animal
    for m = 1:nmice
        if isempty(grp_bin{m}) || isempty(pool_trdlin{m})
            continue
        end
        ntr = ntrials_pool(m);
        v1rk_spec{m} = double(reshape(median(pool_trdlin{m},2,'omitnan'), numel(tc_f), ntr)); %median over channels
        v1rk_inc{m} = zeros(ntr,nV);
        for b = 1:nvb
            v1rk_inc{m}(:,b) = sum(v1rk_spec{m}(v1rk_fin(:,b),:),1)'; %sum of the % change over the range
        end
        v1rk_inc{m}(:,nV) = sum(v1rk_inc{m}(:,v1rk_sum),2); %the ranges added together
        v1rk_order{m} = zeros(ntr,nV);
        for b = 1:nV
            [~,v1rk_order{m}(:,b)] = sort(v1rk_inc{m}(:,b),'descend');
        end

        %all 7 rankings, Spearman = correlation of the trial ranks
        rk_all{m} = [-grp_peak{m} pool_dlf{m} pool_plf{m} v1rk_inc{m}]; %(the pooled S1 rankings, grp_src order like the V1 side)
        [rk_rhoall{m}, rk_pvall{m}] = corr(rk_all{m}, 'type','Spearman');
        s1v1_rho(m,:,:) = rk_rhoall{m}(1:nS, nS+1:end);
    end

    %across animals, per S1 x V1 pair: mean Fisher z (back to rho), t-test and signrank of z vs 0, Holm over the pairs
    s1v1_n = zeros(nS,nV); %animals per pair
    s1v1_meanrho = nan(nS,nV);
    s1v1_p = nan(nS,nV); %t-test
    s1v1_psr = nan(nS,nV); %signrank
    for i = 1:nS
        for j = 1:nV
            z = atanh(min(max(s1v1_rho(:,i,j), -0.999, 'includenan'), 0.999, 'includenan')); %Fisher z (clipped so rho = +-1 stays finite; 'includenan' keeps an animal without data NaN, not -0.999)
            z = z(isnan(z) == false);
            s1v1_n(i,j) = numel(z);
            s1v1_meanrho(i,j) = tanh(mean(z));
            if numel(z) >= min_animals
                [~,s1v1_p(i,j)] = ttest(z);
                s1v1_psr(i,j) = signrank(z);
            end
        end
    end
    s1v1_pholm = nan(nS,nV); %Holm-corrected t-test p over the tested pairs
    ok = find(isnan(s1v1_p) == false);
    [ps,o] = sort(s1v1_p(ok));
    nt = numel(ps);
    s1v1_pholm(ok(o)) = min(1, cummax((nt - (1:nt)' + 1) .* ps));
end


%% Data Visualization: V1 trial rankings + S1 vs V1 rank comparison (pooled trials per animal)

%(every trial of an animal, both conditions; trial numbers = places among its pooled trials, grp_src)
%figure 1, one panel per animal (slider): the V1 trials ranked by each % change sum (same layout as the S1 ranking
%figure): rank bars colored by trial number, the spread of each value, the weakest (blue) vs strongest (red) trial's
%percent change per frequency (dashed lines = the range edges)
%figure 2, one panel per animal (slider): all 7 rankings side by side (the same trial has the same color in every
%bar), the 7 x 7 Spearman matrix (S1 x V1 block outlined), and the 12 S1 x V1 rank scatters
%(figures 2 and 2b: each trial's dot black = Normal, red = TTX; rho / p still over all the trials)
%figure 3: across animals, the mean rho per S1 x V1 pair, each animal's rho, and the results table
%(only needs the section above)
if do_s1 == 1
    weakcol = [0.10 0.35 0.85]; %weakest trial(s)
    strongcol = [0.85 0.10 0.10]; %strongest trial(s)
    ttxcol = [0.85 0.10 0.10]; %TTX trials in the scatters (Normal trials black)
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
    else
        anicols = repmat([0.5 0.5 0.5],nmice,1);
    end
    useanimals = [];
    for m = 1:nmice
        if isempty(rk_all{m}) == false
            useanimals(end+1) = m; %#ok<SAGROW>
        end
    end
    npan = numel(useanimals);

    %--- figure 1: V1 trial rankings ---
    v1fig = figure();
    set(v1fig, 'Position', get(0, 'Screensize'));
    for a = 1:npan
        m = useanimals(a);
        ntr = ntrials_pool(m);
        nx = max(1, min(rk_next, floor(ntr/2))); %trials averaged at each end
        pan = uipanel(v1fig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, nV, 3, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char(mice(m) + " V1 (" + numel(chanlist{grp_units{m}(1)}) + " channels), " + ntr + ...
            " trials: rankings by the " + null_post_ms(1) + "-" + null_post_ms(2) + " ms % change, summed over each range"), 'Interpreter','none')

        %column 1: the rank bars
        ax = nexttile(tl, 1, [nV 1]);
        image(ax, v1rk_order{m}, 'CDataMapping','scaled') %row = rank, value = trial number
        colormap(ax, parula(ntr))
        clim(ax, [0.5 ntr+0.5])
        cb = colorbar(ax);
        cb.Label.String = 'trial number';
        xticks(ax, 1:nV)
        xticklabels(ax, v1rk_names)
        ylabel(ax, 'rank (1 = largest increase)')
        title(ax, 'V1 rankings', 'FontSize',8)

        %columns 2 and 3, one row per ranking: histogram across trials + the weakest vs strongest trial(s)
        specax = gobjects(1,nV);
        for k = 1:nV
            strong = v1rk_order{m}(1:nx,k); %trial numbers
            weak = v1rk_order{m}(end-nx+1:end,k);

            ax = nexttile(tl, 3*(k-1) + 2);
            histogram(ax, v1rk_inc{m}(:,k), 10, 'FaceColor',[0.6 0.6 0.6]) %10 bars
            xline(ax, v1rk_inc{m}(weak,k), '-', 'Color',weakcol, 'LineWidth',1.5)
            xline(ax, v1rk_inc{m}(strong,k), '-', 'Color',strongcol, 'LineWidth',1.5)
            xlabel(ax, v1rk_names(k) + ", summed % change")
            ylabel(ax, 'trials')

            ax = nexttile(tl, 3*(k-1) + 3);
            hold(ax,'on')
            plot(ax, tc_f, mean(v1rk_spec{m}(:,weak),2), '-', 'Color',weakcol, 'LineWidth',1, ...
                'DisplayName',"weakest (trial " + strjoin(string(weak'), ", ") + ")")
            plot(ax, tc_f, mean(v1rk_spec{m}(:,strong),2), '-', 'Color',strongcol, 'LineWidth',1, ...
                'DisplayName',"strongest (trial " + strjoin(string(strong'), ", ") + ")")
            yline(ax, 0, 'k', 'HandleVisibility','off')
            if k <= nvb %the edges of the range(s) summed
                edges = v1rk_bands(k,:);
            else
                edges = reshape(v1rk_bands(v1rk_sum,:), 1, []);
            end
            xline(ax, edges, '--', 'Color',[0.5 0.5 0.5], 'HandleVisibility','off')
            hold(ax,'off')
            xlim(ax, [tc_f(1) tc_f(end)])
            xlabel(ax, 'Hz')
            ylabel(ax, '% change')
            legend(ax, 'Location','best', 'FontSize',7)
            title(ax, "by " + v1rk_names(k))
            specax(k) = ax;
        end
        linkaxes(specax, 'xy') %all on the same axes
    end

    %--- figure 2: S1 vs V1, every ranking against every other ---
    cmpfig = figure();
    set(cmpfig, 'Position', get(0, 'Screensize'));
    for a = 1:npan
        m = useanimals(a);
        ntr = ntrials_pool(m);
        isttx = grp_cond{m} == find(cond_names == "TTX"); % [pooled trials x 1] true = TTX trial (grp_src order, as rk_all)
        pan = uipanel(cmpfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, 1, 7, 'TileSpacing','compact', 'Padding','compact'); %bars | matrix (2 wide) | scatters (4 wide)
        title(tl, char(mice(m) + ", " + ntr + " trials (" + nnz(isttx) + " TTX, red dots): S1 vs V1 trial rankings (Spearman on ranks; S1 and V1 " + ...
            "also co-vary without a stimulus, the stim-free null comes next)"), 'Interpreter','none')

        %column 1: all 7 rank bars, S1 then V1
        ax = nexttile(tl, 1);
        image(ax, [pool_order{m} v1rk_order{m}], 'CDataMapping','scaled') %row = rank, value = trial number (pooled S1 orders)
        colormap(ax, parula(ntr))
        clim(ax, [0.5 ntr+0.5])
        cb = colorbar(ax);
        cb.Label.String = 'trial number';
        xline(ax, nS + 0.5, 'k', 'LineWidth',2) %S1 | V1
        xticks(ax, 1:nS+nV)
        xticklabels(ax, rk_names_all)
        xtickangle(ax, 90)
        set(ax, 'FontSize',7)
        ylabel(ax, 'rank (1 = strongest)')

        %column 2: the 7 x 7 Spearman matrix, S1 x V1 block outlined
        ax = nexttile(tl, 2, [1 2]);
        imagesc(ax, rk_rhoall{m})
        colormap(ax, bwr)
        clim(ax, [-1 1])
        cb = colorbar(ax);
        cb.Label.String = 'Spearman rho';
        for i = 1:nS+nV
            for j = 1:nS+nV
                text(ax, j, i, compose("%.2f",rk_rhoall{m}(i,j)), 'HorizontalAlignment','center', 'FontSize',7)
            end
        end
        rectangle(ax, 'Position',[nS+0.5 0.5 nV nS], 'EdgeColor','k', 'LineWidth',2)
        axis(ax, 'square')
        xticks(ax, 1:nS+nV)
        yticks(ax, 1:nS+nV)
        xticklabels(ax, rk_names_all)
        yticklabels(ax, rk_names_all)

        %the last columns: the S1 x V1 rank scatters (rank 1 = strongest), one row per S1 ranking, in their own grid
        %(so the matrix's long labels don't shrink them)
        tls = tiledlayout(tl, nS, nV, 'TileSpacing','compact', 'Padding','compact');
        tls.Layout.Tile = 4;
        tls.Layout.TileSpan = [1 4];
        for i = 1:nS
            for j = 1:nV
                ax = nexttile(tls, (i-1)*nV + j);
                % plot(ax, tiedrank(-rk_all{m}(:,i)), tiedrank(-rk_all{m}(:,nS+j)), 'o', 'MarkerSize',3, ...
                %     'MarkerFaceColor','k', 'MarkerEdgeColor','none') %commented out: all black, now TTX trials red
                rx = tiedrank(-rk_all{m}(:,i)); %ranks over ALL the trials, then split by condition for the colors
                ry = tiedrank(-rk_all{m}(:,nS+j));
                hold(ax,'on')
                plot(ax, rx(isttx == false), ry(isttx == false), 'o', 'MarkerSize',3, 'MarkerFaceColor','k', 'MarkerEdgeColor','none')
                plot(ax, rx(isttx), ry(isttx), 'o', 'MarkerSize',3, 'MarkerFaceColor',ttxcol, 'MarkerEdgeColor','none')
                hold(ax,'off')
                axis(ax, 'square')
                xlim(ax, [0 ntr+1])
                ylim(ax, [0 ntr+1])
                set(ax, 'FontSize',6)
                text(ax, 0.03, 0.97, "rho " + compose("%.2f",rk_rhoall{m}(i,nS+j)) + ", p " + ...
                    compose("%.3f",rk_pvall{m}(i,nS+j)), 'Units','normalized', 'VerticalAlignment','top', 'FontSize',7)
                xlabel(ax, s1rk_names(i) + " rank") %each row is a different S1 ranking
                if j == 1
                    ylabel(ax, 'V1 rank')
                end
                if i == 1
                    title(ax, v1rk_names(j), 'FontSize',8)
                end
            end
        end
    end

    %--- figure 2b: the same S1 x V1 scatters with the actual values (own figure + slider, to sit next to figure 2) ---
    %x = the S1 value as measured (neg peak in uV, more negative = stronger; 3-45 Hz change and absolute in uV^2/Hz),
    %y = the V1 summed % change. rho and p = Spearman of the plotted values (so for the peak row the sign is flipped
    %vs figure 2, where the peak is ranked strongest first)
    s1vals = cell(1,nmice); %{animals} [trials x 3] the S1 values as measured
    for m = useanimals
        s1vals{m} = [grp_peak{m} pool_dlf{m} pool_plf{m}]; %(pooled trials)
    end
    s1units = ["neg peak (uV)", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz change (uV^2/Hz)", ...
        rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz absolute (uV^2/Hz)"];
    valfig = figure();
    set(valfig, 'Position', get(0, 'Screensize'));
    for a = 1:npan
        m = useanimals(a);
        isttx = grp_cond{m} == find(cond_names == "TTX"); % [pooled trials x 1] true = TTX trial
        pan = uipanel(valfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, nS, nV, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char(mice(m) + ", " + ntrials_pool(m) + " trials (" + nnz(isttx) + " TTX, red dots): S1 vs V1, actual values (Spearman rho on the plotted values, all trials)"), ...
            'Interpreter','none')
        for i = 1:nS
            for j = 1:nV
                ax = nexttile(tl, (i-1)*nV + j);
                % plot(ax, s1vals{m}(:,i), v1rk_inc{m}(:,j), 'o', 'MarkerSize',4, 'MarkerFaceColor','k', 'MarkerEdgeColor','none') %commented out: all black, now TTX trials red
                hold(ax,'on')
                plot(ax, s1vals{m}(isttx == false,i), v1rk_inc{m}(isttx == false,j), 'o', 'MarkerSize',4, 'MarkerFaceColor','k', 'MarkerEdgeColor','none')
                plot(ax, s1vals{m}(isttx,i), v1rk_inc{m}(isttx,j), 'o', 'MarkerSize',4, 'MarkerFaceColor',ttxcol, 'MarkerEdgeColor','none')
                hold(ax,'off')
                [r,p] = corr(s1vals{m}(:,i), v1rk_inc{m}(:,j), 'type','Spearman');
                text(ax, 0.03, 0.97, "rho " + compose("%.2f",r) + ", p " + compose("%.3f",p), 'Units','normalized', ...
                    'VerticalAlignment','top', 'FontSize',8)
                set(ax, 'FontSize',7)
                xlabel(ax, "S1 " + s1units(i))
                if j == 1
                    ylabel(ax, 'V1 summed % change')
                end
                if i == 1
                    title(ax, v1rk_names(j), 'FontSize',9)
                end
            end
        end
    end

    %the sliders (find the panels by their Tag, so they still work in the saved figures)
    for sfig = [v1fig cmpfig valfig]
        if npan > 1
            uicontrol(sfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
                'String','animal:', 'HorizontalAlignment','right')
            set(sfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right arrow keys step the slider too
            uicontrol(sfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
                'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
                'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
                num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
        end
    end

    %--- figure 3: across animals ---
    popfig = figure();
    set(popfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(popfig, 1, 2, 'TileSpacing','compact', 'Padding','compact');
    title(tl, "S1 vs V1 trial rankings across " + npan + " animals: mean Spearman rho (Fisher z), t-test of z vs 0, " + ...
        "Holm over the " + nnz(isnan(s1v1_p) == false) + " pairs (* < 0.05, ** < 0.01, *** < 0.001)")

    %left: the mean rho per pair, Holm stars
    ax = nexttile(tl);
    imagesc(ax, s1v1_meanrho)
    colormap(ax, bwr)
    clim(ax, [-1 1])
    cb = colorbar(ax);
    cb.Label.String = 'mean rho';
    for i = 1:nS
        for j = 1:nV
            stars = "";
            if s1v1_pholm(i,j) < 0.001
                stars = "***";
            elseif s1v1_pholm(i,j) < 0.01
                stars = "**";
            elseif s1v1_pholm(i,j) < 0.05
                stars = "*";
            end
            text(ax, j, i, compose("%.2f",s1v1_meanrho(i,j)) + stars, 'HorizontalAlignment','center', 'FontSize',9)
        end
    end
    xticks(ax, 1:nV)
    yticks(ax, 1:nS)
    xticklabels(ax, v1rk_names)
    yticklabels(ax, s1rk_names)

    %right: each animal's rho per pair (dots), the mean as a line
    ax = nexttile(tl);
    hold(ax,'on')
    pairnames = strings(1,nS*nV);
    for i = 1:nS
        for j = 1:nV
            pr = (i-1)*nV + j;
            pairnames(pr) = s1rk_names(i) + " x " + v1rk_names(j);
            for m = useanimals
                plot(ax, pr, s1v1_rho(m,i,j), 'o', 'MarkerSize',5, 'MarkerEdgeColor','k', 'MarkerFaceColor',anicols(m,:), ...
                    'HandleVisibility','off')
            end
            plot(ax, pr + [-0.3 0.3], s1v1_meanrho(i,j)*[1 1], 'k-', 'LineWidth',2, 'HandleVisibility','off')
        end
    end
    for m = useanimals %one legend entry per animal
        plot(ax, NaN, NaN, 'o', 'MarkerEdgeColor','k', 'MarkerFaceColor',anicols(m,:), 'DisplayName',mice(m))
    end
    yline(ax, 0, 'k', 'HandleVisibility','off')
    hold(ax,'off')
    xlim(ax, [0.5 nS*nV + 0.5])
    ylim(ax, [-1 1])
    xticks(ax, 1:nS*nV)
    xticklabels(ax, pairnames)
    ylabel(ax, 'Spearman rho (each animal)')
    legend(ax, 'Location','eastoutside', 'Interpreter','none')

    %the results table
    tabtxt = strings(nS*nV, 6);
    for i = 1:nS
        for j = 1:nV
            pr = (i-1)*nV + j;
            tabtxt(pr,:) = [string(s1v1_n(i,j)), compose("%.3f",s1v1_meanrho(i,j)), compose("%.3g",s1v1_p(i,j)), ...
                compose("%.3g",s1v1_psr(i,j)), compose("%.3g",s1v1_pholm(i,j)), ...
                compose("%.2f",min(s1v1_rho(:,i,j))) + " to " + compose("%.2f",max(s1v1_rho(:,i,j)))];
        end
    end
    tabfig = figure();
    uitable(tabfig, 'Data',cellstr(tabtxt), 'ColumnName',{'n animals','mean rho','t-test p','signrank p','Holm p (t)','rho range'}, ...
        'RowName',cellstr(pairnames), 'Units','normalized', 'Position',[0 0 1 0.95], 'FontSize',9);
    uicontrol(tabfig, 'Style','text', 'Units','normalized', 'Position',[0 0.955 1 0.04], 'FontSize',10, ...
        'String','S1 vs V1 trial rankings: Spearman rho per animal, mean via Fisher z (descriptive, the stim-free null comes next)');
    drawnow

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(v1fig,[save_directory '\Figures_StochResMulti\V1_trialrank_pooled'],'compact')
        savefig(cmpfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare_pooled'],'compact')
        savefig(valfig,[save_directory '\Figures_StochResMulti\S1V1_valuecompare_pooled'],'compact')
        savefig(popfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare_animals_pooled'],'compact')
        savefig(tabfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare_table_pooled'],'compact')
    end

    %the S1 vs V1 part of the report (its own variable, so a rerun doesn't pile up copies)
    report_s1v1 = strings(0,1);
    report_s1v1(end+1) = "S1 vs V1 trial rankings (Spearman on ranks, mean rho via Fisher z, t-test p, Holm p):";
    for i = 1:nS
        for j = 1:nV
            report_s1v1(end+1) = "   " + s1rk_names(i) + " x " + v1rk_names(j) + ": mean rho " + ...
                compose("%.2f",s1v1_meanrho(i,j)) + ", p " + compose("%.3g",s1v1_p(i,j)) + ", Holm p " + ...
                compose("%.3g",s1v1_pholm(i,j)) + ", n = " + s1v1_n(i,j); %#ok<SAGROW>
        end
    end
    report_s1v1(end+1) = "   (S1 and V1 also co-vary without a stimulus: the stim-free null comes next)";
    disp(join(report_s1v1, newline))
end


%% Data Analysis: S1 vs V1 per-frequency trial correlation (% change spectra, pooled trials per animal)

%(every trial of an animal, both conditions: S1 % change with the baseline median over all its trials, as pool_trdlin)
%for each frequency: do trials with a bigger S1 % change also have a bigger V1 % change? Both areas the same measure,
%each trial's null_post_ms % change per frequency (the time course added power: mean over the tc_post windows minus the
%median of its own tc_base windows, as % of the median baseline over trials), median over the area's channels (S1: the
%picked shanks; V1: v1rk_spec from the V1 ranking section). Spearman across the trials of each animal = one rho per
%frequency; across animals mean Fisher z.
%S1 and V1 also co-vary without a stimulus, so the rho is tested against a stim-free null, not against 0: fake trials
%from the stim-free parts of the same trials (the power null's fake onsets), each trial one random fake onset, the SAME
%one for S1 and V1 (the pairing is kept), then exactly the real steps, null_iter times. Per animal: the share of null
%rho at least as big as the real one (one-sided). Across animals, draw by draw: the mean Fisher z of the real rho vs
%the mean Fisher z of each draw; corrected over the frequencies with the max statistic (like the power null)
if do_s1 == 1
    if exist('v1rk_spec','var') == false
        error('The per-frequency correlation needs v1rk_spec: run the V1 trial ranking section first')
    end
    disp('S1 vs V1: per-frequency trial correlation (pooled trials per animal)')

    %only the baseline and post windows are needed (the time course grid)
    spwin = find(tc_base | tc_post); %windows computed
    spbase = tc_base(spwin); %which of them are baseline
    sppost = tc_post(spwin); %and which are post

    s1sp_spec = cell(1,nmice); %{animals} [tc_f x trials] % change, median over the picked S1 channels
    sp_rho = cell(1,nmice); %{animals} [tc_f x 1] Spearman S1 vs V1 across trials
    sp_p = cell(1,nmice); %{animals} [tc_f x 1] its p
    sp_rhoall = nan(nmice, tc_nf); % [animals x tc_f]
    for m = 1:nmice
        if isempty(v1rk_spec{m})
            continue
        end
        ntr = ntrials_pool(m);
        X = [];
        for u = grp_units{m}
            X = cat(1, X, lfp_s1{u}(:,:,s1_use{u})); % [pooled trials x t_lfp x picked channels] uV, single (grp_src order)
        end
        nch = size(X,3);

        %S1 % change per trial and channel, the same steps as tc_trdlin
        chspec = zeros(tc_nf, nch, ntr); % [tc_f x channels x trials] %
        for ch = 1:nch
            PtrL = zeros(tc_nf, ntr, numel(spwin)); % [freqs x trials x windows] uV^2/Hz
            for iw = 1:numel(spwin)
                Y0 = double(X(:, t_lfp >= tc_starts(spwin(iw)) & t_lfp < tc_starts(spwin(iw)) + tc_win_ms, ch))'; % [window samples x trials]
                Y0 = Y0 - mean(Y0,1); %each trial's own mean out
                P = zeros(tc_nfft/2+1, ntr);
                for j = 1:tc_ntap
                    Y = fft(Y0 .* tc_tapers(:,j), tc_nfft);
                    P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                end
                P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz
                P(2:end-1,:) = 2*P(2:end-1,:);
                PtrL(:,:,iw) = P(tc_fkeep,:);
            end
            trbaseL = median(PtrL(:,:,spbase),3); % [freqs x trials] each trial's own baseline
            chspec(:,ch,:) = reshape(100 * (mean(PtrL(:,:,sppost),3) - trbaseL) ./ median(trbaseL,2), tc_nf, 1, ntr);
        end
        s1sp_spec{m} = reshape(median(chspec,2), tc_nf, ntr); %median over the picked channels

        %per frequency, S1 vs V1 across trials (Spearman = correlation of the trial ranks)
        sp_rho{m} = nan(tc_nf,1);
        sp_p{m} = nan(tc_nf,1);
        for fi = 1:tc_nf
            [sp_rho{m}(fi), sp_p{m}(fi)] = corr(s1sp_spec{m}(fi,:)', v1rk_spec{m}(fi,:)', 'type','Spearman');
        end
        sp_rhoall(m,:) = sp_rho{m}';
    end
    clear X PtrL chspec

    %across animals, per frequency: mean Fisher z (back to rho)
    spz = atanh(min(max(sp_rhoall, -0.999, 'includenan'), 0.999, 'includenan')); %Fisher z (clipped so rho = +-1 stays finite; 'includenan' keeps an animal without data NaN, not -0.999)
    sp_n = sum(isnan(spz) == false, 1)'; % [tc_f x 1] animals
    sp_meanrho = tanh(mean(spz, 1, 'omitnan'))'; % [tc_f x 1]
    %t-test of z vs 0 + Holm, replaced by the stim-free null below: S1 and V1 co-vary without a stimulus, so 0 is the
    %wrong reference
    % sp_pmean = nan(tc_nf,1);
    % for fi = 1:tc_nf
    %     if sp_n(fi) >= min_animals
    %         [~,sp_pmean(fi)] = ttest(spz(:,fi));
    %     end
    % end
    % sp_pholm = nan(tc_nf,1);
    % ok = find(isnan(sp_pmean) == false);
    % [ps,o] = sort(sp_pmean(ok));
    % nt = numel(ps);
    % sp_pholm(ok(o)) = min(1, cummax((nt - (1:nt)' + 1) .* ps));

    %the stim-free null (needs do_null = 1: the whole trial loaded + the power null's fake onsets)
    spuse = find(all(isnan(sp_rhoall),2) == false)'; %animals with a real rho
    sp_hasnull = do_null == 1 && isempty(spuse) == false;
    if sp_hasnull == true
        if exist('bidx','var') == false
            error('The S1 vs V1 null needs the fake onsets of the power null: run the stim-free null section (do_null = 1, do_tc = 1) first')
        end
        disp('S1 vs V1: stim-free null of the per-frequency correlation')
        tic
        rng(rng_seed) %the same null on a re-run
        spn_rho = nan(nmice, tc_nf, null_iter); % [animals x tc_f x iterations] Spearman of the fake trials
        spn_p = nan(nmice, tc_nf); % [animals x tc_f] one-sided p of the real rho vs its own null
        for m = spuse
            ntr = ntrials_pool(m);
            u1 = grp_units{m}(1); %the animal's channels are the same in both its units

            %each area: the spectra of every stim-free window (wst), then each fake onset's change and baseline
            numA = cell(1,2); %{V1, S1} [(freqs*channels) x (trials*fake onsets)] uV^2/Hz, mean of the post windows minus the baseline, column = trial + (onset-1)*trials
            baseA = cell(1,2); %{V1, S1} the same shape, median of the baseline windows
            nchA = zeros(1,2);
            for ar = 1:2
                % if ar == 1 %commented out: one area of one recording at once; pooled, each channel's trials are stacked below instead (no pooled copy of the whole area)
                %     X = lfp_raw{m}; % [trials x t_lfp x kept V1 channels] uV, single
                % else
                %     X = lfp_s1{m}(:,:,s1_use{m}); % [trials x t_lfp x picked S1 channels] uV, single
                % end
                % nch = size(X,3);
                if ar == 1
                    nch = numel(chanlist{u1}); %every kept V1 channel
                else
                    nch = nnz(s1_use{u1}); %the picked S1 channels
                end
                PL = zeros(tc_nf,nch,ntr,nw,'single'); % [freqs x channels x trials x windows] uV^2/Hz
                for ch = 1:nch
                    %this channel's pooled trials, unit after unit (grp_src order)
                    X = [];
                    for u = grp_units{m}
                        if ar == 1
                            X = cat(1, X, lfp_raw{u}(:,:,ch)); % [pooled trials x t_lfp] uV, single
                        else
                            s1c = find(s1_use{u}); %columns of lfp_s1 on the picked shanks
                            X = cat(1, X, lfp_s1{u}(:,:,s1c(ch)));
                        end
                    end
                    for iw = 1:nw
                        Y0 = double(X(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms))'; % [window samples x trials]
                        Y0 = Y0 - mean(Y0,1); %each trial's own mean out
                        P = zeros(tc_nfft/2+1, ntr);
                        for j = 1:tc_ntap
                            Y = fft(Y0 .* tc_tapers(:,j), tc_nfft);
                            P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                        end
                        P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz (same as the time course)
                        P(2:end-1,:) = 2*P(2:end-1,:);
                        PL(:,ch,:,iw) = reshape(P(tc_fkeep,:), tc_nf, 1, ntr);
                    end
                end
                B = zeros(tc_nf,nch,ntr,nt0,'single'); %each fake onset's baseline
                N = zeros(tc_nf,nch,ntr,nt0,'single'); %and its post windows minus that baseline
                for v = 1:nt0
                    B(:,:,:,v) = median(PL(:,:,:,bidx(v,:)),4);
                    N(:,:,:,v) = mean(PL(:,:,:,pidx(v,:)),4) - B(:,:,:,v);
                end
                baseA{ar} = reshape(B, tc_nf*nch, ntr*nt0);
                numA{ar} = reshape(N, tc_nf*nch, ntr*nt0);
                nchA(ar) = nch;
            end
            clear X PL B N P Y Y0

            %the draws: each trial a random fake onset (the same for S1 and V1), the real steps, Spearman per frequency
            for it = 1:null_iter
                pick = randi(nt0, ntr, 1); %each trial's fake onset
                cols = (1:ntr)' + (pick-1)*ntr; %its column in numA / baseA
                rnk = cell(1,2); %{V1, S1} [trials x freqs] ranks of the % change
                for ar = 1:2
                    pct = 100 * numA{ar}(:,cols) ./ median(baseA{ar}(:,cols),2); % [(freqs*channels) x trials] % change, as tc_trdlin
                    spec = reshape(median(reshape(pct, tc_nf, nchA(ar), ntr),2), tc_nf, ntr); % [freqs x trials] median over channels
                    rnk{ar} = tiedrank(double(spec')); %ranks of the trials, per frequency (column)
                end
                r1 = rnk{1} - mean(rnk{1},1);
                r2 = rnk{2} - mean(rnk{2},1);
                spn_rho(m,:,it) = sum(r1.*r2,1) ./ sqrt(sum(r1.^2,1) .* sum(r2.^2,1)); %Pearson of the ranks = Spearman
            end
            spn_p(m,:) = (1 + sum(spn_rho(m,:,:) >= sp_rhoall(m,:), 3)) / (null_iter + 1);
            spn_p(m, isnan(sp_rhoall(m,:))) = NaN; %no real rho, no p
        end
        clear numA baseA pct spec rnk r1 r2

        %across animals, draw by draw: the real mean Fisher z vs each draw's mean Fisher z over the same animals
        spn_obs = mean(spz, 1, 'omitnan')'; % [tc_f x 1] z, the real mean
        spn_popnull = reshape(mean(atanh(min(max(spn_rho(spuse,:,:), -0.999, 'includenan'), 0.999, 'includenan')), 1, 'omitnan'), tc_nf, null_iter); % [tc_f x iterations] z
        spn_mid = median(spn_popnull, 2); % [tc_f x 1] z, the null median
        spn_ppop = (1 + sum(spn_popnull >= spn_obs, 2)) / (null_iter + 1); % [tc_f x 1] one-sided, uncorrected
        spn_thr = prctile(max(spn_popnull - spn_mid, [], 1), 100*(1 - null_alpha)); %z above the null median, corrected over frequencies (max statistic)
        spn_sig = spn_obs - spn_mid > spn_thr; % [tc_f x 1] real rho above the null, corrected
        elapsed_time = toc;
        fprintf('S1 vs V1 null execution time: %.2f seconds\n', elapsed_time);
    end
end


%% Data Visualization: S1 vs V1 per-frequency trial correlation (pooled trials per animal)

%figure 1, rho vs frequency: each animal thin, the mean over animals bold, on top of the stim-free null of that mean
%(grey: median and 2.5-97.5 percentile band); red marks = frequencies above the null, corrected over frequencies
%figure 2, one panel per animal (slider, or the left / right arrow keys): its real rho vs its own stim-free null
%(only needs the section above)
if do_s1 == 1
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
    else
        anicols = repmat([0.5 0.5 0.5],nmice,1);
    end
    nullcol = [0.85 0.85 0.85]; %the null band
    sigcol = [0.85 0.1 0.1]; %the significance marks

    %--- figure 1: across animals ---
    spfig = figure();
    hold on
    if sp_hasnull == true
        snlo = tanh(prctile(spn_popnull,2.5,2)); %z back to rho
        snhi = tanh(prctile(spn_popnull,97.5,2));
        patch([tc_f; flipud(tc_f)], [snlo; flipud(snhi)], nullcol, 'EdgeColor','none', ...
            'DisplayName',"null 95% (stim-free, " + null_iter + " draws)")
        plot(tc_f, tanh(spn_mid), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
    end
    for m = 1:nmice
        if all(isnan(sp_rhoall(m,:))) == false
            plot(tc_f, sp_rhoall(m,:), '-', 'Color',anicols(m,:), 'LineWidth',0.75, 'DisplayName',mice(m))
        end
    end
    plot(tc_f, sp_meanrho, 'k-', 'LineWidth',2.5, 'DisplayName','mean (Fisher z)')
    % sigf = sp_pholm < 0.05; (the t-test vs 0 is replaced by the stim-free null)
    % plot(tc_f(sigf), 0.95*ones(nnz(sigf),1), 'k*', 'DisplayName','Holm p < 0.05')
    if sp_hasnull == true
        plot(tc_f(spn_sig), -0.95*ones(nnz(spn_sig),1), 's', 'Color',sigcol, 'MarkerFaceColor',sigcol, ...
            'MarkerSize',6, 'DisplayName',"above the null (corrected, alpha = " + null_alpha + ")")
    end
    yline(0, 'k', 'HandleVisibility','off')
    hold off
    xlim([tc_f(1) tc_f(end)])
    ylim([-1 1])
    xlabel('Hz')
    ylabel('Spearman rho, S1 vs V1 across trials')
    legend('Location','eastoutside', 'Interpreter','none')
    if sp_hasnull == true
        sptest = ["null = the same steps on stim-free fake trials (one random fake onset per trial, the same for S1 and V1)", ...
            null_iter + " draws; one-sided (stim > stim-free), max-statistic corrected over frequencies"];
    else
        sptest = "no stim-free null (do_null = 0): descriptive only, S1 and V1 also co-vary without a stimulus";
    end
    title(["S1 vs V1 per frequency: " + null_post_ms(1) + "-" + null_post_ms(2) + " ms % change of each trial, " + max(sp_n) + " animals, mean via Fisher z", ...
        sptest], 'FontSize',9)
    drawnow

    %--- figure 2: each animal vs its own null ---
    if sp_hasnull == true
        spnfig = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
        set(spnfig, 'Position', get(0, 'Screensize'));
        for a = 1:numel(spuse)
            m = spuse(a);
            rn = reshape(spn_rho(m,:,:), tc_nf, null_iter); % [tc_f x iterations] this animal's null rho
            pan = uipanel(spnfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
                'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
            ax = axes(pan);
            hold(ax,'on')
            patch(ax, [tc_f; flipud(tc_f)], [prctile(rn,2.5,2); flipud(prctile(rn,97.5,2))], nullcol, 'EdgeColor','none', ...
                'DisplayName','null 95%')
            plot(ax, tc_f, median(rn,2), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
            plot(ax, tc_f, sp_rhoall(m,:), 'k-', 'LineWidth',2, 'DisplayName','real trials')
            sigan = spn_p(m,:)' < 0.05;
            plot(ax, tc_f(sigan), -0.95*ones(nnz(sigan),1), 's', 'Color',sigcol, 'MarkerFaceColor',sigcol, ...
                'MarkerSize',5, 'DisplayName','p < 0.05 (one-sided, uncorrected)')
            yline(ax, 0, 'k', 'HandleVisibility','off')
            hold(ax,'off')
            xlim(ax, [tc_f(1) tc_f(end)])
            ylim(ax, [-1 1])
            xlabel(ax, 'Hz')
            ylabel(ax, 'Spearman rho, S1 vs V1 across trials')
            legend(ax, 'Location','eastoutside')
            title(ax, {char(mice(m) + ": " + ntrials_pool(m) + " trials (both conditions), real rho vs its stim-free null"), ...
                char(null_iter + " draws, each trial one of " + nt0 + " fake onsets (the same for S1 and V1)")}, ...
                'Interpreter','none', 'FontSize',9)
        end

        %the slider (finds the panels by their Tag, so it still works in the saved figure)
        npan = numel(spuse);
        if npan > 1
            uicontrol(spnfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
                'String','animal:', 'HorizontalAlignment','right')
            uicontrol(spnfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
                'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
                'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
                num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
        end
        drawnow
    end

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(spfig,[save_directory '\Figures_StochResMulti\S1V1_perfreq_corr_pooled'],'compact')
        if sp_hasnull == true
            savefig(spnfig,[save_directory '\Figures_StochResMulti\S1V1_perfreq_corr_null_peranimal_pooled'],'compact')
        end
    end

    %the per-frequency part of the report
    report_sp = strings(0,1);
    report_sp(end+1) = "S1 vs V1 per-frequency trial correlation (" + null_post_ms(1) + "-" + null_post_ms(2) + " ms % change, Spearman, mean via Fisher z):";
    % if any(sigf) (the t-test vs 0 is replaced by the stim-free null)
    %     report_sp(end+1) = "   Holm p < 0.05 at " + strjoin(compose("%.1f Hz (rho %.2f)", [tc_f(sigf) sp_meanrho(sigf)]), ", ");
    % else
    %     report_sp(end+1) = "   no frequency with Holm p < 0.05";
    % end
    if sp_hasnull == true
        report_sp(end+1) = "   vs the stim-free null: " + null_iter + " draws, " + nt0 + " fake onsets per trial, " + ...
            "one-sided, max-statistic corrected over frequencies";
        if any(spn_sig)
            report_sp(end+1) = "   above the null at " + strjoin(compose("%.1f Hz (rho %.2f, null %.2f)", ...
                [tc_f(spn_sig) tanh(spn_obs(spn_sig)) tanh(spn_mid(spn_sig))]), ", ");
        else
            report_sp(end+1) = "   no frequency above the null (corrected)";
        end
        for m = spuse
            report_sp(end+1) = "   " + mice(m) + ": " + nnz(spn_p(m,:) < 0.05) + " of " + tc_nf + ...
                " frequencies with p < 0.05 vs its own null (uncorrected)"; %#ok<SAGROW>
        end
    else
        report_sp(end+1) = "   no stim-free null (do_null = 0): descriptive only, S1 and V1 also co-vary without a stimulus";
    end
    disp(join(report_sp, newline))
end


%% Data Extraction: S1 MUA (the peak whisker shank, same trials as V1, pooled per animal)

%the spiking file of each picked LFP file (same recording: 0/1 threshold crossing onsets, 30 kHz), only the top
%mua_ntop kept channels (all of them if fewer) of ONE S1 shank: the one with the highest
%ProbeInfo.ShankLabels{2}.(mua_s1_label) score (the peak whisker shank, not the by-eye pick), and the trials V1 kept
%(read back from trinfo, so S1 MUA and V1 LFP are paired trial by trial), the same time stretch as lfp_s1 (t_lfp), as
%spikes per 1 ms. Files go in the same order as the V1 loading, so the file numbers match trinfo. matfile reads evenly
%spaced ranges only, and the file is stored in little pieces of all trials x all channels x a few samples, so those
%channels are read at once, mua_blk_ms of time at a time (as NNx_StochRes_MUA_singleanimal.m), and only the good
%trials + those channels are kept. Loaded per unit (animal x condition), then each animal's units stacked in the
%grp_units order, so the trials line up with grp_peak and pool_trdlin (copied from
%NNx_StochRes_WhiskerOnlyEffects_multianimal.m, where an animal is one recording)
if do_s1mua == 1
    if exist('chanlist_s1','var') == false || exist('grp_units','var') == false
        error('The S1 MUA needs the S1 channels and the S1-peak groups: run the S1 loading (do_s1 = 1) and group sections first')
    end

    %each animal's peak whisker shank on the S1 probe (probe 2) and its top mua_ntop kept channels. No score = animal left out
    mua_s1shank = nan(nmice,1); %ProbeMaps column of the peak whisker shank
    mua_s1ch = cell(1,nmice); %{animals} [channels x 1] raw IDs of its top mua_ntop kept channels, top to bottom
    for m = 1:nmice
        if isempty(grp_units{m})
            continue
        end
        u1 = grp_units{m}(1); %(the S1 channels are the same in both units of an animal)
        pinfo = load(fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat"),'ProbeInfo');
        pinfo = pinfo.ProbeInfo;
        if isfield(pinfo,'ShankLabels') == false || numel(pinfo.ShankLabels) < 2 || isstruct(pinfo.ShankLabels{2}) == false ...
                || isfield(pinfo.ShankLabels{2}, mua_s1_label) == false || all(isnan(pinfo.ShankLabels{2}.(mua_s1_label)))
            run_notes(end+1) = mice(m) + ": no ShankLabels{2}." + mua_s1_label + " on the S1 probe, left out of the S1 MUA"; %#ok<SAGROW>
            continue
        end
        [~,mua_s1shank(m)] = max(pinfo.ShankLabels{2}.(mua_s1_label)); %shank with the highest score (NaN shanks skipped)
        onshank = find(chshank_s1{u1} == mua_s1shank(m)); %its kept channels (places in chanlist_s1)
        [~,o] = sort(chrow_s1{u1}(onshank)); %top to bottom
        onshank = onshank(o);
        if isempty(mua_ntop) == false
            onshank = onshank(1:min(mua_ntop, numel(onshank))); %only the top mua_ntop (all of them if the shank has fewer)
        end
        mua_s1ch{m} = chanlist_s1{u1}(onshank);
        if isempty(mua_s1ch{m})
            run_notes(end+1) = mice(m) + ": S1 peak " + mua_s1_label + " shank " + mua_s1shank(m) + " has no kept channels, left out of the S1 MUA"; %#ok<SAGROW>
        elseif isempty(mua_ntop) == false && numel(mua_s1ch{m}) < mua_ntop
            run_notes(end+1) = mice(m) + ": S1 peak " + mua_s1_label + " shank " + mua_s1shank(m) + " has only " + ...
                numel(mua_s1ch{m}) + " kept channels, all used"; %#ok<SAGROW>
        end
    end
    clear pinfo

    mua_fs = 30000; %Hz, MUA sampling rate
    perms_mua = mua_fs/fs; %MUA samples per 1 ms bin (30)
    nms = numel(t_lfp);
    muasamp = stim_onset_30k + (t_lfp(1)*perms_mua : (t_lfp(end)+1)*perms_mua - 1); %samples of stim_spike_stimchunks covering t_lfp, 30 per ms

    mua_s1u = cell(1,nunit); %{units} [trials x t_lfp x peak whisker shank channels] uint8 spikes per 1 ms, same trials as lfp_raw / lfp_s1
    filenum_mua = zeros(nunit,1); %files loaded so far per unit
    tic
    for con = 1:ncond
        for file = 1:numel(superCondis_dir{con})
            m = condiFileMice{con}(file);
            u = (m-1)*ncond + con; %this file's unit
            filenum_mua(u) = filenum_mua(u) + 1;
            trs = trinfo{u}(trinfo{u}(:,1) == filenum_mua(u), 2); %the trials V1 kept from this file (tr_keep values)
            chs = mua_s1ch{m}; %raw IDs of the peak whisker shank's top channels
            if isempty(trs) || isempty(chs) || ismember(u, grp_units{m}) == false
                continue
            end
            [~,fname] = fileparts(superCondis_dir{con}{file});
            disp(['S1 MUA: Loading ' fname])
            spkfile = strrep(strrep(superCondis_dir{con}{file},'\LFP\','\Spiking\'),'-LFP.mat','-spiking_results.mat');
            if isfile(spkfile) == false
                error([fname ': no spiking file (' spkfile ')'])
            end

            %the spiking file has to hold the same trials as the LFP file (trs are tr_keep values of both)
            sdat = matfile(spkfile); %-v7.3 file, read only the parts we need
            sk = sdat.tr_keep; %matfile can't index with (:), so read them out first
            sr = sdat.tr_remove;
            lk = load(superCondis_dir{con}{file},'tr_keep','tr_remove');
            if isequal(sk(:), lk.tr_keep(:)) == false || isequal(sr(:), lk.tr_remove(:)) == false
                error([fname ': tr_keep / tr_remove in the spiking file differ from the LFP file'])
            end
            szspk = size(sdat,'stim_spike_stimchunks'); % [trials samples channels] without loading it
            if muasamp(1) < 1 || muasamp(end) > szspk(2)
                error([fname ': t_lfp runs off the end of the spiking trials (' num2str(szspk(2)) ' samples)'])
            end

            %read the block of trials + channels spanning the good ones, mua_blk_ms at a time, and count the spikes per ms
            ntr = numel(trs);
            nch = numel(chs);
            tr_rng = min(trs):max(trs);
            ch_rng = min(chs):max(chs);
            counts = zeros(ntr, nms, nch, 'uint8'); % [good trials x t_lfp x shank channels] spikes per ms, uint8 (an 8th of double, so whole trials fit)
            for b1 = 1:mua_blk_ms:nms
                msb = b1:min(b1+mua_blk_ms-1, nms); %ms of t_lfp in this read
                sidx = muasamp((msb(1)-1)*perms_mua+1 : msb(end)*perms_mua); %their MUA samples
                blk = sdat.stim_spike_stimchunks(tr_rng,sidx,ch_rng); % [trial block x samples x channel block] 0/1 spike onsets
                blk = blk(trs - tr_rng(1) + 1, :, chs - ch_rng(1) + 1); %just the good trials and the shank's kept channels
                counts(:,msb,:) = uint8(reshape(sum(reshape(blk,ntr,perms_mua,numel(msb),nch),2),ntr,numel(msb),nch)); %spikes per ms: group each ms's 30 samples, add them up
            end
            mua_s1u{u} = cat(1, mua_s1u{u}, counts); %pool the files of the same unit
            clear blk counts sdat lk
        end
    end
    elapsed_time = toc;
    fprintf('S1 MUA loading execution time: %.2f seconds\n', elapsed_time);

    %each animal's units stacked (grp_units order = grp_src order); the trial counts should match V1's exactly
    mua_s1 = cell(1,nmice); %{animals} [pooled trials x t_lfp x peak whisker shank channels] uint8 spikes per 1 ms
    for m = 1:nmice
        if isempty(mua_s1ch{m})
            continue
        end
        for u = grp_units{m}
            mua_s1{m} = cat(1, mua_s1{m}, mua_s1u{u});
        end
        if size(mua_s1{m},1) ~= ntrials_pool(m)
            run_notes(end+1) = mice(m) + ": S1 MUA has " + size(mua_s1{m},1) + " trials, V1 " + ntrials_pool(m) + " (should be the same), left out"; %#ok<SAGROW>
        end
    end
    clear mua_s1u
end


%% Data Analysis: S1 MUA rate + rate spectrum vs V1 per frequency (vs the stim-free null, pooled trials per animal)

%the per-frequency trial correlation of the S1 LFP section, with S1 = its MUA. Per channel of the S1 peak whisker shank, each trial: the
%rate (spikes/s over the post windows' stretch, mua_rate_ms; = null_post_ms when the tc windows tile it) and the
%spectrum of that rate (spikes per ms x 1000 = spikes/s, each window's own mean out, the time course multitaper on each
%tc_post window, mean over them; (spikes/s)^2/Hz). No pre-stim baseline and no % change: S1 spiking can be 0 without a
%stimulus. Median over those channels (the top mua_ntop of the shank). Then per frequency, Spearman across the trials of each animal against the
%V1 % change (v1rk_spec): the rate spectrum at that frequency, and the rate itself (one value per trial against V1 at
%every frequency: what "more S1 spikes" alone gives, since a spike train's spectrum floor grows with its rate). Across
%animals mean Fisher z.
%Null as the S1 LFP one: fake trials from the stim-free parts of the same trials (the power null's fake onsets), each
%trial one random fake onset, the SAME one for S1 and V1, then exactly the real steps (V1: % change from its own fake
%baseline; S1: its fake post windows, no baseline), null_iter times. Per animal: one-sided p. Across animals, draw by
%draw: the mean Fisher z of the real rho vs each draw's, corrected over the frequencies with the max statistic.
%rng(rng_seed) + the same draw loop as the S1 LFP null, so with the same animals the draws pick the same fake onsets
if do_s1mua == 1
    if exist('mua_s1','var') == false
        error('The S1 MUA per-frequency correlation needs mua_s1: run the S1 MUA loading section first')
    end
    if exist('v1rk_spec','var') == false
        error('The S1 MUA per-frequency correlation needs v1rk_spec: run the V1 trial ranking section first')
    end
    disp('S1 MUA vs V1: per-frequency trial correlation (pooled trials per animal)')
    tic

    %the post windows (time course grid, as the V1 side) and the stretch they cover, for the rate
    muapost = find(tc_post); %windows of tc_starts
    mua_rate_ms = [tc_starts(muapost(1)) tc_starts(muapost(end)) + tc_win_ms]; %ms
    rateidx = t_lfp >= mua_rate_ms(1) & t_lfp < mua_rate_ms(2);
    mua_names = ["S1 MUA rate spectrum", "S1 MUA rate"]; %the two S1 measures (3rd dim of mua_rho)
    nmm = numel(mua_names);

    s1mua_rate = cell(1,nmice); %{animals} [trials x 1] spikes/s, median over the peak whisker shank's top channels
    s1mua_spec = cell(1,nmice); %{animals} [tc_f x trials] (spikes/s)^2/Hz, mean over the post windows, median over those channels
    mua_rho = nan(nmice, tc_nf, nmm); % [animals x tc_f x measures] Spearman S1 vs V1 across trials
    mua_ratemed = nan(nmice,1); %median S1 rate over the trials, spikes/s (report)
    mua_zero = nan(nmice,1); %share of trials with a median S1 rate of 0 (ties in the Spearman, report)
    for m = 1:nmice
        if isempty(mua_s1{m}) || isempty(v1rk_spec{m}) || size(mua_s1{m},1) ~= ntrials_pool(m)
            continue
        end
        ntr = ntrials_pool(m);
        nch = size(mua_s1{m},3);

        %the rate: spikes in the post stretch / its length, median over the channels
        chrate = reshape(sum(mua_s1{m}(:,rateidx,:),2,'double'), ntr, nch) / (diff(mua_rate_ms)/1000); % [trials x channels] spikes/s
        s1mua_rate{m} = median(chrate,2);
        mua_ratemed(m) = median(s1mua_rate{m});
        mua_zero(m) = mean(s1mua_rate{m} == 0);

        %the rate spectrum: the time course multitaper on each post window, mean over the windows, median over the channels
        chspec = zeros(tc_nf, nch, ntr); % [tc_f x channels x trials] (spikes/s)^2/Hz
        for ch = 1:nch
            for iw = muapost
                Y0 = 1000 * double(mua_s1{m}(:, t_lfp >= tc_starts(iw) & t_lfp < tc_starts(iw) + tc_win_ms, ch))'; % [window samples x trials] spikes/s
                Y0 = Y0 - mean(Y0,1); %each trial's own mean out (the rate is the other measure)
                P = zeros(tc_nfft/2+1, ntr);
                for j = 1:tc_ntap
                    Y = fft(Y0 .* tc_tapers(:,j), tc_nfft);
                    P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                end
                P = P / tc_ntap / fs; %one-sided power spectral density, (spikes/s)^2/Hz (same steps as the LFP)
                P(2:end-1,:) = 2*P(2:end-1,:);
                chspec(:,ch,:) = chspec(:,ch,:) + reshape(P(tc_fkeep,:), tc_nf, 1, ntr) / numel(muapost); %mean over the post windows
            end
        end
        s1mua_spec{m} = reshape(median(chspec,2), tc_nf, ntr);

        %per frequency, S1 vs V1 across trials (Spearman): the rate spectrum at that frequency, and the rate
        for fi = 1:tc_nf
            mua_rho(m,fi,1) = corr(s1mua_spec{m}(fi,:)', v1rk_spec{m}(fi,:)', 'type','Spearman');
            mua_rho(m,fi,2) = corr(s1mua_rate{m}, v1rk_spec{m}(fi,:)', 'type','Spearman');
        end
    end
    clear chrate chspec P Y Y0

    %across animals, per frequency: mean Fisher z (back to rho)
    muaz = atanh(min(max(mua_rho, -0.999, 'includenan'), 0.999, 'includenan')); %Fisher z (clipped so rho = +-1 stays finite; 'includenan' keeps an animal without data NaN)
    mua_n = reshape(sum(isnan(muaz) == false, 1), tc_nf, nmm); % [tc_f x measures] animals
    mua_meanrho = reshape(tanh(mean(muaz, 1, 'omitnan')), tc_nf, nmm); % [tc_f x measures]
    muause = find(all(isnan(mua_rho(:,:,1)),2) == false)'; %animals with a real rho

    %the stim-free null (needs do_null = 1: the whole trial loaded + the power null's fake onsets)
    mua_hasnull = do_null == 1 && isempty(muause) == false;
    if mua_hasnull == true
        if exist('bidx','var') == false
            error('The S1 MUA null needs the fake onsets of the power null: run the stim-free null section (do_null = 1, do_tc = 1) first')
        end
        disp('S1 MUA vs V1: stim-free null of the per-frequency correlation')
        rng(rng_seed) %the same null on a re-run
        muan_rho = nan(nmice, tc_nf, nmm, null_iter); % [animals x tc_f x measures x iterations] Spearman of the fake trials
        muan_p = nan(nmice, tc_nf, nmm); % [animals x tc_f x measures] one-sided p of the real rho vs its own null
        for m = muause
            ntr = ntrials_pool(m);

            %V1: the spectra of every stim-free window (wst), then each fake onset's change and baseline (as the S1 LFP null)
            % nchv = size(lfp_raw{m},3); %commented out: lfp_raw is per unit here, each channel's trials are stacked below
            nchv = numel(chanlist{grp_units{m}(1)}); %every kept V1 channel
            PL = zeros(tc_nf,nchv,ntr,nw,'single'); % [freqs x channels x trials x windows] uV^2/Hz
            for ch = 1:nchv
                %this channel's pooled trials, unit after unit (grp_src order)
                X = [];
                for u = grp_units{m}
                    X = cat(1, X, lfp_raw{u}(:,:,ch)); % [pooled trials x t_lfp] uV, single
                end
                for iw = 1:nw
                    Y0 = double(X(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms))'; % [window samples x trials] uV
                    Y0 = Y0 - mean(Y0,1); %each trial's own mean out
                    P = zeros(tc_nfft/2+1, ntr);
                    for j = 1:tc_ntap
                        Y = fft(Y0 .* tc_tapers(:,j), tc_nfft);
                        P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                    end
                    P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz
                    P(2:end-1,:) = 2*P(2:end-1,:);
                    PL(:,ch,:,iw) = reshape(P(tc_fkeep,:), tc_nf, 1, ntr);
                end
            end
            B = zeros(tc_nf,nchv,ntr,nt0,'single'); %each fake onset's baseline
            N = zeros(tc_nf,nchv,ntr,nt0,'single'); %and its post windows minus that baseline
            for v = 1:nt0
                B(:,:,:,v) = median(PL(:,:,:,bidx(v,:)),4);
                N(:,:,:,v) = mean(PL(:,:,:,pidx(v,:)),4) - B(:,:,:,v);
            end
            v1base = reshape(B, tc_nf*nchv, ntr*nt0); % [(freqs*channels) x (trials*fake onsets)], column = trial + (onset-1)*trials
            v1num = reshape(N, tc_nf*nchv, ntr*nt0);
            clear B N

            %S1 MUA: the rate spectra of every stim-free window, each fake onset's mean over its post windows, and its rate
            %over the post stretch shifted the same way (no baseline)
            nchs = size(mua_s1{m},3);
            PL = zeros(tc_nf,nchs,ntr,nw,'single'); % [freqs x channels x trials x windows] (spikes/s)^2/Hz
            for ch = 1:nchs
                for iw = 1:nw
                    Y0 = 1000 * double(mua_s1{m}(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms, ch))'; % [window samples x trials] spikes/s
                    Y0 = Y0 - mean(Y0,1);
                    P = zeros(tc_nfft/2+1, ntr);
                    for j = 1:tc_ntap
                        Y = fft(Y0 .* tc_tapers(:,j), tc_nfft);
                        P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                    end
                    P = P / tc_ntap / fs;
                    P(2:end-1,:) = 2*P(2:end-1,:);
                    PL(:,ch,:,iw) = reshape(P(tc_fkeep,:), tc_nf, 1, ntr);
                end
            end
            S = zeros(tc_nf,nchs,ntr,nt0,'single'); %each fake onset's post spectrum
            R = zeros(nchs,ntr,nt0,'single'); %and its rate, spikes/s
            for v = 1:nt0
                S(:,:,:,v) = mean(PL(:,:,:,pidx(v,:)),4);
                fakeidx = t_lfp >= mua_rate_ms(1) + t0s(v) & t_lfp < mua_rate_ms(2) + t0s(v); %the post stretch at this fake onset
                R(:,:,v) = reshape(sum(mua_s1{m}(:,fakeidx,:),2,'double'), ntr, nchs)' / (diff(mua_rate_ms)/1000);
            end
            s1spec = reshape(S, tc_nf*nchs, ntr*nt0); %same columns as v1num
            s1rate = reshape(R, nchs, ntr*nt0);
            clear X PL S R P Y Y0

            %the draws: each trial a random fake onset (the same for S1 and V1), the real steps, Spearman per frequency
            for it = 1:null_iter
                pick = randi(nt0, ntr, 1); %each trial's fake onset
                cols = (1:ntr)' + (pick-1)*ntr; %its column in v1num / s1spec / s1rate

                %V1: % change as tc_trdlin, median over channels, ranks of the trials per frequency
                pct = 100 * v1num(:,cols) ./ median(v1base(:,cols),2); % [(freqs*channels) x trials]
                spec = reshape(median(reshape(pct, tc_nf, nchv, ntr),2), tc_nf, ntr); % [freqs x trials]
                rv = tiedrank(double(spec')); % [trials x freqs]
                rv = rv - mean(rv,1);

                %S1: the rate spectrum and the rate, median over channels, ranks of the trials
                spec = reshape(median(reshape(s1spec(:,cols), tc_nf, nchs, ntr),2), tc_nf, ntr);
                rs = tiedrank(double(spec'));
                rs = rs - mean(rs,1);
                rr = tiedrank(double(median(s1rate(:,cols),1)')); % [trials x 1]
                rr = rr - mean(rr);

                %Pearson of the ranks = Spearman (a constant S1, e.g. no spikes at all, gives NaN like corr)
                muan_rho(m,:,1,it) = sum(rs.*rv,1) ./ sqrt(sum(rs.^2,1) .* sum(rv.^2,1));
                muan_rho(m,:,2,it) = sum(rr.*rv,1) ./ sqrt(sum(rr.^2) .* sum(rv.^2,1));
            end
            ndraw = sum(isnan(muan_rho(m,:,:,:)) == false, 4); % [1 x tc_f x measures] draws with a rho
            pm = (1 + sum(muan_rho(m,:,:,:) >= mua_rho(m,:,:), 4)) ./ (ndraw + 1); %one-sided
            pm(isnan(mua_rho(m,:,:))) = NaN; %no real rho, no p
            muan_p(m,:,:) = pm;
        end
        clear v1num v1base s1spec s1rate pct spec rv rs rr

        %across animals, draw by draw: the real mean Fisher z vs each draw's mean Fisher z over the same animals
        muan_obs = reshape(mean(muaz, 1, 'omitnan'), tc_nf, nmm); % [tc_f x measures] z, the real mean
        muan_popnull = reshape(mean(atanh(min(max(muan_rho(muause,:,:,:), -0.999, 'includenan'), 0.999, 'includenan')), 1, 'omitnan'), ...
            tc_nf, nmm, null_iter); % [tc_f x measures x iterations] z
        muan_mid = median(muan_popnull, 3, 'omitnan'); % [tc_f x measures] z, the null median
        muan_ppop = (1 + sum(muan_popnull >= muan_obs, 3)) ./ (1 + sum(isnan(muan_popnull) == false, 3)); % [tc_f x measures] one-sided, uncorrected
        muan_thr = nan(1,nmm); %z above the null median, corrected over frequencies (max statistic)
        muan_sig = false(tc_nf,nmm); % [tc_f x measures] real rho above the null, corrected
        for k = 1:nmm
            muan_thr(k) = prctile(max(reshape(muan_popnull(:,k,:), tc_nf, null_iter) - muan_mid(:,k), [], 1), 100*(1 - null_alpha));
            muan_sig(:,k) = muan_obs(:,k) - muan_mid(:,k) > muan_thr(k);
        end
    end
    elapsed_time = toc;
    fprintf('S1 MUA vs V1 execution time: %.2f seconds\n', elapsed_time);
end


%% Data Visualization: S1 MUA vs V1 per frequency (pooled trials per animal)

%figure 1, rho vs frequency, top: the S1 MUA rate spectrum, bottom: the S1 MUA rate (one value per trial, against V1
%at each frequency). Each animal thin, the mean over animals bold, on top of the stim-free null of that mean (grey:
%median and 2.5-97.5 percentile band); red marks = frequencies above the null, corrected over frequencies
%figure 2, one panel per animal (slider, or the left / right arrow keys): its real rho vs its own stim-free null, the
%same two rows (only needs the section above)
if do_s1mua == 1
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
    else
        anicols = repmat([0.5 0.5 0.5],nmice,1);
    end
    nullcol = [0.85 0.85 0.85]; %the null band
    sigcol = [0.85 0.1 0.1]; %the significance marks
    if mua_hasnull == true
        muatest = "null = the same steps on stim-free fake trials (one random fake onset per trial, the same for S1 and V1), " + ...
            null_iter + " draws; one-sided (stim > stim-free), max-statistic corrected over frequencies";
    else
        muatest = "no stim-free null (do_null = 0): descriptive only, S1 and V1 also co-vary without a stimulus";
    end

    %--- figure 1: across animals ---
    muafig = figure();
    set(muafig, 'Position', get(0, 'Screensize'));
    for k = 1:nmm
        subplot(nmm,1,k)
        hold on
        if mua_hasnull == true
            pn = reshape(muan_popnull(:,k,:), tc_nf, null_iter); % [tc_f x iterations] z
            patch([tc_f; flipud(tc_f)], tanh([prctile(pn,2.5,2); flipud(prctile(pn,97.5,2))]), nullcol, 'EdgeColor','none', ...
                'DisplayName',"null 95% (stim-free, " + null_iter + " draws)")
            plot(tc_f, tanh(muan_mid(:,k)), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
        end
        for m = 1:nmice
            if all(isnan(mua_rho(m,:,k))) == false
                plot(tc_f, mua_rho(m,:,k), '-', 'Color',anicols(m,:), 'LineWidth',0.75, 'DisplayName',mice(m))
            end
        end
        plot(tc_f, mua_meanrho(:,k), 'k-', 'LineWidth',2.5, 'DisplayName','mean (Fisher z)')
        if mua_hasnull == true
            plot(tc_f(muan_sig(:,k)), -0.95*ones(nnz(muan_sig(:,k)),1), 's', 'Color',sigcol, 'MarkerFaceColor',sigcol, ...
                'MarkerSize',6, 'DisplayName',"above the null (corrected, alpha = " + null_alpha + ")")
        end
        yline(0, 'k', 'HandleVisibility','off')
        hold off
        xlim([tc_f(1) tc_f(end)])
        ylim([-1 1])
        xlabel('Hz')
        ylabel('Spearman rho across trials')
        legend('Location','eastoutside', 'Interpreter','none')
        title(mua_names(k) + " (" + mua_rate_ms(1) + "-" + mua_rate_ms(2) + " ms, no baseline) vs V1 " + ...
            null_post_ms(1) + "-" + null_post_ms(2) + " ms % change, " + max(mua_n(:,k)) + " animals, mean via Fisher z", 'FontSize',9)
    end
    sgtitle(muatest, 'FontSize',9)
    drawnow

    %--- figure 2: each animal vs its own null ---
    if mua_hasnull == true
        muanfig = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
        set(muanfig, 'Position', get(0, 'Screensize'));
        for a = 1:numel(muause)
            m = muause(a);
            pan = uipanel(muanfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
                'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
            for k = 1:nmm
                rn = reshape(muan_rho(m,:,k,:), tc_nf, null_iter); % [tc_f x iterations] this animal's null rho
                ax = subplot(nmm,1,k, 'Parent',pan);
                hold(ax,'on')
                patch(ax, [tc_f; flipud(tc_f)], [prctile(rn,2.5,2); flipud(prctile(rn,97.5,2))], nullcol, 'EdgeColor','none', ...
                    'DisplayName','null 95%')
                plot(ax, tc_f, median(rn,2,'omitnan'), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
                plot(ax, tc_f, mua_rho(m,:,k), 'k-', 'LineWidth',2, 'DisplayName','real trials')
                sigan = muan_p(m,:,k)' < 0.05;
                plot(ax, tc_f(sigan), -0.95*ones(nnz(sigan),1), 's', 'Color',sigcol, 'MarkerFaceColor',sigcol, ...
                    'MarkerSize',5, 'DisplayName','p < 0.05 (one-sided, uncorrected)')
                yline(ax, 0, 'k', 'HandleVisibility','off')
                hold(ax,'off')
                xlim(ax, [tc_f(1) tc_f(end)])
                ylim(ax, [-1 1])
                xlabel(ax, 'Hz')
                ylabel(ax, 'Spearman rho across trials')
                legend(ax, 'Location','eastoutside')
                title(ax, char(mua_names(k) + " vs V1 % change: real rho vs its stim-free null"), 'FontSize',9)
            end
            sgtitle(pan, mice(m) + ": " + ntrials_pool(m) + " trials (both conditions), S1 shank " + mua_s1shank(m) + " (peak " + mua_s1_label + ", ch " + strjoin(string(mua_s1ch{m}'), " ") + ", median rate " + ...
                compose("%.1f", mua_ratemed(m)) + " spikes/s), " + null_iter + " draws, each trial one of " + nt0 + ...
                " fake onsets (the same for S1 and V1)", 'Interpreter','none', 'FontSize',9)
        end

        %the slider (finds the panels by their Tag, so it still works in the saved figure)
        npan = numel(muause);
        if npan > 1
            uicontrol(muanfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
                'String','animal:', 'HorizontalAlignment','right')
            uicontrol(muanfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
                'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
                'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
                num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
        end
        drawnow
    end

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(muafig,[save_directory '\Figures_StochResMulti\S1muaV1_perfreq_corr_pooled'],'compact')
        if mua_hasnull == true
            savefig(muanfig,[save_directory '\Figures_StochResMulti\S1muaV1_perfreq_corr_null_peranimal_pooled'],'compact')
        end
    end

    %the S1 MUA part of the report: how much S1 spikes in the post stretch, and where S1 and V1 go together
    report_mua = strings(0,1);
    ntoptxt = "all kept"; %which channels of the shank
    if isempty(mua_ntop) == false
        ntoptxt = "top " + mua_ntop;
    end
    report_mua(end+1) = "S1 MUA vs V1 per-frequency trial correlation (S1: rate + rate spectrum, " + mua_rate_ms(1) + "-" + ...
        mua_rate_ms(2) + " ms, no baseline, median over the " + ntoptxt + " channels of the peak " + mua_s1_label + " shank; V1: " + null_post_ms(1) + "-" + null_post_ms(2) + ...
        " ms % change; Spearman, mean via Fisher z):";
    for m = 1:nmice
        if isnan(mua_ratemed(m)) == false
            report_mua(end+1) = "   " + mice(m) + ": S1 shank " + mua_s1shank(m) + ", channels " + strjoin(string(mua_s1ch{m}'), " ") + ...
                ", median S1 rate " + ...
                compose("%.1f", mua_ratemed(m)) + " spikes/s, " + compose("%.0f", 100*mua_zero(m)) + "% of trials at 0"; %#ok<SAGROW>
        end
    end
    if mua_hasnull == true
        report_mua(end+1) = "   vs the stim-free null: " + null_iter + " draws, " + nt0 + " fake onsets per trial, " + ...
            "one-sided, max-statistic corrected over frequencies";
        for k = 1:nmm
            if any(muan_sig(:,k))
                report_mua(end+1) = "   " + mua_names(k) + ": above the null at " + strjoin(compose("%.1f Hz (rho %.2f, null %.2f)", ...
                    [tc_f(muan_sig(:,k)) tanh(muan_obs(muan_sig(:,k),k)) tanh(muan_mid(muan_sig(:,k),k))]), ", "); %#ok<SAGROW>
            else
                report_mua(end+1) = "   " + mua_names(k) + ": no frequency above the null (corrected)"; %#ok<SAGROW>
            end
            for m = muause
                report_mua(end+1) = "      " + mice(m) + ": " + nnz(muan_p(m,:,k) < 0.05) + " of " + tc_nf + ...
                    " frequencies with p < 0.05 vs its own null (uncorrected)"; %#ok<SAGROW>
            end
        end
    else
        report_mua(end+1) = "   no stim-free null (do_null = 0): descriptive only, S1 and V1 also co-vary without a stimulus";
    end
    disp(join(report_mua, newline))
end


%% Data Analysis: S1 vs V1 coherence, phase lag and Granger (post vs each pair's own stim-free null, pooled trials per animal)
%{
%commented out for now: the S1 vs V1 coherence + Granger is set aside (not useful here). To bring it back, uncomment
%both its sections (the analysis and its figure) and set do_coh = 1 in Setup

%do S1 and V1 oscillate together after the whisker stimulus, and which way does it go? Every kept V1 channel x every S1
%signal (coh_s1_mode: the picked-shank channels, each picked shank's mean LFP, or one mean), on the LFP as stored (no
%ERP taken out: V1 has no whisker ERP), in the post segment (null_post_ms: one stretch per trial, each trial's own mean
%out), pooled over trials and tapers, only at the coh_bands frequencies. Multitaper with the time course's smoothing
%(tc_nw over tc_win_ms, +/- 4 Hz), so the number of tapers follows the segment length (2 x coh_nw - 1, rounded down:
%7 for 1000 ms, 3 for 600 ms; 3 in the 500 ms time course windows):
%  1) coherence = |Sxy|^2 / (Sxx Syy), and |imaginary coherency| = |Im Sxy| / sqrt(Sxx Syy): only the part of the
%     coupling with a time lag, so a zero-lag signal both probes share (a common reference) can't make it
%  2) phase lag per band (ms): how fast the S1 vs V1 phase grows with frequency, from the coherency C of neighbouring
%     frequencies, 1000*angle(sum C(f+df) conj(C(f))) / (2 pi df). + = S1 leads V1 (high-coherence frequencies count
%     most). Descriptive, not tested: with no coherence (the stim-free draws) the phase is random, so its null says little
%  3) spectral Granger (Geweke), S1 -> V1 and V1 -> S1: does one probe's past help predict the other's next bins
%     beyond its own past? Both signals averaged into gc_bin_ms bins, a VAR model of order gc_order from the trial-pooled
%     (cross-)covariances (Whittle's recursion, as in NNx_StochRes_MUA_singleanimal.m)
%  4) time-reversed Granger: net Granger (S1 -> V1 minus V1 -> S1) minus the net Granger of the same data played
%     backwards (Haufe et al. 2013,
%     Winkler et al. 2016). A zero-lag signal both probes pick up (a common reference, volume conduction) gives the same
%     Granger both ways in time, so it cancels; a real lagged flow flips direction when time is reversed, so it doubles
%each one = the band mean of the post value, per pair. The test, per pair: is it above what the same pair shows with no
%stimulus? The same steps on fake trials from the stim-free parts of the same trials (outside null_excl_ms): each trial
%one random stim-free segment per draw (the same for S1, V1 and every pair of the animal), null_iter draws. The real
%post value as a robust z vs the pair's own draws (median, 1.4826 x MAD). Corrected over the animal's pairs with
%clusters (as the envelope coupling): neighboring pairs (coh_clust_mode) with z > coh_clust_z form a cluster, its mass
%= the sum of their z; a cluster counts if its mass beats the largest cluster mass of 1 - null_alpha of the draws.
%Coherence, |imag| and each Granger direction one-sided (above); the time-reversed Granger two-sided
%(clusters above and below kept apart, |mass| vs each draw's largest |mass|). The tapers, segments and fake onsets are
%made here (no time course or null section needed).
%Speed: every per-trial, per-segment quantity is worked out once, and each draw just sums other entries of it (a sparse
%matrix). Memory: the S1 signals' FFTs are kept for the animal (for a 1000 ms segment ~17 MB per S1 signal at 100
%trials, ~0.5 GB for 32; about half for 600 ms), and every pair's draws as band means (~50 KB per pair at 1000 draws,
%~0.1 GB for 2000 pairs)
if do_coh == 1
    if do_s1 ~= 1 || exist('s1_use','var') == false || exist('lfp_s1','var') == false
        error('The coherence needs lfp_s1 and s1_use: run the S1 loading and shank pick sections (do_s1 = 1) first')
    end
    if do_null ~= 1
        error('The coherence test needs the whole trial loaded (for the stim-free draws): set do_null = 1 in Setup and load again')
    end
    if any(coh_clust_mode == ["depth","s1shank"]) == false
        error('coh_clust_mode has to be "depth" or "s1shank"')
    end
    seglen = null_post_ms(2) - null_post_ms(1); %ms (= samples at 1 kHz), the post segment
    if gc_order*gc_bin_ms >= seglen/2
        error(['gc_order x gc_bin_ms (' num2str(gc_order*gc_bin_ms) ' ms) has to be well under half the segment (' num2str(seglen) ' ms)'])
    end
    if max(coh_bands(:)) >= 1000/gc_bin_ms/2
        error('coh_bands have to stay under the Granger Nyquist frequency (1000/gc_bin_ms/2)')
    end
    disp('Coherence: S1 vs V1 coherence, phase lag and Granger, every channel pair (this takes a while)')
    tic
    niter = null_iter;
    npg = 1 + niter; %pages: the real post, then each draw's fake post

    %the tapers (the time course's +/- Hz smoothing over the whole segment) and the frequencies kept (only those inside coh_bands)
    coh_nw = tc_nw*seglen/tc_win_ms; %time-halfbandwidth (4 for 1000 ms, 2.4 for 600 ms): the same +/- 4 Hz as the time course
    coh_tapers = dpss(seglen, coh_nw, floor(2*coh_nw) - 1); % [segment samples x tapers]
    % coh_tapers = dpss(tc_win_ms, tc_nw, 2*tc_nw - 1); %(500 ms windows pooled: replaced by one 1000 ms segment per trial, a longer stretch for each Granger fit)
    coh_ntap = size(coh_tapers,2);
    coh_nfft = 2^nextpow2(seglen);
    coh_fall = (0:coh_nfft/2)' * fs/coh_nfft; %Hz
    ncb = size(coh_bands,1);
    coh_fkeep = false(size(coh_fall));
    for b = 1:ncb
        coh_fkeep = coh_fkeep | (coh_fall >= coh_bands(b,1) & coh_fall <= coh_bands(b,2));
    end
    coh_f = coh_fall(coh_fkeep); % [freqs x 1] Hz
    coh_nf = numel(coh_f);

    %the segments: 1 = the real post, then the stim-free ones (starts on a tc_step_ms grid, fully outside null_excl_ms)
    cstretch = [t_lfp(1) null_excl_ms(1); null_excl_ms(2) t_lfp(end)+1]; %ms, the two stim-free parts
    cwst = []; %stim-free segment starts, ms
    for b = 1:2
        cwst = [cwst, cstretch(b,1) : tc_step_ms : cstretch(b,2) - seglen]; %#ok<AGROW>
    end
    coh_t0s = cwst - null_post_ms(1); %ms, the fake onsets (their post segment starts null_post_ms(1) after them)
    coh_nt0 = numel(coh_t0s);
    if coh_nt0 == 0
        error('No stim-free segment fits: shorten null_post_ms or narrow null_excl_ms')
    end
    cst = [null_post_ms(1) cwst]; %ms, segment starts
    nseg = numel(cst);
    cidx = zeros(seglen, nseg); % [segment samples x segments] samples within t_lfp
    for iw = 1:nseg
        cidx(:,iw) = find(t_lfp >= cst(iw) & t_lfp < cst(iw) + seglen);
    end

    %(500 ms windows pooled, replaced by the one segment above:)
    % %the real post windows: the time course grid's windows fully inside null_post_ms
    % cpst = tc_range_ms(1) : tc_step_ms : tc_range_ms(2) - tc_win_ms; %ms, window starts
    % cpst = cpst(cpst >= null_post_ms(1) & cpst + tc_win_ms <= null_post_ms(2));
    % npost = numel(cpst);
    % %the stim-free windows (same grid as the power null), and the fake onsets whose post windows all fit in them
    % cwst = []; %window starts, ms
    % for b = 1:2
    %     cwst = [cwst, cstretch(b,1) : tc_step_ms : cstretch(b,2) - tc_win_ms]; %#ok<AGROW>
    % end
    % ct0all = unique(cwst - cpst(1)); %candidate fake onsets
    % ct0ok = false(size(ct0all));
    % for v = 1:numel(ct0all)
    %     ct0ok(v) = all(ismember(cpst + ct0all(v), cwst)); %all its post windows stim-free
    % end
    % coh_t0s = ct0all(ct0ok); %ms, the usable fake onsets
    % coh_nt0 = numel(coh_t0s);
    % cpidx = zeros(coh_nt0, npost); %which of the cwst windows are each fake onset's post windows
    % for v = 1:coh_nt0
    %     [~,cpidx(v,:)] = ismember(cpst + coh_t0s(v), cwst);
    % end
    % %every window needed once (real post + stim-free), and where the real post windows sit in it
    % cst = unique([cpst cwst]); %ms, window starts
    % ncw = numel(cst);
    % cidx = zeros(tc_win_ms, ncw); % [window samples x windows] samples within t_lfp
    % for iw = 1:ncw
    %     cidx(:,iw) = find(t_lfp >= cst(iw) & t_lfp < cst(iw) + tc_win_ms);
    % end
    % [~,cpost] = ismember(cpst, cst);

    %the bands, and the measures (the phase lag is the last row of the figure, not tested)
    coh_fb = false(coh_nf, ncb); % [coh_f x bands]
    for b = 1:ncb
        coh_fb(:,b) = coh_f >= coh_bands(b,1) & coh_f <= coh_bands(b,2);
    end
    coh_bandnames = coh_bands(:,1)' + "-" + coh_bands(:,2)' + " Hz";
    dfreq = fs/coh_nfft; %Hz between neighbouring coh_f
    coh_names = ["coherence","|imaginary coherency|","Granger S1 -> V1","Granger V1 -> S1","Granger net minus time-reversed net"];
    ncm = numel(coh_names);
    coh_hmnames = [coh_names "phase lag (ms, + = S1 leads)"];
    coh_side = [1 1 1 1 2]; %the tested measures (coh_names): 1 = one-sided (above the null), 2 = two-sided
    nhm = numel(coh_hmnames);

    %Granger: bins, zero padding (so the lags -p..p don't wrap around), the frequency grid (= coh_f) and the 2 x 2 inverse
    gbin = gc_bin_ms*fs/1000; %samples per Granger bin
    ngb = floor(seglen/gbin); %bins per segment (a leftover part bin at the end is dropped)
    fs_gc = 1000/gc_bin_ms; %Hz
    gc_nfft = 2^nextpow2(ngb + gc_order);
    gc_lagrows = [gc_nfft-gc_order+1:gc_nfft, 1:gc_order+1]; %ifft rows of the lags -p..p
    gc_E = exp(-1i*2*pi*coh_f*(1:gc_order)/fs_gc); % [coh_f x lags] e^{-i 2 pi f k / fs}, for A(f) = I - sum_k A_k e^{-i 2 pi f k / fs}
    inv2 = @(M) cat(1, cat(2, M(2,2,:,:), -M(1,2,:,:)), cat(2, -M(2,1,:,:), M(1,1,:,:))) ./ (M(1,1,:,:).*M(2,2,:,:) - M(1,2,:,:).*M(2,1,:,:)); %inverse of every 2 x 2 page

    coh_s1lab = cell(1,nmice); %{animals} (1 x S1 signals) what each S1 signal is, shank by shank, top to bottom
    coh_s1sh = cell(1,nmice); %{animals} (1 x S1 signals) shank of each S1 signal (NaN for the one mean), for the neighbors and heatmap borders
    coh_s1row = cell(1,nmice); %{animals} (1 x S1 signals) ProbeMaps row of each S1 channel (1 for shank means and the one mean)
    coh_pair = cell(1,nmice); %{animals} [V1 ch (chanlist order) x S1 signals (coh_s1lab order) x bands x 5 measures] single, real post
    coh_lagpair = cell(1,nmice); %{animals} [V1 ch x S1 signals x bands] ms, real post (descriptive)
    coh_pairz = cell(1,nmice); %{animals} [V1 ch x S1 signals x bands x 5 (coh_names)] real post as a robust z vs the pair's own null
    coh_pairp = cell(1,nmice); %{animals} the same shape, uncorrected p (one- or two-sided as coh_side)
    coh_pairnmid = cell(1,nmice); %{animals} the same shape, each pair's null median
    coh_clid = cell(1,nmice); %{animals} the same shape, cluster number of each pair (0 = in no cluster)
    coh_clsig = cell(1,nmice); %{animals} the same shape, logical: in a significant cluster
    coh_clmass = cell(1,nmice); %{animals}{bands x 5} (1 x clusters) mass of each real cluster (sum of z, negative for time-reversed Granger clusters below)
    coh_clp = cell(1,nmice); %{animals}{bands x 5} (1 x clusters) p of each real cluster
    coh_clthr = nan(nmice, ncb, ncm); % [animals x bands x 5] the cluster |mass| threshold
    % coh_pairsig = cell(1,nmice); %(max statistic over pairs, replaced by the clusters) logical: beyond the null, corrected over the animal's pairs
    % coh_pairthr = nan(nmice, ncb, nhm); %(replaced by coh_clthr) [animals x bands x measures] the corrected z threshold
    rng(rng_seed) %the same null on a re-run
    for m = 1:nmice
        % if ntrials(m) == 0 || any(s1_use{m}) == false || size(lfp_s1{m},1) ~= ntrials(m) %commented out: per unit; pooled, the S1-peak groups already checked this
        if isempty(grp_units{m})
            continue
        end
        ntr = ntrials_pool(m);
        u1 = grp_units{m}(1); %the animal's channels are the same in both its units
        nv = numel(chanlist{u1});

        %the S1 signals (coh_s1_mode), the picked channels put shank by shank, top to bottom (as the TEMPORARY test)
        s1ch = find(s1_use{u1}); %columns of lfp_s1 on the picked shanks
        [~,o] = sortrows([chshank_s1{u1}(s1ch) chrow_s1{u1}(s1ch)]);
        s1ch = s1ch(o);
        Spool = [];
        for u = grp_units{m}
            Spool = cat(1, Spool, lfp_s1{u}(:,:,s1ch)); % [pooled trials x t_lfp x picked S1 channels, in s1ch order] uV, single (grp_src order)
        end
        switch coh_s1_mode
            case "channel"
                % S1 = lfp_s1{m}(:,:,s1ch); %commented out: per recording, the pooled trials are in Spool
                S1 = Spool; % [trials x t_lfp x S1 signals] uV, single
                coh_s1lab{m} = ("ch" + chanlist_s1{u1}(s1ch) + " s" + chshank_s1{u1}(s1ch) + " r" + chrow_s1{u1}(s1ch))';
                coh_s1sh{m} = chshank_s1{u1}(s1ch)';
                coh_s1row{m} = chrow_s1{u1}(s1ch)';
            case "shank"
                shs = unique(chshank_s1{u1}(s1ch))';
                S1 = zeros(ntr, numel(t_lfp), numel(shs), 'single');
                for i = 1:numel(shs)
                    S1(:,:,i) = mean(Spool(:,:,chshank_s1{u1}(s1ch) == shs(i)),3); %that shank's mean LFP
                end
                coh_s1lab{m} = "shank " + shs;
                coh_s1sh{m} = shs;
                coh_s1row{m} = ones(size(shs)); %one "row": the neighbors are the next picked shank
            case "mean"
                S1 = mean(Spool,3);
                coh_s1lab{m} = "mean of " + numel(s1ch) + " ch";
                coh_s1sh{m} = NaN;
                coh_s1row{m} = 1;
            otherwise
                error('coh_s1_mode has to be "channel", "shank" or "mean"')
        end
        clear Spool
        ns = size(S1,3);
        npair = nv*ns;

        %pooling a per-trial, per-segment quantity Q [rows x trials x segments] into the pages (the real post, then each
        %draw's fake post). The draws are shared by every pair of the animal: each trial one random stim-free segment per
        %draw. W adds the right (trial, segment) entries into each page (as the envelope coupling)
        pick = randi(coh_nt0, ntr, niter); % [trials x draws] each trial's stim-free segment (segment pick+1)
        wrow = (1:ntr)' + pick*ntr; % [trials x draws] row of (trial, segment) in trial + (segment-1)*trials
        wcol = repmat(2:npg, ntr, 1);
        W = sparse([(1:ntr)'; wrow(:)], [ones(ntr,1); wcol(:)], 1, ntr*nseg, npg); % [(trials*segments) x pages]
        pagesQ = @(Q) reshape(Q, size(Q,1), [])*W; % [rows x trials x segments] -> [rows x pages]
        %(500 ms windows pooled, replaced by the one segment:)
        % pick = randi(coh_nt0, ntr, niter); % [trials x draws] each trial's fake onset
        % wrow = (1:ntr)' + (pick-1)*ntr; % [trials x draws] row of (trial, its fake onset) in trial + (onset-1)*trials
        % wcol = repmat(1:niter, ntr, 1);
        % Wd = sparse(wrow(:), wcol(:), 1, ntr*coh_nt0, niter); % [(trials*onsets) x draws]
        % [~,wpos] = ismember(cwst, cst); %the stim-free windows in the window list
        % pwin = wpos(cpidx); % [onsets x post windows] each fake onset's post windows in the window list
        % pons = repmat((1:coh_nt0)', 1, npost);
        % Mp = sparse(pwin(:), pons(:), 1, ncw, coh_nt0); % [windows x onsets]
        % pagesQ = @(Q) [sum(Q(:,:,cpost),[2 3]), reshape(reshape(Q,[],ncw)*Mp, size(Q,1), [])*Wd]; % [rows x pages]

        coh_pair{m} = zeros(nv, ns, ncb, ncm, 'single');
        coh_lagpair{m} = zeros(nv, ns, ncb);
        pn = zeros(ncb, ncm, niter, npair, 'single'); %every pair's draws: fake post band means (the 5 tested measures)
        Fs = cell(1,ns); %{S1 signals} taper FFTs, kept for the pairs
        Gs = cell(1,ns); %{S1 signals} binned FFTs (Granger), kept for the pairs
        Ps_pg = cell(1,ns); %{S1 signals} pooled power [coh_f x pages]
        Rs_pg = cell(1,ns); %pooled autocovariance [lags 0..p x pages]

        %every signal in turn, S1 first (kept), then each V1 channel with every S1 signal
        for sig = 1:ns+nv
            if sig <= ns
                X = S1(:,:,sig); % [trials x t_lfp] uV
            else
                v = sig - ns;
                % X = lfp_raw{m}(:,:,v); %commented out: per recording; pooled, this channel's trials unit after unit
                X = [];
                for u = grp_units{m}
                    X = cat(1, X, lfp_raw{u}(:,:,v)); % [pooled trials x t_lfp] uV, single (grp_src order)
                end
                disp(['Coherence: ' char(mice(m)) ', V1 channel ' num2str(v) ' of ' num2str(nv) ' x ' num2str(ns) ' S1 signals'])
            end

            %taper FFTs (coherence) and binned FFTs (Granger) of every trial in every segment
            F = complex(zeros(coh_nf, coh_ntap, ntr, nseg, 'single')); % [coh_f x tapers x trials x segments]
            Gf = complex(zeros(gc_nfft, ntr, nseg, 'single')); % [Granger fft x trials x segments]
            for iw = 1:nseg
                Y0 = double(X(:, cidx(:,iw)))'; % [segment samples x trials] uV
                Y0 = Y0 - mean(Y0,1); %each trial's own mean out
                for j = 1:coh_ntap
                    Y = fft(Y0 .* coh_tapers(:,j), coh_nfft);
                    F(:,j,:,iw) = reshape(Y(coh_fkeep,:), coh_nf, 1, ntr);
                end
                Bw = reshape(mean(reshape(Y0(1:ngb*gbin,:), gbin, ngb, ntr),1), ngb, ntr); % [Granger bins x trials]
                Gf(:,:,iw) = fft(Bw - mean(Bw,1), gc_nfft);
            end

            %its own power and autocovariance (lags 0..p), pooled into the pages
            Q = double(reshape(sum(abs(F).^2,2), coh_nf, ntr, nseg));
            P_pg = pagesQ(Q);
            R = ifft(abs(Gf).^2, [], 1, 'symmetric'); %E[x(t) x(t-k)] at lag k = row k+1
            R_pg = pagesQ(double(R(1:gc_order+1,:,:)));
            if sig <= ns
                Fs{sig} = F;
                Gs{sig} = Gf;
                Ps_pg{sig} = P_pg;
                Rs_pg{sig} = R_pg;
                continue
            end

            %this V1 channel with every S1 signal
            for i = 1:ns
                pr = v + (i-1)*nv; %pair number

                %coherence, |imag| and the lag from the cross-spectrum S1 x conj(V1), pooled
                Q = double(reshape(sum(Fs{i} .* conj(F),2), coh_nf, ntr, nseg));
                Sxy = pagesQ(Q); % [coh_f x pages]
                AB = P_pg .* Ps_pg{i};
                meas = zeros(coh_nf, ncm, npg); % [coh_f x measures x pages]
                meas(:,1,:) = reshape(abs(Sxy).^2 ./ AB, coh_nf, 1, npg);
                meas(:,2,:) = reshape(abs(imag(Sxy)) ./ sqrt(AB), coh_nf, 1, npg);
                %the lag, real post only (descriptive, no draws)
                Cy = Sxy(:,1) ./ sqrt(AB(:,1)); %coherency
                for b = 1:ncb
                    fi = find(coh_fb(:,b));
                    coh_lagpair{m}(v,i,b) = 1000*angle(sum(Cy(fi(2:end)) .* conj(Cy(fi(1:end-1))))) / (2*pi*dfreq);
                end
                % lagpg = zeros(ncb, npg); %(the lag of every draw too, for its test: dropped, the lag is descriptive now)
                % for b = 1:ncb
                %     fi = find(coh_fb(:,b));
                %     lagpg(b,:) = 1000*angle(sum(Cy(fi(2:end),:) .* conj(Cy(fi(1:end-1),:)),1)) / (2*pi*dfreq);
                % end

                %Granger: the cross-covariance E[v(t) s(t-k)] at lags -p..p, pooled, then the autocovariance sequence
                %of x = [V1; S1] for every page: G(:,:,k+1,page) = E[x(t) x(t-k)'], k = 0..p
                R = ifft(Gf .* conj(Gs{i}), [], 1, 'symmetric');
                Rvs = pagesQ(double(R(gc_lagrows,:,:))); % [lags -p..p x pages]
                G = zeros(2,2,gc_order+1,npg);
                G(1,1,:,:) = reshape(R_pg, 1,1,gc_order+1,npg);
                G(2,2,:,:) = reshape(Rs_pg{i}, 1,1,gc_order+1,npg);
                G(1,2,:,:) = reshape(Rvs(gc_order+1 + (0:gc_order),:), 1,1,gc_order+1,npg); %E[v(t) s(t-k)]
                G(2,1,:,:) = reshape(Rvs(gc_order+1 - (0:gc_order),:), 1,1,gc_order+1,npg); %E[s(t) v(t-k)] = E[v(t) s(t+k)]
                %twice: 1) as recorded, 2) time-reversed. Reversing time just transposes every lag's covariance
                %(E[x(-t) x(-t+k)'] = G(k)'), so no new FFTs are needed
                for tdir = 1:2
                    if tdir == 2
                        G = permute(G, [2 1 3 4]); %the time-reversed autocovariance sequence
                    end
                    %VAR(p) model from G: Whittle's recursion (multivariate Levinson), every page at once
                    Af = zeros(2,2,gc_order,npg); %forward coefficients A_1..A_p
                    Ab = zeros(2,2,gc_order,npg); %backward coefficients
                    Vf = G(:,:,1,:); %forward error covariance
                    Vb = G(:,:,1,:); %backward error covariance
                    for o = 1:gc_order
                        D = G(:,:,o+1,:);
                        for j = 1:o-1
                            D = D - pagemtimes(Af(:,:,j,:), G(:,:,o-j+1,:));
                        end
                        Am = pagemtimes(D, inv2(Vb));
                        Bm = pagemtimes(permute(D,[2 1 3 4]), inv2(Vf));
                        Afo = Af; %last order's coefficients (both updates need the old ones)
                        Abo = Ab;
                        for j = 1:o-1
                            Af(:,:,j,:) = Afo(:,:,j,:) - pagemtimes(Am, Abo(:,:,o-j,:));
                            Ab(:,:,j,:) = Abo(:,:,j,:) - pagemtimes(Bm, Afo(:,:,o-j,:));
                        end
                        Af(:,:,o,:) = Am;
                        Ab(:,:,o,:) = Bm;
                        Vf = Vf - pagemtimes(Am, permute(D,[2 1 3 4]));
                        Vb = Vb - pagemtimes(Bm, D);
                    end
                    %spectral Granger (Geweke): transfer function H(f) = inv(I - sum_k A_k e^{-i 2 pi f k / fs}), noise covariance Vf
                    Asum = pagemtimes(reshape(Af,4,gc_order,npg), gc_E.'); % [4 (a11 a21 a12 a22) x coh_f x pages]
                    a11 = 1 - Asum(1,:,:);
                    a21 = -Asum(2,:,:);
                    a12 = -Asum(3,:,:);
                    a22 = 1 - Asum(4,:,:);
                    dt = a11.*a22 - a12.*a21;
                    H11 = a22./dt;
                    H12 = -a12./dt;
                    H21 = -a21./dt;
                    H22 = a11./dt;
                    S11 = reshape(Vf(1,1,1,:),1,1,npg); %noise (co)variances
                    S12 = reshape(Vf(1,2,1,:),1,1,npg);
                    S22 = reshape(Vf(2,2,1,:),1,1,npg);
                    Svv = abs(H11).^2.*S11 + 2*real(H11.*conj(H12)).*S12 + abs(H12).^2.*S22; % [1 x coh_f x pages] V1 spectrum
                    Sss = abs(H21).^2.*S11 + 2*real(H21.*conj(H22)).*S12 + abs(H22).^2.*S22; %S1 spectrum
                    f12 = real(log(Svv ./ (Svv - (S22 - S12.^2./S11).*abs(H12).^2))); %S1 -> V1 (tiny imaginary rounding dropped)
                    f21 = real(log(Sss ./ (Sss - (S11 - S12.^2./S22).*abs(H21).^2))); %V1 -> S1
                    if tdir == 1
                        meas(:,3,:) = reshape(f12, coh_nf, 1, npg);
                        meas(:,4,:) = reshape(f21, coh_nf, 1, npg);
                        gnet = f12 - f21; %net, only needed for the time-reversed measure (not tested on its own)
                    else
                        meas(:,5,:) = reshape(gnet - (f12 - f21), coh_nf, 1, npg); %net minus the time-reversed net
                    end
                end

                %band means of every page (5 measures): keep the real post, and every draw's fake post
                bm = zeros(ncb, ncm, npg); % [bands x 5 x pages]
                for b = 1:ncb
                    bm(b,:,:) = mean(meas(coh_fb(:,b),:,:),1);
                end
                coh_pair{m}(v,i,:,:) = reshape(bm(:,:,1), 1,1,ncb,ncm);
                pn(:,:,:,pr) = bm(:,:,2:end);
            end
        end
        clear S1 X F Gf Fs Gs Q R Y Y0 G Af Ab Afo Abo

        %neighbors (coh_clust_mode, as the envelope coupling): V1 always same row, next shank; S1 channels the same for
        %"depth", same shank, next row for "s1shank"; S1 shank means: the next picked shank; the one S1 mean: none (V1
        %neighbors only). "next" = the next KEPT channel in that row (or on that shank)
        Anb = cell(1,2); %{V1, S1} [channels x channels] logical
        for ar = 1:2
            if ar == 1
                rw = chrow{grp_units{m}(1)};
                sh = chshank{grp_units{m}(1)};
            else
                rw = coh_s1row{m}';
                sh = coh_s1sh{m}';
            end
            if ar == 1 || coh_clust_mode == "depth" || coh_s1_mode ~= "channel"
                grp = rw; %same row, next shank
                ord = sh;
            else
                grp = sh; %same shank, next row
                ord = rw;
            end
            Anb{ar} = false(numel(grp));
            for g = unique(grp)'
                in = find(grp == g);
                [~,o] = sort(ord(in));
                in = in(o);
                for j = 1:numel(in)-1
                    Anb{ar}(in(j),in(j+1)) = true;
                    Anb{ar}(in(j+1),in(j)) = true;
                end
            end
        end
        %pairs (v + (i-1)*nv) are neighbors if they share the S1 signal and their V1 channels are neighbors, or the other way
        Ap = (kron(sparse(double(Anb{2})), speye(nv)) + kron(speye(ns), sparse(double(Anb{1})))) > 0; % [pairs x pairs]

        %each pair against its own null as a robust z (median, 1.4826 x MAD of the pair's draws), then clusters in the
        %real post and in every draw. One-sided (above) for coherence, |imag| and each Granger direction; the time-reversed
        %Granger two-sided: clusters above and below kept apart, each draw keeps its largest |mass|
        coh_pairz{m} = nan(nv, ns, ncb, ncm);
        coh_pairp{m} = nan(nv, ns, ncb, ncm);
        coh_pairnmid{m} = nan(nv, ns, ncb, ncm);
        coh_clid{m} = zeros(nv, ns, ncb, ncm);
        coh_clsig{m} = false(nv, ns, ncb, ncm);
        coh_clmass{m} = cell(ncb, ncm);
        coh_clp{m} = cell(ncb, ncm);
        sides = [1 -1]; %above, then below (two-sided only)
        for k = 1:ncm
            for b = 1:ncb
                nb = double(reshape(pn(b,k,:,:), niter, npair)); % [draws x pairs] each pair's fake post values
                rb = double(reshape(coh_pair{m}(:,:,b,k), 1, npair)); % [1 x pairs] the real post value
                mid = median(nb,1);
                sc = 1.4826*median(abs(nb - mid),1); %robust SD of each pair's null
                zall = ([rb; nb] - mid) ./ sc; % [pages x pairs] the real post, then each draw, as z
                coh_pairz{m}(:,:,b,k) = reshape(zall(1,:), nv, ns);
                coh_pairnmid{m}(:,:,b,k) = reshape(mid, nv, ns);
                if coh_side(k) == 1
                    coh_pairp{m}(:,:,b,k) = reshape((1 + sum(nb >= rb,1)) / (niter + 1), nv, ns);
                else
                    coh_pairp{m}(:,:,b,k) = reshape((1 + sum(abs(nb - mid) >= abs(rb - mid),1)) / (niter + 1), nv, ns);
                end

                %clusters: neighboring pairs beyond coh_clust_z (on one side), mass = the sum of their z
                lab1 = zeros(1, npair); %the real post's cluster number of each pair
                mass1 = zeros(1,0); %the real post's cluster masses
                maxmass = zeros(niter,1); %each draw's largest cluster |mass| (0 = no cluster)
                for pg = 1:npg
                    mass = zeros(1,0);
                    for sgn = sides(1:coh_side(k))
                        in = find(sgn*zall(pg,:) > coh_clust_z);
                        if isempty(in)
                            continue
                        end
                        lab = conncomp(graph(Ap(in,in))); %cluster number of each pair beyond the threshold
                        if pg == 1
                            lab1(in) = lab + numel(mass); %below clusters numbered after the above ones
                        end
                        mass = [mass, accumarray(lab', zall(pg,in)')']; %#ok<AGROW>
                    end
                    if pg == 1
                        mass1 = mass;
                    elseif isempty(mass) == false
                        maxmass(pg-1) = max(abs(mass));
                    end
                end
                coh_clthr(m,b,k) = prctile(maxmass, 100*(1 - null_alpha));
                coh_clmass{m}{b,k} = mass1;
                coh_clp{m}{b,k} = (1 + sum(maxmass >= abs(mass1),1)) / (niter + 1);
                coh_clid{m}(:,:,b,k) = reshape(lab1, nv, ns);
                coh_clsig{m}(:,:,b,k) = reshape(ismember(lab1, find(abs(mass1) > coh_clthr(m,b,k))), nv, ns);
            end
        end
        clear pn nb zall
        %(the max statistic over pairs, replaced by the clusters above: a pair counted if its own z beat the largest
        %chance z over all the animal's pairs, which misses coupling spread thinly over neighboring channels)
        % zn = (nb - mid) ./ sc; % [draws x pairs]
        % zr = (rb - mid) ./ sc;
        % if coh_side(k) == 1
        %     coh_pairthr(m,b,k) = prctile(max(zn,[],2), 100*(1 - null_alpha)); %the largest chance z over the pairs
        %     coh_pairsig{m}(:,:,b,k) = reshape(zr > coh_pairthr(m,b,k), nv, ns);
        % else
        %     coh_pairthr(m,b,k) = prctile(max(abs(zn),[],2), 100*(1 - null_alpha));
        %     coh_pairsig{m}(:,:,b,k) = reshape(abs(zr) > coh_pairthr(m,b,k), nv, ns);
        % end
    end
    cohuse = find(cellfun(@isempty, coh_pairz) == false); %animals with pairs
    elapsed_time = toc;
    fprintf('coherence execution time: %.2f seconds\n', elapsed_time);
end
%}


%% Data Visualization: S1 vs V1 coherence, phase lag and Granger (pooled trials per animal)
%{
%commented out for now: the S1 vs V1 coherence + Granger is set aside (not useful here). To bring it back, uncomment
%both its sections (the analysis and its figure) and set do_coh = 1 in Setup

%one figure, one panel per animal (slider, or the left / right arrow keys): every S1 signal (rows) x V1 channel
%(columns), in the order of the cluster neighbors so each cluster is one patch (as the envelope figure: V1 row by row,
%shanks within a row; S1 the same for "depth", shank by shank for "s1shank"; shank means by shank), black lines between
%the rows (or S1 shanks). One row of heatmaps per tested measure (coherence, |imag|, Granger S1 -> V1, V1 -> S1, net
%minus time-reversed net), one column per coh_bands band. Each heatmap shows the tested value: the pair's post value
%as a z vs its own stim-free draws (0 = what the pair shows with no stimulus, white), one color scale per row; o = in a
%significant cluster (one-sided rows: above; the time-reversed Granger row: either way). Last row: the phase lag (ms, + = S1
%leads), only for the pairs in a significant coherence cluster (descriptive, not tested). Only needs the section above
if do_coh == 1
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];

    %--- each animal's pairs ---
    cohpfig = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
    set(cohpfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(cohuse)
        m = cohuse(a);
        nv = numel(chanlist{grp_units{m}(1)});
        ns = numel(coh_s1lab{m});

        %the order of the neighbors, and where one row (or S1 shank) ends and the next begins
        [~,ordv] = sortrows([chrow{grp_units{m}(1)} chshank{grp_units{m}(1)}]); %V1 row by row, shanks within a row
        v1brk = find(diff(chrow{grp_units{m}(1)}(ordv)) ~= 0) + 0.5;
        if coh_clust_mode == "depth" || coh_s1_mode ~= "channel"
            [~,ords] = sortrows([coh_s1row{m}' coh_s1sh{m}']); %S1 row by row too (shank means: shank by shank)
            s1brk = find(diff(coh_s1row{m}(ords)) ~= 0) + 0.5;
        else
            ords = (1:ns)'; %S1 shank by shank, top to bottom (as stored)
            s1brk = find(diff(coh_s1sh{m}) ~= 0) + 0.5;
        end
        % ord = chorder{m}; %(V1 shank by shank, top to bottom: replaced by the neighbor order, so clusters are patches)
        % s1brk = find(diff(coh_s1sh{m}) ~= 0) + 0.5; %between S1 rows
        % v1brk = find(diff(chshank{m}(ord)) ~= 0) + 0.5; %between V1 columns
        pan = uipanel(cohpfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        for k = 1:nhm
            %one color scale per row (both bands), 0 in the middle
            if k <= ncm
                vals = coh_pairz{m}(ordv,ords,:,k); % [V1 ch x S1 signals x bands] z vs the pair's own null
            else
                vals = coh_lagpair{m}(ordv,ords,:); % [V1 ch x S1 signals x bands] ms
                vals(coh_clsig{m}(ordv,ords,:,1) == false) = NaN; %only the pairs in a significant coherence cluster
            end
            lim = max(abs(vals),[],'all');
            for b = 1:ncb
                val = vals(:,:,b)'; % [S1 signals x V1 ch]
                ax = subplot(nhm, ncb, (k-1)*ncb + b, 'Parent',pan);
                h = imagesc(ax, val);
                set(h, 'AlphaData', double(isnan(val) == false)) %no value = blank
                colormap(ax, bwr)
                if lim > 0 && isfinite(lim)
                    clim(ax, [-lim lim])
                end
                cb = colorbar(ax);
                if isempty(s1brk) == false
                    yline(ax, s1brk, 'k-', 'LineWidth',1.5) %row (or S1 shank) borders
                end
                if isempty(v1brk) == false
                    xline(ax, v1brk, 'k-', 'LineWidth',1.5)
                end

                if k <= ncm
                    %circle the pairs in a significant cluster
                    [ri,ci] = find(coh_clsig{m}(ordv,ords,b,k)'); %S1 rows x V1 columns, like the heatmap
                    hold(ax,'on')
                    plot(ax, ci, ri, 'o', 'MarkerEdgeColor','k', 'MarkerFaceColor','w', 'MarkerSize',4)
                    hold(ax,'off')
                    cb.Label.String = 'z vs own stim-free null';
                    if coh_side(k) == 1
                        sidetxt = "one-sided, clusters of z > " + coh_clust_z + ", mass > ";
                    else
                        sidetxt = "two-sided, clusters of |z| > " + coh_clust_z + ", |mass| > ";
                    end
                    nsig = sum(abs(coh_clmass{m}{b,k}) > coh_clthr(m,b,k));
                    title(ax, {char(coh_hmnames(k) + ", " + coh_bandnames(b)), ...
                        char(sidetxt + compose("%.1f", coh_clthr(m,b,k)) + ": " + nsig + " clusters, " + numel(ri) + ...
                        " of " + nv*ns + " pairs")}, 'FontSize',8)
                else
                    cb.Label.String = 'ms, + = S1 leads';
                    title(ax, {char(coh_hmnames(k) + ", " + coh_bandnames(b)), ...
                        'descriptive (not tested), pairs in a significant coherence cluster'}, 'FontSize',8)
                end

                yticks(ax, 1:ns)
                yticklabels(ax, coh_s1lab{m}(ords))
                tickstep = max(1, round(nv/32)); %don't label every channel when there are many
                xticks(ax, 1:tickstep:nv)
                xticklabels(ax, "ch" + chanlist{grp_units{m}(1)}(ordv(1:tickstep:nv)) + " s" + chshank{grp_units{m}(1)}(ordv(1:tickstep:nv)) + ...
                    " r" + chrow{grp_units{m}(1)}(ordv(1:tickstep:nv)))
                xtickangle(ax, 90)
                ax.FontSize = 7;
                ylabel(ax, 'S1 signal')
                xlabel(ax, 'V1 channel')
            end
        end
        sgtitle(pan, mice(m) + ": " + ntrials_pool(m) + " trials, post (" + null_post_ms(1) + "-" + null_post_ms(2) + ...
            " ms, one segment) vs each pair's own stim-free null (" + niter + " draws), every S1 signal (" + coh_s1_mode + ...
            ") x V1 channel, clusters: " + coh_clust_mode, 'Interpreter','none')
    end

    %the slider (finds the panels by their Tag, so it still works in the saved figure)
    npan = numel(cohuse);
    if npan > 1
        uicontrol(cohpfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
            'String','animal:', 'HorizontalAlignment','right')
        uicontrol(cohpfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
            'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
            'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
            num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
    end
    drawnow

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(cohpfig,[save_directory '\Figures_StochResMulti\S1V1_coherence_granger_pairs_pooled'],'compact')
    end

    %the coherence part of the report: per animal, measure and band, each significant cluster
    report_coh = strings(0,1);
    report_coh(end+1) = "S1 vs V1 coherence, phase lag and Granger (" + coh_s1_mode + " S1 signals, post " + null_post_ms(1) + "-" + ...
        null_post_ms(2) + " ms as one segment vs each pair's own stim-free null, " + niter + " draws, " + coh_nt0 + ...
        " stim-free segments per trial; clusters: " + coh_clust_mode + ", z > " + coh_clust_z + "):";
    for m = cohuse
        report_coh(end+1) = "   " + mice(m) + ": " + numel(chanlist{grp_units{m}(1)}) + " V1 channels x " + numel(coh_s1lab{m}) + ...
            " S1 signals = " + numel(chanlist{grp_units{m}(1)})*numel(coh_s1lab{m}) + " pairs"; %#ok<SAGROW>
        for k = 1:ncm
            for b = 1:ncb
                sig = find(abs(coh_clmass{m}{b,k}) > coh_clthr(m,b,k));
                report_coh(end+1) = "      " + coh_names(k) + ", " + coh_bandnames(b) + ": " + numel(sig) + ...
                    " significant clusters (|mass| > " + compose("%.1f", coh_clthr(m,b,k)) + ")"; %#ok<SAGROW>
                for c = sig
                    report_coh(end+1) = "         cluster: " + sum(coh_clid{m}(:,:,b,k) == c, 'all') + " pairs, mass " + ...
                        compose("%.1f", coh_clmass{m}{b,k}(c)) + ", p = " + compose("%.3f", coh_clp{m}{b,k}(c)); %#ok<SAGROW>
                end
            end
        end
    end
    disp(join(report_coh, newline))
end
%}



%% Post-run report

%everything worth knowing about the run in one place (also saved with the results)
report = strings(0,1);
report(end+1) = "StochRes multi-animal (whisker only), " + cond_names(1) + " vs " + cond_names(2) + ", " + region + ", " + ...
    string(datetime('now','Format','yyyy-MM-dd HH:mm'));
report(end+1) = "Windows: " + strjoin(win_names + " " + winms(:,1)' + " to " + winms(:,2)' + " ms", ", ");
report(end+1) = "";
for u = 1:nunit
    nfiles = sum(filesused(:,1) == mice(umouse(u)) & filesused(:,2) == cond_names(ucond(u)));
    report(end+1) = ulab(u) + ": " + nfiles + " file(s), " + ntrials(u) + " trials, " + numel(chanlist{u}) + " channels"; %#ok<SAGROW>
    %(the S1 lines get printed by the S1 ranking figure section, commented out at the bottom for now)
end
%how much LFP the run holds in memory (single = 4 bytes a value)
lfpgb = 0;
for u = 1:nunit
    lfpgb = lfpgb + numel(lfp_raw{u})*4/1e9;
end
report(end+1) = "";
report(end+1) = "V1 LFP held in memory: " + compose("%.2f",lfpgb) + " GB";
%the S1-peak groups (condition-agnostic part)
if exist('report_grp','var') == true
    report(end+1) = "";
    report = [report(:); report_grp(:)]; %(:) = both columns, (end+1) grows them into rows
end
if isempty(run_notes) == false
    report(end+1) = "";
    report(end+1) = "Notes:";
    % report = [report; "   " + run_notes]; %commented out: both are rows grown by (end+1), so this only worked with as many notes as report lines
    report = [report(:); "   " + run_notes(:)];
end
disp(join(report, newline))


% %% Save results
% 
% %results only (no lfp_raw / lfp_s1: they're big, re-run the loading section to get them back), plus every Setup value
% disp('Saving results')
% 
% %create results folder
% if isfolder([save_directory '\StochRes_multi']) == false
%     mkdir([save_directory '\StochRes_multi'])
% end
% 
% %every Setup value in one struct
% setnames = {'mice','region','cond_names','tr_conditional_use','lfp_dir','probeinfo_dir','stim_onset_lfp','pre_ms','post_ms', ...
%     'win_names','line_hz','psd_nw','hf_hz','do_tc','tc_range_ms','tc_win_ms','tc_step_ms','tc_nw','tc_hz','tc_lf_hz', ...
%     'trial_ms','do_null','null_post_ms','null_excl_ms','null_iter','null_alpha','do_s1','s1_plot_ms', ...
%     's1_shanks_set','s1_shanks_dir','do_env','env_bands','env_bin_ms','env_clust_z','env_clust_mode','do_cmp','cmp_clust_z', ...
%     'min_animals','rng_seed'};
% settings = struct();
% for i = 1:numel(setnames)
%     settings.(setnames{i}) = eval(setnames{i}); %copy the variable of that name
% end
% settings.run_date = string(datetime('now','Format','yyyy-MM-dd HH:mm'));
% 
% fname = sprintf(['StochRes_multi_whisker_' char(join(cond_names,'_vs_'))]);
% save([save_directory '\StochRes_multi\' fname], 'settings','report','run_notes','mice','cond_names','umouse','ucond','ulab', ...
%     'win_names','winms','filesused','ntrials','trinfo','mouseProbe','pmaps','chanlist','chrow','chshank','chorder','t_lfp', '-v7.3');
% if do_tc == 1
%     save([save_directory '\StochRes_multi\' fname], 'tc_t','tc_f','tc_base','tc_psd','tc_dlin','tc_trdlin','tc_hflin','tc_lflin', ...
%         'tc_offset','tc_exp','tc_r2', '-append'); %the time course too
% end
% if do_null == 1 && do_tc == 1
%     save([save_directory '\StochRes_multi\' fname], 'null_f','null_real','null_real_an','null_spec','null_mid','null_p', ...
%         'null_thr','null_sig', '-append'); %the null spectrum too
% end
% if do_s1 == 1
%     save([save_directory '\StochRes_multi\' fname], 'pmaps_s1','chanlist_s1','chrow_s1','chshank_s1','s1_shanks','s1_use', ...
%         '-append'); %the S1 channels and the shank pick too
% end
% disp(['saved: ' save_directory '\StochRes_multi\' fname '.mat'])


















































%commented out for now: we go through the script one analysis at a time. To bring a section back, select it and
%uncomment (Ctrl+T)

% %% Data Visualization: S1 trial rankings + mean TF
% 
% %figure 1, one panel per animal (slider): column 1 = the trials in rank order under each metric (each trial colored by
% %its trial number, strongest at the top: a trial that ranks alike sits at the same height in all three bars);
% %columns 2 and 3 = per metric, the spread of the values across trials, and the weakest (blue) vs strongest (red) trial
% %figure 2: each animal's mean TF picture
% %(only needs the S1 metrics section)
% if do_s1 == 1
%     weakcol = [0.10 0.35 0.85]; %weakest trial(s)
%     strongcol = [0.85 0.10 0.10]; %strongest trial(s)
%     bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
%     rk_names = ["neg peak", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz change", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz absolute"];
%     useanimals = [];
%     for u = 1:nunit
%         if isempty(rk_order{u}) == false
%             useanimals(end+1) = u; %#ok<SAGROW>
%         end
%     end
% 
%     %--- figure 1: trial rankings ---
%     rkfig = figure();
%     set(rkfig, 'Position', get(0, 'Screensize'));
%     for a = 1:numel(useanimals)
%         u = useanimals(a);
%         ntr = ntrials(u);
%         nx = max(1, min(rk_next, floor(ntr/2))); %trials averaged at each end
%         pan = uipanel(rkfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
%             'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
%         tl = tiledlayout(pan, 3, 3, 'TileSpacing','compact', 'Padding','compact');
%         title(tl, char(ulab(u) + " S1 (shanks " + strjoin(string(s1_shanks{u}), " ") + "), " + ntr + ...
%             " trials: rankings by each metric"), 'Interpreter','none')
% 
%         %column 1: the rank bars
%         ax = nexttile(tl, 1, [3 1]);
%         image(ax, rk_order{u}, 'CDataMapping','scaled') %row = rank, value = trial number
%         colormap(ax, parula(ntr))
%         clim(ax, [0.5 ntr+0.5])
%         cb = colorbar(ax);
%         cb.Label.String = 'trial number';
%         xticks(ax, 1:3)
%         xticklabels(ax, rk_names)
%         ylabel(ax, 'rank (1 = strongest)')
%         title(ax, ["Spearman rho:"; "peak vs " + rk_names(2) + ": " + compose("%.2f",rk_rho{u}(1,2)); ...
%             "peak vs " + rk_names(3) + ": " + compose("%.2f",rk_rho{u}(1,3)); ...
%             rk_names(2) + " vs " + rk_names(3) + ": " + compose("%.2f",rk_rho{u}(2,3))], 'FontSize',8)
% 
%         %columns 2 and 3, one row per metric: histogram across trials + the weakest vs strongest trial(s)
%         vals = {rk_peak{u}, rk_dlf{u}, rk_plf{u}}; %what each histogram shows (power linear)
%         valname = ["negative peak (uV)", rk_names(2) + ", post - pre (uV^2/Hz)", rk_names(3) + " power (uV^2/Hz)"];
%         psdax = gobjects(1,2);
%         for k = 1:3
%             strong = rk_order{u}(1:nx,k); %trial numbers
%             weak = rk_order{u}(end-nx+1:end,k);
% 
%             ax = nexttile(tl, 3*(k-1) + 2);
%             histogram(ax, vals{k}, 10, 'FaceColor',[0.6 0.6 0.6]) %10 bars
%             xline(ax, vals{k}(weak), '-', 'Color',weakcol, 'LineWidth',1.5)
%             xline(ax, vals{k}(strong), '-', 'Color',strongcol, 'LineWidth',1.5)
%             xlabel(ax, valname(k))
%             ylabel(ax, 'trials')
% 
%             ax = nexttile(tl, 3*(k-1) + 3);
%             hold(ax,'on')
%             if k == 1 %the ERP
%                 plot(ax, t_rkerp, mean(rk_erp{u}(:,weak),2), '-', 'Color',weakcol, 'LineWidth',1, ...
%                     'DisplayName',"weakest (trial " + strjoin(string(weak'), ", ") + ")")
%                 plot(ax, t_rkerp, mean(rk_erp{u}(:,strong),2), '-', 'Color',strongcol, 'LineWidth',1, ...
%                     'DisplayName',"strongest (trial " + strjoin(string(strong'), ", ") + ")")
%                 xline(ax, 0, 'HandleVisibility','off')
%                 xlim(ax, s1_plot_ms)
%                 xlabel(ax, 'ms')
%                 ylabel(ax, 'uV')
%             else %the spectra (mean linear power of the trials, linear axis)
%                 plot(ax, rk_f, mean(rk_psd{u}(:,weak),2), '-', 'Color',weakcol, 'LineWidth',1, ...
%                     'DisplayName',"weakest (trial " + strjoin(string(weak'), ", ") + ")")
%                 plot(ax, rk_f, mean(rk_psd{u}(:,strong),2), '-', 'Color',strongcol, 'LineWidth',1, ...
%                     'DisplayName',"strongest (trial " + strjoin(string(strong'), ", ") + ")")
%                 if k == 2 %the change: each trial's own pre spectrum dashed
%                     plot(ax, rk_f, mean(rk_psdpre{u}(:,weak),2), '--', 'Color',weakcol, 'LineWidth',0.75, ...
%                         'DisplayName','its pre')
%                     plot(ax, rk_f, mean(rk_psdpre{u}(:,strong),2), '--', 'Color',strongcol, 'LineWidth',0.75, ...
%                         'DisplayName','its pre')
%                 end
%                 set(ax, 'YScale','log') %log power axis, linear frequency axis
%                 xlim(ax, rk_psd_hz)
%                 xlabel(ax, 'Hz')
%                 ylabel(ax, 'uV^2/Hz')
%                 psdax(k-1) = ax;
%             end
%             hold(ax,'off')
%             legend(ax, 'Location','best', 'FontSize',7)
%             if k == 1
%                 title(ax, "by " + rk_names(k) + " (ch " + strjoin(string(rk_pkch{u}'), ", ") + ")")
%             else
%                 title(ax, "by " + rk_names(k))
%             end
%         end
%         linkaxes(psdax, 'xy') %the two spectra on the same axes
%     end
% 
%     %the slider (finds the panels by their Tag, so it still works in the saved figure)
%     npan = numel(useanimals);
%     if npan > 1
%         uicontrol(rkfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
%             'String','animal / condition:', 'HorizontalAlignment','right')
%         set(rkfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right arrow keys step the slider too
%         uicontrol(rkfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
%             'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
%             'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
%             num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
%     end
% 
%     %--- figure 2: each animal's mean TF picture, same color range on every animal ---
%     %shown over tf_plot_ms as it is now (narrowing it only needs this section rerun; a wider range than the TF was
%     %computed for needs the S1 metrics + TF section rerun first, the title says so)
%     tfshow = tf_t >= tf_plot_ms(1) & tf_t <= tf_plot_ms(2); %computed times inside the window
%     tfall = [];
%     for u = useanimals
%         tfall = [tfall; reshape(tf_db{u}(:,tfshow), [], 1)]; %#ok<AGROW>
%     end
%     tffig = figure();
%     set(tffig, 'Position', get(0, 'Screensize'));
%     tl = tiledlayout('flow', 'TileSpacing','compact', 'Padding','compact');
%     if tf_raw == 1
%         tftitle = "S1 (picked shanks) mean TF power, raw dB (linear mean over channels and trials)";
%     else
%         tftitle = "S1 (picked shanks) mean TF power, dB change from the pre-stim median (" + pre_ms(1) + " to " + ...
%             pre_ms(2) + " ms), linear mean over channels and trials";
%     end
%     if tf_plot_ms(1) < tf_t(1) || tf_plot_ms(2) > tf_t(end)
%         tftitle = [tftitle; "(TF computed only for " + tf_t(1) + " to " + tf_t(end) + ...
%             " ms: rerun the S1 metrics + TF section for the wider tf_plot_ms)"];
%     end
%     title(tl, tftitle)
%     for u = useanimals
%         ax = nexttile(tl);
%         imagesc(ax, tf_t(tfshow), tf_frex, tf_db{u}(:,tfshow))
%         axis(ax, 'xy')
%         xlim(ax, tf_plot_ms)
%         if tf_raw == 1
%             clim(ax, prctile(tfall, [1 99]))
%         else
%             tflim = max(prctile(abs(tfall),99), eps); %99th percentile, so one outlier doesn't wash it out
%             colormap(ax, bwr)
%             clim(ax, [-tflim tflim])
%         end
%         xline(ax, 0, 'k')
%         title(ax, ulab(u), 'Interpreter','none')
%         xlabel(ax, 'ms')
%         ylabel(ax, 'Hz')
%     end
%     cb = colorbar(ax);
%     cb.Layout.Tile = 'east';
%     cb.Label.String = 'dB';
%     drawnow
% 
%     if plotsave == 1
%         if isfolder([save_directory '\Figures_StochResMulti']) == false
%             mkdir([save_directory '\Figures_StochResMulti'])
%         end
%         savefig(rkfig,[save_directory '\Figures_StochResMulti\S1_trialrank'],'compact')
%         savefig(tffig,[save_directory '\Figures_StochResMulti\S1_meanTF'],'compact')
%     end
% 
%     %the S1 part of the report (these sections run after the post-run report; its own variable, so a rerun doesn't
%     %pile up copies in report)
%     report_s1 = strings(0,1);
%     report_s1(end+1) = "S1 (probe 2, picked shanks):";
%     s1gb = 0;
%     for u = 1:nunit
%         s1gb = s1gb + numel(lfp_s1{u})*4/1e9;
%         if ntrials(u) == 0
%             continue
%         end
%         report_s1(end+1) = "   " + ulab(u) + ": " + numel(chanlist_s1{u}) + " kept channels, shanks " + ...
%             strjoin(string(s1_shanks{u}), " ") + " picked (" + sum(s1_use{u}) + " channels)"; %#ok<SAGROW>
%         if isempty(rk_rho{u}) == false
%             report_s1(end+1) = "      ranking agreement (Spearman): peak vs " + rk_names(2) + " " + compose("%.2f",rk_rho{u}(1,2)) + ...
%                 ", peak vs " + rk_names(3) + " " + compose("%.2f",rk_rho{u}(1,3)) + ", " + rk_names(2) + " vs " + ...
%                 rk_names(3) + " " + compose("%.2f",rk_rho{u}(2,3)) + " (peak on ch " + strjoin(string(rk_pkch{u}'), ", ") + ")"; %#ok<SAGROW>
%         end
%     end
%     report_s1(end+1) = "S1 LFP held in memory: " + compose("%.2f",s1gb) + " GB";
%     disp(join(report_s1, newline))
% end
% 
% 
%(by-condition version, kept commented out: the pooled version in the condition-agnostic part runs instead and uses the
%same variable names, so uncommenting this would overwrite them)
% %% Data Analysis: V1 trial ranking + S1 vs V1 rank correlations
% 
% %rank the V1 trials (every kept V1 channel): each trial's null_post_ms % change per frequency (tc_trdlin, the time
% %course's added power averaged over the null_post_ms windows), median over channels, summed over the frequencies of
% %each v1rk_bands range; the 4th ranking adds the v1rk_sum ranges together. Then every S1 ranking (3) against every V1
% %ranking (4) within each animal, on trial ranks only (Spearman: the trial numbers are just labels). Across animals:
% %mean Fisher z per S1 x V1 pair, tested against 0 (descriptive: S1 and V1 also co-vary without a stimulus, the
% %stim-free null comes next)
% if do_s1 == 1
%     if exist('tc_trdlin','var') == false
%         error('The V1 ranking needs tc_trdlin: run the time course section (do_tc = 1) first')
%     end
%     disp('S1 vs V1: V1 trial ranking + rank correlations')
% 
%     %the names, and the frequencies (tc_f) of each V1 range
%     s1rk_names = "S1 " + ["neg peak", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz change", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz absolute"];
%     nvb = size(v1rk_bands,1);
%     nS = numel(s1rk_names); %S1 rankings
%     nV = nvb + 1; %V1 rankings
%     v1rk_fin = false(numel(tc_f), nvb); % [freqs x ranges] frequencies summed for each range
%     v1rk_names = strings(1,nV);
%     for b = 1:nvb
%         v1rk_fin(:,b) = tc_f >= v1rk_bands(b,1) & tc_f <= v1rk_bands(b,2);
%         v1rk_names(b) = "V1 " + v1rk_bands(b,1) + "-" + v1rk_bands(b,2) + " Hz";
%     end
%     v1rk_names(nV) = "V1 " + strjoin(string(v1rk_bands(v1rk_sum,1))' + "-" + string(v1rk_bands(v1rk_sum,2))', " + ") + " Hz";
%     rk_names_all = [s1rk_names v1rk_names];
% 
%     %each animal: the V1 ranking values, then all 7 rankings against each other
%     v1rk_spec = cell(1,nunit); %{units} [freqs x trials] % change per frequency, median over the V1 channels
%     v1rk_inc = cell(1,nunit); %{units} [trials x 4] % change summed over each range's frequencies
%     v1rk_order = cell(1,nunit); %{units} [trials x 4] trial numbers sorted largest increase first
%     rk_all = cell(1,nunit); %{units} [trials x 7] S1 (-peak, change, absolute) then V1 values, bigger = stronger
%     rk_rhoall = cell(1,nunit); %{units} [7 x 7] Spearman between every pair of rankings
%     rk_pvall = cell(1,nunit); %{units} [7 x 7] their p-values
%     s1v1_rho = nan(nunit,nS,nV); %S1 x V1 block of rk_rhoall per animal
%     for u = 1:nunit
%         if isempty(rk_order{u}) || isempty(tc_trdlin{u})
%             continue
%         end
%         ntr = ntrials(u);
%         v1rk_spec{u} = double(reshape(median(tc_trdlin{u},2,'omitnan'), numel(tc_f), ntr)); %median over channels
%         v1rk_inc{u} = zeros(ntr,nV);
%         for b = 1:nvb
%             v1rk_inc{u}(:,b) = sum(v1rk_spec{u}(v1rk_fin(:,b),:),1)'; %sum of the % change over the range
%         end
%         v1rk_inc{u}(:,nV) = sum(v1rk_inc{u}(:,v1rk_sum),2); %the ranges added together
%         v1rk_order{u} = zeros(ntr,nV);
%         for b = 1:nV
%             [~,v1rk_order{u}(:,b)] = sort(v1rk_inc{u}(:,b),'descend');
%         end
% 
%         %all 7 rankings, Spearman = correlation of the trial ranks
%         rk_all{u} = [-rk_peak{u} rk_dlf{u} rk_plf{u} v1rk_inc{u}];
%         [rk_rhoall{u}, rk_pvall{u}] = corr(rk_all{u}, 'type','Spearman');
%         s1v1_rho(u,:,:) = rk_rhoall{u}(1:nS, nS+1:end);
%     end
% 
%     %across animals, each condition on its own, per S1 x V1 pair: mean Fisher z (back to rho), t-test and signrank of z
%     %vs 0, Holm over the pairs (of that condition)
%     s1v1_n = zeros(nS,nV,ncond); %animals per pair
%     s1v1_meanrho = nan(nS,nV,ncond);
%     s1v1_p = nan(nS,nV,ncond); %t-test
%     s1v1_psr = nan(nS,nV,ncond); %signrank
%     s1v1_pholm = nan(nS,nV,ncond); %Holm-corrected t-test p over the tested pairs
%     for con = 1:ncond
%         for i = 1:nS
%             for j = 1:nV
%                 z = atanh(min(max(s1v1_rho(ucond == con,i,j), -0.999, 'includenan'), 0.999, 'includenan')); %Fisher z (clipped so rho = +-1 stays finite; 'includenan' keeps an animal without data NaN, not -0.999)
%                 z = z(isnan(z) == false);
%                 s1v1_n(i,j,con) = numel(z);
%                 s1v1_meanrho(i,j,con) = tanh(mean(z));
%                 if numel(z) >= min_animals
%                     [~,s1v1_p(i,j,con)] = ttest(z);
%                     s1v1_psr(i,j,con) = signrank(z);
%                 end
%             end
%         end
%         pc = s1v1_p(:,:,con);
%         ph = nan(nS,nV);
%         ok = find(isnan(pc) == false);
%         [ps,o] = sort(pc(ok));
%         nt = numel(ps);
%         ph(ok(o)) = min(1, cummax((nt - (1:nt)' + 1) .* ps));
%         s1v1_pholm(:,:,con) = ph;
%     end
% end
% 
% 
% %% Data Visualization: V1 trial rankings + S1 vs V1 rank comparison
% 
% %figure 1, one panel per animal (slider): the V1 trials ranked by each % change sum (same layout as the S1 ranking
% %figure): rank bars colored by trial number, the spread of each value, the weakest (blue) vs strongest (red) trial's
% %percent change per frequency (dashed lines = the range edges)
% %figure 2, one panel per animal (slider): all 7 rankings side by side (the same trial has the same color in every
% %bar), the 7 x 7 Spearman matrix (S1 x V1 block outlined), and the 12 S1 x V1 rank scatters
% %figure 3: across animals, the mean rho per S1 x V1 pair, each animal's rho, and the results table
% %(only needs the section above)
% if do_s1 == 1
%     weakcol = [0.10 0.35 0.85]; %weakest trial(s)
%     strongcol = [0.85 0.10 0.10]; %strongest trial(s)
%     bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
%     if color_animals == 1
%         anicols = lines(nmice); %one colour per animal
%         anicols = anicols(umouse,:); %per unit: both conditions of an animal in its colour
%     else
%         anicols = repmat([0.5 0.5 0.5],nunit,1);
%     end
%     useanimals = [];
%     for u = 1:nunit
%         if isempty(rk_all{u}) == false
%             useanimals(end+1) = u; %#ok<SAGROW>
%         end
%     end
%     npan = numel(useanimals);
% 
%     %--- figure 1: V1 trial rankings ---
%     v1fig = figure();
%     set(v1fig, 'Position', get(0, 'Screensize'));
%     for a = 1:npan
%         u = useanimals(a);
%         ntr = ntrials(u);
%         nx = max(1, min(rk_next, floor(ntr/2))); %trials averaged at each end
%         pan = uipanel(v1fig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
%             'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
%         tl = tiledlayout(pan, nV, 3, 'TileSpacing','compact', 'Padding','compact');
%         title(tl, char(ulab(u) + " V1 (" + numel(chanlist{u}) + " channels), " + ntr + ...
%             " trials: rankings by the " + null_post_ms(1) + "-" + null_post_ms(2) + " ms % change, summed over each range"), 'Interpreter','none')
% 
%         %column 1: the rank bars
%         ax = nexttile(tl, 1, [nV 1]);
%         image(ax, v1rk_order{u}, 'CDataMapping','scaled') %row = rank, value = trial number
%         colormap(ax, parula(ntr))
%         clim(ax, [0.5 ntr+0.5])
%         cb = colorbar(ax);
%         cb.Label.String = 'trial number';
%         xticks(ax, 1:nV)
%         xticklabels(ax, v1rk_names)
%         ylabel(ax, 'rank (1 = largest increase)')
%         title(ax, 'V1 rankings', 'FontSize',8)
% 
%         %columns 2 and 3, one row per ranking: histogram across trials + the weakest vs strongest trial(s)
%         specax = gobjects(1,nV);
%         for k = 1:nV
%             strong = v1rk_order{u}(1:nx,k); %trial numbers
%             weak = v1rk_order{u}(end-nx+1:end,k);
% 
%             ax = nexttile(tl, 3*(k-1) + 2);
%             histogram(ax, v1rk_inc{u}(:,k), 10, 'FaceColor',[0.6 0.6 0.6]) %10 bars
%             xline(ax, v1rk_inc{u}(weak,k), '-', 'Color',weakcol, 'LineWidth',1.5)
%             xline(ax, v1rk_inc{u}(strong,k), '-', 'Color',strongcol, 'LineWidth',1.5)
%             xlabel(ax, v1rk_names(k) + ", summed % change")
%             ylabel(ax, 'trials')
% 
%             ax = nexttile(tl, 3*(k-1) + 3);
%             hold(ax,'on')
%             plot(ax, tc_f, mean(v1rk_spec{u}(:,weak),2), '-', 'Color',weakcol, 'LineWidth',1, ...
%                 'DisplayName',"weakest (trial " + strjoin(string(weak'), ", ") + ")")
%             plot(ax, tc_f, mean(v1rk_spec{u}(:,strong),2), '-', 'Color',strongcol, 'LineWidth',1, ...
%                 'DisplayName',"strongest (trial " + strjoin(string(strong'), ", ") + ")")
%             yline(ax, 0, 'k', 'HandleVisibility','off')
%             if k <= nvb %the edges of the range(s) summed
%                 edges = v1rk_bands(k,:);
%             else
%                 edges = reshape(v1rk_bands(v1rk_sum,:), 1, []);
%             end
%             xline(ax, edges, '--', 'Color',[0.5 0.5 0.5], 'HandleVisibility','off')
%             hold(ax,'off')
%             xlim(ax, [tc_f(1) tc_f(end)])
%             xlabel(ax, 'Hz')
%             ylabel(ax, '% change')
%             legend(ax, 'Location','best', 'FontSize',7)
%             title(ax, "by " + v1rk_names(k))
%             specax(k) = ax;
%         end
%         linkaxes(specax, 'xy') %all on the same axes
%     end
% 
%     %--- figure 2: S1 vs V1, every ranking against every other ---
%     cmpfig = figure();
%     set(cmpfig, 'Position', get(0, 'Screensize'));
%     for a = 1:npan
%         u = useanimals(a);
%         ntr = ntrials(u);
%         pan = uipanel(cmpfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
%             'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
%         tl = tiledlayout(pan, 1, 7, 'TileSpacing','compact', 'Padding','compact'); %bars | matrix (2 wide) | scatters (4 wide)
%         title(tl, char(ulab(u) + ", " + ntr + " trials: S1 vs V1 trial rankings (Spearman on ranks; S1 and V1 " + ...
%             "also co-vary without a stimulus, the stim-free null comes next)"), 'Interpreter','none')
% 
%         %column 1: all 7 rank bars, S1 then V1
%         ax = nexttile(tl, 1);
%         image(ax, [rk_order{u} v1rk_order{u}], 'CDataMapping','scaled') %row = rank, value = trial number
%         colormap(ax, parula(ntr))
%         clim(ax, [0.5 ntr+0.5])
%         cb = colorbar(ax);
%         cb.Label.String = 'trial number';
%         xline(ax, nS + 0.5, 'k', 'LineWidth',2) %S1 | V1
%         xticks(ax, 1:nS+nV)
%         xticklabels(ax, rk_names_all)
%         xtickangle(ax, 90)
%         set(ax, 'FontSize',7)
%         ylabel(ax, 'rank (1 = strongest)')
% 
%         %column 2: the 7 x 7 Spearman matrix, S1 x V1 block outlined
%         ax = nexttile(tl, 2, [1 2]);
%         imagesc(ax, rk_rhoall{u})
%         colormap(ax, bwr)
%         clim(ax, [-1 1])
%         cb = colorbar(ax);
%         cb.Label.String = 'Spearman rho';
%         for i = 1:nS+nV
%             for j = 1:nS+nV
%                 text(ax, j, i, compose("%.2f",rk_rhoall{u}(i,j)), 'HorizontalAlignment','center', 'FontSize',7)
%             end
%         end
%         rectangle(ax, 'Position',[nS+0.5 0.5 nV nS], 'EdgeColor','k', 'LineWidth',2)
%         axis(ax, 'square')
%         xticks(ax, 1:nS+nV)
%         yticks(ax, 1:nS+nV)
%         xticklabels(ax, rk_names_all)
%         yticklabels(ax, rk_names_all)
% 
%         %the last columns: the S1 x V1 rank scatters (rank 1 = strongest), one row per S1 ranking, in their own grid
%         %(so the matrix's long labels don't shrink them)
%         tls = tiledlayout(tl, nS, nV, 'TileSpacing','compact', 'Padding','compact');
%         tls.Layout.Tile = 4;
%         tls.Layout.TileSpan = [1 4];
%         for i = 1:nS
%             for j = 1:nV
%                 ax = nexttile(tls, (i-1)*nV + j);
%                 plot(ax, tiedrank(-rk_all{u}(:,i)), tiedrank(-rk_all{u}(:,nS+j)), 'o', 'MarkerSize',3, ...
%                     'MarkerFaceColor','k', 'MarkerEdgeColor','none')
%                 axis(ax, 'square')
%                 xlim(ax, [0 ntr+1])
%                 ylim(ax, [0 ntr+1])
%                 set(ax, 'FontSize',6)
%                 text(ax, 0.03, 0.97, "rho " + compose("%.2f",rk_rhoall{u}(i,nS+j)) + ", p " + ...
%                     compose("%.3f",rk_pvall{u}(i,nS+j)), 'Units','normalized', 'VerticalAlignment','top', 'FontSize',7)
%                 xlabel(ax, s1rk_names(i) + " rank") %each row is a different S1 ranking
%                 if j == 1
%                     ylabel(ax, 'V1 rank')
%                 end
%                 if i == 1
%                     title(ax, v1rk_names(j), 'FontSize',8)
%                 end
%             end
%         end
%     end
% 
%     %--- figure 2b: the same S1 x V1 scatters with the actual values (own figure + slider, to sit next to figure 2) ---
%     %x = the S1 value as measured (neg peak in uV, more negative = stronger; 3-45 Hz change and absolute in uV^2/Hz),
%     %y = the V1 summed % change. rho and p = Spearman of the plotted values (so for the peak row the sign is flipped
%     %vs figure 2, where the peak is ranked strongest first)
%     s1vals = cell(1,nunit); %{units} [trials x 3] the S1 values as measured
%     for u = useanimals
%         s1vals{u} = [rk_peak{u} rk_dlf{u} rk_plf{u}];
%     end
%     s1units = ["neg peak (uV)", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz change (uV^2/Hz)", ...
%         rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz absolute (uV^2/Hz)"];
%     valfig = figure();
%     set(valfig, 'Position', get(0, 'Screensize'));
%     for a = 1:npan
%         u = useanimals(a);
%         pan = uipanel(valfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
%             'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
%         tl = tiledlayout(pan, nS, nV, 'TileSpacing','compact', 'Padding','compact');
%         title(tl, char(ulab(u) + ", " + ntrials(u) + " trials: S1 vs V1, actual values (Spearman rho on the plotted values)"), ...
%             'Interpreter','none')
%         for i = 1:nS
%             for j = 1:nV
%                 ax = nexttile(tl, (i-1)*nV + j);
%                 plot(ax, s1vals{u}(:,i), v1rk_inc{u}(:,j), 'o', 'MarkerSize',4, 'MarkerFaceColor','k', 'MarkerEdgeColor','none')
%                 [r,p] = corr(s1vals{u}(:,i), v1rk_inc{u}(:,j), 'type','Spearman');
%                 text(ax, 0.03, 0.97, "rho " + compose("%.2f",r) + ", p " + compose("%.3f",p), 'Units','normalized', ...
%                     'VerticalAlignment','top', 'FontSize',8)
%                 set(ax, 'FontSize',7)
%                 xlabel(ax, "S1 " + s1units(i))
%                 if j == 1
%                     ylabel(ax, 'V1 summed % change')
%                 end
%                 if i == 1
%                     title(ax, v1rk_names(j), 'FontSize',9)
%                 end
%             end
%         end
%     end
% 
%     %the sliders (find the panels by their Tag, so they still work in the saved figures)
%     for sfig = [v1fig cmpfig valfig]
%         if npan > 1
%             uicontrol(sfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
%                 'String','animal / condition:', 'HorizontalAlignment','right')
%             set(sfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right arrow keys step the slider too
%             uicontrol(sfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
%                 'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
%                 'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
%                 num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
%         end
%     end
% 
%     %--- figure 3: across animals, one row per condition ---
%     popfig = figure();
%     set(popfig, 'Position', get(0, 'Screensize'));
%     tl = tiledlayout(popfig, ncond, 2, 'TileSpacing','compact', 'Padding','compact');
%     title(tl, "S1 vs V1 trial rankings across animals, each condition on its own: mean Spearman rho (Fisher z), t-test of z vs 0, " + ...
%         "Holm over the pairs (* < 0.05, ** < 0.01, *** < 0.001)")
%     pairnames = strings(1,nS*nV);
%     for i = 1:nS
%         for j = 1:nV
%             pairnames((i-1)*nV + j) = s1rk_names(i) + " x " + v1rk_names(j);
%         end
%     end
%     for con = 1:ncond
%         cuse = useanimals(ucond(useanimals) == con); %this condition's units
% 
%         %left: the mean rho per pair, Holm stars
%         ax = nexttile(tl);
%         imagesc(ax, s1v1_meanrho(:,:,con))
%         colormap(ax, bwr)
%         clim(ax, [-1 1])
%         cb = colorbar(ax);
%         cb.Label.String = 'mean rho';
%         for i = 1:nS
%             for j = 1:nV
%                 stars = "";
%                 if s1v1_pholm(i,j,con) < 0.001
%                     stars = "***";
%                 elseif s1v1_pholm(i,j,con) < 0.01
%                     stars = "**";
%                 elseif s1v1_pholm(i,j,con) < 0.05
%                     stars = "*";
%                 end
%                 text(ax, j, i, compose("%.2f",s1v1_meanrho(i,j,con)) + stars, 'HorizontalAlignment','center', 'FontSize',9)
%             end
%         end
%         xticks(ax, 1:nV)
%         yticks(ax, 1:nS)
%         xticklabels(ax, v1rk_names)
%         yticklabels(ax, s1rk_names)
%         title(ax, cond_names(con) + ": " + numel(cuse) + " animals")
% 
%         %right: each animal's rho per pair (dots), the mean as a line
%         ax = nexttile(tl);
%         hold(ax,'on')
%         for i = 1:nS
%             for j = 1:nV
%                 pr = (i-1)*nV + j;
%                 for u = cuse
%                     plot(ax, pr, s1v1_rho(u,i,j), 'o', 'MarkerSize',5, 'MarkerEdgeColor','k', 'MarkerFaceColor',anicols(u,:), ...
%                         'HandleVisibility','off')
%                 end
%                 plot(ax, pr + [-0.3 0.3], s1v1_meanrho(i,j,con)*[1 1], 'k-', 'LineWidth',2, 'HandleVisibility','off')
%             end
%         end
%         for u = cuse %one legend entry per animal
%             plot(ax, NaN, NaN, 'o', 'MarkerEdgeColor','k', 'MarkerFaceColor',anicols(u,:), 'DisplayName',mice(umouse(u)))
%         end
%         yline(ax, 0, 'k', 'HandleVisibility','off')
%         hold(ax,'off')
%         xlim(ax, [0.5 nS*nV + 0.5])
%         ylim(ax, [-1 1])
%         xticks(ax, 1:nS*nV)
%         xticklabels(ax, pairnames)
%         ylabel(ax, 'Spearman rho (each animal)')
%         legend(ax, 'Location','eastoutside', 'Interpreter','none')
%         title(ax, cond_names(con))
%     end
% 
%     %the results table, one block of rows per condition
%     tabtxt = strings(ncond*nS*nV, 6);
%     rownames = strings(ncond*nS*nV, 1);
%     for con = 1:ncond
%         rhoc = s1v1_rho(ucond == con,:,:); %this condition's units
%         for i = 1:nS
%             for j = 1:nV
%                 pr = (con-1)*nS*nV + (i-1)*nV + j;
%                 rownames(pr) = cond_names(con) + ": " + pairnames((i-1)*nV + j);
%                 tabtxt(pr,:) = [string(s1v1_n(i,j,con)), compose("%.3f",s1v1_meanrho(i,j,con)), compose("%.3g",s1v1_p(i,j,con)), ...
%                     compose("%.3g",s1v1_psr(i,j,con)), compose("%.3g",s1v1_pholm(i,j,con)), ...
%                     compose("%.2f",min(rhoc(:,i,j))) + " to " + compose("%.2f",max(rhoc(:,i,j)))];
%             end
%         end
%     end
%     tabfig = figure();
%     uitable(tabfig, 'Data',cellstr(tabtxt), 'ColumnName',{'n animals','mean rho','t-test p','signrank p','Holm p (t)','rho range'}, ...
%         'RowName',cellstr(rownames), 'Units','normalized', 'Position',[0 0 1 0.95], 'FontSize',9);
%     uicontrol(tabfig, 'Style','text', 'Units','normalized', 'Position',[0 0.955 1 0.04], 'FontSize',10, ...
%         'String','S1 vs V1 trial rankings: Spearman rho per animal, mean via Fisher z, each condition on its own (descriptive, the stim-free null comes next)');
%     drawnow
% 
%     if plotsave == 1
%         if isfolder([save_directory '\Figures_StochResMulti']) == false
%             mkdir([save_directory '\Figures_StochResMulti'])
%         end
%         savefig(v1fig,[save_directory '\Figures_StochResMulti\V1_trialrank'],'compact')
%         savefig(cmpfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare'],'compact')
%         savefig(valfig,[save_directory '\Figures_StochResMulti\S1V1_valuecompare'],'compact')
%         savefig(popfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare_animals'],'compact')
%         savefig(tabfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare_table'],'compact')
%     end
% 
%     %the S1 vs V1 part of the report (its own variable, so a rerun doesn't pile up copies)
%     report_s1v1 = strings(0,1);
%     report_s1v1(end+1) = "S1 vs V1 trial rankings (Spearman on ranks, mean rho via Fisher z, t-test p, Holm p), each condition on its own:";
%     for con = 1:ncond
%         report_s1v1(end+1) = "   " + cond_names(con) + ":"; %#ok<SAGROW>
%         for i = 1:nS
%             for j = 1:nV
%                 report_s1v1(end+1) = "      " + s1rk_names(i) + " x " + v1rk_names(j) + ": mean rho " + ...
%                     compose("%.2f",s1v1_meanrho(i,j,con)) + ", p " + compose("%.3g",s1v1_p(i,j,con)) + ", Holm p " + ...
%                     compose("%.3g",s1v1_pholm(i,j,con)) + ", n = " + s1v1_n(i,j,con); %#ok<SAGROW>
%             end
%         end
%     end
%     report_s1v1(end+1) = "   (S1 and V1 also co-vary without a stimulus: the stim-free null comes next)";
%     disp(join(report_s1v1, newline))
% end
% 
% 
%(by-condition version, kept commented out: the pooled version in the condition-agnostic part runs instead and uses the
%same variable names, so uncommenting this would overwrite them)
% %% Data Analysis: S1 vs V1 per-frequency trial correlation (% change spectra)
% 
% %for each frequency: do trials with a bigger S1 % change also have a bigger V1 % change? Both areas the same measure,
% %each trial's null_post_ms % change per frequency (the time course added power: mean over the tc_post windows minus the
% %median of its own tc_base windows, as % of the median baseline over trials), median over the area's channels (S1: the
% %picked shanks; V1: v1rk_spec from the V1 ranking section). Spearman across the trials of each animal = one rho per
% %frequency; across animals mean Fisher z.
% %S1 and V1 also co-vary without a stimulus, so the rho is tested against a stim-free null, not against 0: fake trials
% %from the stim-free parts of the same trials (the power null's fake onsets), each trial one random fake onset, the SAME
% %one for S1 and V1 (the pairing is kept), then exactly the real steps, null_iter times. Per animal: the share of null
% %rho at least as big as the real one (one-sided). Across animals, draw by draw: the mean Fisher z of the real rho vs
% %the mean Fisher z of each draw; corrected over the frequencies with the max statistic (like the power null)
% if do_s1 == 1
%     if exist('v1rk_spec','var') == false
%         error('The per-frequency correlation needs v1rk_spec: run the V1 trial ranking section first')
%     end
%     disp('S1 vs V1: per-frequency trial correlation')
% 
%     %only the baseline and post windows are needed (the time course grid)
%     spwin = find(tc_base | tc_post); %windows computed
%     spbase = tc_base(spwin); %which of them are baseline
%     sppost = tc_post(spwin); %and which are post
% 
%     s1sp_spec = cell(1,nunit); %{units} [tc_f x trials] % change, median over the picked S1 channels
%     sp_rho = cell(1,nunit); %{units} [tc_f x 1] Spearman S1 vs V1 across trials
%     sp_p = cell(1,nunit); %{units} [tc_f x 1] its p
%     sp_rhoall = nan(nunit, tc_nf); % [units x tc_f]
%     for u = 1:nunit
%         if isempty(v1rk_spec{u}) || any(s1_use{u}) == false
%             continue
%         end
%         ntr = ntrials(u);
%         X = lfp_s1{u}(:,:,s1_use{u}); % [trials x t_lfp x picked channels] uV, single
%         nch = size(X,3);
% 
%         %S1 % change per trial and channel, the same steps as tc_trdlin
%         chspec = zeros(tc_nf, nch, ntr); % [tc_f x channels x trials] %
%         for ch = 1:nch
%             PtrL = zeros(tc_nf, ntr, numel(spwin)); % [freqs x trials x windows] uV^2/Hz
%             for iw = 1:numel(spwin)
%                 Y0 = double(X(:, t_lfp >= tc_starts(spwin(iw)) & t_lfp < tc_starts(spwin(iw)) + tc_win_ms, ch))'; % [window samples x trials]
%                 Y0 = Y0 - mean(Y0,1); %each trial's own mean out
%                 P = zeros(tc_nfft/2+1, ntr);
%                 for j = 1:tc_ntap
%                     Y = fft(Y0 .* tc_tapers(:,j), tc_nfft);
%                     P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
%                 end
%                 P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz
%                 P(2:end-1,:) = 2*P(2:end-1,:);
%                 PtrL(:,:,iw) = P(tc_fkeep,:);
%             end
%             trbaseL = median(PtrL(:,:,spbase),3); % [freqs x trials] each trial's own baseline
%             chspec(:,ch,:) = reshape(100 * (mean(PtrL(:,:,sppost),3) - trbaseL) ./ median(trbaseL,2), tc_nf, 1, ntr);
%         end
%         s1sp_spec{u} = reshape(median(chspec,2), tc_nf, ntr); %median over the picked channels
% 
%         %per frequency, S1 vs V1 across trials (Spearman = correlation of the trial ranks)
%         sp_rho{u} = nan(tc_nf,1);
%         sp_p{u} = nan(tc_nf,1);
%         for fi = 1:tc_nf
%             [sp_rho{u}(fi), sp_p{u}(fi)] = corr(s1sp_spec{u}(fi,:)', v1rk_spec{u}(fi,:)', 'type','Spearman');
%         end
%         sp_rhoall(u,:) = sp_rho{u}';
%     end
%     clear X PtrL chspec
% 
%     %across animals, each condition on its own, per frequency: mean Fisher z (back to rho)
%     spz = atanh(min(max(sp_rhoall, -0.999, 'includenan'), 0.999, 'includenan')); % [units x tc_f] Fisher z (clipped so rho = +-1 stays finite; 'includenan' keeps a unit without data NaN, not -0.999)
%     sp_n = zeros(tc_nf,ncond); % [tc_f x conditions] animals
%     sp_meanrho = nan(tc_nf,ncond); % [tc_f x conditions]
%     for con = 1:ncond
%         sp_n(:,con) = sum(isnan(spz(ucond == con,:)) == false, 1)';
%         sp_meanrho(:,con) = tanh(mean(spz(ucond == con,:), 1, 'omitnan'))';
%     end
% 
%     %the stim-free null (needs do_null = 1: the whole trial loaded + the power null's fake onsets)
%     spuse = find(all(isnan(sp_rhoall),2) == false)'; %animals with a real rho
%     sp_hasnull = do_null == 1 && isempty(spuse) == false;
%     if sp_hasnull == true
%         if exist('bidx','var') == false
%             error('The S1 vs V1 null needs the fake onsets of the power null: run the stim-free null section (do_null = 1, do_tc = 1) first')
%         end
%         disp('S1 vs V1: stim-free null of the per-frequency correlation')
%         tic
%         rng(rng_seed) %the same null on a re-run
%         spn_rho = nan(nunit, tc_nf, null_iter); % [units x tc_f x iterations] Spearman of the fake trials
%         spn_p = nan(nunit, tc_nf); % [units x tc_f] one-sided p of the real rho vs its own null
%         for u = spuse
%             ntr = ntrials(u);
% 
%             %each area: the spectra of every stim-free window (wst), then each fake onset's change and baseline
%             numA = cell(1,2); %{V1, S1} [(freqs*channels) x (trials*fake onsets)] uV^2/Hz, mean of the post windows minus the baseline, column = trial + (onset-1)*trials
%             baseA = cell(1,2); %{V1, S1} the same shape, median of the baseline windows
%             nchA = zeros(1,2);
%             for ar = 1:2
%                 if ar == 1
%                     X = lfp_raw{u}; % [trials x t_lfp x kept V1 channels] uV, single
%                 else
%                     X = lfp_s1{u}(:,:,s1_use{u}); % [trials x t_lfp x picked S1 channels] uV, single
%                 end
%                 nch = size(X,3);
%                 PL = zeros(tc_nf,nch,ntr,nw,'single'); % [freqs x channels x trials x windows] uV^2/Hz
%                 for ch = 1:nch
%                     for iw = 1:nw
%                         Y0 = double(X(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms, ch))'; % [window samples x trials]
%                         Y0 = Y0 - mean(Y0,1); %each trial's own mean out
%                         P = zeros(tc_nfft/2+1, ntr);
%                         for j = 1:tc_ntap
%                             Y = fft(Y0 .* tc_tapers(:,j), tc_nfft);
%                             P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
%                         end
%                         P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz (same as the time course)
%                         P(2:end-1,:) = 2*P(2:end-1,:);
%                         PL(:,ch,:,iw) = reshape(P(tc_fkeep,:), tc_nf, 1, ntr);
%                     end
%                 end
%                 B = zeros(tc_nf,nch,ntr,nt0,'single'); %each fake onset's baseline
%                 N = zeros(tc_nf,nch,ntr,nt0,'single'); %and its post windows minus that baseline
%                 for v = 1:nt0
%                     B(:,:,:,v) = median(PL(:,:,:,bidx(v,:)),4);
%                     N(:,:,:,v) = mean(PL(:,:,:,pidx(v,:)),4) - B(:,:,:,v);
%                 end
%                 baseA{ar} = reshape(B, tc_nf*nch, ntr*nt0);
%                 numA{ar} = reshape(N, tc_nf*nch, ntr*nt0);
%                 nchA(ar) = nch;
%             end
%             clear X PL B N P Y Y0
% 
%             %the draws: each trial a random fake onset (the same for S1 and V1), the real steps, Spearman per frequency
%             for it = 1:null_iter
%                 pick = randi(nt0, ntr, 1); %each trial's fake onset
%                 cols = (1:ntr)' + (pick-1)*ntr; %its column in numA / baseA
%                 rnk = cell(1,2); %{V1, S1} [trials x freqs] ranks of the % change
%                 for ar = 1:2
%                     pct = 100 * numA{ar}(:,cols) ./ median(baseA{ar}(:,cols),2); % [(freqs*channels) x trials] % change, as tc_trdlin
%                     spec = reshape(median(reshape(pct, tc_nf, nchA(ar), ntr),2), tc_nf, ntr); % [freqs x trials] median over channels
%                     rnk{ar} = tiedrank(double(spec')); %ranks of the trials, per frequency (column)
%                 end
%                 r1 = rnk{1} - mean(rnk{1},1);
%                 r2 = rnk{2} - mean(rnk{2},1);
%                 spn_rho(u,:,it) = sum(r1.*r2,1) ./ sqrt(sum(r1.^2,1) .* sum(r2.^2,1)); %Pearson of the ranks = Spearman
%             end
%             spn_p(u,:) = (1 + sum(spn_rho(u,:,:) >= sp_rhoall(u,:), 3)) / (null_iter + 1);
%             spn_p(u, isnan(sp_rhoall(u,:))) = NaN; %no real rho, no p
%         end
%         clear numA baseA pct spec rnk r1 r2
% 
%         %across animals, each condition on its own, draw by draw: the real mean Fisher z vs each draw's mean Fisher z
%         %over the same animals
%         spn_obs = nan(tc_nf,ncond); % [tc_f x conditions] z, the real mean
%         spn_popnull = nan(tc_nf,null_iter,ncond); % [tc_f x iterations x conditions] z
%         spn_mid = nan(tc_nf,ncond); % [tc_f x conditions] z, the null median
%         spn_ppop = nan(tc_nf,ncond); % [tc_f x conditions] one-sided, uncorrected
%         spn_thr = nan(1,ncond); %z above the null median, corrected over frequencies (max statistic)
%         spn_sig = false(tc_nf,ncond); % [tc_f x conditions] real rho above the null, corrected
%         for con = 1:ncond
%             cuse = spuse(ucond(spuse) == con);
%             if isempty(cuse)
%                 continue
%             end
%             spn_obs(:,con) = mean(spz(cuse,:), 1, 'omitnan')';
%             spn_popnull(:,:,con) = reshape(mean(atanh(min(max(spn_rho(cuse,:,:), -0.999, 'includenan'), 0.999, 'includenan')), 1, 'omitnan'), tc_nf, null_iter);
%             spn_mid(:,con) = median(spn_popnull(:,:,con), 2);
%             spn_ppop(:,con) = (1 + sum(spn_popnull(:,:,con) >= spn_obs(:,con), 2)) / (null_iter + 1);
%             spn_thr(con) = prctile(max(spn_popnull(:,:,con) - spn_mid(:,con), [], 1), 100*(1 - null_alpha));
%             spn_sig(:,con) = spn_obs(:,con) - spn_mid(:,con) > spn_thr(con);
%         end
%         elapsed_time = toc;
%         fprintf('S1 vs V1 null execution time: %.2f seconds\n', elapsed_time);
%     end
% end
% 
% 
% %% Data Visualization: S1 vs V1 per-frequency trial correlation
% 
% %figure 1, rho vs frequency: each animal thin, the mean over animals bold, on top of the stim-free null of that mean
% %(grey: median and 2.5-97.5 percentile band); red marks = frequencies above the null, corrected over frequencies
% %figure 2, one panel per animal (slider, or the left / right arrow keys): its real rho vs its own stim-free null
% %(only needs the section above)
% if do_s1 == 1
%     if color_animals == 1
%         anicols = lines(nmice); %one colour per animal
%         anicols = anicols(umouse,:); %per unit: both conditions of an animal in its colour
%     else
%         anicols = repmat([0.5 0.5 0.5],nunit,1);
%     end
%     nullcol = [0.85 0.85 0.85]; %the null band
%     sigcol = [0.85 0.1 0.1]; %the significance marks
% 
%     %--- figure 1: across animals, one panel per condition ---
%     spfig = figure();
%     set(spfig, 'Position', get(0, 'Screensize'));
%     tl = tiledlayout(spfig, 1, ncond, 'TileSpacing','compact');
%     if sp_hasnull == true
%         sptest = ["null = the same steps on stim-free fake trials (one random fake onset per trial, the same for S1 and V1)", ...
%             null_iter + " draws; one-sided (stim > stim-free), max-statistic corrected over frequencies, each condition its own null"];
%     else
%         sptest = "no stim-free null (do_null = 0): descriptive only, S1 and V1 also co-vary without a stimulus";
%     end
%     title(tl, ["S1 vs V1 per frequency: " + null_post_ms(1) + "-" + null_post_ms(2) + " ms % change of each trial, mean via Fisher z", ...
%         sptest], 'FontSize',9)
%     for con = 1:ncond
%         ax = nexttile(tl);
%         hold(ax,'on')
%         if sp_hasnull == true
%             snlo = tanh(prctile(spn_popnull(:,:,con),2.5,2)); %z back to rho
%             snhi = tanh(prctile(spn_popnull(:,:,con),97.5,2));
%             patch(ax, [tc_f; flipud(tc_f)], [snlo; flipud(snhi)], nullcol, 'EdgeColor','none', ...
%                 'DisplayName',"null 95% (stim-free, " + null_iter + " draws)")
%             plot(ax, tc_f, tanh(spn_mid(:,con)), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
%         end
%         for u = find(ucond == con)
%             if all(isnan(sp_rhoall(u,:))) == false
%                 plot(ax, tc_f, sp_rhoall(u,:), '-', 'Color',anicols(u,:), 'LineWidth',0.75, 'DisplayName',mice(umouse(u)))
%             end
%         end
%         plot(ax, tc_f, sp_meanrho(:,con), 'k-', 'LineWidth',2.5, 'DisplayName','mean (Fisher z)')
%         if sp_hasnull == true
%             plot(ax, tc_f(spn_sig(:,con)), -0.95*ones(nnz(spn_sig(:,con)),1), 's', 'Color',sigcol, 'MarkerFaceColor',sigcol, ...
%                 'MarkerSize',6, 'DisplayName',"above the null (corrected, alpha = " + null_alpha + ")")
%         end
%         yline(ax, 0, 'k', 'HandleVisibility','off')
%         hold(ax,'off')
%         xlim(ax, [tc_f(1) tc_f(end)])
%         ylim(ax, [-1 1])
%         xlabel(ax, 'Hz')
%         ylabel(ax, 'Spearman rho, S1 vs V1 across trials')
%         legend(ax, 'Location','southeast', 'Interpreter','none', 'FontSize',7)
%         title(ax, cond_names(con) + ": " + max(sp_n(:,con)) + " animals")
%     end
%     drawnow
% 
%     %--- figure 2: each animal vs its own null ---
%     if sp_hasnull == true
%         spnfig = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
%         set(spnfig, 'Position', get(0, 'Screensize'));
%         for a = 1:numel(spuse)
%             u = spuse(a);
%             rn = reshape(spn_rho(u,:,:), tc_nf, null_iter); % [tc_f x iterations] this animal's null rho
%             pan = uipanel(spnfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
%                 'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
%             ax = axes(pan);
%             hold(ax,'on')
%             patch(ax, [tc_f; flipud(tc_f)], [prctile(rn,2.5,2); flipud(prctile(rn,97.5,2))], nullcol, 'EdgeColor','none', ...
%                 'DisplayName','null 95%')
%             plot(ax, tc_f, median(rn,2), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
%             plot(ax, tc_f, sp_rhoall(u,:), 'k-', 'LineWidth',2, 'DisplayName','real trials')
%             sigan = spn_p(u,:)' < 0.05;
%             plot(ax, tc_f(sigan), -0.95*ones(nnz(sigan),1), 's', 'Color',sigcol, 'MarkerFaceColor',sigcol, ...
%                 'MarkerSize',5, 'DisplayName','p < 0.05 (one-sided, uncorrected)')
%             yline(ax, 0, 'k', 'HandleVisibility','off')
%             hold(ax,'off')
%             xlim(ax, [tc_f(1) tc_f(end)])
%             ylim(ax, [-1 1])
%             xlabel(ax, 'Hz')
%             ylabel(ax, 'Spearman rho, S1 vs V1 across trials')
%             legend(ax, 'Location','eastoutside')
%             title(ax, {char(ulab(u) + ": " + ntrials(u) + " trials, real rho vs its stim-free null"), ...
%                 char(null_iter + " draws, each trial one of " + nt0 + " fake onsets (the same for S1 and V1)")}, ...
%                 'Interpreter','none', 'FontSize',9)
%         end
% 
%         %the slider (finds the panels by their Tag, so it still works in the saved figure)
%         npan = numel(spuse);
%         if npan > 1
%             uicontrol(spnfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
%                 'String','animal / condition:', 'HorizontalAlignment','right')
%             uicontrol(spnfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
%                 'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
%                 'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
%                 num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
%         end
%         drawnow
%     end
% 
%     if plotsave == 1
%         if isfolder([save_directory '\Figures_StochResMulti']) == false
%             mkdir([save_directory '\Figures_StochResMulti'])
%         end
%         savefig(spfig,[save_directory '\Figures_StochResMulti\S1V1_perfreq_corr'],'compact')
%         if sp_hasnull == true
%             savefig(spnfig,[save_directory '\Figures_StochResMulti\S1V1_perfreq_corr_null_peranimal'],'compact')
%         end
%     end
% 
%     %the per-frequency part of the report
%     report_sp = strings(0,1);
%     report_sp(end+1) = "S1 vs V1 per-frequency trial correlation (" + null_post_ms(1) + "-" + null_post_ms(2) + " ms % change, Spearman, mean via Fisher z):";
%     if sp_hasnull == true
%         report_sp(end+1) = "   vs the stim-free null: " + null_iter + " draws, " + nt0 + " fake onsets per trial, " + ...
%             "one-sided, max-statistic corrected over frequencies, each condition its own null";
%         for con = 1:ncond
%             sg = spn_sig(:,con);
%             if any(sg)
%                 report_sp(end+1) = "   " + cond_names(con) + ": above the null at " + strjoin(compose("%.1f Hz (rho %.2f, null %.2f)", ...
%                     [tc_f(sg) tanh(spn_obs(sg,con)) tanh(spn_mid(sg,con))]), ", "); %#ok<SAGROW>
%             else
%                 report_sp(end+1) = "   " + cond_names(con) + ": no frequency above the null (corrected)"; %#ok<SAGROW>
%             end
%         end
%         for u = spuse
%             report_sp(end+1) = "   " + ulab(u) + ": " + nnz(spn_p(u,:) < 0.05) + " of " + tc_nf + ...
%                 " frequencies with p < 0.05 vs its own null (uncorrected)"; %#ok<SAGROW>
%         end
%     else
%         report_sp(end+1) = "   no stim-free null (do_null = 0): descriptive only, S1 and V1 also co-vary without a stimulus";
%     end
%     disp(join(report_sp, newline))
% end
% 
% 
% 



%(by-condition version, kept commented out: the pooled version in the condition-agnostic part runs instead and uses the
%same variable names, so uncommenting this would overwrite them)
% %Now beginning the S1 vs V1 coherence + Granger part
% 
% 
% %commented out for now (Roy's call): the condition comparison focuses on the envelope coupling. The two coherence
% %sections below are already adapted to units (animal x condition); to bring them back, uncomment them (select,
% %Ctrl+T) and set do_coh = 1. Their across-animal parts would still need splitting per condition
% 
% % %% Data Analysis: S1 vs V1 coherence, phase lag and Granger (post vs each pair's own stim-free null)
% % 
% % %do S1 and V1 oscillate together after the whisker stimulus, and which way does it go? Every kept V1 channel x every S1
% % %signal (coh_s1_mode: the picked-shank channels, each picked shank's mean LFP, or one mean), on the LFP as stored (no
% % %ERP taken out: V1 has no whisker ERP), in the post segment (null_post_ms: one stretch per trial, each trial's own mean
% % %out), pooled over trials and tapers, only at the coh_bands frequencies. Multitaper with the time course's smoothing
% % %(tc_nw over tc_win_ms, +/- 4 Hz), so the number of tapers follows the segment length (2 x coh_nw - 1, rounded down:
% % %7 for 1000 ms, 3 for 600 ms; 3 in the 500 ms time course windows):
% % %  1) coherence = |Sxy|^2 / (Sxx Syy), and |imaginary coherency| = |Im Sxy| / sqrt(Sxx Syy): only the part of the
% % %     coupling with a time lag, so a zero-lag signal both probes share (a common reference) can't make it
% % %  2) phase lag per band (ms): how fast the S1 vs V1 phase grows with frequency, from the coherency C of neighbouring
% % %     frequencies, 1000*angle(sum C(f+df) conj(C(f))) / (2 pi df). + = S1 leads V1 (high-coherence frequencies count
% % %     most). Descriptive, not tested: with no coherence (the stim-free draws) the phase is random, so its null says little
% % %  3) spectral Granger (Geweke), S1 -> V1 and V1 -> S1: does one probe's past help predict the other's next bins
% % %     beyond its own past? Both signals averaged into gc_bin_ms bins, a VAR model of order gc_order from the trial-pooled
% % %     (cross-)covariances (Whittle's recursion, as in NNx_StochRes_MUA_singleanimal.m)
% % %  4) time-reversed Granger: net Granger (S1 -> V1 minus V1 -> S1) minus the net Granger of the same data played
% % %     backwards (Haufe et al. 2013,
% % %     Winkler et al. 2016). A zero-lag signal both probes pick up (a common reference, volume conduction) gives the same
% % %     Granger both ways in time, so it cancels; a real lagged flow flips direction when time is reversed, so it doubles
% % %each one = the band mean of the post value, per pair. The test, per pair: is it above what the same pair shows with no
% % %stimulus? The same steps on fake trials from the stim-free parts of the same trials (outside null_excl_ms): each trial
% % %one random stim-free segment per draw (the same for S1, V1 and every pair of the animal), null_iter draws. The real
% % %post value as a robust z vs the pair's own draws (median, 1.4826 x MAD). Corrected over the animal's pairs with
% % %clusters (as the envelope coupling): neighboring pairs (coh_clust_mode) with z > coh_clust_z form a cluster, its mass
% % %= the sum of their z; a cluster counts if its mass beats the largest cluster mass of 1 - null_alpha of the draws.
% % %Coherence, |imag| and each Granger direction one-sided (above); the time-reversed Granger two-sided
% % %(clusters above and below kept apart, |mass| vs each draw's largest |mass|). The tapers, segments and fake onsets are
% % %made here (no time course or null section needed).
% % %Speed: every per-trial, per-segment quantity is worked out once, and each draw just sums other entries of it (a sparse
% % %matrix). Memory: the S1 signals' FFTs are kept for the animal (for a 1000 ms segment ~17 MB per S1 signal at 100
% % %trials, ~0.5 GB for 32; about half for 600 ms), and every pair's draws as band means (~50 KB per pair at 1000 draws,
% % %~0.1 GB for 2000 pairs)
% % if do_coh == 1
% %     if do_s1 ~= 1 || exist('s1_use','var') == false || exist('lfp_s1','var') == false
% %         error('The coherence needs lfp_s1 and s1_use: run the S1 loading and shank pick sections (do_s1 = 1) first')
% %     end
% %     if do_null ~= 1
% %         error('The coherence test needs the whole trial loaded (for the stim-free draws): set do_null = 1 in Setup and load again')
% %     end
% %     if any(coh_clust_mode == ["depth","s1shank"]) == false
% %         error('coh_clust_mode has to be "depth" or "s1shank"')
% %     end
% %     seglen = null_post_ms(2) - null_post_ms(1); %ms (= samples at 1 kHz), the post segment
% %     if gc_order*gc_bin_ms >= seglen/2
% %         error(['gc_order x gc_bin_ms (' num2str(gc_order*gc_bin_ms) ' ms) has to be well under half the segment (' num2str(seglen) ' ms)'])
% %     end
% %     if max(coh_bands(:)) >= 1000/gc_bin_ms/2
% %         error('coh_bands have to stay under the Granger Nyquist frequency (1000/gc_bin_ms/2)')
% %     end
% %     disp('Coherence: S1 vs V1 coherence, phase lag and Granger, every channel pair (this takes a while)')
% %     tic
% %     niter = null_iter;
% %     npg = 1 + niter; %pages: the real post, then each draw's fake post
% % 
% %     %the tapers (the time course's +/- Hz smoothing over the whole segment) and the frequencies kept (only those inside coh_bands)
% %     coh_nw = tc_nw*seglen/tc_win_ms; %time-halfbandwidth (4 for 1000 ms, 2.4 for 600 ms): the same +/- 4 Hz as the time course
% %     coh_tapers = dpss(seglen, coh_nw, floor(2*coh_nw) - 1); % [segment samples x tapers]
% %     % coh_tapers = dpss(tc_win_ms, tc_nw, 2*tc_nw - 1); %(500 ms windows pooled: replaced by one 1000 ms segment per trial, a longer stretch for each Granger fit)
% %     coh_ntap = size(coh_tapers,2);
% %     coh_nfft = 2^nextpow2(seglen);
% %     coh_fall = (0:coh_nfft/2)' * fs/coh_nfft; %Hz
% %     ncb = size(coh_bands,1);
% %     coh_fkeep = false(size(coh_fall));
% %     for b = 1:ncb
% %         coh_fkeep = coh_fkeep | (coh_fall >= coh_bands(b,1) & coh_fall <= coh_bands(b,2));
% %     end
% %     coh_f = coh_fall(coh_fkeep); % [freqs x 1] Hz
% %     coh_nf = numel(coh_f);
% % 
% %     %the segments: 1 = the real post, then the stim-free ones (starts on a tc_step_ms grid, fully outside null_excl_ms)
% %     cstretch = [t_lfp(1) null_excl_ms(1); null_excl_ms(2) t_lfp(end)+1]; %ms, the two stim-free parts
% %     cwst = []; %stim-free segment starts, ms
% %     for b = 1:2
% %         cwst = [cwst, cstretch(b,1) : tc_step_ms : cstretch(b,2) - seglen]; %#ok<AGROW>
% %     end
% %     coh_t0s = cwst - null_post_ms(1); %ms, the fake onsets (their post segment starts null_post_ms(1) after them)
% %     coh_nt0 = numel(coh_t0s);
% %     if coh_nt0 == 0
% %         error('No stim-free segment fits: shorten null_post_ms or narrow null_excl_ms')
% %     end
% %     cst = [null_post_ms(1) cwst]; %ms, segment starts
% %     nseg = numel(cst);
% %     cidx = zeros(seglen, nseg); % [segment samples x segments] samples within t_lfp
% %     for iw = 1:nseg
% %         cidx(:,iw) = find(t_lfp >= cst(iw) & t_lfp < cst(iw) + seglen);
% %     end
% % 
% %     %(500 ms windows pooled, replaced by the one segment above:)
% %     % %the real post windows: the time course grid's windows fully inside null_post_ms
% %     % cpst = tc_range_ms(1) : tc_step_ms : tc_range_ms(2) - tc_win_ms; %ms, window starts
% %     % cpst = cpst(cpst >= null_post_ms(1) & cpst + tc_win_ms <= null_post_ms(2));
% %     % npost = numel(cpst);
% %     % %the stim-free windows (same grid as the power null), and the fake onsets whose post windows all fit in them
% %     % cwst = []; %window starts, ms
% %     % for b = 1:2
% %     %     cwst = [cwst, cstretch(b,1) : tc_step_ms : cstretch(b,2) - tc_win_ms]; %#ok<AGROW>
% %     % end
% %     % ct0all = unique(cwst - cpst(1)); %candidate fake onsets
% %     % ct0ok = false(size(ct0all));
% %     % for v = 1:numel(ct0all)
% %     %     ct0ok(v) = all(ismember(cpst + ct0all(v), cwst)); %all its post windows stim-free
% %     % end
% %     % coh_t0s = ct0all(ct0ok); %ms, the usable fake onsets
% %     % coh_nt0 = numel(coh_t0s);
% %     % cpidx = zeros(coh_nt0, npost); %which of the cwst windows are each fake onset's post windows
% %     % for v = 1:coh_nt0
% %     %     [~,cpidx(v,:)] = ismember(cpst + coh_t0s(v), cwst);
% %     % end
% %     % %every window needed once (real post + stim-free), and where the real post windows sit in it
% %     % cst = unique([cpst cwst]); %ms, window starts
% %     % ncw = numel(cst);
% %     % cidx = zeros(tc_win_ms, ncw); % [window samples x windows] samples within t_lfp
% %     % for iw = 1:ncw
% %     %     cidx(:,iw) = find(t_lfp >= cst(iw) & t_lfp < cst(iw) + tc_win_ms);
% %     % end
% %     % [~,cpost] = ismember(cpst, cst);
% % 
% %     %the bands, and the measures (the phase lag is the last row of the figure, not tested)
% %     coh_fb = false(coh_nf, ncb); % [coh_f x bands]
% %     for b = 1:ncb
% %         coh_fb(:,b) = coh_f >= coh_bands(b,1) & coh_f <= coh_bands(b,2);
% %     end
% %     coh_bandnames = coh_bands(:,1)' + "-" + coh_bands(:,2)' + " Hz";
% %     dfreq = fs/coh_nfft; %Hz between neighbouring coh_f
% %     coh_names = ["coherence","|imaginary coherency|","Granger S1 -> V1","Granger V1 -> S1","Granger net minus time-reversed net"];
% %     ncm = numel(coh_names);
% %     coh_hmnames = [coh_names "phase lag (ms, + = S1 leads)"];
% %     coh_side = [1 1 1 1 2]; %the tested measures (coh_names): 1 = one-sided (above the null), 2 = two-sided
% %     nhm = numel(coh_hmnames);
% % 
% %     %Granger: bins, zero padding (so the lags -p..p don't wrap around), the frequency grid (= coh_f) and the 2 x 2 inverse
% %     gbin = gc_bin_ms*fs/1000; %samples per Granger bin
% %     ngb = floor(seglen/gbin); %bins per segment (a leftover part bin at the end is dropped)
% %     fs_gc = 1000/gc_bin_ms; %Hz
% %     gc_nfft = 2^nextpow2(ngb + gc_order);
% %     gc_lagrows = [gc_nfft-gc_order+1:gc_nfft, 1:gc_order+1]; %ifft rows of the lags -p..p
% %     gc_E = exp(-1i*2*pi*coh_f*(1:gc_order)/fs_gc); % [coh_f x lags] e^{-i 2 pi f k / fs}, for A(f) = I - sum_k A_k e^{-i 2 pi f k / fs}
% %     inv2 = @(M) cat(1, cat(2, M(2,2,:,:), -M(1,2,:,:)), cat(2, -M(2,1,:,:), M(1,1,:,:))) ./ (M(1,1,:,:).*M(2,2,:,:) - M(1,2,:,:).*M(2,1,:,:)); %inverse of every 2 x 2 page
% % 
% %     coh_s1lab = cell(1,nunit); %{units} (1 x S1 signals) what each S1 signal is, shank by shank, top to bottom
% %     coh_s1sh = cell(1,nunit); %{units} (1 x S1 signals) shank of each S1 signal (NaN for the one mean), for the neighbors and heatmap borders
% %     coh_s1row = cell(1,nunit); %{units} (1 x S1 signals) ProbeMaps row of each S1 channel (1 for shank means and the one mean)
% %     coh_pair = cell(1,nunit); %{units} [V1 ch (chanlist order) x S1 signals (coh_s1lab order) x bands x 5 measures] single, real post
% %     coh_lagpair = cell(1,nunit); %{units} [V1 ch x S1 signals x bands] ms, real post (descriptive)
% %     coh_pairz = cell(1,nunit); %{units} [V1 ch x S1 signals x bands x 5 (coh_names)] real post as a robust z vs the pair's own null
% %     coh_pairp = cell(1,nunit); %{units} the same shape, uncorrected p (one- or two-sided as coh_side)
% %     coh_pairnmid = cell(1,nunit); %{units} the same shape, each pair's null median
% %     coh_clid = cell(1,nunit); %{units} the same shape, cluster number of each pair (0 = in no cluster)
% %     coh_clsig = cell(1,nunit); %{units} the same shape, logical: in a significant cluster
% %     coh_clmass = cell(1,nunit); %{units}{bands x 5} (1 x clusters) mass of each real cluster (sum of z, negative for time-reversed Granger clusters below)
% %     coh_clp = cell(1,nunit); %{units}{bands x 5} (1 x clusters) p of each real cluster
% %     coh_clthr = nan(nunit, ncb, ncm); % [units x bands x 5] the cluster |mass| threshold
% %     % coh_pairsig = cell(1,nunit); %(max statistic over pairs, replaced by the clusters) logical: beyond the null, corrected over the animal's pairs
% %     % coh_pairthr = nan(nunit, ncb, nhm); %(replaced by coh_clthr) [units x bands x measures] the corrected z threshold
% %     rng(rng_seed) %the same null on a re-run
% %     for u = 1:nunit
% %         if ntrials(u) == 0 || any(s1_use{u}) == false || size(lfp_s1{u},1) ~= ntrials(u)
% %             continue
% %         end
% %         ntr = ntrials(u);
% %         nv = numel(chanlist{u});
% % 
% %         %the S1 signals (coh_s1_mode), the picked channels put shank by shank, top to bottom (as the TEMPORARY test)
% %         s1ch = find(s1_use{u}); %columns of lfp_s1 on the picked shanks
% %         [~,o] = sortrows([chshank_s1{u}(s1ch) chrow_s1{u}(s1ch)]);
% %         s1ch = s1ch(o);
% %         switch coh_s1_mode
% %             case "channel"
% %                 S1 = lfp_s1{u}(:,:,s1ch); % [trials x t_lfp x S1 signals] uV, single
% %                 coh_s1lab{u} = ("ch" + chanlist_s1{u}(s1ch) + " s" + chshank_s1{u}(s1ch) + " r" + chrow_s1{u}(s1ch))';
% %                 coh_s1sh{u} = chshank_s1{u}(s1ch)';
% %                 coh_s1row{u} = chrow_s1{u}(s1ch)';
% %             case "shank"
% %                 shs = unique(chshank_s1{u}(s1ch))';
% %                 S1 = zeros(ntr, numel(t_lfp), numel(shs), 'single');
% %                 for i = 1:numel(shs)
% %                     S1(:,:,i) = mean(lfp_s1{u}(:,:,s1ch(chshank_s1{u}(s1ch) == shs(i))),3); %that shank's mean LFP
% %                 end
% %                 coh_s1lab{u} = "shank " + shs;
% %                 coh_s1sh{u} = shs;
% %                 coh_s1row{u} = ones(size(shs)); %one "row": the neighbors are the next picked shank
% %             case "mean"
% %                 S1 = mean(lfp_s1{u}(:,:,s1ch),3);
% %                 coh_s1lab{u} = "mean of " + numel(s1ch) + " ch";
% %                 coh_s1sh{u} = NaN;
% %                 coh_s1row{u} = 1;
% %             otherwise
% %                 error('coh_s1_mode has to be "channel", "shank" or "mean"')
% %         end
% %         ns = size(S1,3);
% %         npair = nv*ns;
% % 
% %         %pooling a per-trial, per-segment quantity Q [rows x trials x segments] into the pages (the real post, then each
% %         %draw's fake post). The draws are shared by every pair of the animal: each trial one random stim-free segment per
% %         %draw. W adds the right (trial, segment) entries into each page (as the envelope coupling)
% %         pick = randi(coh_nt0, ntr, niter); % [trials x draws] each trial's stim-free segment (segment pick+1)
% %         wrow = (1:ntr)' + pick*ntr; % [trials x draws] row of (trial, segment) in trial + (segment-1)*trials
% %         wcol = repmat(2:npg, ntr, 1);
% %         W = sparse([(1:ntr)'; wrow(:)], [ones(ntr,1); wcol(:)], 1, ntr*nseg, npg); % [(trials*segments) x pages]
% %         pagesQ = @(Q) reshape(Q, size(Q,1), [])*W; % [rows x trials x segments] -> [rows x pages]
% %         %(500 ms windows pooled, replaced by the one segment:)
% %         % pick = randi(coh_nt0, ntr, niter); % [trials x draws] each trial's fake onset
% %         % wrow = (1:ntr)' + (pick-1)*ntr; % [trials x draws] row of (trial, its fake onset) in trial + (onset-1)*trials
% %         % wcol = repmat(1:niter, ntr, 1);
% %         % Wd = sparse(wrow(:), wcol(:), 1, ntr*coh_nt0, niter); % [(trials*onsets) x draws]
% %         % [~,wpos] = ismember(cwst, cst); %the stim-free windows in the window list
% %         % pwin = wpos(cpidx); % [onsets x post windows] each fake onset's post windows in the window list
% %         % pons = repmat((1:coh_nt0)', 1, npost);
% %         % Mp = sparse(pwin(:), pons(:), 1, ncw, coh_nt0); % [windows x onsets]
% %         % pagesQ = @(Q) [sum(Q(:,:,cpost),[2 3]), reshape(reshape(Q,[],ncw)*Mp, size(Q,1), [])*Wd]; % [rows x pages]
% % 
% %         coh_pair{u} = zeros(nv, ns, ncb, ncm, 'single');
% %         coh_lagpair{u} = zeros(nv, ns, ncb);
% %         pn = zeros(ncb, ncm, niter, npair, 'single'); %every pair's draws: fake post band means (the 5 tested measures)
% %         Fs = cell(1,ns); %{S1 signals} taper FFTs, kept for the pairs
% %         Gs = cell(1,ns); %{S1 signals} binned FFTs (Granger), kept for the pairs
% %         Ps_pg = cell(1,ns); %{S1 signals} pooled power [coh_f x pages]
% %         Rs_pg = cell(1,ns); %pooled autocovariance [lags 0..p x pages]
% % 
% %         %every signal in turn, S1 first (kept), then each V1 channel with every S1 signal
% %         for sig = 1:ns+nv
% %             if sig <= ns
% %                 X = S1(:,:,sig); % [trials x t_lfp] uV
% %             else
% %                 v = sig - ns;
% %                 X = lfp_raw{u}(:,:,v);
% %                 disp(['Coherence: ' char(ulab(u)) ', V1 channel ' num2str(v) ' of ' num2str(nv) ' x ' num2str(ns) ' S1 signals'])
% %             end
% % 
% %             %taper FFTs (coherence) and binned FFTs (Granger) of every trial in every segment
% %             F = complex(zeros(coh_nf, coh_ntap, ntr, nseg, 'single')); % [coh_f x tapers x trials x segments]
% %             Gf = complex(zeros(gc_nfft, ntr, nseg, 'single')); % [Granger fft x trials x segments]
% %             for iw = 1:nseg
% %                 Y0 = double(X(:, cidx(:,iw)))'; % [segment samples x trials] uV
% %                 Y0 = Y0 - mean(Y0,1); %each trial's own mean out
% %                 for j = 1:coh_ntap
% %                     Y = fft(Y0 .* coh_tapers(:,j), coh_nfft);
% %                     F(:,j,:,iw) = reshape(Y(coh_fkeep,:), coh_nf, 1, ntr);
% %                 end
% %                 Bw = reshape(mean(reshape(Y0(1:ngb*gbin,:), gbin, ngb, ntr),1), ngb, ntr); % [Granger bins x trials]
% %                 Gf(:,:,iw) = fft(Bw - mean(Bw,1), gc_nfft);
% %             end
% % 
% %             %its own power and autocovariance (lags 0..p), pooled into the pages
% %             Q = double(reshape(sum(abs(F).^2,2), coh_nf, ntr, nseg));
% %             P_pg = pagesQ(Q);
% %             R = ifft(abs(Gf).^2, [], 1, 'symmetric'); %E[x(t) x(t-k)] at lag k = row k+1
% %             R_pg = pagesQ(double(R(1:gc_order+1,:,:)));
% %             if sig <= ns
% %                 Fs{sig} = F;
% %                 Gs{sig} = Gf;
% %                 Ps_pg{sig} = P_pg;
% %                 Rs_pg{sig} = R_pg;
% %                 continue
% %             end
% % 
% %             %this V1 channel with every S1 signal
% %             for i = 1:ns
% %                 pr = v + (i-1)*nv; %pair number
% % 
% %                 %coherence, |imag| and the lag from the cross-spectrum S1 x conj(V1), pooled
% %                 Q = double(reshape(sum(Fs{i} .* conj(F),2), coh_nf, ntr, nseg));
% %                 Sxy = pagesQ(Q); % [coh_f x pages]
% %                 AB = P_pg .* Ps_pg{i};
% %                 meas = zeros(coh_nf, ncm, npg); % [coh_f x measures x pages]
% %                 meas(:,1,:) = reshape(abs(Sxy).^2 ./ AB, coh_nf, 1, npg);
% %                 meas(:,2,:) = reshape(abs(imag(Sxy)) ./ sqrt(AB), coh_nf, 1, npg);
% %                 %the lag, real post only (descriptive, no draws)
% %                 Cy = Sxy(:,1) ./ sqrt(AB(:,1)); %coherency
% %                 for b = 1:ncb
% %                     fi = find(coh_fb(:,b));
% %                     coh_lagpair{u}(v,i,b) = 1000*angle(sum(Cy(fi(2:end)) .* conj(Cy(fi(1:end-1))))) / (2*pi*dfreq);
% %                 end
% %                 % lagpg = zeros(ncb, npg); %(the lag of every draw too, for its test: dropped, the lag is descriptive now)
% %                 % for b = 1:ncb
% %                 %     fi = find(coh_fb(:,b));
% %                 %     lagpg(b,:) = 1000*angle(sum(Cy(fi(2:end),:) .* conj(Cy(fi(1:end-1),:)),1)) / (2*pi*dfreq);
% %                 % end
% % 
% %                 %Granger: the cross-covariance E[v(t) s(t-k)] at lags -p..p, pooled, then the autocovariance sequence
% %                 %of x = [V1; S1] for every page: G(:,:,k+1,page) = E[x(t) x(t-k)'], k = 0..p
% %                 R = ifft(Gf .* conj(Gs{i}), [], 1, 'symmetric');
% %                 Rvs = pagesQ(double(R(gc_lagrows,:,:))); % [lags -p..p x pages]
% %                 G = zeros(2,2,gc_order+1,npg);
% %                 G(1,1,:,:) = reshape(R_pg, 1,1,gc_order+1,npg);
% %                 G(2,2,:,:) = reshape(Rs_pg{i}, 1,1,gc_order+1,npg);
% %                 G(1,2,:,:) = reshape(Rvs(gc_order+1 + (0:gc_order),:), 1,1,gc_order+1,npg); %E[v(t) s(t-k)]
% %                 G(2,1,:,:) = reshape(Rvs(gc_order+1 - (0:gc_order),:), 1,1,gc_order+1,npg); %E[s(t) v(t-k)] = E[v(t) s(t+k)]
% %                 %twice: 1) as recorded, 2) time-reversed. Reversing time just transposes every lag's covariance
% %                 %(E[x(-t) x(-t+k)'] = G(k)'), so no new FFTs are needed
% %                 for tdir = 1:2
% %                     if tdir == 2
% %                         G = permute(G, [2 1 3 4]); %the time-reversed autocovariance sequence
% %                     end
% %                     %VAR(p) model from G: Whittle's recursion (multivariate Levinson), every page at once
% %                     Af = zeros(2,2,gc_order,npg); %forward coefficients A_1..A_p
% %                     Ab = zeros(2,2,gc_order,npg); %backward coefficients
% %                     Vf = G(:,:,1,:); %forward error covariance
% %                     Vb = G(:,:,1,:); %backward error covariance
% %                     for o = 1:gc_order
% %                         D = G(:,:,o+1,:);
% %                         for j = 1:o-1
% %                             D = D - pagemtimes(Af(:,:,j,:), G(:,:,o-j+1,:));
% %                         end
% %                         Am = pagemtimes(D, inv2(Vb));
% %                         Bm = pagemtimes(permute(D,[2 1 3 4]), inv2(Vf));
% %                         Afo = Af; %last order's coefficients (both updates need the old ones)
% %                         Abo = Ab;
% %                         for j = 1:o-1
% %                             Af(:,:,j,:) = Afo(:,:,j,:) - pagemtimes(Am, Abo(:,:,o-j,:));
% %                             Ab(:,:,j,:) = Abo(:,:,j,:) - pagemtimes(Bm, Afo(:,:,o-j,:));
% %                         end
% %                         Af(:,:,o,:) = Am;
% %                         Ab(:,:,o,:) = Bm;
% %                         Vf = Vf - pagemtimes(Am, permute(D,[2 1 3 4]));
% %                         Vb = Vb - pagemtimes(Bm, D);
% %                     end
% %                     %spectral Granger (Geweke): transfer function H(f) = inv(I - sum_k A_k e^{-i 2 pi f k / fs}), noise covariance Vf
% %                     Asum = pagemtimes(reshape(Af,4,gc_order,npg), gc_E.'); % [4 (a11 a21 a12 a22) x coh_f x pages]
% %                     a11 = 1 - Asum(1,:,:);
% %                     a21 = -Asum(2,:,:);
% %                     a12 = -Asum(3,:,:);
% %                     a22 = 1 - Asum(4,:,:);
% %                     dt = a11.*a22 - a12.*a21;
% %                     H11 = a22./dt;
% %                     H12 = -a12./dt;
% %                     H21 = -a21./dt;
% %                     H22 = a11./dt;
% %                     S11 = reshape(Vf(1,1,1,:),1,1,npg); %noise (co)variances
% %                     S12 = reshape(Vf(1,2,1,:),1,1,npg);
% %                     S22 = reshape(Vf(2,2,1,:),1,1,npg);
% %                     Svv = abs(H11).^2.*S11 + 2*real(H11.*conj(H12)).*S12 + abs(H12).^2.*S22; % [1 x coh_f x pages] V1 spectrum
% %                     Sss = abs(H21).^2.*S11 + 2*real(H21.*conj(H22)).*S12 + abs(H22).^2.*S22; %S1 spectrum
% %                     f12 = real(log(Svv ./ (Svv - (S22 - S12.^2./S11).*abs(H12).^2))); %S1 -> V1 (tiny imaginary rounding dropped)
% %                     f21 = real(log(Sss ./ (Sss - (S11 - S12.^2./S22).*abs(H21).^2))); %V1 -> S1
% %                     if tdir == 1
% %                         meas(:,3,:) = reshape(f12, coh_nf, 1, npg);
% %                         meas(:,4,:) = reshape(f21, coh_nf, 1, npg);
% %                         gnet = f12 - f21; %net, only needed for the time-reversed measure (not tested on its own)
% %                     else
% %                         meas(:,5,:) = reshape(gnet - (f12 - f21), coh_nf, 1, npg); %net minus the time-reversed net
% %                     end
% %                 end
% % 
% %                 %band means of every page (5 measures): keep the real post, and every draw's fake post
% %                 bm = zeros(ncb, ncm, npg); % [bands x 5 x pages]
% %                 for b = 1:ncb
% %                     bm(b,:,:) = mean(meas(coh_fb(:,b),:,:),1);
% %                 end
% %                 coh_pair{u}(v,i,:,:) = reshape(bm(:,:,1), 1,1,ncb,ncm);
% %                 pn(:,:,:,pr) = bm(:,:,2:end);
% %             end
% %         end
% %         clear S1 X F Gf Fs Gs Q R Y Y0 G Af Ab Afo Abo
% % 
% %         %neighbors (coh_clust_mode, as the envelope coupling): V1 always same row, next shank; S1 channels the same for
% %         %"depth", same shank, next row for "s1shank"; S1 shank means: the next picked shank; the one S1 mean: none (V1
% %         %neighbors only). "next" = the next KEPT channel in that row (or on that shank)
% %         Anb = cell(1,2); %{V1, S1} [channels x channels] logical
% %         for ar = 1:2
% %             if ar == 1
% %                 rw = chrow{u};
% %                 sh = chshank{u};
% %             else
% %                 rw = coh_s1row{u}';
% %                 sh = coh_s1sh{u}';
% %             end
% %             if ar == 1 || coh_clust_mode == "depth" || coh_s1_mode ~= "channel"
% %                 grp = rw; %same row, next shank
% %                 ord = sh;
% %             else
% %                 grp = sh; %same shank, next row
% %                 ord = rw;
% %             end
% %             Anb{ar} = false(numel(grp));
% %             for g = unique(grp)'
% %                 in = find(grp == g);
% %                 [~,o] = sort(ord(in));
% %                 in = in(o);
% %                 for j = 1:numel(in)-1
% %                     Anb{ar}(in(j),in(j+1)) = true;
% %                     Anb{ar}(in(j+1),in(j)) = true;
% %                 end
% %             end
% %         end
% %         %pairs (v + (i-1)*nv) are neighbors if they share the S1 signal and their V1 channels are neighbors, or the other way
% %         Ap = (kron(sparse(double(Anb{2})), speye(nv)) + kron(speye(ns), sparse(double(Anb{1})))) > 0; % [pairs x pairs]
% % 
% %         %each pair against its own null as a robust z (median, 1.4826 x MAD of the pair's draws), then clusters in the
% %         %real post and in every draw. One-sided (above) for coherence, |imag| and each Granger direction; the time-reversed
% %         %Granger two-sided: clusters above and below kept apart, each draw keeps its largest |mass|
% %         coh_pairz{u} = nan(nv, ns, ncb, ncm);
% %         coh_pairp{u} = nan(nv, ns, ncb, ncm);
% %         coh_pairnmid{u} = nan(nv, ns, ncb, ncm);
% %         coh_clid{u} = zeros(nv, ns, ncb, ncm);
% %         coh_clsig{u} = false(nv, ns, ncb, ncm);
% %         coh_clmass{u} = cell(ncb, ncm);
% %         coh_clp{u} = cell(ncb, ncm);
% %         sides = [1 -1]; %above, then below (two-sided only)
% %         for k = 1:ncm
% %             for b = 1:ncb
% %                 nb = double(reshape(pn(b,k,:,:), niter, npair)); % [draws x pairs] each pair's fake post values
% %                 rb = double(reshape(coh_pair{u}(:,:,b,k), 1, npair)); % [1 x pairs] the real post value
% %                 mid = median(nb,1);
% %                 sc = 1.4826*median(abs(nb - mid),1); %robust SD of each pair's null
% %                 zall = ([rb; nb] - mid) ./ sc; % [pages x pairs] the real post, then each draw, as z
% %                 coh_pairz{u}(:,:,b,k) = reshape(zall(1,:), nv, ns);
% %                 coh_pairnmid{u}(:,:,b,k) = reshape(mid, nv, ns);
% %                 if coh_side(k) == 1
% %                     coh_pairp{u}(:,:,b,k) = reshape((1 + sum(nb >= rb,1)) / (niter + 1), nv, ns);
% %                 else
% %                     coh_pairp{u}(:,:,b,k) = reshape((1 + sum(abs(nb - mid) >= abs(rb - mid),1)) / (niter + 1), nv, ns);
% %                 end
% % 
% %                 %clusters: neighboring pairs beyond coh_clust_z (on one side), mass = the sum of their z
% %                 lab1 = zeros(1, npair); %the real post's cluster number of each pair
% %                 mass1 = zeros(1,0); %the real post's cluster masses
% %                 maxmass = zeros(niter,1); %each draw's largest cluster |mass| (0 = no cluster)
% %                 for pg = 1:npg
% %                     mass = zeros(1,0);
% %                     for sgn = sides(1:coh_side(k))
% %                         in = find(sgn*zall(pg,:) > coh_clust_z);
% %                         if isempty(in)
% %                             continue
% %                         end
% %                         lab = conncomp(graph(Ap(in,in))); %cluster number of each pair beyond the threshold
% %                         if pg == 1
% %                             lab1(in) = lab + numel(mass); %below clusters numbered after the above ones
% %                         end
% %                         mass = [mass, accumarray(lab', zall(pg,in)')']; %#ok<AGROW>
% %                     end
% %                     if pg == 1
% %                         mass1 = mass;
% %                     elseif isempty(mass) == false
% %                         maxmass(pg-1) = max(abs(mass));
% %                     end
% %                 end
% %                 coh_clthr(u,b,k) = prctile(maxmass, 100*(1 - null_alpha));
% %                 coh_clmass{u}{b,k} = mass1;
% %                 coh_clp{u}{b,k} = (1 + sum(maxmass >= abs(mass1),1)) / (niter + 1);
% %                 coh_clid{u}(:,:,b,k) = reshape(lab1, nv, ns);
% %                 coh_clsig{u}(:,:,b,k) = reshape(ismember(lab1, find(abs(mass1) > coh_clthr(u,b,k))), nv, ns);
% %             end
% %         end
% %         clear pn nb zall
% %         %(the max statistic over pairs, replaced by the clusters above: a pair counted if its own z beat the largest
% %         %chance z over all the animal's pairs, which misses coupling spread thinly over neighboring channels)
% %         % zn = (nb - mid) ./ sc; % [draws x pairs]
% %         % zr = (rb - mid) ./ sc;
% %         % if coh_side(k) == 1
% %         %     coh_pairthr(u,b,k) = prctile(max(zn,[],2), 100*(1 - null_alpha)); %the largest chance z over the pairs
% %         %     coh_pairsig{u}(:,:,b,k) = reshape(zr > coh_pairthr(u,b,k), nv, ns);
% %         % else
% %         %     coh_pairthr(u,b,k) = prctile(max(abs(zn),[],2), 100*(1 - null_alpha));
% %         %     coh_pairsig{u}(:,:,b,k) = reshape(abs(zr) > coh_pairthr(u,b,k), nv, ns);
% %         % end
% %     end
% %     cohuse = find(cellfun(@isempty, coh_pairz) == false); %animals with pairs
% %     elapsed_time = toc;
% %     fprintf('coherence execution time: %.2f seconds\n', elapsed_time);
% % end
% % 
% % 
% % %% Data Visualization: S1 vs V1 coherence, phase lag and Granger
% % 
% % %one figure, one panel per animal (slider, or the left / right arrow keys): every S1 signal (rows) x V1 channel
% % %(columns), in the order of the cluster neighbors so each cluster is one patch (as the envelope figure: V1 row by row,
% % %shanks within a row; S1 the same for "depth", shank by shank for "s1shank"; shank means by shank), black lines between
% % %the rows (or S1 shanks). One row of heatmaps per tested measure (coherence, |imag|, Granger S1 -> V1, V1 -> S1, net
% % %minus time-reversed net), one column per coh_bands band. Each heatmap shows the tested value: the pair's post value
% % %as a z vs its own stim-free draws (0 = what the pair shows with no stimulus, white), one color scale per row; o = in a
% % %significant cluster (one-sided rows: above; the time-reversed Granger row: either way). Last row: the phase lag (ms, + = S1
% % %leads), only for the pairs in a significant coherence cluster (descriptive, not tested). Only needs the section above
% % if do_coh == 1
% %     bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
% % 
% %     %--- each animal's pairs ---
% %     cohpfig = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
% %     set(cohpfig, 'Position', get(0, 'Screensize'));
% %     for a = 1:numel(cohuse)
% %         u = cohuse(a);
% %         nv = numel(chanlist{u});
% %         ns = numel(coh_s1lab{u});
% % 
% %         %the order of the neighbors, and where one row (or S1 shank) ends and the next begins
% %         [~,ordv] = sortrows([chrow{u} chshank{u}]); %V1 row by row, shanks within a row
% %         v1brk = find(diff(chrow{u}(ordv)) ~= 0) + 0.5;
% %         if coh_clust_mode == "depth" || coh_s1_mode ~= "channel"
% %             [~,ords] = sortrows([coh_s1row{u}' coh_s1sh{u}']); %S1 row by row too (shank means: shank by shank)
% %             s1brk = find(diff(coh_s1row{u}(ords)) ~= 0) + 0.5;
% %         else
% %             ords = (1:ns)'; %S1 shank by shank, top to bottom (as stored)
% %             s1brk = find(diff(coh_s1sh{u}) ~= 0) + 0.5;
% %         end
% %         % ord = chorder{u}; %(V1 shank by shank, top to bottom: replaced by the neighbor order, so clusters are patches)
% %         % s1brk = find(diff(coh_s1sh{u}) ~= 0) + 0.5; %between S1 rows
% %         % v1brk = find(diff(chshank{u}(ord)) ~= 0) + 0.5; %between V1 columns
% %         pan = uipanel(cohpfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
% %             'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
% %         for k = 1:nhm
% %             %one color scale per row (both bands), 0 in the middle
% %             if k <= ncm
% %                 vals = coh_pairz{u}(ordv,ords,:,k); % [V1 ch x S1 signals x bands] z vs the pair's own null
% %             else
% %                 vals = coh_lagpair{u}(ordv,ords,:); % [V1 ch x S1 signals x bands] ms
% %                 vals(coh_clsig{u}(ordv,ords,:,1) == false) = NaN; %only the pairs in a significant coherence cluster
% %             end
% %             lim = max(abs(vals),[],'all');
% %             for b = 1:ncb
% %                 val = vals(:,:,b)'; % [S1 signals x V1 ch]
% %                 ax = subplot(nhm, ncb, (k-1)*ncb + b, 'Parent',pan);
% %                 h = imagesc(ax, val);
% %                 set(h, 'AlphaData', double(isnan(val) == false)) %no value = blank
% %                 colormap(ax, bwr)
% %                 if lim > 0 && isfinite(lim)
% %                     clim(ax, [-lim lim])
% %                 end
% %                 cb = colorbar(ax);
% %                 if isempty(s1brk) == false
% %                     yline(ax, s1brk, 'k-', 'LineWidth',1.5) %row (or S1 shank) borders
% %                 end
% %                 if isempty(v1brk) == false
% %                     xline(ax, v1brk, 'k-', 'LineWidth',1.5)
% %                 end
% % 
% %                 if k <= ncm
% %                     %circle the pairs in a significant cluster
% %                     [ri,ci] = find(coh_clsig{u}(ordv,ords,b,k)'); %S1 rows x V1 columns, like the heatmap
% %                     hold(ax,'on')
% %                     plot(ax, ci, ri, 'o', 'MarkerEdgeColor','k', 'MarkerFaceColor','w', 'MarkerSize',4)
% %                     hold(ax,'off')
% %                     cb.Label.String = 'z vs own stim-free null';
% %                     if coh_side(k) == 1
% %                         sidetxt = "one-sided, clusters of z > " + coh_clust_z + ", mass > ";
% %                     else
% %                         sidetxt = "two-sided, clusters of |z| > " + coh_clust_z + ", |mass| > ";
% %                     end
% %                     nsig = sum(abs(coh_clmass{u}{b,k}) > coh_clthr(u,b,k));
% %                     title(ax, {char(coh_hmnames(k) + ", " + coh_bandnames(b)), ...
% %                         char(sidetxt + compose("%.1f", coh_clthr(u,b,k)) + ": " + nsig + " clusters, " + numel(ri) + ...
% %                         " of " + nv*ns + " pairs")}, 'FontSize',8)
% %                 else
% %                     cb.Label.String = 'ms, + = S1 leads';
% %                     title(ax, {char(coh_hmnames(k) + ", " + coh_bandnames(b)), ...
% %                         'descriptive (not tested), pairs in a significant coherence cluster'}, 'FontSize',8)
% %                 end
% % 
% %                 yticks(ax, 1:ns)
% %                 yticklabels(ax, coh_s1lab{u}(ords))
% %                 tickstep = max(1, round(nv/32)); %don't label every channel when there are many
% %                 xticks(ax, 1:tickstep:nv)
% %                 xticklabels(ax, "ch" + chanlist{u}(ordv(1:tickstep:nv)) + " s" + chshank{u}(ordv(1:tickstep:nv)) + ...
% %                     " r" + chrow{u}(ordv(1:tickstep:nv)))
% %                 xtickangle(ax, 90)
% %                 ax.FontSize = 7;
% %                 ylabel(ax, 'S1 signal')
% %                 xlabel(ax, 'V1 channel')
% %             end
% %         end
% %         sgtitle(pan, ulab(u) + ": " + ntrials(u) + " trials, post (" + null_post_ms(1) + "-" + null_post_ms(2) + ...
% %             " ms, one segment) vs each pair's own stim-free null (" + niter + " draws), every S1 signal (" + coh_s1_mode + ...
% %             ") x V1 channel, clusters: " + coh_clust_mode, 'Interpreter','none')
% %     end
% % 
% %     %the slider (finds the panels by their Tag, so it still works in the saved figure)
% %     npan = numel(cohuse);
% %     if npan > 1
% %         uicontrol(cohpfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
% %             'String','animal / condition:', 'HorizontalAlignment','right')
% %         uicontrol(cohpfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
% %             'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
% %             'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
% %             num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
% %     end
% %     drawnow
% % 
% %     if plotsave == 1
% %         if isfolder([save_directory '\Figures_StochResMulti']) == false
% %             mkdir([save_directory '\Figures_StochResMulti'])
% %         end
% %         savefig(cohpfig,[save_directory '\Figures_StochResMulti\S1V1_coherence_granger_pairs'],'compact')
% %     end
% % 
% %     %the coherence part of the report: per animal, measure and band, each significant cluster
% %     report_coh = strings(0,1);
% %     report_coh(end+1) = "S1 vs V1 coherence, phase lag and Granger (" + coh_s1_mode + " S1 signals, post " + null_post_ms(1) + "-" + ...
% %         null_post_ms(2) + " ms as one segment vs each pair's own stim-free null, " + niter + " draws, " + coh_nt0 + ...
% %         " stim-free segments per trial; clusters: " + coh_clust_mode + ", z > " + coh_clust_z + "):";
% %     for u = cohuse
% %         report_coh(end+1) = "   " + ulab(u) + ": " + numel(chanlist{u}) + " V1 channels x " + numel(coh_s1lab{u}) + ...
% %             " S1 signals = " + numel(chanlist{u})*numel(coh_s1lab{u}) + " pairs"; %#ok<SAGROW>
% %         for k = 1:ncm
% %             for b = 1:ncb
% %                 sig = find(abs(coh_clmass{u}{b,k}) > coh_clthr(u,b,k));
% %                 report_coh(end+1) = "      " + coh_names(k) + ", " + coh_bandnames(b) + ": " + numel(sig) + ...
% %                     " significant clusters (|mass| > " + compose("%.1f", coh_clthr(u,b,k)) + ")"; %#ok<SAGROW>
% %                 for c = sig
% %                     report_coh(end+1) = "         cluster: " + sum(coh_clid{u}(:,:,b,k) == c, 'all') + " pairs, mass " + ...
% %                         compose("%.1f", coh_clmass{u}{b,k}(c)) + ", p = " + compose("%.3f", coh_clp{u}{b,k}(c)); %#ok<SAGROW>
% %                 end
% %             end
% %         end
% %     end
% %     disp(join(report_coh, newline))
% % end
% 
% 
% 
% %% Data Analysis: S1 vs V1 band-power envelope coupling (post vs each pair's own stim-free null)
% 
% %do S1 and V1 band POWER go up and down together after the whisker stimulus, at any phase? (SR needs whisker-driven
% %noise in V1, not phase locking, so the coherence can miss it). Every kept V1 channel x every S1 channel of the picked
% %shanks, on the LFP as stored (no ERP taken out), per env_bands band:
% %  1) envelopes: each channel's whole trial bandpassed (zero-phase Butterworth) and Hilbert transformed, the amplitude
% %     averaged into env_bin_ms bins
% %  2) envelope correlation in the post segment (null_post_ms, one stretch per trial), each trial's own mean out, pooled
% %     over trials: sum xy / sqrt(sum xx * sum yy)
% %  3) orthogonalized envelope correlation: the part of V1 at zero lag with S1 is taken out before its envelope is made
% %     (|V1 orth S1| = |V1| |sin(phase difference)|), and the other way round; the two correlations averaged (Hipp et al.
% %     2012). A signal both probes share at zero lag (a common reference) can't make it
% %  4) each one minus its trial-shuffle predictor: the same correlation between DIFFERENT trials (S1 of trial i with V1
% %     of trial j, every i ~= j, worked out exactly from the trial sums). That's what the stimulus-locked power time
% %     course both areas share gives on its own, so excess = real - shuffle is only the trial-by-trial co-fluctuation
% %  5) lead / lag (descriptive, not tested): the peak of the excess cross-correlation of the envelopes within
% %     +/- env_lag_ms (the shifted bins come from outside the segment), + = S1 power leads V1
% %The test, per pair: the real excess as a robust z vs the same pair's excess on fake trials from the stim-free parts of
% %the same trials (each trial one random stim-free segment per draw, the same for every pair and band, null_iter draws;
% %median, 1.4826 x MAD), one-sided (above). Corrected over the animal's pairs with clusters: neighboring pairs
% %(env_clust_mode) with z > env_clust_z form a cluster, its mass = the sum of their z; a cluster counts if its mass beats
% %the largest cluster mass of 1 - null_alpha of the draws.
% %Speed: the per-trial, per-segment sums are worked out once for every segment, and each draw just adds other entries of
% %them (a sparse matrix), as in the coherence. Memory: each band's S1 analytic signals are kept for the animal (~0.2 GB
% %for 32 S1 channels at 50 trials)
% if do_env == 1
%     if do_s1 ~= 1 || exist('s1_use','var') == false || exist('lfp_s1','var') == false
%         error('The envelope coupling needs lfp_s1 and s1_use: run the S1 loading and shank pick sections (do_s1 = 1) first')
%     end
%     if do_null ~= 1
%         error('The envelope test needs the whole trial loaded (for the stim-free draws): set do_null = 1 in Setup and load again')
%     end
%     if any(env_clust_mode == ["depth","s1shank"]) == false
%         error('env_clust_mode has to be "depth" or "s1shank"')
%     end
%     disp('Envelope: S1 vs V1 band-power envelope coupling, every channel pair (this takes a while)')
%     tic
%     niter = null_iter;
%     npg = 1 + niter; %pages: the real post, then each draw's fake post
%     nbe = size(env_bands,1);
%     env_bandnames = env_bands(:,1)' + "-" + env_bands(:,2)' + " Hz";
%     env_names = ["envelope correlation","orthogonalized envelope correlation"];
%     nem = numel(env_names);
% 
%     %the bandpass filters, second-order sections (as the stacked trials)
%     env_sos = cell(1,nbe);
%     env_g = cell(1,nbe);
%     for b = 1:nbe
%         [z,p,k] = butter(2, env_bands(b,:)/(fs/2), 'bandpass');
%         [env_sos{b},env_g{b}] = zp2sos(z,p,k);
%     end
% 
%     %bins: the whole trial in env_bin_ms bins, the post segment and the lag range in bins
%     ebin = env_bin_ms*fs/1000; %samples per bin
%     nbt = floor(numel(t_lfp)/ebin); %bins per trial (a leftover part bin at the end is dropped)
%     binfun = @(E) reshape(mean(reshape(E(1:nbt*ebin,:), ebin, nbt, []),1), nbt, []); % [samples x trials] -> [bins x trials]
%     seglen = null_post_ms(2) - null_post_ms(1); %ms
%     nsb = floor(seglen/env_bin_ms); %bins per segment
%     nlag = round(env_lag_ms/env_bin_ms); %bins of lag each way
%     env_lags = (-nlag:nlag)*env_bin_ms; %ms
% 
%     %the stim-free segments: starts on a tc_step_ms grid, each one (widened by the lag range) outside null_excl_ms and
%     %env_edge_ms away from the trial ends
%     estretch = [t_lfp(1)+env_edge_ms null_excl_ms(1); null_excl_ms(2) t_lfp(end)+1-env_edge_ms]; %ms, the two usable stim-free parts
%     est = [];
%     for b = 1:2
%         est = [est, estretch(b,1)+env_lag_ms : tc_step_ms : estretch(b,2)-env_lag_ms-seglen]; %#ok<AGROW>
%     end
%     env_t0s = est - null_post_ms(1); %ms, the fake onsets (their post segment starts null_post_ms(1) after them)
%     env_nt0 = numel(env_t0s);
%     if env_nt0 == 0
%         error('No stim-free segment fits: shorten null_post_ms, env_lag_ms or env_edge_ms, or narrow null_excl_ms')
%     end
% 
%     %segment 1 = the real post, then the stim-free ones: the bins of each, and the real post's bins at every lag
%     segs = [null_post_ms(1) est]; %ms, segment starts
%     nseg = numel(segs);
%     sbin = round((segs - t_lfp(1))/env_bin_ms) + 1 + (0:nsb-1)'; % [bins x segments] bin numbers within the whole trial
%     lbin = sbin(:,1) + (-nlag:nlag); % [bins x lags] the real post's bins, shifted by each lag
% 
%     env_s1ch = cell(1,nunit); %{units} (1 x S1 ch) raw channel IDs of the S1 channels used, shank by shank, top to bottom
%     env_s1lab = cell(1,nunit); %{units} (1 x S1 ch) string labels
%     env_s1sh = cell(1,nunit); %{units} (1 x S1 ch) shank of each, for the neighbors and the heatmap order
%     env_s1row = cell(1,nunit); %{units} (1 x S1 ch) ProbeMaps row of each
%     env_pair = cell(1,nunit); %{units} [V1 ch (chanlist order) x S1 ch x bands x 2 measures] real post excess (tested)
%     env_raw = cell(1,nunit); %{units} the same shape, real post correlation before the shuffle predictor is taken off
%     env_shuf = cell(1,nunit); %{units} the same shape, the trial-shuffle predictor
%     env_lagpair = cell(1,nunit); %{units} [V1 ch x S1 ch x bands] ms, peak of the excess cross-correlation, + = S1 leads
%     env_pairz = cell(1,nunit); %{units} [V1 ch x S1 ch x bands x 2] real post excess as a robust z vs the pair's own null
%     env_pairp = cell(1,nunit); %{units} the same shape, uncorrected one-sided p
%     env_clid = cell(1,nunit); %{units} the same shape, cluster number of each pair (0 = in no cluster)
%     env_clsig = cell(1,nunit); %{units} the same shape, logical: in a significant cluster
%     env_clmass = cell(1,nunit); %{units}{bands x 2} (1 x clusters) mass of each real cluster
%     env_clp = cell(1,nunit); %{units}{bands x 2} (1 x clusters) p of each real cluster
%     env_clthr = nan(nunit, nbe, nem); % [units x bands x 2] the cluster mass threshold
%     env_Ap = cell(1,nunit); %{units} [pairs x pairs] sparse logical, which pairs are cluster neighbors (kept for the Normal vs TTX comparison)
%     rng(rng_seed) %the same null on a re-run
%     for u = 1:nunit
%         if ntrials(u) == 0 || any(s1_use{u}) == false || size(lfp_s1{u},1) ~= ntrials(u)
%             continue
%         end
%         ntr = ntrials(u);
%         nv = numel(chanlist{u});
% 
%         %the S1 channels of the picked shanks, shank by shank, top to bottom (as the coherence)
%         s1ch = find(s1_use{u});
%         [~,o] = sortrows([chshank_s1{u}(s1ch) chrow_s1{u}(s1ch)]);
%         s1ch = s1ch(o);
%         ns = numel(s1ch);
%         npair = nv*ns;
%         env_s1ch{u} = chanlist_s1{u}(s1ch)';
%         env_s1sh{u} = chshank_s1{u}(s1ch)';
%         env_s1row{u} = chrow_s1{u}(s1ch)';
%         env_s1lab{u} = ("ch" + chanlist_s1{u}(s1ch) + " s" + chshank_s1{u}(s1ch) + " r" + chrow_s1{u}(s1ch))';
% 
%         %the draws: each trial one random stim-free segment per draw, shared by every pair and band. W adds the
%         %per-trial, per-segment values into the pages: the real post (page 1 = segment 1), then each draw
%         pick = randi(env_nt0, ntr, niter); % [trials x draws] each trial's stim-free segment (segment pick+1)
%         wrow = (1:ntr)' + pick*ntr; % [trials x draws] row of (trial, segment) in trial + (segment-1)*trials
%         wcol = repmat(2:npg, ntr, 1);
%         W = sparse([(1:ntr)'; wrow(:)], [ones(ntr,1); wcol(:)], 1, ntr*nseg, npg); % [(trials*segments) x pages]
% 
%         env_pair{u} = zeros(nv, ns, nbe, nem);
%         env_raw{u} = zeros(nv, ns, nbe, nem);
%         env_shuf{u} = zeros(nv, ns, nbe, nem);
%         env_lagpair{u} = zeros(nv, ns, nbe);
%         pne = zeros(nbe, nem, niter, npair, 'single'); %every pair's draws: fake post excess, both measures
%         for b = 1:nbe
%             %S1 first: each channel's analytic signal (kept for the orthogonalized pairs), its envelope's segments
%             %(each trial's own mean out) and their trial sums in every page
%             Xa = complex(zeros(numel(t_lfp), ntr, ns, 'single')); % [t_lfp x trials x S1 ch] single, half the memory
%             Xseg = zeros(nsb, ntr, nseg, ns, 'single'); % [bins x trials x segments x S1 ch]
%             Xsum = zeros(nsb, npg, ns); % [bins x pages x S1 ch]
%             for i = 1:ns
%                 A = hilbert(filtfilt(env_sos{b}, env_g{b}, double(lfp_s1{u}(:,:,s1ch(i)))')); % [t_lfp x trials]
%                 Xa(:,:,i) = A;
%                 E = binfun(abs(A));
%                 xs = permute(reshape(E(sbin(:),:), nsb, nseg, ntr), [1 3 2]); % [bins x trials x segments]
%                 xs = xs - mean(xs,1);
%                 Xseg(:,:,:,i) = xs;
%                 Xsum(:,:,i) = reshape(xs, nsb, [])*W;
%             end
% 
%             %then each V1 channel with every S1 channel
%             for v = 1:nv
%                 disp(['Envelope: ' char(ulab(u)) ', ' char(env_bandnames(b)) ', V1 channel ' num2str(v) ' of ' num2str(nv) ' x ' num2str(ns) ' S1 channels'])
%                 Ya = hilbert(filtfilt(env_sos{b}, env_g{b}, double(lfp_raw{u}(:,:,v))')); % [t_lfp x trials]
%                 Yamp = abs(Ya);
%                 E = binfun(Yamp);
%                 ys = permute(reshape(E(sbin(:),:), nsb, nseg, ntr), [1 3 2]); % [bins x trials x segments]
%                 ys = ys - mean(ys,1);
%                 Ysum = reshape(ys, nsb, [])*W; % [bins x pages]
%                 %the real post's V1 envelope at every lag (for the lead / lag), each lag's own mean out
%                 Yl = reshape(E(lbin(:),:), nsb, 2*nlag+1, ntr); % [bins x lags x trials]
%                 Yl = Yl - mean(Yl,1);
%                 syl = sum(Yl.^2, [1 3]); % [1 x lags]
%                 ysl = sum(Yl, 3); % [bins x lags] trial sums
% 
%                 for i = 1:ns
%                     pr = v + (i-1)*nv; %pair number
%                     xs = double(Xseg(:,:,:,i));
% 
%                     %the orthogonalized envelopes, both ways: |Im(V1 conj(S1))| = |V1| |S1| |sin(phase difference)|
%                     Xai = double(Xa(:,:,i));
%                     c = abs(imag(Ya .* conj(Xai)));
%                     E = binfun(c ./ abs(Xai)); %|V1 orth S1|
%                     yo = permute(reshape(E(sbin(:),:), nsb, nseg, ntr), [1 3 2]);
%                     yo = yo - mean(yo,1);
%                     E = binfun(c ./ Yamp); %|S1 orth V1|
%                     xo = permute(reshape(E(sbin(:),:), nsb, nseg, ntr), [1 3 2]);
%                     xo = xo - mean(xo,1);
% 
%                     %the correlation and its trial-shuffle predictor in every page: 1) S1 with V1, 2) S1 with V1 orth S1,
%                     %3) S1 orth V1 with V1
%                     rd = zeros(3, npg);
%                     sd = zeros(3, npg);
%                     for d = 1:3
%                         switch d
%                             case 1
%                                 x = xs; y = ys; xsum = Xsum(:,:,i); ysum = Ysum;
%                             case 2
%                                 x = xs; y = yo; xsum = Xsum(:,:,i); ysum = reshape(yo, nsb, [])*W;
%                             case 3
%                                 x = xo; y = ys; xsum = reshape(xo, nsb, [])*W; ysum = Ysum;
%                         end
%                         sxy = reshape(sum(x.*y,1), 1, [])*W; % [1 x pages] pooled over each page's trials
%                         nrm = sqrt((reshape(sum(x.^2,1), 1, [])*W) .* (reshape(sum(y.^2,1), 1, [])*W));
%                         rd(d,:) = sxy ./ nrm;
%                         sd(d,:) = (sum(xsum.*ysum,1) - sxy) / (ntr-1) ./ nrm; %every trial with every OTHER trial
%                     end
%                     ex = rd - sd; %the excess
%                     env_pair{u}(v,i,b,:) = [ex(1,1) mean(ex(2:3,1))];
%                     env_raw{u}(v,i,b,:) = [rd(1,1) mean(rd(2:3,1))];
%                     env_shuf{u}(v,i,b,:) = [sd(1,1) mean(sd(2:3,1))];
%                     pne(b,1,:,pr) = ex(1,2:end);
%                     pne(b,2,:,pr) = mean(ex(2:3,2:end),1);
% 
%                     %lead / lag: the real post's excess cross-correlation, V1 shifted against S1
%                     xl = xs(:,:,1); % [bins x trials] S1, real post
%                     sxyl = sum(reshape(xl, nsb, 1, ntr) .* Yl, [1 3]); % [1 x lags]
%                     ccl = (sxyl - (sum(sum(xl,2) .* ysl, 1) - sxyl) / (ntr-1)) ./ sqrt(sum(xl.^2,'all') * syl);
%                     [~,il] = max(ccl);
%                     env_lagpair{u}(v,i,b) = env_lags(il);
%                 end
%             end
%         end
%         clear Xa Xseg Xsum A Ya Yamp E xs ys yo xo x y c Xai Yl
% 
%         %neighbors: V1 always same row, next shank; S1 the same for "depth", same shank, next row for "s1shank".
%         %"next" = the next KEPT channel in that row (or on that shank)
%         Anb = cell(1,2); %{V1, S1} [channels x channels] logical
%         for ar = 1:2
%             if ar == 1
%                 rw = chrow{u};
%                 sh = chshank{u};
%             else
%                 rw = env_s1row{u}';
%                 sh = env_s1sh{u}';
%             end
%             if ar == 1 || env_clust_mode == "depth"
%                 grp = rw; %same row, next shank
%                 ord = sh;
%             else
%                 grp = sh; %same shank, next row
%                 ord = rw;
%             end
%             Anb{ar} = false(numel(grp), numel(grp));
%             for g = unique(grp)'
%                 in = find(grp == g);
%                 [~,o] = sort(ord(in));
%                 in = in(o);
%                 for j = 1:numel(in)-1
%                     Anb{ar}(in(j),in(j+1)) = true;
%                     Anb{ar}(in(j+1),in(j)) = true;
%                 end
%             end
%         end
%         %pairs (v + (i-1)*nv) are neighbors if they share the S1 channel and their V1 channels are neighbors, or the other way
%         Ap = (kron(sparse(double(Anb{2})), speye(nv)) + kron(speye(ns), sparse(double(Anb{1})))) > 0; % [pairs x pairs]
%         env_Ap{u} = Ap; %kept for the Normal vs TTX comparison
% 
%         %each pair against its own null as a robust z, then clusters in the real post and in every draw
%         env_pairz{u} = nan(nv, ns, nbe, nem);
%         env_pairp{u} = nan(nv, ns, nbe, nem);
%         env_clid{u} = zeros(nv, ns, nbe, nem);
%         env_clsig{u} = false(nv, ns, nbe, nem);
%         env_clmass{u} = cell(nbe, nem);
%         env_clp{u} = cell(nbe, nem);
%         for k = 1:nem
%             for b = 1:nbe
%                 nb = double(reshape(pne(b,k,:,:), niter, npair)); % [draws x pairs] each pair's fake post excess
%                 rb = reshape(env_pair{u}(:,:,b,k), 1, npair); % [1 x pairs] the real post excess
%                 mid = median(nb,1);
%                 sc = 1.4826*median(abs(nb - mid),1); %robust SD of each pair's null
%                 zall = ([rb; nb] - mid) ./ sc; % [pages x pairs] the real post, then each draw, as z
%                 env_pairz{u}(:,:,b,k) = reshape(zall(1,:), nv, ns);
%                 env_pairp{u}(:,:,b,k) = reshape((1 + sum(nb >= rb,1)) / (niter + 1), nv, ns);
% 
%                 %clusters: neighboring pairs above env_clust_z, mass = the sum of their z; each draw keeps its largest
%                 lab1 = zeros(1, npair); %the real post's cluster number of each pair
%                 mass1 = zeros(1,0); %the real post's cluster masses
%                 maxmass = zeros(niter,1); %each draw's largest cluster mass (0 = no cluster)
%                 for pg = 1:npg
%                     in = find(zall(pg,:) > env_clust_z);
%                     if isempty(in)
%                         continue
%                     end
%                     lab = conncomp(graph(Ap(in,in))); %cluster number of each pair above the threshold
%                     mass = accumarray(lab', zall(pg,in)')';
%                     if pg == 1
%                         lab1(in) = lab;
%                         mass1 = mass;
%                     else
%                         maxmass(pg-1) = max(mass);
%                     end
%                 end
%                 env_clthr(u,b,k) = prctile(maxmass, 100*(1 - null_alpha));
%                 env_clmass{u}{b,k} = mass1;
%                 env_clp{u}{b,k} = (1 + sum(maxmass >= mass1,1)) / (niter + 1);
%                 env_clid{u}(:,:,b,k) = reshape(lab1, nv, ns);
%                 env_clsig{u}(:,:,b,k) = reshape(ismember(lab1, find(mass1 > env_clthr(u,b,k))), nv, ns);
%             end
%         end
%         clear pne nb zall
%     end
%     envuse = find(cellfun(@isempty, env_pairz) == false); %animals with pairs
%     elapsed_time = toc;
%     fprintf('envelope execution time: %.2f seconds\n', elapsed_time);
% end
% 
% 
% %% Data Visualization: S1 vs V1 band-power envelope coupling
% 
% %one figure, one panel per animal (slider, or the left / right arrow keys): every S1 channel (rows) x V1 channel
% %(columns), in the order of the cluster neighbors so each cluster is one patch (V1 row by row, shanks within a row; S1
% %the same for "depth", shank by shank for "s1shank"), black lines between the rows (or S1 shanks). Heatmap rows: the
% %envelope correlation and the orthogonalized one, each the tested value (the pair's excess over the trial-shuffle
% %predictor as a z vs its own stim-free draws, 0 = white = what it shows with no stimulus), o = in a significant
% %cluster; then the lead / lag (ms, + = S1 power leads), only for the pairs in a significant cluster of the plain
% %envelope correlation (descriptive, not tested). One column per env_bands band. Only needs the section above
% if do_env == 1
%     bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
%     nrw = nem + 1; %heatmap rows: the two measures, then the lag
% 
%     %--- each animal's pairs ---
%     envfig = figure('WindowKeyPressFcn',@animalslider_keypress); %left / right arrow keys step the slider
%     set(envfig, 'Position', get(0, 'Screensize'));
%     for a = 1:numel(envuse)
%         u = envuse(a);
%         nv = numel(chanlist{u});
%         ns = numel(env_s1lab{u});
% 
%         %the order of the neighbors, and where one row (or S1 shank) ends and the next begins
%         [~,ordv] = sortrows([chrow{u} chshank{u}]); %V1 row by row, shanks within a row
%         v1brk = find(diff(chrow{u}(ordv)) ~= 0) + 0.5;
%         if env_clust_mode == "depth"
%             [~,ords] = sortrows([env_s1row{u}' env_s1sh{u}']); %S1 row by row too
%             s1brk = find(diff(env_s1row{u}(ords)) ~= 0) + 0.5;
%         else
%             ords = (1:ns)'; %S1 shank by shank, top to bottom (as stored)
%             s1brk = find(diff(env_s1sh{u}) ~= 0) + 0.5;
%         end
%         pan = uipanel(envfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
%             'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
%         for k = 1:nrw
%             %one color scale per row (both bands), 0 in the middle
%             if k <= nem
%                 vals = env_pairz{u}(ordv,ords,:,k); % [V1 ch x S1 ch x bands] z vs the pair's own null
%                 lim = max(abs(vals),[],'all');
%             else
%                 vals = env_lagpair{u}(ordv,ords,:); % [V1 ch x S1 ch x bands] ms
%                 vals(env_clsig{u}(ordv,ords,:,1) == false) = NaN; %only the pairs in a significant cluster
%                 lim = env_lag_ms;
%             end
%             for b = 1:nbe
%                 val = vals(:,:,b)'; % [S1 ch x V1 ch]
%                 ax = subplot(nrw, nbe, (k-1)*nbe + b, 'Parent',pan);
%                 h = imagesc(ax, val);
%                 set(h, 'AlphaData', double(isnan(val) == false)) %no value = blank
%                 colormap(ax, bwr)
%                 if lim > 0 && isfinite(lim)
%                     clim(ax, [-lim lim])
%                 end
%                 cb = colorbar(ax);
%                 if isempty(s1brk) == false
%                     yline(ax, s1brk, 'k-', 'LineWidth',1.5) %row (or S1 shank) borders
%                 end
%                 if isempty(v1brk) == false
%                     xline(ax, v1brk, 'k-', 'LineWidth',1.5)
%                 end
% 
%                 if k <= nem
%                     %circle the pairs in a significant cluster
%                     [ri,ci] = find(env_clsig{u}(ordv,ords,b,k)'); %S1 rows x V1 columns, like the heatmap
%                     hold(ax,'on')
%                     plot(ax, ci, ri, 'o', 'MarkerEdgeColor','k', 'MarkerFaceColor','w', 'MarkerSize',4)
%                     hold(ax,'off')
%                     cb.Label.String = 'z vs own stim-free null';
%                     nsig = sum(env_clmass{u}{b,k} > env_clthr(u,b,k));
%                     title(ax, {char(env_names(k) + " minus shuffle, " + env_bandnames(b)), ...
%                         char("one-sided, clusters of z > " + env_clust_z + ", mass > " + compose("%.1f", env_clthr(u,b,k)) + ...
%                         ": " + nsig + " clusters, " + numel(ri) + " of " + nv*ns + " pairs")}, 'FontSize',8)
%                 else
%                     cb.Label.String = 'ms, + = S1 leads';
%                     title(ax, {char("envelope lead / lag, " + env_bandnames(b)), ...
%                         'descriptive (not tested), pairs in a significant envelope correlation cluster'}, 'FontSize',8)
%                 end
% 
%                 yticks(ax, 1:ns)
%                 yticklabels(ax, env_s1lab{u}(ords))
%                 tickstep = max(1, round(nv/32)); %don't label every channel when there are many
%                 xticks(ax, 1:tickstep:nv)
%                 xticklabels(ax, "ch" + chanlist{u}(ordv(1:tickstep:nv)) + " s" + chshank{u}(ordv(1:tickstep:nv)) + ...
%                     " r" + chrow{u}(ordv(1:tickstep:nv)))
%                 xtickangle(ax, 90)
%                 ax.FontSize = 7;
%                 ylabel(ax, 'S1 channel')
%                 xlabel(ax, 'V1 channel')
%             end
%         end
%         sgtitle(pan, ulab(u) + ": " + ntrials(u) + " trials, post (" + null_post_ms(1) + "-" + null_post_ms(2) + ...
%             " ms) envelope coupling minus the trial-shuffle predictor vs each pair's own stim-free null (" + niter + ...
%             " draws), clusters: " + env_clust_mode, 'Interpreter','none')
%     end
% 
%     %the slider (finds the panels by their Tag, so it still works in the saved figure)
%     npan = numel(envuse);
%     if npan > 1
%         uicontrol(envfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
%             'String','animal / condition:', 'HorizontalAlignment','right')
%         uicontrol(envfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
%             'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
%             'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
%             num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
%     end
%     drawnow
% 
%     if plotsave == 1
%         if isfolder([save_directory '\Figures_StochResMulti']) == false
%             mkdir([save_directory '\Figures_StochResMulti'])
%         end
%         savefig(envfig,[save_directory '\Figures_StochResMulti\S1V1_envelope_pairs'],'compact')
%     end
% 
%     %the envelope part of the report: per animal, measure and band, how big the raw correlation and the shuffle
%     %predictor are, and each significant cluster
%     report_env = strings(0,1);
%     report_env(end+1) = "S1 vs V1 band-power envelope coupling (post " + null_post_ms(1) + "-" + null_post_ms(2) + ...
%         " ms minus the trial-shuffle predictor vs each pair's own stim-free null, " + niter + " draws, " + env_nt0 + ...
%         " stim-free segments per trial; clusters: " + env_clust_mode + ", z > " + env_clust_z + "):";
%     for u = envuse
%         report_env(end+1) = "   " + ulab(u) + ": " + numel(chanlist{u}) + " V1 channels x " + numel(env_s1lab{u}) + ...
%             " S1 channels = " + numel(chanlist{u})*numel(env_s1lab{u}) + " pairs"; %#ok<SAGROW>
%         for k = 1:nem
%             for b = 1:nbe
%                 sig = find(env_clmass{u}{b,k} > env_clthr(u,b,k));
%                 report_env(end+1) = "      " + env_names(k) + ", " + env_bandnames(b) + ": median r " + ...
%                     compose("%.3f", median(env_raw{u}(:,:,b,k),'all')) + ", median shuffle predictor " + ...
%                     compose("%.3f", median(env_shuf{u}(:,:,b,k),'all')) + "; " + numel(sig) + ...
%                     " significant clusters (mass > " + compose("%.1f", env_clthr(u,b,k)) + ")"; %#ok<SAGROW>
%                 for c = sig
%                     report_env(end+1) = "         cluster: " + sum(env_clid{u}(:,:,b,k) == c, 'all') + " pairs, mass " + ...
%                         compose("%.1f", env_clmass{u}{b,k}(c)) + ", p = " + compose("%.3f", env_clp{u}{b,k}(c)); %#ok<SAGROW>
%                 end
%             end
%         end
%     end
%     disp(join(report_env, newline))
% end
% 
% 
% 
% 
% %%CMP%%




%Now the local functions for the slider figures. MATLAB wants these at the very end of the script

function animalslider_keypress(fig,evt)
%keys for the slider figures, no need to click a slider bar first: left / right = previous / next animal (the
%'animalslider'), up / down = the 'viewslider' if the figure has one (stacked trials: V1 / probe 2 / both).
%i / o = the stacked trials only: next bigger / smaller spacing of the 'spacinglabel' options, every panel at once.
%s = the pooled stacked trials only (the figure with a 'sortlabel'): sorted by the S1 peak <-> recording order
switch evt.Key
    case {'i','o'}
        lab = findobj(fig,'Tag','spacinglabel');
        if isempty(lab) == true
            return %not the stacked-trials figure
        end
        sp = lab.UserData;
        newi = min(max(sp.i + 1 - 2*strcmp(evt.Key,'o'), 1), numel(sp.opts)); %i = +1, o = -1, stops at the ends
        if newi == sp.i
            return
        end
        r = sp.opts(newi) / sp.opts(sp.i); %every height scales by this
        %which stored height the traces sit at now: 0 = recording order (also a figure without the s key), 1 = sorted
        now_s = 0;
        slab = findobj(fig,'Tag','sortlabel');
        if isempty(slab) == false
            now_s = slab.UserData;
        end
        % %move every trace from its old height to its new one (UserData = [probe, height])
        % %commented out: the pooled stacked trials store two heights, handled below for both kinds
        % lns = findobj(fig,'Tag','stkline');
        % for k = 1:numel(lns)
        %     u = lns(k).UserData;
        %     lns(k).YData = lns(k).YData + u(2)*(r-1);
        %     lns(k).UserData(2) = u(2)*r;
        % end
        %move every trace from its current height to its new one, and scale its stored heights (UserData = [probe,
        %height], or with the s key [probe, recording height, sorted height])
        lns = findobj(fig,'Tag','stkline');
        for k = 1:numel(lns)
            u = lns(k).UserData;
            lns(k).YData = lns(k).YData + u(2 + now_s)*(r-1);
            lns(k).UserData(2:end) = u(2:end)*r;
        end
        %and every panel's y range and trial labels (the labels stay, their places scale; with the s key both orders')
        axs = findobj(fig,'Tag','stkax');
        for k = 1:numel(axs)
            ylim(axs(k), ylim(axs(k))*r)
            tk = axs(k).UserData;
            if isstruct(tk) == true
                tk.ticks = {tk.ticks{1}*r, tk.ticks{2}*r};
                axs(k).UserData = tk;
                yticks(axs(k), tk.ticks{1 + now_s})
            else
                yticks(axs(k), yticks(axs(k))*r)
            end
        end
        sp.i = newi;
        lab.UserData = sp;
        lab.String = "spacing: " + sp.opts(newi) + " " + sp.unit + ", every panel (i / o = more / less)";
        return
    case 's'
        lab = findobj(fig,'Tag','sortlabel');
        if isempty(lab) == true
            return %not the pooled stacked-trials figure
        end
        lab.UserData = 1 - lab.UserData; %0 = recording order, 1 = sorted
        now_s = lab.UserData;
        %move every trace from its old height to its new one (UserData = [probe, recording height, sorted height])
        lns = findobj(fig,'Tag','stkline');
        for k = 1:numel(lns)
            u = lns(k).UserData;
            lns(k).YData = lns(k).YData - u(3 - now_s) + u(2 + now_s);
        end
        %and the trial labels of every panel
        axs = findobj(fig,'Tag','stkax');
        for k = 1:numel(axs)
            tk = axs(k).UserData;
            yticks(axs(k), tk.ticks{1 + now_s})
            yticklabels(axs(k), tk.labels{1 + now_s})
            ylabel(axs(k), tk.ylabels{1 + now_s})
        end
        if now_s == 1
            lab.String = 'order: sorted (s = back)';
        else
            lab.String = 'order: recording (s = sort)';
        end
        return
    case 'rightarrow'
        tag = 'animalslider';
        step = 1;
    case 'leftarrow'
        tag = 'animalslider';
        step = -1;
    case 'uparrow'
        tag = 'viewslider';
        step = 1;
    case 'downarrow'
        tag = 'viewslider';
        step = -1;
    otherwise
        return
end
sl = findobj(fig,'Tag',tag);
co = get(fig,'CurrentObject');
if isempty(sl) == true || (isempty(co) == false && ismember(co, findobj(fig,'Style','slider')))
    return %no such slider, or a slider was clicked and has the keyboard (it then steps on its own)
end
sl.Value = min(max(sl.Value + step, sl.Min), sl.Max);
sl.Callback(sl,[]) %the slider's own callback does the rest (shows that animal's panel, or that view)
end


