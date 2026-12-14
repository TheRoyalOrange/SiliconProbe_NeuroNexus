% NNx_StochRes_MUA_LvsLW_TTX_multianimal.m
%
% Description: stochastic resonance (SR) in V1 multi-unit activity (MUA) across animals, L vs LW, Normal vs TTX. The
%   same script as NNx_StochRes_MUA_LvsLW_multianimal.m (kept separate for now, maybe merged later; keep the two in
%   step), with each L / LW condition also recorded after TTX: 4 conditions per set (L, LW, L_TTX, LW_TTX) and 4
%   comparisons per set, LW vs L, L_TTX vs L, LW_TTX vs LW, LW_TTX vs L_TTX. Every test below runs on each comparison
%   (the "pairs" of the L vs LW script are the comparisons here, [A B], difference = B - A). Differences from the L vs
%   LW script: no whisker-only condition; the spike-count matched values are kept per comparison (a condition is in 2
%   comparisons, its thinning depends on the other one); figures with one comparison per row or per figure; the S1
%   shank pick on the Normal LW trials; and the stacked-trials viewer (every trial, V1 vs S1, as in
%   NNx_StochRes_WhiskerOnlyEffects_CondCompare_multianimal.m). Like the L vs LW script, it
%     - picks the spiking files of every animal (one picker per condition)
%     - finds each animal's V1 channels (the v1_rank shank by its ShankLabels.(v1_label) score, v1_depths kept channels
%       from the top) and its kept S1 channels (probe 2)
%     - loads the good trials as 1 ms spike counts (V1 positions; every kept V1 channel in align_ms), S1 boiled down right away to each trial's spike count in win_ms
%       and its spike-rate spectrum's band rhythms (Poisson-normalized, first psd_nw)
%     - gets the S1 shanks (Setup, a saved pick, or picked by eye on each channel's mean spike rate of the Normal LW
%       trials), one pick per animal for all its conditions
%   Analyses (each "L vs LW" / "LW - L" below = each comparison, B vs A / B - A):
%     - V1 spike-rate spectra: each trial's multitaper spectrum (first psd_nw) of its 1 ms spike counts in win_ms (made
%       in the loading), two ways: Poisson-normalized (/ the trial's own random-firing level, 1 = no rhythm) and raw
%       spike-rate power, on the V1 channel groups: for each v1grp_labels score (Light = the main group, Whisker
%       secondary) the ShankRank 1 shank +/- v1grp_shankpm shanks (cut at the probe edge) and the top v1grp_maxdepth
%       kept channels of each (3 x 5). Mean over the trials per channel, then over the group's channels per animal x
%       condition, then over the animals per condition. The same spectra and means for S1: the top s1w_ntop kept
%       channels of the S1 peak whisker shank (highest ShankLabels{2}.(s1w_label) score, the channels of the
%       whisker-only script's S1 MUA). Figures (plot_spectra): the animal mean per condition, one per V1 group, and each
%       animal's own for the main group (slider over animals); V1 solid, S1 dashed on the same axes
%     - L vs LW tests on the V1 spectra, both groups, both spectra: the animal is the unit (its condition value = the
%       mean over its trials, then the group's channels), paired across animals with both conditions. 1) paired t-test
%       at every frequency, Benjamini-Hochberg FDR (fdr_q) over all of them; 2) each animal's mean over each test_bands
%       window (8-20, 25-45 Hz, mains left out), paired t-test, no correction (pre-specified). Shown on each group's
%       animal-mean figure (bar = FDR-significant frequencies, shaded = test windows, their p in the panel title)
%     - trial-to-trial correlation of the spike rate, every kept V1 channel on its own, trials as they are (not
%       aligned), only trials of the same file together: each trial's smoothed rate (smooth_ms) in align_ms, Pearson r
%       with every other trial of its file, Fisher z; a trial's value = its mean z with the other trials of its file, a
%       file's = the mean over its trials, the animal's = the plain mean of its files. Trials without spikes have no r
%       and are left out (counted). Figure (plot_trialcorr): each animal's channels in probe layout, one bar per
%       condition (L then LW of each pair) = that mean +/- SEM over all the trials (slider over animals). Then as the
%       spectra: the mean over each V1 channel group's channels per animal x condition (Light ShankRank = the main
%       group), then over the animals; figure: per group, bars = animal mean +/- SEM, each animal's L-LW as a grey line.
%       L vs LW: paired t-test across animals of the group means (p in the panel title). 2nd test, L vs LW at equal
%       spike count: mixed model on every trial, z ~ cond + log spike count + (1 | animal) (z = the trial's
%       reliability over the group's channels, count = its spikes in align_ms over them); figure: z vs log count per
%       trial with the fitted lines. 3rd, spike-count matched: per animal x V1 group channel x pair, the higher-firing
%       condition's spikes thinned (each kept with p = the other's mean count / its own), n_thin random draws, the same
%       trial correlation on those, then the group means, paired t-test across animals and the same group figure.
%     - aligned trial correlation: one shift per trial, found within each file on the alignment channel (kept channel
%       2 of the peak Light ShankRank shank) by pairwise consensus (align_consensus: each trial in turn takes the shift
%       with the highest summed r with the others at their current shifts, until nothing changes (b_maxpass), minus
%       the mean shift), limit +/- half a cycle of f* (the peak of its mean spectrum in fstar_hz), then used on every V1
%       group channel. r_aligned = the trial correlation on the shifted trials, gain = minus the unaligned, latency SD.
%       (A reference-trial method was tried next to it and dropped.) The same tests as unaligned, on r_aligned: paired
%       t-test across animals of the group means, mixed model z ~ cond + log count + (1|animal), and spike-count
%       matched (thin, then align, then correlate, n_thin draws). Shuffle null (n_null): condition labels shuffled
%       within each animal, the full procedure rerun (f*, alignment, r_raw, r_aligned), for each condition's gain and
%       LW - L of the gain and of r_aligned. Figures (plot_align): per animal (sliders) the main Light shank's top 3
%       channels' mean rate unaligned / aligned and every trial of the alignment channel as a heatmap; the tests (bars,
%       mixed model) and the null histograms, one figure of each per comparison
%     - stacked trials (viewer, always runs): every good trial of one animal x condition as its smoothed spike rate, one
%       below the other, the same spacing and y range in every panel so they compare, V1 = the alignment channel (kept channel 2 of the peak Light shank), S1 = the picked-shank
%       channel with the biggest mean rate increase of the Normal LW trials (stk_s1_ms vs before the stimulus); sliders
%       over animal x condition and V1 / probe 2 / both; i / o keys step the spacing through stk_spacings (50-400 spikes/s)
%   Figures, comparisons: the spectra and the mixed models one row per comparison; the group bar plots all 4 pairs of
%   bars on one axis; the aligned tests and the shuffle null one figure per comparison
%
% Inputs:
%   User-set config (Setup section): mice, region, condition groups (Normal + their TTX ones), directories, V1 channel
%     positions, V1 channel groups (v1grp_labels, v1grp_shankpm, v1grp_maxdepth), S1 shanks, S1 peak whisker shank
%     (s1w_label, s1w_ntop), windows (ms), alignment (fstar_hz, b_maxpass, n_null), n_thin, spectrum settings, L vs LW tests (test_bands, fdr_q), plot_spectra,
%     plot_trialcorr, plot_align, plot_ancolor, plotsave
%   <spike_dir>\<animal>\<animal>-<stim>-spiking_results.mat, picked with uipickfiles (one picker per condition, all
%     animals at once; an animal's files of one condition are pooled, e.g. the _2 blocks). Saved -v7.3, read with matfile:
%     stim_spike_stimchunks (double 0/1, trials x samples x channels) - 1 at each threshold crossing onset, 30 kHz,
%       450000 samples per trial (-5 s to +10 s)
%     tr_keep (double, 1 x trials) - every trial extracted by preprocessing ("before artifact rejection")
%     tr_remove (0/1, 1 x trials) - mask over tr_keep, 1 = rejected; good trials = tr_keep(tr_remove == 0)
%     tr_remove_conditional (table, optional) - Name / TrialIdx named trial sets (NNx_TrialRemove_Conditional.m)
%   <probeinfo_dir>\<animal>-ProbeInfo.mat, ProbeInfo fields:
%     .Areas (cell of char, 1 x probes) - region per probe (region picks the V1 probe)
%     .ProbeMaps (cell, 1 x probes) - [rows x shanks] raw channel IDs, 0 = no site, row 1 = top
%     .Ch_Remove (cell, 1 x probes) - raw channel IDs left out
%     .ShankLabels (cell, 1 x probes) - struct per probe, .(v1_label) (1 x shanks) score that ranks the V1 shanks;
%       .(v1grp_labels) (1 x shanks) the scores of the V1 channel groups; {2}.(s1w_label) (1 x shanks) score whose
%       highest shank is the S1 peak whisker shank
%   TEMPORARY: s1_shanks_file (StochRes_multi_state.mat from NNx_StochRes_StateEffects_multianimal.m) - s1_shanks (cell
%     {animals}, 1 x shanks) + mice (string), loaded in the S1 shank-pick section in place of s1_shanks_set
%   <s1_shanks_dir>\<animal>-S1shanks.mat (optional, an earlier S1 shank pick, this script's or another StochRes one's):
%     s1_shanks_pick (double, 1 x shanks) - picked S1 ProbeMaps columns; also s1_pick_shownfrom (string, what the pick
%     was made on), s1_pick_chanlist (double, kept S1 raw channel IDs then), s1_pick_date (string)
%   INFERRED DATA CONTRACTS (not stated in the files, flagged):
%     - stimulus onset is sample stim_onset_30k (150001) of stim_spike_stimchunks
%     - channel index (dim 3) = raw channel ID (ChanIds = 1:Chans), both probes in one file
%     - S1 = ProbeMaps{2} (probe index 2, not picked by its Areas name for now)
%     - pre_ms (-2925 to 0 ms) is clear of the previous trial's response
%     - ShankLabels.(v1_label), .(v1grp_labels) and {2}.(s1w_label) hold one score per ProbeMaps column (shank)
%     - the Normal and TTX files of one animal are the same session: one ProbeInfo, so the same V1 and S1 channels (and
%       the same S1 shanks) in all 4 conditions
%
% Outputs: <save_directory>\StochRes_multi\StochRes_multi_MUA_LvsLWTTX_<conditions>.mat (the Save results section):
%   settings (struct, the Setup values + run_date) and the results below, without the per-trial counts, spectra and
%   heatmaps (v1cnt, s1val, v1all_cnt, s1stk_cnt, v1spec_tr_*, s1w_tr_*, tcz, tcz_file, alB_tcz, alB_pairlag, al_psth,
%   al_trials).
%   Each S1 shank pick made by eye, saved right away as <s1_shanks_dir>\<animal>-S1shanks.mat (same fields as in
%   Inputs); the figures in <save_directory>\Figures_StochResMulti (plotsave = 1). Workspace variables:
%   run_notes (string) - problems for a report at the end (nothing printed mid-script)
%   condis (cell, 1 x conditions) - group 1, group 2, group 1 TTX, group 2 TTX; condgrp (1 x conditions) - 1 or 2;
%     condstate (1 x conditions) - 1 = Normal, 2 = TTX
%   quad (sets x 4) - [group 1, group 2, group 1 TTX, group 2 TTX] places in condis of each position-matched set
%   pairs (comparisons x 2) - [condition A, condition B] places in condis, difference = B - A; per set: LW vs L,
%     L_TTX vs L, LW_TTX vs LW, LW_TTX vs L_TTX; pairnames (cell, 1 x comparisons) "B vs A". Every "pairs" dimension of
%     the results below is these comparisons. cmp, cmpnames - the same (as the L vs LW script); cmp_primary (all true)
%   condcol (conditions x 3) - plot color of each condition (TTX = a lighter shade of its group's color)
%   t_bin (1 x bins) - ms where each 1 ms bin starts; postb, preb, alb, albx, s1pb - bins of win_ms, pre_ms, align_ms,
%     align_ms + the shifts, s1_plot_ms
%   spec_f (freqs x 1) Hz; tapers (cell {psd_nw}) [window samples x tapers]; fband (cell {bands}) places in spec_f
%   xnames (string, 1 x S1 values) - "spike count", "<band> rhythm"
%   filesused (string, files x 5) - animal, condition, file, trials extracted, good trials
%   inv_before, inv_after (double, animals x conditions) - trials extracted / good trials
%   v1chan (double, animals x V1 positions) - raw channel IDs at v1_depths of the v1_rank shank; v1shank (animals x 1)
%   v1ok (logical, animals x 1) - animal has its V1 channels (and is used)
%   v1grp_chans (cell {groups x animals}) - (channels x 1) raw IDs of each V1 channel group (sorted); v1grp_shank,
%     v1grp_nch (double, animals x groups) - each group's peak shank (ProbeMaps column, NaN = no score) / channel count
%   chanlist_v1 (cell {animals}) - (channels x 1) every channel of the V1 channel groups once (sorted), the ones with
%     V1 spectra; v1grp_idx (cell {animals}) - their places in chanlist_v1all
%   pmaps_v1, chanlist_v1all, chrow_v1, chshank_v1 (cell {animals}) - V1 probe map, every kept V1 channel (sorted, all
%     loaded), their row / shank
%   pmaps_s1, chanlist_s1, chrow_s1, chshank_s1 (cell {animals}) - S1 probe map, kept channels, their row / shank
%   v1cnt (cell {animals}{conditions}) - (trials x bins x V1 positions) single, spike counts per 1 ms bin
%   s1val (cell {animals}{conditions}) - (trials x kept S1 channels x S1 values) spike count in win_ms, band rhythms
%   trinfo (cell {animals}{conditions}) - (trials x 2) file number, tr_keep value, same trial order as v1cnt / s1val
%   s1psth_sum (cell {animals}) - (shown bins x kept S1 channels) spikes summed over the Normal group 2 trials; s1psth_n
%   s1stk_cnt (cell {animals}{conditions}) - (uint8, trials x s1_plot_ms + pad_ms bins x kept S1 channels) 1 ms spike
%     counts, same trial order as trinfo (the stacked trials)
%   s1_shanks (cell {animals}) - (1 x shanks) picked S1 shanks; s1_use (cell {animals}) - (channels x 1, logical)
%   s1_pickfrom (string, 1 x animals) - where each animal's S1 shanks came from: "Setup", "file" or "by eye"
%   v1spec_tr_poi, v1spec_tr_raw (cell {animals}{conditions}) - (single, freqs x trials x chanlist_v1 channels) each
%     trial's spectrum, Poisson-normalized (1 = random firing, NaN = trial without spikes) / raw ((spikes/s)^2/Hz); same
%     trial order as v1cnt
%   v1spec_an_poi, v1spec_an_raw (double, freqs x animals x conditions x groups) - mean over the trials, then the
%     group's channels (NaN = animal not used, no trials of that condition, or no score for that group)
%   v1spec_all_poi, v1spec_all_raw (double, freqs x conditions x groups) - mean over the animals; v1spec_all_n (2 x
%     conditions x groups) animals in each mean, row 1 Poisson-normalized, row 2 raw (a channel without spikes in any
%     trial is left out of the Poisson-normalized channel mean, in run_notes)
%   s1w_shank (double, animals x 1) - ProbeMaps column of the S1 peak whisker shank; s1w_idx, s1w_ch (cell {animals}) -
%     (channels x 1) its top s1w_ntop kept channels, places in chanlist_s1 / raw IDs
%   s1w_tr_poi, s1w_tr_raw, s1w_an_poi, s1w_an_raw, s1w_all_poi, s1w_all_raw, s1w_all_n - as the v1spec_ ones, for
%     those S1 channels without the group dimension (s1w_tr_*: same trial order as s1val)
%   spnames (string, 1 x 2) - "Poisson-normalized", "raw" (4th dim of the st_ arrays)
%   st_freq_t, st_freq_p, st_freq_q (double, freqs x pairs x groups x spectra) - by-frequency paired t-test of LW - L:
%     t, p, BH-FDR q; st_freq_sig (logical, same) - q < fdr_q; st_freq_n (pairs x groups x spectra) - animals tested
%   st_band_t, st_band_p (double, test bands x pairs x groups x spectra) - window tests; st_band_val (cell {pairs x
%     groups x spectra}) - (animals tested x test bands x 2) each animal's band mean, L then LW
%   stats_bands (table) - Pair (the comparison), Group, Spectrum, Band_Hz, n_animals, mean_A, mean_B, mean_diff (B - A),
%     t, p (mean_L / mean_LW in the L vs LW script)
%   stats_freq (table) - Pair, Group, Spectrum, n_animals, n_sig_freqs, sig_Hz (the FDR-significant ranges)
%   v1all_cnt (cell {animals}{conditions}) - (uint8, trials x albx bins x chanlist_v1all channels) 1 ms spike counts of
%     align_ms + max_lag_ms each side, same trial order as v1cnt (kept for the alignment, approach 2)
%   tcz (cell {animals}{conditions}) - (single, trials x chanlist_v1all channels) each trial's mean Fisher z with the
%     other trials of its file (NaN = trial without spikes in align_ms), same trial order as trinfo
%   tcz_file (cell {animals}{conditions}) - (files x chanlist_v1all channels) mean over each file's trials (= over its
%     trial pairs), files in the order of unique(trinfo{m}{con}(:,1))
%   tcz_mean, tcz_sem (cell {animals}) - (chanlist_v1all channels x conditions) plain mean of the files' values / SEM
%     over all the trials' values, Fisher z; tcz_nfile (same) files with a value; tcz_nsil (same) trials without spikes
%   tcz_an (double, animals x conditions x groups) - mean of tcz_mean over each V1 channel group's channels (NaN = animal
%     not used, no score for that group, or no channel with a value); tcz_an_nch (same) channels in each mean
%   tcz_all, tcz_all_sem, tcz_all_n (double, conditions x groups) - mean / SEM over the animals, animals in each
%   st_tc_t, st_tc_p, st_tc_diff (double, pairs x groups) - paired t-test across animals of the group means, LW - L:
%     t, p, mean difference (Fisher z); st_tc_n (same) animals with both conditions
%   lme_tc (cell {pairs x groups}) - LinearMixedModel z ~ cond + logcount + (1|animal); lme_tbl (same) - its table, one
%     row per trial: z (Fisher z), cond (0 = L, 1 = LW), logcount (log spikes), animal (categorical)
%   st_lme_b, st_lme_se, st_lme_t, st_lme_df, st_lme_p (double, pairs x groups) - the cond coefficient (LW - L at equal
%     spike count, Fisher z) and its test; st_lme_ci (pairs x groups x 2) 95% CI; st_lme_slope - logcount slope;
%     st_lme_ntr, st_lme_nan - trials / animals in the model; st_lme_nsil - trials left out (no spikes in align_ms on the group channels)
%   tczm_mean (cell {animals}) - (chanlist_v1 channels x 2 x comparisons) spike-count matched trial correlation of the
%     comparison's A and B, mean over the n_thin draws of the mean of the files, Fisher z; p_thin (same) each one's
%     spike keep probability (1 = not thinned); tczm_count (same) mean spike count per trial in align_ms after
%     thinning; tczm_nsil (same) silent trials. Per comparison (the L vs LW script: per condition)
%   tczm_an (double, animals x 2 x comparisons x groups), tczm_all, tczm_all_sem (2 x comparisons x groups) - as tcz_an
%     / tcz_all, A then B of each comparison
%   st_tcm_t, st_tcm_p, st_tcm_diff, st_tcm_n (double, pairs x groups) - paired t-test across animals, LW - L, matched
%   al_ci, alch, al_jv (double, animals x 1) - the alignment channel (place in chanlist_v1all / raw ID / place in
%     chanlist_v1); al_top (cell {animals}) the peak Light shank's top 3 kept channels (places in chanlist_v1all);
%     al_fstar (animals x conditions) Hz; al_delta (same) ms, the shift limit
%   alB_shift (cell {animals}{conditions}) - (trials x 1) ms, +d = the trial ran d ms late (aligned = trial(t + d)), same
%     trial order as trinfo; alB_pairlag (cell {animals}{conditions}{files}) (trials x trials) ms best shift of trial i
%     against trial j; alB_conv, alB_npass (cell {animals}{conditions}) (files x 1); alB_latsd (animals x conditions) ms
%   alB_tcz (cell {animals}{conditions}) - (single, trials x chanlist_v1 channels) each aligned trial's mean z with its
%     file's other trials; alB_mean (cell {animals}) - (chanlist_v1 channels x conditions) aligned trial correlation
%   alB_an, alB_gain_an (double, animals x conditions x groups) - group means of r_aligned, and minus tcz_an; alB_all,
%     alB_all_sem (conditions x groups) - mean / SEM over the animals
%   st_tca_t, st_tca_p, st_tca_n, st_tca_diff (double, pairs x groups) - paired t-test across animals of r_aligned, LW - L
%   lmea_tc, lmea_tbl, st_lmea_* - the mixed model on the aligned trials, as lme_tc / st_lme_* (z = aligned reliability,
%     logcount = log spikes in the aligned window)
%   tczma_mean (cell {animals}) - (chanlist_v1 channels x 2 x comparisons) aligned, spike-count matched trial
%     correlation, A then B; p_thin_al (same) keep probabilities; tczma_an (animals x 2 x comparisons x groups),
%     tczma_all, tczma_all_sem (2 x comparisons x groups); st_tcma_t, st_tcma_p, st_tcma_n, st_tcma_diff (pairs x
%     groups) its paired t-test
%   nullan_raw, nullan_al (cell {pairs}) - (animals x 2 shuffled groups x groups x n_null) group means of r_raw / r_aligned
%     per shuffle; null_gain (n_null x 2 x pairs x groups), null_dgain, null_dral (n_null x pairs x groups) - mean over
%     the animals per shuffle; st_null_gain_obs, st_null_pgain (2 x pairs x groups) observed gain and one-sided p;
%     st_null_dgain_obs, st_null_pdgain, st_null_dral_obs, st_null_pdral, st_null_n (pairs x groups) LW - L and
%     two-sided p
%   al_psth (cell {animals}{conditions}) - (align_ms bins x top channels x 2) mean rate unaligned / aligned; al_trials
%     (same) - (single, trials x align_ms bins x 2) every trial on the alignment channel (figures)
%   stk_v1ch, stk_s1ch (double, animals x 1) - raw IDs of the V1 / S1 channel in the stacked trials (NaN = not shown);
%     report_stk (string) - channels shown and animals left out
%
% Dependencies: NNx_BaseAnalysis*.m (spiking files, ProbeInfo); NNx_TrialRemove_Conditional(_callable).m (tr_remove
%   mask format, conditional sets); NNx_editProbeInfo_ChLabel_StimData.m (ShankLabels.Light); uipickfiles.m; Signal
%   Processing Toolbox (dpss); Statistics Toolbox (ttest, fitlme, binornd); MATLAB R2022a+ (tiledlayout). Mirrors
%   NNx_StochRes_MUA_LvsLW_multianimal.m; setup, loading and S1 shank pick are the ones in
%   NNx_StochRes_MUA_multianimal.m; the shank rank is the one in NNx_SummaryAnalysis_MultiMouse_allChannels.m.
%   Local functions (mt_poisson, align_consensus, trialcorr_file, the slider: add_panelslider, panelslider_keypress)
%   are the last lines of the script
%

%% Setup: Specify Animals, Conditions, and Analysis Info

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data? (exactly how their file names start: <animal>-<stim>-spiking_results.mat; animals with L and LW
%recordings both before and after TTX)
mice = ["20260508-p9", "20260509-p10", "20261127-p11_1", "20261129-p11_1", "20261129-p11_2"];

%which probe has the V1 MUA? (an entry of ProbeInfo.Areas for every mouse, or a probe number like "1")
region = "V1";

%what are the two groups, and which conditions go in each? (you'll pick each condition's files next, every animal at
%once). More than one condition per group (e.g. intensities): same number in both, IN MATCHING ORDER, they are paired
%by position. Conditions are never pooled
grpnames = {'L','LW'};
condis_grp{1} = {'light'}; %conditions in group 1 (Normal)
condis_grp{2} = {'lightwhisker'}; %conditions in group 2 (Normal)

%and the same conditions after TTX? (in the same order as above: condis_ttx{g}{k} is condis_grp{g}{k} after TTX).
%Comparisons, per set: LW vs L, L_TTX vs L, LW_TTX vs LW, LW_TTX vs L_TTX
statenames = {'Normal','TTX'};
condis_ttx{1} = {'light_TTX'}; %conditions in group 1 (TTX)
condis_ttx{2} = {'lightwhisker_TTX'}; %conditions in group 2 (TTX)

%leave out trials flagged under these conditional trial set names? (made with NNx_TrialRemove_Conditional.m,
%e.g. {"whisker_twitch_artifact"}). {} = no, only tr_remove
tr_conditional_use = {};

%where are the spiking and ProbeInfo files?
spike_dir = 'E:\Roy\Processed Silicon Probe Data\Spiking';
probeinfo_dir = 'E:\Roy\Processed Silicon Probe Data\ProbeInfo';

%Where should I, Matlab, put the results? (Desktop while we're testing)
save_directory = 'C:\Users\rmissa\Desktop\StochRes_multi_test'; %results in \StochRes_multi, figures in \Figures_StochResMulti
% save_directory = 'E:\Roy\Processed Silicon Probe Data\StochRes';

%%%V1 channels (each one computed on its own, only the final statistic is pooled)%%%
v1_label = "Light"; %ShankLabels score that ranks the V1 shanks
v1_rank = 1; %which shank: 1 = the highest score
v1_depths = 1:3; %which of its kept channels, counted from the top (Chan_Depth)

%%%V1 channel groups of the spectra (ShankRank)%%%
v1grp_labels = ["Light","Whisker"]; %ShankLabels scores on the V1 probe, one channel group each: the 1st is the main one, the others secondary
v1grp_shankpm = 2; %shanks on each side of the peak (ShankRank 1) shank, cut at the probe edge
v1grp_maxdepth = 3; %top this many kept channels of each of those shanks (Chan_Depth)

%%%S1 (probe 2)%%%
s1_shanks_set = {}; %S1 shanks per mice entry, to skip the pick by eye (e.g. {[2 3], [1 2], ...}; an empty entry = pick by eye)
s1_shanks_dir = 'C:\Users\rmissa\Desktop\StochRes_CondCompare_test\S1ShankPicks'; %where each animal's S1 shank pick is
    %loaded from and saved to (<animal>-S1shanks.mat, as the CondCompare script): an animal with a file skips the pick by
    %eye (delete it to pick again)
s1_plot_ms = [-500 1500]; %ms shown in the shank-pick figure (mean spike rate of the Normal group 2 trials) and the stacked trials
s1w_label = "Whisker"; %ShankLabels score on the S1 probe: its highest-scoring shank is the peak whisker shank (S1 spectra, as the whisker-only script)
s1w_ntop = 3; %top this many kept channels of that shank (ProbeMaps row 1 = top; fewer = all it has)

%%%Windows%%%
stim_onset_30k = 150001; %sample of stimulus onset (0 ms) in stim_spike_stimchunks, 30 kHz
fs_mua = 30000; %Hz, MUA sampling rate
win_ms = [75 3000]; %ms post stimulus: spike counts, the post-stim spectrum, the S1 values
pre_ms = [-2925 0]; %ms, pre-stim stretch of the spectral change (must be as long as win_ms: then the tapers are the same)
align_ms = [350 3000]; %ms post stimulus, window of the trial correlation and the alignment (sustained/rhythmic part)
% max_lag_ms = 50; %replaced: the alignment shift can be half a cycle of an 8 Hz f* (62.5 ms)
max_lag_ms = 65; %ms, room loaded for the biggest alignment shift of a trial (either way)
smooth_ms = 25; %ms, total width of the Gaussian kernel for the spike-rate traces (as the single-animal script)
pad_ms = 100; %ms loaded past every window, so the smoothing has no edge inside one
fstar_hz = [8 20]; %Hz, the trial alignment's f* = the peak of the alignment channel's mean spectrum in here (shift limit = half a cycle of f*)
b_maxpass = 20; %trial alignment: most passes over the trials before giving up on convergence
n_null = 100; %shuffles of the alignment's null (condition labels shuffled within each animal, the alignment rerun each time: slow, and 4 comparisons here)
n_thin = 20; %random spike-thinning draws of the spike-count matched trial correlation (the higher-firing condition thinned to the other's mean count)

%%%Spectra%%%
psd_nw = [4 2]; %multitaper time-halfbandwidth: 1st = the main setting, 2nd = the robustness check (2*NW - 1 tapers each)
psd_hz = [3 80]; %Hz, spectrum kept
bands = [8 15; 25 45]; %Hz, one row per band
bandnames = {'alpha','lowgamma'}; %a name per band
line_hz = [48 52]; %Hz, 50 Hz mains, left out of the band means. One row per band, e.g. [48 52; 98 102]

%%%Tests on the V1 spectra, every comparison (paired t-tests across animals)%%%
test_bands = [8 20; 25 45]; %Hz, the hypothesis windows (each animal's band mean, no FDR), one row each
fdr_q = 0.05; %Benjamini-Hochberg false discovery rate of the by-frequency test

%%%Plotting details%%%
%V1 spike-rate spectra, animal mean per condition?
plot_spectra = 1;
    % 0 = no
    % 1 = yes
%trial-to-trial correlation of every kept V1 channel, per animal in probe layout (slider over animals)?
plot_trialcorr = 1;
    % 0 = no
    % 1 = yes
%trial alignment (mean response and every trial of the main Light shank, per animal, sliders) and the aligned tests + null?
plot_align = 1;
    % 0 = no
    % 1 = yes
%color each animal's line in the bar plots (legend of the animals)?
plot_ancolor = 1;
    % 0 = grey, every animal the same
    % 1 = one color per animal
%save the figures? (.fig, sliders still work)
plotsave = 0;
    % 0 = no
    % 1 = yes

%%%nothing else to fill in%%%




%Now beginning the data loading section

%% Data PreProcessing: conditions, comparisons and windows

mice = string(mice); %string array, easier to compare
nmice = numel(mice);
run_notes = strings(0,1); %problems for the report at the end (nothing printed mid-script)

%every condition in one list: group 1, group 2, group 1 TTX, group 2 TTX
nset = numel(condis_grp{1});
if numel(condis_grp) ~= 2 || numel(condis_grp{2}) ~= nset || numel(condis_ttx) ~= 2 || ...
        numel(condis_ttx{1}) ~= nset || numel(condis_ttx{2}) ~= nset
    error('Conditions are matched by position (condis_grp{g}{k} with its TTX condis_ttx{g}{k}): give 2 groups, Normal and TTX, with the same number of conditions')
end
condis = [condis_grp{1} condis_grp{2} condis_ttx{1} condis_ttx{2}];
condgrp = repmat([ones(1,nset) 2*ones(1,nset)], 1, 2); %1 = group 1, 2 = group 2
condstate = [ones(1,2*nset) 2*ones(1,2*nset)]; %1 = Normal, 2 = TTX
ncond = numel(condis);
quad = (1:nset)' + [0 1 2 3]*nset; % [sets x 4] places in condis: group 1, group 2, group 1 TTX, group 2 TTX

%the comparisons [A B] (difference = B - A), per set: LW vs L, L_TTX vs L, LW_TTX vs LW, LW_TTX vs L_TTX. They are
%the "pairs" of every test (pp loops): the L vs LW script's pairs, with more of them
pairs = zeros(0,2);
for k = 1:nset
    pairs = [pairs; quad(k,[1 2]); quad(k,[1 3]); quad(k,[2 4]); quad(k,[3 4])]; %#ok<AGROW>
end
npair = size(pairs,1);
pairnames = cell(1,npair);
for k = 1:npair
    pairnames{k} = [condis{pairs(k,2)} ' vs ' condis{pairs(k,1)}];
end
cmp = pairs; %kept so the variables match the L vs LW script
cmpnames = pairnames;
cmp_primary = true(1,npair); %all 4 are planned
ncmp = npair;
plotcond = reshape(quad', 1, []); %every condition once, L, LW, L_TTX, LW_TTX of each set (the per-condition figures)

%colors: group 1 black, group 2 red, later conditions of a group a bit lighter, TTX a lighter shade of the same color
grpcol = [0 0 0; 0.85 0 0];
condcol = zeros(ncond,3);
for con = 1:ncond
    k = mod(con - 1, nset) + 1; %which set
    shade = 0.3 * (k - 1) / max(nset - 1, 1);
    if condstate(con) == 2
        shade = shade + 0.45; %TTX
    end
    condcol(con,:) = grpcol(condgrp(con),:) * (1 - shade) + shade;
end
%"B - A" of each comparison, for the figure text
pairdiff = cell(1,npair);
for k = 1:npair
    pairdiff{k} = [condis{pairs(k,2)} ' - ' condis{pairs(k,1)}];
end

%1 ms bins of the loaded stretch: every window, the alignment shifts, plus pad_ms for the smoothing
maxlag = max_lag_ms; %bins (1 ms each)
load_ms = [min([pre_ms(1) win_ms(1) align_ms(1)-max_lag_ms s1_plot_ms(1)]) - pad_ms, ...
    max([win_ms(2) align_ms(2)+max_lag_ms s1_plot_ms(2)]) + pad_ms]; %ms around stim onset
nbins = diff(load_ms);
t_bin = load_ms(1) + (0:nbins-1); % [1 x bins] ms where each bin starts
perbin = fs_mua/1000; %MUA samples per 1 ms bin
loadsamp = (stim_onset_30k + load_ms(1)*perbin) : (stim_onset_30k + load_ms(2)*perbin - 1); %MUA samples read from each file
postb = find(t_bin >= win_ms(1) & t_bin < win_ms(2)); %bins of the post-stim window
preb = find(t_bin >= pre_ms(1) & t_bin < pre_ms(2)); %bins of the pre-stim window
if numel(preb) ~= numel(postb)
    error('pre_ms and win_ms need the same length (the same tapers for the spectral change)')
end
alb = find(t_bin >= align_ms(1) & t_bin < align_ms(2)); %bins of the alignment window
albx = (alb(1) - maxlag):(alb(end) + maxlag); %the same + room for every shift
nb_al = numel(alb);
s1pb = find(t_bin >= s1_plot_ms(1) & t_bin < s1_plot_ms(2)); %bins of the S1 shank-pick figure
s1pbx = find(t_bin >= s1_plot_ms(1) - pad_ms & t_bin < s1_plot_ms(2) + pad_ms); %the same + pad_ms each side (the stacked trials' smoothing)

%multitaper tapers, one set per NW, and the band frequencies (mains left out)
nwin = numel(postb);
nfft = 2^nextpow2(nwin);
f_all = (0:nfft/2)' * 1000/nfft; %Hz
fkeep = f_all >= psd_hz(1) & f_all <= psd_hz(2);
spec_f = f_all(fkeep); % [freqs x 1] Hz
tapers = cell(1,2); %{NW settings} [window samples x tapers]
for nwi = 1:2
    tapers{nwi} = dpss(nwin, psd_nw(nwi), 2*psd_nw(nwi) - 1);
end
isline = false(size(spec_f));
for b = 1:size(line_hz,1)
    isline(spec_f >= line_hz(b,1) & spec_f <= line_hz(b,2)) = true;
end
nband = size(bands,1);
fband = cell(1,nband); %{bands} places in spec_f
for b = 1:nband
    fband{b} = find(spec_f >= bands(b,1) & spec_f <= bands(b,2) & isline == false);
end

%the S1 values kept for every trial: its spike count, then each band's rhythm
nv1 = numel(v1_depths);
xnames = ["spike count", string(bandnames) + " rhythm"]; %S1 value of each trial
nx = numel(xnames);


%% Data Extraction: pick the spiking files (all animals at once)

%one file picker per condition, every animal's files at once
superCondis_dir = cell(1,ncond);
for con = 1:ncond
    superCondis_dir{con} = uipickfiles('FilterSpec',spike_dir,'Prompt',['Choose ' condis{con} ' spiking files (all animals)'],'REFilter','-spiking_results\.mat$');
    if iscell(superCondis_dir{con}) == false
        error(['No files picked for ' condis{con}])
    end
end

%one flat list of files, and which mouse each one is from (file names start with animal-)
filepath = {}; %{files} full path
filemouse = []; %index into mice
filecon = []; %index into condis
for con = 1:ncond
    for file = 1:numel(superCondis_dir{con})
        [~,fname] = fileparts(superCondis_dir{con}{file});
        % m = find(startsWith(fname, mice + "-")); %bug: with a list of patterns startsWith gives one "any of them" answer, so every file went to mouse 1
        m = [];
        for i = 1:nmice
            if startsWith(fname, mice(i) + "-")
                m(end+1) = i; %#ok<SAGROW>
            end
        end
        if numel(m) ~= 1
            error(['Condition ' condis{con} ': file "' fname '" matches ' num2str(numel(m)) ' of the listed mice (needs exactly 1)'])
        end
        filepath{end+1} = superCondis_dir{con}{file}; %#ok<SAGROW>
        filemouse(end+1) = m; %#ok<SAGROW>
        filecon(end+1) = con; %#ok<SAGROW>
    end
end
nfiles = numel(filepath);


%% Data Extraction: each animal's V1 channels (shank rank + depth) and kept S1 channels

%V1: the shanks ranked by their ShankLabels.(v1_label) score exactly as the summary script does (highest = 1, NaN score
%-> NaN rank, ties -> lower shank first), then the v1_rank shank's kept channels at v1_depths from the top (Chan_Depth).
%S1: every kept channel of probe 2 (the shanks are picked later)
v1chan = nan(nmice,nv1); %raw channel IDs, one column per V1 position
v1shank = nan(nmice,1); %the shank (ProbeMaps column)
v1ok = false(nmice,1); %animal has its V1 channels
ngrp = numel(v1grp_labels);
v1grp_chans = cell(ngrp,nmice); %{groups x animals} [channels x 1] raw IDs of each V1 channel group (sorted)
v1grp_shank = nan(nmice,ngrp); %each group's peak (ShankRank 1) shank, ProbeMaps column
v1grp_nch = zeros(nmice,ngrp); %channels in each group
chanlist_v1 = cell(1,nmice); %{animals} [channels x 1] every channel of the V1 channel groups once (sorted), for the V1 spectra
pmaps_v1 = cell(1,nmice); %{animals} [rows x shanks] raw channel IDs of the V1 probe, 0 = no site
chanlist_v1all = cell(1,nmice); %{animals} [channels x 1] every kept V1 channel (sorted), for the trial correlation
chrow_v1 = cell(1,nmice); %{animals} ProbeMaps row of each chanlist_v1all channel
chshank_v1 = cell(1,nmice); %{animals} ProbeMaps column (shank)
v1grp_idx = cell(1,nmice); %{animals} [channels x 1] places of chanlist_v1 in chanlist_v1all
pmaps_s1 = cell(1,nmice); %{animals} [rows x shanks] raw channel IDs, 0 = no site
chanlist_s1 = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
chrow_s1 = cell(1,nmice); %{animals} ProbeMaps row of each kept channel
chshank_s1 = cell(1,nmice); %{animals} ProbeMaps column (shank)
s1w_shank = nan(nmice,1); %ProbeMaps column of the S1 peak whisker shank
s1w_idx = cell(1,nmice); %{animals} [channels x 1] its top s1w_ntop kept channels, places in chanlist_s1, top to bottom
s1w_ch = cell(1,nmice); %{animals} [channels x 1] the same as raw channel IDs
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
    pmap = pinfo.ProbeMaps{prb};
    chremove = [];
    if numel(pinfo.Ch_Remove) >= prb
        chremove = pinfo.Ch_Remove{prb};
    end

    %kept channels numbered 1..n from the top of each shank (Chan_Depth)
    depthmap = nan(size(pmap));
    for s = 1:size(pmap,2)
        kept = pmap(:,s) > 0 & ismember(pmap(:,s), chremove) == false;
        depthmap(kept,s) = 1:nnz(kept);
    end

    %shank ranks: highest score = 1, NaN score -> NaN rank, ties -> lower shank number first
    SL = [];
    if isfield(pinfo,'ShankLabels') && numel(pinfo.ShankLabels) >= prb
        SL = pinfo.ShankLabels{prb};
    end
    lab = char(v1_label);
    if isstruct(SL) == false || isfield(SL, lab) == false || numel(SL.(lab)) ~= size(pmap,2)
        run_notes(end+1) = mice(m) + ": no ShankLabels." + v1_label + " (one per shank) on the " + region + " probe, animal left out"; %#ok<SAGROW>
    else
        score = double(SL.(lab));
        shankrank = nan(1,numel(score));
        valid = find(isnan(score) == false);
        [~,ord] = sort(score(valid),'descend');
        shankrank(valid(ord)) = 1:numel(valid);
        shk = find(shankrank == v1_rank);
        if isempty(shk)
            run_notes(end+1) = mice(m) + ": no shank of rank " + v1_rank + ", animal left out"; %#ok<SAGROW>
        else
            [isthere, loc] = ismember(v1_depths, depthmap(:,shk)); %the rows of the wanted depths
            if all(isthere) == false
                run_notes(end+1) = mice(m) + ": shank " + shk + " has only " + max(depthmap(:,shk)) + " kept channels, animal left out"; %#ok<SAGROW>
            else
                v1shank(m) = shk;
                v1chan(m,:) = pmap(loc, shk)'; %the V1 channels, top first
                v1ok(m) = true;
            end
        end
    end

    %the V1 channel groups of the spectra: for each v1grp_labels score, the ShankRank 1 shank +/- v1grp_shankpm shanks
    %(cut at the probe edge) and the top v1grp_maxdepth kept channels of each (ShankRank as above)
    shankmap = repmat(1:size(pmap,2), size(pmap,1), 1); %ProbeMaps column of every site
    for k = 1:ngrp
        lab = char(v1grp_labels(k));
        if isstruct(SL) == false || isfield(SL, lab) == false || numel(SL.(lab)) ~= size(pmap,2) || all(isnan(double(SL.(lab))))
            run_notes(end+1) = mice(m) + ": no ShankLabels." + lab + " (one per shank) on the " + region + " probe, no " + lab + " channel group"; %#ok<SAGROW>
            continue
        end
        score = double(SL.(lab));
        shankrank = nan(1,numel(score));
        valid = find(isnan(score) == false);
        [~,ord] = sort(score(valid),'descend');
        shankrank(valid(ord)) = 1:numel(valid);
        v1grp_shank(m,k) = find(shankrank == 1);
        v1grp_chans{k,m} = sort(pmap(abs(shankmap - v1grp_shank(m,k)) <= v1grp_shankpm & depthmap >= 1 & depthmap <= v1grp_maxdepth)); %peak shank +/- v1grp_shankpm, top channels
        v1grp_nch(m,k) = numel(v1grp_chans{k,m});
    end
    chanlist_v1{m} = unique(vertcat(v1grp_chans{:,m})); %every group channel once (the groups share some)

    %every kept V1 channel (trial correlation) and where it sits on the probe (probe-layout figure)
    pmaps_v1{m} = pmap;
    chanlist_v1all{m} = sort(pmap(depthmap >= 1)); %kept = has a Chan_Depth
    chrow_v1{m} = zeros(numel(chanlist_v1all{m}),1);
    chshank_v1{m} = zeros(numel(chanlist_v1all{m}),1);
    for ch = 1:numel(chanlist_v1all{m})
        [chrow_v1{m}(ch), chshank_v1{m}(ch)] = find(pmap == chanlist_v1all{m}(ch));
    end
    [~,v1grp_idx{m}] = ismember(chanlist_v1{m}, chanlist_v1all{m}); %the group channels are kept channels, so all found

    %S1 = probe 2 for now (not picked by its ProbeInfo.Areas name: that can be refined once the upstream labels are ready)
    if numel(pinfo.ProbeMaps) < 2
        error([char(mice(m)) ': ProbeInfo has no 2nd probe (S1)'])
    end
    pmaps_s1{m} = pinfo.ProbeMaps{2};
    chremove = [];
    if numel(pinfo.Ch_Remove) >= 2
        chremove = pinfo.Ch_Remove{2};
    end
    chanlist_s1{m} = setdiff(nonzeros(pmaps_s1{m}), chremove(:)); %sorted column of raw channel IDs
    chrow_s1{m} = zeros(numel(chanlist_s1{m}),1);
    chshank_s1{m} = zeros(numel(chanlist_s1{m}),1);
    for ch = 1:numel(chanlist_s1{m})
        [chrow_s1{m}(ch), chshank_s1{m}(ch)] = find(pmaps_s1{m} == chanlist_s1{m}(ch)); %where this channel sits on the probe
    end

    %the S1 peak whisker shank (highest ShankLabels{2}.(s1w_label) score, as the whisker-only script, not the by-eye
    %pick) and its top s1w_ntop kept channels. No score = animal left out of the S1 spectra
    SL2 = [];
    if isfield(pinfo,'ShankLabels') && numel(pinfo.ShankLabels) >= 2
        SL2 = pinfo.ShankLabels{2};
    end
    lab = char(s1w_label);
    if isstruct(SL2) == false || isfield(SL2, lab) == false || all(isnan(double(SL2.(lab))))
        run_notes(end+1) = mice(m) + ": no ShankLabels{2}." + s1w_label + " on the S1 probe, left out of the S1 spectra"; %#ok<SAGROW>
    else
        [~,s1w_shank(m)] = max(double(SL2.(lab))); %shank with the highest score (NaN shanks skipped)
        onshank = find(chshank_s1{m} == s1w_shank(m)); %its kept channels (places in chanlist_s1)
        [~,o] = sort(chrow_s1{m}(onshank)); %top to bottom
        onshank = onshank(o);
        s1w_idx{m} = onshank(1:min(s1w_ntop, numel(onshank))); %only the top s1w_ntop (all of them if the shank has fewer)
        s1w_ch{m} = chanlist_s1{m}(s1w_idx{m});
        if numel(s1w_idx{m}) < s1w_ntop
            run_notes(end+1) = mice(m) + ": S1 peak " + s1w_label + " shank " + s1w_shank(m) + " has only " + ...
                numel(s1w_idx{m}) + " kept channels, all used"; %#ok<SAGROW>
        end
    end
end
clear pinfo SL SL2


%% Data Extraction: load the good trials as 1 ms spike counts (V1 channels, every kept S1 and V1 channel)

%every HDF5 piece of a spiking file holds all trials x all channels x 2 samples, so V1 and S1 are read together in
%200 ms stretches (as the single-animal script). V1 keeps its 1 ms counts; S1 is boiled down right away to each trial's
%spike count in win_ms and its spike-rate spectrum's band rhythm (Poisson-normalized, first NW), + a mean rate for the
%shank-pick figure and its 1 ms counts around the stimulus (s1_plot_ms, for the stacked trials)
v1cnt = cell(1,nmice); %{animals}{conditions} [trials x bins x V1 positions] spike counts, single
s1val = cell(1,nmice); %{animals}{conditions} [trials x kept S1 channels x S1 values] count, band rhythms
s1stk_cnt = cell(1,nmice); %{animals}{conditions} [trials x s1pbx bins x kept S1 channels] uint8 1 ms spike counts (stacked trials)
s1psth_sum = cell(1,nmice); %{animals} [shown bins x kept S1 channels] spikes summed over the Normal group 2 trials
s1psth_n = zeros(nmice,1); %those trials
v1spec_tr_poi = cell(1,nmice); %{animals}{conditions} [freqs x trials x chanlist_v1 channels] single, 1 = random firing
v1spec_tr_raw = cell(1,nmice); %{animals}{conditions} [freqs x trials x chanlist_v1 channels] single, (spikes/s)^2/Hz
s1w_tr_poi = cell(1,nmice); %{animals}{conditions} [freqs x trials x peak whisker shank channels] 1 = random firing
s1w_tr_raw = cell(1,nmice); %{animals}{conditions} [freqs x trials x peak whisker shank channels] (spikes/s)^2/Hz
v1all_cnt = cell(1,nmice); %{animals}{conditions} [trials x albx bins x chanlist_v1all channels] uint8 1 ms spike counts, align_ms + the shifts
trinfo = cell(1,nmice); %{animals}{conditions} [trials x 2] file number, tr_keep value
inv_before = zeros(nmice,ncond); %trials extracted (tr_keep)
inv_after = zeros(nmice,ncond); %good trials (tr_remove + tr_conditional_use)
filesused = strings(nfiles,5); %animal, condition, file, extracted, good
for m = 1:nmice
    v1cnt{m} = cell(1,ncond);
    s1val{m} = cell(1,ncond);
    s1stk_cnt{m} = cell(1,ncond);
    trinfo{m} = cell(1,ncond);
    s1psth_sum{m} = zeros(numel(s1pb), numel(chanlist_s1{m}));
    v1spec_tr_poi{m} = cell(1,ncond);
    v1spec_tr_raw{m} = cell(1,ncond);
    s1w_tr_poi{m} = cell(1,ncond);
    s1w_tr_raw{m} = cell(1,ncond);
    v1all_cnt{m} = cell(1,ncond);
end

tic
for file = 1:nfiles
    m = filemouse(file);
    con = filecon(file);
    [~,fname] = fileparts(filepath{file});
    filesused(file,:) = [mice(m) string(condis{con}) string(filepath{file}) "" ""];
    if v1ok(m) == false
        continue %animal without its V1 channels (in run_notes)
    end
    disp(['MUA: Loading ' fname])
    sdat = matfile(filepath{file}); %-v7.3 file, read only the parts we need
    tr_keep = sdat.tr_keep;
    tr_remove = sdat.tr_remove;
    if numel(tr_remove) ~= numel(tr_keep)
        error([fname ': tr_remove is not a 0/1 mask over tr_keep (old format). Run the file through NNx_TrialRemove_Conditional first'])
    end
    szspk = size(sdat,'stim_spike_stimchunks'); % [trials samples channels] without loading it
    if loadsamp(1) < 1 || loadsamp(end) > szspk(2)
        error([fname ': the windows run off the end of the trials (' num2str(szspk(2)) ' samples)'])
    end
    trs = tr_keep(tr_remove == 0); %good trials
    trs = trs(:);

    %leave out the trials flagged under tr_conditional_use (TrialIdx = tr_keep values)
    if isempty(tr_conditional_use) == false
        if any(strcmp(who('-file',filepath{file}),'tr_remove_conditional'))
            tc = sdat.tr_remove_conditional;
        else
            tc = table('Size',[0,2],'VariableTypes',{'string','double'},'VariableNames',{'Name','TrialIdx'});
        end
        for k = 1:numel(tr_conditional_use)
            namerows = strcmp(tc.Name, tr_conditional_use{k});
            if any(namerows) == false
                run_notes(end+1) = string(fname) + ": never evaluated for " + tr_conditional_use{k} + ", none of its trials left out"; %#ok<SAGROW>
                continue
            end
            trs = trs(ismember(trs, tc.TrialIdx(namerows)) == false);
        end
    end
    ntr = numel(trs);
    inv_before(m,con) = inv_before(m,con) + numel(tr_keep);
    inv_after(m,con) = inv_after(m,con) + ntr;
    filesused(file,4:5) = [string(numel(tr_keep)) string(ntr)];
    if ntr == 0
        continue
    end

    %read every channel at once, 200 ms at a time, then keep the good trials and the wanted channels
    % chans = [v1chan(m,:)'; chanlist_s1{m}]; %replaced: the V1 spectra need the V1 channel groups too
    % chans = [v1chan(m,:)'; chanlist_s1{m}; chanlist_v1{m}]; %replaced: the trial correlation needs every kept V1 channel
    chans = [v1chan(m,:)'; chanlist_s1{m}; chanlist_v1all{m}]; %raw IDs: the V1 positions, every kept S1 channel, every kept V1 channel
    nchr = numel(chans);
    ns1 = numel(chanlist_s1{m});
    tr_rng = min(trs):max(trs);
    ch_rng = min(chans):max(chans);
    blk_bins = 200; %bins per read
    counts = zeros(ntr, nbins, nchr, 'single'); % [good trials x bins x channels], single halves the memory
    for b1 = 1:blk_bins:nbins
        bidx = b1:min(b1+blk_bins-1, nbins); %bins in this read
        sidx = loadsamp((bidx(1)-1)*perbin+1 : bidx(end)*perbin); %their MUA samples
        blk = sdat.stim_spike_stimchunks(tr_rng, sidx, ch_rng); % [trial block x samples x channel block] 0/1 spike onsets
        blk = single(blk(trs - tr_rng(1) + 1, :, chans - ch_rng(1) + 1));
        counts(:,bidx,:) = reshape(sum(reshape(blk, ntr, perbin, numel(bidx), nchr), 2), ntr, numel(bidx), nchr); %spikes per bin
    end
    clear blk

    %V1: keep the counts
    v1cnt{m}{con} = cat(1, v1cnt{m}{con}, counts(:,:,1:nv1));
    trinfo{m}{con} = cat(1, trinfo{m}{con}, [file*ones(ntr,1) trs]);

    %S1: each trial's spike count in win_ms and the band rhythm of its spike-rate spectrum
    % s1c = counts(:,:,nv1+1:end); %replaced: every kept V1 channel now comes after the S1 ones
    s1c = counts(:,:,nv1+(1:ns1)); % [trials x bins x kept S1 channels]
    nch_s1 = size(s1c,3);
    sv = zeros(ntr, nch_s1, nx); % [trials x S1 channels x S1 values]
    sv(:,:,1) = reshape(sum(s1c(:,postb,:),2), ntr, nch_s1); %spike count in win_ms
    for ch = 1:nch_s1
        R = mt_poisson(double(s1c(:,postb,ch))', tapers{1}, nfft, fkeep, 1000); % [freqs x trials] 1 = random firing
        for b = 1:nband
            sv(:,ch,1+b) = mean(R(fband{b},:),1)';
        end
    end
    s1val{m}{con} = cat(1, s1val{m}{con}, sv);
    s1stk_cnt{m}{con} = cat(1, s1stk_cnt{m}{con}, uint8(s1c(:,s1pbx,:))); %the stacked trials (channel picked after the shank pick); uint8: at most 30 spikes per 1 ms bin

    %S1 peak whisker shank: every trial's spectrum in win_ms, Poisson-normalized and raw (as V1 in the spectra section)
    nw = numel(s1w_idx{m});
    P_poi = zeros(numel(spec_f), ntr, nw); % [freqs x trials x peak whisker shank channels]
    P_raw = zeros(numel(spec_f), ntr, nw);
    for j = 1:nw
        [P_poi(:,:,j), P_raw(:,:,j)] = mt_poisson(double(s1c(:,postb,s1w_idx{m}(j)))', tapers{1}, nfft, fkeep, 1000);
    end
    s1w_tr_poi{m}{con} = cat(2, s1w_tr_poi{m}{con}, P_poi);
    s1w_tr_raw{m}{con} = cat(2, s1w_tr_raw{m}{con}, P_raw);

    %the V1 channel groups' channels: each trial's spectrum in win_ms, Poisson-normalized and raw (single: up to ~30 channels)
    nv1all = numel(chanlist_v1{m});
    P_poi = zeros(numel(spec_f), ntr, nv1all, 'single'); % [freqs x trials x kept V1 channels]
    P_raw = zeros(numel(spec_f), ntr, nv1all, 'single');
    for j = 1:nv1all
        % [P_poi(:,:,j), P_raw(:,:,j)] = mt_poisson(double(counts(:,postb,nv1+ns1+j))', tapers{1}, nfft, fkeep, 1000); %replaced: every kept V1 channel is loaded now
        [P_poi(:,:,j), P_raw(:,:,j)] = mt_poisson(double(counts(:,postb,nv1+ns1+v1grp_idx{m}(j)))', tapers{1}, nfft, fkeep, 1000);
    end
    v1spec_tr_poi{m}{con} = cat(2, v1spec_tr_poi{m}{con}, P_poi);
    v1spec_tr_raw{m}{con} = cat(2, v1spec_tr_raw{m}{con}, P_raw);

    %every kept V1 channel: the 1 ms counts of align_ms + the shifts, for the trial correlation after all files are in
    %(a condition can come from more than one file). uint8: at most 30 spikes per 1 ms bin, a quarter of single's memory
    v1all_cnt{m}{con} = cat(1, v1all_cnt{m}{con}, uint8(counts(:,albx,nv1+ns1+(1:numel(chanlist_v1all{m})))));
    if condgrp(con) == 2 && condstate(con) == 1 %the shank-pick figure shows the Normal lightwhisker trials (the ones that drive S1, before TTX)
        s1psth_sum{m} = s1psth_sum{m} + reshape(sum(s1c(:,s1pb,:),1), numel(s1pb), nch_s1);
        s1psth_n(m) = s1psth_n(m) + ntr;
    end
end
clear counts s1c sdat P_poi P_raw
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);
disp('MUA: All loaded, now you have 1 ms spike counts of every good trial')


%% Data Visualization: pick the S1 shanks (each channel's mean spike rate, probe layout)

%one figure per animal: every kept S1 channel's mean spike rate over the Normal group 2 (lightwhisker) trials, placed like the
%probe. Look at which shanks respond like they're in the right spot, then type them in. The picks are saved in
%s1_shanks_dir (one file per animal). Animals set in s1_shanks_set, or with a saved pick from an earlier run (this or
%another StochRes script), skip this. Rerun this section alone to pick again (it only needs the loading; delete an
%animal's file to repick it)
s1_shanks = cell(1,nmice); %{animals} [1 x shanks] the chosen shanks (ProbeMaps columns)
s1_use = cell(1,nmice); %{animals} [channels x 1] logical, chanlist_s1 channels on the chosen shanks
s1_pickfrom = strings(1,nmice); %where each pick came from: "Setup", "file" or "by eye" (for the report)
s1_byeye = false(1,nmice); %animals picked by eye in this run (saved after the pick)
s1figs = gobjects(1,nmice);
t_s1 = t_bin(s1pb); %ms

%TEMPORARY (until the pipeline has proper file management): take the S1 shanks picked in the StateEffects run, matched
%by animal name, in place of s1_shanks_set (animals not in that file still go to a saved pick or the pick by eye)
s1_shanks_file = 'C:\Users\rmissa\Desktop\StochRes_multi_test\StochRes_multi\StochRes_multi_state.mat';
tmp_s1 = load(s1_shanks_file, 's1_shanks', 'mice');
s1_shanks_set = cell(1,nmice);
for m = 1:nmice
    k = find(string(tmp_s1.mice) == mice(m));
    if isempty(k) == false
        s1_shanks_set{m} = tmp_s1.s1_shanks{k};
    end
end
clear tmp_s1

%animals set by hand take their shanks now, then animals with a saved pick (s1_shanks_dir), the rest get picked by eye
redo = [];
for m = find(v1ok)'
    pickfile = fullfile(s1_shanks_dir, mice(m) + "-S1shanks.mat");
    if numel(s1_shanks_set) >= m && isempty(s1_shanks_set{m}) == false
        s1_shanks{m} = intersect(s1_shanks_set{m}(:)', unique(chshank_s1{m})'); %only shanks that have kept channels
        s1_use{m} = ismember(chshank_s1{m}, s1_shanks{m});
        s1_pickfrom(m) = "Setup";
    elseif isfile(pickfile)
        sp = load(pickfile,'s1_shanks_pick');
        s1_shanks{m} = intersect(sp.s1_shanks_pick(:)', unique(chshank_s1{m})'); %only shanks that have kept channels
        s1_use{m} = ismember(chshank_s1{m}, s1_shanks{m});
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
        if isgraphics(s1figs(m)) %an old pick's figure, make it fresh
            close(s1figs(m))
        end

        %each channel's mean rate (Gaussian smooth_ms, as the V1 rates), same y range on every channel of the animal
        nrow = size(pmaps_s1{m},1);
        nshank = size(pmaps_s1{m},2);
        psth = smoothdata(s1psth_sum{m} / max(s1psth_n(m),1), 1, 'gaussian', smooth_ms) * 1000; % [bins x channels] spikes/s
        yhi = max([psth(:); 1]);
        s1figs(m) = figure();
        set(gcf, 'Position', get(0, 'Screensize'));
        tl = tiledlayout(nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
        title(tl, char(mice(m) + " S1-Probe (probe 2), mean spike rate of " + s1psth_n(m) + " " + statenames{1} + " group 2 (" + grpnames{2} + ") trials"), 'Interpreter','none')
        for ch = 1:numel(chanlist_s1{m})
            ax = nexttile(tl, (chrow_s1{m}(ch) - 1)*nshank + chshank_s1{m}(ch)); %this channel's place on the probe
            plot(ax, t_s1, psth(:,ch), 'k')
            xline(ax, 0)
            xlim(ax, s1_plot_ms)
            ylim(ax, [0 yhi])
            set(ax, 'FontSize',6)
            if chrow_s1{m}(ch) == min(chrow_s1{m}(chshank_s1{m} == chshank_s1{m}(ch))) %top channel of its shank
                title(ax, "shank " + chshank_s1{m}(ch) + ", ch" + chanlist_s1{m}(ch), 'FontSize',7)
            else
                title(ax, "ch" + chanlist_s1{m}(ch), 'FontSize',7)
            end
            if chrow_s1{m}(ch) == max(chrow_s1{m}(chshank_s1{m} == chshank_s1{m}(ch))) %bottom channel of its shank
                xlabel(ax, 'ms')
            end
            if chshank_s1{m}(ch) == min(chshank_s1{m}) %left-most shank
                ylabel(ax, 'spikes/s')
            end
        end
        drawnow

        %which shanks? (all shanks with kept channels to start with)
        dlgtitle = 'S1 shank pick';
        promt = {['Which SHANKS of ' char(mice(m)) ' should I use? (ProbeMaps columns, e.g. 2 3)']};
        fieldsize = [1 60];
        definput = {num2str(unique(chshank_s1{m})')};
        opts.Resize = 'on';
        opts.WindowStyle = 'normal';
        shk = inputdlg(promt,dlgtitle,fieldsize,definput,opts);
        shk = str2num(shk{1}); %#ok<ST2NM>
        s1_shanks{m} = intersect(shk(:)', unique(chshank_s1{m})'); %only shanks that have kept channels
        s1_use{m} = ismember(chshank_s1{m}, s1_shanks{m});
        s1_pickfrom(m) = "by eye";
        s1_byeye(m) = true;
    end

    %are you happy with the picks? if yes, continue. If no, pick those animals again
    picks = strings(0,1);
    for m = find(v1ok)'
        picks(end+1) = mice(m) + ": shanks " + strjoin(string(s1_shanks{m}), " ") + " (" + sum(s1_use{m}) + " channels)"; %#ok<SAGROW>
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
            redo = redo(v1ok(redo)); %only animals in use
        case btn3
            redo = find(v1ok)';
        otherwise %dialog closed, just ask again
            redo = [];
    end
end

%save the shanks picked by eye, one file per animal, so a rerun or another StochRes script loads them and skips the pick
if any(s1_byeye)
    if isfolder(s1_shanks_dir) == false
        mkdir(s1_shanks_dir)
    end
    for m = find(s1_byeye)
        s1_shanks_pick = s1_shanks{m}; % [1 x shanks] ProbeMaps columns of the S1 probe
        s1_pick_shownfrom = mice(m) + " MUA, " + s1psth_n(m) + " " + statenames{1} + " " + grpnames{2} + " trials"; %what the pick was made on
        s1_pick_chanlist = chanlist_s1{m}; %kept S1 channels at the time (raw IDs)
        s1_pick_date = string(datetime('now','Format','yyyy-MM-dd HH:mm'));
        save(fullfile(s1_shanks_dir, mice(m) + "-S1shanks.mat"), 's1_shanks_pick','s1_pick_shownfrom','s1_pick_chanlist','s1_pick_date')
    end
    disp(['S1: shank picks saved in ' s1_shanks_dir])
end

if plotsave == 1
    if isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    for m = 1:nmice
        if isgraphics(s1figs(m))
            savefig(s1figs(m),[save_directory '\Figures_StochResMulti\MUALvsLWTTX_S1shankpick_' char(mice(m))],'compact')
        end
    end
end




%Now beginning the analysis section

%% Data Analysis: V1 and S1 spike-rate spectra (mean over the channels per animal, mean over the animals)

%each trial's multitaper spectrum (first psd_nw) of its 1 ms spike counts in win_ms was made in the loading, kept two
%ways: divided by its own random (Poisson) firing level (1 = no rhythm) and raw, as spike-rate power ((spikes/s)^2/Hz),
%for the V1 channel groups' channels and the S1 peak whisker shank's top s1w_ntop channels. Here: each channel's mean
%over its trials, the mean of those over each V1 channel group (and over the S1 channels) per animal x condition, and
%the mean over the animals per condition. Poisson-normalized: a trial without spikes has no spectrum (NaN) and is
%skipped, and so is a channel without spikes in any trial (in run_notes)
disp('MUA: V1 and S1 spike-rate spectra')
nf = numel(spec_f);
v1spec_an_poi = nan(nf,nmice,ncond,ngrp); % [freqs x animals x conditions x V1 channel groups] mean over the trials, then the group's channels
v1spec_an_raw = nan(nf,nmice,ncond,ngrp);
s1w_an_poi = nan(nf,nmice,ncond); % [freqs x animals x conditions] mean over the trials, then the S1 channels
s1w_an_raw = nan(nf,nmice,ncond);
for m = find(v1ok)'
    for con = 1:ncond
        %V1: each channel's mean over its trials, then the mean over each group's channels
        if isempty(v1spec_tr_raw{m}{con}) == false
            chpoi = reshape(mean(v1spec_tr_poi{m}{con},2,'omitnan'), nf, []); % [freqs x chanlist_v1 channels] NaN = no spikes in any trial
            chraw = reshape(mean(v1spec_tr_raw{m}{con},2), nf, []);
            for k = 1:ngrp
                if isempty(v1grp_chans{k,m})
                    continue %no score for this group (in run_notes)
                end
                [~,loc] = ismember(v1grp_chans{k,m}, chanlist_v1{m}); %the group's channels in chanlist_v1
                v1spec_an_poi(:,m,con,k) = mean(chpoi(:,loc),2,'omitnan');
                v1spec_an_raw(:,m,con,k) = mean(chraw(:,loc),2);
                nsil = sum(isnan(chpoi(1,loc)));
                if nsil > 0
                    run_notes(end+1) = mice(m) + " " + condis{con} + ": " + nsil + " of " + numel(loc) + " " + v1grp_labels(k) + ...
                        " group V1 channels without spikes in any trial, left out of the Poisson-normalized spectrum"; %#ok<SAGROW>
                end
            end
        end

        %S1 peak whisker shank: the same (empty = no trials of this condition, or no S1 peak whisker shank)
        if isempty(s1w_tr_raw{m}{con}) == false
            chpoi = mean(s1w_tr_poi{m}{con},2,'omitnan'); % [freqs x 1 x S1 channels]
            s1w_an_poi(:,m,con) = mean(chpoi,3,'omitnan');
            s1w_an_raw(:,m,con) = mean(mean(s1w_tr_raw{m}{con},2),3);
            nsil = sum(isnan(chpoi(1,1,:)));
            if nsil > 0
                run_notes(end+1) = mice(m) + " " + condis{con} + ": " + nsil + " of " + size(chpoi,3) + ...
                    " S1 peak whisker shank channels without spikes in any trial, left out of the Poisson-normalized spectrum"; %#ok<SAGROW>
            end
        end
    end
end

%the mean over the animals, per condition (an animal without trials of a condition, or without that group, is left out of that one)
v1spec_all_poi = reshape(mean(v1spec_an_poi,2,'omitnan'), nf, ncond, ngrp); % [freqs x conditions x V1 channel groups]
v1spec_all_raw = reshape(mean(v1spec_an_raw,2,'omitnan'), nf, ncond, ngrp);
v1spec_all_n = [reshape(sum(isnan(v1spec_an_poi(1,:,:,:)) == false, 2), 1, ncond, ngrp); ...
    reshape(sum(isnan(v1spec_an_raw(1,:,:,:)) == false, 2), 1, ncond, ngrp)]; % [2 x conditions x groups] animals in each mean, row 1 Poisson-normalized, row 2 raw
s1w_all_poi = reshape(mean(s1w_an_poi,2,'omitnan'), nf, ncond); %the same for S1, [freqs x conditions]
s1w_all_raw = reshape(mean(s1w_an_raw,2,'omitnan'), nf, ncond);
s1w_all_n = [reshape(sum(isnan(s1w_an_poi(1,:,:)) == false, 2), 1, ncond); ...
    reshape(sum(isnan(s1w_an_raw(1,:,:)) == false, 2), 1, ncond)];


%% Data Analysis: tests on the V1 spectra, every comparison (paired t-tests across animals)

%the animal is the unit: each animal's spectrum for a condition (its trials' spectra -> mean over the trials per
%channel -> mean over the group's channels, v1spec_an_*) is one value, paired A vs B within the animal (only animals
%with both conditions). For each comparison (B - A: LW - L, L_TTX - L, LW_TTX - LW, LW_TTX - L_TTX), V1 channel group
%and spectrum (Poisson-normalized, raw):
%  1) by frequency: paired t-test at every frequency of spec_f, Benjamini-Hochberg FDR (fdr_q) over all of them
%  2) hypothesis windows: each animal's mean over each test_bands window (mains, line_hz, left out), paired t-test,
%     no correction (pre-specified)
disp('Stats: paired t-tests across animals, every comparison')
spnames = ["Poisson-normalized","raw"]; %the two spectra (the figure panels)
ntb = size(test_bands,1);
fb_test = cell(1,ntb); %{test bands} places in spec_f, mains left out
for b = 1:ntb
    fb_test{b} = find(spec_f >= test_bands(b,1) & spec_f <= test_bands(b,2) & isline == false);
end
st_freq_t = nan(nf,npair,ngrp,2); % [freqs x comparisons x groups x spectra] t of B - A
st_freq_p = nan(nf,npair,ngrp,2);
st_freq_q = nan(nf,npair,ngrp,2); %BH-FDR adjusted p
st_freq_sig = false(nf,npair,ngrp,2); %q < fdr_q
st_freq_n = zeros(npair,ngrp,2); %animals with both conditions
st_band_t = nan(ntb,npair,ngrp,2); % [test bands x comparisons x groups x spectra] t of B - A
st_band_p = nan(ntb,npair,ngrp,2);
st_band_val = cell(npair,ngrp,2); %{comparisons x groups x spectra} [animals with both x test bands x 2] each animal's band mean, A then B
for pp = 1:npair
    for k = 1:ngrp
        for sp = 1:2
            %each animal's spectrum of the comparison's two conditions
            if sp == 1
                an = v1spec_an_poi(:,:,:,k); % [freqs x animals x conditions]
            else
                an = v1spec_an_raw(:,:,:,k);
            end
            A = an(:,:,pairs(pp,1))'; % [animals x freqs] condition A
            B = an(:,:,pairs(pp,2))'; % [animals x freqs] condition B
            both = isnan(A(:,1)) == false & isnan(B(:,1)) == false; %animals with both conditions
            st_freq_n(pp,k,sp) = sum(both);
            if sum(both) < 2
                run_notes(end+1) = pairnames{pp} + ", " + v1grp_labels(k) + " group, " + spnames(sp) + ": fewer than 2 animals with both conditions, not tested"; %#ok<SAGROW>
                continue
            end

            %1) by frequency: paired t-test on each animal's B - A, then Benjamini-Hochberg over the frequencies
            [~,p,~,st] = ttest(B(both,:) - A(both,:)); %one test per column (frequency)
            st_freq_t(:,pp,k,sp) = st.tstat';
            st_freq_p(:,pp,k,sp) = p';
            [ps,o] = sort(p);
            qs = ps .* nf ./ (1:nf); %p x tests / rank
            qs = min(fliplr(cummin(fliplr(qs))), 1); %never above a higher rank's q
            q = nan(1,nf);
            q(o) = qs;
            st_freq_q(:,pp,k,sp) = q';
            st_freq_sig(:,pp,k,sp) = q' < fdr_q;

            %2) hypothesis windows: each animal's band mean, then the paired t-test
            bv = nan(sum(both), ntb, 2);
            for b = 1:ntb
                bv(:,b,1) = mean(A(both,fb_test{b}),2);
                bv(:,b,2) = mean(B(both,fb_test{b}),2);
            end
            [~,p,~,st] = ttest(bv(:,:,2) - bv(:,:,1));
            st_band_t(:,pp,k,sp) = st.tstat';
            st_band_p(:,pp,k,sp) = p';
            st_band_val{pp,k,sp} = bv;
        end
    end
end

%the results as tables (for the report): the window tests, and the by-frequency test's significant ranges
nrow = npair*ngrp*2*ntb;
Pair = strings(nrow,1); Group = strings(nrow,1); Spectrum = strings(nrow,1); Band_Hz = strings(nrow,1);
n_animals = zeros(nrow,1); mean_A = nan(nrow,1); mean_B = nan(nrow,1); mean_diff = nan(nrow,1); t = nan(nrow,1); p = nan(nrow,1);
r = 0;
for pp = 1:npair
    for k = 1:ngrp
        for sp = 1:2
            for b = 1:ntb
                r = r + 1;
                Pair(r) = pairnames{pp};
                Group(r) = v1grp_labels(k);
                Spectrum(r) = spnames(sp);
                Band_Hz(r) = test_bands(b,1) + "-" + test_bands(b,2);
                n_animals(r) = st_freq_n(pp,k,sp);
                if isempty(st_band_val{pp,k,sp}) == false
                    mean_A(r) = mean(st_band_val{pp,k,sp}(:,b,1));
                    mean_B(r) = mean(st_band_val{pp,k,sp}(:,b,2));
                    mean_diff(r) = mean_B(r) - mean_A(r);
                end
                t(r) = st_band_t(b,pp,k,sp);
                p(r) = st_band_p(b,pp,k,sp);
            end
        end
    end
end
stats_bands = table(Pair, Group, Spectrum, Band_Hz, n_animals, mean_A, mean_B, mean_diff, t, p); %Pair = the comparison, "B vs A"
nrow = npair*ngrp*2;
Pair = strings(nrow,1); Group = strings(nrow,1); Spectrum = strings(nrow,1);
n_animals = zeros(nrow,1); n_sig_freqs = zeros(nrow,1); sig_Hz = strings(nrow,1);
r = 0;
for pp = 1:npair
    for k = 1:ngrp
        for sp = 1:2
            r = r + 1;
            Pair(r) = pairnames{pp};
            Group(r) = v1grp_labels(k);
            Spectrum(r) = spnames(sp);
            n_animals(r) = st_freq_n(pp,k,sp);
            s = st_freq_sig(:,pp,k,sp);
            n_sig_freqs(r) = sum(s);
            d = diff([0; s; 0]); %runs of significant frequencies
            ron = find(d == 1);
            roff = find(d == -1) - 1;
            sig_Hz(r) = "none";
            if isempty(ron) == false
                sig_Hz(r) = strjoin(compose("%.1f-%.1f", spec_f(ron), spec_f(roff)), ", ");
            end
        end
    end
end
stats_freq = table(Pair, Group, Spectrum, n_animals, n_sig_freqs, sig_Hz);
clear Pair Group Spectrum Band_Hz n_animals mean_A mean_B mean_diff t p n_sig_freqs sig_Hz


%% Data Visualization: V1 and S1 spike-rate spectra, animal mean per condition (one figure per V1 channel group)

%one row per comparison (LW vs L, L_TTX vs L, LW_TTX vs LW, LW_TTX vs L_TTX), one line per condition of it: the mean
%over the animals (each animal = its mean over its trials, then its channels), the V1 channel group solid, the S1 peak
%whisker shank dashed (the same in every figure). Left Poisson-normalized (1 = random firing), right raw spike-rate
%power. The first group (v1grp_labels(1)) is the main one, the others secondary
if plot_spectra == 1
    ylabs = ["power / its Poisson level (1 = random firing)", "spike-rate power ((spikes/s)^2/Hz)"];
    s1specs = {s1w_all_poi, s1w_all_raw};
    for k = 1:ngrp
        nchk = v1grp_nch(v1grp_nch(:,k) > 0, k); %channels of the animals that have this group
        chtxt = "no animals";
        if isempty(nchk) == false
            chtxt = min(nchk) + " to " + max(nchk) + " channels per animal";
        end
        grptxt = "main group";
        if k > 1
            grptxt = "secondary group";
        end
        specfig = figure();
        set(specfig, 'Position', get(0, 'Screensize'));
        tl = tiledlayout(npair,2,'TileSpacing','compact');
        title(tl, ["Spike-rate spectra, " + win_ms(1) + " to " + win_ms(2) + " ms post stimulus (NW " + psd_nw(1) + ...
            "), mean over each animal's trials, then its channels, then the animals; one comparison per row"; ...
            "V1 channels by " + v1grp_labels(k) + " ShankRank (" + grptxt + ": peak shank +/- " + v1grp_shankpm + ", top " + ...
            v1grp_maxdepth + " each, " + chtxt + "; solid), S1 peak " + s1w_label + " shank top " + s1w_ntop + " channels (dashed)"])
        specs = {v1spec_all_poi(:,:,k), v1spec_all_raw(:,:,k)};
        for pp = 1:npair
            for i = 1:2
                ax = nexttile(tl);
                hold(ax,'on')
                for con = pairs(pp,:) %the comparison's two conditions, A then B
                    plot(ax, spec_f, specs{i}(:,con), '-', 'Color',condcol(con,:), 'LineWidth',1.5, ...
                        'DisplayName',"V1 " + condis{con} + " (" + v1spec_all_n(i,con,k) + " animals)")
                    plot(ax, spec_f, s1specs{i}(:,con), '--', 'Color',condcol(con,:), 'LineWidth',1.5, ...
                        'DisplayName',"S1 " + condis{con} + " (" + s1w_all_n(i,con) + " animals)")
                end
                if i == 1
                    yline(ax, 1, ':k', 'HandleVisibility','off') %random firing
                end

                %the V1 test of this comparison: test windows shaded (their p in the title), FDR-significant frequencies as a bar on top
                yl = ylim(ax);
                yl(2) = yl(2) + 0.06*diff(yl); %room for the bar
                ylim(ax, yl)
                for b = 1:ntb
                    hp = patch(ax, test_bands(b,[1 2 2 1]), yl([1 1 2 2]), [0.5 0.5 0.5], 'FaceAlpha',0.12, 'EdgeColor','none', 'HandleVisibility','off');
                    uistack(hp,'bottom')
                end
                ybar = nan(nf,1);
                ybar(st_freq_sig(:,pp,k,i)) = yl(2) - 0.5*0.05*diff(yl); %NaN = not significant, no line
                plot(ax, spec_f, ybar, '.-', 'Color',condcol(pairs(pp,2),:), 'LineWidth',4, 'MarkerSize',12, 'HandleVisibility','off') %marker: a lone significant frequency shows too
                bandtxt = strings(1,ntb);
                for b = 1:ntb
                    bandtxt(b) = test_bands(b,1) + "-" + test_bands(b,2) + " Hz p = " + sprintf('%.3g', st_band_p(b,pp,k,i));
                end
                title(ax, string(pairnames{pp}) + ", " + spnames(i) + " (n = " + st_freq_n(pp,k,i) + " animals): bar = q < " + fdr_q + ...
                    " (BH-FDR), shaded: " + strjoin(bandtxt, ", "), 'FontSize',8, 'FontWeight','normal', 'Interpreter','none')
                hold(ax,'off')
                xlim(ax, psd_hz)
                if pp == npair
                    xlabel(ax, 'Hz')
                end
                ylabel(ax, ylabs(i), 'FontSize',7)
                legend(ax, 'Location','northeast', 'Interpreter','none', 'FontSize',7)
            end
        end
        drawnow
        if plotsave == 1
            if isfolder([save_directory '\Figures_StochResMulti']) == false
                mkdir([save_directory '\Figures_StochResMulti'])
            end
            savefig(specfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_V1spectra_' char(v1grp_labels(k))], 'compact')
        end
    end
end


%% Data Visualization: V1 and S1 spike-rate spectra per animal, main V1 channel group (slider over animals)

%the same two panels as the animal-mean figure, one animal at a time: each condition's mean over its trials, then its
%channels, the main V1 channel group (v1grp_labels(1)) solid, the S1 peak whisker shank dashed. Slider or left / right arrow keys
if plot_spectra == 1
    anfig = figure();
    set(anfig, 'Position', get(0, 'Screensize'));
    pm = find(v1ok)';
    ylabs = ["power / its Poisson level (1 = random firing)", "spike-rate power ((spikes/s)^2/Hz)"];
    for j = 1:numel(pm)
        m = pm(j);
        pan = uipanel(anfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',j, 'Visible', j == 1);
        tl = tiledlayout(pan, 1, 2, 'TileSpacing','compact');
        title(tl, [mice(m) + ": spike-rate spectra, " + win_ms(1) + " to " + win_ms(2) + " ms post stimulus, mean over trials, then channels"; ...
            "V1 " + v1grp_labels(1) + " group (peak shank " + v1grp_shank(m,1) + ", " + v1grp_nch(m,1) + " channels; solid), S1 peak " + ...
            s1w_label + " shank " + s1w_shank(m) + " top " + numel(s1w_idx{m}) + " channels (dashed)"], 'Interpreter','none')
        specs = {v1spec_an_poi(:,m,:,1), v1spec_an_raw(:,m,:,1)};
        s1specs = {s1w_an_poi(:,m,:), s1w_an_raw(:,m,:)};
        for i = 1:2
            ax = nexttile(tl);
            hold(ax,'on')
            for con = plotcond %every condition, L, LW, L_TTX, LW_TTX
                plot(ax, spec_f, specs{i}(:,1,con), '-', 'Color',condcol(con,:), 'LineWidth',1.5, ...
                    'DisplayName',"V1 " + condis{con} + " (" + inv_after(m,con) + " trials)")
                plot(ax, spec_f, s1specs{i}(:,1,con), '--', 'Color',condcol(con,:), 'LineWidth',1.5, ...
                    'DisplayName',"S1 " + condis{con})
            end
            if i == 1
                yline(ax, 1, ':k', 'HandleVisibility','off') %random firing
            end
            hold(ax,'off')
            xlim(ax, psd_hz)
            xlabel(ax, 'Hz')
            ylabel(ax, ylabs(i))
            legend(ax, 'Location','northeast', 'Interpreter','none')
        end
    end
    add_panelslider(anfig, numel(pm), 'animal')
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(anfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_V1spectra_peranimal'], 'compact')
    end
end


%% Data Analysis: trial-to-trial correlation of the V1 spike rate, within each channel (trials as they are)

%every kept V1 channel on its own, and only trials of the same file together (a condition can have more than one file,
%e.g. the _2 blocks): each trial's spike rate (1 ms counts, Gaussian smooth_ms) in align_ms, Pearson r with every other
%trial of its file, in Fisher z (r kept within +/-0.9999 so atanh stays finite). A trial's value = its mean z with the
%other trials of its file: every trial of a file has the same number of partners, so the mean of these over the file's
%trials is the mean over all its trial pairs (as tcz in NNx_LFPCorrelation_LvsLW.m). The animal's value = the plain mean
%of its files' values (each file counts once). The trials are not shifted (that's the alignment, next) and the mean
%rate (PSTH) is not taken out, so this measures how alike / time-locked the trials are.
%A trial without spikes in align_ms has a flat rate, so its r is undefined (NaN): it gets no value and its partners skip
%it (counted in tcz_nsil). A file with fewer than 2 trials that have spikes gets no value, and is left out of the mean
disp('TrialCorr: correlating trials with each other within each file, every kept V1 channel')
tic
tcz = cell(1,nmice); %{animals}{conditions} [trials x chanlist_v1all channels] single, each trial's mean z with the other trials of its file
tcz_file = cell(1,nmice); %{animals}{conditions} [files x chanlist_v1all channels] mean over each file's trials (= over its trial pairs), Fisher z
tcz_mean = cell(1,nmice); %{animals} [chanlist_v1all channels x conditions] mean of the files' values, Fisher z
tcz_sem = cell(1,nmice); %{animals} [chanlist_v1all channels x conditions] SEM over all the trials' values (every file)
tcz_nfile = cell(1,nmice); %{animals} [chanlist_v1all channels x conditions] files with a value (in tcz_mean)
tcz_nsil = cell(1,nmice); %{animals} [chanlist_v1all channels x conditions] trials without spikes in align_ms (no value)
for m = find(v1ok)'
    nch = numel(chanlist_v1all{m});
    tcz{m} = cell(1,ncond);
    tcz_file{m} = cell(1,ncond);
    tcz_mean{m} = nan(nch,ncond);
    tcz_sem{m} = nan(nch,ncond);
    tcz_nfile{m} = zeros(nch,ncond);
    tcz_nsil{m} = zeros(nch,ncond);
    for con = 1:ncond
        ntr = size(v1all_cnt{m}{con},1);
        tcz{m}{con} = nan(ntr, nch, 'single');
        if ntr == 0
            continue %no trials of this condition
        end
        trfile = trinfo{m}{con}(:,1); %file of each trial, same order as v1all_cnt
        files = unique(trfile)';
        tcz_file{m}{con} = nan(numel(files), nch);

        %the trials without spikes in align_ms, per channel
        tcz_nsil{m}(:,con) = reshape(sum(sum(v1all_cnt{m}{con}(:, maxlag + (1:nb_al), :), 2) == 0, 1), nch, 1);

        for f = 1:numel(files)
            intr = find(trfile == files(f)); %this file's trials
            nf_tr = numel(intr);
            if nf_tr < 2
                run_notes(end+1) = mice(m) + " " + condis{con} + ", file " + files(f) + ": " + nf_tr + " trial, no trial-to-trial correlation"; %#ok<SAGROW>
                continue
            end
            for ch = 1:nch
                %smooth the whole loaded stretch (align_ms + the shifts), so the window has no smoothing edge, then correlate
                rate = smoothdata(double(v1all_cnt{m}{con}(intr,:,ch)), 2, 'gaussian', smooth_ms) * 1000; % [file's trials x albx bins] spikes/s
                C = corr(rate(:, maxlag + (1:nb_al))'); % [trials x trials] r of every pair of the file's trials in align_ms
                C(C > 0.9999) = 0.9999; %not min/max: those turn a silent trial's NaN into +/-0.9999
                C(C < -0.9999) = -0.9999;
                Z = atanh(C);
                Z(1:nf_tr+1:end) = NaN; %no trial with itself
                tcz{m}{con}(intr,ch) = mean(Z,2,'omitnan'); %each trial's mean z with the other trials of its file
            end
            tcz_file{m}{con}(f,:) = mean(tcz{m}{con}(intr,:),1,'omitnan'); %NaN = fewer than 2 trials with spikes
        end

        %the animal: plain mean of its files, SEM over all the trials' values
        tcz_mean{m}(:,con) = mean(tcz_file{m}{con},1,'omitnan')';
        tcz_nfile{m}(:,con) = sum(isnan(tcz_file{m}{con}) == false, 1)';
        nok = sum(isnan(tcz{m}{con}) == false, 1); % [1 x channels] trials with a value
        tcz_sem{m}(:,con) = (std(tcz{m}{con},0,1,'omitnan') ./ sqrt(nok))';
        nnone = sum(tcz_nfile{m}(:,con) == 0);
        if nnone > 0
            run_notes(end+1) = mice(m) + " " + condis{con} + ": " + nnone + " of " + nch + ...
                " V1 channels without a file that has 2+ trials with spikes in align_ms, no trial-to-trial correlation"; %#ok<SAGROW>
        end
        if any(tcz_nsil{m}(:,con) > 0)
            run_notes(end+1) = mice(m) + " " + condis{con} + ": " + sum(tcz_nsil{m}(:,con) > 0) + " of " + nch + ...
                " V1 channels have trials without spikes in align_ms (up to " + max(tcz_nsil{m}(:,con)) + ...
                " of " + ntr + "), left out of the trial-to-trial correlation"; %#ok<SAGROW>
        end
    end
end
clear rate C Z
elapsed_time = toc;
fprintf('TrialCorr execution time: %.2f seconds\n', elapsed_time);


%% Data Visualization: trial-to-trial correlation per V1 channel, every condition (probe layout, slider over animals)

%one panel per animal, every kept V1 channel in its place on the probe (removed channels and empty sites blank). Each
%channel: one bar per condition (L, LW, L_TTX, LW_TTX of each set, in the condition colors), the mean of its files' mean
%Fisher z +/- SEM over all the trials, the same y range on every channel of the animal; the tile title counts the
%trials without spikes (left out) when there are any. Slider or left / right arrow keys
if plot_trialcorr == 1
    tcfig = figure();
    set(tcfig, 'Position', get(0, 'Screensize'));
    pm = find(v1ok)';
    % plotcond = reshape(pairs', 1, []); %replaced: a condition is in 2 comparisons here, plotcond (every condition once) is made in the conditions section
    for j = 1:numel(pm)
        m = pm(j);
        pan = uipanel(tcfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',j, 'Visible', j == 1);
        nrow = size(pmaps_v1{m},1);
        nshank = size(pmaps_v1{m},2);
        tl = tiledlayout(pan, nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
        nfl = zeros(1,numel(plotcond)); %files of each shown condition
        for i = 1:numel(plotcond)
            nfl(i) = numel(tcz_file{m}{plotcond(i)}(:,1));
        end
        trtxt = strjoin(string(condis(plotcond)) + " " + inv_after(m,plotcond) + " trials in " + nfl + " file(s)", ", ");
        title(tl, [mice(m) + ": trial-to-trial correlation of the spike rate within each V1 channel and file, " + align_ms(1) + " to " + ...
            align_ms(2) + " ms post stimulus (smoothed " + smooth_ms + " ms), trials not aligned"; ...
            "bars: mean over the files of each file's mean Fisher z (each trial's mean z with the other trials of its file) +/- SEM over all the trials"; ...
            trtxt + "; (n silent) = trials without spikes, left out"], 'Interpreter','none')
        mu = tcz_mean{m}(:,plotcond);
        se = tcz_sem{m}(:,plotcond);
        ylo = min([0; mu(:) - se(:)]);
        yhi = max([0.01; mu(:) + se(:)]);
        for ch = 1:numel(chanlist_v1all{m})
            ax = nexttile(tl, (chrow_v1{m}(ch) - 1)*nshank + chshank_v1{m}(ch)); %this channel's place on the probe
            hold(ax,'on')
            b = bar(ax, 1:numel(plotcond), mu(ch,:), 'FaceColor','flat', 'EdgeColor','none');
            b.CData = condcol(plotcond,:);
            errorbar(ax, 1:numel(plotcond), mu(ch,:), se(ch,:), 'k', 'LineStyle','none', 'CapSize',2)
            hold(ax,'off')
            ylim(ax, [ylo yhi])
            xlim(ax, [0.4 numel(plotcond)+0.6])
            set(ax, 'FontSize',6, 'XTick',1:numel(plotcond), 'XTickLabel',[])
            ttl = "ch" + chanlist_v1all{m}(ch);
            if chrow_v1{m}(ch) == min(chrow_v1{m}(chshank_v1{m} == chshank_v1{m}(ch))) %top channel of its shank
                ttl = "shank " + chshank_v1{m}(ch) + ", " + ttl;
            end
            nsil = tcz_nsil{m}(ch,plotcond);
            if any(nsil > 0)
                ttl = ttl + " (" + strjoin(string(nsil), "/") + " silent)"; %per condition, in bar order
            end
            title(ax, ttl, 'FontSize',7)
            if chrow_v1{m}(ch) == max(chrow_v1{m}(chshank_v1{m} == chshank_v1{m}(ch))) %bottom channel of its shank
                set(ax, 'XTickLabel',condis(plotcond), 'TickLabelInterpreter','none')
            end
            if chshank_v1{m}(ch) == min(chshank_v1{m}) %left-most shank
                ylabel(ax, 'Fisher z')
            end
        end
    end
    add_panelslider(tcfig, numel(pm), 'animal')
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(tcfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_trialcorr_peranimal'], 'compact')
    end
end


%% Data Analysis: trial-to-trial correlation over the V1 channel groups (mean over the channels per animal, mean over the animals)

%the same steps as the spectra: each channel's value per animal x condition (tcz_mean: within each file, then the mean
%of the files), the mean over each V1 channel group's channels (ShankRank, v1grp_labels(1) = the main group), then the
%mean over the animals per condition. A channel without a value (no file with 2+ trials that have spikes) is left out
%of its group's mean, and counted in tcz_an_nch
tcz_an = nan(nmice,ncond,ngrp); % [animals x conditions x V1 channel groups] mean over the group's channels, Fisher z
tcz_an_nch = zeros(nmice,ncond,ngrp); %channels with a value in each of those means
for m = find(v1ok)'
    for k = 1:ngrp
        if isempty(v1grp_chans{k,m})
            continue %no score for this group (in run_notes)
        end
        [~,loc] = ismember(v1grp_chans{k,m}, chanlist_v1all{m}); %the group's channels in chanlist_v1all
        tcz_an(m,:,k) = mean(tcz_mean{m}(loc,:),1,'omitnan');
        tcz_an_nch(m,:,k) = sum(isnan(tcz_mean{m}(loc,:)) == false, 1);
    end
end
tcz_an(tcz_an_nch == 0) = NaN; %no channel with a value = no animal value
tcz_all = reshape(mean(tcz_an,1,'omitnan'), ncond, ngrp); % [conditions x groups] mean over the animals
tcz_all_sem = reshape(std(tcz_an,0,1,'omitnan') ./ sqrt(sum(isnan(tcz_an) == false, 1)), ncond, ngrp); %SEM over the animals
tcz_all_n = reshape(sum(isnan(tcz_an) == false, 1), ncond, ngrp); %animals in each mean

%each comparison: paired t-test across animals of the group means (the animal is the unit, only animals with both conditions)
st_tc_t = nan(npair,ngrp); % [comparisons x groups] t of B - A
st_tc_p = nan(npair,ngrp);
st_tc_n = zeros(npair,ngrp); %animals with both conditions
st_tc_diff = nan(npair,ngrp); %mean B - A over those animals, Fisher z
for pp = 1:npair
    for k = 1:ngrp
        d = tcz_an(:,pairs(pp,2),k) - tcz_an(:,pairs(pp,1),k); % [animals x 1] B - A, NaN = not both
        d = d(isnan(d) == false);
        st_tc_n(pp,k) = numel(d);
        st_tc_diff(pp,k) = mean(d);
        if numel(d) < 2
            run_notes(end+1) = pairnames{pp} + ", " + v1grp_labels(k) + " group trial correlation: fewer than 2 animals with both conditions, not tested"; %#ok<SAGROW>
            continue
        end
        [~,st_tc_p(pp,k),~,st] = ttest(d);
        st_tc_t(pp,k) = st.tstat;
    end
end


%% Data Visualization: trial-to-trial correlation over the V1 channel groups, every comparison across animals

%one tile per V1 channel group (the first = the main one): for each comparison (LW vs L, L_TTX vs L, LW_TTX vs LW,
%LW_TTX vs L_TTX, side by side on one axis), a bar per condition = the mean over the animals +/- SEM over the animals,
%each animal's A and B joined by a line (its mean over the group's channels): grey, or its own color with plot_ancolor
%(the same color in every tile, legend of the animals)
if plot_trialcorr == 1
    ancol = hsv2rgb([((0:nmice-1)' + 0.5)/nmice, ones(nmice,1), 0.8*ones(nmice,1)]); %one color per animal: nmice evenly spaced hues, half a step off pure red (LW)
    hlan = gobjects(nmice,1); %the animals' lines, for the legend
    tcgfig = figure();
    set(tcgfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(1, ngrp, 'TileSpacing','compact');
    title(tl, ["Trial-to-trial correlation of the spike rate, " + align_ms(1) + " to " + align_ms(2) + " ms post stimulus (smoothed " + ...
        smooth_ms + " ms), trials not aligned, within each file"; ...
        "each animal = mean over the V1 channel group's channels (peak shank +/- " + v1grp_shankpm + ", top " + v1grp_maxdepth + ...
        " each) of each channel's mean over its files; bars = mean over the animals +/- SEM, line = one animal"], 'Interpreter','none')
    for k = 1:ngrp
        grptxt = "main group";
        if k > 1
            grptxt = "secondary group";
        end
        ax = nexttile(tl);
        hold(ax,'on')
        xt = [];
        xl = {};
        dtxt = strings(npair,1);
        for pp = 1:npair
            xs = 3*(pp-1) + [1 2]; %A and B of this comparison
            for i = 1:2
                con = pairs(pp,i);
                bar(ax, xs(i), tcz_all(con,k), 0.7, 'FaceColor',condcol(con,:), 'EdgeColor','none', 'FaceAlpha',0.6)
                errorbar(ax, xs(i), tcz_all(con,k), tcz_all_sem(con,k), 'k', 'LineStyle','none', 'CapSize',6)
            end
            if plot_ancolor == 1
                %each animal's line in its own color
                for ia = 1:nmice
                    hlan(ia) = plot(ax, xs, tcz_an(ia,pairs(pp,:),k), '-o', 'Color',ancol(ia,:), 'MarkerSize',4, 'MarkerFaceColor',ancol(ia,:));
                end
            else
                plot(ax, xs, tcz_an(:,pairs(pp,:),k)', '-o', 'Color',[0.5 0.5 0.5], 'MarkerSize',4, 'MarkerFaceColor',[0.5 0.5 0.5])
            end
            dtxt(pp) = string(pairdiff{pp}) + " = " + sprintf('%.3f', st_tc_diff(pp,k)) + " z, paired t-test n = " + st_tc_n(pp,k) + ...
                ", t = " + sprintf('%.2f', st_tc_t(pp,k)) + ", p = " + sprintf('%.3g', st_tc_p(pp,k));
            xt = [xt xs]; %#ok<AGROW>
            xl = [xl condis(pairs(pp,:))]; %#ok<AGROW>
        end
        yline(ax, 0, 'k')
        hold(ax,'off')
        set(ax, 'XTick',xt, 'XTickLabel',xl, 'TickLabelInterpreter','none')
        xlim(ax, [0 3*npair])
        ylabel(ax, 'Fisher z')
        title(ax, [v1grp_labels(k) + " ShankRank channels (" + grptxt + "), paired t-tests across animals"; dtxt], 'FontSize',8, 'FontWeight','normal', 'Interpreter','none')
        if plot_ancolor == 1
            legend(ax, hlan, mice, 'Location','eastoutside', 'Interpreter','none', 'FontSize',7)
        end
    end
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(tcgfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_trialcorr_groups'], 'compact')
    end
end


%% Data Analysis: trial correlation, every comparison at equal spike count (mixed model, every trial)

%a 2nd test next to the paired t-test of the group means: reliability goes up with firing on its own, so here every
%trial is kept and its spike count is a covariate. For each comparison and V1 channel group, one row per trial of every
%animal that has the group:
%   z        = the trial's reliability: its mean z with the other trials of its file (tcz), mean over the group's
%              channels (channels where it has no value skipped)
%   logcount = log of its spike count in align_ms, summed over the group's channels
%   cond     = 0 for A, 1 for B; animal = random intercept
%model: z ~ cond + logcount + (1|animal). The cond coefficient = B - A at equal spike count (Fisher z). It assumes the
%count-reliability relation is roughly linear (in log count) over the range there is: the figure shows every trial to
%check that. A trial without spikes in align_ms on the group channels is left out (counted in st_lme_nsil)
disp('TrialCorr: mixed model, every comparison at equal spike count')
lme_tc = cell(npair,ngrp); %{comparisons x groups} the fitted models (LinearMixedModel)
lme_tbl = cell(npair,ngrp); %{comparisons x groups} the trial tables they were fit on
st_lme_b = nan(npair,ngrp); % [comparisons x groups] cond coefficient, B - A at equal spike count, Fisher z
st_lme_se = nan(npair,ngrp);
st_lme_t = nan(npair,ngrp);
st_lme_df = nan(npair,ngrp);
st_lme_p = nan(npair,ngrp);
st_lme_ci = nan(npair,ngrp,2); %95% CI of the cond coefficient
st_lme_slope = nan(npair,ngrp); %logcount slope, Fisher z per log spike count
st_lme_ntr = zeros(npair,ngrp); %trials in the model
st_lme_nan = zeros(npair,ngrp); %animals in the model
st_lme_nsil = zeros(npair,ngrp); %trials left out, silent on every group channel
for pp = 1:npair
    for k = 1:ngrp
        %one row per trial: its reliability and spike count over the group's channels, condition, animal
        zc = [];
        lc = [];
        cc = [];
        ac = strings(0,1);
        for m = find(v1ok)'
            if isempty(v1grp_chans{k,m})
                continue %no score for this group (in run_notes)
            end
            [~,loc] = ismember(v1grp_chans{k,m}, chanlist_v1all{m}); %the group's channels in chanlist_v1all
            for i = 1:2
                con = pairs(pp,i);
                if isempty(v1all_cnt{m}{con})
                    continue %no trials of this condition
                end
                z = mean(double(tcz{m}{con}(:,loc)),2,'omitnan'); % [trials x 1] mean over the group's channels
                cnt = sum(sum(double(v1all_cnt{m}{con}(:, maxlag + (1:nb_al), loc)),2),3); % [trials x 1] spikes in align_ms, group's channels
                % ok = isnan(z) == false; %replaced: the smoothing pulls in spikes from just outside align_ms, so a
                %trial with 0 spikes inside can still have a value, and log(0) = -Inf breaks fitlme
                ok = isnan(z) == false & cnt > 0;
                st_lme_nsil(pp,k) = st_lme_nsil(pp,k) + sum(ok == false);
                zc = [zc; z(ok)]; %#ok<AGROW>
                lc = [lc; log(cnt(ok))]; %#ok<AGROW>
                cc = [cc; (i - 1)*ones(sum(ok),1)]; %#ok<AGROW> 0 = A, 1 = B
                ac = [ac; repmat(mice(m), sum(ok), 1)]; %#ok<AGROW>
            end
        end
        tbl = table(zc, cc, lc, categorical(ac), 'VariableNames', {'z','cond','logcount','animal'});
        lme_tbl{pp,k} = tbl;
        st_lme_ntr(pp,k) = height(tbl);
        st_lme_nan(pp,k) = numel(unique(tbl.animal));
        if st_lme_nan(pp,k) < 2 || numel(unique(tbl.cond)) < 2
            run_notes(end+1) = pairnames{pp} + ", " + v1grp_labels(k) + " group trial correlation: fewer than 2 animals or one condition only, no mixed model"; %#ok<SAGROW>
            continue
        end

        %the mixed model, and the condition coefficient
        lme = fitlme(tbl, 'z ~ cond + logcount + (1|animal)');
        lme_tc{pp,k} = lme;
        cf = lme.Coefficients;
        ic = find(strcmp(cf.Name, 'cond'));
        st_lme_b(pp,k) = cf.Estimate(ic);
        st_lme_se(pp,k) = cf.SE(ic);
        st_lme_t(pp,k) = cf.tStat(ic);
        st_lme_df(pp,k) = cf.DF(ic);
        st_lme_p(pp,k) = cf.pValue(ic);
        st_lme_ci(pp,k,:) = [cf.Lower(ic) cf.Upper(ic)];
        st_lme_slope(pp,k) = cf.Estimate(strcmp(cf.Name, 'logcount'));
    end
end
clear zc lc cc ac tbl lme cf


%% Data Visualization: trial correlation vs spike count, the mixed model (every trial)

%one row per comparison, one column per V1 channel group (the first = the main one): every trial as a dot, its
%reliability vs its log spike count, in the condition colors; the lines = the model's fit for A and B (parallel, the gap
%= the cond coefficient) at the average animal (random intercepts left out). Does a straight line fit the dots?
if plot_trialcorr == 1
    lmefig = figure();
    set(lmefig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(npair, ngrp, 'TileSpacing','compact');
    title(tl, ["Trial-to-trial correlation vs spike count, every trial, " + align_ms(1) + " to " + align_ms(2) + ...
        " ms post stimulus: mixed model z ~ condition + log spike count + (1 | animal), one comparison per row"; ...
        "dot = one trial (its mean z with the other trials of its file, mean over the group's channels), lines = the model at the average animal"], ...
        'Interpreter','none')
    for pp = 1:npair
        for k = 1:ngrp
            grptxt = "main group";
            if k > 1
                grptxt = "secondary group";
            end
            ax = nexttile(tl);
            hold(ax,'on')
            tbl = lme_tbl{pp,k};
            for i = 1:2
                con = pairs(pp,i);
                in = tbl.cond == i - 1;
                scatter(ax, tbl.logcount(in), tbl.z(in), 8, condcol(con,:), 'filled', 'MarkerFaceAlpha',0.3, ...
                    'DisplayName', condis{con} + " (" + sum(in) + " trials)")
            end
            if isempty(lme_tc{pp,k}) == false
                fe = fixedEffects(lme_tc{pp,k}); %[intercept; cond; logcount], in the formula order
                xr = [min(tbl.logcount) max(tbl.logcount)];
                for i = 1:2
                    con = pairs(pp,i);
                    plot(ax, xr, fe(1) + fe(2)*(i - 1) + fe(3)*xr, '-', 'Color',condcol(con,:), 'LineWidth',2, ...
                        'DisplayName', condis{con} + " fit")
                end
            end
            yline(ax, 0, ':k', 'HandleVisibility','off')
            hold(ax,'off')
            if pp == npair
                xlabel(ax, 'log spike count in the window, group channels summed')
            end
            ylabel(ax, 'Fisher z')
            legend(ax, 'Location','northwest', 'Interpreter','none', 'FontSize',7)
            title(ax, [v1grp_labels(k) + " ShankRank channels (" + grptxt + "), " + pairnames{pp} + ": " + pairdiff{pp} + ...
                " at equal spike count = " + sprintf('%.3f', st_lme_b(pp,k)) + " z (95% CI " + sprintf('%.3f', st_lme_ci(pp,k,1)) + ...
                " to " + sprintf('%.3f', st_lme_ci(pp,k,2)) + ")"; "t(" + st_lme_df(pp,k) + ") = " + sprintf('%.2f', st_lme_t(pp,k)) + ...
                ", p = " + sprintf('%.3g', st_lme_p(pp,k)) + ", " + st_lme_ntr(pp,k) + " trials, " + st_lme_nan(pp,k) + ...
                " animals; log count slope = " + sprintf('%.3f', st_lme_slope(pp,k))], 'FontSize',8, 'FontWeight','normal', 'Interpreter','none')
        end
    end
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(lmefig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_trialcorr_mixedmodel'], 'compact')
    end
end


%% Data Analysis: trial correlation, every comparison at matched spike count (spike thinning)

%reliability rises with firing on its own, and a trial's reliability depends on its partner trials' firing too (so a
%per-trial count covariate can't take it out). Here the higher-firing condition is thinned: each of its spikes is kept
%with probability p = the other condition's mean count / its own (per animal x V1 group channel x comparison, mean spike
%count in align_ms over all the condition's trials, every file). Its whole rate, every trial and its partners, drops to
%the other's, the time course stays: what's left of B - A is time-locking, not rate. Thinning is random, so n_thin
%draws, each the same steps as the trial correlation (smooth, correlate within each file, each trial's mean z with its
%file's other trials, mean over the file's trials, mean of the files), then the mean over the draws. Only the V1 channel
%groups' channels (chanlist_v1). Then as before: mean over each group's channels, over the animals, paired t-test.
%A condition is in 2 comparisons (e.g. L in LW vs L and L_TTX vs L) and is thinned to a different partner in each, so
%everything here is kept per comparison: A and B of each (the L vs LW script keeps it per condition)
disp('TrialCorr: spike-count matched by thinning, this one takes a bit (every comparison)')
tic
rng(1) %the same thinning draws every run
tczm_mean = cell(1,nmice); %{animals} [chanlist_v1 channels x A/B x comparisons] mean over the draws of the mean of the files, Fisher z
p_thin = cell(1,nmice); %{animals} [chanlist_v1 channels x A/B x comparisons] keep probability of each spike (1 = not thinned)
tczm_count = cell(1,nmice); %{animals} [chanlist_v1 channels x A/B x comparisons] mean spike count per trial in align_ms after the thinning (mean over draws)
tczm_nsil = cell(1,nmice); %{animals} [chanlist_v1 channels x A/B x comparisons] trials without spikes after the thinning (mean over draws)
for m = find(v1ok)'
    nch = numel(chanlist_v1{m});
    tczm_mean{m} = nan(nch,2,npair);
    p_thin{m} = ones(nch,2,npair);
    tczm_count{m} = nan(nch,2,npair);
    tczm_nsil{m} = nan(nch,2,npair);
    for pp = 1:npair
        cs = pairs(pp,:); %A and B
        if isempty(v1all_cnt{m}{cs(1)}) || isempty(v1all_cnt{m}{cs(2)})
            continue %one of the two has no trials: nothing to match
        end
        for j = 1:nch
            ci = v1grp_idx{m}(j); %this channel in v1all_cnt (chanlist_v1all)

            %each condition's mean spike count per trial in align_ms, and the keep probability of the higher one
            mc = zeros(1,2);
            for i = 1:2
                mc(i) = mean(sum(double(v1all_cnt{m}{cs(i)}(:, maxlag + (1:nb_al), ci)),2));
            end
            if min(mc) == 0
                continue %a condition without spikes on this channel: nothing to match to
            end
            p_thin{m}(j,:,pp) = min(mc) ./ mc; %1 for the lower one

            for i = 1:2
                con = cs(i);
                X0 = double(v1all_cnt{m}{con}(:,:,ci)); % [trials x albx bins] 1 ms counts
                ntr = size(X0,1);
                trfile = trinfo{m}{con}(:,1);
                files = unique(trfile)';
                ndraw = n_thin;
                if p_thin{m}(j,i,pp) == 1
                    ndraw = 1; %not thinned: every draw would be the same
                end
                dval = nan(ndraw,1); %each draw's mean of the files
                dcnt = zeros(ndraw,1);
                dsil = zeros(ndraw,1);
                for d = 1:ndraw
                    %thin: keep each spike with probability p (the not-thinned condition stays as is)
                    X = X0;
                    if p_thin{m}(j,i,pp) < 1
                        X = binornd(X0, p_thin{m}(j,i,pp));
                    end
                    cnt = sum(X(:, maxlag + (1:nb_al)),2);
                    dcnt(d) = mean(cnt);
                    dsil(d) = sum(cnt == 0);

                    %the trial correlation as before: within each file, each trial's mean z with its file's other trials
                    rate = smoothdata(X, 2, 'gaussian', smooth_ms) * 1000; % [trials x albx bins] spikes/s
                    tz = nan(ntr,1);
                    fval = nan(numel(files),1);
                    for f = 1:numel(files)
                        intr = find(trfile == files(f));
                        if numel(intr) < 2
                            continue
                        end
                        C = corr(rate(intr, maxlag + (1:nb_al))');
                        C(C > 0.9999) = 0.9999; %not min/max: those turn a silent trial's NaN into +/-0.9999
                        C(C < -0.9999) = -0.9999;
                        Z = atanh(C);
                        Z(1:numel(intr)+1:end) = NaN; %no trial with itself
                        tz(intr) = mean(Z,2,'omitnan');
                        fval(f) = mean(tz(intr),'omitnan');
                    end
                    dval(d) = mean(fval,'omitnan'); %mean of the files
                end
                tczm_mean{m}(j,i,pp) = mean(dval,'omitnan');
                tczm_count{m}(j,i,pp) = mean(dcnt);
                tczm_nsil{m}(j,i,pp) = mean(dsil);
            end
        end
    end
end
clear X0 X rate C Z

%the V1 channel groups: mean over the group's channels per animal x comparison (A, B), then over the animals
tczm_an = nan(nmice,2,npair,ngrp); % [animals x A/B x comparisons x groups] Fisher z, spike-count matched
for m = find(v1ok)'
    for k = 1:ngrp
        if isempty(v1grp_chans{k,m})
            continue
        end
        [~,loc] = ismember(v1grp_chans{k,m}, chanlist_v1{m}); %the group's channels in chanlist_v1
        tczm_an(m,:,:,k) = mean(tczm_mean{m}(loc,:,:),1,'omitnan');
    end
end
tczm_all = reshape(mean(tczm_an,1,'omitnan'), 2, npair, ngrp); % [A/B x comparisons x groups] mean over the animals
tczm_all_sem = reshape(std(tczm_an,0,1,'omitnan') ./ sqrt(sum(isnan(tczm_an) == false, 1)), 2, npair, ngrp);

%each comparison: paired t-test across animals of the matched group means
st_tcm_t = nan(npair,ngrp); % [comparisons x groups] t of B - A
st_tcm_p = nan(npair,ngrp);
st_tcm_n = zeros(npair,ngrp); %animals with both conditions
st_tcm_diff = nan(npair,ngrp); %mean B - A, Fisher z
for pp = 1:npair
    for k = 1:ngrp
        d = tczm_an(:,2,pp,k) - tczm_an(:,1,pp,k); % [animals x 1] B - A, NaN = not both
        d = d(isnan(d) == false);
        st_tcm_n(pp,k) = numel(d);
        st_tcm_diff(pp,k) = mean(d);
        if numel(d) < 2
            run_notes(end+1) = pairnames{pp} + ", " + v1grp_labels(k) + " group count-matched trial correlation: fewer than 2 animals with both conditions, not tested"; %#ok<SAGROW>
            continue
        end
        [~,st_tcm_p(pp,k),~,st] = ttest(d);
        st_tcm_t(pp,k) = st.tstat;
    end
end
elapsed_time = toc;
fprintf('TrialCorr count-matched execution time: %.2f seconds\n', elapsed_time);


%% Data Visualization: trial correlation over the V1 channel groups, every comparison at matched spike count

%as the group figure, on the thinned (spike-count matched) values: one tile per V1 channel group, for each comparison
%(side by side on one axis) a bar per condition = the mean over the animals +/- SEM, each animal's A and B joined by a
%line (grey, or its own color with plot_ancolor). A condition's bar differs between its 2 comparisons: it's matched to
%a different partner in each
if plot_trialcorr == 1
    ancol = hsv2rgb([((0:nmice-1)' + 0.5)/nmice, ones(nmice,1), 0.8*ones(nmice,1)]); %one color per animal: nmice evenly spaced hues, half a step off pure red (LW)
    hlan = gobjects(nmice,1); %the animals' lines, for the legend
    tcmfig = figure();
    set(tcmfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(1, ngrp, 'TileSpacing','compact');
    title(tl, ["Trial-to-trial correlation at matched spike count: the higher-firing condition thinned to the other's mean count " + ...
        "(per animal x channel, mean over " + n_thin + " random draws), " + align_ms(1) + " to " + align_ms(2) + " ms, within each file"; ...
        "each animal = mean over the V1 channel group's channels; bars = mean over the animals +/- SEM, line = one animal"], 'Interpreter','none')
    for k = 1:ngrp
        grptxt = "main group";
        if k > 1
            grptxt = "secondary group";
        end
        ax = nexttile(tl);
        hold(ax,'on')
        xt = [];
        xl = {};
        dtxt = strings(npair,1);
        for pp = 1:npair
            xs = 3*(pp-1) + [1 2]; %A and B of this comparison
            for i = 1:2
                con = pairs(pp,i);
                bar(ax, xs(i), tczm_all(i,pp,k), 0.7, 'FaceColor',condcol(con,:), 'EdgeColor','none', 'FaceAlpha',0.6)
                errorbar(ax, xs(i), tczm_all(i,pp,k), tczm_all_sem(i,pp,k), 'k', 'LineStyle','none', 'CapSize',6)
            end
            if plot_ancolor == 1
                %each animal's line in its own color
                for ia = 1:nmice
                    hlan(ia) = plot(ax, xs, tczm_an(ia,:,pp,k), '-o', 'Color',ancol(ia,:), 'MarkerSize',4, 'MarkerFaceColor',ancol(ia,:));
                end
            else
                plot(ax, xs, tczm_an(:,:,pp,k)', '-o', 'Color',[0.5 0.5 0.5], 'MarkerSize',4, 'MarkerFaceColor',[0.5 0.5 0.5])
            end
            dtxt(pp) = string(pairdiff{pp}) + " = " + sprintf('%.3f', st_tcm_diff(pp,k)) + " z, paired t-test n = " + st_tcm_n(pp,k) + ...
                ", t = " + sprintf('%.2f', st_tcm_t(pp,k)) + ", p = " + sprintf('%.3g', st_tcm_p(pp,k));
            xt = [xt xs]; %#ok<AGROW>
            xl = [xl condis(pairs(pp,:))]; %#ok<AGROW>
        end
        yline(ax, 0, 'k')
        hold(ax,'off')
        set(ax, 'XTick',xt, 'XTickLabel',xl, 'TickLabelInterpreter','none')
        xlim(ax, [0 3*npair])
        ylabel(ax, 'Fisher z')
        title(ax, [v1grp_labels(k) + " ShankRank channels (" + grptxt + "), spike-count matched, paired t-tests across animals"; dtxt], ...
            'FontSize',8, 'FontWeight','normal', 'Interpreter','none')
        if plot_ancolor == 1
            legend(ax, hlan, mice, 'Location','eastoutside', 'Interpreter','none', 'FontSize',7)
        end
    end
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(tcmfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_trialcorr_groups_countmatched'], 'compact')
    end
end




%Now beginning the aligned trial correlation section

%% Data Analysis: trial alignment (pairwise consensus shifts)

%one shift per trial, found on ONE channel (the alignment channel: kept channel 2, from the top, of the peak Light
%ShankRank shank), then used on every V1 group channel. Within each file, like the trial correlation. Per animal x
%condition: f* = the peak of the alignment channel's mean Poisson-normalized spectrum (win_ms) within fstar_hz, and the
%shift limit dl = half a cycle of f* (further than that, a whole cycle off matches about as well). Pairwise consensus
%(align_consensus, bottom of the script): every pair's r at every shift of one of them (best lag stored); every trial
%starts at 0, then one trial at a time takes the shift in +/-dl with the highest summed r with the others at their
%current shifts, passes until nothing changes (or b_maxpass), then minus the mean shift. A shift of +d = the trial ran
%d ms late, its aligned version is trial(t + d); a trial without spikes in align_ms on the alignment channel keeps 0.
%It optimizes the r it reports, so its gain is inflated by construction (the shuffle null below is for that).
%Then r_aligned = the trial correlation (as tcz: within each file, each trial's mean z with its file's other trials,
%mean over the file's trials, mean of the files) on the shifted trials at zero lag, every V1 group channel; gain =
%r_aligned - r_raw (tcz_mean); latency SD = SD of the shifts in each file, mean over the files.
%(A 2nd method, each file's trial with the highest power at f* as the reference, was tried next to this and dropped:
%it lands a cycle off when the reference sits at the edge of the latency spread)
disp('Align: lining up the trials (pairwise consensus)')
tic
al_ci = nan(nmice,1); %the alignment channel, place in chanlist_v1all
alch = nan(nmice,1); %the alignment channel, raw ID
al_jv = nan(nmice,1); %the alignment channel, place in chanlist_v1
al_top = cell(1,nmice); %{animals} [channels x 1] top 3 kept channels of the peak Light shank, places in chanlist_v1all (figure)
al_fstar = nan(nmice,ncond); %Hz
al_delta = nan(nmice,ncond); %ms, the shift limit
alB_shift = cell(1,nmice); %{animals}{conditions} [trials x 1] ms, same trial order as trinfo
alB_pairlag = cell(1,nmice); %{animals}{conditions}{files} [trials x trials] ms, best shift of trial i (row) against trial j (column) at 0
alB_conv = cell(1,nmice); %{animals}{conditions} [files x 1] true = the passes converged
alB_npass = cell(1,nmice); %{animals}{conditions} [files x 1] passes run
alB_latsd = nan(nmice,ncond); %ms, SD of the shifts in each file, mean over the files
alB_tcz = cell(1,nmice); %{animals}{conditions} [trials x chanlist_v1 channels] single, each aligned trial's mean z with its file's other trials
alB_mean = cell(1,nmice); %{animals} [chanlist_v1 channels x conditions] aligned trial correlation, Fisher z
al_psth = cell(1,nmice); %{animals}{conditions} [align_ms bins x top channels x 2] mean rate (spikes/s): unaligned, aligned (figure)
al_trials = cell(1,nmice); %{animals}{conditions} [trials x align_ms bins x 2] single, every trial's rate on the alignment channel: unaligned, aligned (figure)
for m = find(v1ok)'
    nch = numel(chanlist_v1{m});
    alB_mean{m} = nan(nch,ncond);
    alB_shift{m} = cell(1,ncond);
    alB_pairlag{m} = cell(1,ncond);
    alB_conv{m} = cell(1,ncond);
    alB_npass{m} = cell(1,ncond);
    alB_tcz{m} = cell(1,ncond);
    al_psth{m} = cell(1,ncond);
    al_trials{m} = cell(1,ncond);

    %the alignment channel: kept channel 2 of the peak Light shank (its top 3 for the figure)
    if isnan(v1grp_shank(m,1))
        run_notes(end+1) = mice(m) + ": no " + v1grp_labels(1) + " ShankRank shank, no trial alignment"; %#ok<SAGROW>
        continue
    end
    onshk = find(chshank_v1{m} == v1grp_shank(m,1)); %its kept channels, places in chanlist_v1all
    [~,o] = sort(chrow_v1{m}(onshk));
    onshk = onshk(o); %top to bottom
    jv = [];
    if numel(onshk) >= 2
        jv = find(chanlist_v1{m} == chanlist_v1all{m}(onshk(2))); %its place in chanlist_v1 (its spectra)
    end
    if isempty(jv)
        run_notes(end+1) = mice(m) + ": the peak " + v1grp_labels(1) + " shank has no 2nd kept channel in the group, no trial alignment"; %#ok<SAGROW>
        continue
    end
    al_ci(m) = onshk(2);
    alch(m) = chanlist_v1all{m}(onshk(2));
    al_jv(m) = jv;
    al_top{m} = onshk(1:min(3,numel(onshk)));

    for con = 1:ncond
        ntr = size(v1all_cnt{m}{con},1);
        alB_shift{m}{con} = zeros(ntr,1);
        alB_tcz{m}{con} = nan(ntr, nch, 'single');
        if ntr < 2
            continue
        end

        %f*: the peak of the alignment channel's mean Poisson-normalized spectrum within fstar_hz, and the shift limit
        P = double(v1spec_tr_poi{m}{con}(:,:,jv)); % [freqs x trials] NaN = trial without spikes in win_ms
        fin = find(spec_f >= fstar_hz(1) & spec_f <= fstar_hz(2) & isline == false);
        [~,ip] = max(mean(P(fin,:),2,'omitnan'));
        al_fstar(m,con) = spec_f(fin(ip));
        al_delta(m,con) = min(round(1000/al_fstar(m,con)/2), maxlag); %ms, half a cycle (never past the loaded room)

        %the shifts, file by file, on the alignment channel's smoothed rate
        R = smoothdata(double(v1all_cnt{m}{con}(:,:,al_ci(m))), 2, 'gaussian', smooth_ms) * 1000; % [trials x albx bins] spikes/s
        trfile = trinfo{m}{con}(:,1);
        files = unique(trfile)';
        nfl = numel(files);
        alB_pairlag{m}{con} = cell(1,nfl);
        alB_conv{m}{con} = false(nfl,1);
        alB_npass{m}{con} = zeros(nfl,1);
        sdB = nan(nfl,1);
        for f = 1:nfl
            intr = find(trfile == files(f));
            [sh, alB_conv{m}{con}(f), alB_npass{m}{con}(f), alB_pairlag{m}{con}{f}] = ...
                align_consensus(R(intr,:), maxlag, nb_al, al_delta(m,con), b_maxpass);
            alB_shift{m}{con}(intr) = sh;
            hasspk = any(R(intr, maxlag + (1:nb_al)) > 0, 2); %trials with spikes in align_ms
            if sum(hasspk) >= 2
                sdB(f) = std(sh(hasspk));
            end
        end
        alB_latsd(m,con) = mean(sdB,'omitnan');
        if any(alB_conv{m}{con} == false & alB_npass{m}{con} > 0)
            run_notes(end+1) = mice(m) + " " + condis{con} + ": the alignment did not converge in " + b_maxpass + " passes in " + ...
                sum(alB_conv{m}{con} == false & alB_npass{m}{con} > 0) + " of " + nfl + " files"; %#ok<SAGROW>
        end

        %the trial correlation on the shifted trials, every V1 group channel (trialcorr_file: the same steps as tcz)
        sB = alB_shift{m}{con};
        for j = 1:nch
            Rc = smoothdata(double(v1all_cnt{m}{con}(:,:,v1grp_idx{m}(j))), 2, 'gaussian', smooth_ms) * 1000; % [trials x albx bins]
            W = zeros(ntr, nb_al);
            for tr = 1:ntr
                W(tr,:) = Rc(tr, maxlag + sB(tr) + (1:nb_al)); %the aligned trial
            end
            fval = nan(nfl,1);
            for f = 1:nfl
                intr = find(trfile == files(f));
                if numel(intr) >= 2
                    [fval(f), tz] = trialcorr_file(W(intr,:));
                    alB_tcz{m}{con}(intr,j) = tz;
                end
            end
            alB_mean{m}(j,con) = mean(fval,'omitnan'); %mean of the files
        end

        %for the figures: mean rate of the top channels, and every trial on the alignment channel, unaligned / aligned
        ntop = numel(al_top{m});
        al_psth{m}{con} = zeros(nb_al, ntop, 2);
        al_trials{m}{con} = zeros(ntr, nb_al, 2, 'single');
        shifts = [zeros(ntr,1) sB];
        for c = 1:ntop
            Rc = smoothdata(double(v1all_cnt{m}{con}(:,:,al_top{m}(c))), 2, 'gaussian', smooth_ms) * 1000;
            for v = 1:2
                W = zeros(ntr, nb_al);
                for tr = 1:ntr
                    W(tr,:) = Rc(tr, maxlag + shifts(tr,v) + (1:nb_al));
                end
                al_psth{m}{con}(:,c,v) = mean(W,1)';
                if al_top{m}(c) == al_ci(m)
                    al_trials{m}{con}(:,:,v) = W;
                end
            end
        end
    end
end
clear R Rc W P

%the V1 channel groups: mean over each group's channels per animal x condition, and the gain over the unaligned (tcz_an)
alB_an = nan(nmice,ncond,ngrp); % [animals x conditions x groups] aligned trial correlation, Fisher z
for m = find(isnan(al_ci) == false)'
    for k = 1:ngrp
        if isempty(v1grp_chans{k,m})
            continue
        end
        [~,loc] = ismember(v1grp_chans{k,m}, chanlist_v1{m});
        alB_an(m,:,k) = mean(alB_mean{m}(loc,:),1,'omitnan');
    end
end
alB_gain_an = alB_an - tcz_an; % [animals x conditions x groups] aligned - unaligned, Fisher z
alB_all = reshape(mean(alB_an,1,'omitnan'), ncond, ngrp); % [conditions x groups] mean over the animals
alB_all_sem = reshape(std(alB_an,0,1,'omitnan') ./ sqrt(sum(isnan(alB_an) == false, 1)), ncond, ngrp);
elapsed_time = toc;
fprintf('Align execution time: %.2f seconds\n', elapsed_time);


%% Data Analysis: aligned trial correlation, every comparison (paired t-test across animals, mixed model)

%the same two tests as on the unaligned trials, on r_aligned: 1) paired t-test across animals of the group means
%(alB_an, the animal is the unit, only animals with both conditions); 2) mixed model on every trial,
%z ~ cond + logcount + (1|animal): z = the aligned trial's reliability, mean over the group's channels (alB_tcz),
%logcount = log of its spikes in its aligned window over those channels, cond 0 = A, 1 = B. Trials without spikes
%there are left out (counted in st_lmea_nsil). Each comparison (B - A)
disp('Align: tests on the aligned trial correlation, every comparison')
st_tca_t = nan(npair,ngrp); % [comparisons x groups] paired t-test of B - A, t
st_tca_p = nan(npair,ngrp);
st_tca_n = zeros(npair,ngrp); %animals with both conditions
st_tca_diff = nan(npair,ngrp); %mean B - A, Fisher z
for pp = 1:npair
    for k = 1:ngrp
        d = alB_an(:,pairs(pp,2),k) - alB_an(:,pairs(pp,1),k); % [animals x 1] B - A, NaN = not both
        d = d(isnan(d) == false);
        st_tca_n(pp,k) = numel(d);
        st_tca_diff(pp,k) = mean(d);
        if numel(d) < 2
            run_notes(end+1) = pairnames{pp} + ", " + v1grp_labels(k) + " group aligned trial correlation: fewer than 2 animals with both conditions, not tested"; %#ok<SAGROW>
            continue
        end
        [~,st_tca_p(pp,k),~,st] = ttest(d);
        st_tca_t(pp,k) = st.tstat;
    end
end

lmea_tc = cell(npair,ngrp); %{comparisons x groups} the fitted models (LinearMixedModel)
lmea_tbl = cell(npair,ngrp); %{comparisons x groups} the trial tables they were fit on
st_lmea_b = nan(npair,ngrp); % [comparisons x groups] cond coefficient, B - A at equal spike count, Fisher z
st_lmea_se = nan(npair,ngrp);
st_lmea_t = nan(npair,ngrp);
st_lmea_df = nan(npair,ngrp);
st_lmea_p = nan(npair,ngrp);
st_lmea_ci = nan(npair,ngrp,2); %95% CI of the cond coefficient
st_lmea_slope = nan(npair,ngrp); %logcount slope
st_lmea_ntr = zeros(npair,ngrp); %trials in the model
st_lmea_nan = zeros(npair,ngrp); %animals in the model
st_lmea_nsil = zeros(npair,ngrp); %trials left out (no spikes in the aligned window on the group channels)
for pp = 1:npair
    for k = 1:ngrp
        %one row per trial: its aligned reliability and spike count over the group's channels, condition, animal
        zc = [];
        lc = [];
        cc = [];
        ac = strings(0,1);
        for m = find(isnan(al_ci) == false)'
            if isempty(v1grp_chans{k,m})
                continue
            end
            [~,loc] = ismember(v1grp_chans{k,m}, chanlist_v1{m}); %the group's channels in chanlist_v1
            for i = 1:2
                con = pairs(pp,i);
                ntr = size(alB_tcz{m}{con},1);
                if ntr == 0
                    continue
                end
                z = mean(double(alB_tcz{m}{con}(:,loc)),2,'omitnan'); % [trials x 1]
                cnt = zeros(ntr,1);
                for tr = 1:ntr
                    cnt(tr) = sum(sum(double(v1all_cnt{m}{con}(tr, maxlag + alB_shift{m}{con}(tr) + (1:nb_al), v1grp_idx{m}(loc)))));
                end
                ok = isnan(z) == false & cnt > 0;
                st_lmea_nsil(pp,k) = st_lmea_nsil(pp,k) + sum(ok == false);
                zc = [zc; z(ok)]; %#ok<AGROW>
                lc = [lc; log(cnt(ok))]; %#ok<AGROW>
                cc = [cc; (i - 1)*ones(sum(ok),1)]; %#ok<AGROW> 0 = A, 1 = B
                ac = [ac; repmat(mice(m), sum(ok), 1)]; %#ok<AGROW>
            end
        end
        tbl = table(zc, cc, lc, categorical(ac), 'VariableNames', {'z','cond','logcount','animal'});
        lmea_tbl{pp,k} = tbl;
        st_lmea_ntr(pp,k) = height(tbl);
        st_lmea_nan(pp,k) = numel(unique(tbl.animal));
        if st_lmea_nan(pp,k) < 2 || numel(unique(tbl.cond)) < 2
            run_notes(end+1) = pairnames{pp} + ", " + v1grp_labels(k) + " group aligned trial correlation: fewer than 2 animals or one condition only, no mixed model"; %#ok<SAGROW>
            continue
        end

        %the mixed model, and the condition coefficient
        lme = fitlme(tbl, 'z ~ cond + logcount + (1|animal)');
        lmea_tc{pp,k} = lme;
        cf = lme.Coefficients;
        ic = find(strcmp(cf.Name, 'cond'));
        st_lmea_b(pp,k) = cf.Estimate(ic);
        st_lmea_se(pp,k) = cf.SE(ic);
        st_lmea_t(pp,k) = cf.tStat(ic);
        st_lmea_df(pp,k) = cf.DF(ic);
        st_lmea_p(pp,k) = cf.pValue(ic);
        st_lmea_ci(pp,k,:) = [cf.Lower(ic) cf.Upper(ic)];
        st_lmea_slope(pp,k) = cf.Estimate(strcmp(cf.Name, 'logcount'));
    end
end
clear zc lc cc ac tbl lme cf


%% Data Analysis: aligned trial correlation at matched spike count (thin, then align)

%as the unaligned count-matched test, with the alignment in between: per animal x V1 group channel x comparison, the
%higher-firing condition's spikes are kept with probability p = the other's mean count in align_ms / its own; per
%draw (n_thin) every group channel is thinned, the alignment is redone on the thinned alignment channel (file by file,
%the shift limit of the unthinned f*), and the trial correlation runs on the shifted thinned trials. So the alignment
%can't profit from the extra spikes either. Channel value = mean over the draws; then the group means, paired t-test.
%Kept per comparison (A, B), as the unaligned count-matched values: a condition is matched to a different partner in each
disp('Align: spike-count matched (thin, then align), this one takes a bit (every comparison)')
tic
rng(1) %the same thinning draws every run
tczma_mean = cell(1,nmice); %{animals} [chanlist_v1 channels x A/B x comparisons] mean over the draws, Fisher z
p_thin_al = cell(1,nmice); %{animals} [chanlist_v1 channels x A/B x comparisons] keep probability of each spike (1 = not thinned)
for m = find(isnan(al_ci) == false)'
    nch = numel(chanlist_v1{m});
    tczma_mean{m} = nan(nch,2,npair);
    p_thin_al{m} = ones(nch,2,npair);
    for pp = 1:npair
        cs = pairs(pp,:); %A and B
        if size(v1all_cnt{m}{cs(1)},1) < 2 || size(v1all_cnt{m}{cs(2)},1) < 2
            continue
        end

        %each group channel's mean count per trial in align_ms per condition, and the keep probability of the higher one
        mc = zeros(nch,2);
        for i = 1:2
            mc(:,i) = reshape(mean(sum(double(v1all_cnt{m}{cs(i)}(:, maxlag + (1:nb_al), v1grp_idx{m})),2),1), nch, 1);
        end
        okch = all(mc > 0, 2); %a channel silent in one condition has nothing to match to
        p_thin_al{m}(okch,:,pp) = min(mc(okch,:),[],2) ./ mc(okch,:);

        for i = 1:2
            con = cs(i);
            X0 = double(v1all_cnt{m}{con}(:,:,v1grp_idx{m})); % [trials x albx bins x group channels] 1 ms counts
            ntr = size(X0,1);
            trfile = trinfo{m}{con}(:,1);
            files = unique(trfile)';
            nfl = numel(files);
            ndraw = n_thin;
            if all(p_thin_al{m}(:,i,pp) == 1)
                ndraw = 1; %not thinned: every draw would be the same
            end
            dval = nan(nch,ndraw);
            for d = 1:ndraw
                %thin each group channel with its own p, then smooth
                X = X0;
                for j = find(p_thin_al{m}(:,i,pp) < 1)'
                    X(:,:,j) = binornd(X0(:,:,j), p_thin_al{m}(j,i,pp));
                end
                Rt = smoothdata(X, 2, 'gaussian', smooth_ms) * 1000; % [trials x albx bins x group channels] spikes/s

                %align on the thinned alignment channel, file by file
                sh = zeros(ntr,1);
                for f = 1:nfl
                    intr = find(trfile == files(f));
                    sh(intr) = align_consensus(Rt(intr,:,al_jv(m)), maxlag, nb_al, al_delta(m,con), b_maxpass);
                end

                %the trial correlation on the shifted thinned trials, every group channel
                for j = 1:nch
                    W = zeros(ntr, nb_al);
                    for tr = 1:ntr
                        W(tr,:) = Rt(tr, maxlag + sh(tr) + (1:nb_al), j);
                    end
                    fval = nan(nfl,1);
                    for f = 1:nfl
                        intr = find(trfile == files(f));
                        if numel(intr) >= 2
                            fval(f) = trialcorr_file(W(intr,:));
                        end
                    end
                    dval(j,d) = mean(fval,'omitnan');
                end
            end
            tczma_mean{m}(:,i,pp) = mean(dval,2,'omitnan');
        end
        tczma_mean{m}(okch == false,:,pp) = NaN; %not matched
    end
end
clear X0 X Rt W

%the V1 channel groups: mean over each group's channels per animal x comparison (A, B), then over the animals, paired t-test
tczma_an = nan(nmice,2,npair,ngrp); % [animals x A/B x comparisons x groups] Fisher z, aligned and spike-count matched
for m = find(isnan(al_ci) == false)'
    for k = 1:ngrp
        if isempty(v1grp_chans{k,m})
            continue
        end
        [~,loc] = ismember(v1grp_chans{k,m}, chanlist_v1{m});
        tczma_an(m,:,:,k) = mean(tczma_mean{m}(loc,:,:),1,'omitnan');
    end
end
tczma_all = reshape(mean(tczma_an,1,'omitnan'), 2, npair, ngrp); % [A/B x comparisons x groups]
tczma_all_sem = reshape(std(tczma_an,0,1,'omitnan') ./ sqrt(sum(isnan(tczma_an) == false, 1)), 2, npair, ngrp);
st_tcma_t = nan(npair,ngrp); % [comparisons x groups] paired t-test of B - A
st_tcma_p = nan(npair,ngrp);
st_tcma_n = zeros(npair,ngrp);
st_tcma_diff = nan(npair,ngrp);
for pp = 1:npair
    for k = 1:ngrp
        d = tczma_an(:,2,pp,k) - tczma_an(:,1,pp,k);
        d = d(isnan(d) == false);
        st_tcma_n(pp,k) = numel(d);
        st_tcma_diff(pp,k) = mean(d);
        if numel(d) < 2
            run_notes(end+1) = pairnames{pp} + ", " + v1grp_labels(k) + " group aligned count-matched trial correlation: fewer than 2 animals with both conditions, not tested"; %#ok<SAGROW>
            continue
        end
        [~,st_tcma_p(pp,k),~,st] = ttest(d);
        st_tcma_t(pp,k) = st.tstat;
    end
end
elapsed_time = toc;
fprintf('Align count-matched execution time: %.2f seconds\n', elapsed_time);


%% Data Analysis: shuffle null of the alignment (condition labels shuffled within each animal)

%the alignment optimizes the r it reports, so the gain is inflated by construction. The null: each animal's A and B
%trials (of a comparison) are pooled, the condition labels shuffled (group sizes kept), and the full procedure rerun on
%the two shuffled groups: f* from each group's mean spectrum and its shift limit, the alignment (within each file: a
%shuffled group holds part of each real file), r_raw and r_aligned of every V1 group channel, the group means. n_null
%shuffles, every comparison (4x the L vs LW script's time). Per shuffle, the mean over the animals of: each shuffled
%group's gain, B - A of the gain, B - A of r_aligned. p = (shuffles at least as extreme + 1) / (n_null + 1): the gains
%one-sided (null >= observed), the B - A differences two-sided (|null| >= |observed|). Only animals with both conditions
disp(['Align: shuffle null, ' num2str(n_null) ' shuffles x ' num2str(npair) ' comparisons, this one takes a while'])
tic
rng(2) %the same shuffles every run
nullan_raw = cell(1,npair); %{comparisons} [animals x 2 shuffled groups x groups x shuffles] r_raw group means, Fisher z
nullan_al = cell(1,npair); %{pairs} the same, r_aligned
fin = find(spec_f >= fstar_hz(1) & spec_f <= fstar_hz(2) & isline == false);
for pp = 1:npair
    cs = pairs(pp,:);
    nullan_raw{pp} = nan(nmice,2,ngrp,n_null);
    nullan_al{pp} = nan(nmice,2,ngrp,n_null);
    for m = find(isnan(al_ci) == false)'
        n1 = size(v1all_cnt{m}{cs(1)},1);
        n2 = size(v1all_cnt{m}{cs(2)},1);
        if n1 < 2 || n2 < 2
            continue
        end
        nch = numel(chanlist_v1{m});
        grploc = cell(1,ngrp); %each group's channels, places in chanlist_v1
        for k = 1:ngrp
            if isempty(v1grp_chans{k,m}) == false
                [~,grploc{k}] = ismember(v1grp_chans{k,m}, chanlist_v1{m});
            end
        end

        %both conditions' trials together: every group channel's smoothed rate, the file, the alignment channel's spectrum
        Rall = smoothdata(double(cat(1, v1all_cnt{m}{cs(1)}(:,:,v1grp_idx{m}), v1all_cnt{m}{cs(2)}(:,:,v1grp_idx{m}))), ...
            2, 'gaussian', smooth_ms) * 1000; % [A + B trials x albx bins x group channels] spikes/s
        trfile = [trinfo{m}{cs(1)}(:,1); trinfo{m}{cs(2)}(:,1)];
        P = double(cat(2, v1spec_tr_poi{m}{cs(1)}(:,:,al_jv(m)), v1spec_tr_poi{m}{cs(2)}(:,:,al_jv(m)))); % [freqs x trials]
        lab0 = [ones(n1,1); 2*ones(n2,1)];

        for s = 1:n_null
            lab = lab0(randperm(n1 + n2)); %shuffled condition labels, group sizes kept
            for g = 1:2
                trg = find(lab == g);

                %f* and the shift limit of the shuffled group
                [~,ip] = max(mean(P(fin,trg),2,'omitnan'));
                dl = min(round(1000/spec_f(fin(ip))/2), maxlag);

                %per file: align, then r_raw and r_aligned of every group channel
                files = unique(trfile(trg))';
                fraw = nan(numel(files), nch);
                fal = nan(numel(files), nch);
                for f = 1:numel(files)
                    intr = trg(trfile(trg) == files(f));
                    if numel(intr) < 2
                        continue
                    end
                    sh = align_consensus(Rall(intr,:,al_jv(m)), maxlag, nb_al, dl, b_maxpass);
                    for j = 1:nch
                        Wa = zeros(numel(intr), nb_al);
                        for tr = 1:numel(intr)
                            Wa(tr,:) = Rall(intr(tr), maxlag + sh(tr) + (1:nb_al), j);
                        end
                        fraw(f,j) = trialcorr_file(Rall(intr, maxlag + (1:nb_al), j));
                        fal(f,j) = trialcorr_file(Wa);
                    end
                end

                %the group means (each channel = mean of its files)
                chraw = mean(fraw,1,'omitnan');
                chal = mean(fal,1,'omitnan');
                for k = 1:ngrp
                    if isempty(grploc{k}) == false
                        nullan_raw{pp}(m,g,k,s) = mean(chraw(grploc{k}),'omitnan');
                        nullan_al{pp}(m,g,k,s) = mean(chal(grploc{k}),'omitnan');
                    end
                end
            end
        end
        fprintf('Align null: %s, %s done, %.0f s so far\n', pairnames{pp}, mice(m), toc)
    end
end
clear Rall P Wa

%observed vs null: mean over the animals (those in the null and with both observed values)
null_gain = nan(n_null,2,npair,ngrp); % [shuffles x shuffled groups (1st = A size, 2nd = B size) x comparisons x groups] mean gain
null_dgain = nan(n_null,npair,ngrp); %mean B - A of the gain
null_dral = nan(n_null,npair,ngrp); %mean B - A of r_aligned
st_null_gain_obs = nan(2,npair,ngrp); %observed mean gain, A and B
st_null_pgain = nan(2,npair,ngrp); %one-sided p of each
st_null_dgain_obs = nan(npair,ngrp);
st_null_pdgain = nan(npair,ngrp); %two-sided p
st_null_dral_obs = nan(npair,ngrp);
st_null_pdral = nan(npair,ngrp); %two-sided p
st_null_n = zeros(npair,ngrp); %animals
for pp = 1:npair
    cs = pairs(pp,:);
    for k = 1:ngrp
        an = find(all(isnan(nullan_al{pp}(:,:,k,1)) == false, 2) & all(isnan(alB_gain_an(:,cs,k)) == false, 2));
        st_null_n(pp,k) = numel(an);
        if isempty(an)
            continue
        end
        g = nullan_al{pp}(an,:,k,:) - nullan_raw{pp}(an,:,k,:); % [animals x 2 x 1 x shuffles] null gains
        null_gain(:,:,pp,k) = reshape(mean(g,1), 2, n_null)';
        null_dgain(:,pp,k) = reshape(mean(g(:,2,1,:) - g(:,1,1,:), 1), n_null, 1);
        null_dral(:,pp,k) = reshape(mean(nullan_al{pp}(an,2,k,:) - nullan_al{pp}(an,1,k,:), 1), n_null, 1);
        for i = 1:2
            st_null_gain_obs(i,pp,k) = mean(alB_gain_an(an,cs(i),k));
            st_null_pgain(i,pp,k) = (sum(null_gain(:,i,pp,k) >= st_null_gain_obs(i,pp,k)) + 1) / (n_null + 1);
        end
        st_null_dgain_obs(pp,k) = mean(alB_gain_an(an,cs(2),k) - alB_gain_an(an,cs(1),k));
        st_null_pdgain(pp,k) = (sum(abs(null_dgain(:,pp,k)) >= abs(st_null_dgain_obs(pp,k))) + 1) / (n_null + 1);
        st_null_dral_obs(pp,k) = mean(alB_an(an,cs(2),k) - alB_an(an,cs(1),k));
        st_null_pdral(pp,k) = (sum(abs(null_dral(:,pp,k)) >= abs(st_null_dral_obs(pp,k))) + 1) / (n_null + 1);
    end
end
elapsed_time = toc;
fprintf('Align null execution time: %.2f seconds\n', elapsed_time);


%% Data Visualization: trial alignment, mean response and every trial of the main Light shank (sliders over animals)

%1) one panel per animal: a tile per top-3 kept channel of the peak Light shank (rows) x condition (L, LW, L_TTX, LW_TTX
%of each set): the mean spike rate over the trials in align_ms, unaligned (grey) and aligned (every file's trials together,
%each file aligned on its own). Tile title: that channel's trial correlation unaligned / aligned.
%2) every trial of the alignment channel as a heatmap (as the single-animal script's every-trial figure), recording
%order: rows = conditions, columns = unaligned, aligned; white lines = file borders
if plot_align == 1
    alfig = figure();
    set(alfig, 'Position', get(0, 'Screensize'));
    pm = find(isnan(al_ci) == false)';
    % plotcond = reshape(pairs', 1, []); %replaced: a condition is in 2 comparisons here, plotcond (every condition once) is made in the conditions section
    t_al = align_ms(1) + (0:nb_al-1); %ms
    vcol = [0.6 0.6 0.6; 0.85 0.33 0.10]; %unaligned, aligned
    vname = ["unaligned","aligned"];
    for j = 1:numel(pm)
        m = pm(j);
        pan = uipanel(alfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',j, 'Visible', j == 1);
        ntop = numel(al_top{m});
        tl = tiledlayout(pan, ntop, numel(plotcond), 'TileSpacing','compact', 'Padding','compact');
        ctxt = strings(numel(plotcond),1);
        for i = 1:numel(plotcond)
            con = plotcond(i);
            ctxt(i) = string(condis{con}) + ": f* " + sprintf('%.1f', al_fstar(m,con)) + " Hz, shifts up to +/-" + al_delta(m,con) + ...
                " ms, converged " + sum(alB_conv{m}{con}) + "/" + numel(alB_conv{m}{con}) + " files, latency SD " + sprintf('%.1f', alB_latsd(m,con)) + " ms";
        end
        title(tl, [mice(m) + ": trial alignment (pairwise consensus) on ch" + alch(m) + " (kept channel 2 of the peak " + v1grp_labels(1) + ...
            " shank " + v1grp_shank(m,1) + "), mean spike rate " + align_ms(1) + " to " + align_ms(2) + " ms; r = trial correlation (Fisher z)"; ctxt], ...
            'Interpreter','none')
        for c = 1:ntop
            jv = find(chanlist_v1{m} == chanlist_v1all{m}(al_top{m}(c))); %its place in chanlist_v1 (empty = not in a group)
            for i = 1:numel(plotcond)
                con = plotcond(i);
                ax = nexttile(tl);
                hold(ax,'on')
                if isempty(al_psth{m}{con}) == false
                    for v = 1:2
                        plot(ax, t_al, al_psth{m}{con}(:,c,v), 'Color',vcol(v,:), 'LineWidth',1.2, 'DisplayName',vname(v))
                    end
                end
                hold(ax,'off')
                xlim(ax, align_ms)
                set(ax, 'FontSize',7)
                rtxt = "";
                if isempty(jv) == false
                    rtxt = ": r " + sprintf('%.3f', tcz_mean{m}(al_top{m}(c),con)) + ", aligned " + sprintf('%.3f', alB_mean{m}(jv,con));
                end
                title(ax, "ch" + chanlist_v1all{m}(al_top{m}(c)) + " " + condis{con} + rtxt, 'FontSize',8, 'FontWeight','normal', 'Interpreter','none')
                if c == ntop
                    xlabel(ax, 'ms from stim onset')
                end
                if i == 1
                    ylabel(ax, 'spikes/s')
                end
                if c == 1 && i == 1
                    legend(ax, 'Location','northeast', 'FontSize',7)
                end
            end
        end
    end
    add_panelslider(alfig, numel(pm), 'animal')
    drawnow

    %every trial of the alignment channel as a heatmap, before and after
    atfig = figure();
    set(atfig, 'Position', get(0, 'Screensize'));
    for j = 1:numel(pm)
        m = pm(j);
        pan = uipanel(atfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',j, 'Visible', j == 1);
        tl = tiledlayout(pan, numel(plotcond), 2, 'TileSpacing','compact', 'Padding','compact');
        title(tl, mice(m) + ": every trial on ch" + alch(m) + " (kept channel 2 of the peak " + v1grp_labels(1) + " shank " + v1grp_shank(m,1) + ...
            "), spike rate (smoothed " + smooth_ms + " ms) before and after alignment, trials in recording order", 'Interpreter','none')
        for i = 1:numel(plotcond)
            con = plotcond(i);
            if isempty(al_trials{m}{con})
                continue
            end
            ntr = size(al_trials{m}{con},1);
            chi = prctile(reshape(al_trials{m}{con}(:,:,1),[],1), 99); %the same color range before and after
            if chi <= 0
                chi = 1;
            end
            fb = find(diff(trinfo{m}{con}(:,1)) ~= 0) + 0.5; %file borders
            for v = 1:2
                ax = nexttile(tl);
                imagesc(ax, t_al, 1:ntr, al_trials{m}{con}(:,:,v))
                clim(ax, [0 chi])
                hold(ax,'on')
                for b = 1:numel(fb)
                    yline(ax, fb(b), 'w', 'LineWidth',1.5)
                end
                hold(ax,'off')
                set(ax, 'FontSize',7)
                ttl = string(condis{con}) + ", " + vname(v);
                if v == 2
                    ttl = ttl + ", latency SD " + sprintf('%.1f', alB_latsd(m,con)) + " ms";
                end
                title(ax, ttl, 'FontSize',8, 'FontWeight','normal', 'Interpreter','none')
                if v == 1
                    ylabel(ax, 'trial')
                else
                    cb = colorbar(ax);
                    cb.Label.String = 'spikes/s';
                end
                if i == numel(plotcond)
                    xlabel(ax, 'ms from stim onset')
                end
            end
        end
    end
    add_panelslider(atfig, numel(pm), 'animal')
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(alfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_alignment_peranimal'], 'compact')
        savefig(atfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_alignment_alltrials'], 'compact')
    end
end


%% Data Visualization: aligned trial correlation, every comparison (tests and the shuffle null, figures per comparison)

%two figures per comparison (LW vs L, L_TTX vs L, LW_TTX vs LW, LW_TTX vs L_TTX), the L vs LW script's two with that
%comparison only:
%1) one column per V1 channel group (the first = the main one): row 1 = aligned trial correlation, row 2 = the same at
%matched spike count (bars = mean over the animals +/- SEM, line = one animal, grey or its own color with plot_ancolor,
%paired t-test across animals in the title, + the shuffle-null p of B - A in row 1), row 3 = the mixed model (every
%trial).
%2) the shuffle null: per group, histograms of the null for each condition's gain and B - A of the gain and of
%r_aligned, the observed value as a red line, p in the title
if plot_align == 1
    ancol = hsv2rgb([((0:nmice-1)' + 0.5)/nmice, ones(nmice,1), 0.8*ones(nmice,1)]); %one color per animal: nmice evenly spaced hues, half a step off pure red (LW)
    hlan = gobjects(nmice,1); %the animals' lines, for the legend
    afig = gobjects(1,npair);
    nfig = gobjects(1,npair);
    rowname = ["aligned", "aligned, spike-count matched (thin, then align, " + n_thin + " draws)"];
    for pp = 1:npair
        cs = pairs(pp,:); %A and B
        afig(pp) = figure();
        set(afig(pp), 'Position', get(0, 'Screensize'));
        tl = tiledlayout(3, ngrp, 'TileSpacing','compact');
        title(tl, [string(pairnames{pp}) + ": aligned trial-to-trial correlation (pairwise consensus shifts on kept channel 2 of the peak " + ...
            v1grp_labels(1) + " shank), " + align_ms(1) + " to " + align_ms(2) + " ms, within each file"; ...
            "each animal = mean over the V1 channel group's channels; bars = mean over the animals +/- SEM, line = one animal"], 'Interpreter','none')
        for row = 1:2
            for k = 1:ngrp
                grptxt = "main group";
                if k > 1
                    grptxt = "secondary group";
                end

                %this comparison's A and B: aligned values are per condition, the count-matched ones per comparison
                if row == 1
                    mu = alB_all(cs,k);
                    se = alB_all_sem(cs,k);
                    anv = alB_an(:,cs,k); % [animals x A/B]
                    dtxt = [string(pairdiff{pp}) + " = " + sprintf('%.3f', st_tca_diff(pp,k)) + " z"; ...
                        "paired t-test across animals, n = " + st_tca_n(pp,k) + ", t = " + sprintf('%.2f', st_tca_t(pp,k)) + ", p = " + ...
                        sprintf('%.3g', st_tca_p(pp,k)) + "; shuffle null p = " + sprintf('%.3g', st_null_pdral(pp,k))];
                else
                    mu = tczma_all(:,pp,k);
                    se = tczma_all_sem(:,pp,k);
                    anv = tczma_an(:,:,pp,k);
                    dtxt = [string(pairdiff{pp}) + " = " + sprintf('%.3f', st_tcma_diff(pp,k)) + " z"; ...
                        "paired t-test across animals, n = " + st_tcma_n(pp,k) + ", t = " + sprintf('%.2f', st_tcma_t(pp,k)) + ", p = " + sprintf('%.3g', st_tcma_p(pp,k))];
                end

                %the two bars, each animal's A and B as a line (grey, or its own color with plot_ancolor)
                ax = nexttile(tl, (row - 1)*ngrp + k);
                hold(ax,'on')
                for i = 1:2
                    bar(ax, i, mu(i), 0.7, 'FaceColor',condcol(cs(i),:), 'EdgeColor','none', 'FaceAlpha',0.6)
                    errorbar(ax, i, mu(i), se(i), 'k', 'LineStyle','none', 'CapSize',6)
                end
                if plot_ancolor == 1
                    for ia = 1:nmice
                        hlan(ia) = plot(ax, 1:2, anv(ia,:), '-o', 'Color',ancol(ia,:), 'MarkerSize',4, 'MarkerFaceColor',ancol(ia,:));
                    end
                else
                    plot(ax, 1:2, anv', '-o', 'Color',[0.5 0.5 0.5], 'MarkerSize',4, 'MarkerFaceColor',[0.5 0.5 0.5])
                end
                yline(ax, 0, 'k')
                hold(ax,'off')
                set(ax, 'XTick',1:2, 'XTickLabel',condis(cs), 'TickLabelInterpreter','none')
                xlim(ax, [0 3])
                ylabel(ax, 'Fisher z')
                title(ax, [v1grp_labels(k) + " ShankRank channels (" + grptxt + "), " + rowname(row); dtxt], 'FontWeight','normal', 'Interpreter','none')
                if plot_ancolor == 1
                    legend(ax, hlan, mice, 'Location','eastoutside', 'Interpreter','none', 'FontSize',7)
                end
            end
        end

        %row 3: the mixed model, every aligned trial
        for k = 1:ngrp
            ax = nexttile(tl, 2*ngrp + k);
            hold(ax,'on')
            tbl = lmea_tbl{pp,k};
            for i = 1:2
                con = pairs(pp,i);
                in = tbl.cond == i - 1;
                scatter(ax, tbl.logcount(in), tbl.z(in), 8, condcol(con,:), 'filled', 'MarkerFaceAlpha',0.3, ...
                    'DisplayName', condis{con} + " (" + sum(in) + " trials)")
            end
            if isempty(lmea_tc{pp,k}) == false
                fe = fixedEffects(lmea_tc{pp,k}); %[intercept; cond; logcount], in the formula order
                xr = [min(tbl.logcount) max(tbl.logcount)];
                for i = 1:2
                    con = pairs(pp,i);
                    plot(ax, xr, fe(1) + fe(2)*(i - 1) + fe(3)*xr, '-', 'Color',condcol(con,:), 'LineWidth',2, 'DisplayName', condis{con} + " fit")
                end
            end
            yline(ax, 0, ':k', 'HandleVisibility','off')
            hold(ax,'off')
            xlabel(ax, 'log spike count in the aligned window, group channels summed')
            ylabel(ax, 'Fisher z')
            legend(ax, 'Location','northwest', 'Interpreter','none')
            title(ax, ["mixed model z ~ condition + log spike count + (1 | animal), " + pairnames{pp}; ...
                pairdiff{pp} + " at equal spike count = " + sprintf('%.3f', st_lmea_b(pp,k)) + " z (95% CI " + sprintf('%.3f', st_lmea_ci(pp,k,1)) + ...
                " to " + sprintf('%.3f', st_lmea_ci(pp,k,2)) + ")"; "t(" + st_lmea_df(pp,k) + ") = " + sprintf('%.2f', st_lmea_t(pp,k)) + ...
                ", p = " + sprintf('%.3g', st_lmea_p(pp,k)) + ", " + st_lmea_ntr(pp,k) + " trials, " + st_lmea_nan(pp,k) + " animals"], ...
                'FontWeight','normal', 'Interpreter','none')
        end

        %the shuffle null of this comparison
        nfig(pp) = figure();
        set(nfig(pp), 'Position', get(0, 'Screensize'));
        tl = tiledlayout(ngrp, 4, 'TileSpacing','compact');
        title(tl, ["Shuffle null of the alignment, " + pairnames{pp} + ": condition labels shuffled within each animal (" + n_null + ...
            " shuffles), the full alignment and trial correlation rerun"; ...
            "grey = mean over the animals per shuffle, red = observed; gains one-sided, " + pairdiff{pp} + " two-sided"], 'Interpreter','none')
        for k = 1:ngrp
            nulls = {null_gain(:,1,pp,k), null_gain(:,2,pp,k), null_dgain(:,pp,k), null_dral(:,pp,k)};
            obs = [st_null_gain_obs(1,pp,k), st_null_gain_obs(2,pp,k), st_null_dgain_obs(pp,k), st_null_dral_obs(pp,k)];
            ps = [st_null_pgain(1,pp,k), st_null_pgain(2,pp,k), st_null_pdgain(pp,k), st_null_pdral(pp,k)];
            names = [string(condis{cs(1)}) + " gain (aligned - unaligned)", string(condis{cs(2)}) + " gain", ...
                pairdiff{pp} + " of the gain", pairdiff{pp} + " of r aligned"];
            for i = 1:4
                ax = nexttile(tl);
                histogram(ax, nulls{i}, 20, 'FaceColor',[0.6 0.6 0.6], 'EdgeColor','none')
                xline(ax, obs(i), 'r', 'LineWidth',2)
                xlabel(ax, 'Fisher z')
                title(ax, [v1grp_labels(k) + " group: " + names(i); "observed " + sprintf('%.3f', obs(i)) + ", p = " + sprintf('%.3g', ps(i)) + ...
                    ", " + st_null_n(pp,k) + " animals"], 'FontWeight','normal', 'Interpreter','none')
            end
        end
        drawnow
        if plotsave == 1
            if isfolder([save_directory '\Figures_StochResMulti']) == false
                mkdir([save_directory '\Figures_StochResMulti'])
            end
            cmptxt = [condis{cs(2)} '_vs_' condis{cs(1)}]; %this comparison, for the file names
            savefig(afig(pp), [save_directory '\Figures_StochResMulti\MUALvsLWTTX_aligned_trialcorr_' cmptxt], 'compact')
            savefig(nfig(pp), [save_directory '\Figures_StochResMulti\MUALvsLWTTX_aligned_null_' cmptxt], 'compact')
        end
    end
end


%% Data Visualization: every trial stacked, V1 (Light shank, 2nd channel) vs S1 (biggest Normal LW response)

%every good trial of one animal x condition as its spike rate (1 ms counts, Gaussian smooth_ms), each a fixed distance
%below the last (trial 1 at the top, recording order = rows of v1cnt / s1stk_cnt, the same order as trinfo), as the
%stacked LFP trials of NNx_StochRes_WhiskerOnlyEffects_CondCompare_multianimal.m. Two channels, the same in all 4
%conditions of an animal:
%  V1 = the stk_v1_pos-th V1 position (v1chan: v1_depths of the v1_rank shank by v1_label; the default 2 = kept channel
%       2 from the top of the peak Light shank, the alignment channel)
%  S1 = the picked-shank channel with the biggest mean rate increase of the Normal LW trials (s1psth): its mean rate in
%       stk_s1_ms minus its mean rate before the stimulus (s1_plot_ms(1) to 0)
%one slider steps through animal x condition (animal by animal: L, LW, L_TTX, LW_TTX), a 2nd one shows V1, probe 2
%(S1) or both on the same axes (same spacing, so a trial's two traces sit at the same height). Every panel has the same
%spacing and the same y range (room for the panel with the most trials), so a spike/s is the same height in all of
%them and they compare. Left / right arrow keys = animal x condition, up / down = view, i / o = bigger / smaller
%spacing (steps through stk_spacings, every panel at once). Needs the loading and the S1 shank pick

%settings for this section only
stk_v1_pos = 2; %which V1 position (place in v1_depths): 2 = kept channel 2 from the top of the V1 shank
stk_s1_ms = [0 200]; %ms post stimulus, the S1 channel's response window (its mean rate here minus before the stimulus)
stk_spacing = []; %spikes/s between stacked trials to start at (the nearest of stk_spacings); [] = 4 x the median SD of the trials with spikes over all animals x conditions (auto)
stk_spacings = [50 100 200 400]; %spikes/s, the spacings the i / o keys step through

disp('Stacked trials: stacking every trial like pancakes')
t_stk = t_bin(s1pb); %ms, the shown stretch (s1_plot_ms)
stkin = find(ismember(s1pbx, s1pb)); %the shown bins within the padded stretch
stk_v1ch = nan(nmice,1); %raw channel ID shown per animal (NaN = animal left out)
stk_s1ch = nan(nmice,1);
stk_notes = strings(0,1); %animals (x conditions) left out and why (for the report)

%every animal x condition's trials of both channels first, so all the panels can share one spacing
stk_v1tr = {}; %{panels} [shown bins x trials] spikes/s, smoothed V1 channel
stk_s1tr = {}; %{panels} [shown bins x trials] spikes/s, smoothed S1 channel
stk_pan = zeros(0,3); % [panels x 3] animal, condition, S1 channel's place in chanlist_s1
for m = find(v1ok)'
    %the S1 channel: the biggest mean rate increase of the Normal LW trials, picked shanks only
    if isempty(s1_use{m}) || any(s1_use{m}) == false || s1psth_n(m) == 0
        stk_notes(end+1) = mice(m) + ": no picked S1 channels or no " + statenames{1} + " " + grpnames{2} + " trials, left out"; %#ok<SAGROW>
        continue
    end
    psth = s1psth_sum{m} / s1psth_n(m) * 1000; % [shown bins x kept S1 channels] spikes/s, mean over the Normal LW trials
    resp = mean(psth(t_stk >= stk_s1_ms(1) & t_stk < stk_s1_ms(2), :),1) - mean(psth(t_stk < 0, :),1); % [1 x channels] spikes/s
    resp(s1_use{m} == false) = -Inf; %picked shanks only
    [~,s1i] = max(resp);
    stk_s1ch(m) = chanlist_s1{m}(s1i);
    stk_v1ch(m) = v1chan(m,stk_v1_pos);

    for con = plotcond
        ntr = size(v1cnt{m}{con},1);
        if ntr == 0
            stk_notes(end+1) = mice(m) + " " + condis{con} + ": no trials, left out"; %#ok<SAGROW>
            continue
        end

        %both channels' trials as spike rates: smoothed on a stretch pad_ms longer each side, then cut to the shown stretch
        v1tr = smoothdata(double(v1cnt{m}{con}(:, s1pbx, stk_v1_pos)), 2, 'gaussian', smooth_ms) * 1000; % [trials x padded bins] spikes/s
        s1tr = smoothdata(double(s1stk_cnt{m}{con}(:,:,s1i)), 2, 'gaussian', smooth_ms) * 1000;
        stk_v1tr{end+1} = v1tr(:,stkin)'; %#ok<SAGROW> % [shown bins x trials] spikes/s
        stk_s1tr{end+1} = s1tr(:,stkin)'; %#ok<SAGROW>
        stk_pan(end+1,:) = [m con s1i]; %#ok<SAGROW>
    end
end
clear v1tr s1tr psth
npan = numel(stk_v1tr);

% %how far apart, and each trial's height (trial 1 at the top)
% %commented out: worked out per animal x condition, so the panels didn't compare. Now one spacing for all of them (below)
% if isempty(stk_spacing) == true
%     spacing = 4*median([std(v1tr,0,1) std(s1tr,0,1)]); %auto: 4 x the typical trial SD (both channels)
% else
%     spacing = stk_spacing;
% end

%how far apart, the same in every panel: set by hand, or 4 x the typical trial SD of every panel's trials with spikes
%(both channels)
sds = [];
maxtr = 1; %the most trials of any panel, sets every panel's y range
for a = 1:npan
    sds = [sds std(stk_v1tr{a},0,1) std(stk_s1tr{a},0,1)]; %#ok<AGROW>
    maxtr = max(maxtr, size(stk_v1tr{a},2));
end
sds = sds(sds > 0); %silent trials (e.g. S1 under TTX) have SD 0 and would pull the median to 0
if isempty(stk_spacing) == true
    spacing = 4*median(sds); %auto, one value for every animal x condition
else
    spacing = stk_spacing;
end
if isnan(spacing) || spacing <= 0
    spacing = 1; %only silent trials (median of nothing = NaN)
end
[~,spi] = min(abs(stk_spacings - spacing)); %start at the nearest of the i / o key options
spacing = stk_spacings(spi);

%one panel per animal x condition, every trial at its own height (trial 1 at the top)
stkfig = figure();
set(stkfig, 'Position', get(0, 'Screensize'));
for a = 1:npan
    m = stk_pan(a,1);
    con = stk_pan(a,2);
    s1i = stk_pan(a,3);
    ntr = size(stk_v1tr{a},2);
    offs = -(0:ntr-1)*spacing; % [1 x trials] spikes/s

    pan = uipanel(stkfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
        'Tag','panel', 'UserData',a, 'Visible', a == 1);
    ax = axes(pan, 'Tag','stkax'); %a new axes in each panel
    hold(ax,'on')
    hv = plot(ax, t_stk, stk_v1tr{a} + offs, 'k-', 'LineWidth',0.5, 'Tag','stkline');
    hs = plot(ax, t_stk, stk_s1tr{a} + offs, 'r-', 'LineWidth',0.5, 'Tag','stkline');
    %each line remembers [probe (1 = V1, 2 = S1, for the view slider), its height (for the i / o keys)]
    for tr = 1:ntr
        hv(tr).UserData = [1 offs(tr)];
        hs(tr).UserData = [2 offs(tr)];
    end
    xline(ax, 0, 'b', 'LineWidth',1) %stim onset
    hold(ax,'off')
    xlim(ax, s1_plot_ms)
    ylim(ax, [-(maxtr-1)*spacing - 2*spacing, 2*spacing]) %the same in every panel, so they compare
    tickstep = max(1, round(ntr/25)); %don't label every trial when there are hundreds
    yticks(ax, fliplr(offs(1:tickstep:ntr))) %yticks has to go low to high
    yticklabels(ax, string(fliplr(1:tickstep:ntr)))
    xlabel(ax, 'ms')
    ylabel(ax, 'trial (row of v1cnt / s1stk\_cnt)')
    legend(ax, [hv(1) hs(1)], ["V1 ch" + stk_v1ch(m), "S1 ch" + stk_s1ch(m)], 'Location','northeastoutside')
    title(ax, {char(mice(m) + " " + condis{con} + ": all " + ntr + " trials, spike rate (smoothed " + smooth_ms + " ms)"), ...
        char("V1 (black): ch" + stk_v1ch(m) + ", shank " + v1shank(m) + " (" + v1_label + " rank " + v1_rank + "), kept channel " + ...
        v1_depths(stk_v1_pos) + " from the top   |   S1 (red): ch" + stk_s1ch(m) + ", shank " + chshank_s1{m}(s1i) + ...
        " (biggest " + statenames{1} + " " + grpnames{2} + " rate increase, " + stk_s1_ms(1) + "-" + stk_s1_ms(2) + " ms vs before the stimulus)")}, ...
        'Interpreter','none')
end

%the animal x condition slider, and the view slider: 1 = V1, 2 = probe 2 (S1), 3 = both (the probe hidden is 3 - view)
add_panelslider(stkfig, npan, 'animal / condition')
uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.71 0.008 0.14 0.03], ...
    'String','view (1 = V1, 2 = probe 2, 3 = both):', 'HorizontalAlignment','right')
uicontrol(stkfig, 'Style','slider', 'Units','normalized', 'Position',[0.86 0.01 0.12 0.03], ...
    'Min',1, 'Max',3, 'Value',3, 'SliderStep',[0.5 0.5], 'Tag','viewslider', ...
    'Callback', @(src,evt) set(findobj(src.Parent,'Tag','stkline'), {'Visible'}, ...
    num2cell(cellfun(@(u) u(1), get(findobj(src.Parent,'Tag','stkline'),'UserData')) ~= 3 - round(src.Value))));

%the spacing, top left, stepped by the i / o keys (UserData: the options, the current one, the unit)
uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.005 0.96 0.2 0.03], 'Tag','spacinglabel', ...
    'UserData',struct('opts',stk_spacings, 'i',spi, 'unit','spikes/s'), 'HorizontalAlignment','left', ...
    'String',"spacing: " + spacing + " spikes/s, every panel (i / o = more / less)")
set(stkfig, 'WindowKeyPressFcn',@panelslider_keypress) %left / right = animal x condition, up / down = view, i / o = spacing
drawnow
if plotsave == 1
    if isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    savefig(stkfig, [save_directory '\Figures_StochResMulti\MUALvsLWTTX_StackedTrials_V1vsS1'], 'compact')
end

%which channels each animal showed, and who got left out (for the report, nothing printed here)
report_stk = "Stacked trials, channels shown:";
for m = find(isnan(stk_s1ch) == false)'
    report_stk(end+1,1) = "   " + mice(m) + ": V1 ch " + stk_v1ch(m) + ", S1 ch " + stk_s1ch(m); %#ok<SAGROW>
end
report_stk = [report_stk; "   " + stk_notes(:)];
run_notes = [run_notes(:); stk_notes(:)]; %run_notes grows as a row (end+1), so both as columns






%% Save results

%the results, their tests and the settings; per channel, per animal and over the animals, plus each trial's alignment
%shift. Not the per-trial spike counts, spectra or heatmaps (v1cnt, v1all_cnt, v1spec_tr_*, al_trials...): rerun the
%loading and analysis sections for those. One file per set of conditions, in <save_directory>\StochRes_multi
settings = struct('mice',mice, 'region',region, 'grpnames',{grpnames}, 'condis_grp',{condis_grp}, 'statenames',{statenames}, 'condis_ttx',{condis_ttx}, ...
    'tr_conditional_use',{tr_conditional_use}, 'v1_label',v1_label, 'v1_rank',v1_rank, 'v1_depths',v1_depths, ...
    'v1grp_labels',v1grp_labels, 'v1grp_shankpm',v1grp_shankpm, 'v1grp_maxdepth',v1grp_maxdepth, ...
    's1_shanks_set',{s1_shanks_set}, 's1w_label',s1w_label, 's1w_ntop',s1w_ntop, 'win_ms',win_ms, 'pre_ms',pre_ms, ...
    'align_ms',align_ms, 'max_lag_ms',max_lag_ms, 'smooth_ms',smooth_ms, 'pad_ms',pad_ms, 'fstar_hz',fstar_hz, ...
    'b_maxpass',b_maxpass, 'n_null',n_null, 'n_thin',n_thin, 'psd_nw',psd_nw, 'psd_hz',psd_hz, 'bands',bands, ...
    'bandnames',{bandnames}, 'line_hz',line_hz, 'test_bands',test_bands, 'fdr_q',fdr_q, 'run_date',string(datetime('now')));
if isfolder([save_directory '\StochRes_multi']) == false
    mkdir([save_directory '\StochRes_multi'])
end
fname = ['StochRes_multi_MUA_LvsLWTTX_' strjoin(condis,'_')];
disp('Save: Saving the L vs LW, Normal vs TTX results')
save([save_directory '\StochRes_multi\' fname], 'settings', 'run_notes', ...
    ... %conditions, comparisons (pairs), files, channels
    'condis', 'condgrp', 'condstate', 'quad', 'pairs', 'pairnames', 'pairdiff', 'condcol', 'filesused', 'inv_before', 'inv_after', 'trinfo', 'v1ok', ...
    'v1chan', 'v1grp_chans', 'v1grp_shank', 'v1grp_nch', 'chanlist_v1', 'chanlist_v1all', 'v1grp_idx', 'chrow_v1', ...
    'chshank_v1', 'chanlist_s1', 's1_shanks', 's1_use', 's1_pickfrom', 's1w_shank', 's1w_ch', ...
    ... %spectra (animal and group means) and their tests
    'spec_f', 'spnames', 'v1spec_an_poi', 'v1spec_an_raw', 'v1spec_all_poi', 'v1spec_all_raw', 'v1spec_all_n', ...
    's1w_an_poi', 's1w_an_raw', 's1w_all_poi', 's1w_all_raw', 's1w_all_n', 'stats_bands', 'stats_freq', ...
    ... %trial correlation: unaligned, mixed model, spike-count matched
    'tcz_mean', 'tcz_sem', 'tcz_nfile', 'tcz_nsil', 'tcz_an', 'tcz_an_nch', 'tcz_all', 'tcz_all_sem', 'tcz_all_n', ...
    'lme_tc', 'lme_tbl', 'tczm_mean', 'p_thin', 'tczm_count', 'tczm_nsil', 'tczm_an', 'tczm_all', 'tczm_all_sem', ...
    ... %aligned trial correlation, its tests and the shuffle null
    'al_ci', 'alch', 'al_jv', 'al_top', 'al_fstar', 'al_delta', 'alB_shift', 'alB_conv', 'alB_npass', 'alB_latsd', ...
    'alB_mean', 'alB_an', 'alB_gain_an', 'alB_all', 'alB_all_sem', 'lmea_tc', 'lmea_tbl', 'tczma_mean', 'p_thin_al', ...
    'tczma_an', 'tczma_all', 'tczma_all_sem', 'nullan_raw', 'nullan_al', 'null_gain', 'null_dgain', 'null_dral', ...
    ... %stacked trials: the channels shown
    'stk_v1ch', 'stk_s1ch', 'report_stk', ...
    'st_*', '-v7.3'); %st_* = every test result (st_freq_, st_band_, st_tc_, st_lme_, st_tcm_, st_tca_, st_lmea_, st_tcma_, st_null_)
disp('saved')




%% Local functions

function [R, Prate] = mt_poisson(X, tapers, nfft, fkeep, fs)
%multitaper spectrum of each column of X (spike counts per ms, [window samples x trials]), divided by what random
%(Poisson) firing at that trial's own rate gives (2*mean/fs, the pmtm scaling): 1 = no rhythm. [kept freqs x trials],
%NaN for a trial without spikes. As NNx_StochRes_MUA_singleanimal.m. Prate: the same spectrum not normalized, as
%spike-rate power ((spikes/s)^2/Hz, the counts x fs = spikes/s)
m = mean(X,1);
Pw = zeros(nfft/2+1, size(X,2));
for j = 1:size(tapers,2)
    Y = fft((X - m) .* tapers(:,j), nfft);
    Pw = Pw + abs(Y(1:nfft/2+1,:)).^2;
end
Pw = Pw / size(tapers,2) / fs;
Pw(2:end-1,:) = 2*Pw(2:end-1,:); %one-sided
lvl = 2*m/fs; %random-firing level of each trial
lvl(lvl == 0) = NaN; %a trial without spikes has no spectrum
R = Pw(fkeep,:) ./ lvl;
Prate = Pw(fkeep,:) * fs^2; %raw spike-rate power
end


function add_panelslider(fig, npan, lbl)
%slider (+ the left / right arrow keys) showing one uipanel (Tag 'panel', UserData = its number) at a time; finds the
%panels by their Tag, so it still works in the saved figure. As NNx_StochRes_MUA_multianimal.m
if npan > 1
    uicontrol(fig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
        'String',[lbl ':'], 'HorizontalAlignment','right')
    set(fig, 'WindowKeyPressFcn',@panelslider_keypress) %left / right arrow keys step the slider too
    uicontrol(fig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
        'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','panelslider', ...
        'Callback', @(src,evt) set(findobj(src.Parent,'Tag','panel'), {'Visible'}, ...
        num2cell(cell2mat(get(findobj(src.Parent,'Tag','panel'),'UserData')) == round(src.Value))));
end
end


function panelslider_keypress(fig,evt)
%left / right = previous / next panel, up / down = the 'viewslider' if the figure has one (stacked trials: V1 / probe 2
%/ both, as the CondCompare script's animalslider_keypress), no need to click the slider bar first. i / o = the stacked
%trials only: next bigger / smaller spacing of the 'spacinglabel' options, every panel at once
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
        %move every trace from its old height to its new one (UserData = [probe, height])
        lns = findobj(fig,'Tag','stkline');
        for k = 1:numel(lns)
            u = lns(k).UserData;
            lns(k).YData = lns(k).YData + u(2)*(r-1);
            lns(k).UserData(2) = u(2)*r;
        end
        %and every panel's y range and trial labels (the labels stay, their places scale)
        axs = findobj(fig,'Tag','stkax');
        for k = 1:numel(axs)
            ylim(axs(k), ylim(axs(k))*r)
            yticks(axs(k), yticks(axs(k))*r)
        end
        sp.i = newi;
        lab.UserData = sp;
        lab.String = "spacing: " + sp.opts(newi) + " " + sp.unit + ", every panel (i / o = more / less)";
        return
    case 'rightarrow'
        tag = 'panelslider';
        step = 1;
    case 'leftarrow'
        tag = 'panelslider';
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
    return %no slider, or the slider was clicked and has the keyboard (it then steps on its own)
end
sl.Value = min(max(sl.Value + step, sl.Min), sl.Max);
sl.Callback(sl,[]) %the slider's own callback shows that panel
end


function [sh, conv, npass, pairlag] = align_consensus(R, maxlag, nb_al, dl, maxpass)
%trial alignment by pairwise consensus shifts, one file's trials. R [trials x (nb_al + 2*maxlag) bins] the alignment
%channel's smoothed rate, the window starting at bin maxlag + 1. Every trial's window at every shift in +/-dl, centered
%and scaled to length 1 (the product of two = their Pearson r); every pair's best lag (trial i shifted, trial j at 0);
%then every trial starts at 0 and, one at a time, takes the shift with the highest summed r with the others at their
%current shifts, passes until nothing changes (or maxpass); minus the rounded mean shift. sh [trials x 1] ms (+d = the
%trial ran d ms late, its aligned version is trial(t + d)), a trial without spikes in the window keeps 0. conv = the
%passes converged, npass = passes run (0 = fewer than 2 trials with spikes), pairlag [trials x trials] ms (NaN for a
%trial without spikes; only worked out when asked for)
ntr = size(R,1);
lagv = -dl:dl; %ms, the shifts looked at
nl = numel(lagv);
l0 = dl + 1; %lag 0
sh = zeros(ntr,1);
pairlag = nan(ntr);
conv = false;
npass = 0;

%every trial at every shift, centered and length 1
Zs = zeros(nb_al, nl, ntr, 'single'); % [window bins x shifts x trials]
for l = 1:nl
    W = R(:, maxlag + lagv(l) + (1:nb_al))'; % [bins x trials]
    W = W - mean(W,1);
    Zs(:,l,:) = reshape(W ./ sqrt(sum(W.^2,1)), nb_al, 1, ntr);
end
ok = find(reshape(isnan(Zs(1,l0,:)), ntr, 1) == false); %trials with spikes in the window
n = numel(ok);
if n < 2
    return
end
Zs = Zs(:,:,ok);
Zs(isnan(Zs)) = 0; %a trial flat only at some shifts adds nothing there

%every pair's best lag: trial i at each shift against trial j at 0
if nargout > 3
    X = reshape(reshape(Zs(:,l0,:), nb_al, n)' * reshape(Zs, nb_al, nl*n), n, nl, n); % [j x shifts x i]
    [~,il] = max(X,[],2);
    pl = lagv(reshape(il, n, n))'; % [i x j]
    pl(1:n+1:end) = 0; %a trial with itself
    pairlag(ok,ok) = pl;
end

%consensus: one trial at a time takes the shift with the highest summed r with the others at their current shifts
cur = l0*ones(n,1); %each trial's shift, as a place in lagv
Wcur = reshape(Zs(:,l0,:), nb_al, n); % [bins x trials] each trial at its current shift
for npass = 1:maxpass
    changed = 0;
    for a = 1:n
        sc = Wcur' * Zs(:,:,a); % [trials x shifts] r of trial a at each shift with every trial at its current shift
        sc(a,:) = 0; %not with itself
        [~,il] = max(sum(sc,1));
        if il ~= cur(a)
            cur(a) = il;
            Wcur(:,a) = Zs(:,il,a);
            changed = changed + 1;
        end
    end
    if changed == 0
        conv = true;
        break
    end
end
s = lagv(cur)';
s = s - round(mean(s)); %no overall offset
sh(ok) = max(min(s, maxlag), -maxlag); %never past the loaded room
end


function [fval, tz] = trialcorr_file(W)
%trial correlation of one file's trials: W [trials x bins] each trial's rate in the window (aligned or not). Pearson r
%of every pair in Fisher z (kept within +/-0.9999; a trial without spikes stays NaN and is skipped), tz [trials x 1]
%each trial's mean z with the file's other trials, fval = the mean over the trials (= over the trial pairs). As tcz
C = corr(W');
C(C > 0.9999) = 0.9999; %not min/max: those turn a silent trial's NaN into +/-0.9999
C(C < -0.9999) = -0.9999;
Z = atanh(C);
Z(1:size(W,1)+1:end) = NaN; %no trial with itself
tz = mean(Z,2,'omitnan');
fval = mean(tz,'omitnan');
end
