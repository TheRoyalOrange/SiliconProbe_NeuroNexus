% NNx_StochRes_WhiskerOnlyEffects_multianimal.m
%
% Description: stochastic resonance (SR) across animals, part 1: does a whisker-only stimulus add NOISE to V1?
%   The SR idea: whisker-driven activity (from S1 or otherwise) adds noise to V1, and with a visual input that noise
%   can make the V1 signal better or bigger (ideally along an inverted U of noise level). Before testing that, this
%   part checks the precondition on the 'whisker' recordings: is V1 noisier after the whisker stimulus than before?
%   Pre (pre_ms) is compared with two post windows (post_ms: from 0 ms, and from 250 ms so the onset is left out),
%   on the V1 LFP (spontaneous spiking is too sparse for MUA), all kept V1 channels of each animal, two ways
%   (BOTH COMMENTED OUT FOR NOW, with their Pre vs Post stats, figures, report lines and the FA's filtered copy:
%   no clear Pre vs Post change; the time course + the stim-free null spectrum below are the focus):
%     1) factor analysis (FA): how much of each channel's trial-to-trial fluctuation is shared with the other
%        channels (% shared variance), and in how many dimensions (shared dimensionality). On the 2-100 Hz LFP
%        (48-52 Hz notched), fa_bin_ms bins, each trial's own mean taken out per window (NO ERP subtraction: there is
%        no stable whisker ERP in V1, and for SR any whisker-driven activity counts as noise; erp_frac reports how much
%        a trial-mean would have explained). The number of factors is picked by cross-validation (held-out whole
%        trials), then every window of an animal is fit with one common number so it doesn't confound the change.
%        Each window is z-scored on its own, so % shared is a fraction: a broadband rise of every channel's power
%        that keeps the same shared/private split shows up in the 1/f measures, not here.
%     2) the 1/f "noise floor": multitaper spectrum of the STORED (unfiltered) LFP of each window, a knee 1/f model
%        fit (offset, exponent, knee) with the rhythm bumps left out (two-pass fit), plus two model-free checks:
%        mean power over hf_hz (55-80 Hz, mostly background) and over lf_hz (3-45 Hz, total low-frequency power WITH
%        the rhythms, not a floor measure). hf - lf = a model-free tilt that cross-checks the fitted exponent.
%   Each animal is one value per measure (median over its kept channels), Pre vs each post window is tested across
%   animals (paired t-test and signrank). Animals differ in channel count (dimensionality grows with it), so only
%   each animal's own Pre -> Post change is compared, never levels between animals.
%   S1 link, step 1 (do_s1 = 1): the S1 LFP (probe index 2 of ProbeInfo, for now) is loaded for the same trials of
%   the same files, and its shanks are picked by eye per animal (each channel's trial mean in the probe layout), since
%   only some shanks sit in the right spot. Step 2: the S1 trials ranked by candidate response metrics (ERP negative
%   peak, 3-45 Hz power change from each trial's own pre-stim, and absolute 3-45 Hz power after the onset), how much the rankings agree, and each animal's mean TF
%   picture. Step 3: S1 vs V1 trial by trial (rank correlations, and per frequency of the 400-1400 ms % change, tested
%   against a stim-free null: the same steps on fake trials from the stim-free parts of the same trials, S1 and V1
%   always the same fake onset). The S1 sections sit at the end of the script, after the post-run report (they print
%   their own report_s1 / report_s1v1 / report_sp).
%   Last section (self-contained, its settings at the section top, needs the S1 sections): every trial of an animal
%   stacked a fixed uV apart, bandpassed, on the V1 channel (2nd kept channel of the highest ShankLabels.Light shank)
%   and the S1 channel with the most negative trial-mean peak; sliders for the animal and V1 / S1 / both.
%   Later parts (not here yet): the MUA SR measures (L vs LW response size / AUC, trial-to-trial correlation).
%
% Inputs:
%   User-set config (Setup section): mice, region, condis, tr_conditional_use, directories, windows (ms), filter,
%     FA and 1/f settings, time course, null, S1 (do_s1, s1_plot_ms, rk_*, tf_*), plot toggles
%   Typed in while running (do_s1 = 1): the S1 shanks to use per animal (inputdlg), then confirm or redo (questdlg)
%   <lfp_dir>\<animal>\<animal>-<stim>-LFP.mat, picked with uipickfiles (all animals at once), variables:
%     stim_lfp_stimchunks (double, trials x samples x channels) - LFP in uV, 1 kHz, stimulus onset at sample
%       stim_onset_lfp (5001), -5000 to +9999 ms (NNx_BaseAnalysis.m, pre_second = 5, post_second = 10);
%       lowpassed at 300 Hz in NNx_BaseAnalysis.m, no highpass
%     tr_keep (double, 1 x trials kept) - trial numbers (rows of stim_lfp_stimchunks)
%     tr_remove (double, 1 x trials kept) - 0/1 mask over tr_keep, 1 = bad trial
%     tr_remove_conditional (table, optional) - Name, TrialIdx (tr_keep values) per conditional trial set
%   <probeinfo_dir>\<animal>-ProbeInfo.mat, ProbeInfo fields:
%     .Areas (cell of char) - region name per probe
%     .ProbeMaps (cell {probes}) - [rows x shanks] raw channel IDs, 0 = no site, row 1 = top
%     .Ch_Remove (cell {probes}) - raw channel IDs left out
%     .ShankLabels (cell {probes}) - struct per probe, .Light (1 x shanks) score; the highest = the stacked-trial V1
%       shank (last section only; NNx_editProbeInfo_ChLabel_StimData.m)
%   Inferred data contracts (not stated upstream, flagged):
%     - channel index (dim 3) of stim_lfp_stimchunks = raw channel ID (true when ChanIds = 1:Chans)
%     - the 2000 ms before the stimulus are free of the previous trial's response
%     - files of one animal with the same stim (e.g. whisker and whisker_2) can be pooled as more trials
%     - (do_null) stimuli are >= 15 s apart (checked: ~20 s in the whisker files), so outside null_excl_ms the trial
%       holds no other stimulus; trial_ms matches what the files hold
%     - (do_s1) S1 = ProbeMaps{2} / Ch_Remove{2}, and dim 3 holds both probes' raw IDs (checked on 20261201-p10:
%       128 channels, probe 2 = IDs 65-128)
%     - (do_s1 + do_null) lfp_s1 holds the whole trial (t_lfp), since it is loaded with loadsamp(inkeep) like lfp_raw;
%       the S1 vs V1 null takes its fake trials from there
%     - (stacked trials) ShankLabels{V1 probe}.Light has one score per ProbeMaps column (shank)
%
% Outputs: saved to <save_directory>\StochRes_multi\StochRes_multi_whisker.mat in the last section (results only,
%   not lfp / lfp_raw), plus figures in <save_directory>\Figures_StochResMulti (plotsave = 1). Workspace variables:
%   settings (struct) - every Setup value + run_date
%   report (string, lines x 1) - the post-run summary, also printed at the end; run_notes (string) - problems found
%   mice (string, 1 x animals); win_names (string, 1 x windows) - "Pre","Post0","Post250"; winms (windows x 2) ms
%   filesused (string, files x 4) - animal, condition, file, trials left out by tr_conditional_use
%   ntrials (double, animals x 1) - good trials per animal (all its picked files pooled)
%   trinfo (cell {animals}) - (double, trials x 2) file number within the animal, trial (tr_keep value)
%   mouseProbe (animals x 1) - probe used; pmaps (cell {animals}) - its ProbeMaps [rows x shanks]
%   chanlist, chrow, chshank, chorder (cell {animals}) - (channels x 1) kept raw channel IDs (sorted), their
%     ProbeMaps row and shank, and the shank-by-shank top-to-bottom order
%   t_lfp (1 x samples) - ms of the stored copy's stretch (pre_ms(1) to the end of the last post window, widened to
%     tc_range_ms when do_tc = 1, the whole trial_ms when do_null = 1); t_fa - ms of the filtered FA copy's stretch
%     (FA copy commented out for now)
%   FA (per animal, per window; NOT MADE while the FA is commented out):
%     fa_shared (cell {animals}) - (channels x windows) % shared variance as a fraction (communality, 1 - psi)
%     fa_private (cell {animals}) - (channels x windows) private variance (psi), of z-scored data
%     fa_load (cell {animals}{windows}) - (channels x fa_q) varimax-rotated loadings
%     fa_dim (animals x windows) - shared dimensionality (eigenvalues of L*L' to reach fa_shared_frac)
%     fa_q (animals x 1) - the common number of factors; fa_qbest (animals x windows) - best by cross-validation
%     fa_qmax (animals x 1) - largest number tried (fa_maxq, or less if factoran allows fewer for few channels)
%     fa_cvll (cell {animals}) - (factors x windows) mean held-out log-likelihood per sample
%     fa_heywood (animals x windows) - channels whose private variance hit factoran's lower bound (% shared ~100%)
%     erp_frac (animals x windows) - share of LFP variance the trial mean explains; erp_chance (animals x 1) = 1/trials,
%       about what erp_frac is with no ERP at all
%   1/f (per animal, per window; NOT MADE while the 1/f floor is commented out):
%     spec_f (freqs x 1) - Hz, psd_hz range; flr_psd (cell {animals}) - (freqs x channels x windows) dB, trial
%       median of the linear power (the typical trial; a few burst trials can't pull it)
%     flr_q (cell {animals}) - (channels x 3 x windows) knee model [b sqrt(k) exponent] (log10 power)
%     flr_offset, flr_exp, flr_knee, flr_hf, flr_lf, flr_r2 (cell {animals}) - (channels x windows): offset (10*b,
%       dB), exponent, knee frequency (k^(1/exponent), Hz), mean dB over hf_hz, mean dB over lf_hz, fit R^2 (all
%       fit points, rhythms included, so strong rhythms lower it)
%   Time course (do_tc = 1; sliding tc_win_ms windows every tc_step_ms, descriptive, no tests):
%     tc_t (1 x times) - ms, window centres; tc_f (freqs x 1) - Hz, tc_hz range; tc_base (1 x times, logical) -
%       windows that lie fully inside pre_ms (the baseline in the pictures)
%     tc_psd (cell {animals}) - (freqs x channels x times) dB, trial-median multitaper spectrum (stored LFP)
%     tc_dlin (cell {animals}) - (freqs x channels x times) added power, linear: each trial's window power minus the
%       median of its own pre_ms windows, median over trials, as % of the median (over trials) pre-stim power
%     tc_hflin, tc_lflin (cell {animals}) - (channels x times) the same for the mean linear power over hf_hz / tc_lf_hz, %
%     tc_offset, tc_exp, tc_r2 (cell {animals}) - (channels x times): 1/f line WITHOUT a knee on tc_psd (offset
%       = dB at 1 Hz, exponent), R^2 of the line
%   Null spectrum (do_null = 1, needs do_tc = 1):
%     null_f (freqs x 1) - Hz (= tc_f); null_real (freqs x 1) - % added power over null_post_ms, mean over animals
%     null_real_an (animals x freqs) - each animal's (median over channels of the mean over the post windows)
%     null_spec (freqs x null_iter) - the same from stim-free fake trials (same steps); null_mid - its median
%     null_p (freqs x 1) - two-sided, uncorrected; null_thr - corrected distance (max statistic, 1 - null_alpha);
%     null_sig (freqs x 1, logical) - frequencies outside the null, corrected
%   S1 (do_s1 = 1; lfp_s1 itself is not saved, like lfp_raw):
%     lfp_s1 (cell {animals}) - (trials x t_lfp x kept S1 channels) uV, single, the same trials as lfp_raw
%     pmaps_s1, chanlist_s1, chrow_s1, chshank_s1 (cell {animals}) - probe 2's ProbeMaps, its kept raw channel IDs,
%       and their ProbeMaps row and shank
%     s1_shanks (cell {animals}) - (1 x shanks) the picked shanks (ProbeMaps columns)
%     s1_use (cell {animals}) - (channels x 1, logical) chanlist_s1 channels on the picked shanks
%   S1 trial ranking (do_s1 = 1; all on the picked channels, rank 1 = strongest):
%     rk_pkch (cell {animals}) - (rk_npkch x 1) raw IDs of the picked channels with the most negative trial-mean peak
%     t_rkerp (1 x samples) ms; rk_erp (cell {animals}) - (samples x trials) uV, each trial's mean over the rk_pkch
%       channels minus its own -100 to 0 ms mean, over s1_plot_ms
%     rk_peak, rk_peak_t (cell {animals}) - (trials x 1) most negative rk_erp value in rk_peak_ms (uV), its time (ms)
%     rk_f (freqs x 1) Hz; rk_psd (cell {animals}) - (freqs x trials) uV^2/Hz, multitaper over rk_psd_ms, channel mean
%     rk_psdpre (cell {animals}) - (freqs x trials) uV^2/Hz, the same over rk_pre_ms (each trial's own baseline)
%     rk_dlf (cell {animals}) - (trials x 1) uV^2/Hz, mean power over rk_lf_hz, post (rk_psd_ms) minus pre (rk_pre_ms)
%     rk_plf (cell {animals}) - (trials x 1) uV^2/Hz, absolute mean power over rk_lf_hz in rk_psd_ms (not baselined)
%     rk_order (cell {animals}) - (trials x 3) trial numbers (rows of lfp_s1) strongest first: peak, 3-45 Hz change, absolute 3-45 Hz
%     rk_rho (cell {animals}) - (3 x 3) Spearman between -peak, 3-45 Hz change and absolute 3-45 Hz power (+ = same order)
%     tf_t (1 x times) ms; tf_db (cell {animals}) - (tf_frex x times) dB, Morlet power, linear mean over the picked
%       channels and trials, as change from the pre_ms median (raw dB with tf_raw = 1)
%     report_s1 (string, lines x 1) - the S1 part of the report (picked shanks, ranking agreement, memory)
%   S1 vs V1 trial rankings (do_s1 = 1, needs do_tc = 1):
%     tc_trdlin (cell {animals}) - (freqs x channels x trials) single, %, each trial's added power (as tc_dlin) averaged
%       over the time course windows inside null_post_ms (tc_post)
%     v1rk_spec (cell {animals}) - (tc_f x trials) %, tc_trdlin median over the V1 channels
%     v1rk_inc (cell {animals}) - (trials x 4) %, v1rk_spec summed over each v1rk_bands range, 4th = the v1rk_sum rows added
%     v1rk_order (cell {animals}) - (trials x 4) trial numbers, largest increase first; v1rk_names (1 x 4)
%     rk_all (cell {animals}) - (trials x 7) S1 (-peak, 3-45 change, 3-45 absolute) then the 4 V1 values; rk_names_all
%     rk_rhoall, rk_pvall (cell {animals}) - (7 x 7) Spearman rho and p between every pair of rankings
%     s1v1_rho (animals x 3 x 4) - the S1 x V1 rho; s1v1_n, s1v1_meanrho (3 x 4) - animals, mean rho via Fisher z
%     s1v1_p, s1v1_psr, s1v1_pholm (3 x 4) - t-test and signrank of z vs 0, Holm-corrected t-test p (over the pairs)
%     report_s1v1 (string, lines x 1) - the S1 vs V1 part of the report
%   S1 vs V1 per frequency (do_s1 = 1, after the V1 ranking):
%     s1sp_spec (cell {animals}) - (tc_f x trials) %, each trial's 400-1400 ms % change (as tc_trdlin), median over the
%       picked S1 channels
%     sp_rho, sp_p (cell {animals}) - (tc_f x 1) Spearman S1 vs V1 (v1rk_spec) across trials, per frequency
%     sp_rhoall (animals x tc_f); sp_n, sp_meanrho (tc_f x 1) - animals, mean rho via Fisher z
%       (sp_pmean, sp_pholm, the t-test of z vs 0 + Holm: commented out, replaced by the stim-free null)
%     sp_hasnull (logical) - the null was run (do_null = 1); spuse (1 x animals used) - animals with a real rho
%     spn_rho (animals x tc_f x null_iter) - Spearman of the stim-free fake trials (same steps, one random fake onset per
%       trial, the same for S1 and V1); spn_p (animals x tc_f) - one-sided p of the real rho vs its own null
%     spn_obs, spn_mid (tc_f x 1) - Fisher z: the real mean over animals, the null median; spn_popnull (tc_f x
%       null_iter) - each draw's mean Fisher z over the same animals; spn_ppop (tc_f x 1) - one-sided p, uncorrected;
%       spn_thr - corrected z distance (max statistic, 1 - null_alpha); spn_sig (tc_f x 1, logical) - above the null
%     report_sp (string) - its report lines
%   Stacked trials (last section):
%     stk_v1ch, stk_s1ch (animals x 1) - raw channel IDs shown (NaN = animal left out); stk_notes (string) - why;
%     report_stk (string, lines x 1) - its report lines
%   Across animals (NOT MADE while the Pre vs Post stats are commented out):
%     am_vals (cell {measures}) - (animals x windows) per-animal values (channel medians; FA dim as is)
%     am_names, am_labels (string, 1 x measures) - measure keys and labels
%     stats_prepost (table) - Measure, Window, n_animals, median_pre, median_post, median_change, p_ttest, p_signrank
%
% Dependencies: NNx_BaseAnalysis*.m (LFP files, ProbeInfo); NNx_TrialRemove_Conditional(_callable).m (tr_remove
%   mask format, tr_remove_conditional sets); uipickfiles.m; Signal Processing Toolbox (butter, zp2sos, filtfilt,
%   dpss); Statistics Toolbox (factoran, ttest, signrank); MATLAB R2022a+ (clim, tiledlayout, boxchart).
%   The 1/f fit is the one in NNx_StochRes_MUA_singleanimal.m / NNx_LFPCorrelation_LvsLW.m.
%

%% Setup: Specify Animals, Conditions, and Analysis Info

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data? (exactly how their LFP file names start: <animal>-<stim>-LFP.mat)
mice = ["20260226-p12","20260411-p9", "20260423-p12",...
    "20261127-p11_1", "20261127-p11_2", "20261129-p11_1", "20261129-p11_2", "20261130-p9", "20261201-p10"];

%which probe should I analyze? (must match an entry of ProbeInfo.Areas for every mouse, or a probe number like "1")
region = "V1";

%which condition? (you'll pick its files next, every animal at once. Pick whisker_2 etc. too if you want those
%trials: the files of one animal are pooled)
condis = {'whisker'};

%leave out trials flagged under these conditional trial set names? (made with NNx_TrialRemove_Conditional.m,
%e.g. {"whisker_twitch_artifact"}). {} = no, only tr_remove
tr_conditional_use = {};

%where are the LFP and ProbeInfo files?
lfp_dir = 'E:\Roy\Processed Silicon Probe Data\LFP';
probeinfo_dir = 'E:\Roy\Processed Silicon Probe Data\ProbeInfo';

%Where should I, Matlab, put the results?
save_directory = 'C:\Users\rmissa\Desktop\StochRes_multi_test'; %results in \StochRes_multi, figures in \Figures_StochResMulti
% save_directory = 'E:\Roy\Processed Silicon Probe Data\StochRes';

%%%Windows%%%
stim_onset_lfp = 5001; %sample of stimulus onset (0 ms) in stim_lfp_stimchunks, 1 kHz
trial_ms = [-5000 10000]; %ms, what the LFP files hold around the stimulus (NNx_BaseAnalysis: 5 s before, 10 s after)
pre_ms = [-1300 -300]; %ms, the pre-stim window (the files hold 5000 ms pre-stim)
post_ms = [50 1050; 1050 2050]; %ms, the post-stim windows, one per row (2nd one skips the onset response)
win_names = ["Pre","Post50","Post1000"]; %names of pre + each post window, in that order
    %all windows need the same length (the spectra are compared bin by bin)

%%%Filtering (FA only, the 1/f spectra use the stored LFP)%%% (FA commented out for now: only line_hz is used)
filt_hz = [2 100]; %Hz, zero-phase Butterworth bandpass
line_hz = [48 52]; %Hz, mains line noise (50 Hz): notched for the FA, left out of the 1/f fit
filt_pad_ms = 1000; %ms of real data on each side for the filter to settle (cut off after)

%%%Factor analysis%%% (section commented out for now)
fa_bin_ms = 10; %ms, the LFP is averaged into bins this long (200 samples per trial per 2 s window)
fa_maxq = 10; %most factors tried (fewer if the animal has too few channels for factoran)
fa_kfold = 5; %cross-validation folds (whole trials held out) to pick the number of factors
fa_shared_frac = 0.95; %shared dimensionality = dimensions needed for this fraction of the shared variance

%%%1/f noise floor%%% (section commented out for now; hf_hz is still the time course's high band)
psd_nw = 2; %multitaper time-halfbandwidth (smooths each spectrum over +/- psd_nw/window length, 2 Hz for 2 s)
psd_hz = [3 250]; %Hz, the spectrum kept and the range the 1/f model is fit on (line_hz left out)
hf_hz = [55 80]; %Hz, model-free floor check: mean power here (above the line noise, mostly background)
lf_hz = [3 45]; %Hz, total low-frequency power (rhythms INCLUDED, not a floor measure)
r2_ok = 0.95; %fits with R^2 below this are counted in the table / report

%%%Time course (sliding windows, descriptive: where and when does V1 change? to choose the Pre / Post windows)%%%
%run the time course? (spectrum + 1/f background in short sliding windows, no tests)
do_tc = 1;
    % 0 = no
    % 1 = yes
tc_range_ms = [-2000 3000]; %ms, the first window starts here, the last one ends here
tc_win_ms = 500; %ms, window length
tc_step_ms = 100; %ms, step between windows
tc_nw = 2; %multitaper time-halfbandwidth (smooths each spectrum over +/- tc_nw/window length, 4 Hz for 500 ms)
tc_hz = [5 80]; %Hz, the spectrum kept + the range the 1/f line is fit on (no knee; line_hz left out)
tc_lf_hz = [5 45]; %Hz, low band power (rhythms INCLUDED); the high band is hf_hz

%%%Null spectrum (the summary figure: post-stim added power vs stim-free stretches of the same trials)%%%
%compare the post-stim added-power spectrum with a stim-free null? (needs do_tc = 1; keeps the whole trial in memory)
do_null = 1;
    % 0 = no
    % 1 = yes
null_post_ms = [400 1400]; %ms post stimulus, the stretch whose added-power spectrum is compared
null_excl_ms = [0 4000]; %ms, never used for the null (stimulus + its response); the null uses the rest of the trial
null_iter = 1000; %how many null spectra
null_alpha = 0.05; %frequencies outside the null, corrected over all frequencies (max statistic)

%%%S1 (probe 2, for the S1 vs V1 trial-by-trial analysis)%%%
%load the S1 probe (the 2nd probe in ProbeInfo) and pick its shanks by eye? (only some shanks sit in the right spot;
%you get one figure per animal and type in the shanks to use)
do_s1 = 1;
    % 0 = no
    % 1 = yes
s1_plot_ms = [-100 500]; %ms, the stretch of each channel's trial mean shown for the shank pick
%ranking the S1 trials (picked shanks only): which metric, and how much do the rankings agree?
rk_peak_ms = [0 200]; %ms, window for each trial's largest negative peak
rk_psd_ms = [400 1400]; %ms, window for each trial's spectrum (multitaper, psd_nw)
rk_lf_hz = [3 45]; %Hz, low band power
rk_pre_ms = [-1300 -300]; %ms, each trial's own baseline for the 3-45 Hz change (same length as rk_psd_ms)
rk_psd_hz = [3 80]; %Hz, the spectrum kept and shown in the example plots
rk_npkch = 3; %the negative peak uses only this many picked channels: those with the most negative trial-mean peak
rk_next = 1; %how many trials at each end (weakest / strongest) are averaged for the example plots
%mean TF picture of each animal (S1, picked shanks)
tf_frex = 1:80; %Hz, Morlet wavelet frequencies (wavelets as in NNx_BaseAnalysis / NNx_ITPC_PhaseReset_singleanimal)
tf_cycles = [3 5]; %wavelet cycles at the lowest / highest frequency (fewer cycles = better time resolution)
tf_plot_ms = [-500 2500]; %ms, TF picture range
tf_raw = 0;
    % 0 = dB change from the pre-stim baseline (pre_ms)
    % 1 = raw dB (1/f dominates, the change over time is hard to see)
%ranking the V1 trials (every kept V1 channel; needs do_tc = 1): each trial's 400-1400 ms % change per frequency
%(time course, null_post_ms windows), median over channels, summed over each range's frequencies
v1rk_bands = [8 20; 25 45; 3 45]; %Hz, one ranking per row
v1rk_sum = [1 2]; %rows of v1rk_bands added together for the 4th ranking (8-20 + 25-45)

%%%Statistics (across animals)%%% (section commented out for now)
min_animals = 3; %fewest animals for a Pre vs Post test

%%%Plotting details%%%
%each animal, channel by channel? (probe maps, loadings, CV curves, paired channel lines, the spectra; a slider steps
%through the animals) look at these before trusting the pooled numbers
plot_peranimal = 1; %(section commented out for now)
    % 0 = no
    % 1 = yes
%factor analysis across animals? (box and whiskers + the results table)
plot_fa = 1; %(section commented out for now)
%noise floor across animals? (box and whiskers + the results table)
plot_floor = 1; %(section commented out for now)
%time course pictures? (grand average, each animal, each channel's frequency x time map; needs do_tc = 1)
plot_tc = 1;
%colour each animal's points? (otherwise all white)
color_animals = 1;
%save the figures?
plotsave = 0;

rng_seed = 1; %fixes the cross-validation folds, so a re-run gives the same numbers

%%%nothing else to fill in%%%


%% Data PreProcessing: windows and bookkeeping

%windows in one list (pre first), and the stretch of each trial to load
mice = string(mice); %string array, easier to compare
nmice = numel(mice);
ncond = numel(condis);
winms = [pre_ms; post_ms]; % [windows x 2] ms
nwin = size(winms,1);
if numel(win_names) ~= nwin
    error('win_names needs one name for the pre window and each post window')
end
fs = 1000; %Hz, LFP sampling rate (the spectra)
winlen = winms(:,2) - winms(:,1); %ms = samples at 1 kHz
if numel(unique(winlen)) ~= 1
    error('All windows (pre_ms and every post_ms row) need the same length')
end

%what's kept: the filtered FA copy only its windows (pre start to the last post end); the stored copy those, the time
%course stretch, and with do_null the whole trial. What's loaded: that plus the filter padding on both sides (as far
%as the files go)
fa_keep_ms = [winms(1,1) max(winms(:,2))]; %ms, the FA stretch
keep_ms = fa_keep_ms; %ms, the stored copy's stretch
if do_tc == 1
    keep_ms = [min(keep_ms(1), tc_range_ms(1)) max(keep_ms(2), tc_range_ms(2))]; %also covers the time course
end
if do_null == 1
    keep_ms = trial_ms; %the whole trial (the null draws its fake trials from the stim-free parts)
end
load_ms = [max(min(keep_ms(1), fa_keep_ms(1) - filt_pad_ms), trial_ms(1)), ...
    min(max(keep_ms(2), fa_keep_ms(2) + filt_pad_ms), trial_ms(2))]; %ms
loadsamp = stim_onset_lfp + (load_ms(1):load_ms(2)-1); %samples of stim_lfp_stimchunks
t_load = load_ms(1):load_ms(2)-1; %ms of each loaded sample
inkeep = find(t_load >= keep_ms(1) & t_load < keep_ms(2)); %where the stored copy's stretch sits in the loaded one
infa = find(t_load >= fa_keep_ms(1) & t_load < fa_keep_ms(2)); %and the FA stretch
t_lfp = t_load(inkeep); % [1 x samples] ms, 0 = stimulus onset (stored copy, lfp_raw)
t_fa = t_load(infa); % [1 x samples] ms (filtered FA copy, lfp)
winidx = cell(1,nwin); %{windows} samples of each window within t_lfp (spectra)
winidx_fa = cell(1,nwin); %{windows} samples of each window within t_fa (FA)
for w = 1:nwin
    winidx{w} = find(t_lfp >= winms(w,1) & t_lfp < winms(w,2));
    winidx_fa{w} = find(t_fa >= winms(w,1) & t_fa < winms(w,2));
end

run_notes = strings(0,1); %problems for the report at the end


%% Data Extraction: pick the LFP files (all animals at once)

%one file picker per condition, every animal's files at once
superCondis_dir = cell(1,ncond);
for con = 1:ncond
    superCondis_dir{con} = uipickfiles('FilterSpec',lfp_dir,'Prompt',['Choose ' condis{con} ' LFP files (all animals)'],'REFilter','-LFP\.mat$');
    if iscell(superCondis_dir{con}) == false
        error(['No files picked for ' condis{con}])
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
            error(['Condition ' condis{con} ': file "' fname '" matches ' num2str(numel(m)) ' of the listed mice (needs exactly 1)'])
        end
        condiFileMice{con}(file) = m;
    end
end


%% Data Extraction: each animal's probe and kept channels (ProbeInfo)

%load each animal's ProbeInfo, find the probe of the region, and its kept channels (probe minus Ch_Remove)
mouseProbe = zeros(nmice,1); %probe index used per animal
pmaps = cell(1,nmice); %{animals} [rows x shanks] raw channel IDs, 0 = no site
chanlist = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
chrow = cell(1,nmice); %{animals} ProbeMaps row of each kept channel
chshank = cell(1,nmice); %{animals} ProbeMaps column (shank)
chorder = cell(1,nmice); %{animals} channel order shank by shank, top to bottom (for the loadings)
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


%% Data Extraction: load the good trials of every file (V1 LFP, filtered copy for the FA + stored copy for the spectra)

%commented out for now: the filtered copy is only for the FA (commented out too)
% %filters: bandpass + line noise notch, second-order sections (stable at low cutoffs), run forward and backward
% [z,p,k] = butter(2, filt_hz/(1000/2), 'bandpass');
% [bp_sos,bp_g] = zp2sos(z,p,k);
% [z,p,k] = butter(2, line_hz/(1000/2), 'stop');
% [ln_sos,ln_g] = zp2sos(z,p,k);
%
% lfp = cell(1,nmice); %{animals} [trials x t_fa x kept channels] uV, 2-100 Hz + notch (FA), single
lfp_raw = cell(1,nmice); %{animals} the same trials as stored, no filter (1/f spectra), single
trinfo = cell(1,nmice); %{animals} [trials x 2] file number within the animal, trial (tr_keep value)
filesused = strings(0,4); %animal, condition, file, trials left out by tr_conditional_use (for the report)
filenum = zeros(nmice,1); %files loaded so far per animal

tic
for con = 1:ncond
    for file = 1:numel(superCondis_dir{con})
        m = condiFileMice{con}(file);
        [~,fname] = fileparts(superCondis_dir{con}{file});
        disp(['Loading: ' fname])
        d = load(superCondis_dir{con}{file},'stim_lfp_stimchunks','tr_keep','tr_remove');
        if numel(d.tr_remove) ~= numel(d.tr_keep)
            error([fname ': tr_remove is not a 0/1 mask over tr_keep (old format). Run the file through NNx_TrialRemove_Conditional first'])
        end
        if loadsamp(1) < 1 || loadsamp(end) > size(d.stim_lfp_stimchunks,2)
            error([fname ': the windows + filter padding run off the end of the trials (' num2str(size(d.stim_lfp_stimchunks,2)) ' samples)'])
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
        dat = d.stim_lfp_stimchunks(trs, loadsamp, chanlist{m}); %[good trials x loaded samples x kept channels] uV
        clear d

        %the stored copy for the spectra (no filter, just the kept stretch)
        lfp_raw{m} = cat(1, lfp_raw{m}, single(dat(:,inkeep,:)));

        %commented out for now: the filtered copy is only for the FA (commented out too)
        % %the filtered copy for the FA: bandpass, then notch, on the padded stretch, then the padding cut off
        % [ntr,nsamp,nch] = size(dat);
        % X = reshape(permute(dat,[2 1 3]), nsamp, []); %[samples x (trials*channels)], filtfilt works down columns
        % X = filtfilt(bp_sos, bp_g, X);
        % X = filtfilt(ln_sos, ln_g, X);
        % dat = permute(reshape(X, nsamp, ntr, nch), [2 1 3]); %back to [trials x samples x channels]
        % clear X
        % lfp{m} = cat(1, lfp{m}, single(dat(:,infa,:))); %pool the files of the same animal (FA stretch only)

        filenum(m) = filenum(m) + 1;
        trinfo{m} = cat(1, trinfo{m}, [repmat(filenum(m),numel(trs),1) trs]);
        filesused(end+1,:) = [mice(m) string(condis{con}) string(superCondis_dir{con}{file}) string(nexcl)]; %#ok<SAGROW>
        clear dat
    end
end
elapsed_time = toc;
fprintf('loading execution time: %.2f seconds\n', elapsed_time);

%trial counts, and animals without any files
ntrials = zeros(nmice,1);
for m = 1:nmice
    ntrials(m) = size(lfp_raw{m},1);
    if ntrials(m) == 0
        run_notes(end+1) = mice(m) + ": no trials (no file picked?), left out of everything"; %#ok<SAGROW>
    end
end


%% Data Analysis: factor analysis, Pre vs Post (V1 LFP, every kept channel)
%{
%commented out for now: FA and the 1/f floor showed no clear Pre vs Post change, the time course + null spectrum
%are the focus. To bring it back, uncomment it together with the other FA / 1/f sections

%Per animal and window: the filtered LFP in fa_bin_ms bins, each trial's own mean per channel taken out (its DC
%offset, so offsets that differ between trials don't look shared), samples = bins x trials, z-scored per channel.
%  1) how many factors: fa_kfold-fold cross-validation over whole trials (bins of one trial are alike, holding out
%     single bins would leak), factoran on the training trials' correlation matrix, scored by the Gaussian
%     log-likelihood of the held-out trials under Lambda*Lambda' + Psi. Best = highest mean held-out log-likelihood
%  2) every window of the animal refit on all its trials with ONE common number (the largest best number of its
%     windows), so a change in the number of factors can't make post look more shared
%  3) % shared = 1 - psi per channel (z-scored data), shared dimensionality = eigenvalues of Lambda*Lambda' needed
%     for fa_shared_frac of the shared variance
disp('FA: Factor analysis, Pre vs Post')
tic

fa_cvll = cell(1,nmice); %{animals} [factors x windows] mean held-out log-likelihood per sample
fa_qbest = nan(nmice,nwin); %best number of factors per window (cross-validation)
fa_qmax = zeros(nmice,1); %most factors tried per animal
fa_q = nan(nmice,1); %the common number of factors per animal
fa_shared = cell(1,nmice); %{animals} [channels x windows] fraction of variance shared
fa_private = cell(1,nmice); %{animals} [channels x windows] private variance (psi)
fa_load = cell(1,nmice); %{animals}{windows} [channels x fa_q] loadings (varimax)
fa_dim = nan(nmice,nwin); %shared dimensionality
erp_frac = nan(nmice,nwin); %share of the variance the trial mean explains
erp_chance = nan(nmice,1); %1/trials, about erp_frac with no ERP at all
fa_opts = statset('MaxIter',2000,'MaxFunEvals',4000); %more room than the default so fits finish
fa_heywood = zeros(nmice,nwin); %channels whose private variance hit factoran's lower bound in the final fits (in the report)
facwarn = {'stats:factoran:IterLimit','stats:factoran:EvalLimit','stats:factoran:ZeroVariance', ...
    'stats:factoran:ZeroDF','stats:factoran:ZeroVarianceSignificance','stats:factoran:NoSignificance'};
for i = 1:numel(facwarn)
    warning('off',facwarn{i}) %quiet mid-run (too many factors in a cross-validation try is normal); final fits are counted in fa_heywood
end
nbin = floor(winlen(1) / fa_bin_ms); %bins per trial per window
rng(rng_seed)
for m = 1:nmice
    ntr = ntrials(m);
    nch = numel(chanlist{m});
    if ntr < fa_kfold
        run_notes(end+1) = mice(m) + ": " + ntr + " trials, fewer than fa_kfold, no factor analysis"; %#ok<SAGROW>
        continue
    end
    disp(['FA: ' char(mice(m)) ' (' num2str(nch) ' channels, ' num2str(ntr) ' trials)'])

    %most factors factoran takes for this many channels ((channels - q)^2 >= channels + q), up to fa_maxq
    qmax = 0;
    while qmax < fa_maxq && (nch - (qmax+1))^2 >= nch + (qmax+1)
        qmax = qmax + 1;
    end
    fa_qmax(m) = qmax;
    fold = mod(randperm(ntr), fa_kfold)' + 1; %[trials x 1] each trial's fold, about equal sizes
    rowtr = repelem((1:ntr)', nbin); %[samples x 1] which trial each sample (row) is from
    rowfold = fold(rowtr); %and its fold
    erp_chance(m) = 1/ntr;

    Ywin = cell(1,nwin); %{windows} [samples x channels] the binned samples, kept for the final fits
    fa_cvll{m} = nan(qmax,nwin);
    for w = 1:nwin
        %bin the window: [trials x fa_bin_ms x bins x channels] -> mean over the samples of each bin
        X = double(lfp{m}(:, winidx_fa{w}(1:nbin*fa_bin_ms), :)); %[trials x samples x channels] uV
        Xb = reshape(mean(reshape(X, ntr, fa_bin_ms, nbin, nch), 2), ntr, nbin, nch); %[trials x bins x channels]
        Xb = Xb - mean(Xb,2); %each trial's own mean (DC offset) per channel out, NOT the ERP

        %the ERP check: how much of the variance the trial mean would explain (reported, not taken out)
        erp = mean(Xb,1); %[1 x bins x channels]
        erp_frac(m,w) = ntr * sum(erp.^2,'all') / sum(Xb.^2,'all');

        %samples = bins of trial 1, then trial 2, ... (so whole trials can be held out)
        Ywin{w} = reshape(permute(Xb,[2 1 3]), nbin*ntr, nch); %[samples x channels]

        %each fold's training covariance and held-out samples, made once (they don't depend on the number of factors)
        Ctr = cell(1,fa_kfold); %{folds} [channels x channels] training correlation
        Zte = cell(1,fa_kfold); %{folds} [held-out samples x channels]
        ntrain = zeros(1,fa_kfold);
        for kf = 1:fa_kfold
            train = rowfold ~= kf;
            mu = mean(Ywin{w}(train,:),1);
            sd = std(Ywin{w}(train,:),0,1);
            Ctr{kf} = cov((Ywin{w}(train,:) - mu) ./ sd); %z-scored with the training trials' mean and SD
            Zte{kf} = (Ywin{w}(train == false,:) - mu) ./ sd; %held-out trials, the same scaling
            ntrain(kf) = sum(train);
        end

        %cross-validated log-likelihood of each number of factors
        for q = 1:qmax
            ll = zeros(fa_kfold,1);
            for kf = 1:fa_kfold
                [L,psi] = factoran(Ctr{kf}, q, 'Xtype','covariance', 'Nobs',ntrain(kf), 'Rotate','none', 'OptimOpts',fa_opts);
                R = chol(L*L' + diag(psi)); %the model covariance, S = R'*R
                ll(kf) = -0.5*(nch*log(2*pi) + 2*sum(log(diag(R))) + mean(sum((Zte{kf}/R).^2,2))); %mean log-likelihood per held-out sample
            end
            fa_cvll{m}(q,w) = mean(ll);
        end
        [~,fa_qbest(m,w)] = max(fa_cvll{m}(:,w));
    end

    %refit every window on all its trials with the common number of factors
    fa_q(m) = max(fa_qbest(m,:));
    fa_shared{m} = nan(nch,nwin);
    fa_private{m} = nan(nch,nwin);
    fa_load{m} = cell(1,nwin);
    for w = 1:nwin
        Z = (Ywin{w} - mean(Ywin{w},1)) ./ std(Ywin{w},0,1);
        [L,psi] = factoran(cov(Z), fa_q(m), 'Xtype','covariance', 'Nobs',size(Z,1), 'OptimOpts',fa_opts); %varimax (default), easier loadings to read
        fa_shared{m}(:,w) = 1 - psi; %communality = % shared (z-scored data)
        fa_private{m}(:,w) = psi;
        fa_load{m}{w} = L;
        fa_heywood(m,w) = sum(psi <= 0.0051); %at factoran's lower bound (Delta 0.005): a channel the factors claim entirely

        %shared dimensionality: dimensions of the shared covariance needed for fa_shared_frac of it
        ev = sort(eig(L*L'),'descend');
        ev(ev < 0) = 0; %rounding
        fa_dim(m,w) = find(cumsum(ev)/sum(ev) >= fa_shared_frac, 1);
    end
    clear X Xb Ywin Z Ctr Zte
end
for i = 1:numel(facwarn)
    warning('on',facwarn{i})
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);
%}



%Now beginning the 1/f noise floor

%% Data Analysis: 1/f noise floor, Pre vs Post (stored V1 LFP, every kept channel)
%{
%commented out for now: FA and the 1/f floor showed no clear Pre vs Post change, the time course + null spectrum
%are the focus. To bring it back, uncomment it together with the other FA / 1/f sections

%Per channel and window: multitaper spectrum (psd_nw, Slepian tapers) of each trial's window, each trial's mean taken
%out, averaged over the trials -> dB. The window is used exactly (no extra data on the sides: a spectrum has no time
%axis to cut the extra back off); the tapers fade both ends to zero, which stops the edge leakage. Zero-padding to
%nfft only sets the frequency grid.
%Then each channel's 1/f background (knee model, as NNx_LFPCorrelation_LvsLW.m / the single-animal StochRes script):
%log10 power = b - log10(k + f^exponent), first on every point, then again on only the points at or under that first
%fit (so the rhythm bumps don't drag it up), line_hz left out. And the two model-free checks over hf_hz and lf_hz
disp('Floor: 1/f noise floor, Pre vs Post')
tic

%multitaper tapers, made once (all windows are the same length), and the frequencies kept
fs = 1000; %Hz
nwsamp = winlen(1); %samples per window
ntap = 2*psd_nw - 1;
tapers = dpss(nwsamp, psd_nw, ntap); % [window samples x tapers]
nfft = 2^nextpow2(nwsamp);
f_all = (0:nfft/2)' * fs/nfft; %Hz
fkeep = f_all >= psd_hz(1) & f_all <= psd_hz(2);
spec_f = f_all(fkeep); % [freqs x 1] Hz
nf = numel(spec_f);
notline = true(nf,1); %frequencies the background is fit on
for b = 1:size(line_hz,1)
    notline(spec_f >= line_hz(b,1) & spec_f <= line_hz(b,2)) = false;
end
fitf = spec_f(notline);
hfmask = spec_f >= hf_hz(1) & spec_f <= hf_hz(2) & notline; %the model-free ranges (line noise out)
lfmask = spec_f >= lf_hz(1) & spec_f <= lf_hz(2) & notline;

%the knee 1/f model and its two-pass fit (the same as the single-animal StochRes script)
apmodel = @(q,f) q(1) - log10(q(2)^2 + f.^q(3)); %knee 1/f model, log10 power; q = [b sqrt(k) exponent], k = q(2)^2 >= 0
fitopts = optimset('Display','off','MaxFunEvals',3000,'MaxIter',3000);
apfit1 = @(lp,q0) fminsearch(@(q) sum((lp - apmodel(q,fitf)).^2), q0, fitopts); %fit every point
aprefit = @(lp,q1) fminsearch(@(q) sum((lp - apmodel(q,fitf)).^2 .* (lp - apmodel(q1,fitf) <= 0)), q1, fitopts); %refit on the points on or under the first fit q1
apstart = @(c,lp) [lp(end) + log10(8^(-c(1)) + fitf(end)^(-c(1))), sqrt(8^(-c(1))), -c(1)]; %start from a straight line (c = polyfit of log-log): knee at 8 Hz, top end lined up

flr_psd = cell(1,nmice); %{animals} [freqs x channels x windows] dB, median over trials
flr_q = cell(1,nmice); %{animals} [channels x 3 x windows] knee model b, sqrt(k), exponent
flr_offset = cell(1,nmice); %{animals} [channels x windows] 10*b, dB
flr_exp = cell(1,nmice); %{animals} [channels x windows] exponent (bigger = steeper)
flr_knee = cell(1,nmice); %{animals} [channels x windows] knee frequency, Hz
flr_hf = cell(1,nmice); %{animals} [channels x windows] mean dB over hf_hz
flr_lf = cell(1,nmice); %{animals} [channels x windows] mean dB over lf_hz
flr_r2 = cell(1,nmice); %{animals} [channels x windows] fit R^2 on every fit point
for m = 1:nmice
    ntr = ntrials(m);
    nch = numel(chanlist{m});
    if ntr == 0
        continue
    end
    disp(['Floor: ' char(mice(m))])

    %spectra, channel by channel (small pieces, easy on memory)
    flr_psd{m} = nan(nf,nch,nwin);
    for w = 1:nwin
        for ch = 1:nch
            X = double(lfp_raw{m}(:,winidx{w},ch))'; %[window samples x trials] uV
            X = X - mean(X,1); %each trial's own mean out
            P = zeros(nfft/2+1, ntr);
            for j = 1:ntap
                Y = fft(X .* tapers(:,j), nfft);
                P = P + abs(Y(1:nfft/2+1,:)).^2;
            end
            P = P / ntap / fs; %one-sided power spectral density (same scaling as pmtm), uV^2/Hz
            P(2:end-1,:) = 2*P(2:end-1,:);
            flr_psd{m}(:,ch,w) = 10*log10(median(P(fkeep,:),2)); %dB of the trial-median power (the typical trial; a few burst trials can't pull it)
        end
    end

    %the 1/f fits and the model-free checks
    flr_q{m} = nan(nch,3,nwin);
    flr_r2{m} = nan(nch,nwin);
    for w = 1:nwin
        for ch = 1:nch
            lp = flr_psd{m}(notline,ch,w) / 10; %log10 power
            if all(isfinite(lp)) == false %flat / missing channel stays NaN
                continue
            end
            q = aprefit(lp, apfit1(lp, apstart(polyfit(log10(fitf),lp,1),lp)));
            flr_q{m}(ch,:,w) = q;
            flr_r2{m}(ch,w) = 1 - sum((lp - apmodel(q,fitf)).^2) / sum((lp - mean(lp)).^2);
        end
    end
    flr_offset{m} = 10 * reshape(flr_q{m}(:,1,:), nch, nwin); %dB
    flr_exp{m} = reshape(flr_q{m}(:,3,:), nch, nwin);
    flr_knee{m} = abs(reshape(flr_q{m}(:,2,:), nch, nwin)).^(2 ./ flr_exp{m}); %k^(1/exponent), Hz (k = sqrt(k)^2, sign doesn't matter)
    flr_knee{m}(flr_exp{m} <= 0) = NaN; %no knee frequency without a falling spectrum
    flr_hf{m} = reshape(mean(flr_psd{m}(hfmask,:,:),1), nch, nwin);
    flr_lf{m} = reshape(mean(flr_psd{m}(lfmask,:,:),1), nch, nwin);
end
clear X P Y
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);
%}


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
    tc_post = tc_starts >= null_post_ms(1) & tc_starts + tc_win_ms <= null_post_ms(2); %windows fully inside null_post_ms (400-1400 ms, kept per trial for the V1 ranking)

    tc_psd = cell(1,nmice); %{animals} [freqs x channels x times] dB, median over trials (the 1/f line is fit on it)
    tc_dlin = cell(1,nmice); %{animals} [freqs x channels x times] added power (linear, trial minus its own pre_ms, median over trials), % of median pre-stim power
    tc_trdlin = cell(1,nmice); %{animals} [freqs x channels x trials] the same % change for each trial, mean over the tc_post windows
    tc_hflin = cell(1,nmice); %{animals} [channels x times] the same for the mean linear power over hf_hz, %
    tc_lflin = cell(1,nmice); %{animals} [channels x times] the same over tc_lf_hz, %
    tc_bandmask = [tc_hfmask tc_lfmask]; % [freqs x 2] the two bands (line noise out)
    tc_offset = cell(1,nmice); %{animals} [channels x times] the line's power at 1 Hz, dB
    tc_exp = cell(1,nmice); %{animals} [channels x times] exponent (minus the slope, bigger = steeper)
    tc_r2 = cell(1,nmice); %{animals} [channels x times] R^2 of the line on every fit point
    for m = 1:nmice
        ntr = ntrials(m);
        nch = numel(chanlist{m});
        if ntr == 0
            continue
        end
        disp(['Time course: ' char(mice(m))])

        %spectra, channel by channel, window by window
        tc_psd{m} = nan(tc_nf,nch,ntc);
        tc_dlin{m} = nan(tc_nf,nch,ntc);
        tc_trdlin{m} = zeros(tc_nf,nch,ntr,'single');
        tc_hflin{m} = nan(nch,ntc);
        tc_lflin{m} = nan(nch,ntc);
        for ch = 1:nch
            PtrL = zeros(tc_nf,ntr,ntc,'single'); %[freqs x trials x times] uV^2/Hz, every trial's own window spectra
            for it = 1:ntc
                X = double(lfp_raw{m}(:, t_lfp >= tc_starts(it) & t_lfp < tc_starts(it) + tc_win_ms, ch))'; %[window samples x trials] uV
                X = X - mean(X,1); %each trial's own mean out
                P = zeros(tc_nfft/2+1, ntr);
                for j = 1:tc_ntap
                    Y = fft(X .* tc_tapers(:,j), tc_nfft);
                    P = P + abs(Y(1:tc_nfft/2+1,:)).^2;
                end
                P = P / tc_ntap / fs; %one-sided power spectral density, uV^2/Hz
                P(2:end-1,:) = 2*P(2:end-1,:);
                tc_psd{m}(:,ch,it) = 10*log10(median(P(tc_fkeep,:),2)); %dB of the trial-median power (the typical trial)
                PtrL(:,:,it) = P(tc_fkeep,:);
            end

            %added power, linear (uV^2/Hz): each trial minus its own pre-stim (median of its pre_ms windows), median
            %over trials, as % of the typical pre-stim power (median over trials, one number per frequency or band)
            trbaseL = median(PtrL(:,:,tc_base),3); % [freqs x trials]
            tc_dlin{m}(:,ch,:) = 100 * median(PtrL - trbaseL, 2) ./ median(trbaseL, 2);
            tc_trdlin{m}(:,ch,:) = reshape(100 * mean(PtrL(:,:,tc_post) - trbaseL, 3) ./ median(trbaseL, 2), tc_nf, 1, ntr); %each trial, 400-1400 ms
            for b = 1:2
                bandL = mean(PtrL(tc_bandmask(:,b),:,:),1); % [1 x trials x times] mean linear power over the band
                bandbase = median(bandL(:,:,tc_base),3); % [1 x trials]
                bandadd = 100 * median(bandL - bandbase, 2) / median(bandbase); % [1 x 1 x times] %
                if b == 1
                    tc_hflin{m}(ch,:) = bandadd(:);
                else
                    tc_lflin{m}(ch,:) = bandadd(:);
                end
            end
        end

        %the 1/f line of each channel and window: every point, then only the points on or under that first line
        tc_offset{m} = nan(nch,ntc);
        tc_exp{m} = nan(nch,ntc);
        tc_r2{m} = nan(nch,ntc);
        for ch = 1:nch
            for it = 1:ntc
                lp = tc_psd{m}(tc_notline,ch,it) / 10; %log10 power
                c = polyfit(tc_logf, lp, 1); %first pass, every point
                under = lp - polyval(c, tc_logf) <= 0;
                c = polyfit(tc_logf(under), lp(under), 1); %second pass, the rhythm bumps left out
                tc_offset{m}(ch,it) = 10*c(2); %dB at 1 Hz (log10 f = 0)
                tc_exp{m}(ch,it) = -c(1);
                tc_r2{m}(ch,it) = 1 - sum((lp - polyval(c,tc_logf)).^2) / sum((lp - mean(lp)).^2);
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
%the post windows; median over channels; mean over animals = one null spectrum, null_iter times. The window spectra
%are made once (every 500 ms window on the tc_step_ms grid in the stim-free parts), the iterations only pick windows.
%Test: per frequency, how far the real spectrum is from the null median; corrected over all frequencies with the
%max statistic (each null spectrum's largest distance over frequencies; its 1 - null_alpha percentile = null_thr)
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

    %the real spectrum: per animal, mean of tc_dlin over the post windows, median over channels
    null_f = tc_f; % [freqs x 1] Hz
    nulluse = find(ntrials > 0)'; %animals with data
    null_real_an = nan(nmice,tc_nf); %[animals x freqs] % added
    for m = nulluse
        realpost = ismember(tc_starts, post_st);
        null_real_an(m,:) = median(mean(tc_dlin{m}(:,:,realpost),3),2,'omitnan')';
    end
    null_real = mean(null_real_an,1,'omitnan')'; % [freqs x 1] mean over animals

    %each animal's window spectra (linear) and every fake onset's baseline (median of its baseline windows), made once
    PLr = cell(1,nmice); %{animals} [(freqs*channels) x (trials*windows)] uV^2/Hz, column = trial + (window-1)*trials
    Br = cell(1,nmice); %{animals} [(freqs*channels) x (trials*fake onsets)] the baselines, column = trial + (onset-1)*trials
    for m = nulluse
        ntr = ntrials(m);
        nch = numel(chanlist{m});
        PL = zeros(tc_nf,nch,ntr,nw,'single'); %[freqs x channels x trials x windows]
        for ch = 1:nch
            for iw = 1:nw
                X = double(lfp_raw{m}(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms, ch))'; %[window samples x trials] uV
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
    clear PL B X P Y

    %the null spectra: every animal draws one fake onset per real trial, then the real steps
    null_spec = nan(tc_nf,null_iter); % [freqs x iterations] % added, mean over animals
    for it = 1:null_iter
        disp(num2str(it));
        itspec = nan(nmice,tc_nf);
        for m = nulluse
            ntr = ntrials(m);
            nch = numel(chanlist{m});
            pick = randi(nt0, ntr, 1); %each trial's fake onset
            bas = Br{m}(:, (1:ntr)' + (pick-1)*ntr); % [(freqs*channels) x trials] each fake trial's baseline
            den = median(bas,2); %typical baseline power
            addm = zeros(tc_nf*nch,1);
            for k = 1:npost
                pw = PLr{m}(:, (1:ntr)' + (pidx(pick,k)-1)*ntr); % [(freqs*channels) x trials] that post window
                addm = addm + 100 * median(pw - bas, 2) ./ den / npost; %mean over the post windows
            end
            itspec(m,:) = median(reshape(addm, tc_nf, nch),2,'omitnan')'; %median over channels
        end
        null_spec(:,it) = mean(itspec,1,'omitnan')';
    end
    clear PLr Br

    %the test: distance from the null median, corrected over frequencies by the largest distance of each null spectrum
    null_mid = median(null_spec,2); % [freqs x 1]
    null_p = (1 + sum(abs(null_spec - null_mid) >= abs(null_real - null_mid), 2)) / (null_iter + 1); % [freqs x 1] two-sided, uncorrected
    null_thr = prctile(max(abs(null_spec - null_mid),[],1), 100*(1 - null_alpha)); %% added
    null_sig = abs(null_real - null_mid) > null_thr; % [freqs x 1] outside the null, corrected
    if nt0 < 10
        run_notes(end+1) = "Null: only " + nt0 + " possible fake onsets per trial (null_excl_ms / trial_ms leave little stim-free time)";
    end
    elapsed_time = toc;
    fprintf('null execution time: %.2f seconds\n', elapsed_time);
end


%% Data Visualization: each animal, channel by channel (before any pooling)
%{
%commented out for now: FA and the 1/f floor showed no clear Pre vs Post change, the time course + null spectrum
%are the focus. To bring it back, uncomment it together with the other FA / 1/f sections

%Three figures, a slider steps through the animals (one panel each), to get a feel for each animal before the
%numbers get pooled: the factor analysis, the noise floor, and every channel's spectrum. Maps are the probe layout
%(rows = depth, columns = shanks, grey = removed or no site). Colour limits are shared by all animals, so the
%panels compare by colour; changes (Post - Pre) are blue-white-red centred on 0. Nothing here is tested
if plot_peranimal == 1
    disp('Per animal: Making some pictures for you')
    if plotsave == 1 && isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    wincols = [0.45 0.45 0.45; 0.85 0.10 0.10; 0.93 0.55 0.10]; %Pre grey, then one colour per post window
    wincols = wincols(1 + mod(0:nwin-1, size(wincols,1)),:);
    useanimals = find(ntrials > 0 & fa_q > 0)'; %animals with results

    %shared colour limits over all animals: % shared, and the change maps
    allsh = cat(1, fa_shared{useanimals}); %[all channels x windows]
    lim_sh = [min(allsh(:)) max(allsh(:))];
    lim_dsh = max(max(abs(allsh(:,2:end) - allsh(:,1)),[],'all'), eps); %(eps: never a zero-width colour range)
    flrmeas = {flr_offset, flr_exp, flr_hf, flr_lf}; %the per-channel floor measures mapped
    flrnames = ["offset (dB)","exponent","55-80 Hz power (dB)","3-45 Hz power (dB)"];
    flrnames(3) = hf_hz(1) + "-" + hf_hz(2) + " Hz power (dB)";
    flrnames(4) = lf_hz(1) + "-" + lf_hz(2) + " Hz power (dB, rhythms incl.)";
    lim_dfl = zeros(1,numel(flrmeas));
    for i = 1:numel(flrmeas)
        allv = cat(1, flrmeas{i}{useanimals});
        lim_dfl(i) = max(max(abs(allv(:,2:end) - allv(:,1)),[],'all'), eps);
    end

    %--- figure 1: factor analysis per animal ---
    fafig = figure();
    set(fafig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(useanimals)
        m = useanimals(a);
        pan = uipanel(fafig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan,2,nwin + nwin - 1,'TileSpacing','compact','Padding','compact');
        title(tl,{char(mice(m) + " " + region + "-Probe factor analysis, " + numel(chanlist{m}) + " channels, " + ntrials(m) + ...
            " trials, common q = " + fa_q(m)), 'one animal, descriptive (no test here)'},'Interpreter','none')

        %top row: % shared per window, then Post - Pre per post window
        mapvals = {}; %one entry per map: values per kept channel, colour limits, colour map, title
        maplims = {};
        mapcols = {};
        mapttl = strings(1,0);
        for w = 1:nwin
            mapvals{end+1} = fa_shared{m}(:,w); %#ok<SAGROW>
            maplims{end+1} = lim_sh; %#ok<SAGROW>
            mapcols{end+1} = parula; %#ok<SAGROW>
            mapttl(end+1) = win_names(w) + " % shared (median " + round(100*median(fa_shared{m}(:,w),'omitnan')) + "%)"; %#ok<SAGROW>
        end
        for w = 2:nwin
            mapvals{end+1} = fa_shared{m}(:,w) - fa_shared{m}(:,1); %#ok<SAGROW>
            maplims{end+1} = [-lim_dsh lim_dsh]; %#ok<SAGROW>
            mapcols{end+1} = bwr; %#ok<SAGROW>
            mapttl(end+1) = win_names(w) + " - Pre, % shared"; %#ok<SAGROW>
        end

        %draw each map in the probe layout (rows = depth, columns = shanks, grey = removed or no site)
        for k = 1:numel(mapvals)
            ax = nexttile(tl);
            vmap = nan(size(pmaps{m}));
            vmap(sub2ind(size(pmaps{m}), chrow{m}, chshank{m})) = mapvals{k};
            h = imagesc(ax, vmap);
            set(h, 'AlphaData', isnan(vmap) == false)
            set(ax, 'Color',[0.75 0.75 0.75], 'XTick',1:size(vmap,2), 'YTick',[], 'FontSize',7)
            colormap(ax, mapcols{k})
            clim(ax, maplims{k})
            colorbar(ax)
            xlabel(ax, 'shank')
            title(ax, mapttl(k), 'FontSize',8, 'Interpreter','none')
        end

        %bottom row: the loadings of each window (channels shank by shank, top to bottom), then the CV curves
        ord = chorder{m};
        bounds = find(diff(chshank{m}(ord))) + 0.5; %between shanks
        for w = 1:nwin
            ax = nexttile(tl);
            L = fa_load{m}{w}(ord,:);
            imagesc(ax, L)
            colormap(ax, bwr)
            llim = max(abs(L(:)));
            clim(ax, [-llim llim])
            colorbar(ax)
            hold(ax,'on')
            for bd = bounds'
                yline(ax, bd, 'k', 'LineWidth', 1)
            end
            hold(ax,'off')
            set(ax,'YTick',1:numel(ord),'YTickLabel',chanlist{m}(ord),'FontSize',5,'XTick',1:size(L,2))
            xlabel(ax,'factor','FontSize',8)
            title(ax, win_names(w) + " loadings (dim = " + fa_dim(m,w) + ")",'FontSize',9)
        end
        ax = nexttile(tl, [1 nwin-1]);
        hold(ax,'on')
        for w = 1:nwin
            plot(ax, 1:fa_qmax(m), fa_cvll{m}(:,w), '-o', 'Color',wincols(w,:), 'LineWidth',1.5, 'MarkerSize',4, ...
                'DisplayName', win_names(w) + " (best " + fa_qbest(m,w) + ")")
            plot(ax, fa_qbest(m,w), fa_cvll{m}(fa_qbest(m,w),w), 'p', 'Color',wincols(w,:), 'MarkerFaceColor',wincols(w,:), ...
                'MarkerSize',12, 'HandleVisibility','off')
        end
        xline(ax, fa_q(m), '--k', 'common q', 'HandleVisibility','off')
        hold(ax,'off')
        xlabel(ax,'number of factors')
        ylabel(ax,'held-out log-likelihood per sample')
        legend(ax,'Location','southeast','FontSize',8)
        title(ax,'cross-validation (star = best)','FontSize',9)
    end

    %--- figure 2: noise floor per animal ---
    flfig = figure();
    set(flfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(useanimals)
        m = useanimals(a);
        pan = uipanel(flfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan,nwin,numel(flrmeas) + 1,'TileSpacing','compact','Padding','compact');
        title(tl,{char(mice(m) + " " + region + "-Probe noise floor, " + numel(chanlist{m}) + " channels, " + ntrials(m) + " trials"), ...
            'one animal, descriptive (no test here)'},'Interpreter','none')

        %rows 1 to nwin-1: Post - Pre maps of each measure, one row per post window (+ the fit R^2 map at the end of
        %the first row, an empty tile on the others)
        mapvals = {}; %one entry per map: values per kept channel, colour limits, colour map, title
        maplims = {};
        mapcols = {};
        mapttl = strings(1,0);
        for w = 2:nwin
            for i = 1:numel(flrmeas)
                mapvals{end+1} = flrmeas{i}{m}(:,w) - flrmeas{i}{m}(:,1); %#ok<SAGROW>
                maplims{end+1} = [-lim_dfl(i) lim_dfl(i)]; %#ok<SAGROW>
                mapcols{end+1} = bwr; %#ok<SAGROW>
                mapttl(end+1) = win_names(w) + " - Pre, " + flrnames(i); %#ok<SAGROW>
            end
            if w == 2
                mapvals{end+1} = min(flr_r2{m},[],2); %#ok<SAGROW>
                maplims{end+1} = [r2_ok - 0.1 1]; %#ok<SAGROW>
                mapcols{end+1} = parula; %#ok<SAGROW>
                mapttl(end+1) = "fit R^2 (worst window), " + sum(any(flr_r2{m} < r2_ok,2)) + " ch < " + r2_ok; %#ok<SAGROW>
            else
                mapvals{end+1} = []; %#ok<SAGROW> %empty tile
                maplims{end+1} = []; %#ok<SAGROW>
                mapcols{end+1} = []; %#ok<SAGROW>
                mapttl(end+1) = ""; %#ok<SAGROW>
            end
        end

        %draw each map in the probe layout (rows = depth, columns = shanks, grey = removed or no site)
        for k = 1:numel(mapvals)
            ax = nexttile(tl);
            if isempty(mapvals{k})
                axis(ax,'off')
                continue
            end
            vmap = nan(size(pmaps{m}));
            vmap(sub2ind(size(pmaps{m}), chrow{m}, chshank{m})) = mapvals{k};
            h = imagesc(ax, vmap);
            set(h, 'AlphaData', isnan(vmap) == false)
            set(ax, 'Color',[0.75 0.75 0.75], 'XTick',1:size(vmap,2), 'YTick',[], 'FontSize',7)
            colormap(ax, mapcols{k})
            clim(ax, maplims{k})
            colorbar(ax)
            xlabel(ax, 'shank')
            title(ax, mapttl(k), 'FontSize',8, 'Interpreter','none')
        end

        %last row: every channel's Pre -> Post values, one grey line per channel, the median in black
        for i = 1:numel(flrmeas)
            ax = nexttile(tl);
            v = flrmeas{i}{m}; %[channels x windows]
            hold(ax,'on')
            plot(ax, 1:nwin, v', '-', 'Color',[0.6 0.6 0.6 0.5])
            plot(ax, 1:nwin, median(v,1,'omitnan'), '-ok', 'LineWidth',2, 'MarkerFaceColor','k')
            hold(ax,'off')
            xlim(ax,[0.7 nwin+0.3]); xticks(ax,1:nwin); xticklabels(ax,win_names)
            xlabel(ax,'window')
            ylabel(ax,flrnames(i),'FontSize',8)
            title(ax, flrnames(i) + ", per channel",'FontSize',9)
        end
        axis(nexttile(tl),'off')
    end

    %--- figure 3: every channel's spectrum in the probe layout, with its 1/f fit ---
    %one subplot per channel, placed like the probe (rows = depth, columns = shanks): Pre grey, the post windows in
    %colour, thin light lines = data, bold lines = 1/f fit (the main focus). Same dB range on every channel of an animal
    psfig = figure();
    set(psfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(useanimals)
        m = useanimals(a);
        pan = uipanel(psfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        nrow = size(pmaps{m},1);
        nshank = size(pmaps{m},2);
        ylo = min(flr_psd{m}(:)); %this animal's dB range, used on every channel
        yhi = max(flr_psd{m}(:));
        tl = tiledlayout(pan, nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
        title(tl, char(mice(m) + " " + region + "-Probe spectra, light = data, bold = 1/f fit"), 'Interpreter','none')

        for ch = 1:numel(chanlist{m})
            ax = nexttile(tl, (chrow{m}(ch) - 1)*nshank + chshank{m}(ch)); %this channel's place on the probe (tiles run along the rows)
            hold(ax,'on')
            %the data, thin and washed out (the window colour mixed with white), all windows first
            for w = 1:nwin
                plot(ax, spec_f, flr_psd{m}(:,ch,w), '-', 'Color',0.3*wincols(w,:) + 0.7, 'LineWidth',0.5, 'HandleVisibility','off')
            end
            %the 1/f fits on top, bold
            for w = 1:nwin
                if all(isfinite(flr_q{m}(ch,:,w)))
                    plot(ax, spec_f, 10*apmodel(flr_q{m}(ch,:,w), spec_f), '-', 'Color',wincols(w,:), 'LineWidth',2, 'DisplayName',win_names(w))
                end
            end
            hold(ax,'off')
            set(ax, 'XScale','log', 'FontSize',6)
            xlim(ax, [spec_f(1) spec_f(end)])
            ylim(ax, [ylo yhi])
            xticks(ax, [5 10 20 40 80])
            title(ax, "ch" + chanlist{m}(ch), 'FontSize',7)
            if chrow{m}(ch) == max(chrow{m}(chshank{m} == chshank{m}(ch))) %bottom channel of its shank
                xlabel(ax, 'Hz')
            end
            if chshank{m}(ch) == min(chshank{m}) %left-most shank
                ylabel(ax, 'dB')
            end
        end
        lg = legend(ax, 'Orientation','horizontal');
        lg.Layout.Tile = 'south';
    end

    %the sliders, one per figure (find the panels by their Tag, so they still work in the saved figures)
    npan = numel(useanimals);
    for sfig = [fafig flfig psfig]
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
    drawnow %show them now; the script doesn't wait, it carries on

    %one .fig each, every animal's panel in it (the slider keeps working when you open it again)
    if plotsave == 1
        savefig(fafig,[save_directory '\Figures_StochResMulti\FA_peranimal_' char(region)],'compact')
        savefig(flfig,[save_directory '\Figures_StochResMulti\Floor_peranimal_' char(region)],'compact')
        savefig(psfig,[save_directory '\Figures_StochResMulti\Spectra_peranimal_' char(region)],'compact')
    end
end
%}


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
    else
        anicols = repmat([0.5 0.5 0.5],nmice,1);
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
    tc_dpsd = cell(1,nmice); %{animals} [freqs x channels x times] added power, %
    tcmap = nan(tc_nf,ntc,nmice); %[freqs x times x animals] channel median
    tcdmeas = cell(1,numel(tcmeas)); %{measures}{animals} [channels x times]
    tcline = cell(1,numel(tcmeas)); %{measures} [animals x times] channel median
    for i = 1:numel(tcmeas)
        tcdmeas{i} = cell(1,nmice);
        tcline{i} = nan(nmice,ntc);
    end
    for m = tcuse
        tc_dpsd{m} = tc_dlin{m};
        tcmap(:,:,m) = reshape(median(tc_dpsd{m},2,'omitnan'), tc_nf, ntc);
        for i = 1:numel(tcmeas)
            if i <= 2
                tcdmeas{i}{m} = tcmeas{i}{m} - mean(tcmeas{i}{m}(:,tc_base),2); %offset / exponent: change from pre_ms
            else
                tcdmeas{i}{m} = tcmeas{i}{m}; %band powers: already the added power
            end
            tcline{i}(m,:) = median(tcdmeas{i}{m},1,'omitnan');
        end
    end
    maplim = max(prctile(abs(tcmap(:)),99), eps); %colour limit of the maps (99th percentile, so one outlier doesn't wash it out)
    mixband = [-tc_win_ms/2 tc_win_ms/2]; %window centres that still mix pre and post

    %--- figure 1: all animals ---
    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(2,numel(tcmeas),'TileSpacing','compact');
    title(tl, char(region + "-Probe time course, whisker only, all animals (" + tc_win_ms + " ms windows every " + tc_step_ms + ...
        " ms, " + modetxt + ")"), 'Interpreter','none')

    %the map: mean over animals of each animal's channel-median change
    ax = nexttile(tl, [1 numel(tcmeas)]);
    imagesc(ax, tc_t, tc_f, mean(tcmap,3,'omitnan'))
    axis(ax,'xy')
    colormap(ax, bwr)
    clim(ax, [-maplim maplim])
    cb = colorbar(ax);
    cb.Label.String = maplabel;
    xline(ax, 0, 'k', 'LineWidth',1.5)
    xline(ax, mixband, '--k')
    xlabel(ax, 'window centre (ms)')
    ylabel(ax, 'Hz')
    title(ax, "spectrum, per-trial baseline (median of its pre-stim windows), median over trials, mean of " + numel(tcuse) + " animals (dashed: windows mixing pre and post)", 'FontSize',9)

    %the four time courses: one thin line per animal, the mean thick
    for i = 1:numel(tcmeas)
        ax = nexttile(tl);
        hold(ax,'on')
        patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none', 'HandleVisibility','off')
        for m = tcuse
            plot(ax, tc_t, tcline{i}(m,:), '-', 'Color',anicols(m,:), 'LineWidth',0.8, 'DisplayName',mice(m))
        end
        plot(ax, tc_t, mean(tcline{i},1,'omitnan'), 'k-', 'LineWidth',2.5, 'DisplayName','mean')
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
        title(ax, tcnames(i), 'FontSize',9)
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
        m = tcuse(a);
        pan = uipanel(tcfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan,2,numel(tcmeas),'TileSpacing','compact');
        title(tl, char(mice(m) + " " + region + "-Probe time course, " + numel(chanlist{m}) + " channels, " + ntrials(m) + ...
            " trials (" + modetxt + ")"), 'Interpreter','none')

        %its channel-median map
        ax = nexttile(tl, [1 numel(tcmeas)]);
        imagesc(ax, tc_t, tc_f, tcmap(:,:,m))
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
            plot(ax, tc_t, tcdmeas{i}{m}', '-', 'Color',[0.7 0.7 0.7])
            plot(ax, tc_t, tcline{i}(m,:), 'k-', 'LineWidth',2)
            yline(ax, 0, ':k')
            xline(ax, 0, 'k')
            hold(ax,'off')
            xlim(ax, [tc_t(1) tc_t(end)])
            yl = [min(tcdmeas{i}{m}(:)) max(tcdmeas{i}{m}(:))];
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
        m = tcuse(a);
        pan = uipanel(chfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        nrow = size(pmaps{m},1);
        nshank = size(pmaps{m},2);
        chlim = max(prctile(abs(tc_dpsd{m}(:)),99), eps); %this animal's colour limit, all its channels
        tl = tiledlayout(pan, nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
        title(tl, char(mice(m) + " " + region + "-Probe, every channel: spectrum " + modetxt + ", each trial vs its own pre-stim (median), median over trials (" + maplabel + ", +/- " + ...
            round(chlim,1) + ")"), 'Interpreter','none')
        for ch = 1:numel(chanlist{m})
            ax = nexttile(tl, (chrow{m}(ch) - 1)*nshank + chshank{m}(ch)); %this channel's place on the probe (tiles run along the rows)
            imagesc(ax, tc_t, tc_f, reshape(tc_dpsd{m}(:,ch,:), tc_nf, numel(tc_t)))
            axis(ax,'xy')
            colormap(ax, bwr)
            clim(ax, [-chlim chlim])
            xline(ax, 0, 'k')
            set(ax, 'FontSize',6)
            title(ax, "ch" + chanlist{m}(ch), 'FontSize',7)
            if chrow{m}(ch) == max(chrow{m}(chshank{m} == chshank{m}(ch))) %bottom channel of its shank
                xlabel(ax, 'ms')
            end
            if chshank{m}(ch) == min(chshank{m}) %left-most shank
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
                'String','animal:', 'HorizontalAlignment','right')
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

%The grand-average added power over null_post_ms (bold black; each animal thin) on top of the null from stim-free
%stretches of the same trials (grey: median and 2.5-97.5 percentile band); red marks = frequencies outside the null,
%corrected over all frequencies
if do_null == 1 && do_tc == 1
    disp('Null: Making the summary picture for you')
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
    else
        anicols = repmat([0.5 0.5 0.5],nmice,1);
    end
    nlo = prctile(null_spec,2.5,2);
    nhi = prctile(null_spec,97.5,2);

    figure();
    hold on
    patch([null_f; flipud(null_f)], [nlo; flipud(nhi)], [0.85 0.85 0.85], 'EdgeColor','none', ...
        'DisplayName',"null 95% (stim-free, " + null_iter + " draws)")
    plot(null_f, null_mid, '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1.5, 'DisplayName','null median')
    for m = nulluse
        plot(null_f, null_real_an(m,:), '-', 'Color',anicols(m,:), 'LineWidth',0.75, 'DisplayName',mice(m))
    end
    plot(null_f, null_real, 'k-', 'LineWidth',3, 'DisplayName',"mean of " + numel(nulluse) + " animals")
    yline(0, ':k', 'HandleVisibility','off')
    yl = ylim;
    ybar = yl(1) + 0.03*diff(yl); %the significance marks along the bottom
    plot(null_f(null_sig), ybar*ones(nnz(null_sig),1), 's', 'Color',[0.85 0.1 0.1], 'MarkerFaceColor',[0.85 0.1 0.1], ...
        'MarkerSize',6, 'DisplayName',"outside the null (corrected, alpha = " + null_alpha + ")")
    hold off
    xlim([null_f(1) null_f(end)])
    xlabel('Hz')
    ylabel('added power, % of pre-stim power')
    title({char(region + "-Probe, whisker only: added power " + null_post_ms(1) + "-" + null_post_ms(2) + ...
        " ms post stim vs stim-free null"), char("each trial minus its own pre-stim (" + pre_ms(1) + " to " + pre_ms(2) + ...
        " ms), median over trials, median over channels; null = same steps on stim-free stretches, max-statistic corrected over frequencies")}, ...
        'Interpreter','none', 'FontSize',9)
    legend('Location','eastoutside', 'Interpreter','none')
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
tmp_sel = cell(1,nlab); %{scores}{animals} [picked channels x 1] place in chanlist{m}
for k = 1:nlab
    tmp_sel{k} = cell(1,nmice);
end
for m = 1:nmice
    pinfo = load(fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat"),'ProbeInfo');
    pinfo = pinfo.ProbeInfo;
    pmap = pinfo.ProbeMaps{mouseProbe(m)};
    chremove = [];
    if numel(pinfo.Ch_Remove) >= mouseProbe(m)
        chremove = pinfo.Ch_Remove{mouseProbe(m)};
    end

    %Chan_Depth: kept channels numbered 1..n from the top of each shank
    depthmap = nan(size(pmap));
    for s = 1:size(pmap,2)
        kept = pmap(:,s) > 0 & ismember(pmap(:,s), chremove) == false;
        depthmap(kept,s) = 1:nnz(kept);
    end
    chdep = depthmap(sub2ind(size(pmap), chrow{m}, chshank{m})); % [kept channels x 1] Chan_Depth

    %ShankRank of each score: highest score = 1, NaN score -> NaN rank, ties -> lower shank number first
    SL = [];
    if isfield(pinfo,'ShankLabels') && numel(pinfo.ShankLabels) >= mouseProbe(m)
        SL = pinfo.ShankLabels{mouseProbe(m)};
    end
    for k = 1:nlab
        lab = char(tmp_ranklabels(k));
        if isstruct(SL) == false || isfield(SL, lab) == false || numel(SL.(lab)) ~= size(pmap,2)
            run_notes(end+1) = mice(m) + ": no ShankLabels." + lab + ", left out of that ShankRank time course"; %#ok<SAGROW>
            continue
        end
        score = double(SL.(lab));
        shankrank = nan(1,numel(score));
        valid = find(isnan(score) == false);
        [~,ord] = sort(score(valid),'descend');
        shankrank(valid(ord)) = 1:numel(valid);
        topshank = find(shankrank == 1);
        tmp_sel{k}{m} = find(abs(chshank{m} - topshank) <= 2 & chdep >= 1 & chdep <= tmp_maxdepth); %peak shank +/- 2, top channels
    end
end
clear pinfo SL

%the same pieces as the time course pictures
bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
wincols = [0.45 0.45 0.45; 0.85 0.10 0.10; 0.93 0.55 0.10]; %Pre grey, then one colour per post window
wincols = wincols(1 + mod(0:nwin-1, size(wincols,1)),:);
if color_animals == 1
    anicols = lines(nmice);
else
    anicols = repmat([0.5 0.5 0.5],nmice,1);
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
    kmap = nan(tc_nf,ntc,nmice); %[freqs x times x animals]
    kline = cell(1,numel(tcmeas)); %{measures} [animals x times]
    for i = 1:numel(tcmeas)
        kline{i} = nan(nmice,ntc);
    end
    for m = 1:nmice
        sel = tmp_sel{k}{m};
        if ntrials(m) == 0 || isempty(sel)
            continue
        end
        kuse(end+1) = m; %#ok<SAGROW>
        dp = tc_dlin{m}(:,sel,:); %added power, %
        kmap(:,:,m) = reshape(median(dp,2,'omitnan'), tc_nf, ntc);
        for i = 1:numel(tcmeas)
            if i <= 2
                dm = tcmeas{i}{m}(sel,:) - mean(tcmeas{i}{m}(sel,tc_base),2); %offset / exponent: change from pre_ms
            else
                dm = tcmeas{i}{m}(sel,:); %band powers: already the added power
            end
            kline{i}(m,:) = median(dm,1,'omitnan');
        end
    end
    maplim = max(prctile(abs(kmap(:)),99), eps);

    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(2,numel(tcmeas),'TileSpacing','compact');
    title(tl, char(region + "-Probe time course, whisker only, channels by " + tmp_ranklabels(k) + " ShankRank (peak shank +/- 2, top " + ...
        tmp_maxdepth + " channels), all animals (" + modetxt + ")"), 'Interpreter','none')

    %the map: mean over animals of each animal's median over its picked channels
    ax = nexttile(tl, [1 numel(tcmeas)]);
    imagesc(ax, tc_t, tc_f, mean(kmap,3,'omitnan'))
    axis(ax,'xy')
    colormap(ax, bwr)
    clim(ax, [-maplim maplim])
    cb = colorbar(ax);
    cb.Label.String = maplabel;
    xline(ax, 0, 'k', 'LineWidth',1.5)
    xline(ax, mixband, '--k')
    xlabel(ax, 'window centre (ms)')
    ylabel(ax, 'Hz')
    title(ax, "spectrum, per-trial baseline (median of its pre-stim windows), median over trials, mean of " + numel(kuse) + " animals (dashed: windows mixing pre and post)", 'FontSize',9)

    %the four time courses: one thin line per animal, the mean thick
    for i = 1:numel(tcmeas)
        ax = nexttile(tl);
        hold(ax,'on')
        patch(ax, mixband([1 2 2 1]), [-1 -1 1 1]*1e6, [0.9 0.9 0.9], 'EdgeColor','none', 'HandleVisibility','off')
        for m = kuse
            plot(ax, tc_t, kline{i}(m,:), '-', 'Color',anicols(m,:), 'LineWidth',0.8, 'DisplayName',mice(m))
        end
        plot(ax, tc_t, mean(kline{i},1,'omitnan'), 'k-', 'LineWidth',2.5, 'DisplayName','mean')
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
        title(ax, tcnames(i), 'FontSize',9)
    end
    lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';
end
drawnow


%% Data Analysis: across animals, Pre vs each Post window
%{
%commented out for now: FA and the 1/f floor showed no clear Pre vs Post change, the time course + null spectrum
%are the focus. To bring it back, uncomment it together with the other FA / 1/f sections

%one value per animal per measure (median over its kept channels; the FA dimensionality is one number already),
%then Pre vs each post window paired across animals: t-test and signrank on each animal's Post - Pre
disp('Stats: Pre vs Post across animals')
am_names = ["shared","dim","offset","exponent","knee","hf","lf","tilt"];
am_labels = ["% shared variance","shared dimensionality","1/f offset (dB)","1/f exponent","knee frequency (Hz)", ...
    hf_hz(1) + "-" + hf_hz(2) + " Hz power (dB)", lf_hz(1) + "-" + lf_hz(2) + " Hz power (dB, rhythms incl.)", ...
    "tilt: " + hf_hz(1) + "-" + hf_hz(2) + " minus " + lf_hz(1) + "-" + lf_hz(2) + " Hz (dB)"];
am_vals = cell(1,numel(am_names)); %{measures} [animals x windows]
for i = 1:numel(am_names)
    am_vals{i} = nan(nmice,nwin);
end
for m = 1:nmice
    if isempty(fa_shared{m}) == false
        am_vals{1}(m,:) = 100 * median(fa_shared{m},1,'omitnan'); %fraction to percent
        am_vals{2}(m,:) = fa_dim(m,:);
    end
    if isempty(flr_offset{m}) == false
        am_vals{3}(m,:) = median(flr_offset{m},1,'omitnan');
        am_vals{4}(m,:) = median(flr_exp{m},1,'omitnan');
        am_vals{5}(m,:) = median(flr_knee{m},1,'omitnan');
        am_vals{6}(m,:) = median(flr_hf{m},1,'omitnan');
        am_vals{7}(m,:) = median(flr_lf{m},1,'omitnan');
        am_vals{8}(m,:) = median(flr_hf{m} - flr_lf{m},1,'omitnan'); %each channel's tilt, then the median
    end
end

%the tests, one row per measure x post window
nrow = numel(am_names) * (nwin-1);
Measure = strings(nrow,1); Window = strings(nrow,1);
n_animals = zeros(nrow,1); median_pre = nan(nrow,1); median_post = nan(nrow,1); median_change = nan(nrow,1);
p_ttest = nan(nrow,1); p_signrank = nan(nrow,1);
r = 0;
for i = 1:numel(am_names)
    for w = 2:nwin
        r = r + 1;
        v = am_vals{i};
        ok = isfinite(v(:,1)) & isfinite(v(:,w)); %animals with both
        Measure(r) = am_names(i);
        Window(r) = win_names(w);
        n_animals(r) = sum(ok);
        median_pre(r) = median(v(ok,1));
        median_post(r) = median(v(ok,w));
        median_change(r) = median(v(ok,w) - v(ok,1));
        if sum(ok) >= min_animals
            [~,p_ttest(r)] = ttest(v(ok,w) - v(ok,1));
            p_signrank(r) = signrank(v(ok,w) - v(ok,1));
        end
    end
end
stats_prepost = table(Measure, Window, n_animals, median_pre, median_post, median_change, p_ttest, p_signrank);
clear Measure Window n_animals median_pre median_post median_change p_ttest p_signrank
%}


%% Data Visualization: across animals, Pre vs Post (box and whiskers + results tables)
%{
%commented out for now: FA and the 1/f floor showed no clear Pre vs Post change, the time course + null spectrum
%are the focus. To bring it back, uncomment it together with the other FA / 1/f sections

%Box and whiskers over the animals for Pre (grey) and each post window, each animal's points joined by a grey line.
%Read them by the lines (each animal's own change): levels between animals aren't comparable (channel counts and
%placements differ). Each panel's title has the Pre vs Post tests of exactly what it shows.
%The results tables: one row per animal + the median over animals + the p values (in the change columns)
if plot_fa == 1 || plot_floor == 1
    disp('Summary: Making some pictures for you')
    if plotsave == 1 && isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    wincols = [0.45 0.45 0.45; 0.85 0.10 0.10; 0.93 0.55 0.10]; %Pre grey, then one colour per post window
    wincols = wincols(1 + mod(0:nwin-1, size(wincols,1)),:);
    if color_animals == 1
        anicols = lines(nmice); %one colour per animal
    else
        anicols = ones(nmice,3); %all white
    end

    %which measures go in which figure
    figsets = {};
    if plot_fa == 1
        figsets(end+1,:) = {"FA", [1 2], "Factor analysis (V1 LFP, " + filt_hz(1) + "-" + filt_hz(2) + " Hz)"};
    end
    if plot_floor == 1
        figsets(end+1,:) = {"Floor", 3:8, "1/f noise floor (stored V1 LFP)"};
    end

    for fset = 1:size(figsets,1)
        %--- box and whiskers ---
        meas = figsets{fset,2};
        figure();
        set(gcf, 'Position', get(0, 'Screensize'));
        tl = tiledlayout(ceil(numel(meas)/3), min(3,numel(meas)), 'TileSpacing','compact');
        title(tl, figsets{fset,3} + ", whisker only: box = spread over animals, line = one animal")
        for i = meas
            ax = nexttile(tl);
            v = am_vals{i}; %[animals x windows]
            hold(ax,'on')
            for w = 1:nwin
                ok = isfinite(v(:,w));
                if any(ok) == false
                    continue
                end
                boxchart(ax, w*ones(sum(ok),1), v(ok,w), 'BoxFaceColor',wincols(w,:), 'BoxFaceAlpha',0.7, 'BoxEdgeColor','k', ...
                    'BoxMedianLineColor','k', 'WhiskerLineColor','k', 'MarkerStyle','none', 'BoxWidth',0.6)
            end
            %each animal's windows joined, its points in its colour
            for m = 1:nmice
                if all(isnan(v(m,:)))
                    continue
                end
                plot(ax, 1:nwin, v(m,:), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1)
                plot(ax, 1:nwin, v(m,:), 'o', 'MarkerSize',5, 'MarkerEdgeColor','k', 'MarkerFaceColor',anicols(m,:))
            end
            hold(ax,'off')
            xlim(ax,[0.5 nwin+0.5]); xticks(ax,1:nwin); xticklabels(ax,win_names)

            %the tests of what this panel shows
            ttl = strings(nwin-1,1);
            for w = 2:nwin
                sr = stats_prepost.Measure == am_names(i) & stats_prepost.Window == win_names(w);
                ttl(w-1) = sprintf('Pre vs %s: paired t p = %.3g, signrank p = %.3g (n = %d)', win_names(w), ...
                    stats_prepost.p_ttest(sr), stats_prepost.p_signrank(sr), stats_prepost.n_animals(sr));
            end
            ylabel(ax, am_labels(i))
            title(ax, [{char(am_labels(i))}; cellstr(ttl)], 'FontSize',8, 'Interpreter','none')
        end
        if plotsave == 1
            savefig(gcf,[save_directory '\Figures_StochResMulti\' char(figsets{fset,1}) '_summary_' char(region)],'compact')
        end

        %--- results table ---
        %columns: counts, then the per-window values of each measure, then the Post - Pre changes (p values below them)
        if figsets{fset,1} == "FA"
            colvals = {cellfun(@numel,chanlist)', ntrials, fa_q};
            colnames = ["channels","trials","common q"];
            for w = 1:nwin
                colvals{end+1} = fa_qbest(:,w); %#ok<SAGROW>
                colnames(end+1) = "best q " + win_names(w); %#ok<SAGROW>
            end
            for i = meas
                for w = 1:nwin
                    colvals{end+1} = am_vals{i}(:,w); %#ok<SAGROW>
                    colnames(end+1) = am_names(i) + " " + win_names(w); %#ok<SAGROW>
                end
            end
            for w = 1:nwin
                colvals{end+1} = erp_frac(:,w); %#ok<SAGROW>
                colnames(end+1) = "ERP frac " + win_names(w); %#ok<SAGROW>
            end
            colvals{end+1} = erp_chance; %#ok<SAGROW>
            colnames(end+1) = "ERP chance (1/trials)"; %#ok<SAGROW>
        else
            r2med = nan(nmice,1);
            r2bad = nan(nmice,1);
            for m = 1:nmice
                if isempty(flr_r2{m}) == false
                    r2med(m) = median(flr_r2{m},'all','omitnan');
                    r2bad(m) = sum(any(flr_r2{m} < r2_ok,2));
                end
            end
            colvals = {cellfun(@numel,chanlist)', ntrials};
            colnames = ["channels","trials"];
            for i = meas
                for w = 1:nwin
                    colvals{end+1} = am_vals{i}(:,w); %#ok<SAGROW>
                    colnames(end+1) = am_names(i) + " " + win_names(w); %#ok<SAGROW>
                end
            end
            colvals(end+1:end+2) = {r2med, r2bad};
            colnames(end+1:end+2) = ["median fit R^2", "ch with R^2 < " + r2_ok];
        end
        %the changes, with their p values
        pcols = []; %which columns get p values, and from which stats row
        prow = [];
        for i = meas
            for w = 2:nwin
                colvals{end+1} = am_vals{i}(:,w) - am_vals{i}(:,1); %#ok<SAGROW>
                colnames(end+1) = "change " + am_names(i) + " " + win_names(w) + "-Pre"; %#ok<SAGROW>
                pcols(end+1) = numel(colvals); %#ok<SAGROW>
                prow(end+1) = find(stats_prepost.Measure == am_names(i) & stats_prepost.Window == win_names(w)); %#ok<SAGROW>
            end
        end
        T = cell2mat(cellfun(@(c) double(c(:)), colvals, 'UniformOutput', false)); %[animals x columns]

        %summary rows: median over animals, then the paired t and signrank p under the change columns
        Tmed = median(T,1,'omitnan');
        Tpt = nan(1,size(T,2));
        Tps = nan(1,size(T,2));
        Tpt(pcols) = stats_prepost.p_ttest(prow);
        Tps(pcols) = stats_prepost.p_signrank(prow);
        Tall = [T; Tmed; Tpt; Tps];
        tabtxt = strings(size(Tall));
        for i = 1:numel(Tall)
            if isfinite(Tall(i))
                tabtxt(i) = sprintf('%.3g', Tall(i)); %rounded for reading, the full values stay in the variables
            end
        end
        rownames = [mice, "median (animals)", "paired t p (vs Pre)", "signrank p (vs Pre)"];
        tfig = figure();
        set(tfig, 'Position', get(0, 'Screensize'));
        uitable(tfig, 'Data',cellstr(tabtxt), 'ColumnName',cellstr(colnames), 'RowName',cellstr(rownames), ...
            'Units','normalized', 'Position',[0 0 1 0.95], 'FontSize',9);
        uicontrol(tfig, 'Style','text', 'Units','normalized', 'Position',[0 0.955 1 0.04], ...
            'FontSize',10, 'String', char(figsets{fset,3} + ", whisker only: one row per animal (channel medians), " + ...
            "p values under the change columns (n = animals with both windows)"));
        if plotsave == 1
            savefig(tfig,[save_directory '\Figures_StochResMulti\' char(figsets{fset,1}) '_table_' char(region)],'compact')
        end
    end
    drawnow
end
%}


%% Post-run report

%everything worth knowing about the run in one place (also saved with the results)
report = strings(0,1);
report(end+1) = "StochRes multi-animal (whisker only), " + region + ", " + string(datetime('now','Format','yyyy-MM-dd HH:mm'));
report(end+1) = "Windows: " + strjoin(win_names + " " + winms(:,1)' + " to " + winms(:,2)' + " ms", ", ");
report(end+1) = "";
for m = 1:nmice
    nfiles = sum(filesused(:,1) == mice(m));
    report(end+1) = mice(m) + ": " + nfiles + " file(s), " + ntrials(m) + " trials, " + numel(chanlist{m}) + " channels"; %#ok<SAGROW>
    if ntrials(m) == 0
        continue
    end
    %(the S1 lines are added at the end of the S1 sections, which now run after this report)
    %commented out for now: the FA and 1/f sections are commented out
    % if isnan(fa_q(m)) == false
    %     report(end+1) = "   FA: best q " + strjoin(win_names + " " + fa_qbest(m,:), ", ") + ", common q " + fa_q(m) + ...
    %         " (most tried " + fa_qmax(m) + "), dim " + strjoin(string(fa_dim(m,:)), " / "); %#ok<SAGROW>
    %     if any(fa_heywood(m,:) > 0)
    %         report(end+1) = "   FA: channels with private variance at the lower bound (Heywood) " + strjoin(win_names + " " + fa_heywood(m,:), ", ") + ...
    %             ": their % shared reads ~100%, look at them in the per-animal maps"; %#ok<SAGROW>
    %     end
    %     if any(fa_qbest(m,:) == fa_qmax(m))
    %         report(end+1) = "   FA: the best q hit the most tried (" + fa_qmax(m) + ") in a window, raise fa_maxq if the channels allow"; %#ok<SAGROW>
    %     end
    %     report(end+1) = "   ERP check: trial mean explains " + strjoin(win_names + " " + compose("%.3f",erp_frac(m,:)), ", ") + ...
    %         " of the variance (no ERP at all ~ " + compose("%.3f",erp_chance(m)) + ")"; %#ok<SAGROW>
    % end
    % if isempty(flr_r2{m}) == false
    %     report(end+1) = "   1/f fit: median R^2 " + compose("%.3f",median(flr_r2{m},'all','omitnan')) + ", " + ...
    %         sum(any(flr_r2{m} < r2_ok,2)) + " of " + numel(chanlist{m}) + " channels below " + r2_ok + " in a window"; %#ok<SAGROW>
    % end
end
%commented out for now: the FA and 1/f sections are commented out
% report(end+1) = "";
% report(end+1) = "Pre vs Post across animals (median change, paired t p, signrank p, n):";
% for r = 1:height(stats_prepost)
%     report(end+1) = "   " + stats_prepost.Measure(r) + " " + stats_prepost.Window(r) + ": " + ...
%         compose("%.3g",stats_prepost.median_change(r)) + ", t p = " + compose("%.3g",stats_prepost.p_ttest(r)) + ...
%         ", signrank p = " + compose("%.3g",stats_prepost.p_signrank(r)) + ", n = " + stats_prepost.n_animals(r); %#ok<SAGROW>
% end
%how much LFP the run holds in memory (single = 4 bytes a value)
lfpgb = 0;
for m = 1:nmice
    lfpgb = lfpgb + numel(lfp_raw{m})*4/1e9;
end
report(end+1) = "";
report(end+1) = "V1 LFP held in memory: " + compose("%.2f",lfpgb) + " GB";
if isempty(run_notes) == false
    report(end+1) = "";
    report(end+1) = "Notes:";
    report = [report; "   " + run_notes];
end
disp(join(report, newline))


% %% Save results
% 
% %results only (no lfp / lfp_raw: they're big, re-run the loading section to get them back), plus every Setup value
% disp('Saving results')
% 
% %create results folder
% if isfolder([save_directory '\StochRes_multi']) == false
%     mkdir([save_directory '\StochRes_multi'])
% end
% 
% %every Setup value in one struct
% setnames = {'mice','region','condis','tr_conditional_use','lfp_dir','probeinfo_dir','stim_onset_lfp','pre_ms','post_ms', ...
%     'win_names','filt_hz','line_hz','filt_pad_ms','fa_bin_ms','fa_maxq','fa_kfold','fa_shared_frac', ...
%     'psd_nw','psd_hz','hf_hz','lf_hz','r2_ok','do_tc','tc_range_ms','tc_win_ms','tc_step_ms','tc_nw','tc_hz','tc_lf_hz', ...
%     'trial_ms','do_null','null_post_ms','null_excl_ms','null_iter','null_alpha','do_s1','s1_plot_ms', ...
%     'min_animals','rng_seed'};
% settings = struct();
% for i = 1:numel(setnames)
%     settings.(setnames{i}) = eval(setnames{i}); %copy the variable of that name
% end
% settings.run_date = string(datetime('now','Format','yyyy-MM-dd HH:mm'));
% 
% fname = sprintf(['StochRes_multi_' char(join(string(condis),'_'))]);
% %commented out for now: lists the FA, 1/f and Pre vs Post stats outputs (those sections are commented out)
% % save([save_directory '\StochRes_multi\' fname], 'settings','report','run_notes','mice','win_names','winms', ...
% %     'filesused','ntrials','trinfo','mouseProbe','pmaps','chanlist','chrow','chshank','chorder','t_lfp', ...
% %     'fa_shared','fa_private','fa_load','fa_dim','fa_heywood','fa_q','fa_qbest','fa_qmax','fa_cvll','erp_frac','erp_chance', ...
% %     'spec_f','flr_psd','flr_q','flr_offset','flr_exp','flr_knee','flr_hf','flr_lf','flr_r2', ...
% %     'am_vals','am_names','am_labels','stats_prepost', '-v7.3');
% save([save_directory '\StochRes_multi\' fname], 'settings','report','run_notes','mice','win_names','winms', ...
%     'filesused','ntrials','trinfo','mouseProbe','pmaps','chanlist','chrow','chshank','chorder','t_lfp', '-v7.3');
% if do_tc == 1
%     save([save_directory '\StochRes_multi\' fname], 'tc_t','tc_f','tc_base','tc_psd','tc_dlin','tc_hflin','tc_lflin','tc_offset','tc_exp', ...
%         'tc_r2', '-append'); %the time course too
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
% 
% 


%% Data Extraction: S1 probe channels + its LFP (same files, same trials as V1)

%S1 = the probe at index 2 of ProbeInfo for now (not picked by its ProbeInfo.Areas name: that can be refined once the
%upstream labels are ready). Its kept channels (probe minus Ch_Remove), then the same trials of the same files as V1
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

    %load the S1 channels of every file, only the trials V1 kept (read back from trinfo, so S1 and V1 are paired
    %trial by trial), the same time stretch as lfp_raw. Files go in the same order as the V1 loading, so the file
    %numbers match trinfo
    lfp_s1 = cell(1,nmice); %{animals} [trials x t_lfp x kept S1 channels] uV, single, same trials as lfp_raw
    filenum_s1 = zeros(nmice,1); %files loaded so far per animal
    tic
    for con = 1:ncond
        for file = 1:numel(superCondis_dir{con})
            m = condiFileMice{con}(file);
            [~,fname] = fileparts(superCondis_dir{con}{file});
            disp(['S1: Loading ' fname])
            filenum_s1(m) = filenum_s1(m) + 1;
            trs = trinfo{m}(trinfo{m}(:,1) == filenum_s1(m), 2); %the trials V1 kept from this file (tr_keep values)
            d = load(superCondis_dir{con}{file},'stim_lfp_stimchunks'); %the whole file for a moment (both probes, double)
            lfp_s1{m} = cat(1, lfp_s1{m}, single(d.stim_lfp_stimchunks(trs, loadsamp(inkeep), chanlist_s1{m})));
            clear d
        end
    end
    elapsed_time = toc;
    fprintf('S1 loading execution time: %.2f seconds\n', elapsed_time);

    %the trial counts should match V1's exactly
    for m = 1:nmice
        if size(lfp_s1{m},1) ~= ntrials(m)
            run_notes(end+1) = mice(m) + ": S1 has " + size(lfp_s1{m},1) + " trials, V1 " + ntrials(m) + " (should be the same)"; %#ok<SAGROW>
        end
    end
end


%% Data Visualization: pick the S1 shanks (each channel's trial mean, probe layout)

%one figure per animal: every kept S1 channel's trial mean around the stimulus, placed like the probe (rows = depth,
%columns = shanks). Look at which shanks respond like they're in the right spot, then type them in. When every animal
%is done you get the list to confirm or redo. Rerun this section alone to pick again (it only needs the S1 loading)
if do_s1 == 1
    s1_plotidx = find(t_lfp >= s1_plot_ms(1) & t_lfp <= s1_plot_ms(2)); %samples of the plotted stretch
    s1_shanks = cell(1,nmice); %{animals} [1 x shanks] the chosen shanks (ProbeMaps columns)
    s1_use = cell(1,nmice); %{animals} [channels x 1] logical, chanlist_s1 channels on the chosen shanks
    s1figs = gobjects(1,nmice); %one figure per animal
    redo = 1:nmice; %animals to (re)pick
    ishsokay = 0;
    while ishsokay == 0
        for m = redo
            if ntrials(m) == 0
                continue
            end
            if isgraphics(s1figs(m)) %an old pick's figure, make it fresh
                close(s1figs(m))
            end

            %each channel's trial mean, same y range on every channel of the animal
            nrow = size(pmaps_s1{m},1);
            nshank = size(pmaps_s1{m},2);
            erp = reshape(mean(lfp_s1{m}(:,s1_plotidx,:),1), numel(s1_plotidx), []); % [samples x channels] uV
            ylo = min(erp(:));
            yhi = max(erp(:));
            s1figs(m) = figure();
            set(gcf, 'Position', get(0, 'Screensize'));
            tl = tiledlayout(nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
            title(tl, char(mice(m) + " S1-Probe (probe 2), trial mean of " + ntrials(m) + " trials"), 'Interpreter','none')
            for ch = 1:numel(chanlist_s1{m})
                ax = nexttile(tl, (chrow_s1{m}(ch) - 1)*nshank + chshank_s1{m}(ch)); %this channel's place on the probe (tiles run along the rows)
                plot(ax, t_lfp(s1_plotidx), erp(:,ch), 'k')
                xline(ax, 0)
                xlim(ax, s1_plot_ms)
                ylim(ax, [ylo yhi])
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
                    ylabel(ax, 'uV')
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
        end

        %are you happy with the picks? if yes, continue. If no, pick those animals again
        picks = strings(nmice,1);
        for m = 1:nmice
            picks(m) = mice(m) + ": shanks " + strjoin(string(s1_shanks{m}), " ") + " (" + sum(s1_use{m}) + " channels)";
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

    rk_pkch = cell(1,nmice); %{animals} [channels x 1] raw IDs of the rk_npkch channels used for the negative peak
    rk_erp = cell(1,nmice); %{animals} [samples x trials] uV, each trial's mean over the rk_pkch channels (t_rkerp)
    rk_peak = cell(1,nmice); %{animals} [trials x 1] uV, most negative value in rk_peak_ms
    rk_peak_t = cell(1,nmice); %{animals} [trials x 1] ms, its time
    rk_psd = cell(1,nmice); %{animals} [freqs x trials] uV^2/Hz, mean over the picked channels (rk_f)
    rk_psdpre = cell(1,nmice); %{animals} [freqs x trials] uV^2/Hz, the same over rk_pre_ms
    rk_dlf = cell(1,nmice); %{animals} [trials x 1] uV^2/Hz, rk_lf_hz power post minus the trial's own pre
    rk_plf = cell(1,nmice); %{animals} [trials x 1] uV^2/Hz, absolute rk_lf_hz power post (not baselined)
    rk_order = cell(1,nmice); %{animals} [trials x 3] trial numbers sorted strongest first: peak, low band, full
    rk_rho = cell(1,nmice); %{animals} [3 x 3] Spearman between the 3 strengths (-peak, low band, full), + = same order
    tf_db = cell(1,nmice); %{animals} [freqs x times] dB, mean TF (change from pre_ms, or raw with tf_raw = 1)
    for m = 1:nmice
        if ntrials(m) == 0 || any(s1_use{m}) == false
            continue
        end
        ntr = ntrials(m);
        X = lfp_s1{m}(:,:,s1_use{m}); % [trials x t_lfp x picked channels] uV, single
        nch = size(X,3);

        %1) ERP: the rk_npkch picked channels with the most negative trial-mean peak in rk_peak_ms, then each trial's
        %mean over only those channels, its own baseline out, and its negative peak
        Xe = X(:,erpidx,:) - mean(X(:,blidx,:),2); % [trials x samples x picked channels] each trial's baseline out
        chpk = reshape(min(mean(Xe(:,pkin,:),1),[],2), 1, nch); % [1 x channels] uV, negative peak of each channel's trial mean
        [~,pkord] = sort(chpk,'ascend'); %most negative first
        pkch = pkord(1:min(rk_npkch, nch)); %the channels used, within the picked ones
        pickedch = chanlist_s1{m}(s1_use{m});
        rk_pkch{m} = pickedch(pkch); %their raw channel IDs
        w = mean(Xe(:,:,pkch),3); % [trials x samples]
        clear Xe
        rk_erp{m} = double(w)'; % [samples x trials]
        [pk, ipk] = min(rk_erp{m}(pkin,:),[],1); %the negative peak
        rk_peak{m} = pk';
        rk_peak_t{m} = t_rkerp(pkin(ipk))';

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
        rk_psd{m} = P;
        rk_psdpre{m} = Ppre;
        rk_plf{m} = mean(P(rk_inlf,:),1)';
        rk_dlf{m} = rk_plf{m} - mean(Ppre(rk_inlf,:),1)'; %post minus the trial's own pre, linear

        %the rankings, strongest first, and how much they agree
        [~,o1] = sort(rk_peak{m},'ascend'); %most negative first
        [~,o2] = sort(rk_dlf{m},'descend');
        [~,o3] = sort(rk_plf{m},'descend');
        rk_order{m} = [o1 o2 o3];
        rk_rho{m} = corr([-rk_peak{m} rk_dlf{m} rk_plf{m}], 'type','Spearman');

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
            tf_db{m} = 10*log10(pw(:,tf_tin));
        else
            tf_db{m} = 10*log10(pw(:,tf_tin) ./ median(pw(:,tf_bin),2)); %dB change from the pre-stim median
        end
        clear X dataX as
    end
    elapsed_time = toc;
    fprintf('S1 metrics + TF execution time: %.2f seconds\n', elapsed_time);
end


%% Data Visualization: S1 trial rankings + mean TF

%figure 1, one panel per animal (slider): column 1 = the trials in rank order under each metric (each trial colored by
%its trial number, strongest at the top: a trial that ranks alike sits at the same height in all three bars);
%columns 2 and 3 = per metric, the spread of the values across trials, and the weakest (blue) vs strongest (red) trial
%figure 2: each animal's mean TF picture
%(only needs the S1 metrics section)
if do_s1 == 1
    weakcol = [0.10 0.35 0.85]; %weakest trial(s)
    strongcol = [0.85 0.10 0.10]; %strongest trial(s)
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    rk_names = ["neg peak", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz change", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz absolute"];
    useanimals = [];
    for m = 1:nmice
        if isempty(rk_order{m}) == false
            useanimals(end+1) = m; %#ok<SAGROW>
        end
    end

    %--- figure 1: trial rankings ---
    rkfig = figure();
    set(rkfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(useanimals)
        m = useanimals(a);
        ntr = ntrials(m);
        nx = max(1, min(rk_next, floor(ntr/2))); %trials averaged at each end
        pan = uipanel(rkfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, 3, 3, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char(mice(m) + " S1 (shanks " + strjoin(string(s1_shanks{m}), " ") + "), " + ntr + ...
            " trials: rankings by each metric"), 'Interpreter','none')

        %column 1: the rank bars
        ax = nexttile(tl, 1, [3 1]);
        image(ax, rk_order{m}, 'CDataMapping','scaled') %row = rank, value = trial number
        colormap(ax, parula(ntr))
        clim(ax, [0.5 ntr+0.5])
        cb = colorbar(ax);
        cb.Label.String = 'trial number';
        xticks(ax, 1:3)
        xticklabels(ax, rk_names)
        ylabel(ax, 'rank (1 = strongest)')
        title(ax, ["Spearman rho:"; "peak vs " + rk_names(2) + ": " + compose("%.2f",rk_rho{m}(1,2)); ...
            "peak vs " + rk_names(3) + ": " + compose("%.2f",rk_rho{m}(1,3)); ...
            rk_names(2) + " vs " + rk_names(3) + ": " + compose("%.2f",rk_rho{m}(2,3))], 'FontSize',8)

        %columns 2 and 3, one row per metric: histogram across trials + the weakest vs strongest trial(s)
        vals = {rk_peak{m}, rk_dlf{m}, rk_plf{m}}; %what each histogram shows (power linear)
        valname = ["negative peak (uV)", rk_names(2) + ", post - pre (uV^2/Hz)", rk_names(3) + " power (uV^2/Hz)"];
        psdax = gobjects(1,2);
        for k = 1:3
            strong = rk_order{m}(1:nx,k); %trial numbers
            weak = rk_order{m}(end-nx+1:end,k);

            ax = nexttile(tl, 3*(k-1) + 2);
            histogram(ax, vals{k}, 10, 'FaceColor',[0.6 0.6 0.6]) %10 bars
            xline(ax, vals{k}(weak), '-', 'Color',weakcol, 'LineWidth',1.5)
            xline(ax, vals{k}(strong), '-', 'Color',strongcol, 'LineWidth',1.5)
            xlabel(ax, valname(k))
            ylabel(ax, 'trials')

            ax = nexttile(tl, 3*(k-1) + 3);
            hold(ax,'on')
            if k == 1 %the ERP
                plot(ax, t_rkerp, mean(rk_erp{m}(:,weak),2), '-', 'Color',weakcol, 'LineWidth',1, ...
                    'DisplayName',"weakest (trial " + strjoin(string(weak'), ", ") + ")")
                plot(ax, t_rkerp, mean(rk_erp{m}(:,strong),2), '-', 'Color',strongcol, 'LineWidth',1, ...
                    'DisplayName',"strongest (trial " + strjoin(string(strong'), ", ") + ")")
                xline(ax, 0, 'HandleVisibility','off')
                xlim(ax, s1_plot_ms)
                xlabel(ax, 'ms')
                ylabel(ax, 'uV')
            else %the spectra (mean linear power of the trials, linear axis)
                plot(ax, rk_f, mean(rk_psd{m}(:,weak),2), '-', 'Color',weakcol, 'LineWidth',1, ...
                    'DisplayName',"weakest (trial " + strjoin(string(weak'), ", ") + ")")
                plot(ax, rk_f, mean(rk_psd{m}(:,strong),2), '-', 'Color',strongcol, 'LineWidth',1, ...
                    'DisplayName',"strongest (trial " + strjoin(string(strong'), ", ") + ")")
                if k == 2 %the change: each trial's own pre spectrum dashed
                    plot(ax, rk_f, mean(rk_psdpre{m}(:,weak),2), '--', 'Color',weakcol, 'LineWidth',0.75, ...
                        'DisplayName','its pre')
                    plot(ax, rk_f, mean(rk_psdpre{m}(:,strong),2), '--', 'Color',strongcol, 'LineWidth',0.75, ...
                        'DisplayName','its pre')
                end
                set(ax, 'YScale','log') %log power axis, linear frequency axis
                xlim(ax, rk_psd_hz)
                xlabel(ax, 'Hz')
                ylabel(ax, 'uV^2/Hz')
                psdax(k-1) = ax;
            end
            hold(ax,'off')
            legend(ax, 'Location','best', 'FontSize',7)
            if k == 1
                title(ax, "by " + rk_names(k) + " (ch " + strjoin(string(rk_pkch{m}'), ", ") + ")")
            else
                title(ax, "by " + rk_names(k))
            end
        end
        linkaxes(psdax, 'xy') %the two spectra on the same axes
    end

    %the slider (finds the panels by their Tag, so it still works in the saved figure)
    npan = numel(useanimals);
    if npan > 1
        uicontrol(rkfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
            'String','animal:', 'HorizontalAlignment','right')
        set(rkfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right arrow keys step the slider too
        uicontrol(rkfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
            'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','animalslider', ...
            'Callback', @(src,evt) set(findobj(src.Parent,'Tag','animalpanel'), {'Visible'}, ...
            num2cell(cell2mat(get(findobj(src.Parent,'Tag','animalpanel'),'UserData')) == round(src.Value))));
    end

    %--- figure 2: each animal's mean TF picture, same color range on every animal ---
    %shown over tf_plot_ms as it is now (narrowing it only needs this section rerun; a wider range than the TF was
    %computed for needs the S1 metrics + TF section rerun first, the title says so)
    tfshow = tf_t >= tf_plot_ms(1) & tf_t <= tf_plot_ms(2); %computed times inside the window
    tfall = [];
    for m = useanimals
        tfall = [tfall; reshape(tf_db{m}(:,tfshow), [], 1)]; %#ok<AGROW>
    end
    tffig = figure();
    set(tffig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout('flow', 'TileSpacing','compact', 'Padding','compact');
    if tf_raw == 1
        tftitle = "S1 (picked shanks) mean TF power, raw dB (linear mean over channels and trials)";
    else
        tftitle = "S1 (picked shanks) mean TF power, dB change from the pre-stim median (" + pre_ms(1) + " to " + ...
            pre_ms(2) + " ms), linear mean over channels and trials";
    end
    if tf_plot_ms(1) < tf_t(1) || tf_plot_ms(2) > tf_t(end)
        tftitle = [tftitle; "(TF computed only for " + tf_t(1) + " to " + tf_t(end) + ...
            " ms: rerun the S1 metrics + TF section for the wider tf_plot_ms)"];
    end
    title(tl, tftitle)
    for m = useanimals
        ax = nexttile(tl);
        imagesc(ax, tf_t(tfshow), tf_frex, tf_db{m}(:,tfshow))
        axis(ax, 'xy')
        xlim(ax, tf_plot_ms)
        if tf_raw == 1
            clim(ax, prctile(tfall, [1 99]))
        else
            tflim = max(prctile(abs(tfall),99), eps); %99th percentile, so one outlier doesn't wash it out
            colormap(ax, bwr)
            clim(ax, [-tflim tflim])
        end
        xline(ax, 0, 'k')
        title(ax, mice(m), 'Interpreter','none')
        xlabel(ax, 'ms')
        ylabel(ax, 'Hz')
    end
    cb = colorbar(ax);
    cb.Layout.Tile = 'east';
    cb.Label.String = 'dB';
    drawnow

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(rkfig,[save_directory '\Figures_StochResMulti\S1_trialrank'],'compact')
        savefig(tffig,[save_directory '\Figures_StochResMulti\S1_meanTF'],'compact')
    end

    %the S1 part of the report (these sections run after the post-run report; its own variable, so a rerun doesn't
    %pile up copies in report)
    report_s1 = strings(0,1);
    report_s1(end+1) = "S1 (probe 2, picked shanks):";
    s1gb = 0;
    for m = 1:nmice
        s1gb = s1gb + numel(lfp_s1{m})*4/1e9;
        if ntrials(m) == 0
            continue
        end
        report_s1(end+1) = "   " + mice(m) + ": " + numel(chanlist_s1{m}) + " kept channels, shanks " + ...
            strjoin(string(s1_shanks{m}), " ") + " picked (" + sum(s1_use{m}) + " channels)"; %#ok<SAGROW>
        if isempty(rk_rho{m}) == false
            report_s1(end+1) = "      ranking agreement (Spearman): peak vs " + rk_names(2) + " " + compose("%.2f",rk_rho{m}(1,2)) + ...
                ", peak vs " + rk_names(3) + " " + compose("%.2f",rk_rho{m}(1,3)) + ", " + rk_names(2) + " vs " + ...
                rk_names(3) + " " + compose("%.2f",rk_rho{m}(2,3)) + " (peak on ch " + strjoin(string(rk_pkch{m}'), ", ") + ")"; %#ok<SAGROW>
        end
    end
    report_s1(end+1) = "S1 LFP held in memory: " + compose("%.2f",s1gb) + " GB";
    disp(join(report_s1, newline))
end


%% Data Analysis: V1 trial ranking + S1 vs V1 rank correlations

%rank the V1 trials (every kept V1 channel): each trial's 400-1400 ms % change per frequency (tc_trdlin, the time
%course's added power averaged over the null_post_ms windows), median over channels, summed over the frequencies of
%each v1rk_bands range; the 4th ranking adds the v1rk_sum ranges together. Then every S1 ranking (3) against every V1
%ranking (4) within each animal, on trial ranks only (Spearman: the trial numbers are just labels). Across animals:
%mean Fisher z per S1 x V1 pair, tested against 0 (descriptive: S1 and V1 also co-vary without a stimulus, the
%stim-free null comes next)
if do_s1 == 1
    if exist('tc_trdlin','var') == false
        error('The V1 ranking needs tc_trdlin: run the time course section (do_tc = 1) first')
    end
    disp('S1 vs V1: V1 trial ranking + rank correlations')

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
        if isempty(rk_order{m}) || isempty(tc_trdlin{m})
            continue
        end
        ntr = ntrials(m);
        v1rk_spec{m} = double(reshape(median(tc_trdlin{m},2,'omitnan'), numel(tc_f), ntr)); %median over channels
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
        rk_all{m} = [-rk_peak{m} rk_dlf{m} rk_plf{m} v1rk_inc{m}];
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


%% Data Visualization: V1 trial rankings + S1 vs V1 rank comparison

%figure 1, one panel per animal (slider): the V1 trials ranked by each % change sum (same layout as the S1 ranking
%figure): rank bars colored by trial number, the spread of each value, the weakest (blue) vs strongest (red) trial's
%percent change per frequency (dashed lines = the range edges)
%figure 2, one panel per animal (slider): all 7 rankings side by side (the same trial has the same color in every
%bar), the 7 x 7 Spearman matrix (S1 x V1 block outlined), and the 12 S1 x V1 rank scatters
%figure 3: across animals, the mean rho per S1 x V1 pair, each animal's rho, and the results table
%(only needs the section above)
if do_s1 == 1
    weakcol = [0.10 0.35 0.85]; %weakest trial(s)
    strongcol = [0.85 0.10 0.10]; %strongest trial(s)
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
        ntr = ntrials(m);
        nx = max(1, min(rk_next, floor(ntr/2))); %trials averaged at each end
        pan = uipanel(v1fig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, nV, 3, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char(mice(m) + " V1 (" + numel(chanlist{m}) + " channels), " + ntr + ...
            " trials: rankings by the 400-1400 ms % change, summed over each range"), 'Interpreter','none')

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
        ntr = ntrials(m);
        pan = uipanel(cmpfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, 1, 7, 'TileSpacing','compact', 'Padding','compact'); %bars | matrix (2 wide) | scatters (4 wide)
        title(tl, char(mice(m) + ", " + ntr + " trials: S1 vs V1 trial rankings (Spearman on ranks; S1 and V1 " + ...
            "also co-vary without a stimulus, the stim-free null comes next)"), 'Interpreter','none')

        %column 1: all 7 rank bars, S1 then V1
        ax = nexttile(tl, 1);
        image(ax, [rk_order{m} v1rk_order{m}], 'CDataMapping','scaled') %row = rank, value = trial number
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
                plot(ax, tiedrank(-rk_all{m}(:,i)), tiedrank(-rk_all{m}(:,nS+j)), 'o', 'MarkerSize',3, ...
                    'MarkerFaceColor','k', 'MarkerEdgeColor','none')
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
        s1vals{m} = [rk_peak{m} rk_dlf{m} rk_plf{m}];
    end
    s1units = ["neg peak (uV)", rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz change (uV^2/Hz)", ...
        rk_lf_hz(1) + "-" + rk_lf_hz(2) + " Hz absolute (uV^2/Hz)"];
    valfig = figure();
    set(valfig, 'Position', get(0, 'Screensize'));
    for a = 1:npan
        m = useanimals(a);
        pan = uipanel(valfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','animalpanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, nS, nV, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char(mice(m) + ", " + ntrials(m) + " trials: S1 vs V1, actual values (Spearman rho on the plotted values)"), ...
            'Interpreter','none')
        for i = 1:nS
            for j = 1:nV
                ax = nexttile(tl, (i-1)*nV + j);
                plot(ax, s1vals{m}(:,i), v1rk_inc{m}(:,j), 'o', 'MarkerSize',4, 'MarkerFaceColor','k', 'MarkerEdgeColor','none')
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
        savefig(v1fig,[save_directory '\Figures_StochResMulti\V1_trialrank'],'compact')
        savefig(cmpfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare'],'compact')
        savefig(valfig,[save_directory '\Figures_StochResMulti\S1V1_valuecompare'],'compact')
        savefig(popfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare_animals'],'compact')
        savefig(tabfig,[save_directory '\Figures_StochResMulti\S1V1_rankcompare_table'],'compact')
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


%% Data Analysis: S1 vs V1 per-frequency trial correlation (% change spectra)

%for each frequency: do trials with a bigger S1 % change also have a bigger V1 % change? Both areas the same measure,
%each trial's 400-1400 ms % change per frequency (the time course added power: mean over the tc_post windows minus the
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
    disp('S1 vs V1: per-frequency trial correlation')

    %only the baseline and post windows are needed (the time course grid)
    spwin = find(tc_base | tc_post); %windows computed
    spbase = tc_base(spwin); %which of them are baseline
    sppost = tc_post(spwin); %and which are post

    s1sp_spec = cell(1,nmice); %{animals} [tc_f x trials] % change, median over the picked S1 channels
    sp_rho = cell(1,nmice); %{animals} [tc_f x 1] Spearman S1 vs V1 across trials
    sp_p = cell(1,nmice); %{animals} [tc_f x 1] its p
    sp_rhoall = nan(nmice, tc_nf); % [animals x tc_f]
    for m = 1:nmice
        if isempty(v1rk_spec{m}) || any(s1_use{m}) == false
            continue
        end
        ntr = ntrials(m);
        X = lfp_s1{m}(:,:,s1_use{m}); % [trials x t_lfp x picked channels] uV, single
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
            ntr = ntrials(m);

            %each area: the spectra of every stim-free window (wst), then each fake onset's change and baseline
            numA = cell(1,2); %{V1, S1} [(freqs*channels) x (trials*fake onsets)] uV^2/Hz, mean of the post windows minus the baseline, column = trial + (onset-1)*trials
            baseA = cell(1,2); %{V1, S1} the same shape, median of the baseline windows
            nchA = zeros(1,2);
            for ar = 1:2
                if ar == 1
                    X = lfp_raw{m}; % [trials x t_lfp x kept V1 channels] uV, single
                else
                    X = lfp_s1{m}(:,:,s1_use{m}); % [trials x t_lfp x picked S1 channels] uV, single
                end
                nch = size(X,3);
                PL = zeros(tc_nf,nch,ntr,nw,'single'); % [freqs x channels x trials x windows] uV^2/Hz
                for ch = 1:nch
                    for iw = 1:nw
                        Y0 = double(X(:, t_lfp >= wst(iw) & t_lfp < wst(iw) + tc_win_ms, ch))'; % [window samples x trials]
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


%% Data Visualization: S1 vs V1 per-frequency trial correlation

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
    title(["S1 vs V1 per frequency: 400-1400 ms % change of each trial, " + max(sp_n) + " animals, mean via Fisher z", ...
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
            title(ax, {char(mice(m) + ": " + ntrials(m) + " trials, real rho vs its stim-free null"), ...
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
        savefig(spfig,[save_directory '\Figures_StochResMulti\S1V1_perfreq_corr'],'compact')
        if sp_hasnull == true
            savefig(spnfig,[save_directory '\Figures_StochResMulti\S1V1_perfreq_corr_null_peranimal'],'compact')
        end
    end

    %the per-frequency part of the report
    report_sp = strings(0,1);
    report_sp(end+1) = "S1 vs V1 per-frequency trial correlation (400-1400 ms % change, Spearman, mean via Fisher z):";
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



%Now beginning the factor analysis



%% Data Visualization: every trial stacked, V1 (Light shank, 2nd channel) vs S1 (biggest negative peak)

%every good trial of one animal, each a fixed distance below the last (trial 1 at the top, recording order = rows of
%lfp_raw / lfp_s1, the same trial numbers as rk_order), bandpassed. Two channels:
%  V1 = the stk_v1_row-th kept channel from the top of the V1 shank with the highest ShankLabels.(stk_v1_label) score
%       (the same rule as NNx_StochRes_MUA_singleanimal.m)
%  S1 = the picked-shank channel with the most negative trial-mean peak in rk_peak_ms (rk_pkch{m}(1), S1 metrics section)
%one slider steps through the animals, a 2nd one shows V1, probe 2 (S1) or both on the same axes (same spacing, so a
%trial's two traces sit at the same height). Needs the S1 sections (loading, shank pick, metrics) run first

%settings for this section only
stk_hz = [3 80]; %Hz, bandpass for the plotted trials (zero-phase Butterworth)
stk_plot_ms = [-500 1500]; %ms, stretch shown
stk_spacing_uv = []; %uV between stacked trials; [] = 4 x the median trial SD of each animal (auto)
stk_v1_label = "Light"; %ShankLabels score: the V1 shank with the highest one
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

%one panel per animal: pick its two channels, filter their trials, stack them
stk_v1ch = nan(nmice,1); %raw channel ID shown per animal (NaN = animal left out)
stk_s1ch = nan(nmice,1);
stk_notes = strings(0,1); %animals left out and why (for the report)
stkuse = []; %animals with a panel
stkfig = figure();
set(stkfig, 'Position', get(0, 'Screensize'));
for m = 1:nmice
    ntr = ntrials(m);
    if ntr == 0 || isempty(rk_pkch{m})
        stk_notes(end+1) = mice(m) + ": no trials or no picked S1 channels, left out"; %#ok<SAGROW>
        continue
    end
    if size(lfp_s1{m},1) ~= ntr
        stk_notes(end+1) = mice(m) + ": S1 and V1 trial counts differ, left out"; %#ok<SAGROW>
        continue
    end

    %V1 channel: the shank with the highest stk_v1_label score, its kept channels top to bottom, the stk_v1_row-th
    pinfo = load(fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat"),'ProbeInfo');
    pinfo = pinfo.ProbeInfo;
    lab = char(stk_v1_label);
    if isfield(pinfo,'ShankLabels') == false || numel(pinfo.ShankLabels) < mouseProbe(m) ...
            || isstruct(pinfo.ShankLabels{mouseProbe(m)}) == false || isfield(pinfo.ShankLabels{mouseProbe(m)}, lab) == false
        stk_notes(end+1) = mice(m) + ": no ShankLabels." + stk_v1_label + " on the V1 probe, left out"; %#ok<SAGROW>
        continue
    end
    [~,v1shank] = max(pinfo.ShankLabels{mouseProbe(m)}.(lab)); %shank with the highest score
    keptv = pmaps{m}(:,v1shank); %that shank, top to bottom
    keptv = keptv(keptv > 0 & ismember(keptv, chanlist{m})); %its kept channels only, still top to bottom
    if numel(keptv) < stk_v1_row
        stk_notes(end+1) = mice(m) + ": V1 shank " + v1shank + " has only " + numel(keptv) + " kept channels, left out"; %#ok<SAGROW>
        continue
    end
    stk_v1ch(m) = keptv(stk_v1_row);

    %S1 channel: most negative trial-mean peak of the picked shanks (rk_pkch is sorted most negative first)
    stk_s1ch(m) = rk_pkch{m}(1);
    s1shank = chshank_s1{m}(chanlist_s1{m} == stk_s1ch(m));

    %both channels' trials, bandpassed on the whole stored stretch, then cut to the shown stretch
    v1tr = filtfilt(stk_sos, stk_g, double(lfp_raw{m}(:,:,chanlist{m} == stk_v1ch(m)))'); % [t_lfp samples x trials] uV
    s1tr = filtfilt(stk_sos, stk_g, double(lfp_s1{m}(:,:,chanlist_s1{m} == stk_s1ch(m)))');
    v1tr = v1tr(stkidx,:); % [shown samples x trials] uV
    s1tr = s1tr(stkidx,:);

    %how far apart, and each trial's height (trial 1 at the top)
    if isempty(stk_spacing_uv) == true
        spacing = 4*median([std(v1tr,0,1) std(s1tr,0,1)]); %auto: 4 x the typical trial SD (both channels)
    else
        spacing = stk_spacing_uv;
    end
    offs = -(0:ntr-1)*spacing; % [1 x trials] uV

    %the panel, then every trial at its own height (UserData 1 = V1, 2 = S1, for the view slider)
    stkuse(end+1) = m; %#ok<SAGROW>
    pan = uipanel(stkfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
        'Tag','stkpanel', 'UserData',numel(stkuse), 'Visible', numel(stkuse) == 1);
    ax = axes(pan);
    hold(ax,'on')
    hv = plot(ax, t_stk, v1tr + offs, 'k-', 'LineWidth',0.5, 'Tag','stkline', 'UserData',1);
    hs = plot(ax, t_stk, s1tr + offs, 'r-', 'LineWidth',0.5, 'Tag','stkline', 'UserData',2);
    xline(ax, 0, 'b', 'LineWidth',1) %stim onset
    hold(ax,'off')
    xlim(ax, stk_plot_ms)
    ylim(ax, [-(ntr-1)*spacing - 2*spacing, 2*spacing])
    tickstep = max(1, round(ntr/25)); %don't label every trial when there are hundreds
    yticks(ax, fliplr(offs(1:tickstep:ntr))) %yticks has to go low to high
    yticklabels(ax, string(fliplr(1:tickstep:ntr)))
    xlabel(ax, 'ms')
    ylabel(ax, 'trial (row of lfp\_raw / lfp\_s1)')
    legend(ax, [hv(1) hs(1)], ["V1 ch" + stk_v1ch(m), "S1 ch" + stk_s1ch(m)], 'Location','northeastoutside')
    title(ax, {char(mice(m) + ": all " + ntr + " trials, " + stk_hz(1) + "-" + stk_hz(2) + " Hz bandpass, " + ...
        compose("%.0f",spacing) + " uV apart"), ...
        char("V1 (black): ch" + stk_v1ch(m) + ", shank " + v1shank + " (highest " + stk_v1_label + " score), kept channel " + ...
        stk_v1_row + " from the top   |   S1 (red): ch" + stk_s1ch(m) + ", shank " + s1shank + ...
        " (most negative trial-mean peak, " + rk_peak_ms(1) + "-" + rk_peak_ms(2) + " ms)")}, 'Interpreter','none')
end
clear pinfo v1tr s1tr

%the animal slider (finds the panels by their Tag, so it still works in the saved figure)
npan = numel(stkuse);
if npan > 1
    uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.02 0.008 0.08 0.03], ...
        'String','animal:', 'HorizontalAlignment','right')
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
    num2cell(cell2mat(get(findobj(src.Parent,'Tag','stkline'),'UserData')) ~= 3 - round(src.Value))));
set(stkfig, 'WindowKeyPressFcn',@animalslider_keypress) %left / right = animal, up / down = view, no click on the bars needed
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
for m = stkuse
    report_stk(end+1) = "   " + mice(m) + ": V1 ch " + stk_v1ch(m) + ", S1 ch " + stk_s1ch(m); %#ok<SAGROW>
end
report_stk = [report_stk(:); "   " + stk_notes(:)]; %(:) = both columns, (end+1) grows them into rows
disp(join(report_stk, newline))




%Now the local functions for the slider figures. MATLAB wants these at the very end of the script

function animalslider_keypress(fig,evt)
%keys for the slider figures, no need to click a slider bar first: left / right = previous / next animal (the
%'animalslider'), up / down = the 'viewslider' if the figure has one (stacked trials: V1 / probe 2 / both)
switch evt.Key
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


