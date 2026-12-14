% NNx_StochRes_StateEffects_multianimal.m
%
% Description: stochastic resonance (SR) across animals, the state part: can V1's light responsiveness be predicted?
%   In the light and the light + whisker recordings, V1 cycles through phases of bigger and smaller light responses
%   (very clear in some animals, less so in others). That state effect is much bigger than any whisker SR effect, so it
%   has to be understood first. And if the state can be read from pre-stim V1 activity, it gives SR a built-in
%   modulation of how close the input sits to threshold.
%   Step 1 (this script): every file on its own (each recording is one unit; the condition is only a label, nothing is
%   pooled and L vs LW is not compared here). One V1 channel per animal: the v1_row-th kept channel from the top of the
%   shank with the highest ShankLabels.(v1_label) score (2nd channel of the peak Light shank). Per trial:
%     - light response strength, 3 measures, made exactly as NNx_SummaryAnalysis_MultiMouse_allChannels.m does:
%         LFP RMSsum (All_LFPRMSsum): 1-150 Hz bandpass, 25 ms RMS envelope, area over rms_ms (75-3000 ms), uV*ms
%         LFP negative peak (P1_LFPPeak): 11 ms moving mean, sign flipped, highest local max in peak_ms (75-350 ms), uV
%         MUA AUC (All_MUAAUC): spikes in 1 ms bins, 50 ms moving mean -> spikes/s, area over auc_ms (75-3000 ms)
%       (none of the three is baselined, as in the summary script)
%     - pre-stim spectrum features (pre_ms, -2300 to -300 ms, multitaper): mean power in each band, the power ratio of
%       every pair of bands (ratio_pairs), and a knee 1/f fit of each trial's spectrum (offset, exponent, knee frequency).
%       The spectrum is the V1 channel's, or (pre_chans) the mean spectrum of every kept channel on the pre_nshanks
%       shanks with the highest v1_label score, or of the whole probe. The response always comes from the V1 channel
%   Then each feature vs each response measure across the trials of a file (Spearman), and across files: mean rho
%   (Fisher z) tested against 0 (t-test + signrank, Holm over every feature x measure). Files of one animal are not
%   independent, so the across-file test is a first look, not the final word.
%   Figures: each file's response over the recording, each file's rho heatmap, every file's rho together, (plot_scatter)
%   every trial's response vs each feature in real values, per animal (color = condition, marker = file number), to check
%   the shape behind the rho, and (plot_spectra) every trial's pre-stim log-log spectrum per animal, colored deep purple
%   (weakest response) to burnt orange (strongest), with a 2nd figure: a normal fit to each animal's response values, the
%   mean spectrum of the trials in six SD bands (<= -3, -3 to -2, -2 to -1, 1 to 2, 2 to 3, >= 3 SD; blue to red) + the
%   true mean, below it the response over the recording (all the animal's files on one axis, the fit's SD band edges
%   dotted), and every animal's histogram outline of the response in its real units (this animal bold, the others faint).
%   Just for fun (sd_pooled = 1): one last panel on its animal slider with every trial of every file pooled as one animal.
%   Right after it, the alternative to the SD bands (responses are basically never normal; settings at its section top),
%   each file on its own: ceiling = mean response of the cl_ntop (3) biggest trials, every trial as % of it, the
%   reference spectrum = the mean log (dB) pre-stim spectrum of those top trials, fixed % bins (cl_edges: <20, 20-40,
%   40-60, 60-80, >=80%, the same in every file), and each bin's mean log spectrum minus the reference (dB). No bin is
%   left out for its trial count. Figure per file x measure: the bin spectra, a histogram of the % (bars in their bin's
%   color), the % over the recording. The same once more with every file pooled before the ceiling (every animal, both
%   conditions; the last slider position). Then, as Carozzo & Sannita 2021 Fig. 2 / 3: every trial of every file on one
%   plot, x = its pre-stim power in each cr_bands range (3-45, 55-80 Hz), y = its response in true units and as % of its
%   file's ceiling, a dashed quadratic per file and a black one over every trial (R^2, inverted U or not).
%   COMMENTED OUT for now (no phase x response correlation found; kept for later), after the save, its settings at the
%   section top: the phase of the slow rhythm (ph_bands, 1-4 Hz and
%   1 Hz steps up to 5 Hz) at stimulus onset vs the response. Phase from pre-stim data only, by AR forecasting (100 Hz,
%   zero-phase bandpass, AR model forecast past 0, Hilbert; median error ~10-15 deg on synthetic sines). Per file: circular-linear
%   r with a trial-shuffle p, the preferred phase, the mean response per phase bin; across files: the mean r vs the
%   shuffles and a Rayleigh test of the preferred phases. It prints report_ph and adds its results to the saved .mat.
%   Then (a viewer, settings at its top): every trial of a file stacked, bandpassed, V1 and/or probe 2 (S1) on one
%   axes, as the whisker script's stacked trials (more spread out, thicker lines; the same spacing and y range in every
%   file, so they compare). Probe 2 channel = its kept channel
%   with the most negative trial-mean peak over the animal's files (or set by hand, stk_p2ch); reloads every file.
%   Press s on it to sort the trials by RMSsum (stk_sort_resp), biggest on top; s again = recording order. i / o step
%   the spacing through stk_spacings (100-500 uV), every file at once.
%   Last, the S1 state part (settings at the top of its first section): is the state in S1 too? Reloads every file,
%   each kept S1 channel's (ProbeMaps{s1_prb}) multitaper pre_ms spectrum per trial, then you pick the S1 shanks by eye
%   (probe-layout trial means of the s1_pick_con = lightwhisker trials only, inputdlg + questdlg as the
%   WhiskerOnlyEffects script; or set them in
%   s1_shanks_set). Each trial's S1 spectrum = the mean over the picked channels, the same features, then per file (vs
%   the V1 response, the same trials): S1 feature vs response (Spearman), each V1 feature vs the same S1 feature
%   (Spearman, the V1 <-> S1 link), and S1 feature vs response with the same V1 feature held constant (partial Spearman,
%   does S1 add anything?); across files as the V1 part (Fisher z, t-test + signrank, Holm per question). Prints
%   report_s1, adds its results to the saved .mat, figures: each file's four heatmaps side by side, every file together
%   Later parts (not here yet):
%     - the S1 link: whisker-driven noise vs the stability of the V1 response
%
% Inputs:
%   User-set config (Setup section): mice, region, condis, tr_conditional_use, directories, response channel rule,
%     windows (ms), response measure settings, spectrum + bands, stats + plot toggles
%   <lfp_dir>\<animal>\<animal>-<stim>-LFP.mat, picked with uipickfiles (one picker per condis entry, all animals at
%     once), variables:
%     stim_lfp_stimchunks (double, trials x samples x channels) - LFP in uV, 1 kHz, stimulus onset at sample
%       stim_onset_lfp (5001), -5000 to +9999 ms (NNx_BaseAnalysis.m); lowpassed at 300 Hz, no highpass
%     tr_keep (double, 1 x trials kept) - trial numbers (rows of stim_lfp_stimchunks)
%     tr_remove (double, 1 x trials kept) - 0/1 mask over tr_keep, 1 = bad trial
%     tr_remove_conditional (table, optional) - Name, TrialIdx (tr_keep values) per conditional trial set
%   <spike dir>\<animal>\<animal>-<stim>-spiking_results.mat (do_mua = 1; the LFP path with \LFP\ -> \Spiking\ and
%     -LFP.mat -> -spiking_results.mat, as the summary script finds it; saved -v7.3, read with matfile):
%     stim_spike_stimchunks (double 0/1, trials x samples x channels) - 1 at each threshold crossing onset, 30 kHz,
%       stimulus onset at sample stim_onset_mua (150001)
%     tr_keep, tr_remove - must equal the LFP file's (checked)
%   <probeinfo_dir>\<animal>-ProbeInfo.mat, ProbeInfo fields:
%     .Areas (cell of char) - region name per probe
%     .ProbeMaps (cell {probes}) - [rows x shanks] raw channel IDs, 0 = no site, row 1 = top
%     .Ch_Remove (cell {probes}) - raw channel IDs left out
%     .ShankLabels (cell {probes}) - struct per probe, .Light (1 x shanks) score (NNx_editProbeInfo_ChLabel_StimData.m)
%   Inferred data contracts (not stated upstream, flagged):
%     - channel index (dim 3) of stim_lfp_stimchunks / stim_spike_stimchunks = raw channel ID (ChanIds = 1:Chans)
%     - 1 ms MUA bin k = LFP sample k (stim_onset_mua = (stim_onset_lfp - 1)*30 + 1, checked)
%     - tr_keep order = recording order (the trial axis of the response-over-the-recording figures, ceiling bins too)
%     - -2300 ms is clear of the previous trial's response (the light inter-trial interval is not checked here); the
%       phase section (commented out) uses the whole pre-stim stretch (-5000 ms on), so there the same is assumed from -5000 ms
%     - ShankLabels{V1 probe}.Light has one score per ProbeMaps column (shank) (also ranks the shanks for pre_chans = 2)
%     - S1 = ProbeMaps{2} (stacked-trials viewer stk_p2, S1 part s1_prb), its channels in the same stim_lfp_stimchunks
%       (dim 3 = raw ID), the same trial rows as V1's (trnum)
%     - -2300 ms is clear of the previous trial's response on S1 too (S1 part)
%     - every file holds the same number of samples per trial (checked)
%
% Outputs: saved to <save_directory>\StochRes_multi\StochRes_multi_state.mat in the last section (results only, not
%   lfp_v1 / mua_bins), plus figures in <save_directory>\Figures_StochResMulti (plotsave = 1). Workspace variables:
%   settings (struct) - every Setup value + run_date
%   report (string, lines x 1) - the post-run summary, also printed at the end; run_notes (string) - problems found
%   mouseProbe (animals x 1) - probe used; chanlist (cell {animals}) - (channels x 1) kept raw channel IDs
%   v1ch, v1shank (animals x 1) - the response channel (raw ID) and its shank (ProbeMaps column); NaN = animal left out
%   filesused (string, files x 4) - animal, condition, file, trials left out by tr_conditional_use
%   filemouse, filecon (1 x files) - index into mice / condis of each file
%   trnum (cell {files}) - (trials x 1) tr_keep value of each good trial (recording order)
%   prech (cell {animals}) - (channels x 1) raw channel IDs of the pre-stim spectrum; pre_txt (animals x 1 string) - its
%     description (titles, report)
%   lfp_v1 (cell {files}) - (single, trials x samples) uV, the whole trial of the V1 channel (not saved)
%   lfp_pre (cell {files}) - (single, trials x pre samples x prech channels) uV, pre_ms only, pre_chans 2 / 3 (not saved)
%   t_lfp (1 x samples) - ms of each LFP sample, 0 = stimulus onset
%   mua_bins (cell {files}) - (single 0/1, trials x bins) any spike per 1 ms bin, only around auc_ms (not saved);
%     t_mua (1 x bins) ms; hasmua (1 x files, logical) - spiking file found and loaded
%   resp (cell {files}) - (trials x 3) RMSsum (uV*ms), negative peak (uV, positive value), MUA AUC (spikes/s*ms; NaN
%     without a spiking file); resp_names, resp_units (1 x 3 string)
%   peak_t (cell {files}) - (trials x 1) ms post stimulus of the negative peak (NaN = no local max in peak_ms)
%   spec_f (freqs x 1) - Hz, psd_hz range; pre_psd (cell {files}) - (freqs x trials) uV^2/Hz, each trial's pre_ms
%     multitaper spectrum (mean over the prech channels with pre_chans 2 / 3)
%   ap_q (cell {files}) - (trials x 3) knee model [b sqrt(k) exponent] (log10 power); ap_r2 (cell {files}) -
%     (trials x 1) fit R^2 (every fit point, rhythms included)
%   feat (cell {files}) - (trials x features) band powers (uV^2/Hz), band ratios, 1/f offset (dB), exponent, knee (Hz);
%     feat_names (1 x features string)
%   st_rho, st_p (cell {files}) - (features x 3) Spearman rho / p of each feature vs each response measure, across the
%     trials of the file (NaN with fewer than min_trials trials)
%   st_rhoall (files x features x 3) - the same rho in one array
%   st_n, st_meanrho (features x 3) - files used, mean rho via Fisher z
%   st_pt, st_psr, st_pholm (features x 3) - t-test and signrank of z vs 0 across files, Holm-corrected t-test p
%   Ceiling bins (files with fewer than min_trials trials of a measure stay empty / NaN). Every cl_* below has one
%   more entry than there are files: entry nfiles + 1 = every file with trials pooled (stacked in file order):
%     cl_labels (1 x bins string) - bin names; cl_ceiling (files + 1 x 3) - ceiling, response units
%     cl_topidx (cell {files + 1}) - (cl_ntop x 3) the ceiling's trials (rows of resp{file}; pooled: stacked rows)
%     cl_poolfile, cl_pooltrial (pooled trials x 1) - the file and tr_keep value of each pooled (stacked) trial
%     cl_pct, cl_bin (cell {files}) - (trials x 3) each trial's % of the ceiling and its bin
%     cl_ref (cell {files}) - (freqs x 3) dB, mean log pre-stim spectrum of the ceiling's trials
%     cl_binspec (cell {files}) - (freqs x bins x 3) dB, each bin's mean log spectrum minus cl_ref (NaN = empty bin)
%     cl_binn, cl_binresp (cell {files}) - (bins x 3) trials per bin, their mean true response (response units)
%   All trials (Carozzo & Sannita style): cr_names (1 x ranges string); cr_pow (cell {files}) - (trials x ranges)
%     uV^2/Hz, mean pre-stim power in each cr_bands range; quadratic over every trial, per range x measure x y scale
%     (1 = true units, 2 = % of the ceiling): cr_fitp (... x 3) and cr_fitmu (... x 2) - polyfit with centering
%     (curve = polyval(p, x, [], mu); x = log10 power with cr_logx = 1), cr_fitr2 - R^2, cr_fitpeak - uV^2/Hz, x of
%     its vertex, cr_fitinv (logical) - negative x^2 term with the vertex inside the data; cr_filefit (cell {files}) -
%     (ranges x 3 x 2 x 5) each file's [p mu]
%   Phase section (commented out for now, so none of these are made; when on, added to the .mat with -append; files =
%     the ones with correlations, the rest stay empty):
%     settings_ph (struct) - its settings; report_ph (string, lines x 1) - its report lines
%     ph_names (1 x bands string); ph_bincent (1 x bins) rad, phase bin centers
%     ph_phase (cell {files}) - (trials x bands) rad, phase at onset (0 = peak of the band-passed LFP)
%     ph_unifp, ph_unifp2 (cell {files}) - (1 x bands) Rayleigh p of the trial phases / of the doubled phases (one
%       cluster / two opposite clusters; they should be uniform)
%     ph_r, ph_p, ph_pref (cell {files}) - (bands x 3) circular-linear r, its shuffle p, preferred phase (rad)
%     ph_bin (cell {files}) - (bins x bands x 3) mean response per phase bin
%     ph_rshuf (cell {files}) - (single, bands x 3 x ph_nshuf) r of the trial shuffles
%     ph_nfiles, ph_meanr, ph_ppop, ph_rayp, ph_meanpref (bands x 3) - across files: files used, mean r, shuffle p of
%       the mean r, Rayleigh p of the preferred phases, their mean direction (rad)
%   Stacked-trials viewer (workspace only, not saved): stk_v1tr, stk_p2tr (cell {files}) - (shown samples x trials) uV,
%     bandpassed; t_stk (1 x samples) ms; stk_p2used (animals x 1) probe 2 channel shown; report_stk (string) - printed
%   S1 part (added to the .mat with -append; files = the ones with correlations, the rest stay empty / NaN):
%     settings_s1 (struct) - its settings; report_s1 (string, lines x 1) - its report lines, printed
%     pmaps_s1 (cell {animals}) - [rows x shanks] raw channel IDs; chanlist_s1, chrow_s1, chshank_s1 (cell {animals}) -
%       (channels x 1) kept S1 raw channel IDs, their ProbeMaps row and shank
%     s1_shanks (cell {animals}) - (1 x shanks) the picked shanks; s1_use (cell {animals}) - (channels x 1, logical)
%       chanlist_s1 channels on them
%     s1_psdch (cell {files}) - (single, freqs x trials x kept S1 channels) uV^2/Hz, each channel's spectrum (not saved)
%     pre_psd_s1 (cell {files}) - (freqs x trials) uV^2/Hz, mean over the picked channels; ap_q_s1, ap_r2_s1, feat_s1 -
%       as ap_q, ap_r2, feat (same feature columns, feat_names)
%     st_rho_s1, st_p_s1 (cell {files}) - (features x 3) S1 feature vs response, Spearman; st_rhoall_s1 (files x
%       features x 3); st_n_s1, st_meanrho_s1, st_pt_s1, st_psr_s1, st_pholm_s1 (features x 3) - across files, as st_*
%     pc_rho, pc_p (cell {files}) - (features x 3) S1 feature vs response with the same V1 feature held constant
%       (partial Spearman); pc_rhoall (files x features x 3); pc_n, pc_meanrho, pc_pt, pc_psr, pc_pholm (features x 3)
%     lk_rho, lk_p (files x features) - each V1 feature vs the same S1 feature, Spearman across trials; lk_n,
%       lk_meanrho, lk_pt, lk_psr, lk_pholm (features x 1) - across files
%
% Dependencies: NNx_BaseAnalysis*.m (LFP + spiking files, ProbeInfo); NNx_editProbeInfo_ChLabel_StimData.m
%   (ShankLabels.Light); NNx_TrialRemove_Conditional(_callable).m (tr_remove mask format, tr_remove_conditional sets);
%   uipickfiles.m; Signal Processing Toolbox (butter, zp2sos, filtfilt, envelope, dpss); Statistics Toolbox (corr,
%   partialcorr, ttest, signrank); MATLAB R2022a+ (clim, tiledlayout).
%   The response measures are the ones in NNx_SummaryAnalysis_MultiMouse_allChannels.m; the 1/f fit is the one in
%   NNx_StochRes_WhiskerOnlyEffects_multianimal.m / NNx_StochRes_MUA_singleanimal.m.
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

%which conditions? (you'll pick each one's files next, every animal at once. Every file is analyzed on its own, the
%condition is just a label)
condis = {'light','lightwhisker'};

%leave out trials flagged under these conditional trial set names? (made with NNx_TrialRemove_Conditional.m,
%e.g. {"whisker_twitch_artifact"}). {} = no, only tr_remove
tr_conditional_use = {};

%where are the LFP and ProbeInfo files? (the spiking files are found from the LFP path: \LFP\ -> \Spiking\)
lfp_dir = 'E:\Roy\Processed Silicon Probe Data\LFP';
probeinfo_dir = 'E:\Roy\Processed Silicon Probe Data\ProbeInfo';

%Where should I, Matlab, put the results?
save_directory = 'C:\Users\rmissa\Desktop\StochRes_multi_test'; %results in \StochRes_multi, figures in \Figures_StochResMulti
% save_directory = 'E:\Roy\Processed Silicon Probe Data\StochRes';

%%%The V1 channel (one per animal)%%%
v1_label = "Light"; %ShankLabels score: the V1 shank with the highest one
v1_row = 2; %its 2nd kept channel from the top

%%%Windows%%%
stim_onset_lfp = 5001; %sample of stimulus onset (0 ms) in stim_lfp_stimchunks, 1 kHz
stim_onset_mua = 150001; %and in stim_spike_stimchunks, 30 kHz
fs_mua = 30000; %Hz, spiking file sampling rate
pre_ms = [-2300 -300]; %ms, the pre-stim stretch whose spectrum gives the features
rms_ms = [75 3000]; %ms, RMSsum window (the summary script's All window)
peak_ms = [75 350]; %ms, negative peak window (the summary script's P1 window)
auc_ms = [75 3000]; %ms, MUA AUC window (the summary script's All window)

%%%Response measures (as NNx_SummaryAnalysis_MultiMouse_allChannels.m)%%%
lfp_band = [1 150]; %Hz, bandpass for the RMS envelope
rms_win_ms = 25; %ms, RMS envelope window
peak_smooth_ms = 11; %ms, moving mean used to find the negative peak
mua_smooth_ms = 50; %ms, moving mean that turns the 1 ms spike bins into a rate
%load the MUA too? (needs the spiking files; only the V1 channel and the AUC window are read, so it's quick)
do_mua = 1;
    % 0 = no, LFP measures only
    % 1 = yes

%%%Pre-stim spectrum%%%
%whose pre-stim spectrum gives the features? (the response always comes from the V1 channel)
pre_chans = 2;
    % 1 = the V1 channel only
    % 2 = mean spectrum of every kept channel on the pre_nshanks shanks with the highest v1_label score
    % 3 = mean spectrum of every kept channel on the whole probe
pre_nshanks = 3; %shanks used with pre_chans = 2
psd_nw = 2; %multitaper time-halfbandwidth (smooths each spectrum over +/- psd_nw/window length, 1 Hz for 2 s)
psd_hz = [1 150]; %Hz, the spectrum kept (must hold every band and ap_hz)
line_hz = [48 52; 98 102]; %Hz, mains line noise (50 Hz) + harmonic: left out of the band means and the 1/f fit
ap_hz = [3 100]; %Hz, the range the knee 1/f model is fit on
band_names = ["delta","theta","alpha","beta","lowlowgamma","lowgamma"];
band_hz = [1 4; 4 8; 8 15; 15 30; 30 45; 55 80]; %Hz, one row per band (from the low edge, up to but not incl. the high edge)
ratio_pairs = []; %[band A, band B] rows: power of A / power of B. [] = every pair (lower band over higher band)

%%%Statistics%%%
min_trials = 10; %fewest good trials for a file's correlations
min_files = 3; %fewest files for the across-file test

%%%Plotting details%%%
%each file's response measures over the recording? (the cycling itself, a slider steps through the files)
plot_trials = 1;
    % 0 = no
    % 1 = yes
%each file's feature x response correlations? (heatmap, slider)
plot_rho = 1;
%every file's correlations together? (one dot per file, colored by animal)
plot_across = 1;
%every trial's response vs each feature, real values? (one panel per animal x response measure, sliders; to check the
%shape behind the rho)
plot_scatter = 1;
scatter_logx = 1; %feature axis of the band powers and ratios
    % 0 = linear
    % 1 = log (they span orders of magnitude; still the real values)
%every trial's pre-stim spectrum (log-log), colored from deep purple (weakest response) to burnt orange (strongest)?
%plus a 2nd figure: the mean spectrum of the trials in each SD band of a normal fit to the response, with every animal's
%histogram below (one panel per animal x response measure, sliders)
plot_spectra = 1;
%save the figures?
plotsave = 0;

%%%nothing else to fill in%%%


%% Data PreProcessing: windows and bookkeeping

%sizes, sample numbers of each window, and the bands
mice = string(mice); %string array, easier to compare
nmice = numel(mice);
ncond = numel(condis);
fs = 1000; %Hz, LFP sampling rate
preidx = stim_onset_lfp + (pre_ms(1):pre_ms(2)-1); %LFP samples of the pre-stim stretch
rmsidx = stim_onset_lfp + (rms_ms(1):rms_ms(2)); %LFP samples of the RMSsum window (both ends in, as the summary script)
peakidx = stim_onset_lfp + (peak_ms(1):peak_ms(2)); %LFP samples of the peak window
if preidx(1) < 1
    error('pre_ms starts before the trials do')
end

%MUA: 1 ms bins (bin k = LFP sample k), only the bins the AUC needs: the window plus half the moving mean on each side,
%so the rate inside the window is exactly what a moving mean over the whole trial gives
binsz = fs_mua/1000; %spiking samples per 1 ms bin
if stim_onset_mua ~= (stim_onset_lfp - 1)*binsz + 1
    error('stim_onset_mua does not sit in the same 1 ms bin as stim_onset_lfp')
end
kb = floor(mua_smooth_ms/2); %bins movmean looks back
kf = ceil(mua_smooth_ms/2) - 1; %and forward
aucbins = stim_onset_lfp + (auc_ms(1):auc_ms(2)); %bins of the AUC window (both ends in, as the summary script)
muabins = (aucbins(1) - kb):(aucbins(end) + kf); %bins loaded
muasamp = ((muabins(1) - 1)*binsz + 1):(muabins(end)*binsz); %spiking samples loaded
t_mua = muabins - stim_onset_lfp; % [1 x bins] ms of each loaded bin
aucin = (kb + 1):(numel(muabins) - kf); %where the AUC window sits in the loaded bins

%the bands, ratios and feature names
nband = size(band_hz,1);
if numel(band_names) ~= nband
    error('band_names needs one name per band_hz row')
end
if isempty(ratio_pairs)
    ratio_pairs = nchoosek(1:nband, 2); %every pair, lower band first
end
feat_names = [band_names + " power", band_names(ratio_pairs(:,1)) + "/" + band_names(ratio_pairs(:,2)), ...
    "1/f offset", "1/f exponent", "1/f knee"];
nfeat = numel(feat_names);
resp_names = ["LFP RMSsum " + rms_ms(1) + "-" + rms_ms(2) + " ms", "LFP neg peak " + peak_ms(1) + "-" + peak_ms(2) + " ms", ...
    "MUA AUC " + auc_ms(1) + "-" + auc_ms(2) + " ms"];
resp_units = ["uV*ms", "uV", "spikes/s*ms"];
nresp = numel(resp_names);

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

%one flat list of files (every file is its own unit from here on), and which mouse each one is from (file names start
%with animal-)
filepath = {}; %{files} full path of each LFP file
filemouse = []; %index into mice
filecon = []; %index into condis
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
        filepath{end+1} = superCondis_dir{con}{file}; %#ok<SAGROW>
        filemouse(end+1) = m; %#ok<SAGROW>
        filecon(end+1) = con; %#ok<SAGROW>
    end
end
nfiles = numel(filepath);


%% Data Extraction: each animal's probe, kept channels, and the V1 channel

%load each animal's ProbeInfo, find the probe of the region and its kept channels (probe minus Ch_Remove), then the V1
%channel: the shank with the highest v1_label score, its kept channels top to bottom, the v1_row-th one. Last, the
%channels whose mean pre-stim spectrum gives the features (pre_chans)
mouseProbe = zeros(nmice,1); %probe index used per animal
chanlist = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
v1ch = nan(nmice,1); %raw channel ID used per animal (NaN = left out)
v1shank = nan(nmice,1); %its shank (ProbeMaps column)
prech = cell(1,nmice); %{animals} [channels x 1] raw channel IDs of the pre-stim spectrum
pre_txt = strings(nmice,1); %what the pre-stim spectrum is, for the figure titles and the report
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

    %kept channels
    pmap = pinfo.ProbeMaps{prb};
    chremove = [];
    if numel(pinfo.Ch_Remove) >= prb
        chremove = pinfo.Ch_Remove{prb};
    end
    chanlist{m} = setdiff(nonzeros(pmap), chremove(:)); %sorted column of raw channel IDs

    %the V1 channel from the ShankLabels score
    lab = char(v1_label);
    if isfield(pinfo,'ShankLabels') == false || numel(pinfo.ShankLabels) < prb ...
            || isstruct(pinfo.ShankLabels{prb}) == false || isfield(pinfo.ShankLabels{prb}, lab) == false
        run_notes(end+1) = mice(m) + ": no ShankLabels." + v1_label + " on the " + region + " probe, left out"; %#ok<SAGROW>
        continue
    end
    [~,v1shank(m)] = max(pinfo.ShankLabels{prb}.(lab)); %shank with the highest score
    keptv = pmap(:,v1shank(m)); %that shank, top to bottom
    keptv = keptv(keptv > 0 & ismember(keptv, chanlist{m})); %its kept channels only, still top to bottom
    if numel(keptv) < v1_row
        run_notes(end+1) = mice(m) + ": shank " + v1shank(m) + " has only " + numel(keptv) + " kept channels, left out"; %#ok<SAGROW>
        v1shank(m) = NaN;
        continue
    end
    v1ch(m) = keptv(v1_row);

    %the pre-stim spectrum channels: the V1 channel, the kept channels of the top pre_nshanks shanks, or the whole probe
    if pre_chans == 1
        prech{m} = v1ch(m);
        pre_txt(m) = "V1 ch " + v1ch(m);
    elseif pre_chans == 2
        [~,shk] = sort(pinfo.ShankLabels{prb}.(lab), 'descend'); %shanks, highest score first
        shk = shk(1:min(pre_nshanks, numel(shk)));
        prech{m} = intersect(nonzeros(pmap(:,shk)), chanlist{m}); %their kept channels
        pre_txt(m) = "mean of " + numel(prech{m}) + " ch on shanks " + strjoin(string(shk(:)'), " ") + " (top " + ...
            numel(shk) + " " + v1_label + ")";
    else
        prech{m} = chanlist{m};
        pre_txt(m) = "mean of all " + numel(prech{m}) + " kept ch";
    end
end
clear pinfo


%% Data Extraction: load the good trials of every file (V1 channel LFP, whole trial, + its MUA around auc_ms)

lfp_v1 = cell(1,nfiles); %{files} [trials x samples] uV, the whole trial, single
lfp_pre = cell(1,nfiles); %{files} [trials x pre samples x prech channels] uV, single (pre_chans 2 / 3 only)
mua_bins = cell(1,nfiles); %{files} [trials x bins] any spike per 1 ms bin (t_mua), single
trnum = cell(1,nfiles); %{files} [trials x 1] tr_keep value of each good trial
hasmua = false(1,nfiles); %spiking file found and loaded
filesused = strings(nfiles,4); %animal, condition, file, trials left out by tr_conditional_use (for the report)
nsamp = []; %samples per trial (the same in every file)

tic
for file = 1:nfiles
    m = filemouse(file);
    con = filecon(file);
    [~,fname] = fileparts(filepath{file});
    filesused(file,:) = [mice(m) string(condis{con}) string(filepath{file}) "0"];
    if isnan(v1ch(m))
        continue %animal without a V1 channel (in run_notes)
    end
    disp(['Loading: ' fname])
    d = load(filepath{file},'stim_lfp_stimchunks','tr_keep','tr_remove');
    if numel(d.tr_remove) ~= numel(d.tr_keep)
        error([fname ': tr_remove is not a 0/1 mask over tr_keep (old format). Run the file through NNx_TrialRemove_Conditional first'])
    end
    if isempty(nsamp)
        nsamp = size(d.stim_lfp_stimchunks,2);
    end
    if size(d.stim_lfp_stimchunks,2) ~= nsamp
        error([fname ': ' num2str(size(d.stim_lfp_stimchunks,2)) ' samples per trial, the first file had ' num2str(nsamp)])
    end
    if max([rmsidx(end) peakidx(end)+1 muabins(end)]) > nsamp
        error([fname ': the response windows run off the end of the trials (' num2str(nsamp) ' samples)'])
    end
    trs = d.tr_keep(d.tr_remove == 0); %good trials
    trs = trs(:);

    %leave out the trials flagged under tr_conditional_use (TrialIdx = tr_keep values)
    nexcl = 0;
    if isempty(tr_conditional_use) == false
        if any(strcmp(who('-file',filepath{file}),'tr_remove_conditional'))
            tc = load(filepath{file},'tr_remove_conditional');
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
    filesused(file,4) = string(nexcl);
    trnum{file} = trs;
    lfp_v1{file} = single(d.stim_lfp_stimchunks(trs, :, v1ch(m))); % [good trials x samples] uV
    if pre_chans > 1 %the pre-stim spectrum channels, pre_ms stretch only
        lfp_pre{file} = single(d.stim_lfp_stimchunks(trs, preidx, prech{m})); % [good trials x pre samples x channels] uV
    end
    tr_keep = d.tr_keep;
    tr_remove = d.tr_remove;
    clear d

    %MUA: the spiking file of the same recording, only the V1 channel and the bins around auc_ms. matfile reads evenly
    %spaced ranges only, so read the block of trials from the first to the last good one, then keep the good ones
    if do_mua == 1
        spkfile = strrep(strrep(filepath{file},'\LFP\','\Spiking\'),'-LFP.mat','-spiking_results.mat');
        if isfile(spkfile) == false
            run_notes(end+1) = string(fname) + ": no spiking file, MUA AUC left NaN"; %#ok<SAGROW>
        else
            sdat = matfile(spkfile);
            sk = sdat.tr_keep; %matfile can't index with (:), so read them out first
            sr = sdat.tr_remove;
            if isequal(sk(:), tr_keep(:)) == false || isequal(sr(:), tr_remove(:)) == false
                error([fname ': tr_keep / tr_remove in the spiking file differ from the LFP file'])
            end
            tr_rng = min(trs):max(trs);
            spk = sdat.stim_spike_stimchunks(tr_rng, muasamp, v1ch(m)); % [trial block x samples] 0/1
            spk = spk(trs - tr_rng(1) + 1, :); %the good trials only
            ntr = numel(trs);
            spk = reshape(spk, ntr, binsz, []); % [trials x samples in a bin x bins]
            mua_bins{file} = single(reshape(any(spk,2), ntr, [])); % [trials x bins] 1 = any spike in that 1 ms (as the summary script)
            hasmua(file) = true;
            clear spk
        end
    end
end
elapsed_time = toc;
fprintf('loading execution time: %.2f seconds\n', elapsed_time);
t_lfp = (1:nsamp) - stim_onset_lfp; % [1 x samples] ms, 0 = stimulus onset
clear tr_keep tr_remove

%trial counts
ntrials = zeros(1,nfiles);
for file = 1:nfiles
    ntrials(file) = numel(trnum{file});
end


%% Data Analysis: light response strength per trial (RMSsum, negative peak, MUA AUC)

%the three measures of NNx_SummaryAnalysis_MultiMouse_allChannels.m, each trial on its own:
%  RMSsum: the LFP bandpassed (lfp_band, zero phase, the whole trial), its rms_win_ms RMS envelope, the area under it
%    over rms_ms (trapz = the summary script's last cumtrapz value)
%  negative peak: the unfiltered LFP smoothed (peak_smooth_ms moving mean) and sign flipped, the highest local max in
%    peak_ms (window padded 1 sample each side, so a slope running into / out of it isn't a peak; a flat top counts once,
%    at its center). Positive value in uV, NaN if the window has no local max
%  MUA AUC: the 1 ms spike bins through a mua_smooth_ms moving mean -> spikes/s, the area over auc_ms
disp('Response: measuring every trial')

%bandpass for the RMS envelope: Butterworth, second-order sections (stable at low cutoffs), forward and backward
[z,p,k] = butter(2, lfp_band/(fs/2), 'bandpass');
[lfp_sos,lfp_g] = zp2sos(z,p,k);

resp = cell(1,nfiles); %{files} [trials x 3] RMSsum, neg peak, MUA AUC
peak_t = cell(1,nfiles); %{files} [trials x 1] ms of the negative peak
for file = 1:nfiles
    ntr = ntrials(file);
    if ntr == 0
        continue
    end
    X = double(lfp_v1{file})'; % [samples x trials] uV (single -> double: matches the summary script to rounding)
    resp{file} = nan(ntr,nresp);

    %RMSsum
    env = envelope(filtfilt(lfp_sos, lfp_g, X), rms_win_ms, 'rms'); % [samples x trials]
    resp{file}(:,1) = trapz(env(rmsidx,:), 1)'; %uV*ms

    %negative peak
    sm = -movmean(X, peak_smooth_ms, 1); %sign flipped: the negative deflection becomes a maximum
    seg = sm(peakidx(1)-1:peakidx(end)+1, :); %padded by 1 sample each side
    lm = islocalmax(seg, 1, 'FlatSelection','center');
    lm([1 end],:) = false;
    seg(lm == false) = -Inf;
    [pk,ipk] = max(seg, [], 1);
    pkt = ipk + peakidx(1) - 2 - stim_onset_lfp; %padded index -> sample -> ms post stimulus
    nopeak = isinf(pk);
    pk(nopeak) = NaN;
    pkt(nopeak) = NaN;
    resp{file}(:,2) = pk'; %uV
    peak_t{file} = pkt';

    %MUA AUC
    if hasmua(file)
        rate = movmean(double(mua_bins{file}), mua_smooth_ms, 2) * 1000; % [trials x bins] spikes/s
        resp{file}(:,3) = trapz(rate(:,aucin), 2); %spikes/s*ms
    end
end
clear X env sm seg lm rate


%% Data Analysis: pre-stim spectrum features per trial (band powers, band ratios, 1/f)

%each trial's pre_ms stretch: its own mean out, multitaper spectrum (psd_nw Slepian tapers, one-sided uV^2/Hz like
%pmtm), of the V1 channel or, with pre_chans 2 / 3, the mean over the prech channels' spectra (linear power, before any
%feature or fit). From that spectrum, per trial:
%  band powers: mean linear power over each band's frequencies (line noise left out)
%  band ratios: power of band A / power of band B for each ratio_pairs row
%  1/f: the knee model log10 power = b - log10(k + f^exponent) over ap_hz (line noise out), first on every point, then
%    again on only the points at or under that first fit (so the rhythm bumps don't drag it up). Offset = 10*b (dB),
%    knee frequency = k^(1/exponent) (Hz)
disp('Features: pre-stim spectra + 1/f fits')
tic

%multitaper tapers and the frequencies, made once (every trial has the same pre_ms length)
nwsamp = numel(preidx);
ntap = 2*psd_nw - 1;
tapers = dpss(nwsamp, psd_nw, ntap); % [pre samples x tapers]
nfft = 2^nextpow2(nwsamp);
f_all = (0:nfft/2)' * fs/nfft; %Hz
fkeep = f_all >= psd_hz(1) & f_all <= psd_hz(2);
spec_f = f_all(fkeep); % [freqs x 1] Hz
notline = true(numel(spec_f),1); %frequencies outside the line noise
for b = 1:size(line_hz,1)
    notline(spec_f >= line_hz(b,1) & spec_f <= line_hz(b,2)) = false;
end
bandmask = false(numel(spec_f),nband); % [freqs x bands] frequencies averaged for each band
for b = 1:nband
    bandmask(:,b) = spec_f >= band_hz(b,1) & spec_f < band_hz(b,2) & notline;
end
if any(sum(bandmask,1) == 0)
    error('A band has no frequencies inside psd_hz (or only line noise)')
end
apmask = spec_f >= ap_hz(1) & spec_f <= ap_hz(2) & notline; %the 1/f fit points
fitf = spec_f(apmask);

%the knee 1/f model and its two-pass fit (the same as the WhiskerOnlyEffects / single-animal StochRes scripts)
apmodel = @(q,f) q(1) - log10(q(2)^2 + f.^q(3)); %knee 1/f model, log10 power; q = [b sqrt(k) exponent], k = q(2)^2 >= 0
fitopts = optimset('Display','off','MaxFunEvals',3000,'MaxIter',3000);
apfit1 = @(lp,q0) fminsearch(@(q) sum((lp - apmodel(q,fitf)).^2), q0, fitopts); %fit every point
aprefit = @(lp,q1) fminsearch(@(q) sum((lp - apmodel(q,fitf)).^2 .* (lp - apmodel(q1,fitf) <= 0)), q1, fitopts); %refit on the points on or under the first fit q1
apstart = @(c,lp) [lp(end) + log10(8^(-c(1)) + fitf(end)^(-c(1))), sqrt(8^(-c(1))), -c(1)]; %start from a straight line (c = polyfit of log-log): knee at 8 Hz, top end lined up

pre_psd = cell(1,nfiles); %{files} [freqs x trials] uV^2/Hz
ap_q = cell(1,nfiles); %{files} [trials x 3] knee model b, sqrt(k), exponent
ap_r2 = cell(1,nfiles); %{files} [trials x 1] fit R^2
feat = cell(1,nfiles); %{files} [trials x features]
for file = 1:nfiles
    ntr = ntrials(file);
    if ntr == 0
        continue
    end
    disp(['Features: ' char(filesused(file,1)) ' file ' num2str(file) ' of ' num2str(nfiles)])

    %each trial's spectrum: of the V1 channel, or each prech channel's then their mean (linear power, pre_chans)
    nchp = 1;
    if pre_chans > 1
        nchp = size(lfp_pre{file},3);
    end
    P = zeros(nfft/2+1, ntr);
    for c = 1:nchp
        if pre_chans == 1
            X = double(lfp_v1{file}(:,preidx))'; % [pre samples x trials] uV
        else
            X = double(lfp_pre{file}(:,:,c))';
        end
        X = X - mean(X,1); %each trial's own mean out
        for j = 1:ntap
            Y = fft(X .* tapers(:,j), nfft);
            P = P + abs(Y(1:nfft/2+1,:)).^2;
        end
    end
    P = P / ntap / nchp / fs; %one-sided power spectral density (same scaling as pmtm), uV^2/Hz, mean over the channels
    P(2:end-1,:) = 2*P(2:end-1,:);
    pre_psd{file} = P(fkeep,:); % [freqs x trials]

    %each trial's 1/f fit
    ap_q{file} = nan(ntr,3);
    ap_r2{file} = nan(ntr,1);
    for tr = 1:ntr
        lp = log10(pre_psd{file}(apmask,tr)); %log10 power
        if all(isfinite(lp)) == false %flat / missing trial stays NaN
            continue
        end
        q = aprefit(lp, apfit1(lp, apstart(polyfit(log10(fitf),lp,1),lp)));
        ap_q{file}(tr,:) = q;
        ap_r2{file}(tr) = 1 - sum((lp - apmodel(q,fitf)).^2) / sum((lp - mean(lp)).^2);
    end

    %the features: band powers, their ratios, then the 1/f numbers
    bp = zeros(ntr,nband); % [trials x bands] uV^2/Hz
    for b = 1:nband
        bp(:,b) = mean(pre_psd{file}(bandmask(:,b),:), 1)';
    end
    expo = ap_q{file}(:,3);
    knee = abs(ap_q{file}(:,2)).^(2 ./ expo); %k^(1/exponent), Hz (k = sqrt(k)^2, sign doesn't matter)
    knee(expo <= 0) = NaN; %no knee frequency without a falling spectrum
    feat{file} = [bp, bp(:,ratio_pairs(:,1)) ./ bp(:,ratio_pairs(:,2)), 10*ap_q{file}(:,1), expo, knee];
end
clear X P Y
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);


%% Data Analysis: pre-stim features vs response strength (Spearman, each file, then across files)

%each file: every feature against every response measure across its trials, on ranks only (Spearman). Across files:
%mean Fisher z per feature x measure (back to rho), t-test and signrank of z vs 0, Holm over every tested pair.
%Files of one animal aren't independent: a first look, not the final test
disp('Stats: features vs response')
st_rho = cell(1,nfiles); %{files} [features x 3] Spearman rho
st_p = cell(1,nfiles); %{files} [features x 3] its p
st_rhoall = nan(nfiles,nfeat,nresp); %the same rho, every file in one array
for file = 1:nfiles
    if ntrials(file) < min_trials
        if ntrials(file) > 0
            run_notes(end+1) = filesused(file,1) + " file " + file + ": only " + ntrials(file) + " trials, no correlations"; %#ok<SAGROW>
        end
        continue
    end
    [st_rho{file}, st_p{file}] = corr(feat{file}, resp{file}, 'type','Spearman', 'rows','pairwise');
    st_rhoall(file,:,:) = st_rho{file};
end

%across files
st_n = zeros(nfeat,nresp); %files per feature x measure
st_meanrho = nan(nfeat,nresp);
st_pt = nan(nfeat,nresp); %t-test
st_psr = nan(nfeat,nresp); %signrank
for i = 1:nfeat
    for j = 1:nresp
        z = atanh(min(max(st_rhoall(:,i,j), -0.999, 'includenan'), 0.999, 'includenan')); %Fisher z (clipped so rho = +-1 stays finite; 'includenan' keeps a file without data NaN)
        z = z(isnan(z) == false);
        st_n(i,j) = numel(z);
        st_meanrho(i,j) = tanh(mean(z));
        if numel(z) >= min_files
            [~,st_pt(i,j)] = ttest(z);
            st_psr(i,j) = signrank(z);
        end
    end
end
st_pholm = nan(nfeat,nresp); %Holm-corrected t-test p over the tested pairs
ok = find(isnan(st_pt) == false);
[ps,o] = sort(st_pt(ok));
nt = numel(ps);
st_pholm(ok(o)) = min(1, cummax((nt - (1:nt)' + 1) .* ps));

%files that got correlations (the panels of the figures)
usefiles = find(cellfun(@isempty, st_rho) == false);


%% Data Visualization: response strength over the recording (each file)

%one panel per file (slider, or the left / right arrow keys): each response measure against the trial number (recording
%order; removed trials are gaps), to see the cycling itself
if plot_trials == 1 && isempty(usefiles) == false
    disp('Plots: response over the recording')
    trfig = figure();
    set(trfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(usefiles)
        file = usefiles(a);
        m = filemouse(file);
        [~,fname] = fileparts(filesused(file,3));
        pan = uipanel(trfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','filepanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, nresp, 1, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char(fname + " (" + filesused(file,2) + "), V1 ch " + v1ch(m) + " (shank " + v1shank(m) + "), " + ...
            ntrials(file) + " trials"), 'Interpreter','none')
        for r = 1:nresp
            ax = nexttile(tl);
            plot(ax, trnum{file}, resp{file}(:,r), '.-', 'Color',[0.3 0.3 0.3], 'MarkerSize',12)
            ylabel(ax, resp_units(r))
            title(ax, resp_names(r))
        end
        xlabel(ax, 'trial (recording order, removed trials are gaps)')
    end

    %the slider (finds the panels by their Tag, so it still works in the saved figure)
    npan = numel(usefiles);
    if npan > 1
        uicontrol(trfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
            'String','file:', 'HorizontalAlignment','right')
        set(trfig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right arrow keys step the slider too
        uicontrol(trfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
            'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','fileslider', ...
            'Callback', @(src,evt) set(findobj(src.Parent,'Tag','filepanel'), {'Visible'}, ...
            num2cell(cell2mat(get(findobj(src.Parent,'Tag','filepanel'),'UserData')) == round(src.Value))));
    end

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(trfig,[save_directory '\Figures_StochResMulti\State_ResponseOverRecording'],'compact')
    end
end


%% Data Visualization: feature x response correlations (each file)

%one panel per file (slider / arrow keys): Spearman rho of every pre-stim feature (rows) with every response measure
%(columns), * = p < 0.05 uncorrected
if plot_rho == 1 && isempty(usefiles) == false
    disp('Plots: feature x response correlations')
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    rhofig = figure();
    set(rhofig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(usefiles)
        file = usefiles(a);
        m = filemouse(file);
        [~,fname] = fileparts(filesused(file,3));
        pan = uipanel(rhofig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','filepanel', 'UserData',a, 'Visible', a == 1);
        ax = axes(pan); %#ok<LAXES> a new axes in each file's panel
        imagesc(ax, st_rho{file})
        colormap(ax, bwr)
        clim(ax, [-1 1])
        cb = colorbar(ax);
        cb.Label.String = 'Spearman rho';
        hold(ax,'on')
        [si,sj] = find(st_p{file} < 0.05);
        if isempty(si) == false
            text(ax, sj, si, repmat("*",numel(si),1), 'HorizontalAlignment','center', 'FontSize',14)
        end
        hold(ax,'off')
        xticks(ax, 1:nresp)
        xticklabels(ax, resp_names)
        yticks(ax, 1:nfeat)
        yticklabels(ax, feat_names)
        title(ax, {char(fname + " (" + filesused(file,2) + "), response V1 ch " + v1ch(m) + ", spectrum " + pre_txt(m) + ", " + ...
            ntrials(file) + " trials"), ...
            ['pre-stim (' num2str(pre_ms(1)) ' to ' num2str(pre_ms(2)) ' ms) features vs response, Spearman across trials, * = p < 0.05 uncorrected']}, ...
            'Interpreter','none')
    end

    %the slider (finds the panels by their Tag, so it still works in the saved figure)
    npan = numel(usefiles);
    if npan > 1
        uicontrol(rhofig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
            'String','file:', 'HorizontalAlignment','right')
        set(rhofig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right arrow keys step the slider too
        uicontrol(rhofig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
            'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','fileslider', ...
            'Callback', @(src,evt) set(findobj(src.Parent,'Tag','filepanel'), {'Visible'}, ...
            num2cell(cell2mat(get(findobj(src.Parent,'Tag','filepanel'),'UserData')) == round(src.Value))));
    end

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(rhofig,[save_directory '\Figures_StochResMulti\State_FeatureRho_PerFile'],'compact')
    end
end


%% Data Visualization: feature x response correlations (every file together)

%one row per response measure: each file's rho for every feature as a dot (color = animal, animals side by side), the
%mean over files (Fisher z) as a black bar, * = Holm-corrected t-test of z vs 0 across files < 0.05
if plot_across == 1 && isempty(usefiles) == false
    disp('Plots: every file together')
    ancol = lines(nmice); %one color per animal
    acfig = figure();
    set(acfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(acfig, nresp, 1, 'TileSpacing','compact', 'Padding','compact');
    title(tl, ['Pre-stim (' num2str(pre_ms(1)) ' to ' num2str(pre_ms(2)) ' ms) features vs light response, Spearman rho per file; ' ...
        'bar = mean (Fisher z); * = Holm-corrected t-test of z vs 0 across files, p < 0.05'])
    hleg = gobjects(1,nmice); %one legend entry per animal
    for r = 1:nresp
        ax = nexttile(tl);
        hold(ax,'on')
        yline(ax, 0, 'Color',[0.6 0.6 0.6])
        for file = usefiles
            m = filemouse(file);
            xoff = (m - (nmice+1)/2) * 0.6/nmice; %animals side by side within each feature
            h = plot(ax, (1:nfeat) + xoff, st_rhoall(file,:,r), 'o', 'MarkerSize',4, ...
                'MarkerFaceColor',ancol(m,:), 'MarkerEdgeColor','none', 'DisplayName',mice(m));
            hleg(m) = h;
        end
        plot(ax, 1:nfeat, st_meanrho(:,r), '_', 'Color','k', 'MarkerSize',16, 'LineWidth',2)
        sig = find(st_pholm(:,r) < 0.05);
        if isempty(sig) == false
            text(ax, sig, repmat(1.05,numel(sig),1), repmat("*",numel(sig),1), 'HorizontalAlignment','center', 'FontSize',14)
        end
        hold(ax,'off')
        xlim(ax, [0.5 nfeat+0.5])
        ylim(ax, [-1 1.15])
        xticks(ax, 1:nfeat)
        if r == nresp
            xticklabels(ax, feat_names)
        else
            xticklabels(ax, [])
        end
        ylabel(ax, 'rho')
        title(ax, resp_names(r))
    end
    lg = legend(ax, hleg(isgraphics(hleg)), 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(acfig,[save_directory '\Figures_StochResMulti\State_FeatureRho_AllFiles'],'compact')
    end
end


%% Data Visualization: response vs each feature, real values (each animal)

%the shape behind the rho: every trial of an animal as a dot, x = a pre-stim feature, y = a response measure (real
%values, not ranks). Color = condition, marker = file number within that condition (1st light file, 2nd light file...).
%One panel per animal x response measure: left / right = animal, up / down = response measure
if plot_scatter == 1 && any(ntrials > 0)
    disp('Plots: response vs features, every trial')
    tic
    concol = [0 0 0; 0.85 0.10 0.10; lines(max(ncond-2,0))]; %condition colors (1st black, 2nd red, then more)
    markers = {'o','s','d','^','v','>','<','p','h'}; %file number within the condition
    logfeat = [true(1, nband + size(ratio_pairs,1)), false(1,3)]; %powers and ratios (the 1/f numbers stay linear)

    %file number of each file within its animal and condition (the order they were picked)
    filenum_in = zeros(1,nfiles);
    for file = 1:nfiles
        filenum_in(file) = sum(filemouse(1:file) == filemouse(file) & filecon(1:file) == filecon(file));
    end

    scanimals = unique(filemouse(ntrials > 0)); %animals with trials
    ncol = min(nfeat, 6);
    nrow = ceil(nfeat/ncol);
    scfig = figure();
    set(scfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(scanimals)
        m = scanimals(a);
        afiles = find(filemouse == m & ntrials > 0); %this animal's files
        for r = 1:nresp
            pan = uipanel(scfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
                'Tag','scpanel', 'UserData',[a r], 'Visible', a == 1 && r == 1);
            tl = tiledlayout(pan, nrow, ncol, 'TileSpacing','compact', 'Padding','compact');
            title(tl, char(mice(m) + ": " + resp_names(r) + " (" + resp_units(r) + ") on V1 ch " + v1ch(m) + ...
                " vs each pre-stim feature (spectrum: " + pre_txt(m) + "), every trial"), 'Interpreter','none')
            hleg = gobjects(1,numel(afiles)); %one legend entry per file
            for i = 1:nfeat
                ax = nexttile(tl);
                hold(ax,'on')
                for j = 1:numel(afiles)
                    file = afiles(j);
                    [~,fname] = fileparts(filesused(file,3));
                    hleg(j) = plot(ax, feat{file}(:,i), resp{file}(:,r), markers{mod(filenum_in(file)-1, numel(markers)) + 1}, ...
                        'MarkerSize',4, 'Color',concol(filecon(file),:), ...
                        'DisplayName', string(condis{filecon(file)}) + " file " + filenum_in(file) + " (" + fname + ")");
                end
                hold(ax,'off')
                if scatter_logx == 1 && logfeat(i)
                    set(ax, 'XScale','log')
                end
                title(ax, feat_names(i), 'FontWeight','normal')
            end
            lg = legend(ax, hleg, 'Orientation','horizontal', 'Interpreter','none');
            lg.Layout.Tile = 'south';
        end
    end

    %two sliders: animal (left / right arrow keys) and response measure (up / down). Each shows the panel whose UserData
    %matches both (finds them by their Tag, so it still works in the saved figure)
    npan = numel(scanimals);
    scupdate = @(src,evt) set(findobj(src.Parent,'Tag','scpanel'), {'Visible'}, num2cell(cellfun(@(u) isequal(u, ...
        [round(get(findobj(src.Parent,'Tag','fileslider'),'Value')) round(get(findobj(src.Parent,'Tag','viewslider'),'Value'))]), ...
        get(findobj(src.Parent,'Tag','scpanel'),'UserData'))));
    enab = 'off'; %one animal: the animal slider is there (the callback reads it) but greyed out
    if npan > 1
        enab = 'on';
    end
    uicontrol(scfig, 'Style','text', 'Units','normalized', 'Position',[0.02 0.008 0.08 0.03], ...
        'String','animal:', 'HorizontalAlignment','right')
    uicontrol(scfig, 'Style','slider', 'Units','normalized', 'Position',[0.11 0.01 0.35 0.03], ...
        'Min',1, 'Max',max(npan, 1.001), 'Value',1, 'SliderStep',[1 1]/max(npan-1, 1), 'Tag','fileslider', ...
        'Enable',enab, 'Callback',scupdate) %(Tag shared with the file sliders, so the arrow keys work)
    uicontrol(scfig, 'Style','text', 'Units','normalized', 'Position',[0.5 0.008 0.2 0.03], ...
        'String',"response (" + strjoin(string(1:nresp) + " = " + ["RMSsum","neg peak","MUA AUC"], ", ") + "):", 'HorizontalAlignment','right')
    uicontrol(scfig, 'Style','slider', 'Units','normalized', 'Position',[0.71 0.01 0.2 0.03], ...
        'Min',1, 'Max',nresp, 'Value',1, 'SliderStep',[1 1]/(nresp-1), 'Tag','viewslider', 'Callback',scupdate)
    set(scfig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right = animal, up / down = response measure
    drawnow
    elapsed_time = toc;
    fprintf('execution time: %.2f seconds\n', elapsed_time);

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(scfig,[save_directory '\Figures_StochResMulti\State_ResponseVsFeatures_PerAnimal'],'compact')
    end
end


%% Data Visualization: each trial's pre-stim spectrum, colored by its response (each animal)

%every trial's pre_ms spectrum (log-log; the spectrum itself, not the 1/f fit), colored by how big that trial's response
%was: deep purple = the animal's weakest, burnt orange = its strongest (real values, a linear color scale between the
%animal's lowest and highest; all its files together). The strongest trials are drawn last, on top. One panel per
%animal x response measure: left / right = animal, up / down = response measure. The line noise bins are left in
if plot_spectra == 1 && any(ntrials > 0)
    disp('Plots: pre-stim spectra colored by response')
    tic
    purp = [0.30 0.00 0.45]; %deep purple, weakest
    burnt = [0.80 0.33 0.00]; %burnt orange, strongest
    ncolor = 256;
    respmap = [linspace(purp(1),burnt(1),ncolor)' linspace(purp(2),burnt(2),ncolor)' linspace(purp(3),burnt(3),ncolor)'];

    spanimals = unique(filemouse(ntrials > 0)); %animals with trials
    spP = cell(1,numel(spanimals)); %{animals} [freqs x trials] each animal's spectra, kept for figure 2
    spR = cell(1,numel(spanimals)); %{animals} [trials x response measures]

    %--- figure 1: every trial's spectrum, colored by its response ---
    spfig = figure();
    set(spfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(spanimals)
        m = spanimals(a);
        afiles = find(filemouse == m & ntrials > 0); %this animal's files

        %all the animal's trials: spectra side by side, responses stacked
        Pan = []; % [freqs x trials] uV^2/Hz
        Ran = []; % [trials x response measures]
        for file = afiles
            Pan = [Pan pre_psd{file}]; %#ok<AGROW>
            Ran = [Ran; resp{file}]; %#ok<AGROW>
        end
        spP{a} = Pan;
        spR{a} = Ran;

        for r = 1:nresp
            pan = uipanel(spfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
                'Tag','sppanel', 'UserData',[a r], 'Visible', a == 1 && r == 1);
            ax = axes(pan); %#ok<LAXES> a new axes in each panel
            y = Ran(:,r);
            ok = find(isnan(y) == false); %trials with this measure (no MUA file = none)
            title(ax, char(mice(m) + ": every trial's pre-stim spectrum (" + pre_ms(1) + " to " + pre_ms(2) + " ms), colored by " + ...
                resp_names(r) + " (V1 ch " + v1ch(m) + "), " + numel(ok) + " trials from " + numel(afiles) + " file(s); spectrum: " + ...
                pre_txt(m)), 'Interpreter','none')
            if isempty(ok)
                continue
            end

            %each trial's color from its response, weakest drawn first
            lims = [min(y(ok)) max(y(ok))];
            [~,o] = sort(y(ok),'ascend');
            hold(ax,'on')
            for tr = ok(o)'
                ci = 1 + round((ncolor-1) * (y(tr) - lims(1)) / max(lims(2) - lims(1), eps)); %row of respmap
                plot(ax, spec_f, Pan(:,tr), '-', 'Color',respmap(ci,:), 'LineWidth',0.5)
            end
            hold(ax,'off')
            set(ax, 'XScale','log', 'YScale','log')
            xlim(ax, [spec_f(1) spec_f(end)])
            xlabel(ax, 'Hz')
            ylabel(ax, 'uV^2/Hz')
            colormap(ax, respmap)
            if lims(2) > lims(1)
                clim(ax, lims)
            end
            cb = colorbar(ax);
            cb.Label.String = resp_names(r) + " (" + resp_units(r) + ")";
        end
    end

    %--- figure 2: the mean spectrum of the trials in each SD band of the response ---
    %each animal and response measure: a normal fit to the trials' response values (normfit: mean, SD), each trial's
    %distance from that mean in SDs (z), and the mean spectrum (linear power) of the trials in six bands, named by their
    %outer edge: <= -3 SD, -3 to -2, -2 to -1, 1 to 2, 2 to 3, >= 3 SD (trials within 1 SD of the mean are only in the
    %animal's true mean spectrum, black). Blue (below the mean) to red (above). Under it: the response of every trial over
    %the recording, all the animal's files on one axis (as the response-over-the-recording figure), with the fit's mean and
    %SD band edges as dotted lines in the band colors. At the bottom: every animal's histogram outline of the response in
    %its real units, on shared bins (density, so different trial counts compare), this animal bold, the others faint, and
    %this animal's normal fit (dashed)
    sd_edges = [-Inf -3; -3 -2; -2 -1; 1 2; 2 3; 3 Inf]; %z bands, lower and upper edge
    sd_labels = ["<= -3 SD", "-3 to -2 SD", "-2 to -1 SD", "1 to 2 SD", "2 to 3 SD", ">= 3 SD"];
    nsd = size(sd_edges,1);
    sdcol = [0.02 0.19 0.38; 0.13 0.40 0.67; 0.26 0.58 0.76; 0.84 0.38 0.30; 0.70 0.09 0.17; 0.40 0.00 0.12]; %dark blue (<= -3 SD) to dark red (>= 3 SD)
    nhbins = 40; %histogram bins (shared by every animal, per response measure)
    nspa = numel(spanimals); %animals in these figures

    %just for fun: one more panel at the end of the animal slider with every trial of every file pooled, as if it were all
    %one animal (one normal fit, one set of SD bands, one mean spectrum). LFP sizes aren't really comparable across
    %animals, so the big-response animals will fill the top bands
    sd_pooled = 1;
        % 0 = animals only
        % 1 = add the all-animals-pooled panel
    nsdp = nspa + sd_pooled; %panels on the animal slider of this figure
    if sd_pooled == 1
        spP{nspa+1} = [];
        spR{nspa+1} = [];
        for a = 1:nspa
            spP{nspa+1} = [spP{nspa+1} spP{a}]; % [freqs x every trial]
            spR{nspa+1} = [spR{nspa+1}; spR{a}]; % [every trial x response measures]
        end
    end

    %file number of each file within its animal and condition (the order they were picked), for the markers
    filenum_in = zeros(1,nfiles);
    for file = 1:nfiles
        filenum_in(file) = sum(filemouse(1:file) == filemouse(file) & filecon(1:file) == filecon(file));
    end
    markers = {'o','s','d','^','v','>','<','p','h'}; %file number within the condition
    filecol = [0 0 0; 0.55 0.55 0.55; lines(max(ncond-2,0))]; %condition: 1st black, 2nd grey (blue / red are the bands)

    %the normal fits, each trial's z, the histograms and the SD band spectra
    sd_mu = nan(nsdp,nresp); %normal fit mean, response units (last row = pooled, if on)
    sd_sigma = nan(nsdp,nresp); %normal fit SD
    sd_hedges = cell(1,nresp); %[1 x bins+1] histogram bin edges, response units (shared by every animal)
    sd_hist = cell(nsdp,nresp); %[1 x bins] density
    sd_spec = cell(nsdp,nresp); %[freqs x 6 SD bands] uV^2/Hz, mean over the band's trials (NaN = no trials)
    sd_n = cell(nsdp,nresp); %[1 x 6] trials in each band
    sd_meanspec = cell(nsdp,nresp); %[freqs x 1] mean over every trial with this measure
    for a = 1:nsdp
        for r = 1:nresp
            y = spR{a}(:,r);
            ok = isnan(y) == false;
            if sum(ok) < 3
                continue %(no MUA file)
            end
            [sd_mu(a,r), sd_sigma(a,r)] = normfit(y(ok));
            if sd_sigma(a,r) == 0
                continue
            end
            z = (y - sd_mu(a,r)) / sd_sigma(a,r); %SDs from the mean (NaN where the measure is missing)
            sd_spec{a,r} = nan(numel(spec_f), nsd);
            sd_n{a,r} = zeros(1,nsd);
            for k = 1:nsd
                if sd_edges(k,2) <= 0 %below the mean: the edge nearer the mean is in
                    inb = z > sd_edges(k,1) & z <= sd_edges(k,2);
                else %above the mean
                    inb = z >= sd_edges(k,1) & z < sd_edges(k,2);
                end
                sd_n{a,r}(k) = sum(inb);
                if sd_n{a,r}(k) > 0
                    sd_spec{a,r}(:,k) = mean(spP{a}(:,inb), 2); %mean linear power
                end
            end
            sd_meanspec{a,r} = mean(spP{a}(:,ok), 2);
        end
    end

    %the histograms in real units: one set of bins per response measure, from the lowest to the highest value of any animal
    for r = 1:nresp
        allv = [];
        for a = 1:nspa
            allv = [allv; spR{a}(isnan(spR{a}(:,r)) == false, r)]; %#ok<AGROW>
        end
        if numel(allv) < 3 || max(allv) == min(allv)
            continue
        end
        sd_hedges{r} = linspace(min(allv), max(allv), nhbins+1);
        for a = 1:nsdp
            if isnan(sd_sigma(a,r)) == false
                sd_hist{a,r} = histcounts(spR{a}(:,r), sd_hedges{r}, 'Normalization','pdf'); %(NaNs are left out)
            end
        end
    end

    sdfig = figure();
    set(sdfig, 'Position', get(0, 'Screensize'));
    for a = 1:nsdp
        if a <= nspa
            m = spanimals(a);
            afiles = find(filemouse == m & ntrials > 0); %this animal's files
            who_txt = mice(m); %for the titles
            ch_txt = " (V1 ch " + v1ch(m) + "); spectrum: " + pre_txt(m);
            hist_txt = "bold = this one, faint = the others";
        else %the pooled panel
            afiles = find(ntrials > 0); %every file
            who_txt = "all " + nspa + " animals pooled (" + numel(afiles) + " files, as if one animal)";
            ch_txt = "";
            hist_txt = "bold = all pooled, faint = each animal";
        end
        for r = 1:nresp
            pan = uipanel(sdfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
                'Tag','sdpanel', 'UserData',[a r], 'Visible', a == 1 && r == 1);
            tl = tiledlayout(pan, 4, 1, 'TileSpacing','compact', 'Padding','compact');
            title(tl, char(who_txt + ": pre-stim spectrum (" + pre_ms(1) + " to " + pre_ms(2) + " ms) by SD band of " + resp_names(r) + ...
                ch_txt), 'Interpreter','none')
            ax = nexttile(tl, [2 1]);
            if isempty(sd_spec{a,r})
                title(ax, 'no data for this measure')
                continue
            end

            %the six SD band spectra + the true mean
            hold(ax,'on')
            hl = gobjects(0);
            for k = 1:nsd
                if sd_n{a,r}(k) > 0
                    hl(end+1) = plot(ax, spec_f, sd_spec{a,r}(:,k), '-', 'Color',sdcol(k,:), 'LineWidth',1.5, ...
                        'DisplayName', sd_labels(k) + " (" + sd_n{a,r}(k) + " trials)"); %#ok<SAGROW>
                end
            end
            hl(end+1) = plot(ax, spec_f, sd_meanspec{a,r}, 'k-', 'LineWidth',2, 'DisplayName', ...
                "mean of all " + sum(isnan(spR{a}(:,r)) == false) + " trials"); %#ok<SAGROW>
            hold(ax,'off')
            set(ax, 'XScale','log', 'YScale','log')
            xlim(ax, [spec_f(1) spec_f(end)])
            xlabel(ax, 'Hz')
            ylabel(ax, 'uV^2/Hz')
            legend(ax, hl, 'Location','southwest')
            title(ax, char("normal fit of " + resp_names(r) + ": mean " + compose("%.3g",sd_mu(a,r)) + ", SD " + ...
                compose("%.3g",sd_sigma(a,r)) + " " + resp_units(r)), 'FontWeight','normal', 'Interpreter','none')

            %the SD band edges in response units (the edge of each band nearer the mean), for the dotted lines below
            bandval = sd_mu(a,r) + sd_sigma(a,r) * [-3 -2 -1 1 2 3];

            %the response over the recording, every file of the animal on one axis
            ax3 = nexttile(tl);
            hold(ax3,'on')
            hf = gobjects(1,numel(afiles));
            for j = 1:numel(afiles)
                file = afiles(j);
                [~,fname_f] = fileparts(filesused(file,3));
                mk = filenum_in(file); %marker: file number within the condition
                if a > nspa
                    mk = find(spanimals == filemouse(file)); %pooled: marker = animal instead
                end
                hf(j) = plot(ax3, trnum{file}, resp{file}(:,r), '-', 'Marker',markers{mod(mk-1, numel(markers)) + 1}, ...
                    'MarkerSize',4, 'Color',filecol(filecon(file),:), 'DisplayName',fname_f);
            end
            yline(ax3, sd_mu(a,r), 'k:', 'LineWidth',1) %the fit's mean
            for k = 1:nsd
                yline(ax3, bandval(k), ':', 'Color',sdcol(k,:), 'LineWidth',1.5) %the SD band edges
            end
            hold(ax3,'off')
            xlabel(ax3, 'trial (recording order within each file)')
            ylabel(ax3, resp_units(r))
            legend(ax3, hf, 'Location','eastoutside', 'Interpreter','none', 'NumColumns',ceil(numel(afiles)/12)) %wraps when pooled
            title(ax3, resp_names(r) + " over the recording, every file (dotted: the fit's mean and SD band edges)", 'FontWeight','normal')

            %every animal's histogram outline in real units, this one bold
            ax2 = nexttile(tl);
            hold(ax2,'on')
            he = sd_hedges{r};
            for a2 = 1:nspa
                if isempty(sd_hist{a2,r}) || a2 == a
                    continue
                end
                [xx,yy] = stairs(he, [sd_hist{a2,r} sd_hist{a2,r}(end)]); %outline only (no plotting yet)
                plot(ax2, xx, yy, '-', 'Color',[0 0 0 0.3], 'LineWidth',0.75) %the other animals, 0.3 alpha
            end
            [xx,yy] = stairs(he, [sd_hist{a,r} sd_hist{a,r}(end)]);
            plot(ax2, xx, yy, 'k-', 'LineWidth',2) %this animal, bold, on top
            vv = linspace(he(1), he(end), 300);
            plot(ax2, vv, normpdf(vv, sd_mu(a,r), sd_sigma(a,r)), 'k--') %this animal's normal fit
            for k = 1:nsd
                xline(ax2, bandval(k), ':', 'Color',sdcol(k,:), 'LineWidth',1.5) %the SD band edges
            end
            hold(ax2,'off')
            xlim(ax2, he([1 end]))
            xlabel(ax2, resp_names(r) + " (" + resp_units(r) + ")")
            ylabel(ax2, 'density')
            title(ax2, "histogram outline of every animal (" + hist_txt + "), dashed = the normal fit", 'FontWeight','normal')
        end
    end

    %two sliders on each figure: animal (left / right arrow keys) and response measure (up / down), as the scatter figure.
    %Each shows the panel whose UserData matches both (finds them by their Tag, so it still works in the saved figure)
    figs = {spfig, sdfig};
    ptags = {'sppanel', 'sdpanel'};
    npans = [nspa nsdp]; %animal panels in each figure (the 2nd may have the pooled one at the end)
    for i = 1:2
        ptag = ptags{i};
        npan = npans(i);
        enab = 'off'; %one panel: the animal slider is there (the callback reads it) but greyed out
        if npan > 1
            enab = 'on';
        end
        spupdate = @(src,evt) set(findobj(src.Parent,'Tag',ptag), {'Visible'}, num2cell(cellfun(@(u) isequal(u, ...
            [round(get(findobj(src.Parent,'Tag','fileslider'),'Value')) round(get(findobj(src.Parent,'Tag','viewslider'),'Value'))]), ...
            get(findobj(src.Parent,'Tag',ptag),'UserData'))));
        uicontrol(figs{i}, 'Style','text', 'Units','normalized', 'Position',[0.02 0.008 0.08 0.03], ...
            'String','animal:', 'HorizontalAlignment','right')
        uicontrol(figs{i}, 'Style','slider', 'Units','normalized', 'Position',[0.11 0.01 0.35 0.03], ...
            'Min',1, 'Max',max(npan, 1.001), 'Value',1, 'SliderStep',[1 1]/max(npan-1, 1), 'Tag','fileslider', ...
            'Enable',enab, 'Callback',spupdate)
        uicontrol(figs{i}, 'Style','text', 'Units','normalized', 'Position',[0.5 0.008 0.2 0.03], ...
            'String',"response (" + strjoin(string(1:nresp) + " = " + ["RMSsum","neg peak","MUA AUC"], ", ") + "):", 'HorizontalAlignment','right')
        uicontrol(figs{i}, 'Style','slider', 'Units','normalized', 'Position',[0.71 0.01 0.2 0.03], ...
            'Min',1, 'Max',nresp, 'Value',1, 'SliderStep',[1 1]/(nresp-1), 'Tag','viewslider', 'Callback',spupdate)
        set(figs{i}, 'WindowKeyPressFcn',@fileslider_keypress) %left / right = animal, up / down = response measure
    end
    drawnow
    elapsed_time = toc;
    fprintf('execution time: %.2f seconds\n', elapsed_time);

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(spfig,[save_directory '\Figures_StochResMulti\State_PreSpectra_ByResponse_PerAnimal'],'compact')
        savefig(sdfig,[save_directory '\Figures_StochResMulti\State_PreSpectra_BySDBand_PerAnimal'],'compact')
    end
end


%% Data Analysis: pre-stim spectra by response as % of the ceiling (each file)

%settings for this section and its figure only
cl_ntop = 3; %trials whose mean response is the ceiling (100%), and whose spectra make the reference
cl_edges = [0 20 40 60 80 Inf]; %percent of the ceiling, bin edges (the lowest bin also takes anything <= 0)
cl_histw = 5; %percent, histogram bar width in the figure
plot_cl = 1; %pictures? 0 = no, 1 = yes

%The alternative to the SD bands above (the responses are basically never normal). Each file on its own, each response
%measure:
%  ceiling = the mean response of the file's cl_ntop biggest trials (a few trials, so one odd trial doesn't set it)
%  each trial's response as % of the ceiling (over 100% is kept, it lands in the top bin)
%  reference spectrum = the mean LOG pre-stim spectrum (dB) of those same top trials: "the state before a near-maximal
%    response" (pre_ms ends before the flash, so none of the response leaks in)
%  fixed bins on the % scale, the same in every file (cl_edges), and each bin's mean log spectrum minus the reference
%    (dB): how the state before weaker responses differs from the state before the strongest. The top bin sits near 0
%    by construction (it holds the reference trials). No bin is left out for having few trials: the histogram shows it
%The true response values are kept too (cl_binresp, and resp itself) for the all-trials figure below.
%Last, the same once more with every file pooled before the ceiling is set (every animal and both conditions as one
%recording, just to see): the last entry of every cl_* output, and the last position of the figure's file slider
disp('Ceiling: pre-stim spectra by response as % of the ceiling')
ncl = numel(cl_edges) - 1; %bins
cl_binedges = [-Inf cl_edges(2:end)]; %as cl_edges, but the lowest bin open to the left
cl_labels = strings(1,ncl); %bin names for the legend
for k = 1:ncl
    if k == 1
        cl_labels(k) = "< " + cl_edges(k+1) + "%";
    elseif isinf(cl_edges(k+1))
        cl_labels(k) = ">= " + cl_edges(k) + "%";
    else
        cl_labels(k) = cl_edges(k) + "-" + cl_edges(k+1) + "%";
    end
end

%every file on its own, then one more set (nfiles + 1): every file with trials stacked as if it were one recording
%(every animal, both conditions), its own top-3 ceiling, reference and bins
poolfiles = find(ntrials > 0); %files in the pooled set, in file order
cl_poolfile = []; %[pooled trials x 1] file of each pooled trial
cl_pooltrial = []; %[pooled trials x 1] its tr_keep value
for file = poolfiles
    cl_poolfile = [cl_poolfile; repmat(file, ntrials(file), 1)]; %#ok<AGROW>
    cl_pooltrial = [cl_pooltrial; trnum{file}]; %#ok<AGROW>
end

cl_ceiling = nan(nfiles+1,nresp); %response units, the ceiling (100%) (last row = all files pooled)
cl_topidx = cell(1,nfiles+1); %{files + pooled} [cl_ntop x 3] the ceiling's trials (rows of resp{file}; pooled: rows of the stacked trials)
cl_pct = cell(1,nfiles+1); %{files + pooled} [trials x 3] percent of the ceiling
cl_bin = cell(1,nfiles+1); %{files + pooled} [trials x 3] bin of each trial (NaN = no value)
cl_ref = cell(1,nfiles+1); %{files + pooled} [freqs x 3] dB, the reference spectrum
cl_binspec = cell(1,nfiles+1); %{files + pooled} [freqs x bins x 3] dB, each bin's mean log spectrum minus the reference
cl_binn = cell(1,nfiles+1); %{files + pooled} [bins x 3] trials in each bin
cl_binresp = cell(1,nfiles+1); %{files + pooled} [bins x 3] mean true response of each bin's trials (response units)
for file = 1:nfiles+1 %(file = nfiles + 1 is the pooled set)
    if file <= nfiles
        ntr = ntrials(file);
        if ntr == 0
            continue
        end
        respset = resp{file}; % [trials x 3]
        lpsd = 10*log10(pre_psd{file}); % [freqs x trials] dB
        setname = filesused(file,1) + " file " + file; %for the run notes
    else
        ntr = numel(cl_poolfile);
        setname = "all files pooled";
        respset = cat(1, resp{poolfiles}); % [every trial x 3], file after file
        lpsd = 10*log10(cat(2, pre_psd{poolfiles})); % [freqs x every trial] dB
    end
    cl_topidx{file} = nan(cl_ntop,nresp);
    cl_pct{file} = nan(ntr,nresp);
    cl_bin{file} = nan(ntr,nresp);
    cl_ref{file} = nan(numel(spec_f),nresp);
    cl_binspec{file} = nan(numel(spec_f),ncl,nresp);
    cl_binn{file} = zeros(ncl,nresp);
    cl_binresp{file} = nan(ncl,nresp);
    for r = 1:nresp
        y = respset(:,r);
        ok = find(isnan(y) == false); %trials with this measure
        if numel(ok) < min_trials
            if isempty(ok) == false %(no value at all = no MUA file, already in the notes)
                run_notes(end+1) = setname + ", " + resp_names(r) + ": only " + numel(ok) + " trials, no ceiling bins"; %#ok<SAGROW>
            end
            continue
        end

        %the ceiling: the mean of the cl_ntop biggest responses
        [~,o] = sort(y(ok), 'descend');
        top = ok(o(1:cl_ntop));
        cl_topidx{file}(:,r) = top;
        cl_ceiling(file,r) = mean(y(top));
        if cl_ceiling(file,r) <= 0
            run_notes(end+1) = setname + ", " + resp_names(r) + ": ceiling <= 0, no ceiling bins"; %#ok<SAGROW>
            continue
        end

        %each trial as % of the ceiling, and its bin
        cl_pct{file}(:,r) = 100 * y / cl_ceiling(file,r);
        cl_bin{file}(ok,r) = discretize(cl_pct{file}(ok,r), cl_binedges);

        %the reference: the mean log spectrum of the ceiling's trials
        cl_ref{file}(:,r) = mean(lpsd(:,top), 2);

        %each bin: its mean log spectrum minus the reference, and its trials' mean true response
        for k = 1:ncl
            inb = cl_bin{file}(:,r) == k;
            cl_binn{file}(k,r) = sum(inb);
            if cl_binn{file}(k,r) > 0
                cl_binspec{file}(:,k,r) = mean(lpsd(:,inb), 2) - cl_ref{file}(:,r);
                cl_binresp{file}(k,r) = mean(y(inb));
            end
        end
    end
end
clear lpsd respset


%% Data Visualization: pre-stim spectra by response as % of the ceiling (each file)

%one panel per file x response measure: left / right = file (the last one = every file pooled), up / down = response
%measure.
%  top: each bin's mean log spectrum minus the reference (dB), blue (weakest bin) to red (top bin)
%  middle: histogram of the trials' % of the ceiling, every bar in its bin's color (the same as its spectrum)
%  bottom: every trial's % of the ceiling over the recording, in its bin's color
if plot_cl == 1 && any(ntrials > 0)
    disp('Ceiling: Making some pictures for you')
    clcol = interp1([0 0.5 1], [0.13 0.40 0.67; 0.60 0.60 0.60; 0.70 0.09 0.17], linspace(0,1,ncl)); %blue (weakest bin) through grey to red (top bin)
    clfiles = [find(ntrials > 0) nfiles+1]; %files with a panel, then the pooled set (last on the slider)

    clfig = figure();
    set(clfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(clfiles)
        file = clfiles(a);

        %what this panel is: one file, or every file pooled (its trials numbered file after file)
        if file <= nfiles
            m = filemouse(file);
            [~,fname_f] = fileparts(filesused(file,3));
            who_txt = fname_f + " (" + filesused(file,2) + "), V1 ch " + v1ch(m);
            spec_txt = "; spectrum: " + pre_txt(m);
            tr_x = trnum{file}; %x of the over-the-recording panel: tr_keep values
            tr_xlabel = 'trial (recording order, removed trials are gaps)';
        else
            who_txt = "all " + numel(poolfiles) + " files pooled (every animal, both conditions)";
            spec_txt = "; spectra: each animal's own (pre_chans)";
            tr_x = (1:numel(cl_poolfile))'; %pooled trial number, file after file
            tr_xlabel = 'pooled trial (files one after another, dotted = file boundaries)';
        end
        for r = 1:nresp
            pan = uipanel(clfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
                'Tag','clpanel', 'UserData',[a r], 'Visible', a == 1 && r == 1);
            tl = tiledlayout(pan, 4, 1, 'TileSpacing','compact', 'Padding','compact');
            title(tl, char(who_txt + ": pre-stim spectrum (" + pre_ms(1) + " to " + pre_ms(2) + " ms) by " + resp_names(r) + ...
                " as % of the ceiling" + spec_txt), 'Interpreter','none')
            ax = nexttile(tl, [2 1]);
            if isnan(cl_ceiling(file,r)) || cl_ceiling(file,r) <= 0
                title(ax, 'no ceiling bins for this measure (see the run notes)')
                continue
            end

            %each bin's spectrum minus the reference
            hold(ax,'on')
            hl = gobjects(0);
            for k = 1:ncl
                if cl_binn{file}(k,r) > 0
                    hl(end+1) = plot(ax, spec_f, cl_binspec{file}(:,k,r), '-', 'Color',clcol(k,:), 'LineWidth',1.5, ...
                        'DisplayName', cl_labels(k) + " (" + cl_binn{file}(k,r) + " trials, mean " + ...
                        compose("%.3g",cl_binresp{file}(k,r)) + " " + resp_units(r) + ")"); %#ok<SAGROW>
                end
            end
            yline(ax, 0, 'k-')
            hold(ax,'off')
            xlim(ax, [spec_f(1) spec_f(end)]) %linear Hz axis
            xlabel(ax, 'Hz')
            ylabel(ax, 'dB vs the reference')
            legend(ax, hl, 'Location','eastoutside', 'Interpreter','none')
            top = cl_topidx{file}(:,r); %the ceiling's trials
            if file <= nfiles
                top_txt = strjoin(string(trnum{file}(top)'), ", "); %their tr_keep values
            else
                top_txt = strjoin("file " + cl_poolfile(top)' + " trial " + cl_pooltrial(top)', ", ");
            end
            title(ax, char("ceiling = mean of the top " + cl_ntop + " trials (" + top_txt + ") = " + ...
                compose("%.3g",cl_ceiling(file,r)) + " " + resp_units(r) + "; reference = their mean log spectrum"), ...
                'FontWeight','normal', 'Interpreter','none')

            %the histogram of % of the ceiling, each bar in its bin's color
            ax2 = nexttile(tl);
            p = cl_pct{file}(:,r);
            p = p(isnan(p) == false);
            he = (floor(min(p)/cl_histw):ceil(max(p)/cl_histw)) * cl_histw; %bar edges, percent
            if numel(he) < 2
                he = he(1) + [0 cl_histw]; %every value on one edge: one bar
            end
            hc = histcounts(p, he);
            hcent = (he(1:end-1) + he(2:end))/2;
            hb = bar(ax2, hcent, hc, 1, 'FaceColor','flat', 'EdgeColor','w');
            hb.CData = clcol(discretize(hcent, cl_binedges),:); %each bar in its bin's color
            hold(ax2,'on')
            for k = 2:ncl
                xline(ax2, cl_edges(k), 'k:') %the bin edges
            end
            xline(ax2, 100, 'k-') %the ceiling
            hold(ax2,'off')
            xlim(ax2, he([1 end]))
            xlabel(ax2, '% of the ceiling')
            ylabel(ax2, 'trials')
            title(ax2, "every trial's " + resp_names(r) + " as % of the ceiling (dotted = bin edges)", 'FontWeight','normal')

            %every trial's % of the ceiling over the recording
            ax3 = nexttile(tl);
            okt = isnan(cl_bin{file}(:,r)) == false;
            scatter(ax3, tr_x(okt), cl_pct{file}(okt,r), 14, clcol(cl_bin{file}(okt,r),:), 'filled')
            hold(ax3,'on')
            for k = 2:ncl
                yline(ax3, cl_edges(k), 'k:')
            end
            yline(ax3, 100, 'k-')
            if file > nfiles
                for b = find(diff(cl_poolfile) ~= 0)'
                    xline(ax3, b + 0.5, 'k:') %file boundaries
                end
            end
            hold(ax3,'off')
            xlabel(ax3, tr_xlabel)
            ylabel(ax3, '% of the ceiling')
            title(ax3, resp_names(r) + " over the recording, in bin colors", 'FontWeight','normal')
        end
    end

    %two sliders: file (left / right arrow keys) and response measure (up / down), as the spectra figure above. Each
    %shows the panel whose UserData matches both (finds them by their Tag, so it still works in the saved figure)
    npan = numel(clfiles);
    enab = 'off'; %one file: the file slider is there (the callback reads it) but greyed out
    if npan > 1
        enab = 'on';
    end
    clupdate = @(src,evt) set(findobj(src.Parent,'Tag','clpanel'), {'Visible'}, num2cell(cellfun(@(u) isequal(u, ...
        [round(get(findobj(src.Parent,'Tag','fileslider'),'Value')) round(get(findobj(src.Parent,'Tag','viewslider'),'Value'))]), ...
        get(findobj(src.Parent,'Tag','clpanel'),'UserData'))));
    uicontrol(clfig, 'Style','text', 'Units','normalized', 'Position',[0.02 0.008 0.08 0.03], ...
        'String','file:', 'HorizontalAlignment','right')
    uicontrol(clfig, 'Style','slider', 'Units','normalized', 'Position',[0.11 0.01 0.35 0.03], ...
        'Min',1, 'Max',max(npan, 1.001), 'Value',1, 'SliderStep',[1 1]/max(npan-1, 1), 'Tag','fileslider', ...
        'Enable',enab, 'Callback',clupdate)
    uicontrol(clfig, 'Style','text', 'Units','normalized', 'Position',[0.5 0.008 0.2 0.03], ...
        'String',"response (" + strjoin(string(1:nresp) + " = " + ["RMSsum","neg peak","MUA AUC"], ", ") + "):", 'HorizontalAlignment','right')
    uicontrol(clfig, 'Style','slider', 'Units','normalized', 'Position',[0.71 0.01 0.2 0.03], ...
        'Min',1, 'Max',nresp, 'Value',1, 'SliderStep',[1 1]/(nresp-1), 'Tag','viewslider', 'Callback',clupdate)
    set(clfig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right = file, up / down = response measure
    drawnow

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(clfig,[save_directory '\Figures_StochResMulti\State_PreSpectra_ByPctOfCeiling_PerFile'],'compact')
    end
end


%% Data Visualization: every trial together, pre-stim power vs response (as Carozzo & Sannita 2021 Fig. 2 / 3)

%settings for this section only
cr_bands = [3 45; 55 80]; %Hz, the pre-stim power ranges on the x axis (line noise left out)
cr_logx = 0; %x axis:
    % 0 = linear
    % 1 = log (the powers can span orders of magnitude; the quadratics are then fit on log10 power)
plot_cr = 1; %pictures? 0 = no, 1 = yes

%As Carozzo & Sannita 2021: their Fig. 2 puts every recording of every subject on one plot in true units, with a
%quadratic per subject and one over everything (an inverted U = stochastic resonance); their Fig. 3 is the same with
%each subject normalized to its max. Here every TRIAL of every file is a point:
%  x = its pre-stim power, the mean linear power of pre_psd over a cr_bands range (one column per range)
%  y = its V1 response: top row in true units (Fig. 2), bottom row as % of its file's ceiling (cl_pct, Fig. 3)
%Color = animal, marker = condition. Dashed = each file's quadratic over its own x range (its animal's color), black =
%one quadratic over every trial together. Each panel's title: the black fit's R^2 and where its peak is (an inverted U
%has a negative x^2 term and its peak inside the data)
disp('All trials: pre-stim power vs response')
ncrb = size(cr_bands,1);
cr_names = string(cr_bands(:,1)') + "-" + string(cr_bands(:,2)') + " Hz";
crmask = false(numel(spec_f), ncrb); % [freqs x ranges] frequencies averaged for each range
for b = 1:ncrb
    crmask(:,b) = spec_f >= cr_bands(b,1) & spec_f <= cr_bands(b,2) & notline;
end

%each trial's pre-stim power in each range
cr_pow = cell(1,nfiles); %{files} [trials x ranges] uV^2/Hz
for file = 1:nfiles
    if ntrials(file) == 0
        continue
    end
    cr_pow{file} = zeros(ntrials(file), ncrb);
    for b = 1:ncrb
        cr_pow{file}(:,b) = mean(pre_psd{file}(crmask(:,b),:), 1)';
    end
end

%the quadratics: each file, and every trial together, per range x response measure x y scale (1 = true units, 2 = %
%of the ceiling). polyfit with centering (stable for powers in the thousands): curve = polyval(p, x, [], mu)
crfiles = find(ntrials > 0);
cr_fitp = nan(ncrb,nresp,2,3); % [ranges x measures x y scales x 3] every trial's quadratic, p
cr_fitmu = nan(ncrb,nresp,2,2); % [ranges x measures x y scales x 2] its centering, mu
cr_fitr2 = nan(ncrb,nresp,2); %its R^2
cr_fitpeak = nan(ncrb,nresp,2); %uV^2/Hz, x of its top (or bottom)
cr_fitinv = false(ncrb,nresp,2); %inverted U: negative x^2 term and the peak inside the data
cr_filefit = cell(1,nfiles); %{files} [ranges x measures x y scales x 5] each file's quadratic, [p mu]
for file = crfiles
    cr_filefit{file} = nan(ncrb,nresp,2,5);
end
for b = 1:ncrb
    for r = 1:nresp
        for s = 1:2
            xall = [];
            yall = [];
            for file = crfiles
                x = cr_pow{file}(:,b);
                if cr_logx == 1
                    x = log10(x); %fit on log power
                end
                if s == 1
                    y = resp{file}(:,r);
                else
                    y = cl_pct{file}(:,r);
                end
                ok = isfinite(x) & isfinite(y);
                if sum(ok) >= min_trials
                    [p, ~, mu] = polyfit(x(ok), y(ok), 2);
                    cr_filefit{file}(b,r,s,:) = [p mu'];
                end
                xall = [xall; x(ok)]; %#ok<AGROW>
                yall = [yall; y(ok)]; %#ok<AGROW>
            end
            if numel(xall) < min_trials
                continue %(no MUA file)
            end

            %every trial together
            [p, ~, mu] = polyfit(xall, yall, 2);
            cr_fitp(b,r,s,:) = p;
            cr_fitmu(b,r,s,:) = mu;
            cr_fitr2(b,r,s) = 1 - sum((yall - polyval(p,xall,[],mu)).^2) / sum((yall - mean(yall)).^2);
            pk = mu(1) + mu(2) * (-p(2) / (2*p(1))); %the vertex, back in x units
            cr_fitinv(b,r,s) = p(1) < 0 && pk >= min(xall) && pk <= max(xall);
            if cr_logx == 1
                pk = 10^pk; %back to uV^2/Hz
            end
            cr_fitpeak(b,r,s) = pk;
        end
    end
end

if plot_cr == 1 && isempty(crfiles) == false
    disp('All trials: Making some pictures for you')
    ancol = lines(nmice); %one color per animal (as the across-file figure)
    condmk = {'o','^','s','d','v'}; %marker per condition
    rowtxt = ["true units (as Fig. 2)", "% of each file's ceiling (as Fig. 3)"];

    crfig = figure();
    set(crfig, 'Position', get(0, 'Screensize'));
    for r = 1:nresp
        pan = uipanel(crfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','crpanel', 'UserData',r, 'Visible', r == 1);
        tl = tiledlayout(pan, 2, ncrb, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char("Every trial of every file: pre-stim power (" + pre_ms(1) + " to " + pre_ms(2) + " ms) vs " + resp_names(r) + ...
            " (as Carozzo & Sannita 2021); color = animal, marker = condition, dashed = each file's quadratic, black = every trial"), ...
            'Interpreter','none')
        for s = 1:2
            for b = 1:ncrb
                ax = nexttile(tl);
                hold(ax,'on')

                %every file's trials, and its dashed quadratic over its own x range
                for file = crfiles
                    m = filemouse(file);
                    x = cr_pow{file}(:,b);
                    if s == 1
                        y = resp{file}(:,r);
                    else
                        y = cl_pct{file}(:,r);
                    end
                    ok = isfinite(x) & isfinite(y) & x > 0;
                    if any(ok) == false
                        continue
                    end
                    scatter(ax, x(ok), y(ok), 12, ancol(m,:), condmk{mod(filecon(file)-1, numel(condmk)) + 1}, 'filled', ...
                        'MarkerFaceAlpha',0.5)
                    pm = squeeze(cr_filefit{file}(b,r,s,:))';
                    if all(isfinite(pm))
                        xs = linspace(min(x(ok)), max(x(ok)), 50);
                        xf = xs;
                        if cr_logx == 1
                            xf = log10(xs);
                        end
                        plot(ax, xs, polyval(pm(1:3), xf, [], pm(4:5)), '--', 'Color',ancol(m,:), 'LineWidth',1)
                    end
                end

                %the quadratic over every trial
                if isfinite(cr_fitr2(b,r,s))
                    xa = [];
                    for file = crfiles
                        xa = [xa; cr_pow{file}(:,b)]; %#ok<AGROW>
                    end
                    xa = xa(isfinite(xa) & xa > 0);
                    xs = linspace(min(xa), max(xa), 100);
                    xf = xs;
                    if cr_logx == 1
                        xf = log10(xs);
                    end
                    plot(ax, xs, polyval(squeeze(cr_fitp(b,r,s,:))', xf, [], squeeze(cr_fitmu(b,r,s,:))'), 'k-', 'LineWidth',2)
                    if cr_fitinv(b,r,s)
                        shape_txt = "inverted U, peak at " + compose("%.3g",cr_fitpeak(b,r,s)) + " uV^2/Hz";
                    else
                        shape_txt = "no inverted U (vertex at " + compose("%.3g",cr_fitpeak(b,r,s)) + " uV^2/Hz)";
                    end
                    title(ax, char(cr_names(b) + ", " + rowtxt(s) + ": R^2 = " + compose("%.3f",cr_fitr2(b,r,s)) + ", " + shape_txt), ...
                        'FontWeight','normal', 'Interpreter','none')
                else
                    title(ax, char(cr_names(b) + ", " + rowtxt(s) + ": no data"), 'FontWeight','normal')
                end
                hold(ax,'off')
                if cr_logx == 1
                    set(ax, 'XScale','log')
                end
                xlabel(ax, "pre-stim " + cr_names(b) + " power (uV^2/Hz)")
                if s == 1
                    ylabel(ax, resp_names(r) + " (" + resp_units(r) + ")")
                else
                    ylabel(ax, '% of the file''s ceiling')
                end
            end
        end

        %legend: the animals' colors and the conditions' markers (stand-in NaN points, so nothing new shows)
        hold(ax,'on')
        hlg = gobjects(0);
        for m = unique(filemouse(crfiles))
            hlg(end+1) = scatter(ax, NaN, NaN, 30, ancol(m,:), 'o', 'filled', 'DisplayName',mice(m)); %#ok<SAGROW>
        end
        for con = unique(filecon(crfiles))
            hlg(end+1) = scatter(ax, NaN, NaN, 30, [0.4 0.4 0.4], condmk{mod(con-1, numel(condmk)) + 1}, 'filled', ...
                'DisplayName',condis{con}); %#ok<SAGROW>
        end
        hold(ax,'off')
        lg = legend(ax, hlg, 'Interpreter','none', 'Orientation','horizontal');
        lg.Layout.Tile = 'south';
    end

    %the response measure slider (up / down arrow keys)
    uicontrol(crfig, 'Style','text', 'Units','normalized', 'Position',[0.5 0.008 0.2 0.03], ...
        'String',"response (" + strjoin(string(1:nresp) + " = " + ["RMSsum","neg peak","MUA AUC"], ", ") + "):", 'HorizontalAlignment','right')
    uicontrol(crfig, 'Style','slider', 'Units','normalized', 'Position',[0.71 0.01 0.2 0.03], ...
        'Min',1, 'Max',nresp, 'Value',1, 'SliderStep',[1 1]/(nresp-1), 'Tag','viewslider', ...
        'Callback', @(src,evt) set(findobj(src.Parent,'Tag','crpanel'), {'Visible'}, ...
        num2cell(cell2mat(get(findobj(src.Parent,'Tag','crpanel'),'UserData')) == round(src.Value))));
    set(crfig, 'WindowKeyPressFcn',@fileslider_keypress) %up / down = response measure
    drawnow

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(crfig,[save_directory '\Figures_StochResMulti\State_AllTrials_PrePower_vs_Response'],'compact')
    end
end


%% Post-run report

%everything worth knowing about the run in one place (also saved with the results)
report = strings(0,1);
report(end+1) = "StochRes multi-animal (state effects), " + region + ", " + string(datetime('now','Format','yyyy-MM-dd HH:mm'));
report(end+1) = "Pre-stim " + pre_ms(1) + " to " + pre_ms(2) + " ms; response: " + strjoin(resp_names, ", ");
report(end+1) = "";
report(end+1) = "V1 channel per animal (kept channel " + v1_row + " from the top of the highest " + v1_label + " shank):";
for m = 1:nmice
    if isnan(v1ch(m))
        report(end+1) = "   " + mice(m) + ": none, left out"; %#ok<SAGROW>
    else
        report(end+1) = "   " + mice(m) + ": ch " + v1ch(m) + " (shank " + v1shank(m) + "); pre-stim spectrum: " + pre_txt(m); %#ok<SAGROW>
    end
end
report(end+1) = "";
report(end+1) = "Files (trials, left out by tr_conditional_use, MUA, median 1/f R^2):";
for file = 1:nfiles
    [~,fname] = fileparts(filesused(file,3));
    r2txt = "-";
    if isempty(ap_r2{file}) == false
        r2txt = compose("%.3f", median(ap_r2{file},'omitnan'));
    end
    muatxt = "no MUA";
    if hasmua(file)
        muatxt = "MUA";
    end
    report(end+1) = "   " + fname + ": " + ntrials(file) + " trials, " + filesused(file,4) + " left out, " + ...
        muatxt + ", R^2 " + r2txt; %#ok<SAGROW>
end
report(end+1) = "";
report(end+1) = "Across files, Holm-corrected t-test p < 0.05 (mean rho, n files, signrank p):";
for j = 1:nresp
    sig = find(st_pholm(:,j) < 0.05);
    if isempty(sig)
        report(end+1) = "   " + resp_names(j) + ": none"; %#ok<SAGROW>
        continue
    end
    report(end+1) = "   " + resp_names(j) + ":"; %#ok<SAGROW>
    for i = sig'
        report(end+1) = "      " + feat_names(i) + ": rho " + compose("%.2f",st_meanrho(i,j)) + ", n = " + st_n(i,j) + ...
            ", Holm p = " + compose("%.3g",st_pholm(i,j)) + ", signrank p = " + compose("%.3g",st_psr(i,j)); %#ok<SAGROW>
    end
end
if isempty(run_notes) == false
    report(end+1) = "";
    report(end+1) = "Notes:";
    report = [report(:); "   " + run_notes(:)]; %(:) = both columns, (end+1) grows them into rows
end
report = report(:); %lines x 1
disp(join(report, newline))


%% Save results

%results only (no lfp_v1 / mua_bins: re-run the loading section to get them back), plus every Setup value
disp('Saving results')

%create results folder
if isfolder([save_directory '\StochRes_multi']) == false
    mkdir([save_directory '\StochRes_multi'])
end

%every Setup value in one struct
setnames = {'mice','region','condis','tr_conditional_use','lfp_dir','probeinfo_dir','v1_label','v1_row', ...
    'stim_onset_lfp','stim_onset_mua','fs_mua','pre_ms','rms_ms','peak_ms','auc_ms','lfp_band','rms_win_ms', ...
    'peak_smooth_ms','mua_smooth_ms','do_mua','pre_chans','pre_nshanks','psd_nw','psd_hz','line_hz','ap_hz','band_names','band_hz','ratio_pairs', ...
    'min_trials','min_files','cl_ntop','cl_edges','cl_histw','cr_bands','cr_logx'};
settings = struct();
for i = 1:numel(setnames)
    settings.(setnames{i}) = eval(setnames{i}); %copy the variable of that name
end
settings.run_date = string(datetime('now','Format','yyyy-MM-dd HH:mm'));

fname = 'StochRes_multi_state';
save([save_directory '\StochRes_multi\' fname], 'settings','report','run_notes','mice','mouseProbe','chanlist', ...
    'v1ch','v1shank','prech','pre_txt','filesused','filemouse','filecon','ntrials','trnum','hasmua','t_lfp','t_mua','resp','resp_names', ...
    'resp_units','peak_t','spec_f','pre_psd','ap_q','ap_r2','feat','feat_names','st_rho','st_p','st_rhoall','st_n', ...
    'st_meanrho','st_pt','st_psr','st_pholm','cl_labels','cl_ceiling','cl_topidx','cl_pct','cl_bin','cl_ref', ...
    'cl_binspec','cl_binn','cl_binresp','cl_poolfile','cl_pooltrial','cr_names','cr_pow','cr_fitp','cr_fitmu','cr_fitr2', ...
    'cr_fitpeak','cr_fitinv','cr_filefit', '-v7.3');
disp(['saved: ' save_directory '\StochRes_multi\' fname '.mat'])




%low frequency phase part commented out (2026-12-12): no phase x response correlation showed up in any band, so it's of
%no use for now. Kept because it may be useful later as code that can show a phase effect (or its absence).
%To bring it back: select from here to the stacked-trials section and uncomment (Ctrl+T)
% %Now beginning the low frequency phase section


% %% Data Analysis: low frequency phase at stimulus onset vs response (each file, then across files)

% %settings for this section only
% ph_bands = [1 4; 1 2; 2 3; 3 4; 4 5]; %Hz, one phase per band per trial
% ph_order = 2; %Butterworth order (per band edge)
% ph_ds = 10; %the pre-stim LFP is taken down to 1000/ph_ds Hz (100 Hz) for the AR model
% ph_arorder = 30; %AR model order (samples at 100 Hz, 300 ms of history)
% ph_edge_ms = 1000; %ms at the end of the pre-stim data left out of the AR fit (the filter's edge effects sit there;
%     %500 ms left a pull toward +-90 deg in the 1 Hz-wide bands, their filters ring for ~1 s)
% ph_fut_ms = 2000; %ms forecast from there (reaches 1 s past onset, so the onset sits far from every edge)
% ph_nbins = 8; %phase bins for the pictures
% ph_nshuf = 1000; %trial shuffles for the circular-linear r
% ph_seed = 1; %fixes the shuffles, so a re-run gives the same p
% plot_phase = 1; %pictures? 0 = no, 1 = yes

% %Is the light response bigger at some phase of the slow (<5 Hz) rhythm at the moment the light comes on? Each trial's
% %phase is read from PRE-STIM data only (trial start to -1 ms; the evoked response must not leak in), the V1 channel, by
% %AR forecasting (as in real-time EEG phase estimation): the pre-stim LFP down to 100 Hz (zero-phase lowpass first, no
% %aliasing), zero-phase bandpass, the last ph_edge_ms left out (filter edge effects), an AR model fit on the rest and run
% %forward ph_fut_ms (past the onset), that bandpassed again (zero phase), Hilbert, the phase at 0 ms. On sines of known
% %phase (a random frequency inside the band + 1/f noise + 6 and 10 Hz rhythms) the median error was ~10-15 deg, more when
% %the rhythm is weak next to the noise; on pure noise the phases came out uniform (no pull toward any phase). The error
% %blurs a real phase effect toward zero, it doesn't make one up.
% %Dropped (they don't work): a causal filter + Hilbert at the last sample (the Hilbert transform's end effect pushes
% %the phase to +-90 deg, whatever the rhythm does), a causal filter + complex demodulation (the filter's phase shift
% %depends on the exact frequency, error near chance), and mirroring the pre-stim data after 0 (phase only 0 or 180).
% %Phase 0 = peak of the band-passed LFP, +-180 = trough.
% %Then per file, band and response measure:
% %  circular-linear r (the response vs cos and sin of the phase, 0 to 1), p from ph_nshuf trial shuffles
% %  preferred phase: where the fit b0 + bc*cos + bs*sin peaks (atan2(bs, bc))
% %  mean response in ph_nbins phase bins (the picture)
% %  are the trial phases uniform? (the light doesn't know the rhythm, so many non-uniform files point at a problem with
% %  the phase): Rayleigh test of the phases (one cluster) and of the doubled phases (two opposite clusters, like +-90)
% %Across files: the mean r vs the mean r of the shuffles (draw k of every file averaged = one null value), and whether
% %the files' preferred phases line up (Rayleigh over files)
% disp('Phase: low frequency phase at stimulus onset')
% tic
% rng(ph_seed)
% nphb = size(ph_bands,1);
% ph_names = string(ph_bands(:,1)') + "-" + string(ph_bands(:,2)') + " Hz";
% pidx = 1:stim_onset_lfp-1; %LFP samples of the whole pre-stim stretch (trial start to -1 ms)
% edges = linspace(-pi, pi, ph_nbins+1);
% ph_bincent = (edges(1:end-1) + edges(2:end))/2; % [1 x bins] rad

% %the 100 Hz samples: -5000, -4990, ... -10 ms, so 0 ms is the next sample after the last one
% fsd = fs/ph_ds; %Hz
% didx = 1:ph_ds:numel(pidx); %pre-stim samples kept
% nd = numel(didx);
% nedge = round(ph_edge_ms/1000*fsd); %100 Hz samples left out of the AR fit
% nfut = round(ph_fut_ms/1000*fsd); %100 Hz samples forecast
% i0 = round((0 - t_lfp(didx(1)))/1000*fsd) + 1; %where 0 ms sits in [fit data, forecast] (sample j = -5000 + 10*(j-1) ms)

% %the filters: lowpass before taking the 1 kHz data down to 100 Hz, and each band's bandpass at 100 Hz
% [z,p,k] = butter(4, 0.4*fsd/(fs/2), 'low'); %40 Hz, well under the new 50 Hz limit
% [ds_sos,ds_g] = zp2sos(z,p,k);
% ph_sos = cell(1,nphb);
% ph_g = zeros(1,nphb);
% for b = 1:nphb
%     [z,p,k] = butter(ph_order, ph_bands(b,:)/(fsd/2), 'bandpass');
%     [ph_sos{b}, ph_g(b)] = zp2sos(z,p,k);
% end

% ph_phase = cell(1,nfiles); %{files} [trials x bands] rad, phase at stimulus onset
% ph_unifp = cell(1,nfiles); %{files} [1 x bands] Rayleigh p of the trial phases (small = one cluster)
% ph_unifp2 = cell(1,nfiles); %{files} [1 x bands] Rayleigh p of the doubled phases (small = two opposite clusters)
% ph_r = cell(1,nfiles); %{files} [bands x response measures] circular-linear r
% ph_p = cell(1,nfiles); %{files} its shuffle p
% ph_pref = cell(1,nfiles); %{files} [bands x response measures] rad, preferred phase
% ph_bin = cell(1,nfiles); %{files} [bins x bands x response measures] mean response per phase bin
% ph_rshuf = cell(1,nfiles); %{files} [bands x response measures x shuffles] r of the shuffles, single
% for file = usefiles
%     ntr = ntrials(file);
%     X = double(lfp_v1{file}(:,pidx))'; % [pre samples x trials] uV
%     X = X - mean(X,1); %each trial's own mean out
%     Xd = filtfilt(ds_sos, ds_g, X); %lowpass (zero phase) so nothing above 50 Hz folds down
%     Xd = Xd(didx,:); % [100 Hz samples x trials]

%     %each trial's phase at onset, band by band: bandpass, AR fit on all but the edge, forecast past 0, bandpass the
%     %whole thing again, Hilbert, phase at 0 ms
%     ph_phase{file} = zeros(ntr,nphb);
%     for b = 1:nphb
%         Yd = filtfilt(ph_sos{b}, ph_g(b), Xd); % [100 Hz samples x trials] band-passed, zero phase
%         for tr = 1:ntr
%             seg = Yd(1:nd-nedge, tr); %the edge left out
%             aa = arburg(seg, ph_arorder); %AR model of this trial's band-passed pre-stim LFP
%             fut = filter(1, aa, zeros(nfut,1), filtic(1, aa, flipud(seg(end-ph_arorder+1:end)))); %the model run on, no new input
%             a = hilbert(filtfilt(ph_sos{b}, ph_g(b), [seg; fut]));
%             ph_phase{file}(tr,b) = angle(a(i0)); %phase at 0 ms
%         end
%     end

%     %per band and response measure: circular-linear r + its shuffles, preferred phase, binned means
%     ph_unifp{file} = nan(1,nphb);
%     ph_unifp2{file} = nan(1,nphb);
%     ph_r{file} = nan(nphb,nresp);
%     ph_p{file} = nan(nphb,nresp);
%     ph_pref{file} = nan(nphb,nresp);
%     ph_bin{file} = nan(ph_nbins,nphb,nresp);
%     ph_rshuf{file} = nan(nphb,nresp,ph_nshuf,'single');
%     for b = 1:nphb
%         th = ph_phase{file}(:,b);
%         Rn = abs(sum(exp(1i*th))); %Rayleigh: are the trial phases uniform?
%         ph_unifp{file}(b) = min(1, exp(sqrt(1 + 4*ntr + 4*(ntr^2 - Rn^2)) - (1 + 2*ntr)));
%         Rn = abs(sum(exp(2i*th))); %the same on the doubled phases: catches two opposite clusters (e.g. +-90)
%         ph_unifp2{file}(b) = min(1, exp(sqrt(1 + 4*ntr + 4*(ntr^2 - Rn^2)) - (1 + 2*ntr)));
%         bi = discretize(th, edges); %phase bin of each trial
%         for r = 1:nresp
%             y = resp{file}(:,r);
%             ok = isnan(y) == false;
%             nok = sum(ok);
%             if nok < min_trials
%                 continue %(no MUA file)
%             end
%             c = cos(th(ok));
%             s = sin(th(ok));

%             %the real response (column 1) and ph_nshuf shuffles of it, all at once: r from the three Pearson correlations
%             [~,shufidx] = sort(rand(nok,ph_nshuf), 1); %each column a random trial order
%             yo = y(ok);
%             Ys = [yo yo(shufidx)]; % [trials x 1 + shuffles]
%             Ys = (Ys - mean(Ys,1)) ./ std(Ys,0,1); %z-scored columns
%             zc = (c - mean(c)) / std(c);
%             zs = (s - mean(s)) / std(s);
%             rxc = zc' * Ys / (nok-1); %response vs cos
%             rxs = zs' * Ys / (nok-1); %response vs sin
%             rcs = zc' * zs / (nok-1); %cos vs sin
%             rr = sqrt((rxc.^2 + rxs.^2 - 2*rxc.*rxs*rcs) / (1 - rcs^2)); % [1 x 1 + shuffles] circular-linear r
%             ph_r{file}(b,r) = rr(1);
%             ph_rshuf{file}(b,r,:) = rr(2:end);
%             ph_p{file}(b,r) = (1 + sum(rr(2:end) >= rr(1))) / (1 + ph_nshuf);

%             %preferred phase: the peak of the cosine fit
%             beta = [ones(nok,1) c s] \ yo;
%             ph_pref{file}(b,r) = atan2(beta(3), beta(2));

%             %mean response in each phase bin
%             bok = bi(ok);
%             for j = 1:ph_nbins
%                 ph_bin{file}(j,b,r) = mean(yo(bok == j)); %NaN if the bin is empty
%             end
%         end
%     end
% end
% clear X a Ys

% %across files: mean r vs the shuffles' mean r, and do the preferred phases line up (Rayleigh)?
% ph_nfiles = zeros(nphb,nresp); %files per band x measure
% ph_meanr = nan(nphb,nresp);
% ph_ppop = nan(nphb,nresp); %shuffle p of the mean r
% ph_rayp = nan(nphb,nresp); %Rayleigh p of the preferred phases over files
% ph_meanpref = nan(nphb,nresp); %rad, their mean direction
% for b = 1:nphb
%     for r = 1:nresp
%         rr = [];
%         rs = [];
%         pr = [];
%         for file = usefiles
%             if isempty(ph_r{file}) || isnan(ph_r{file}(b,r))
%                 continue
%             end
%             rr(end+1,1) = ph_r{file}(b,r); %#ok<SAGROW>
%             rs(end+1,:) = double(reshape(ph_rshuf{file}(b,r,:), 1, [])); %#ok<SAGROW>
%             pr(end+1,1) = ph_pref{file}(b,r); %#ok<SAGROW>
%         end
%         n = numel(rr);
%         ph_nfiles(b,r) = n;
%         if n < min_files
%             continue
%         end
%         ph_meanr(b,r) = mean(rr);
%         ph_ppop(b,r) = (1 + sum(mean(rs,1) >= ph_meanr(b,r))) / (1 + ph_nshuf);
%         Rn = abs(sum(exp(1i*pr)));
%         ph_rayp(b,r) = min(1, exp(sqrt(1 + 4*n + 4*(n^2 - Rn^2)) - (1 + 2*n)));
%         ph_meanpref(b,r) = angle(sum(exp(1i*pr)));
%     end
% end
% elapsed_time = toc;
% fprintf('execution time: %.2f seconds\n', elapsed_time);

% %the section's report lines
% report_ph = strings(0,1);
% report_ph(end+1) = "Phase at stimulus onset (AR forecast from pre-stim data only), across files:";
% report_ph(end+1) = "   (mean circular-linear r, files, shuffle p of the mean r, Rayleigh p of the preferred phases, mean preferred phase)";
% for b = 1:nphb
%     nonu = 0; %files whose trial phases cluster in one direction
%     nonu2 = 0; %or in two opposite ones
%     for file = usefiles
%         nonu = nonu + (ph_unifp{file}(b) < 0.05);
%         nonu2 = nonu2 + (ph_unifp2{file}(b) < 0.05);
%     end
%     report_ph(end+1) = "   " + ph_names(b) + " (trial phases not uniform, Rayleigh p < 0.05: one cluster in " + nonu + ", two opposite in " + ...
%         nonu2 + " of " + numel(usefiles) + " files):"; %#ok<SAGROW>
%     for r = 1:nresp
%         report_ph(end+1) = "      " + resp_names(r) + ": r " + compose("%.2f",ph_meanr(b,r)) + ", n = " + ph_nfiles(b,r) + ...
%             ", p = " + compose("%.3g",ph_ppop(b,r)) + ", Rayleigh p = " + compose("%.3g",ph_rayp(b,r)) + ", " + ...
%             compose("%.0f",ph_meanpref(b,r)*180/pi) + " deg"; %#ok<SAGROW>
%     end
% end
% report_ph = report_ph(:); %lines x 1
% disp(join(report_ph, newline))

% %add to the saved results
% settings_ph = struct('ph_bands',ph_bands, 'ph_order',ph_order, 'ph_ds',ph_ds, 'ph_arorder',ph_arorder, ...
%     'ph_edge_ms',ph_edge_ms, 'ph_fut_ms',ph_fut_ms, 'ph_nbins',ph_nbins, 'ph_nshuf',ph_nshuf, 'ph_seed',ph_seed);
% save([save_directory '\StochRes_multi\' fname], 'settings_ph','report_ph','ph_names','ph_bincent','ph_phase','ph_unifp','ph_unifp2', ...
%     'ph_r','ph_p','ph_pref','ph_bin','ph_rshuf','ph_nfiles','ph_meanr','ph_ppop','ph_rayp','ph_meanpref', '-append');
% disp('saved (phase results added)')


% %% Data Visualization: low frequency phase at stimulus onset vs response

% %figure 1, one panel per file (slider / left-right arrow keys): rows = response measures, columns = bands; every trial as
% %a grey dot (its phase, its response) and the mean per phase bin in black
% %figure 2, every file together: each file's binned means z-scored within the file (grey, so files with different
% %response sizes line up), their mean in black
% if plot_phase == 1 && isempty(usefiles) == false
%     disp('Phase: Making some pictures for you')
%     bindeg = ph_bincent*180/pi;

%     %--- figure 1: each file ---
%     phfig = figure();
%     set(phfig, 'Position', get(0, 'Screensize'));
%     for a = 1:numel(usefiles)
%         file = usefiles(a);
%         [~,fname_f] = fileparts(filesused(file,3));
%         pan = uipanel(phfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
%             'Tag','filepanel', 'UserData',a, 'Visible', a == 1);
%         tl = tiledlayout(pan, nresp, nphb, 'TileSpacing','compact', 'Padding','compact');
%         title(tl, char(fname_f + " (" + filesused(file,2) + "), V1 ch " + v1ch(filemouse(file)) + ": response vs phase at onset " + ...
%             "(AR forecast; 0 = peak, +-180 = trough of the band-passed LFP). r = circular-linear, p = " + ph_nshuf + " trial shuffles"), ...
%             'Interpreter','none')
%         for r = 1:nresp
%             for b = 1:nphb
%                 ax = nexttile(tl);
%                 hold(ax,'on')
%                 plot(ax, ph_phase{file}(:,b)*180/pi, resp{file}(:,r), '.', 'Color',[0.6 0.6 0.6], 'MarkerSize',8)
%                 plot(ax, bindeg, ph_bin{file}(:,b,r), 'k.-', 'LineWidth',1.5, 'MarkerSize',14)
%                 hold(ax,'off')
%                 xlim(ax, [-180 180])
%                 xticks(ax, -180:90:180)
%                 title(ax, ph_names(b) + ": r = " + compose("%.2f",ph_r{file}(b,r)) + ", p = " + compose("%.3g",ph_p{file}(b,r)), ...
%                     'FontWeight','normal')
%                 if b == 1
%                     ylabel(ax, resp_names(r) + " (" + resp_units(r) + ")")
%                 end
%                 if r == nresp
%                     xlabel(ax, 'phase at onset (deg)')
%                 end
%             end
%         end
%     end

%     %the slider (finds the panels by their Tag, so it still works in the saved figure)
%     npan = numel(usefiles);
%     if npan > 1
%         uicontrol(phfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
%             'String','file:', 'HorizontalAlignment','right')
%         set(phfig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right arrow keys step the slider too
%         uicontrol(phfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
%             'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','fileslider', ...
%             'Callback', @(src,evt) set(findobj(src.Parent,'Tag','filepanel'), {'Visible'}, ...
%             num2cell(cell2mat(get(findobj(src.Parent,'Tag','filepanel'),'UserData')) == round(src.Value))));
%     end

%     %--- figure 2: every file together ---
%     phallfig = figure();
%     set(phallfig, 'Position', get(0, 'Screensize'));
%     tl = tiledlayout(phallfig, nresp, nphb, 'TileSpacing','compact', 'Padding','compact');
%     title(tl, ['Response vs phase at onset, every file (AR forecast): grey = each file''s binned means, ' ...
%         'z-scored within the file; black = their mean. r = mean circular-linear r, p = vs the trial shuffles; ' ...
%         'Rayleigh = do the files'' preferred phases line up?'])
%     for r = 1:nresp
%         for b = 1:nphb
%             ax = nexttile(tl);
%             hold(ax,'on')
%             zall = [];
%             for file = usefiles
%                 bm = ph_bin{file}(:,b,r);
%                 if all(isnan(bm))
%                     continue
%                 end
%                 zb = (bm - mean(bm,'omitnan')) / std(bm,'omitnan'); %z-scored within the file
%                 plot(ax, bindeg, zb, '-', 'Color',[0.7 0.7 0.7])
%                 zall = [zall zb]; %#ok<AGROW>
%             end
%             if isempty(zall) == false
%                 plot(ax, bindeg, mean(zall,2,'omitnan'), 'k.-', 'LineWidth',2, 'MarkerSize',14)
%             end
%             yline(ax, 0, 'Color',[0.6 0.6 0.6])
%             hold(ax,'off')
%             xlim(ax, [-180 180])
%             xticks(ax, -180:90:180)
%             title(ax, {char(ph_names(b) + ": r = " + compose("%.2f",ph_meanr(b,r)) + ", p = " + compose("%.3g",ph_ppop(b,r)) + ...
%                 ", n = " + ph_nfiles(b,r)), char("Rayleigh p = " + compose("%.3g",ph_rayp(b,r)) + ", mean pref " + ...
%                 compose("%.0f",ph_meanpref(b,r)*180/pi) + " deg")}, 'FontWeight','normal')
%             if b == 1
%                 ylabel(ax, resp_names(r) + " (z)")
%             end
%             if r == nresp
%                 xlabel(ax, 'phase at onset (deg)')
%             end
%         end
%     end

%     if plotsave == 1
%         if isfolder([save_directory '\Figures_StochResMulti']) == false
%             mkdir([save_directory '\Figures_StochResMulti'])
%         end
%         savefig(phfig,[save_directory '\Figures_StochResMulti\State_PhaseAtOnset_PerFile'],'compact')
%         savefig(phallfig,[save_directory '\Figures_StochResMulti\State_PhaseAtOnset_AllFiles'],'compact')
%     end
% end


%% Data Visualization: every trial stacked, V1 vs probe 2 (S1), each file

%every good trial of one file, each a fixed distance below the last (first trial at the top, recording order; the labels
%are tr_keep values, as on the response-over-the-recording figure), bandpassed. Two channels:
%  V1 = this script's response channel (v1ch: kept channel v1_row from the top of the highest v1_label shank)
%  probe 2 (S1) = the kept channel of ProbeMaps{stk_p2} with the most negative trial-mean peak in stk_p2_peak_ms, over
%       every file of the animal (so all its files show the same channel). No shank pick here: set stk_p2ch to choose
%one slider steps through the files, a 2nd one shows V1, probe 2 or both on the same axes (same spacing, so a trial's two
%traces sit at the same height). Press s to sort the trials by RMSsum (biggest on top), s again for recording order.
%As the whisker script's stacked trials, a bit more spread out and with thicker lines.
%Reloads every file for the probe 2 channels (about as long as the first loading)

%settings for this section only
stk_hz = [3 80]; %Hz, bandpass for the plotted trials (zero-phase Butterworth)
stk_plot_ms = [-500 1500]; %ms, stretch shown
stk_pad_ms = 1000; %ms of data on each side of the shown stretch, for the filter to settle
stk_spacing_uv = []; %uV between stacked trials to start at (the nearest of stk_spacings); [] = stk_spread x the median trial SD over all files (auto)
stk_spread = 6; %auto spacing, x the median trial SD (the whisker script uses 4)
stk_spacings = [100 200 300 400 500]; %uV, the spacings the i / o keys step through
stk_lw = 0.9; %line width (the whisker script uses 0.5)
stk_p2 = 2; %probe index of the 2nd trace (S1 = ProbeMaps{2} for now, not picked by its Areas name)
stk_p2_peak_ms = [0 200]; %ms, window of the trial-mean negative peak that picks the probe 2 channel
stk_p2ch = []; %probe 2 raw channel ID per animal (one per mice entry, NaN = auto pick); [] = auto for every animal
stk_sort_resp = 1; %press s on the figure: trials sorted by this response measure (1 = RMSsum), biggest at the top; s again = back

disp('Stacked trials: stacking every trial like pancakes')
if isempty(stk_p2ch)
    stk_p2ch = nan(nmice,1);
end

%the bandpass, second-order sections (stable at low cutoffs), run forward and backward on the padded stretch, then cut
%to the shown one
[z,p,k] = butter(2, stk_hz/(fs/2), 'bandpass');
[stk_sos,stk_g] = zp2sos(z,p,k);
padidx = find(t_lfp >= stk_plot_ms(1) - stk_pad_ms & t_lfp <= stk_plot_ms(2) + stk_pad_ms); %samples filtered
t_pad = t_lfp(padidx); %ms
inshow = t_pad >= stk_plot_ms(1) & t_pad <= stk_plot_ms(2); %shown samples within padidx
t_stk = t_pad(inshow); %ms
pkin = t_pad >= stk_p2_peak_ms(1) & t_pad <= stk_p2_peak_ms(2); %probe 2 peak window within padidx
blin = t_pad >= -100 & t_pad < 0; %baseline taken out of the trial means before the peak

%each animal: bandpass its V1 trials, load its probe 2 trials (the same trials), pick the probe 2 channel, bandpass it
stk_v1tr = cell(1,nfiles); %{files} [shown samples x trials] uV, bandpassed V1 channel
stk_p2tr = cell(1,nfiles); %{files} [shown samples x trials] uV, bandpassed probe 2 channel ([] = none)
stk_p2used = nan(nmice,1); %probe 2 channel shown per animal (raw ID)
stk_p2how = strings(nmice,1); %how it was picked
stk_notes = strings(0,1); %animals without a probe 2 trace and why (for the report)
tic
for m = 1:nmice
    afiles = find(filemouse == m & ntrials > 0); %this animal's files
    if isempty(afiles)
        continue
    end
    for file = afiles
        v = filtfilt(stk_sos, stk_g, double(lfp_v1{file}(:,padidx))'); % [padded samples x trials] uV
        stk_v1tr{file} = v(inshow,:);
    end

    %probe 2's kept channels (probe minus Ch_Remove)
    pinfo = load(fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat"),'ProbeInfo');
    pinfo = pinfo.ProbeInfo;
    if numel(pinfo.ProbeMaps) < stk_p2 || stk_p2 == mouseProbe(m)
        stk_notes(end+1) = mice(m) + ": no probe " + stk_p2 + " apart from the V1 probe, V1 only"; %#ok<SAGROW>
        continue
    end
    chremove = [];
    if numel(pinfo.Ch_Remove) >= stk_p2
        chremove = pinfo.Ch_Remove{stk_p2};
    end
    chanlist_p2 = setdiff(nonzeros(pinfo.ProbeMaps{stk_p2}), chremove(:)); %sorted column of raw channel IDs
    if isnan(stk_p2ch(m)) == false && ismember(stk_p2ch(m), chanlist_p2) == false
        stk_notes(end+1) = mice(m) + ": stk_p2ch " + stk_p2ch(m) + " is not a kept probe " + stk_p2 + " channel, V1 only"; %#ok<SAGROW>
        continue
    end

    %every file's good trials (the same as V1) of every kept probe 2 channel, padded stretch only
    p2dat = cell(1,numel(afiles)); %{files of the animal} [trials x padded samples x kept channels] uV, single
    for j = 1:numel(afiles)
        file = afiles(j);
        [~,fname] = fileparts(filepath{file});
        disp(['Stacked trials: loading probe ' num2str(stk_p2) ' of ' fname])
        d = load(filepath{file},'stim_lfp_stimchunks');
        p2dat{j} = single(d.stim_lfp_stimchunks(trnum{file}, padidx, chanlist_p2));
        clear d
    end

    %the channel: set by hand, or the most negative trial-mean peak (mean over every trial of the animal, its -100 to 0
    %ms mean taken out, so slow offsets don't decide it)
    if isnan(stk_p2ch(m)) == false
        stk_p2used(m) = stk_p2ch(m);
        stk_p2how(m) = "set by hand";
    else
        erp = zeros(numel(padidx), numel(chanlist_p2)); % [padded samples x kept channels] uV
        for j = 1:numel(afiles)
            erp = erp + reshape(double(sum(p2dat{j},1)), numel(padidx), []);
        end
        erp = erp / sum(ntrials(afiles));
        erp = erp - mean(erp(blin,:),1);
        [pkval,best] = min(min(erp(pkin,:),[],1)); %most negative peak of any channel
        stk_p2used(m) = chanlist_p2(best);
        stk_p2how(m) = "most negative trial-mean peak, " + compose("%.0f",pkval) + " uV in " + stk_p2_peak_ms(1) + "-" + ...
            stk_p2_peak_ms(2) + " ms";
    end

    %bandpass that channel's trials, keep the shown stretch
    for j = 1:numel(afiles)
        v = filtfilt(stk_sos, stk_g, double(p2dat{j}(:,:,chanlist_p2 == stk_p2used(m)))'); % [padded samples x trials] uV
        stk_p2tr{afiles(j)} = v(inshow,:);
    end
    clear p2dat
end
clear pinfo v
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);

%how far apart, the same in every file so they compare: set by hand, or stk_spread x the typical trial SD of every
%file's trials (both channels)
stkfiles = find(ntrials > 0); %files with a panel
sds = [];
for file = stkfiles
    sds = [sds std(stk_v1tr{file},0,1) std(stk_p2tr{file},0,1)]; %#ok<AGROW> (no probe 2 trace = [], adds nothing)
end
if isempty(stk_spacing_uv) == true
    spacing = stk_spread*median(sds); %auto, one value for every file
else
    spacing = stk_spacing_uv;
end
[~,spi] = min(abs(stk_spacings - spacing)); %start at the nearest of the i / o key options
spacing = stk_spacings(spi);
maxtr = max(ntrials(stkfiles)); %the most trials of any file, sets every panel's y range

%one panel per file: every trial at its own height (line UserData 1 = V1, 2 = probe 2, for the view slider)
stkfig = figure();
set(stkfig, 'Position', get(0, 'Screensize'));
for a = 1:numel(stkfiles)
    file = stkfiles(a);
    m = filemouse(file);
    ntr = ntrials(file);
    [~,fname] = fileparts(filesused(file,3));

    % %how far apart (trial 1 at the top)
    % %commented out: worked out per file, so the files didn't compare. Now one spacing for all of them (above)
    % if isempty(stk_spacing_uv) == true
    %     sds = std(stk_v1tr{file},0,1);
    %     if isempty(stk_p2tr{file}) == false
    %         sds = [sds std(stk_p2tr{file},0,1)]; %#ok<AGROW>
    %     end
    %     spacing = stk_spread*median(sds); %auto: stk_spread x the typical trial SD (both channels)
    % else
    %     spacing = stk_spacing_uv;
    % end
    offs = -(0:ntr-1)*spacing; % [1 x trials] uV, recording order

    %the heights when sorted by the response (press s): the trial with the biggest response on top
    [~,ord] = sort(resp{file}(:,stk_sort_resp), 'descend'); %trials, biggest first
    rk = zeros(1,ntr);
    rk(ord) = 1:ntr; %each trial's place in the sorted stack
    offs_s = -(rk-1)*spacing; % [1 x trials] uV, sorted

    pan = uipanel(stkfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
        'Tag','stkpanel', 'UserData',a, 'Visible', a == 1);
    ax = axes(pan); %#ok<LAXES> a new axes in each panel
    hold(ax,'on')
    hv = plot(ax, t_stk, stk_v1tr{file} + offs, 'k-', 'LineWidth',stk_lw, 'Tag','stkline');
    hleg = hv(1);
    legtxt = "V1 ch" + v1ch(m);
    p2txt = "probe " + stk_p2 + ": none (" + strjoin(stk_notes(startsWith(stk_notes, mice(m) + ":")), "; ") + ")";
    hs = gobjects(0);
    if isempty(stk_p2tr{file}) == false
        hs = plot(ax, t_stk, stk_p2tr{file} + offs, 'r-', 'LineWidth',stk_lw, 'Tag','stkline');
        hleg(2) = hs(1);
        legtxt(2) = "probe " + stk_p2 + " ch" + stk_p2used(m);
        p2txt = "probe " + stk_p2 + " (red): ch" + stk_p2used(m) + " (" + stk_p2how(m) + ", all the animal's files)";
    end
    %each line remembers [probe (1 = V1, 2 = probe 2, for the view slider), its recording-order height, its sorted height]
    for tr = 1:ntr
        hv(tr).UserData = [1 offs(tr) offs_s(tr)];
        if isempty(hs) == false
            hs(tr).UserData = [2 offs(tr) offs_s(tr)];
        end
    end
    xline(ax, 0, 'b', 'LineWidth',1) %stim onset
    hold(ax,'off')
    xlim(ax, stk_plot_ms)
    ylim(ax, [-(maxtr-1)*spacing - 2*spacing, 2*spacing]) %the same in every file, so they compare

    %trial labels for both orders, kept in the axes for the s key (yticks has to go low to high)
    tickstep = max(1, round(ntr/25)); %don't label every trial when there are hundreds
    tk = struct();
    tk.ticks = {fliplr(offs(1:tickstep:ntr)), fliplr(-((1:tickstep:ntr)-1)*spacing)};
    tk.labels = {string(flipud(trnum{file}(1:tickstep:ntr))), string(flipud(trnum{file}(ord(1:tickstep:ntr))))};
    tk.ylabels = {'trial (tr\_keep value, recording order)', ...
        char("trial (tr\_keep value), sorted by " + resp_names(stk_sort_resp) + ", biggest at the top")};
    set(ax, 'Tag','stkax', 'UserData',tk)
    yticks(ax, tk.ticks{1})
    yticklabels(ax, tk.labels{1})
    xlabel(ax, 'ms')
    ylabel(ax, tk.ylabels{1})
    legend(ax, hleg, legtxt, 'Location','northeastoutside')
    title(ax, {char(fname + " (" + filesused(file,2) + "): all " + ntr + " trials, " + stk_hz(1) + "-" + stk_hz(2) + ...
        " Hz bandpass"), ...
        char("V1 (black): ch" + v1ch(m) + ", shank " + v1shank(m) + " (highest " + v1_label + " score), kept channel " + ...
        v1_row + " from the top   |   " + p2txt)}, 'Interpreter','none')
end

%the file slider (finds the panels by their Tag, so it still works in the saved figure)
npan = numel(stkfiles);
if npan > 1
    uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.02 0.008 0.08 0.03], ...
        'String','file:', 'HorizontalAlignment','right')
    uicontrol(stkfig, 'Style','slider', 'Units','normalized', 'Position',[0.11 0.01 0.35 0.03], ...
        'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','fileslider', ...
        'Callback', @(src,evt) set(findobj(src.Parent,'Tag','stkpanel'), {'Visible'}, ...
        num2cell(cell2mat(get(findobj(src.Parent,'Tag','stkpanel'),'UserData')) == round(src.Value))));
end

%the view slider: 1 = V1, 2 = probe 2, 3 = both. The one hidden is 3 - view (view 3 hides none)
uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.5 0.008 0.2 0.03], ...
    'String',"view (1 = V1, 2 = probe " + stk_p2 + ", 3 = both):", 'HorizontalAlignment','right')
uicontrol(stkfig, 'Style','slider', 'Units','normalized', 'Position',[0.71 0.01 0.2 0.03], ...
    'Min',1, 'Max',3, 'Value',3, 'SliderStep',[0.5 0.5], 'Tag','viewslider', ...
    'Callback', @(src,evt) set(findobj(src.Parent,'Tag','stkline'), {'Visible'}, ...
    num2cell(cellfun(@(u) u(1), get(findobj(src.Parent,'Tag','stkline'),'UserData')) ~= 3 - round(src.Value))));

%the trial order, switched with the s key (UserData 0 = recording order, 1 = sorted)
uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.915 0.005 0.08 0.04], 'Tag','sortlabel', ...
    'UserData',0, 'String','order: recording (s = sort)', 'HorizontalAlignment','left')

%the spacing, top left, stepped by the i / o keys (UserData: the options, the current one, the unit)
uicontrol(stkfig, 'Style','text', 'Units','normalized', 'Position',[0.005 0.96 0.2 0.03], 'Tag','spacinglabel', ...
    'UserData',struct('opts',stk_spacings, 'i',spi, 'unit','uV'), 'HorizontalAlignment','left', ...
    'String',"spacing: " + spacing + " uV, every file (i / o = more / less)")
set(stkfig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right = file, up / down = view, s = sort, i / o = spacing, no click on the bars needed
drawnow

if plotsave == 1
    if isfolder([save_directory '\Figures_StochResMulti']) == false
        mkdir([save_directory '\Figures_StochResMulti'])
    end
    savefig(stkfig,[save_directory '\Figures_StochResMulti\State_StackedTrials_V1vsProbe2'],'compact')
end

%which channels each animal showed, and who had no probe 2 trace
report_stk = strings(0,1);
report_stk(end+1) = "Stacked trials (" + stk_hz(1) + "-" + stk_hz(2) + " Hz), channels shown:";
for m = unique(filemouse(stkfiles))
    report_stk(end+1) = "   " + mice(m) + ": V1 ch " + v1ch(m) + ", probe " + stk_p2 + " ch " + stk_p2used(m) + ...
        " (" + stk_p2how(m) + ")"; %#ok<SAGROW>
end
report_stk = [report_stk(:); "   " + stk_notes(:)]; %(:) = both columns, (end+1) grows them into rows
disp(join(report_stk, newline))




%Now beginning the S1 state section


%% Data Extraction: S1 channels + each one's pre-stim spectrum (same files, same trials as V1)

%settings for the S1 sections only
s1_prb = 2; %probe index of S1 (ProbeMaps{2} for now, not picked by its Areas name)
s1_plot_ms = [-100 500]; %ms, each channel's trial mean shown for the shank pick
s1_pick_con = 'lightwhisker'; %the condition whose trial mean is shown for the shank pick (the one that drives S1)
s1_shanks_set = {}; %S1 shanks per mice entry, to skip the pick by eye (e.g. {[2 3], [1 2], ...}; an empty entry = pick
    %that animal by eye); {} = pick every animal by eye
plot_s1 = 1; %pictures? 0 = no, 1 = yes

%Is the brain state behind V1's light response visible in S1 too? The same pre_ms stretch of the same trials, but S1's
%spectrum: the mean spectrum of every kept channel on the S1 shanks you pick by eye (linear power, as pre_chans = 2 does
%for V1), then the same features (band powers, ratios, 1/f) and three questions, per file:
%  S1 alone: each S1 feature vs each V1 response measure (Spearman across trials)
%  V1 <-> S1 link: each V1 feature vs the same S1 feature (Spearman across trials): how much of the state they share
%  S1 beyond V1: S1 feature vs response with the same V1 feature held constant (partial Spearman): does S1 predict
%    anything the V1 spectrum doesn't already?
%Across files as the V1 part: mean rho (Fisher z), t-test + signrank of z vs 0, Holm over each question's tested pairs.
%"V1 feature" = feat above (its spectrum set by pre_chans).
%This section reloads every file (about as long as the first loading) and keeps each S1 channel's spectrum, so the
%shank pick below can be redone without loading again
disp('S1: pre-stim S1 spectrum vs the V1 response')

%each animal's kept S1 channels and where they sit on the probe
pmaps_s1 = cell(1,nmice); %{animals} [rows x shanks] raw channel IDs, 0 = no site
chanlist_s1 = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
chrow_s1 = cell(1,nmice); %{animals} ProbeMaps row of each kept channel
chshank_s1 = cell(1,nmice); %{animals} ProbeMaps column (shank)
s1_notes = strings(0,1); %animals left out and why (for the report)
for m = 1:nmice
    if any(filemouse == m & ntrials > 0) == false
        continue %no good trials (or no V1 channel)
    end
    pinfo = load(fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat"),'ProbeInfo');
    pinfo = pinfo.ProbeInfo;
    if numel(pinfo.ProbeMaps) < s1_prb || s1_prb == mouseProbe(m)
        s1_notes(end+1) = mice(m) + ": no probe " + s1_prb + " apart from the V1 probe, left out"; %#ok<SAGROW>
        continue
    end
    pmaps_s1{m} = pinfo.ProbeMaps{s1_prb};
    chremove = [];
    if numel(pinfo.Ch_Remove) >= s1_prb
        chremove = pinfo.Ch_Remove{s1_prb};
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

%every file: the good trials V1 used (trnum, so S1 and V1 stay paired trial by trial), each kept S1 channel's
%multitaper pre_ms spectrum (exactly as the features section, before the channel mean), and, in the s1_pick_con files
%only, each channel's trial mean summed per animal (for the pick figure)
s1_erpidx = find(t_lfp >= s1_plot_ms(1) & t_lfp <= s1_plot_ms(2)); %samples of the pick figure
s1_psdch = cell(1,nfiles); %{files} [freqs x trials x kept S1 channels] uV^2/Hz, single, each channel's own spectrum
s1_erp = cell(1,nmice); %{animals} [samples x kept S1 channels] uV, summed over the s1_pick_con trials
s1_erpn = zeros(nmice,1); %trials summed into it
tic
for file = 1:nfiles
    m = filemouse(file);
    ntr = ntrials(file);
    if ntr == 0 || isempty(chanlist_s1{m})
        continue
    end
    con = filecon(file);
    nch = numel(chanlist_s1{m});
    [~,fname] = fileparts(filepath{file});
    disp(['S1: loading ' fname])
    d = load(filepath{file},'stim_lfp_stimchunks'); %the whole file for a moment (both probes)

    %trial mean for the pick figure, s1_pick_con files only (summed here, divided at the pick)
    if strcmp(condis{con}, s1_pick_con)
        if isempty(s1_erp{m})
            s1_erp{m} = zeros(numel(s1_erpidx), nch);
        end
        s1_erp{m} = s1_erp{m} + reshape(sum(double(d.stim_lfp_stimchunks(trnum{file}, s1_erpidx, chanlist_s1{m})),1), [], nch);
        s1_erpn(m) = s1_erpn(m) + ntr;
    end

    %each channel's spectrum per trial, one channel at a time (keeps the memory small)
    s1_psdch{file} = zeros(numel(spec_f), ntr, nch, 'single'); %single: plenty of precision, half the memory
    for c = 1:nch
        X = double(d.stim_lfp_stimchunks(trnum{file}, preidx, chanlist_s1{m}(c)))'; % [pre samples x trials] uV
        X = X - mean(X,1); %each trial's own mean out
        P = zeros(nfft/2+1, ntr);
        for j = 1:ntap
            Y = fft(X .* tapers(:,j), nfft);
            P = P + abs(Y(1:nfft/2+1,:)).^2;
        end
        P = P / ntap / fs; %one-sided power spectral density (same scaling as pmtm), uV^2/Hz
        P(2:end-1,:) = 2*P(2:end-1,:);
        s1_psdch{file}(:,:,c) = P(fkeep,:); % [freqs x trials]
    end
    clear d
end
clear X P Y
elapsed_time = toc;
fprintf('S1 loading execution time: %.2f seconds\n', elapsed_time);

%animals without any s1_pick_con trials get no pick figure
for m = 1:nmice
    if isempty(chanlist_s1{m}) == false && s1_erpn(m) == 0
        s1_notes(end+1) = mice(m) + ": no " + s1_pick_con + " trials, shanks picked without the figure"; %#ok<SAGROW>
    end
end


%% Data Visualization: pick the S1 shanks (each channel's trial mean, probe layout)

%one figure per animal: every kept S1 channel's trial mean around the stimulus, s1_pick_con trials only (the
%whisker-driven S1 response), placed like the probe (rows = depth, columns = shanks). Look at which shanks sit in the
%right spot, then type them in. When every animal is done you get the list to confirm or redo. Animals set in
%s1_shanks_set skip this. Rerun this section alone to pick again (it only needs the section above)
t_s1 = t_lfp(s1_erpidx); %ms
s1_shanks = cell(1,nmice); %{animals} [1 x shanks] the chosen shanks (ProbeMaps columns)
s1_use = cell(1,nmice); %{animals} [channels x 1] logical, chanlist_s1 channels on the chosen shanks
s1figs = gobjects(1,nmice); %one figure per animal

%animals set by hand take their shanks now, the rest get picked by eye
redo = [];
for m = 1:nmice
    if isempty(chanlist_s1{m})
        continue %left out (s1_notes) or no trials
    end
    if numel(s1_shanks_set) >= m && isempty(s1_shanks_set{m}) == false
        s1_shanks{m} = intersect(s1_shanks_set{m}(:)', unique(chshank_s1{m})'); %only shanks that have kept channels
        s1_use{m} = ismember(chshank_s1{m}, s1_shanks{m});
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

        %the s1_pick_con trial mean, same y range on every channel of the animal
        if s1_erpn(m) > 0 %(no s1_pick_con trials = no figure, in s1_notes)
            nrow = size(pmaps_s1{m},1);
            nshank = size(pmaps_s1{m},2);
            erp = s1_erp{m} / s1_erpn(m); % [samples x channels] uV
            ylo = min(erp(:));
            yhi = max(erp(:));
            s1figs(m) = figure();
            set(gcf, 'Position', get(0, 'Screensize'));
            tl = tiledlayout(nrow, nshank, 'TileSpacing','tight', 'Padding','compact');
            title(tl, char(mice(m) + " S1-Probe (probe " + s1_prb + "), trial mean of " + s1_erpn(m) + " " + s1_pick_con + ...
                " trials"), 'Interpreter','none')
            for ch = 1:numel(chanlist_s1{m})
                ax = nexttile(tl, (chrow_s1{m}(ch) - 1)*nshank + chshank_s1{m}(ch)); %this channel's place on the probe (tiles run along the rows)
                plot(ax, t_s1, erp(:,ch), 'k')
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
        end

        %which shanks? (all shanks with kept channels to start with)
        dlgtitle = 'S1 shank pick';
        promt = {['Which SHANKS of ' char(mice(m)) ' should I use for the pre-stim S1 spectrum? (ProbeMaps columns, e.g. 2 3)']};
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
    picks = strings(0,1);
    pickm = []; %animals in the list (the ones with S1 channels)
    for m = 1:nmice
        if isempty(chanlist_s1{m}) == false
            picks(end+1) = mice(m) + ": shanks " + strjoin(string(s1_shanks{m}), " ") + " (" + sum(s1_use{m}) + " channels)"; %#ok<SAGROW>
            pickm(end+1) = m; %#ok<SAGROW>
        end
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
            redo = pickm(listdlg('ListString',cellstr(mice(pickm)), 'SelectionMode','multiple', ...
                'PromptString','Which animals should I redo?', 'ListSize',[250 200]));
        case btn3
            redo = pickm;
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
            savefig(s1figs(m),[save_directory '\Figures_StochResMulti\State_S1shankpick_' char(mice(m))],'compact')
        end
    end
end


%% Data Analysis: S1 pre-stim features vs the V1 response (S1 alone, V1 <-> S1 link, S1 beyond V1)

%each trial's S1 spectrum = the mean of the picked channels' spectra (linear power), then the same two-pass knee 1/f fit
%and the same features as the V1 spectrum (the fit functions, band masks and ratio pairs of the features section)
disp('S1: features + stats')
tic
pre_psd_s1 = cell(1,nfiles); %{files} [freqs x trials] uV^2/Hz
ap_q_s1 = cell(1,nfiles); %{files} [trials x 3] knee model b, sqrt(k), exponent
ap_r2_s1 = cell(1,nfiles); %{files} [trials x 1] fit R^2
feat_s1 = cell(1,nfiles); %{files} [trials x features], same columns as feat
for file = 1:nfiles
    m = filemouse(file);
    ntr = ntrials(file);
    if ntr == 0 || any(s1_use{m}) == false
        continue %no trials, S1 left out, or no shank picked
    end
    pre_psd_s1{file} = double(mean(s1_psdch{file}(:,:,s1_use{m}), 3)); % [freqs x trials] mean over the picked channels

    %each trial's 1/f fit
    ap_q_s1{file} = nan(ntr,3);
    ap_r2_s1{file} = nan(ntr,1);
    for tr = 1:ntr
        lp = log10(pre_psd_s1{file}(apmask,tr)); %log10 power
        if all(isfinite(lp)) == false %flat / missing trial stays NaN
            continue
        end
        q = aprefit(lp, apfit1(lp, apstart(polyfit(log10(fitf),lp,1),lp)));
        ap_q_s1{file}(tr,:) = q;
        ap_r2_s1{file}(tr) = 1 - sum((lp - apmodel(q,fitf)).^2) / sum((lp - mean(lp)).^2);
    end

    %the features: band powers, their ratios, then the 1/f numbers
    bp = zeros(ntr,nband); % [trials x bands] uV^2/Hz
    for b = 1:nband
        bp(:,b) = mean(pre_psd_s1{file}(bandmask(:,b),:), 1)';
    end
    expo = ap_q_s1{file}(:,3);
    knee = abs(ap_q_s1{file}(:,2)).^(2 ./ expo); %k^(1/exponent), Hz
    knee(expo <= 0) = NaN; %no knee frequency without a falling spectrum
    feat_s1{file} = [bp, bp(:,ratio_pairs(:,1)) ./ bp(:,ratio_pairs(:,2)), 10*ap_q_s1{file}(:,1), expo, knee];
end

%each file (at least min_trials trials): the three questions, across its trials
st_rho_s1 = cell(1,nfiles); %{files} [features x 3] S1 feature vs response, Spearman rho
st_p_s1 = cell(1,nfiles); %{files} its p
st_rhoall_s1 = nan(nfiles,nfeat,nresp); %the same rho, every file in one array
pc_rho = cell(1,nfiles); %{files} [features x 3] S1 feature vs response, the same V1 feature held constant (partial Spearman)
pc_p = cell(1,nfiles); %{files} its p
pc_rhoall = nan(nfiles,nfeat,nresp);
lk_rho = nan(nfiles,nfeat); % [files x features] V1 feature vs the same S1 feature, Spearman rho
lk_p = nan(nfiles,nfeat);
for file = 1:nfiles
    if ntrials(file) < min_trials || isempty(feat_s1{file})
        continue
    end
    [st_rho_s1{file}, st_p_s1{file}] = corr(feat_s1{file}, resp{file}, 'type','Spearman', 'rows','pairwise'); %S1 alone
    st_rhoall_s1(file,:,:) = st_rho_s1{file};
    pc_rho{file} = nan(nfeat,nresp);
    pc_p{file} = nan(nfeat,nresp);
    for i = 1:nfeat
        [lk_rho(file,i), lk_p(file,i)] = corr(feat{file}(:,i), feat_s1{file}(:,i), 'type','Spearman', 'rows','complete'); %V1 <-> S1
        for j = 1:nresp
            ok = all(isfinite([feat_s1{file}(:,i) resp{file}(:,j) feat{file}(:,i)]), 2); %trials with all three
            if sum(ok) < min_trials
                continue %(no MUA file)
            end
            [pc_rho{file}(i,j), pc_p{file}(i,j)] = partialcorr(feat_s1{file}(ok,i), resp{file}(ok,j), feat{file}(ok,i), ...
                'type','Spearman'); %S1 beyond V1
        end
    end
    pc_rhoall(file,:,:) = pc_rho{file};
end

%across files, the same test as the V1 part, for each question (1 = S1 alone, 2 = S1 beyond V1, 3 = V1 <-> S1 link,
%which has one column instead of one per response measure)
rhosets = {st_rhoall_s1, pc_rhoall, lk_rho}; %{questions} [files x features x measures]
xn = cell(1,3); %{questions} [features x measures] files used
xmean = cell(1,3); %mean rho via Fisher z
xpt = cell(1,3); %t-test of z vs 0
xpsr = cell(1,3); %signrank
xpholm = cell(1,3); %Holm-corrected t-test p over that question's tested pairs
for k = 1:3
    nb = size(rhosets{k},3);
    xn{k} = zeros(nfeat,nb);
    xmean{k} = nan(nfeat,nb);
    xpt{k} = nan(nfeat,nb);
    xpsr{k} = nan(nfeat,nb);
    for i = 1:nfeat
        for j = 1:nb
            z = atanh(min(max(rhosets{k}(:,i,j), -0.999, 'includenan'), 0.999, 'includenan')); %Fisher z (clipped so rho = +-1 stays finite)
            z = z(isnan(z) == false);
            xn{k}(i,j) = numel(z);
            xmean{k}(i,j) = tanh(mean(z));
            if numel(z) >= min_files
                [~,xpt{k}(i,j)] = ttest(z);
                xpsr{k}(i,j) = signrank(z);
            end
        end
    end
    xpholm{k} = nan(nfeat,nb);
    ok = find(isnan(xpt{k}) == false);
    [ps,o] = sort(xpt{k}(ok));
    nt = numel(ps);
    xpholm{k}(ok(o)) = min(1, cummax((nt - (1:nt)' + 1) .* ps));
end

%back into named variables: st_*_s1 = S1 alone, pc_* = S1 beyond V1 (features x 3), lk_* = V1 <-> S1 (features x 1)
st_n_s1 = xn{1};
st_meanrho_s1 = xmean{1};
st_pt_s1 = xpt{1};
st_psr_s1 = xpsr{1};
st_pholm_s1 = xpholm{1};
pc_n = xn{2};
pc_meanrho = xmean{2};
pc_pt = xpt{2};
pc_psr = xpsr{2};
pc_pholm = xpholm{2};
lk_n = xn{3};
lk_meanrho = xmean{3};
lk_pt = xpt{3};
lk_psr = xpsr{3};
lk_pholm = xpholm{3};
clear rhosets xn xmean xpt xpsr xpholm

%files that got the S1 correlations (the panels of the figures)
usefiles_s1 = find(cellfun(@isempty, st_rho_s1) == false);
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);

%the section's report lines
report_s1 = strings(0,1);
report_s1(end+1) = "Pre-stim S1 (probe " + s1_prb + ", " + pre_ms(1) + " to " + pre_ms(2) + " ms) vs the V1 response, " + ...
    numel(usefiles_s1) + " files with correlations";
report_s1(end+1) = "S1 shanks per animal:";
for m = 1:nmice
    if any(s1_use{m})
        report_s1(end+1) = "   " + mice(m) + ": shanks " + strjoin(string(s1_shanks{m}), " ") + " (" + sum(s1_use{m}) + " channels)"; %#ok<SAGROW>
    end
end
qnames = ["S1 alone", "S1 beyond V1 (partial Spearman, the same V1 feature held constant)"];
qmean = {st_meanrho_s1, pc_meanrho};
qn = {st_n_s1, pc_n};
qholm = {st_pholm_s1, pc_pholm};
qsr = {st_psr_s1, pc_psr};
for k = 1:2
    report_s1(end+1) = "Across files, " + qnames(k) + ", Holm-corrected t-test p < 0.05 (mean rho, n files, signrank p):"; %#ok<SAGROW>
    for j = 1:nresp
        sig = find(qholm{k}(:,j) < 0.05);
        if isempty(sig)
            report_s1(end+1) = "   " + resp_names(j) + ": none"; %#ok<SAGROW>
            continue
        end
        report_s1(end+1) = "   " + resp_names(j) + ":"; %#ok<SAGROW>
        for i = sig'
            report_s1(end+1) = "      " + feat_names(i) + ": rho " + compose("%.2f",qmean{k}(i,j)) + ", n = " + qn{k}(i,j) + ...
                ", Holm p = " + compose("%.3g",qholm{k}(i,j)) + ", signrank p = " + compose("%.3g",qsr{k}(i,j)); %#ok<SAGROW>
        end
    end
end
report_s1(end+1) = "V1 <-> S1, the same feature across trials (mean rho, n files, Holm p):";
for i = 1:nfeat
    report_s1(end+1) = "   " + feat_names(i) + ": rho " + compose("%.2f",lk_meanrho(i)) + ", n = " + lk_n(i) + ...
        ", Holm p = " + compose("%.3g",lk_pholm(i)); %#ok<SAGROW>
end
if isempty(s1_notes) == false
    report_s1(end+1) = "Notes:";
    report_s1 = [report_s1(:); "   " + s1_notes(:)]; %(:) = both columns, (end+1) grows them into rows
end
report_s1 = report_s1(:); %lines x 1
disp(join(report_s1, newline))

%add to the saved results (not s1_psdch: big, rebuilt by rerunning the S1 loading)
settings_s1 = struct('s1_prb',s1_prb, 's1_plot_ms',s1_plot_ms, 's1_pick_con',s1_pick_con, 's1_shanks_set',{s1_shanks_set});
save([save_directory '\StochRes_multi\StochRes_multi_state'], 'settings_s1','report_s1','pmaps_s1','chanlist_s1', ...
    'chrow_s1','chshank_s1','s1_shanks','s1_use','pre_psd_s1','ap_q_s1','ap_r2_s1','feat_s1','st_rho_s1','st_p_s1', ...
    'st_rhoall_s1','st_n_s1','st_meanrho_s1','st_pt_s1','st_psr_s1','st_pholm_s1','pc_rho','pc_p','pc_rhoall','pc_n', ...
    'pc_meanrho','pc_pt','pc_psr','pc_pholm','lk_rho','lk_p','lk_n','lk_meanrho','lk_pt','lk_psr','lk_pholm', '-append');
disp('saved (S1 results added)')


%% Data Visualization: pre-stim S1 vs the V1 response

%figure 1, one panel per file (slider / left-right arrow keys): heatmaps of the same features (rows) x response measures,
%side by side: V1 spectrum (the V1 part's rho), S1 spectrum, S1 beyond V1 (partial rho), and a narrow V1 <-> S1 column
%(the same feature in both areas). * = p < 0.05 uncorrected, as the V1 heatmap
%figure 2, every file together: rows = response measures, left = S1 rho per file, right = S1 beyond V1; dots colored
%by animal, black bar = mean (Fisher z), * = that column's own Holm-corrected t-test; bottom = V1 <-> S1 rho per file
if plot_s1 == 1 && isempty(usefiles_s1) == false
    disp('S1: Making some pictures for you')
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];

    %--- figure 1: each file ---
    s1rhofig = figure();
    set(s1rhofig, 'Position', get(0, 'Screensize'));
    hm_w = [3 3 3 1]; %tile widths: the three response heatmaps, then the link column
    for a = 1:numel(usefiles_s1)
        file = usefiles_s1(a);
        m = filemouse(file);
        [~,fname_f] = fileparts(filesused(file,3));
        pan = uipanel(s1rhofig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','filepanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, 1, sum(hm_w), 'TileSpacing','compact', 'Padding','compact');
        title(tl, {char(fname_f + " (" + filesused(file,2) + "), response V1 ch " + v1ch(m) + ", " + ntrials(file) + " trials"), ...
            ['pre-stim (' num2str(pre_ms(1)) ' to ' num2str(pre_ms(2)) ' ms) features, Spearman across trials, * = p < 0.05 uncorrected']}, ...
            'Interpreter','none')

        %the four heatmaps
        hm_rho = {st_rho{file}, st_rho_s1{file}, pc_rho{file}, lk_rho(file,:)'};
        hm_p = {st_p{file}, st_p_s1{file}, pc_p{file}, lk_p(file,:)'};
        hm_title = ["V1 spectrum (" + pre_txt(m) + ")", "S1 spectrum (shanks " + strjoin(string(s1_shanks{m}), " ") + ")", ...
            "S1 beyond V1 (partial, same V1 feature held constant)", "V1 <-> S1"];
        hm_x = {resp_names, resp_names, resp_names, "same feature"};
        for k = 1:4
            ax = nexttile(tl, [1 hm_w(k)]);
            imagesc(ax, hm_rho{k}, 'AlphaData', isnan(hm_rho{k}) == false) %NaN cells see-through...
            set(ax, 'Color',[0.85 0.85 0.85]) %...onto grey, so they don't look like rho = -1
            colormap(ax, bwr)
            clim(ax, [-1 1])
            hold(ax,'on')
            [si,sj] = find(hm_p{k} < 0.05);
            if isempty(si) == false
                text(ax, sj, si, repmat("*",numel(si),1), 'HorizontalAlignment','center', 'FontSize',14)
            end
            hold(ax,'off')
            xticks(ax, 1:numel(hm_x{k}))
            xticklabels(ax, hm_x{k})
            yticks(ax, 1:nfeat)
            if k == 1
                yticklabels(ax, feat_names)
            else
                yticklabels(ax, [])
            end
            title(ax, hm_title(k), 'FontWeight','normal', 'Interpreter','none')
        end
        cb = colorbar(ax);
        cb.Label.String = 'Spearman rho';
    end

    %the slider (finds the panels by their Tag, so it still works in the saved figure)
    npan = numel(usefiles_s1);
    if npan > 1
        uicontrol(s1rhofig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
            'String','file:', 'HorizontalAlignment','right')
        set(s1rhofig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right arrow keys step the slider too
        uicontrol(s1rhofig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
            'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','fileslider', ...
            'Callback', @(src,evt) set(findobj(src.Parent,'Tag','filepanel'), {'Visible'}, ...
            num2cell(cell2mat(get(findobj(src.Parent,'Tag','filepanel'),'UserData')) == round(src.Value))));
    end

    %--- figure 2: every file together ---
    ancol = lines(nmice); %one color per animal
    s1acfig = figure();
    set(s1acfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(s1acfig, nresp+1, 2, 'TileSpacing','compact', 'Padding','compact');
    title(tl, ['Pre-stim (' num2str(pre_ms(1)) ' to ' num2str(pre_ms(2)) ' ms) S1 features vs the V1 light response, ' ...
        'Spearman rho per file; bar = mean (Fisher z); * = Holm-corrected t-test of z vs 0 across files, p < 0.05'])
    qrhoall = {st_rhoall_s1, pc_rhoall}; %the two columns: S1 alone, S1 beyond V1
    hleg = gobjects(1,nmice); %one legend entry per animal
    for r = 1:nresp
        for k = 1:2
            ax = nexttile(tl);
            hold(ax,'on')
            yline(ax, 0, 'Color',[0.6 0.6 0.6])
            for file = usefiles_s1
                m = filemouse(file);
                xoff = (m - (nmice+1)/2) * 0.6/nmice; %animals side by side within each feature
                hleg(m) = plot(ax, (1:nfeat) + xoff, qrhoall{k}(file,:,r), 'o', 'MarkerSize',4, ...
                    'MarkerFaceColor',ancol(m,:), 'MarkerEdgeColor','none', 'DisplayName',mice(m));
            end
            plot(ax, 1:nfeat, qmean{k}(:,r), '_', 'Color','k', 'MarkerSize',16, 'LineWidth',2)
            sig = find(qholm{k}(:,r) < 0.05);
            if isempty(sig) == false
                text(ax, sig, repmat(1.05,numel(sig),1), repmat("*",numel(sig),1), 'HorizontalAlignment','center', 'FontSize',14)
            end
            hold(ax,'off')
            xlim(ax, [0.5 nfeat+0.5])
            ylim(ax, [-1 1.15])
            xticks(ax, 1:nfeat)
            if r == nresp
                xticklabels(ax, feat_names)
            else
                xticklabels(ax, [])
            end
            if k == 1
                ylabel(ax, 'rho')
            end
            title(ax, qnames(k) + ": " + resp_names(r), 'FontWeight','normal')
        end
    end

    %bottom: the V1 <-> S1 link, one dot per file per feature
    ax = nexttile(tl, [1 2]);
    hold(ax,'on')
    yline(ax, 0, 'Color',[0.6 0.6 0.6])
    for file = usefiles_s1
        m = filemouse(file);
        xoff = (m - (nmice+1)/2) * 0.6/nmice;
        plot(ax, (1:nfeat) + xoff, lk_rho(file,:), 'o', 'MarkerSize',4, 'MarkerFaceColor',ancol(m,:), 'MarkerEdgeColor','none')
    end
    plot(ax, 1:nfeat, lk_meanrho, '_', 'Color','k', 'MarkerSize',16, 'LineWidth',2)
    sig = find(lk_pholm < 0.05);
    if isempty(sig) == false
        text(ax, sig, repmat(1.05,numel(sig),1), repmat("*",numel(sig),1), 'HorizontalAlignment','center', 'FontSize',14)
    end
    hold(ax,'off')
    xlim(ax, [0.5 nfeat+0.5])
    ylim(ax, [-1 1.15])
    xticks(ax, 1:nfeat)
    xticklabels(ax, feat_names)
    ylabel(ax, 'rho')
    title(ax, 'V1 <-> S1: each V1 feature vs the same S1 feature, Spearman across trials', 'FontWeight','normal')
    lg = legend(ax, hleg(isgraphics(hleg)), 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(s1rhofig,[save_directory '\Figures_StochResMulti\State_S1FeatureRho_PerFile'],'compact')
        savefig(s1acfig,[save_directory '\Figures_StochResMulti\State_S1FeatureRho_AllFiles'],'compact')
    end
end




%Now the local function for the slider figures. MATLAB wants these at the very end of the script

function fileslider_keypress(fig,evt)
%keys for the slider figures, no need to click a slider bar first: left / right = previous / next file (or animal) on
%the 'fileslider', up / down = the 'viewslider' if the figure has one (the scatter: which response measure; the stacked
%trials: V1 / probe 2 / both). s = the stacked trials only: recording order <-> sorted by the response. i / o = the
%stacked trials only: next bigger / smaller spacing of the 'spacinglabel' options, every file at once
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
        now_s = findobj(fig,'Tag','sortlabel').UserData; %0 = recording order, 1 = sorted
        %move every trace from its current height to the new one, and scale both its stored heights
        %(UserData = [probe, recording height, sorted height])
        lns = findobj(fig,'Tag','stkline');
        for k = 1:numel(lns)
            u = lns(k).UserData;
            lns(k).YData = lns(k).YData + u(2 + now_s)*(r-1);
            lns(k).UserData(2:3) = u(2:3)*r;
        end
        %and every panel's y range and trial labels, both orders' tick places (the labels stay)
        axs = findobj(fig,'Tag','stkax');
        for k = 1:numel(axs)
            ylim(axs(k), ylim(axs(k))*r)
            tk = axs(k).UserData;
            tk.ticks = {tk.ticks{1}*r, tk.ticks{2}*r};
            axs(k).UserData = tk;
            yticks(axs(k), tk.ticks{1 + now_s})
        end
        sp.i = newi;
        lab.UserData = sp;
        lab.String = "spacing: " + sp.opts(newi) + " " + sp.unit + ", every file (i / o = more / less)";
        return
    case 's'
        lab = findobj(fig,'Tag','sortlabel');
        if isempty(lab) == true
            return %not the stacked-trials figure
        end
        lab.UserData = 1 - lab.UserData; %0 = recording order, 1 = sorted
        now_s = lab.UserData;
        %move every trace from its old height to its new one (UserData = [probe, recording height, sorted height])
        lns = findobj(fig,'Tag','stkline');
        for i = 1:numel(lns)
            u = lns(i).UserData;
            lns(i).YData = lns(i).YData - u(3 - now_s) + u(2 + now_s);
        end
        %and the trial labels of every panel
        axs = findobj(fig,'Tag','stkax');
        for i = 1:numel(axs)
            tk = axs(i).UserData;
            yticks(axs(i), tk.ticks{1 + now_s})
            yticklabels(axs(i), tk.labels{1 + now_s})
            ylabel(axs(i), tk.ylabels{1 + now_s})
        end
        if now_s == 1
            lab.String = 'order: sorted (s = back)';
        else
            lab.String = 'order: recording (s = sort)';
        end
        return
    case 'rightarrow'
        tag = 'fileslider';
        step = 1;
    case 'leftarrow'
        tag = 'fileslider';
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
sl.Callback(sl,[]) %the slider's own callback does the rest (shows that file's panel)
end
