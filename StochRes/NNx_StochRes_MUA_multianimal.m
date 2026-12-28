% NNx_StochRes_MUA_multianimal.m
%
% Description: stochastic resonance (SR) in V1 multi-unit activity (MUA) across animals, L vs LW (and vs whisker-only)
%   at matched trial counts (whisker-only is off for now: condis_w = {}, L vs LW only). Expands NNx_StochRes_MUA_singleanimal.m to many animals, following the trial-count plan
%   (the animal is the unit of inference, trials are nested in animals, conditions compared only at matched n):
%     1) trial inventory: good trials per animal x condition before / after artifact rejection, < n_floor flagged
%     3) matched n: n_rep random subsets of n_min trials (the animal's smallest condition) from every condition, the
%        SAME subsets for every statistic and both alignment variants; median + spread (25-75%) over the subsets
%     4) estimate stability: each statistic against n (subsampling curve, mean over n_curve subsets per n) + its trial
%        bootstrap standard error at N; plateau = the last 10 trials of the curve move it less than that SE
%     2) sensitivity: minimum detectable LW - L effect (MDE) at n = n_sens, simulated from each animal's own trials
%        (the observed variance), vs the effect the stochres account predicts (pred_effect)
%     7) pooling: statistic ~ condition + (1 | animal) (fitlme) per comparison, + within-animal label shuffles for the
%        pre-specified ones; S1-V1 slope pooled with an animal-specific slope term; inverted U on 3 quantile bins
%        (exploratory) with an S1-shuffle null
%     8) post-run report: per-animal values with n, pooled estimates with CI, pre-specified vs exploratory
%   Statistics, every one computed on each channel (or channel pair) first, only the final statistic pooled:
%     PRE-SPECIFIED (for each pair's LW vs L): trial correlation, alignment gain, spectral change (spec_primary band,
%       first psd_nw), S1-V1 slope (S1 spike count)
%     EXPLORATORY: the other band, the second psd_nw (robustness), S1-V1 slope on the S1 rhythm, every comparison with
%       whisker-only, the inverted U
%   - trial correlation: mean pairwise Fisher z of the smoothed spike-rate time courses in align_ms (unaligned)
%   - alignment gain (split-half): template (most typical trial) and lags from one half of the subset, applied to the
%     other half, whose aligned minus unaligned mean pairwise Fisher z is the gain; then the halves swap, mean of both.
%     Lags per channel, as the single-animal script's cross-correlation (+/- max_lag_ms)
%   - spectral change: multitaper spectrum of each trial's 1 ms spike counts, divided by its own random (Poisson)
%     firing level (1 = no rhythm), post (win_ms) and pre (pre_ms, same length = same tapers), averaged over the
%     trials (power, never traces), band mean, 10*log10(post / pre) in dB
%   - S1-V1 slope: per V1 channel x S1 channel, V1 spike count in win_ms vs the S1 value of the same trial, both
%     z-scored within the animal-condition subset (so the slope = r), on the Fisher z scale. S1 value = spike count
%     in win_ms (pre-specified) or its spike-rate spectrum's band rhythm (Poisson-normalized, as V1; exploratory)
%   - inverted U: the S1 value of each pair in 3 quantile bins, mean V1 count (z within animal-condition) per bin,
%     contrast = middle - mean(outer two)
%   Choices the plan leaves open (made here, change them if they're wrong):
%     - pooling model: y ~ cond + (1|mouse) + (1|mouse:condg) + (1|mouse:unit), where the per-unit (channel / pair)
%       medians over the subsets are y. The mouse:condg term lets the condition effect differ by animal, so the
%       animal stays the unit (without it the channels would count as independent repeats); mouse:unit pairs each
%       channel's two conditions. Satterthwaite df
%     - condition permutation ("shuffle trials within animal x condition"): the condition labels are shuffled among
%       each animal's trials of the two compared conditions, matched subsets redrawn (perm_nsub per shuffle). The
%       observed value of this test is made the same way (median of the first perm_nsub subsets), so the test is exact.
%       This also is the alignment gain's null "trials shuffled across conditions before alignment"
%     - S1-V1 slope, per condition: y ~ 1 + (1|mouse), the (1|mouse) term = the animal-specific (random) slope. It is
%       always kept (dropping it would make the channel pairs, not the animals, the unit); the report says whether the
%       data support it (likelihood ratio vs no animal term)
%     - sensitivity: per simulated data set, each animal's 2n trials drawn without replacement from its own L + LW
%       trials (no effect), statistic B - A per unit, animal mean; between-animal spread of the real effect added from
%       the observed animal differences; then a known effect added and a t-test across animals (the 2-stage
%       equivalent of the pooling model). MDE = smallest effect found with power_want. An animal with fewer than 2n
%       trials is simulated at what it has and its noise scaled by sqrt(n_have / n)
%
% Inputs:
%   User-set config (Setup section): mice, region, condition groups + whisker-only condition, directories, V1 channel
%     positions, S1 shanks, windows (ms), trial-count settings, predicted effects, spectrum settings, toggles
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
%     .ShankLabels (cell, 1 x probes) - struct per probe, .(v1_label) (1 x shanks) score that ranks the V1 shanks
%   TEMPORARY: s1_shanks_file (StochRes_multi_state.mat from NNx_StochRes_StateEffects_multianimal.m) - s1_shanks (cell
%     {animals}, 1 x shanks) + mice (string), loaded in the S1 shank-pick section in place of s1_shanks_set
%   <s1_shanks_dir>\<animal>-S1shanks.mat (optional, an earlier S1 shank pick, this script's or the CondCompare one's):
%     s1_shanks_pick (double, 1 x shanks) - picked S1 ProbeMaps columns; also s1_pick_shownfrom (string, what the pick
%     was made on), s1_pick_chanlist (double, kept S1 raw channel IDs then), s1_pick_date (string)
%   INFERRED DATA CONTRACTS (not stated in the files, flagged):
%     - stimulus onset is sample stim_onset_30k (150001) of stim_spike_stimchunks
%     - channel index (dim 3) = raw channel ID (ChanIds = 1:Chans), both probes in one file
%     - S1 = ProbeMaps{2} (probe index 2, not picked by its Areas name for now)
%     - whisker-only trials come from their own recordings (-whisker-, -whisker_2- files), not interleaved with L / LW
%       (the plan's open item, read from the file names in the LFP folder)
%     - pre_ms (-2925 to 0 ms) is clear of the previous trial's response
%     - ShankLabels.(v1_label) holds one score per ProbeMaps column (shank)
%
% Outputs: saved to <save_directory>\StochRes_multi\StochRes_multi_MUA.mat (-v7.3) in the last section (results only,
%   not the spike counts or the per-animal precomputed data D), figures in <save_directory>\Figures_StochResMulti
%   (plotsave = 1). Each S1 shank pick made by eye is saved right away as <s1_shanks_dir>\<animal>-S1shanks.mat (same
%   fields as in Inputs). Workspace variables:
%   settings (struct) - every Setup value + run_date; report (string, lines x 1) - post-run summary; run_notes (string)
%   condis (cell, 1 x conditions) - group 1, group 2, whisker-only; condgrp (1 x conditions) - 1, 2 or 3 (whisker-only)
%   pairs (pairs x 2) - [group 1 condition, group 2 condition] places in condis; pairnames (cell, 1 x pairs)
%   cmp (comparisons x 2) - [condition A, condition B], difference = B - A; cmpnames (cell); cmp_primary (logical)
%   filesused (string, files x 5) - animal, condition, file, trials extracted, good trials
%   inv_before, inv_after (double, animals x conditions) - trials extracted / good trials; inv_flag (logical) - < n_floor
%   v1chan (double, animals x V1 positions) - raw channel IDs at v1_depths of the v1_rank shank; v1shank (animals x 1)
%   v1ok (logical, animals x 1) - animal has its V1 channels (and is used)
%   pmaps_s1, chanlist_s1, chrow_s1, chshank_s1 (cell {animals}) - S1 probe map, kept channels, their row / shank
%   s1_shanks (cell {animals}) - (1 x shanks) picked S1 shanks; s1_use (cell {animals}) - (channels x 1, logical)
%   s1_pickfrom (string, 1 x animals) - where each animal's S1 shanks came from: "Setup", "file" or "by eye"
%   n_min (double, animals x 1) - matched n (the animal's smallest condition; NaN = animal left out)
%   meas (struct, 1 x statistics) - .name, .family, .unit ('v1' = V1 channel, 'pair' = V1 x S1 channel), .primary,
%     .nwi (psd_nw entry), .band, .xk (S1 value), .ylab; prim (indices of the pre-specified statistics)
%   xnames (string, 1 x S1 values) - "spike count", "<band> rhythm"
%   units (double, animals x statistics) - units per animal (V1 positions, or V1 x picked S1 channel pairs, V1 fastest)
%   trinfo (cell {animals}{conditions}) - (trials x 2) file number, tr_keep value, in the stacked trial order
%   sub_idx (cell {animals}{conditions}) - (n_min x n_rep) the matched subsets (rows of the animal's stacked trials,
%     conditions in condis order)
%   val (cell {animals}{conditions}{statistics}) - (n_rep x units) every statistic on every subset
%   val_med, val_q25, val_q75 (cell {statistics}{animals}) - (conditions x units) median / 25% / 75% over the subsets
%   curve_n (cell {animals}{conditions}) - (1 x grid) n of the subsampling curve; curve (cell {statistics}{animals}
%     {conditions}) - (grid x units) mean over n_curve subsets; se_boot, plateau (cell {statistics}{animals}) -
%     (conditions x units) trial-bootstrap SE at N, plateau reached (1 / 0, NaN = curve too short)
%   sens_mde (double, pre-specified x pairs x n_sens) - MDE (statistic units; Inf = beyond the search grid);
%     sens_tau2 - between-animal variance of the effect used; sens_over (logical) - MDE > |pred_effect|; sens_nm - animals
%   res_est, res_lo, res_hi, res_p (double, statistics x comparisons) - fitlme B - A estimate, 95% CI, p (Satterthwaite)
%   res_perm_p (statistics x comparisons) - label-shuffle p (pre-specified statistics x pre-specified comparisons only)
%   res_animal (cell {statistics, comparisons}) - (animals x 1) animal mean over units of B - A
%   res_unitdiff, res_unitq (cell {statistics, comparisons}{animals}) - (1 x units) B - A of the medians, (2 x units)
%     25 / 75% of the per-subset differences
%   s1_est, s1_lo, s1_hi, s1_p, s1_shuf_p, s1_lrt_p, s1_animal_sd (double, S1 values x conditions) - pooled S1-V1
%     slope (Fisher z), CI, p, S1-shuffle p, likelihood-ratio p of the animal slope term, its SD
%   iu_bm (cell {animals}{conditions}{S1 values}) - (n_rep x 3 x units) mean V1 count z per S1 quantile bin
%   iu_est, iu_lo, iu_hi, iu_p, iu_shuf_p (double, S1 values x conditions) - pooled inverted-U contrast;
%     iu_animal_bins (cell {S1 values, conditions}) - (animals x 3) per-animal bin means (mean over units)
%   spec_f (freqs x 1) Hz; v1spec, v1spec_pre (cell {psd_nw}{animals}{conditions}) - (freqs x V1 positions) mean
%     Poisson-normalized spectrum over all the condition's trials, post / pre
%
% Dependencies: NNx_BaseAnalysis*.m (spiking files, ProbeInfo); NNx_TrialRemove_Conditional(_callable).m (tr_remove
%   mask format, conditional sets); NNx_editProbeInfo_ChLabel_StimData.m (ShankLabels.Light); uipickfiles.m; Signal
%   Processing Toolbox (dpss); Statistics Toolbox (fitlme, fitlm, corr, prctile, tcdf, chi2cdf); MATLAB R2022a+
%   (tiledlayout, XEndPoints). The rate smoothing, alignment, trial correlation and Poisson-normalized spectrum are the
%   ones in NNx_StochRes_MUA_singleanimal.m; the shank rank is the one in NNx_SummaryAnalysis_MultiMouse_allChannels.m.
%   Local functions (stat_set, align_gain, inv_u, mt_poisson, the slider) are the last lines of the script
%

%% Setup: Specify Animals, Conditions, and Analysis Info

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data? (exactly how their file names start: <animal>-<stim>-spiking_results.mat)
mice = ["20260226-p12","20260411-p9", "20260423-p12",...
    "20261127-p11_1", "20261127-p11_2", "20261129-p11_1", "20261129-p11_2", "20261130-p9", "20261201-p10"];

%which probe has the V1 MUA? (an entry of ProbeInfo.Areas for every mouse, or a probe number like "1")
region = "V1";

%what are the two groups, and which conditions go in each? (you'll pick each condition's files next, every animal at
%once). More than one condition per group (e.g. intensities): same number in both, IN MATCHING ORDER, they are paired
%by position. Conditions are never pooled
grpnames = {'L','LW'};
condis_grp{1} = {'light'}; %conditions in group 1
condis_grp{2} = {'lightwhisker'}; %conditions in group 2

%the whisker-only condition (compared with every pair's L and LW condition)? {} = none
% condis_w = {'whisker'}; %left out for now: L vs LW only
condis_w = {};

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

%%%S1 (probe 2)%%%
s1_shanks_set = {}; %S1 shanks per mice entry, to skip the pick by eye (e.g. {[2 3], [1 2], ...}; an empty entry = pick by eye)
s1_shanks_dir = 'C:\Users\rmissa\Desktop\StochRes_CondCompare_test\S1ShankPicks'; %where each animal's S1 shank pick is
    %loaded from and saved to (<animal>-S1shanks.mat, as the CondCompare script): an animal with a file skips the pick by
    %eye (delete it to pick again)
s1_plot_ms = [-500 1500]; %ms shown in the shank-pick figure (mean spike rate of the group 2 trials)

%%%Windows%%%
stim_onset_30k = 150001; %sample of stimulus onset (0 ms) in stim_spike_stimchunks, 30 kHz
fs_mua = 30000; %Hz, MUA sampling rate
win_ms = [75 3000]; %ms post stimulus: spike counts, the post-stim spectrum, the S1 values
pre_ms = [-2925 0]; %ms, pre-stim stretch of the spectral change (must be as long as win_ms: then the tapers are the same)
align_ms = [350 3000]; %ms post stimulus, window of the trial correlation and the alignment (sustained/rhythmic part)
max_lag_ms = 50; %ms, biggest alignment shift of a trial (either way)
smooth_ms = 25; %ms, total width of the Gaussian kernel for the spike-rate traces (as the single-animal script)
pad_ms = 100; %ms loaded past every window, so the smoothing has no edge inside one

%%%Trial counts%%%
n_floor = 25; %flag any animal-condition with fewer good trials than this (a flag only, nothing is left out)
n_rep = 200; %random matched-n subsets per condition
n_grid_start = 10; %subsampling curve: n = n_grid_start, + n_grid_step, ..., N
n_grid_step = 5;
n_curve = 50; %random subsets per point of the subsampling curve
n_boot = 200; %trial bootstrap resamples (standard error at N)
n_sens = [25 35 50]; %trials per condition the sensitivity is simulated at
n_sim = 200; %simulated data sets per n
power_want = 0.8; %power the minimum detectable effect is defined at
alpha_lvl = 0.05; %significance level (sensitivity, confidence intervals)
%what LW - L effect does the stochres account predict? (NaN = no prediction yet, the MDE is then reported on its own)
pred_effect.trialcorr = NaN; %Fisher z
pred_effect.aligngain = NaN; %Fisher z
pred_effect.specchange = NaN; %dB
pred_effect.slope = NaN; %Fisher z

%%%Spectra%%%
psd_nw = [4 2]; %multitaper time-halfbandwidth: 1st = the main setting, 2nd = the robustness check (2*NW - 1 tapers each)
psd_hz = [3 80]; %Hz, spectrum kept
bands = [8 15; 25 45]; %Hz, one row per band
bandnames = {'alpha','lowgamma'}; %a name per band
spec_primary = 'lowgamma'; %the band whose spectral change is pre-specified (the other is exploratory)
line_hz = [48 52]; %Hz, 50 Hz mains, left out of the band means. One row per band, e.g. [48 52; 98 102]

%%%Pooling across animals%%%
n_perm = 500; %shuffles for the condition and S1 permutation tests
perm_nsub = 10; %matched subsets per shuffle (the shuffles redraw them)

%%%Plotting details%%%
%trial inventory bars?
plot_inventory = 1;
    % 0 = no
    % 1 = yes
%minimum detectable effect against n?
plot_sens = 1;
%subsampling curves (slider over animals)?
plot_curves = 1;
%matched-n condition comparisons (slider over statistics)?
plot_results = 1;
%V1 spectra, post and pre, both NW settings (slider over animals)?
plot_spectra = 1;
%S1-V1 slope and inverted U (slider over S1 values)?
plot_s1 = 1;
%save the figures? (.fig, sliders still work)
plotsave = 0;

%%%nothing else to fill in%%%




%Now beginning the data loading section

%% Data PreProcessing: conditions, comparisons, windows and the list of statistics

mice = string(mice); %string array, easier to compare
nmice = numel(mice);
run_notes = strings(0,1); %problems for the report at the end (nothing printed mid-script)

%every condition in one list: group 1, group 2, whisker-only
if numel(condis_grp) ~= 2 || numel(condis_grp{1}) ~= numel(condis_grp{2})
    error('Conditions are paired by position (condis_grp{1}{k} with condis_grp{2}{k}): give 2 groups with the same number of conditions')
end
if numel(condis_w) > 1
    error('condis_w takes one whisker-only condition (or none)')
end
condis = [condis_grp{1} condis_grp{2} condis_w];
condgrp = [ones(1,numel(condis_grp{1})) 2*ones(1,numel(condis_grp{2})) 3*ones(1,numel(condis_w))];
ncond = numel(condis);
hasw = isempty(condis_w) == false;
npair = numel(condis_grp{1});
pairs = [(1:npair)' npair + (1:npair)']; % [pairs x 2] places in condis of the group 1 and group 2 condition
pairnames = cell(1,npair);
for k = 1:npair
    pairnames{k} = [condis{pairs(k,2)} ' vs ' condis{pairs(k,1)}];
end

%comparisons [A B] (difference = B - A): each pair's LW vs L (pre-specified), then L vs W and LW vs W (exploratory)
cmp = zeros(0,2);
cmpnames = {};
cmp_primary = false(1,0);
for k = 1:npair
    cmp(end+1,:) = pairs(k,:); %#ok<SAGROW>
    cmpnames{end+1} = pairnames{k}; %#ok<SAGROW>
    cmp_primary(end+1) = true; %#ok<SAGROW>
    if hasw
        for j = 1:2
            cmp(end+1,:) = [ncond pairs(k,j)]; %#ok<SAGROW>
            cmpnames{end+1} = [condis{pairs(k,j)} ' vs ' condis{ncond}]; %#ok<SAGROW>
            cmp_primary(end+1) = false; %#ok<SAGROW>
        end
    end
end
ncmp = size(cmp,1);

%colors: group 1 black, group 2 red, whisker-only blue; later conditions of a group a bit lighter
grpcol = [0 0 0; 0.85 0 0; 0 0.45 0.74];
condcol = zeros(ncond,3);
for con = 1:ncond
    ing = find(condgrp == condgrp(con)); %this condition's group
    shade = 0.5 * (find(ing == con) - 1) / max(numel(ing) - 1, 1);
    condcol(con,:) = grpcol(condgrp(con),:) * (1 - shade) + shade;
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
bprim = find(strcmp(bandnames, spec_primary));
if numel(bprim) ~= 1
    error('spec_primary has to be one of bandnames')
end

%the statistics: pre-specified ones first (trial correlation, alignment gain, primary band spectral change, S1-V1 slope
%on the S1 spike count), the rest exploratory
nv1 = numel(v1_depths);
xnames = ["spike count", string(bandnames) + " rhythm"]; %S1 value of each trial
nx = numel(xnames);
meas = struct('name',{},'family',{},'unit',{},'primary',{},'nwi',{},'band',{},'xk',{},'ylab',{});
meas(end+1) = struct('name',"trial correlation", 'family','trialcorr', 'unit','v1', 'primary',true, 'nwi',NaN, 'band',NaN, 'xk',NaN, 'ylab',"Fisher z");
meas(end+1) = struct('name',"alignment gain (split-half)", 'family','aligngain', 'unit','v1', 'primary',true, 'nwi',NaN, 'band',NaN, 'xk',NaN, 'ylab',"aligned - unaligned Fisher z");
for nwi = 1:2
    for b = [bprim setdiff(1:nband, bprim)]
        meas(end+1) = struct('name',"spectral change " + bandnames{b} + " (NW " + psd_nw(nwi) + ")", 'family','specchange', 'unit','v1', ...
            'primary', nwi == 1 && b == bprim, 'nwi',nwi, 'band',b, 'xk',NaN, 'ylab',"post / pre, dB"); %#ok<SAGROW>
    end
end
for k = 1:nx
    meas(end+1) = struct('name',"S1-V1 slope, S1 " + xnames(k), 'family','slope', 'unit','pair', 'primary', k == 1, ...
        'nwi',NaN, 'band',NaN, 'xk',k, 'ylab',"standardized slope (Fisher z)"); %#ok<SAGROW>
end
[~,ord] = sort([meas.primary], 'descend'); %pre-specified first (stable: keeps the order above)
meas = meas(ord);
nmeas = numel(meas);
prim = find([meas.primary]);
nprim = numel(prim);
smi = zeros(1,nx); %statistic number of the slope on each S1 value
for k = 1:nx
    smi(k) = find(strcmp({meas.family},'slope') & [meas.xk] == k);
end

%what the local functions need
P.meas = meas;
P.nv1 = nv1;
P.nb = nb_al;
P.maxlag = maxlag;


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
pmaps_s1 = cell(1,nmice); %{animals} [rows x shanks] raw channel IDs, 0 = no site
chanlist_s1 = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
chrow_s1 = cell(1,nmice); %{animals} ProbeMaps row of each kept channel
chshank_s1 = cell(1,nmice); %{animals} ProbeMaps column (shank)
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
end
clear pinfo SL


%% Data Extraction: load the good trials as 1 ms spike counts (V1 channels + every kept S1 channel)

%every HDF5 piece of a spiking file holds all trials x all channels x 2 samples, so V1 and S1 are read together in
%200 ms stretches (as the single-animal script). V1 keeps its 1 ms counts; S1 is boiled down right away to each trial's
%spike count in win_ms and its spike-rate spectrum's band rhythm (Poisson-normalized, first NW), + a mean rate for the
%shank-pick figure
v1cnt = cell(1,nmice); %{animals}{conditions} [trials x bins x V1 positions] spike counts, single
s1val = cell(1,nmice); %{animals}{conditions} [trials x kept S1 channels x S1 values] count, band rhythms
s1psth_sum = cell(1,nmice); %{animals} [shown bins x kept S1 channels] spikes summed over the group 2 trials
s1psth_n = zeros(nmice,1); %those trials
trinfo = cell(1,nmice); %{animals}{conditions} [trials x 2] file number, tr_keep value
inv_before = zeros(nmice,ncond); %trials extracted (tr_keep)
inv_after = zeros(nmice,ncond); %good trials (tr_remove + tr_conditional_use)
filesused = strings(nfiles,5); %animal, condition, file, extracted, good
for m = 1:nmice
    v1cnt{m} = cell(1,ncond);
    s1val{m} = cell(1,ncond);
    trinfo{m} = cell(1,ncond);
    s1psth_sum{m} = zeros(numel(s1pb), numel(chanlist_s1{m}));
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
    chans = [v1chan(m,:)'; chanlist_s1{m}]; %raw IDs: the V1 positions, then every kept S1 channel
    nchr = numel(chans);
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
    s1c = counts(:,:,nv1+1:end); % [trials x bins x kept S1 channels]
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
    if condgrp(con) == 2 %the shank-pick figure shows the lightwhisker trials (the ones that drive S1)
        s1psth_sum{m} = s1psth_sum{m} + reshape(sum(s1c(:,s1pb,:),1), numel(s1pb), nch_s1);
        s1psth_n(m) = s1psth_n(m) + ntr;
    end
end
clear counts s1c sdat
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);
disp('MUA: All loaded, now you have 1 ms spike counts of every good trial')




%Now beginning the trial inventory section

%% Data Analysis: 1. trial inventory

%good trials per animal x condition; < n_floor is flagged (kept). The matched n of an animal is its smallest condition
%(a condition without trials is left out of that animal's comparisons); fewer than 4 trials can't be split in halves
inv_flag = inv_after < n_floor; % [animals x conditions], includes conditions with no trials
n_min = nan(nmice,1);
for m = find(v1ok)'
    have = inv_after(m,:) > 0;
    for con = find(have == false)
        run_notes(end+1) = mice(m) + ": no " + condis{con} + " trials, left out of its comparisons"; %#ok<SAGROW>
    end
    if any(have)
        n_min(m) = min(inv_after(m,have));
    end
    if n_min(m) < 4
        run_notes(end+1) = mice(m) + ": smallest condition has " + n_min(m) + " trials (< 4, can't be split in halves), animal left out"; %#ok<SAGROW>
        n_min(m) = NaN;
    end
end


%% Data Visualization: 1. trial inventory

%bars = good trials, circles = trials extracted, dashed line = n_floor, red marks = flagged
if plot_inventory == 1
    invfig = figure();
    set(invfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(1,1,'Padding','compact');
    ax = nexttile(tl);
    hold(ax,'on')
    hb = bar(ax, 1:nmice, inv_after, 'grouped'); % [animals x conditions]
    for con = 1:ncond
        hb(con).FaceColor = condcol(con,:);
        hb(con).DisplayName = [condis{con} ' (good trials)'];
        plot(ax, hb(con).XEndPoints, inv_before(:,con), 'o', 'Color',condcol(con,:), 'MarkerFaceColor','w', 'HandleVisibility','off')
        fl = find(inv_flag(:,con));
        text(ax, hb(con).XEndPoints(fl), inv_after(fl,con)' + 1, "<" + n_floor, 'Color','r', 'HorizontalAlignment','center', 'FontSize',8)
    end
    yline(ax, n_floor, '--', 'HandleVisibility','off')
    hold(ax,'off')
    xticks(ax, 1:nmice)
    xticklabels(ax, mice)
    set(ax, 'TickLabelInterpreter','none')
    ylabel(ax, 'trials')
    rejtxt = "tr\_remove";
    if isempty(tr_conditional_use) == false
        rejtxt = rejtxt + " + conditional sets";
    end
    title(ax, {"1. Trial inventory: bars = good trials (after " + rejtxt + "), circles = trials extracted", ...
        "red = fewer than " + n_floor + " good trials (flagged, kept); matched n per animal = its smallest condition"})
    lg = legend(ax, 'Orientation','horizontal');
    lg.Layout.Tile = 'south';
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(invfig, [save_directory '\Figures_StochResMulti\MUAmulti_inventory'], 'compact')
    end
end


%% Data Visualization: pick the S1 shanks (each channel's mean spike rate, probe layout)

%one figure per animal: every kept S1 channel's mean spike rate over the group 2 (lightwhisker) trials, placed like the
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
        title(tl, char(mice(m) + " S1-Probe (probe 2), mean spike rate of " + s1psth_n(m) + " group 2 (" + grpnames{2} + ") trials"), 'Interpreter','none')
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
        s1_pick_shownfrom = mice(m) + " MUA, " + s1psth_n(m) + " " + grpnames{2} + " trials"; %what the pick was made on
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
            savefig(s1figs(m),[save_directory '\Figures_StochResMulti\MUAmulti_S1shankpick_' char(mice(m))],'compact')
        end
    end
end




%Now beginning the statistics section

%% Data PreProcessing: per-trial ingredients of the statistics (rates, lags, spectra, S1 values)

%everything a statistic needs, worked out once per animal on ALL its trials (conditions stacked in condis order), so a
%subset, a shuffle or a bootstrap only has to index into it:
%  D{m}.tc [trials x 1] condition of each stacked trial
%  D{m}.vcnt [trials x V1 positions] spike count in win_ms
%  D{m}.Rx{ch} [alignment window + 2*maxlag bins x trials] smoothed spike rate (spikes/s), room for every shift
%  D{m}.Z{ch} [trials x trials] Fisher z of every pair of trials' unshifted rate in align_ms (diagonal NaN)
%  D{m}.LAG{ch} [trials x trials] bins, the shift of trial i (row) that best matches trial j (column) as the template,
%     +/- maxlag (+d = trial i ran d ms late, its aligned version is trial(t + d)), as xcorr in the single-animal script
%  D{m}.bpost{nw}, D{m}.bpre{nw} [trials x V1 positions x bands] band mean of each trial's Poisson-normalized spectrum
%  D{m}.s1x{k} [trials x picked S1 channels] each trial's S1 value k (count, band rhythms)
disp('Stats: Getting every trial ready (rates, lags, spectra)')
tic
D = cell(1,nmice);
v1spec = cell(1,2); %{NW}{animals}{conditions} [freqs x V1 positions] mean post-stim spectrum (1 = random firing)
v1spec_pre = cell(1,2); %{NW}{animals}{conditions} the same, pre-stim
for nwi = 1:2
    v1spec{nwi} = cell(1,nmice);
    v1spec_pre{nwi} = cell(1,nmice);
end
ns1 = zeros(nmice,1); %picked S1 channels per animal
units = zeros(nmice,nmeas); %units per animal and statistic
lagv = -maxlag:maxlag; %bins, the shifts looked at
nfft_al = 2^nextpow2(2*nb_al); %room for the cross-correlation without wrap-around
lagrows = mod(lagv, nfft_al) + 1; %where each shift sits in the circular cross-correlation
for m = find(isnan(n_min) == false)'
    %stack the conditions
    cnt = cat(1, v1cnt{m}{:}); % [all trials x bins x V1 positions]
    s1all = cat(1, s1val{m}{:}); % [all trials x kept S1 channels x S1 values]
    tc = zeros(0,1);
    for con = 1:ncond
        tc = [tc; con*ones(size(v1cnt{m}{con},1),1)]; %#ok<AGROW>
    end
    ntr = numel(tc);
    D{m}.tc = tc;
    D{m}.vcnt = double(reshape(sum(cnt(:,postb,:),2), ntr, nv1)); %spike count in win_ms
    ns1(m) = sum(s1_use{m});
    D{m}.s1x = cell(1,nx);
    for k = 1:nx
        D{m}.s1x{k} = double(s1all(:, s1_use{m}, k));
    end

    D{m}.Rx = cell(1,nv1);
    D{m}.Z = cell(1,nv1);
    D{m}.LAG = cell(1,nv1);
    for nwi = 1:2
        D{m}.bpost{nwi} = nan(ntr, nv1, nband);
        D{m}.bpre{nwi} = nan(ntr, nv1, nband);
        v1spec{nwi}{m} = cell(1,ncond);
        v1spec_pre{nwi}{m} = cell(1,ncond);
    end
    for ch = 1:nv1
        %smoothed rate (Gaussian over the counts, as the single-animal script), alignment window + room for the shifts
        rate = smoothdata(double(cnt(:,:,ch)), 2, 'gaussian', smooth_ms) * 1000; % [trials x bins] spikes/s
        D{m}.Rx{ch} = rate(:, albx)'; % [window + 2*maxlag bins x trials]

        %trial correlation of every pair of trials, unshifted (Fisher z, so atanh stays finite at 0.9999)
        W = D{m}.Rx{ch}(maxlag + (1:nb_al), :); % [window bins x trials]
        C = corr(W);
        C = min(max(C, -0.9999), 0.9999);
        Z = atanh(C);
        Z(1:ntr+1:end) = NaN; %a trial with itself
        D{m}.Z{ch} = Z;

        %best shift of every trial against every trial as the template: cross-correlation, all trials at once per template
        Wc = W - mean(W,1);
        F = fft(Wc, nfft_al); % [nfft x trials]
        LAG = zeros(ntr);
        for j = 1:ntr
            xc = real(ifft(F .* conj(F(:,j)))); % [nfft x trials] sum over t of trial(t + d) * template(t)
            [~,ip] = max(xc(lagrows,:), [], 1);
            LAG(:,j) = lagv(ip)';
        end
        flat = all(Wc == 0, 1); %a trial without spikes can't be aligned (or be a template): no shift
        LAG(flat,:) = 0;
        LAG(:,flat) = 0;
        D{m}.LAG{ch} = LAG;

        %Poisson-normalized spectra, post and pre, both NW settings: per trial band means + condition means for the figure
        for nwi = 1:2
            Rpost = mt_poisson(double(cnt(:,postb,ch))', tapers{nwi}, nfft, fkeep, 1000); % [freqs x trials]
            Rpre = mt_poisson(double(cnt(:,preb,ch))', tapers{nwi}, nfft, fkeep, 1000);
            for b = 1:nband
                D{m}.bpost{nwi}(:,ch,b) = mean(Rpost(fband{b},:),1)';
                D{m}.bpre{nwi}(:,ch,b) = mean(Rpre(fband{b},:),1)';
            end
            for con = 1:ncond
                if ch == 1
                    v1spec{nwi}{m}{con} = nan(numel(spec_f), nv1);
                    v1spec_pre{nwi}{m}{con} = nan(numel(spec_f), nv1);
                end
                v1spec{nwi}{m}{con}(:,ch) = mean(Rpost(:, tc == con), 2, 'omitnan');
                v1spec_pre{nwi}{m}{con}(:,ch) = mean(Rpre(:, tc == con), 2, 'omitnan');
            end
        end
    end

    %units per statistic: the V1 positions, or every V1 position x picked S1 channel (V1 runs fastest)
    for mi = 1:nmeas
        if strcmp(meas(mi).unit, 'pair')
            units(m,mi) = nv1 * ns1(m);
        else
            units(m,mi) = nv1;
        end
    end
    if ns1(m) == 0
        run_notes(end+1) = mice(m) + ": no S1 channels picked, no S1-V1 statistics"; %#ok<SAGROW>
    end
end
clear cnt s1all rate W C Z Wc F xc LAG Rpost Rpre
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);


%% Data Analysis: 3. matched-n subsets and every statistic on them

%per animal, n_rep random subsets of n_min trials from EVERY condition (drawn once, stored in sub_idx). Every statistic,
%the aligned and the unaligned version of the alignment gain (same halves too) and the inverted-U bins use these same
%subsets, so all differences are paired. Then the median and the spread (25-75%) over the subsets per unit
disp('Stats: Matched-n subsets')
tic
rng('default') %the same subsets every run
sub_idx = cell(1,nmice);
val = cell(1,nmice);
iu_bm = cell(1,nmice);
for m = find(isnan(n_min) == false)'
    disp(['Stats: ' char(mice(m)) ', ' num2str(n_rep) ' subsets of ' num2str(n_min(m)) ' trials per condition'])
    sub_idx{m} = cell(1,ncond);
    val{m} = cell(1,ncond);
    iu_bm{m} = cell(1,ncond);
    for con = 1:ncond
        idxc = find(D{m}.tc == con); %this condition's trials
        if isempty(idxc)
            continue
        end
        sub_idx{m}{con} = zeros(n_min(m), n_rep);
        for r = 1:n_rep
            sub_idx{m}{con}(:,r) = idxc(randperm(numel(idxc), n_min(m)));
        end

        %every statistic on every subset
        val{m}{con} = cell(1,nmeas);
        for mi = 1:nmeas
            val{m}{con}{mi} = nan(n_rep, units(m,mi));
        end
        iu_bm{m}{con} = cell(1,nx);
        for k = 1:nx
            iu_bm{m}{con}{k} = nan(n_rep, 3, nv1*ns1(m));
        end
        for r = 1:n_rep
            S = sub_idx{m}{con}(:,r);
            v = stat_set(D{m}, S, P, 1:nmeas);
            for mi = 1:nmeas
                val{m}{con}{mi}(r,:) = v{mi};
            end
            for k = 1:nx
                iu_bm{m}{con}{k}(r,:,:) = reshape(inv_u(D{m}.vcnt(S,:), D{m}.s1x{k}(S,:)), 1, 3, []); %inverted-U bins (exploratory)
            end
        end
    end
end

%median and spread over the subsets
val_med = cell(1,nmeas); %{statistics}{animals} [conditions x units]
val_q25 = cell(1,nmeas);
val_q75 = cell(1,nmeas);
for mi = 1:nmeas
    val_med{mi} = cell(1,nmice);
    val_q25{mi} = cell(1,nmice);
    val_q75{mi} = cell(1,nmice);
    for m = find(isnan(n_min) == false)'
        val_med{mi}{m} = nan(ncond, units(m,mi));
        val_q25{mi}{m} = nan(ncond, units(m,mi));
        val_q75{mi}{m} = nan(ncond, units(m,mi));
        for con = 1:ncond
            if isempty(val{m}{con})
                continue
            end
            val_med{mi}{m}(con,:) = median(val{m}{con}{mi}, 1, 'omitnan');
            q = prctile(val{m}{con}{mi}, [25 75], 1);
            val_q25{mi}{m}(con,:) = q(1,:);
            val_q75{mi}{m}(con,:) = q(2,:);
        end
    end
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);


%TESTING: every section below is commented out (its own %{ %} block under its header) until we add it back, one at a
%time (except the V1 spectra figure, already back). To add a section back, delete the %{ line under its header and
%the %} line just above the next header

%% Data Analysis: 4. estimate stability (subsampling curves + trial bootstrap)
%{

%each statistic against n (n_grid_start, + n_grid_step, ..., N = all the condition's trials), averaged over n_curve
%random subsets per n. Its standard error at N from a trial bootstrap (resample the trials with replacement; a trial
%is never paired with its own copy). Plateau = going from N - 10 to N trials moves the statistic less than that SE.
%No plateau = the estimate still depends on n, which is why the comparisons are at matched n
disp('Stats: Subsampling curves and trial bootstrap')
tic
rng('default')
curve_n = cell(1,nmice); %{animals}{conditions} [1 x grid] n
curve = cell(1,nmeas); %{statistics}{animals}{conditions} [grid x units]
se_boot = cell(1,nmeas); %{statistics}{animals} [conditions x units]
plateau = cell(1,nmeas); %{statistics}{animals} [conditions x units] 1 = yes, 0 = no, NaN = curve too short
for mi = 1:nmeas
    curve{mi} = cell(1,nmice);
    se_boot{mi} = cell(1,nmice);
    plateau{mi} = cell(1,nmice);
end
for m = find(isnan(n_min) == false)'
    disp(['Stats: ' char(mice(m)) ' subsampling curves'])
    curve_n{m} = cell(1,ncond);
    for mi = 1:nmeas
        curve{mi}{m} = cell(1,ncond);
        se_boot{mi}{m} = nan(ncond, units(m,mi));
        plateau{mi}{m} = nan(ncond, units(m,mi));
    end
    for con = 1:ncond
        idxc = find(D{m}.tc == con);
        N = numel(idxc);
        if N < 4
            continue
        end
        ng = unique([n_grid_start:n_grid_step:N, N]);
        ng = ng(ng >= 4);
        curve_n{m}{con} = ng;

        %the curve: mean over n_curve random subsets at each n
        for mi = 1:nmeas
            curve{mi}{m}{con} = nan(numel(ng), units(m,mi));
        end
        for gi = 1:numel(ng)
            tmp = cell(1,nmeas);
            for mi = 1:nmeas
                tmp{mi} = nan(n_curve, units(m,mi));
            end
            for r = 1:n_curve
                v = stat_set(D{m}, idxc(randperm(N, ng(gi))), P, 1:nmeas);
                for mi = 1:nmeas
                    tmp{mi}(r,:) = v{mi};
                end
            end
            for mi = 1:nmeas
                curve{mi}{m}{con}(gi,:) = mean(tmp{mi}, 1, 'omitnan');
            end
        end

        %trial bootstrap at N: its SD over the resamples = the standard error
        tmp = cell(1,nmeas);
        for mi = 1:nmeas
            tmp{mi} = nan(n_boot, units(m,mi));
        end
        for r = 1:n_boot
            v = stat_set(D{m}, idxc(randi(N, N, 1)), P, 1:nmeas);
            for mi = 1:nmeas
                tmp{mi}(r,:) = v{mi};
            end
        end

        %plateau: the last 10 trials of the curve vs that SE
        gback = find(ng <= N - 10, 1, 'last'); %grid point about 10 trials before N
        for mi = 1:nmeas
            se_boot{mi}{m}(con,:) = std(tmp{mi}, 0, 1, 'omitnan');
            if isempty(gback) == false
                cv = curve{mi}{m}{con};
                plateau{mi}{m}(con,:) = abs(cv(end,:) - cv(gback,:)) < se_boot{mi}{m}(con,:);
                plateau{mi}{m}(con, isnan(cv(end,:)) | isnan(cv(gback,:))) = NaN;
            end
        end
    end
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);


%}

%% Data Analysis: 2. sensitivity (minimum detectable LW - L effect at n = n_sens)
%{

%before the real test, for the pre-specified statistics and every pair's LW vs L: what effect could this many animals
%at n trials per condition find? Simulated from each animal's own trials (so the variance is the observed one):
%  1) no effect: 2n trials drawn without replacement from the animal's L + LW trials, split in two, statistic B - A per
%     unit, animal mean (an animal with fewer than 2n trials: drawn at what it has, scaled by sqrt(n_have / n))
%  2) the real effect also differs between animals: that spread (tau^2) = the variance of the observed animal
%     differences minus the part trial sampling explains at the animal's matched n, added to every simulated animal
%  3) a known effect added, t-test of the animal values against 0; MDE = smallest effect found in power_want of the sims
%MDE above |pred_effect| = the test can't see the predicted effect at that n (said in the report, before the results)
disp('Stats: Sensitivity simulations')
tic
rng('default')
nsn = numel(n_sens);
sens_mde = nan(nprim, npair, nsn); %statistic units; Inf = not reached within the search range
sens_tau2 = nan(nprim, npair, nsn);
sens_over = false(nprim, npair, nsn);
sens_nm = zeros(1,npair); %animals simulated
for k = 1:npair
    A = pairs(k,1);
    B = pairs(k,2);
    okm = [];
    for m = find(isnan(n_min) == false)'
        if isempty(val{m}{A}) == false && isempty(val{m}{B}) == false
            okm(end+1) = m; %#ok<SAGROW>
        end
    end
    nm = numel(okm);
    sens_nm(k) = nm;
    if nm < 2
        run_notes(end+1) = string(pairnames{k}) + ": fewer than 2 animals with both conditions, no sensitivity"; %#ok<SAGROW>
        continue
    end

    %observed animal differences (only their spread across animals is used)
    dobs = nan(nm, nprim);
    for j = 1:nm
        for q = 1:nprim
            dobs(j,q) = mean(val_med{prim(q)}{okm(j)}(B,:) - val_med{prim(q)}{okm(j)}(A,:), 'omitnan');
        end
    end

    for ni = 1:nsn
        n = n_sens(ni);
        disp(['Stats: sensitivity ' pairnames{k} ', n = ' num2str(n)])

        %no-effect data sets: per animal B - A of the statistics (animal mean over units)
        dsim = nan(n_sim, nm, nprim);
        for j = 1:nm
            m = okm(j);
            pool = find(D{m}.tc == A | D{m}.tc == B); %the animal's L + LW trials
            nf = min(n, floor(numel(pool)/2));
            if nf < n
                run_notes(end+1) = mice(m) + ", " + pairnames{k} + ": only " + numel(pool) + " L + LW trials, sensitivity at n = " + n + " simulated at " + nf + " and scaled"; %#ok<SAGROW>
            end
            for s = 1:n_sim
                pick = pool(randperm(numel(pool), 2*nf));
                vA = stat_set(D{m}, pick(1:nf), P, prim);
                vB = stat_set(D{m}, pick(nf+1:end), P, prim);
                for q = 1:nprim
                    dsim(s,j,q) = mean(vB{prim(q)} - vA{prim(q)}, 'omitnan') * sqrt(nf/n);
                end
            end
        end

        %power at each effect size: the same noise for every size, so the curve is smooth
        for q = 1:nprim
            noise = dsim(:,:,q) - mean(dsim(:,:,q), 1, 'omitnan'); % [sims x animals] centered: no effect
            vn = var(dsim(:,:,q), 0, 1, 'omitnan'); % [1 x animals] trial-sampling variance at n
            tau2 = max(0, var(dobs(:,q), 'omitnan') - mean(vn .* n ./ n_min(okm)', 'omitnan'));
            het = sqrt(tau2) * randn(n_sim, nm); %between-animal spread of the effect
            dgrid = linspace(0, 10*sqrt(mean(vn, 'omitnan') + tau2), 401); %effect sizes tried
            sens_mde(q,k,ni) = Inf;
            for g = 2:numel(dgrid)
                d = dgrid(g) + noise + het; % [sims x animals]
                t = mean(d,2) ./ (std(d,0,2) / sqrt(nm));
                pv = 2*tcdf(-abs(t), nm - 1);
                if mean(pv < alpha_lvl) >= power_want
                    sens_mde(q,k,ni) = dgrid(g);
                    break
                end
            end
            sens_tau2(q,k,ni) = tau2;
            pe = pred_effect.(meas(prim(q)).family);
            sens_over(q,k,ni) = isnan(pe) == false && sens_mde(q,k,ni) > abs(pe);
        end
    end
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);


%}

%% Data Visualization: 2. sensitivity
%{

%MDE against n, one panel per pre-specified statistic, a line per pair, the predicted effect dashed
if plot_sens == 1
    sensfig = figure();
    set(sensfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(1, nprim, 'TileSpacing','compact', 'Padding','compact');
    for q = 1:nprim
        ax = nexttile(tl);
        hold(ax,'on')
        for k = 1:npair
            plot(ax, n_sens, squeeze(sens_mde(q,k,:)), '-o', 'Color',condcol(pairs(k,2),:), 'LineWidth',1.2, ...
                'DisplayName', pairnames{k} + " (" + sens_nm(k) + " animals)")
        end
        pe = pred_effect.(meas(prim(q)).family);
        if isnan(pe) == false
            yline(ax, abs(pe), '--', 'predicted', 'HandleVisibility','off')
        end
        hold(ax,'off')
        xticks(ax, n_sens)
        xlabel(ax, 'trials per condition (n)')
        ylabel(ax, "smallest detectable LW - L, " + meas(prim(q)).ylab)
        title(ax, meas(prim(q)).name, 'Interpreter','none')
    end
    lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
    lg.Layout.Tile = 'south';
    title(tl, "2. Sensitivity (pre-specified statistics): minimum detectable effect at " + round(power_want*100) + "% power, alpha " + alpha_lvl + ...
        ", simulated from each animal's own trials (" + n_sim + " sims, t-test across animals)")
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(sensfig, [save_directory '\Figures_StochResMulti\MUAmulti_sensitivity'], 'compact')
    end
end


%}

%% Data Analysis: 7. condition effects across animals (fitlme + within-animal label shuffles)
%{

%per statistic and comparison (B vs A): each unit's median over the subsets, both conditions, every animal with both;
%y ~ cond + (1|mouse) + (1|mouse:condg) + (1|mouse:unit) (see the header for why the extra terms), cond = 0 (A) / 1 (B),
%so the cond estimate = B - A, with its 95% CI and p (Satterthwaite df)
disp('Stats: Condition effects (fitlme)')
tic
res_est = nan(nmeas,ncmp);
res_lo = nan(nmeas,ncmp);
res_hi = nan(nmeas,ncmp);
res_p = nan(nmeas,ncmp);
res_nm = zeros(nmeas,ncmp); %animals in the model
res_animal = cell(nmeas,ncmp); %(animals x 1) animal mean of B - A
res_unitdiff = cell(nmeas,ncmp); %{animals} (1 x units) B - A of the medians
res_unitq = cell(nmeas,ncmp); %{animals} (2 x units) 25 / 75% of the per-subset differences
for mi = 1:nmeas
    for i = 1:ncmp
        A = cmp(i,1);
        B = cmp(i,2);
        res_animal{mi,i} = nan(nmice,1);
        res_unitdiff{mi,i} = cell(1,nmice);
        res_unitq{mi,i} = cell(1,nmice);

        %the long table: one row per animal x unit x condition
        y = [];
        cond = [];
        mouse = [];
        unit = [];
        for m = find(isnan(n_min) == false)'
            if isempty(val{m}{A}) || isempty(val{m}{B}) || units(m,mi) == 0
                continue
            end
            ya = val_med{mi}{m}(A,:);
            yb = val_med{mi}{m}(B,:);
            res_unitdiff{mi,i}{m} = yb - ya;
            res_unitq{mi,i}{m} = prctile(val{m}{B}{mi} - val{m}{A}{mi}, [25 75], 1); %spread of the per-subset differences
            res_animal{mi,i}(m) = mean(yb - ya, 'omitnan');
            nu = numel(ya);
            y = [y; ya(:); yb(:)]; %#ok<AGROW>
            cond = [cond; zeros(nu,1); ones(nu,1)]; %#ok<AGROW>
            mouse = [mouse; m*ones(2*nu,1)]; %#ok<AGROW>
            unit = [unit; (1:nu)'; (1:nu)']; %#ok<AGROW>
        end
        ok = isnan(y) == false;
        res_nm(mi,i) = numel(unique(mouse(ok)));
        if res_nm(mi,i) < 2
            continue
        end
        tbl = table(y(ok), cond(ok), categorical(cond(ok)), categorical(mouse(ok)), categorical(unit(ok)), ...
            'VariableNames', {'y','cond','condg','mouse','unit'});
        lme = fitlme(tbl, 'y ~ cond + (1|mouse) + (1|mouse:condg) + (1|mouse:unit)');
        [~,~,fe] = fixedEffects(lme, 'DFMethod','satterthwaite', 'Alpha',alpha_lvl);
        res_est(mi,i) = fe.Estimate(2); %the cond row
        res_lo(mi,i) = fe.Lower(2);
        res_hi(mi,i) = fe.Upper(2);
        res_p(mi,i) = fe.pValue(2);
    end
end

%label shuffles, pre-specified statistics x each pair's LW vs L: per shuffle the condition labels are shuffled among
%each animal's trials of the two conditions (group sizes kept), perm_nsub matched subsets redrawn from the shuffled
%groups, statistic = mean over animals of the animal mean over units of (median B - median A). The observed value the
%same way from the first perm_nsub stored subsets. For the alignment gain this is the null "trials shuffled across
%conditions before alignment"
res_perm_p = nan(nmeas,ncmp);
perm_obs = nan(nmeas,ncmp);
rng('default')
for i = find(cmp_primary)
    A = cmp(i,1);
    B = cmp(i,2);
    okm = [];
    for m = find(isnan(n_min) == false)'
        if isempty(val{m}{A}) == false && isempty(val{m}{B}) == false
            okm(end+1) = m; %#ok<SAGROW>
        end
    end
    if numel(okm) < 2
        continue
    end
    disp(['Stats: ' num2str(n_perm) ' label shuffles for ' cmpnames{i} ' (takes a few minutes)'])

    %observed
    ob = nan(numel(okm), nprim);
    for j = 1:numel(okm)
        m = okm(j);
        for q = 1:nprim
            ob(j,q) = mean(median(val{m}{B}{prim(q)}(1:perm_nsub,:),1,'omitnan') - median(val{m}{A}{prim(q)}(1:perm_nsub,:),1,'omitnan'), 'omitnan');
        end
    end
    perm_obs(prim,i) = mean(ob, 1, 'omitnan')';

    %shuffles
    nul = nan(n_perm, nprim);
    for p = 1:n_perm
        an = nan(numel(okm), nprim);
        for j = 1:numel(okm)
            m = okm(j);
            ia = find(D{m}.tc == A);
            pool = [ia; find(D{m}.tc == B)];
            pool = pool(randperm(numel(pool))); %shuffled labels: the first numel(ia) are "A" now
            sa = pool(1:numel(ia));
            sb = pool(numel(ia)+1:end);
            tA = cell(1,nprim);
            tB = cell(1,nprim);
            for q = 1:nprim
                tA{q} = nan(perm_nsub, units(m,prim(q)));
                tB{q} = nan(perm_nsub, units(m,prim(q)));
            end
            for r = 1:perm_nsub
                vA = stat_set(D{m}, sa(randperm(numel(sa), n_min(m))), P, prim);
                vB = stat_set(D{m}, sb(randperm(numel(sb), n_min(m))), P, prim);
                for q = 1:nprim
                    tA{q}(r,:) = vA{prim(q)};
                    tB{q}(r,:) = vB{prim(q)};
                end
            end
            for q = 1:nprim
                an(j,q) = mean(median(tB{q},1,'omitnan') - median(tA{q},1,'omitnan'), 'omitnan');
            end
        end
        nul(p,:) = mean(an, 1, 'omitnan');
    end
    res_perm_p(prim,i) = ((sum(abs(nul) >= abs(perm_obs(prim,i))', 1) + 1) / (n_perm + 1))'; %two-sided
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);


%}

%% Data Analysis: 7. S1-V1 slope and inverted U per condition (fitlme + S1 shuffles)
%{

%S1-V1 slope (each condition on its own): every pair's median slope (Fisher z) over the subsets, y ~ 1 + (1|mouse): the
%intercept = the pooled slope, (1|mouse) = each animal's own slope (random slope by animal). The likelihood ratio vs no
%animal term says whether the data support it (kept either way, so the animal stays the unit).
%Inverted U (exploratory): per pair the 3 bin means (median over the subsets), contrast = middle - mean(outer two),
%y ~ 1 + (1|mouse).
%Null for both: the S1 values shuffled across the trials of the animal-condition (once per shuffle), which breaks the
%trial pairing; statistic = mean over animals of the animal mean over pairs, first perm_nsub subsets
disp('Stats: S1-V1 slope and inverted U')
tic
s1_est = nan(nx,ncond);
s1_lo = nan(nx,ncond);
s1_hi = nan(nx,ncond);
s1_p = nan(nx,ncond);
s1_lrt_p = nan(nx,ncond);
s1_animal_sd = nan(nx,ncond);
s1_shuf_p = nan(nx,ncond);
s1_animal = cell(nx,ncond); %(animals x 1) animal mean slope
iu_est = nan(nx,ncond);
iu_lo = nan(nx,ncond);
iu_hi = nan(nx,ncond);
iu_p = nan(nx,ncond);
iu_shuf_p = nan(nx,ncond);
iu_animal_bins = cell(nx,ncond); %(animals x 3) animal mean of each bin
iu_unit = cell(nx,ncond); %{animals} (1 x pairs) contrast of each pair
rng('default')
for k = 1:nx
    mi = smi(k);
    for con = 1:ncond
        s1_animal{k,con} = nan(nmice,1);
        iu_animal_bins{k,con} = nan(nmice,3);
        iu_unit{k,con} = cell(1,nmice);
        okm = [];
        y1 = [];
        y2 = [];
        mouse = [];
        for m = find(isnan(n_min) == false)'
            if isempty(val{m}{con}) || ns1(m) == 0
                continue
            end
            okm(end+1) = m; %#ok<SAGROW>
            sl = val_med{mi}{m}(con,:); % [1 x pairs]
            bm = reshape(median(iu_bm{m}{con}{k}, 1, 'omitnan'), 3, []); % [bins x pairs]
            ct = bm(2,:) - (bm(1,:) + bm(3,:))/2; %inverted-U contrast
            s1_animal{k,con}(m) = mean(sl, 'omitnan');
            iu_animal_bins{k,con}(m,:) = mean(bm, 2, 'omitnan')';
            iu_unit{k,con}{m} = ct;
            y1 = [y1; sl(:)]; %#ok<AGROW>
            y2 = [y2; ct(:)]; %#ok<AGROW>
            mouse = [mouse; m*ones(numel(sl),1)]; %#ok<AGROW>
        end
        if numel(okm) < 2
            continue
        end

        %pooled slope with the animal-specific slope term, and whether the data support that term
        ok = isnan(y1) == false;
        tbl = table(y1(ok), categorical(mouse(ok)), 'VariableNames', {'y','mouse'});
        lme = fitlme(tbl, 'y ~ 1 + (1|mouse)');
        [~,~,fe] = fixedEffects(lme, 'DFMethod','satterthwaite', 'Alpha',alpha_lvl);
        s1_est(k,con) = fe.Estimate(1);
        s1_lo(k,con) = fe.Lower(1);
        s1_hi(k,con) = fe.Upper(1);
        s1_p(k,con) = fe.pValue(1);
        psi = covarianceParameters(lme); %{grouping} the animal term's variance
        s1_animal_sd(k,con) = sqrt(psi{1});
        lmeML = fitlme(tbl, 'y ~ 1 + (1|mouse)', 'FitMethod','ML');
        lm0 = fitlm(tbl, 'y ~ 1'); %no animal term (its log likelihood is the ML one)
        lr = 2*(lmeML.LogLikelihood - lm0.LogLikelihood);
        if lr > 0
            s1_lrt_p(k,con) = 0.5 * (1 - chi2cdf(lr, 1)); %variance on its boundary: half a chi-square
        else
            s1_lrt_p(k,con) = 1;
        end

        %pooled inverted-U contrast
        ok = isnan(y2) == false;
        tbl = table(y2(ok), categorical(mouse(ok)), 'VariableNames', {'y','mouse'});
        lme = fitlme(tbl, 'y ~ 1 + (1|mouse)');
        [~,~,fe] = fixedEffects(lme, 'DFMethod','satterthwaite', 'Alpha',alpha_lvl);
        iu_est(k,con) = fe.Estimate(1);
        iu_lo(k,con) = fe.Lower(1);
        iu_hi(k,con) = fe.Upper(1);
        iu_p(k,con) = fe.pValue(1);

        %S1 shuffles: observed (first perm_nsub subsets, unshuffled), then the shuffles
        ob = nan(numel(okm),2);
        nul = nan(n_perm,2);
        for j = 1:numel(okm)
            m = okm(j);
            bm = reshape(median(iu_bm{m}{con}{k}(1:perm_nsub,:,:), 1, 'omitnan'), 3, []);
            ob(j,:) = [mean(median(val{m}{con}{mi}(1:perm_nsub,:), 1, 'omitnan'), 'omitnan'), ...
                mean(bm(2,:) - (bm(1,:) + bm(3,:))/2, 'omitnan')];
        end
        for p = 1:n_perm
            an = nan(numel(okm),2);
            for j = 1:numel(okm)
                m = okm(j);
                %one shuffle per animal: every trial of the condition gets another trial's S1 values, then the same
                %subsets as the observed value (a new shuffle per subset would make the null too narrow)
                idxc = find(D{m}.tc == con);
                xs = D{m}.s1x{k};
                xs(idxc,:) = D{m}.s1x{k}(idxc(randperm(numel(idxc))),:); % [trials x S1 ch] S1 values of other trials
                tsl = nan(perm_nsub, nv1*ns1(m));
                tbm = nan(perm_nsub, 3, nv1*ns1(m));
                for r = 1:perm_nsub
                    S = sub_idx{m}{con}(:,r);
                    rr = corr(D{m}.vcnt(S,:), xs(S,:), 'rows','pairwise');
                    tsl(r,:) = reshape(atanh(min(max(rr, -0.9999), 0.9999)), 1, []);
                    tbm(r,:,:) = reshape(inv_u(D{m}.vcnt(S,:), xs(S,:)), 1, 3, []);
                end
                bm = reshape(median(tbm, 1, 'omitnan'), 3, []);
                an(j,:) = [mean(median(tsl, 1, 'omitnan'), 'omitnan'), mean(bm(2,:) - (bm(1,:) + bm(3,:))/2, 'omitnan')];
            end
            nul(p,:) = mean(an, 1, 'omitnan');
        end
        obm = mean(ob, 1, 'omitnan');
        s1_shuf_p(k,con) = (sum(abs(nul(:,1)) >= abs(obm(1))) + 1) / (n_perm + 1);
        iu_shuf_p(k,con) = (sum(abs(nul(:,2)) >= abs(obm(2))) + 1) / (n_perm + 1);
    end
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);




%Now beginning the plotting section

%}

%% Data Visualization: 4. subsampling curves (slider over animals)
%{

%per animal: a row per pre-specified statistic, a column per V1 position (slopes: median over the S1 channels of that
%V1 channel), each condition's curve with its bootstrap SE at N; the title counts the units that plateaued
if plot_curves == 1
    curvefig = figure();
    set(curvefig, 'Position', get(0, 'Screensize'));
    pm = find(isnan(n_min) == false)';
    for j = 1:numel(pm)
        m = pm(j);
        pan = uipanel(curvefig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',j, 'Visible', j == 1);
        tl = tiledlayout(pan, nprim, nv1, 'TileSpacing','compact', 'Padding','compact');
        for q = 1:nprim
            mi = prim(q);
            for ch = 1:nv1
                ax = nexttile(tl);
                hold(ax,'on')
                pltxt = strings(1,0);
                for con = 1:ncond
                    if isempty(curve_n{m}{con})
                        continue
                    end
                    cv = curve{mi}{m}{con};
                    se = se_boot{mi}{m}(con,:);
                    pl = plateau{mi}{m}(con,:);
                    if strcmp(meas(mi).unit, 'pair') %median over the S1 channels of this V1 channel
                        cv = median(reshape(cv, size(cv,1), nv1, []), 3, 'omitnan');
                        se = median(reshape(se, nv1, []), 2, 'omitnan')';
                        pl = reshape(pl, nv1, []);
                        pl = pl(ch,:);
                    else
                        pl = pl(ch);
                    end
                    plot(ax, curve_n{m}{con}, cv(:,ch), '-o', 'Color',condcol(con,:), 'MarkerSize',3, 'DisplayName',condis{con})
                    errorbar(ax, curve_n{m}{con}(end), cv(end,ch), se(ch), 'Color',condcol(con,:), 'LineWidth',1.5, 'HandleVisibility','off')
                    pltxt(end+1) = string(condis{con}) + " " + sum(pl == 1) + "/" + sum(isnan(pl) == false); %#ok<SAGROW>
                end
                hold(ax,'off')
                set(ax, 'FontSize',7)
                title(ax, {meas(mi).name + ", V1 depth " + v1_depths(ch) + " (ch" + v1chan(m,ch) + ")", "plateau: " + strjoin(pltxt, ", ")}, ...
                    'FontSize',7, 'Interpreter','none')
                if q == nprim
                    xlabel(ax, 'trials (n)')
                end
                if ch == 1
                    ylabel(ax, meas(mi).ylab)
                end
            end
        end
        lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
        lg.Layout.Tile = 'south';
        title(tl, "4. " + mice(m) + ": statistic against n (mean of " + n_curve + " subsets per n), bar at N = trial bootstrap SE; plateau = last 10 trials move it < SE (units plateaued / units)", 'Interpreter','none')
    end
    add_panelslider(curvefig, numel(pm), 'animal')
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(curvefig, [save_directory '\Figures_StochResMulti\MUAmulti_subsampling'], 'compact')
    end
end


%}

%% Data Visualization: 3 + 7. matched-n condition comparisons (slider over statistics)
%{

%one panel per statistic, a tile per comparison, showing the tested value itself (B - A): every unit's difference of
%the medians (dots, animal colors; whiskers = 25-75% of the per-subset differences), the animal mean (black line), and
%the pooled fitlme estimate with its 95% CI. Title: fitlme p, and the label-shuffle p where it was run
if plot_results == 1
    resfig = figure();
    set(resfig, 'Position', get(0, 'Screensize'));
    animcol = lines(nmice);
    ncol = min(ncmp, 3);
    nrow = ceil(ncmp/ncol);
    for mi = 1:nmeas
        pan = uipanel(resfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',mi, 'Visible', mi == 1);
        tl = tiledlayout(pan, nrow, ncol, 'TileSpacing','compact', 'Padding','compact');
        for i = 1:ncmp
            ax = nexttile(tl);
            hold(ax,'on')
            xl = strings(1,0);
            xi = 0;
            for m = 1:nmice
                ud = res_unitdiff{mi,i}{m};
                if isempty(ud)
                    continue
                end
                xi = xi + 1;
                nu = numel(ud);
                xs = xi + linspace(-0.25, 0.25, nu) * (nu > 1); %units spread around the animal's place
                uq = res_unitq{mi,i}{m};
                plot(ax, [xs; xs], uq, '-', 'Color',[animcol(m,:) 0.35]) %spread over the subsets
                plot(ax, xs, ud, 'o', 'MarkerSize',3, 'Color',animcol(m,:), 'MarkerFaceColor',animcol(m,:))
                plot(ax, xi + [-0.3 0.3], res_animal{mi,i}(m)*[1 1], 'k-', 'LineWidth',1.5)
                xl(xi) = mice(m) + " (n=" + n_min(m) + ")";
            end
            if isnan(res_est(mi,i)) == false
                errorbar(ax, xi + 1, res_est(mi,i), res_est(mi,i) - res_lo(mi,i), res_hi(mi,i) - res_est(mi,i), 's', ...
                    'Color','k', 'MarkerFaceColor','k', 'LineWidth',1.5)
            end
            xl(xi+1) = "pooled (95% CI)";
            yline(ax, 0, ':')
            hold(ax,'off')
            xlim(ax, [0.4 xi + 1.6])
            xticks(ax, 1:xi+1)
            xticklabels(ax, xl)
            set(ax, 'TickLabelInterpreter','none', 'FontSize',7)
            ylabel(ax, cmpnames{i} + ", " + meas(mi).ylab, 'Interpreter','none')
            if meas(mi).primary && cmp_primary(i)
                tag = "pre-specified";
            else
                tag = "exploratory";
            end
            ptxt = "fitlme " + sprintf('%.3g [%.3g %.3g], p = %.3g', res_est(mi,i), res_lo(mi,i), res_hi(mi,i), res_p(mi,i));
            if isnan(res_perm_p(mi,i)) == false
                ptxt = ptxt + ", label shuffle p = " + sprintf('%.3g', res_perm_p(mi,i));
            end
            title(ax, {cmpnames{i} + " (" + tag + ", " + res_nm(mi,i) + " animals)", ptxt}, 'FontSize',8, 'Interpreter','none')
        end
        title(tl, "3 + 7. " + meas(mi).name + ": per unit B - A of the medians over " + n_rep + " matched-n subsets (whiskers 25-75% of the subsets), animal mean (black), pooled fitlme estimate", ...
            'Interpreter','none')
    end
    add_panelslider(resfig, nmeas, 'statistic')
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(resfig, [save_directory '\Figures_StochResMulti\MUAmulti_conditions'], 'compact')
    end
end


%}

%% Data Visualization: 5. V1 spectra, post and pre, both NW settings (slider over animals)

%per animal: rows = NW setting, columns = V1 position; each condition's mean Poisson-normalized spectrum over all its
%trials (1 = random firing), post solid, pre dashed, the bands shaded
if plot_spectra == 1
    specfig = figure();
    set(specfig, 'Position', get(0, 'Screensize'));
    pm = find(isnan(n_min) == false)';
    for j = 1:numel(pm)
        m = pm(j);
        pan = uipanel(specfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',j, 'Visible', j == 1);
        tl = tiledlayout(pan, 2, nv1, 'TileSpacing','compact', 'Padding','compact');
        for nwi = 1:2
            for ch = 1:nv1
                ax = nexttile(tl);
                hold(ax,'on')
                xline(ax, bands(:), ':', 'Color',[0.6 0.6 0.6], 'HandleVisibility','off') %band edges
                for con = 1:ncond
                    if inv_after(m,con) == 0
                        continue
                    end
                    plot(ax, spec_f, v1spec{nwi}{m}{con}(:,ch), '-', 'Color',condcol(con,:), 'DisplayName',[condis{con} ' post'])
                    plot(ax, spec_f, v1spec_pre{nwi}{m}{con}(:,ch), '--', 'Color',condcol(con,:), 'DisplayName',[condis{con} ' pre'])
                end
                yline(ax, 1, ':', 'HandleVisibility','off')
                hold(ax,'off')
                set(ax, 'XScale','log', 'FontSize',7)
                xlim(ax, [spec_f(1) spec_f(end)])
                xticks(ax, [4 8 15 30 60])
                xticklabels(ax, {'4','8','15','30','60'})
                title(ax, "NW " + psd_nw(nwi) + " (" + (2*psd_nw(nwi) - 1) + " tapers), V1 depth " + v1_depths(ch) + " (ch" + v1chan(m,ch) + ")", 'FontSize',7)
                if nwi == 2
                    xlabel(ax, 'Hz')
                end
                if ch == 1
                    ylabel(ax, 'power / random firing')
                end
            end
        end
        lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none');
        lg.Layout.Tile = 'south';
        title(tl, "5. " + mice(m) + ": V1 spike-count spectra (each trial / its own Poisson level, then averaged over every trial), post " + win_ms(1) + "-" + win_ms(2) + ...
            " ms solid, pre " + pre_ms(1) + "-" + pre_ms(2) + " ms dashed", 'Interpreter','none')
    end
    add_panelslider(specfig, numel(pm), 'animal')
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(specfig, [save_directory '\Figures_StochResMulti\MUAmulti_spectra'], 'compact')
    end
end



%% Data Visualization: 7. S1-V1 slope and inverted U (slider over S1 values)
%{

%per S1 value: top row = the slope in each condition (pair dots per animal, animal mean, pooled estimate + CI), bottom
%row = the inverted U (each animal's bin means, the mean over animals in black)
if plot_s1 == 1
    s1fig = figure();
    set(s1fig, 'Position', get(0, 'Screensize'));
    animcol = lines(nmice);
    for k = 1:nx
        pan = uipanel(s1fig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','panel', 'UserData',k, 'Visible', k == 1);
        tl = tiledlayout(pan, 2, ncond, 'TileSpacing','compact', 'Padding','compact');
        mi = smi(k);
        if meas(mi).primary
            tag = "pre-specified";
        else
            tag = "exploratory";
        end

        %slope
        for con = 1:ncond
            ax = nexttile(tl, con);
            hold(ax,'on')
            xl = strings(1,0);
            xi = 0;
            for m = 1:nmice
                if isnan(s1_animal{k,con}(m))
                    continue
                end
                xi = xi + 1;
                sl = val_med{mi}{m}(con,:);
                nu = numel(sl);
                xs = xi + linspace(-0.25, 0.25, nu) * (nu > 1);
                plot(ax, xs, sl, 'o', 'MarkerSize',3, 'Color',animcol(m,:), 'MarkerFaceColor',animcol(m,:))
                plot(ax, xi + [-0.3 0.3], s1_animal{k,con}(m)*[1 1], 'k-', 'LineWidth',1.5)
                xl(xi) = mice(m) + " (n=" + n_min(m) + ")";
            end
            if isnan(s1_est(k,con)) == false
                errorbar(ax, xi + 1, s1_est(k,con), s1_est(k,con) - s1_lo(k,con), s1_hi(k,con) - s1_est(k,con), 's', ...
                    'Color','k', 'MarkerFaceColor','k', 'LineWidth',1.5)
            end
            xl(xi+1) = "pooled (95% CI)";
            yline(ax, 0, ':')
            hold(ax,'off')
            xlim(ax, [0.4 xi + 1.6])
            xticks(ax, 1:xi+1)
            xticklabels(ax, xl)
            set(ax, 'TickLabelInterpreter','none', 'FontSize',7)
            ylabel(ax, 'S1-V1 slope (Fisher z)')
            title(ax, {string(condis{con}) + " slope (" + tag + "): " + sprintf('%.3g [%.3g %.3g], p = %.3g', s1_est(k,con), s1_lo(k,con), s1_hi(k,con), s1_p(k,con)), ...
                "S1 shuffle p = " + sprintf('%.3g', s1_shuf_p(k,con)) + ", animal slopes differ: LRT p = " + sprintf('%.3g', s1_lrt_p(k,con))}, ...
                'FontSize',8, 'Interpreter','none')
        end

        %inverted U
        for con = 1:ncond
            ax = nexttile(tl, ncond + con);
            hold(ax,'on')
            for m = 1:nmice
                if all(isnan(iu_animal_bins{k,con}(m,:)))
                    continue
                end
                plot(ax, 1:3, iu_animal_bins{k,con}(m,:), '-o', 'Color',animcol(m,:), 'MarkerSize',3, ...
                    'DisplayName', mice(m) + " (" + floor(n_min(m)/3) + "-" + ceil(n_min(m)/3) + " trials per bin)")
            end
            plot(ax, 1:3, mean(iu_animal_bins{k,con}, 1, 'omitnan'), 'k-s', 'LineWidth',2, 'MarkerFaceColor','k', 'DisplayName','mean over animals')
            hold(ax,'off')
            xlim(ax, [0.7 3.3])
            xticks(ax, 1:3)
            xticklabels(ax, {'low S1','middle','high S1'})
            set(ax, 'FontSize',7)
            ylabel(ax, 'V1 count (z within animal + condition)')
            title(ax, {string(condis{con}) + " inverted U (exploratory): middle - outer " + sprintf('%.3g [%.3g %.3g], p = %.3g', iu_est(k,con), iu_lo(k,con), iu_hi(k,con), iu_p(k,con)), ...
                "S1 shuffle p = " + sprintf('%.3g', iu_shuf_p(k,con))}, 'FontSize',8, 'Interpreter','none')
        end
        lg = legend(ax, 'Orientation','horizontal', 'Interpreter','none', 'NumColumns',5);
        lg.Layout.Tile = 'south';
        title(tl, "7. S1 value = " + xnames(k) + " (" + win_ms(1) + "-" + win_ms(2) + " ms, picked S1 shanks): V1 spike count vs S1 per V1 x S1 channel pair, medians over " + n_rep + ...
            " matched-n subsets", 'Interpreter','none')
    end
    add_panelslider(s1fig, nx, 'S1 value')
    drawnow
    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(s1fig, [save_directory '\Figures_StochResMulti\MUAmulti_S1V1'], 'compact')
    end
end


%}

%% Post-run report
%{

%8. per-animal values with their n, pooled estimates with CI, pre-specified vs exploratory. The sensitivity comes
%before the results on purpose: read it first
report = strings(0,1);
report(end+1) = "NNx_StochRes_MUA_multianimal, run " + string(datetime('now'));
report(end+1) = "Animals used: " + sum(isnan(n_min) == false) + " of " + nmice + "; conditions: " + strjoin(string(condis), ", ");
report(end+1) = "Pre-specified: " + strjoin([meas(prim).name], "; ") + " -- each for every pair's LW vs L. Everything else is exploratory.";
report(end+1) = "";
report(end+1) = "== 1. Trial inventory (good / extracted; * = fewer than " + n_floor + " good) ==";
for m = 1:nmice
    tx = strings(1,ncond);
    for con = 1:ncond
        tx(con) = string(condis{con}) + " " + inv_after(m,con) + "/" + inv_before(m,con);
        if inv_flag(m,con)
            tx(con) = tx(con) + "*";
        end
    end
    report(end+1) = mice(m) + ": " + strjoin(tx, ", ") + "; matched n = " + n_min(m); %#ok<SAGROW>
end
report(end+1) = "";
report(end+1) = "== 2. Sensitivity: minimum detectable LW - L effect (" + round(power_want*100) + "% power, alpha " + alpha_lvl + ", " + n_sim + " sims per n) ==";
for k = 1:npair
    for q = 1:nprim
        pe = pred_effect.(meas(prim(q)).family);
        tx = strjoin("n=" + n_sens + ": " + compose('%.3g', squeeze(sens_mde(q,k,:))'), ", ");
        if isnan(pe)
            vtx = "no predicted effect given (pred_effect)";
        elseif any(sens_over(q,k,:))
            vtx = "MDE ABOVE the predicted " + pe + " at n = " + strjoin(string(n_sens(squeeze(sens_over(q,k,:)))), ", ") + ": the test can't see the predicted effect there";
        else
            vtx = "predicted " + pe + " is detectable at every n";
        end
        report(end+1) = pairnames{k} + ", " + meas(prim(q)).name + " (" + meas(prim(q)).ylab + ", " + sens_nm(k) + " animals): " + tx + " -- " + vtx; %#ok<SAGROW>
    end
end
report(end+1) = "";
report(end+1) = "== 4. Estimate stability: units whose subsampling curve plateaued by N (last 10 trials < bootstrap SE) ==";
for q = 1:nprim
    mi = prim(q);
    tx = strings(1,ncond);
    for con = 1:ncond
        npl = 0;
        nall = 0;
        for m = find(isnan(n_min) == false)'
            npl = npl + sum(plateau{mi}{m}(con,:) == 1);
            nall = nall + sum(isnan(plateau{mi}{m}(con,:)) == false);
        end
        tx(con) = string(condis{con}) + " " + npl + "/" + nall;
    end
    report(end+1) = meas(mi).name + ": " + strjoin(tx, ", "); %#ok<SAGROW>
end
report(end+1) = "";
report(end+1) = "== 3 + 7. Condition effects at matched n (B - A; per animal: mean over units of the median difference, n = matched n) ==";
for mi = 1:nmeas
    for i = 1:ncmp
        if meas(mi).primary && cmp_primary(i)
            tag = "[pre-specified]";
        else
            tag = "[exploratory]";
        end
        am = strings(1,0);
        for m = 1:nmice
            if isnan(res_animal{mi,i}(m)) == false
                am(end+1) = mice(m) + " " + sprintf('%.3g', res_animal{mi,i}(m)) + " (n=" + n_min(m) + ")"; %#ok<SAGROW>
            end
        end
        tx = tag + " " + meas(mi).name + ", " + cmpnames{i} + ": pooled " + sprintf('%.3g [%.3g %.3g], fitlme p = %.3g', res_est(mi,i), res_lo(mi,i), res_hi(mi,i), res_p(mi,i));
        if isnan(res_perm_p(mi,i)) == false
            tx = tx + ", label shuffle p = " + sprintf('%.3g', res_perm_p(mi,i));
        end
        report(end+1) = tx + " (" + res_nm(mi,i) + " animals) | " + strjoin(am, ", "); %#ok<SAGROW>
    end
end
report(end+1) = "";
report(end+1) = "== 7. S1-V1 slope per condition (Fisher z; animal slope term kept, LRT says if the data support it) ==";
for k = 1:nx
    for con = 1:ncond
        if meas(smi(k)).primary
            tag = "[pre-specified]";
        else
            tag = "[exploratory]";
        end
        report(end+1) = tag + " S1 " + xnames(k) + ", " + condis{con} + ": " + sprintf('%.3g [%.3g %.3g], p = %.3g, S1 shuffle p = %.3g, animal slope SD %.3g (LRT p = %.3g)', ...
            s1_est(k,con), s1_lo(k,con), s1_hi(k,con), s1_p(k,con), s1_shuf_p(k,con), s1_animal_sd(k,con), s1_lrt_p(k,con)); %#ok<SAGROW>
    end
end
report(end+1) = "";
report(end+1) = "== 7. Inverted U (exploratory): middle - mean(outer) of 3 S1 quantile bins, V1 count z within animal + condition ==";
for k = 1:nx
    for con = 1:ncond
        report(end+1) = "S1 " + xnames(k) + ", " + condis{con} + ": " + sprintf('%.3g [%.3g %.3g], p = %.3g, S1 shuffle p = %.3g', ...
            iu_est(k,con), iu_lo(k,con), iu_hi(k,con), iu_p(k,con), iu_shuf_p(k,con)); %#ok<SAGROW>
    end
end
report(end+1) = "";
report(end+1) = "== Notes ==";
if isempty(run_notes)
    report(end+1) = "none";
else
    report = [report(:); run_notes(:)];
end
report = report(:); % [lines x 1]
fprintf('%s\n', report);


%}

%% Save results
%{

%results + settings + report (not the spike counts or D: re-run the loading and ingredient sections for those)
settings = struct('mice',mice, 'region',region, 'grpnames',{grpnames}, 'condis_grp',{condis_grp}, 'condis_w',{condis_w}, ...
    'tr_conditional_use',{tr_conditional_use}, 'v1_label',v1_label, 'v1_rank',v1_rank, 'v1_depths',v1_depths, ...
    's1_shanks_set',{s1_shanks_set}, 'win_ms',win_ms, 'pre_ms',pre_ms, 'align_ms',align_ms, 'max_lag_ms',max_lag_ms, ...
    'smooth_ms',smooth_ms, 'pad_ms',pad_ms, 'n_floor',n_floor, 'n_rep',n_rep, 'n_grid_start',n_grid_start, ...
    'n_grid_step',n_grid_step, 'n_curve',n_curve, 'n_boot',n_boot, 'n_sens',n_sens, 'n_sim',n_sim, 'power_want',power_want, ...
    'alpha_lvl',alpha_lvl, 'pred_effect',pred_effect, 'psd_nw',psd_nw, 'psd_hz',psd_hz, 'bands',bands, ...
    'bandnames',{bandnames}, 'spec_primary',spec_primary, 'line_hz',line_hz, 'n_perm',n_perm, 'perm_nsub',perm_nsub, ...
    'run_date',string(datetime('now')));
if isfolder([save_directory '\StochRes_multi']) == false
    mkdir([save_directory '\StochRes_multi'])
end
disp('Stats: Saving results')
save([save_directory '\StochRes_multi\StochRes_multi_MUA.mat'], 'settings', 'report', 'run_notes', 'condis', 'condgrp', ...
    'pairs', 'pairnames', 'cmp', 'cmpnames', 'cmp_primary', 'filesused', 'inv_before', 'inv_after', 'inv_flag', ...
    'v1chan', 'v1shank', 'v1ok', 'pmaps_s1', 'chanlist_s1', 'chrow_s1', 'chshank_s1', 's1_shanks', 's1_use', 'n_min', ...
    'meas', 'prim', 'xnames', 'units', 'trinfo', 'sub_idx', 'val', 'val_med', 'val_q25', 'val_q75', 'curve_n', 'curve', ...
    'se_boot', 'plateau', 'sens_mde', 'sens_tau2', 'sens_over', 'sens_nm', 'res_est', 'res_lo', 'res_hi', 'res_p', ...
    'res_nm', 'res_perm_p', 'perm_obs', 'res_animal', 'res_unitdiff', 'res_unitq', 's1_est', 's1_lo', 's1_hi', 's1_p', ...
    's1_shuf_p', 's1_lrt_p', 's1_animal_sd', 's1_animal', 'iu_bm', 'iu_est', 'iu_lo', 'iu_hi', 'iu_p', 'iu_shuf_p', ...
    'iu_animal_bins', 'iu_unit', 'spec_f', 'v1spec', 'v1spec_pre', '-v7.3');
disp('saved')
%}




%Now the local functions (the statistics, used by the subsets, curves, bootstrap, sims and shuffles; and the slider).
%MATLAB wants these at the very end of the script

function v = stat_set(D, S, P, which)
%every statistic in "which" on one set of trials S (rows of the animal's stacked trials, repeats allowed), per unit.
%v {1 x statistics} each [1 x units] (empty for statistics not asked for)
S = S(:);
n = numel(S);
v = cell(1, numel(P.meas));
fams = string({P.meas(which).family});
upper = triu(true(n), 1); %each pair of trials once

%trial correlation: mean Fisher z of every pair (a trial never with itself or its bootstrap copy: D.Z diagonal is NaN)
if any(fams == "trialcorr")
    tc = nan(1, P.nv1);
    for ch = 1:P.nv1
        Zs = D.Z{ch}(S,S);
        tc(ch) = mean(Zs(upper), 'omitnan');
    end
end

%alignment gain, split-half: lags from one half, evaluated on the other, then swapped
if any(fams == "aligngain")
    h = floor(n/2);
    ag = nan(1, P.nv1);
    for ch = 1:P.nv1
        ag(ch) = (align_gain(D, ch, S(1:h), S(h+1:2*h), P) + align_gain(D, ch, S(h+1:2*h), S(1:h), P)) / 2;
    end
end

%spectral change: power averaged over the trials (post and pre separately), then the ratio, dB
if any(fams == "specchange")
    sc = cell(1,2);
    for nwi = 1:2
        sc{nwi} = 10*log10(mean(D.bpost{nwi}(S,:,:), 1, 'omitnan') ./ mean(D.bpre{nwi}(S,:,:), 1, 'omitnan')); % [1 x V1 ch x bands]
    end
end

for mi = which
    switch P.meas(mi).family
        case 'trialcorr'
            v{mi} = tc;
        case 'aligngain'
            v{mi} = ag;
        case 'specchange'
            v{mi} = reshape(sc{P.meas(mi).nwi}(1,:,P.meas(mi).band), 1, []);
        case 'slope'
            %both z-scored within the set, so the slope = r; Fisher z
            if isempty(D.s1x{P.meas(mi).xk})
                v{mi} = zeros(1,0); %no S1 channels picked
                continue
            end
            r = corr(D.vcnt(S,:), D.s1x{P.meas(mi).xk}(S,:), 'rows','pairwise'); % [V1 ch x S1 ch]
            v{mi} = reshape(atanh(min(max(r, -0.9999), 0.9999)), 1, []); %units: V1 channel runs fastest
    end
end
end


function g = align_gain(D, ch, T, E, P)
%alignment gain of V1 channel ch: template = the most typical trial of T (best r with the mean of the other T trials,
%in the alignment window), the trials of E each shifted by their best lag against it (D.LAG), then E's mean pairwise
%Fisher z aligned minus unaligned
mid = P.maxlag + (1:P.nb); %the unshifted window inside D.Rx
Xt = D.Rx{ch}(mid, T); % [window bins x T trials]
O = (sum(Xt,2) - Xt) / (numel(T) - 1); %each trial's "mean of the others"
Xc = Xt - mean(Xt,1);
Oc = O - mean(O,1);
r = sum(Xc .* Oc, 1) ./ sqrt(sum(Xc.^2, 1) .* sum(Oc.^2, 1)); % [1 x T trials] shape match
[~,it] = max(r); %a flat trial (NaN) is skipped
lg = D.LAG{ch}(E, T(it)); %bins, each E trial's shift against the template
ne = numel(E);
Xs = zeros(P.nb, ne);
for e = 1:ne
    Xs(:,e) = D.Rx{ch}(mid + lg(e), E(e)); %the trial read at t + its lag
end
C = corr(Xs);
Za = atanh(min(max(C, -0.9999), 0.9999));
Za(E == E') = NaN; %a trial with itself (or its bootstrap copy)
up = triu(true(ne), 1);
Zu = D.Z{ch}(E,E); %the same trials unshifted
g = mean(Za(up), 'omitnan') - mean(Zu(up), 'omitnan');
end


function bm = inv_u(y, x)
%3 quantile bins of each S1 channel's value x [trials x S1 ch], the mean z-scored V1 count y [trials x V1 ch] in each.
%bm [3 x V1 ch x S1 ch]. Trials with no x (NaN, e.g. no S1 spikes for a rhythm) are left out of that channel's bins
y = (y - mean(y,1)) ./ std(y, 0, 1); %z within the set (a flat channel -> NaN)
bm = nan(3, size(y,2), size(x,2));
for j = 1:size(x,2)
    ok = find(isnan(x(:,j)) == false);
    nk = numel(ok);
    if nk < 3
        continue
    end
    [~,ord] = sort(x(ok,j)); %ties keep the set's (random) order
    edges = round((0:3) * nk / 3);
    for b = 1:3
        bm(b,:,j) = mean(y(ok(ord(edges(b)+1:edges(b+1))),:), 1);
    end
end
end


function R = mt_poisson(X, tapers, nfft, fkeep, fs)
%multitaper spectrum of each column of X (spike counts per ms, [window samples x trials]), divided by what random
%(Poisson) firing at that trial's own rate gives (2*mean/fs, the pmtm scaling): 1 = no rhythm. [kept freqs x trials],
%NaN for a trial without spikes. As NNx_StochRes_MUA_singleanimal.m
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
end


function add_panelslider(fig, npan, lbl)
%slider (+ the left / right arrow keys) showing one uipanel (Tag 'panel', UserData = its number) at a time; finds the
%panels by their Tag, so it still works in the saved figure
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
%left / right = previous / next panel, no need to click the slider bar first
switch evt.Key
    case 'rightarrow'
        step = 1;
    case 'leftarrow'
        step = -1;
    otherwise
        return
end
sl = findobj(fig,'Tag','panelslider');
co = get(fig,'CurrentObject');
if isempty(sl) == true || (isempty(co) == false && ismember(co, findobj(fig,'Style','slider')))
    return %no slider, or the slider was clicked and has the keyboard (it then steps on its own)
end
sl.Value = min(max(sl.Value + step, sl.Min), sl.Max);
sl.Callback(sl,[]) %the slider's own callback shows that panel
end
