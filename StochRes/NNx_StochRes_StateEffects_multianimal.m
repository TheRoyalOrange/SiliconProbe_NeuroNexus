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
%       every pair of bands (ratio_pairs), and a knee 1/f fit of each trial's spectrum (offset, exponent, knee frequency)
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
%   Last section (after the save, its settings at the section top): the phase of the slow rhythm (ph_bands, 1-4 Hz and
%   1 Hz steps up to 5 Hz) at stimulus onset vs the response. Phase from pre-stim data only, by AR forecasting (100 Hz,
%   zero-phase bandpass, AR model forecast past 0, Hilbert; median error ~10-15 deg on synthetic sines). Per file: circular-linear
%   r with a trial-shuffle p, the preferred phase, the mean response per phase bin; across files: the mean r vs the
%   shuffles and a Rayleigh test of the preferred phases. It prints report_ph and adds its results to the saved .mat.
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
%     - tr_keep order = recording order (the trial axis of the response-over-the-recording figure)
%     - -2300 ms is clear of the previous trial's response (the light inter-trial interval is not checked here); the
%       phase section uses the whole pre-stim stretch (-5000 ms on), so there the same is assumed from -5000 ms
%     - ShankLabels{V1 probe}.Light has one score per ProbeMaps column (shank)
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
%   lfp_v1 (cell {files}) - (single, trials x samples) uV, the whole trial of the V1 channel (not saved)
%   t_lfp (1 x samples) - ms of each LFP sample, 0 = stimulus onset
%   mua_bins (cell {files}) - (single 0/1, trials x bins) any spike per 1 ms bin, only around auc_ms (not saved);
%     t_mua (1 x bins) ms; hasmua (1 x files, logical) - spiking file found and loaded
%   resp (cell {files}) - (trials x 3) RMSsum (uV*ms), negative peak (uV, positive value), MUA AUC (spikes/s*ms; NaN
%     without a spiking file); resp_names, resp_units (1 x 3 string)
%   peak_t (cell {files}) - (trials x 1) ms post stimulus of the negative peak (NaN = no local max in peak_ms)
%   spec_f (freqs x 1) - Hz, psd_hz range; pre_psd (cell {files}) - (freqs x trials) uV^2/Hz, each trial's pre_ms
%     multitaper spectrum
%   ap_q (cell {files}) - (trials x 3) knee model [b sqrt(k) exponent] (log10 power); ap_r2 (cell {files}) -
%     (trials x 1) fit R^2 (every fit point, rhythms included)
%   feat (cell {files}) - (trials x features) band powers (uV^2/Hz), band ratios, 1/f offset (dB), exponent, knee (Hz);
%     feat_names (1 x features string)
%   st_rho, st_p (cell {files}) - (features x 3) Spearman rho / p of each feature vs each response measure, across the
%     trials of the file (NaN with fewer than min_trials trials)
%   st_rhoall (files x features x 3) - the same rho in one array
%   st_n, st_meanrho (features x 3) - files used, mean rho via Fisher z
%   st_pt, st_psr, st_pholm (features x 3) - t-test and signrank of z vs 0 across files, Holm-corrected t-test p
%   Phase section (added to the .mat with -append; files = the ones with correlations, the rest stay empty):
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
%
% Dependencies: NNx_BaseAnalysis*.m (LFP + spiking files, ProbeInfo); NNx_editProbeInfo_ChLabel_StimData.m
%   (ShankLabels.Light); NNx_TrialRemove_Conditional(_callable).m (tr_remove mask format, tr_remove_conditional sets);
%   uipickfiles.m; Signal Processing Toolbox (butter, zp2sos, filtfilt, envelope, dpss); Statistics Toolbox (corr,
%   ttest, signrank); MATLAB R2022a+ (clim, tiledlayout).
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
%channel: the shank with the highest v1_label score, its kept channels top to bottom, the v1_row-th one
mouseProbe = zeros(nmice,1); %probe index used per animal
chanlist = cell(1,nmice); %{animals} [channels x 1] kept raw channel IDs (sorted)
v1ch = nan(nmice,1); %raw channel ID used per animal (NaN = left out)
v1shank = nan(nmice,1); %its shank (ProbeMaps column)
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
end
clear pinfo


%% Data Extraction: load the good trials of every file (V1 channel LFP, whole trial, + its MUA around auc_ms)

lfp_v1 = cell(1,nfiles); %{files} [trials x samples] uV, the whole trial, single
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
%pmtm). From that spectrum, per trial:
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

    %each trial's spectrum
    X = double(lfp_v1{file}(:,preidx))'; % [pre samples x trials] uV
    X = X - mean(X,1); %each trial's own mean out
    P = zeros(nfft/2+1, ntr);
    for j = 1:ntap
        Y = fft(X .* tapers(:,j), nfft);
        P = P + abs(Y(1:nfft/2+1,:)).^2;
    end
    P = P / ntap / fs; %one-sided power spectral density (same scaling as pmtm), uV^2/Hz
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
        title(ax, {char(fname + " (" + filesused(file,2) + "), V1 ch " + v1ch(m) + ", " + ntrials(file) + " trials"), ...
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
            title(tl, char(mice(m) + ": " + resp_names(r) + " (" + resp_units(r) + ") vs each pre-stim feature, every trial (V1 ch " + ...
                v1ch(m) + ")"), 'Interpreter','none')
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
                resp_names(r) + ", " + numel(ok) + " trials from " + numel(afiles) + " file(s), V1 ch " + v1ch(m)), 'Interpreter','none')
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
            ch_txt = ", V1 ch " + v1ch(m);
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
        report(end+1) = "   " + mice(m) + ": ch " + v1ch(m) + " (shank " + v1shank(m) + ")"; %#ok<SAGROW>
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
    'peak_smooth_ms','mua_smooth_ms','do_mua','psd_nw','psd_hz','line_hz','ap_hz','band_names','band_hz','ratio_pairs', ...
    'min_trials','min_files'};
settings = struct();
for i = 1:numel(setnames)
    settings.(setnames{i}) = eval(setnames{i}); %copy the variable of that name
end
settings.run_date = string(datetime('now','Format','yyyy-MM-dd HH:mm'));

fname = 'StochRes_multi_state';
save([save_directory '\StochRes_multi\' fname], 'settings','report','run_notes','mice','mouseProbe','chanlist', ...
    'v1ch','v1shank','filesused','filemouse','filecon','ntrials','trnum','hasmua','t_lfp','t_mua','resp','resp_names', ...
    'resp_units','peak_t','spec_f','pre_psd','ap_q','ap_r2','feat','feat_names','st_rho','st_p','st_rhoall','st_n', ...
    'st_meanrho','st_pt','st_psr','st_pholm', '-v7.3');
disp(['saved: ' save_directory '\StochRes_multi\' fname '.mat'])




%Now beginning the low frequency phase section


%% Data Analysis: low frequency phase at stimulus onset vs response (each file, then across files)

%settings for this section only
ph_bands = [1 4; 1 2; 2 3; 3 4; 4 5]; %Hz, one phase per band per trial
ph_order = 2; %Butterworth order (per band edge)
ph_ds = 10; %the pre-stim LFP is taken down to 1000/ph_ds Hz (100 Hz) for the AR model
ph_arorder = 30; %AR model order (samples at 100 Hz, 300 ms of history)
ph_edge_ms = 1000; %ms at the end of the pre-stim data left out of the AR fit (the filter's edge effects sit there;
    %500 ms left a pull toward +-90 deg in the 1 Hz-wide bands, their filters ring for ~1 s)
ph_fut_ms = 2000; %ms forecast from there (reaches 1 s past onset, so the onset sits far from every edge)
ph_nbins = 8; %phase bins for the pictures
ph_nshuf = 1000; %trial shuffles for the circular-linear r
ph_seed = 1; %fixes the shuffles, so a re-run gives the same p
plot_phase = 1; %pictures? 0 = no, 1 = yes

%Is the light response bigger at some phase of the slow (<5 Hz) rhythm at the moment the light comes on? Each trial's
%phase is read from PRE-STIM data only (trial start to -1 ms; the evoked response must not leak in), the V1 channel, by
%AR forecasting (as in real-time EEG phase estimation): the pre-stim LFP down to 100 Hz (zero-phase lowpass first, no
%aliasing), zero-phase bandpass, the last ph_edge_ms left out (filter edge effects), an AR model fit on the rest and run
%forward ph_fut_ms (past the onset), that bandpassed again (zero phase), Hilbert, the phase at 0 ms. On sines of known
%phase (a random frequency inside the band + 1/f noise + 6 and 10 Hz rhythms) the median error was ~10-15 deg, more when
%the rhythm is weak next to the noise; on pure noise the phases came out uniform (no pull toward any phase). The error
%blurs a real phase effect toward zero, it doesn't make one up.
%Dropped (they don't work): a causal filter + Hilbert at the last sample (the Hilbert transform's end effect pushes
%the phase to +-90 deg, whatever the rhythm does), a causal filter + complex demodulation (the filter's phase shift
%depends on the exact frequency, error near chance), and mirroring the pre-stim data after 0 (phase only 0 or 180).
%Phase 0 = peak of the band-passed LFP, +-180 = trough.
%Then per file, band and response measure:
%  circular-linear r (the response vs cos and sin of the phase, 0 to 1), p from ph_nshuf trial shuffles
%  preferred phase: where the fit b0 + bc*cos + bs*sin peaks (atan2(bs, bc))
%  mean response in ph_nbins phase bins (the picture)
%  are the trial phases uniform? (the light doesn't know the rhythm, so many non-uniform files point at a problem with
%  the phase): Rayleigh test of the phases (one cluster) and of the doubled phases (two opposite clusters, like +-90)
%Across files: the mean r vs the mean r of the shuffles (draw k of every file averaged = one null value), and whether
%the files' preferred phases line up (Rayleigh over files)
disp('Phase: low frequency phase at stimulus onset')
tic
rng(ph_seed)
nphb = size(ph_bands,1);
ph_names = string(ph_bands(:,1)') + "-" + string(ph_bands(:,2)') + " Hz";
pidx = 1:stim_onset_lfp-1; %LFP samples of the whole pre-stim stretch (trial start to -1 ms)
edges = linspace(-pi, pi, ph_nbins+1);
ph_bincent = (edges(1:end-1) + edges(2:end))/2; % [1 x bins] rad

%the 100 Hz samples: -5000, -4990, ... -10 ms, so 0 ms is the next sample after the last one
fsd = fs/ph_ds; %Hz
didx = 1:ph_ds:numel(pidx); %pre-stim samples kept
nd = numel(didx);
nedge = round(ph_edge_ms/1000*fsd); %100 Hz samples left out of the AR fit
nfut = round(ph_fut_ms/1000*fsd); %100 Hz samples forecast
i0 = round((0 - t_lfp(didx(1)))/1000*fsd) + 1; %where 0 ms sits in [fit data, forecast] (sample j = -5000 + 10*(j-1) ms)

%the filters: lowpass before taking the 1 kHz data down to 100 Hz, and each band's bandpass at 100 Hz
[z,p,k] = butter(4, 0.4*fsd/(fs/2), 'low'); %40 Hz, well under the new 50 Hz limit
[ds_sos,ds_g] = zp2sos(z,p,k);
ph_sos = cell(1,nphb);
ph_g = zeros(1,nphb);
for b = 1:nphb
    [z,p,k] = butter(ph_order, ph_bands(b,:)/(fsd/2), 'bandpass');
    [ph_sos{b}, ph_g(b)] = zp2sos(z,p,k);
end

ph_phase = cell(1,nfiles); %{files} [trials x bands] rad, phase at stimulus onset
ph_unifp = cell(1,nfiles); %{files} [1 x bands] Rayleigh p of the trial phases (small = one cluster)
ph_unifp2 = cell(1,nfiles); %{files} [1 x bands] Rayleigh p of the doubled phases (small = two opposite clusters)
ph_r = cell(1,nfiles); %{files} [bands x response measures] circular-linear r
ph_p = cell(1,nfiles); %{files} its shuffle p
ph_pref = cell(1,nfiles); %{files} [bands x response measures] rad, preferred phase
ph_bin = cell(1,nfiles); %{files} [bins x bands x response measures] mean response per phase bin
ph_rshuf = cell(1,nfiles); %{files} [bands x response measures x shuffles] r of the shuffles, single
for file = usefiles
    ntr = ntrials(file);
    X = double(lfp_v1{file}(:,pidx))'; % [pre samples x trials] uV
    X = X - mean(X,1); %each trial's own mean out
    Xd = filtfilt(ds_sos, ds_g, X); %lowpass (zero phase) so nothing above 50 Hz folds down
    Xd = Xd(didx,:); % [100 Hz samples x trials]

    %each trial's phase at onset, band by band: bandpass, AR fit on all but the edge, forecast past 0, bandpass the
    %whole thing again, Hilbert, phase at 0 ms
    ph_phase{file} = zeros(ntr,nphb);
    for b = 1:nphb
        Yd = filtfilt(ph_sos{b}, ph_g(b), Xd); % [100 Hz samples x trials] band-passed, zero phase
        for tr = 1:ntr
            seg = Yd(1:nd-nedge, tr); %the edge left out
            aa = arburg(seg, ph_arorder); %AR model of this trial's band-passed pre-stim LFP
            fut = filter(1, aa, zeros(nfut,1), filtic(1, aa, flipud(seg(end-ph_arorder+1:end)))); %the model run on, no new input
            a = hilbert(filtfilt(ph_sos{b}, ph_g(b), [seg; fut]));
            ph_phase{file}(tr,b) = angle(a(i0)); %phase at 0 ms
        end
    end

    %per band and response measure: circular-linear r + its shuffles, preferred phase, binned means
    ph_unifp{file} = nan(1,nphb);
    ph_unifp2{file} = nan(1,nphb);
    ph_r{file} = nan(nphb,nresp);
    ph_p{file} = nan(nphb,nresp);
    ph_pref{file} = nan(nphb,nresp);
    ph_bin{file} = nan(ph_nbins,nphb,nresp);
    ph_rshuf{file} = nan(nphb,nresp,ph_nshuf,'single');
    for b = 1:nphb
        th = ph_phase{file}(:,b);
        Rn = abs(sum(exp(1i*th))); %Rayleigh: are the trial phases uniform?
        ph_unifp{file}(b) = min(1, exp(sqrt(1 + 4*ntr + 4*(ntr^2 - Rn^2)) - (1 + 2*ntr)));
        Rn = abs(sum(exp(2i*th))); %the same on the doubled phases: catches two opposite clusters (e.g. +-90)
        ph_unifp2{file}(b) = min(1, exp(sqrt(1 + 4*ntr + 4*(ntr^2 - Rn^2)) - (1 + 2*ntr)));
        bi = discretize(th, edges); %phase bin of each trial
        for r = 1:nresp
            y = resp{file}(:,r);
            ok = isnan(y) == false;
            nok = sum(ok);
            if nok < min_trials
                continue %(no MUA file)
            end
            c = cos(th(ok));
            s = sin(th(ok));

            %the real response (column 1) and ph_nshuf shuffles of it, all at once: r from the three Pearson correlations
            [~,shufidx] = sort(rand(nok,ph_nshuf), 1); %each column a random trial order
            yo = y(ok);
            Ys = [yo yo(shufidx)]; % [trials x 1 + shuffles]
            Ys = (Ys - mean(Ys,1)) ./ std(Ys,0,1); %z-scored columns
            zc = (c - mean(c)) / std(c);
            zs = (s - mean(s)) / std(s);
            rxc = zc' * Ys / (nok-1); %response vs cos
            rxs = zs' * Ys / (nok-1); %response vs sin
            rcs = zc' * zs / (nok-1); %cos vs sin
            rr = sqrt((rxc.^2 + rxs.^2 - 2*rxc.*rxs*rcs) / (1 - rcs^2)); % [1 x 1 + shuffles] circular-linear r
            ph_r{file}(b,r) = rr(1);
            ph_rshuf{file}(b,r,:) = rr(2:end);
            ph_p{file}(b,r) = (1 + sum(rr(2:end) >= rr(1))) / (1 + ph_nshuf);

            %preferred phase: the peak of the cosine fit
            beta = [ones(nok,1) c s] \ yo;
            ph_pref{file}(b,r) = atan2(beta(3), beta(2));

            %mean response in each phase bin
            bok = bi(ok);
            for j = 1:ph_nbins
                ph_bin{file}(j,b,r) = mean(yo(bok == j)); %NaN if the bin is empty
            end
        end
    end
end
clear X a Ys

%across files: mean r vs the shuffles' mean r, and do the preferred phases line up (Rayleigh)?
ph_nfiles = zeros(nphb,nresp); %files per band x measure
ph_meanr = nan(nphb,nresp);
ph_ppop = nan(nphb,nresp); %shuffle p of the mean r
ph_rayp = nan(nphb,nresp); %Rayleigh p of the preferred phases over files
ph_meanpref = nan(nphb,nresp); %rad, their mean direction
for b = 1:nphb
    for r = 1:nresp
        rr = [];
        rs = [];
        pr = [];
        for file = usefiles
            if isempty(ph_r{file}) || isnan(ph_r{file}(b,r))
                continue
            end
            rr(end+1,1) = ph_r{file}(b,r); %#ok<SAGROW>
            rs(end+1,:) = double(reshape(ph_rshuf{file}(b,r,:), 1, [])); %#ok<SAGROW>
            pr(end+1,1) = ph_pref{file}(b,r); %#ok<SAGROW>
        end
        n = numel(rr);
        ph_nfiles(b,r) = n;
        if n < min_files
            continue
        end
        ph_meanr(b,r) = mean(rr);
        ph_ppop(b,r) = (1 + sum(mean(rs,1) >= ph_meanr(b,r))) / (1 + ph_nshuf);
        Rn = abs(sum(exp(1i*pr)));
        ph_rayp(b,r) = min(1, exp(sqrt(1 + 4*n + 4*(n^2 - Rn^2)) - (1 + 2*n)));
        ph_meanpref(b,r) = angle(sum(exp(1i*pr)));
    end
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);

%the section's report lines
report_ph = strings(0,1);
report_ph(end+1) = "Phase at stimulus onset (AR forecast from pre-stim data only), across files:";
report_ph(end+1) = "   (mean circular-linear r, files, shuffle p of the mean r, Rayleigh p of the preferred phases, mean preferred phase)";
for b = 1:nphb
    nonu = 0; %files whose trial phases cluster in one direction
    nonu2 = 0; %or in two opposite ones
    for file = usefiles
        nonu = nonu + (ph_unifp{file}(b) < 0.05);
        nonu2 = nonu2 + (ph_unifp2{file}(b) < 0.05);
    end
    report_ph(end+1) = "   " + ph_names(b) + " (trial phases not uniform, Rayleigh p < 0.05: one cluster in " + nonu + ", two opposite in " + ...
        nonu2 + " of " + numel(usefiles) + " files):"; %#ok<SAGROW>
    for r = 1:nresp
        report_ph(end+1) = "      " + resp_names(r) + ": r " + compose("%.2f",ph_meanr(b,r)) + ", n = " + ph_nfiles(b,r) + ...
            ", p = " + compose("%.3g",ph_ppop(b,r)) + ", Rayleigh p = " + compose("%.3g",ph_rayp(b,r)) + ", " + ...
            compose("%.0f",ph_meanpref(b,r)*180/pi) + " deg"; %#ok<SAGROW>
    end
end
report_ph = report_ph(:); %lines x 1
disp(join(report_ph, newline))

%add to the saved results
settings_ph = struct('ph_bands',ph_bands, 'ph_order',ph_order, 'ph_ds',ph_ds, 'ph_arorder',ph_arorder, ...
    'ph_edge_ms',ph_edge_ms, 'ph_fut_ms',ph_fut_ms, 'ph_nbins',ph_nbins, 'ph_nshuf',ph_nshuf, 'ph_seed',ph_seed);
save([save_directory '\StochRes_multi\' fname], 'settings_ph','report_ph','ph_names','ph_bincent','ph_phase','ph_unifp','ph_unifp2', ...
    'ph_r','ph_p','ph_pref','ph_bin','ph_rshuf','ph_nfiles','ph_meanr','ph_ppop','ph_rayp','ph_meanpref', '-append');
disp('saved (phase results added)')


%% Data Visualization: low frequency phase at stimulus onset vs response

%figure 1, one panel per file (slider / left-right arrow keys): rows = response measures, columns = bands; every trial as
%a grey dot (its phase, its response) and the mean per phase bin in black
%figure 2, every file together: each file's binned means z-scored within the file (grey, so files with different
%response sizes line up), their mean in black
if plot_phase == 1 && isempty(usefiles) == false
    disp('Phase: Making some pictures for you')
    bindeg = ph_bincent*180/pi;

    %--- figure 1: each file ---
    phfig = figure();
    set(phfig, 'Position', get(0, 'Screensize'));
    for a = 1:numel(usefiles)
        file = usefiles(a);
        [~,fname_f] = fileparts(filesused(file,3));
        pan = uipanel(phfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
            'Tag','filepanel', 'UserData',a, 'Visible', a == 1);
        tl = tiledlayout(pan, nresp, nphb, 'TileSpacing','compact', 'Padding','compact');
        title(tl, char(fname_f + " (" + filesused(file,2) + "), V1 ch " + v1ch(filemouse(file)) + ": response vs phase at onset " + ...
            "(AR forecast; 0 = peak, +-180 = trough of the band-passed LFP). r = circular-linear, p = " + ph_nshuf + " trial shuffles"), ...
            'Interpreter','none')
        for r = 1:nresp
            for b = 1:nphb
                ax = nexttile(tl);
                hold(ax,'on')
                plot(ax, ph_phase{file}(:,b)*180/pi, resp{file}(:,r), '.', 'Color',[0.6 0.6 0.6], 'MarkerSize',8)
                plot(ax, bindeg, ph_bin{file}(:,b,r), 'k.-', 'LineWidth',1.5, 'MarkerSize',14)
                hold(ax,'off')
                xlim(ax, [-180 180])
                xticks(ax, -180:90:180)
                title(ax, ph_names(b) + ": r = " + compose("%.2f",ph_r{file}(b,r)) + ", p = " + compose("%.3g",ph_p{file}(b,r)), ...
                    'FontWeight','normal')
                if b == 1
                    ylabel(ax, resp_names(r) + " (" + resp_units(r) + ")")
                end
                if r == nresp
                    xlabel(ax, 'phase at onset (deg)')
                end
            end
        end
    end

    %the slider (finds the panels by their Tag, so it still works in the saved figure)
    npan = numel(usefiles);
    if npan > 1
        uicontrol(phfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
            'String','file:', 'HorizontalAlignment','right')
        set(phfig, 'WindowKeyPressFcn',@fileslider_keypress) %left / right arrow keys step the slider too
        uicontrol(phfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
            'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), 'Tag','fileslider', ...
            'Callback', @(src,evt) set(findobj(src.Parent,'Tag','filepanel'), {'Visible'}, ...
            num2cell(cell2mat(get(findobj(src.Parent,'Tag','filepanel'),'UserData')) == round(src.Value))));
    end

    %--- figure 2: every file together ---
    phallfig = figure();
    set(phallfig, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(phallfig, nresp, nphb, 'TileSpacing','compact', 'Padding','compact');
    title(tl, ['Response vs phase at onset, every file (AR forecast): grey = each file''s binned means, ' ...
        'z-scored within the file; black = their mean. r = mean circular-linear r, p = vs the trial shuffles; ' ...
        'Rayleigh = do the files'' preferred phases line up?'])
    for r = 1:nresp
        for b = 1:nphb
            ax = nexttile(tl);
            hold(ax,'on')
            zall = [];
            for file = usefiles
                bm = ph_bin{file}(:,b,r);
                if all(isnan(bm))
                    continue
                end
                zb = (bm - mean(bm,'omitnan')) / std(bm,'omitnan'); %z-scored within the file
                plot(ax, bindeg, zb, '-', 'Color',[0.7 0.7 0.7])
                zall = [zall zb]; %#ok<AGROW>
            end
            if isempty(zall) == false
                plot(ax, bindeg, mean(zall,2,'omitnan'), 'k.-', 'LineWidth',2, 'MarkerSize',14)
            end
            yline(ax, 0, 'Color',[0.6 0.6 0.6])
            hold(ax,'off')
            xlim(ax, [-180 180])
            xticks(ax, -180:90:180)
            title(ax, {char(ph_names(b) + ": r = " + compose("%.2f",ph_meanr(b,r)) + ", p = " + compose("%.3g",ph_ppop(b,r)) + ...
                ", n = " + ph_nfiles(b,r)), char("Rayleigh p = " + compose("%.3g",ph_rayp(b,r)) + ", mean pref " + ...
                compose("%.0f",ph_meanpref(b,r)*180/pi) + " deg")}, 'FontWeight','normal')
            if b == 1
                ylabel(ax, resp_names(r) + " (z)")
            end
            if r == nresp
                xlabel(ax, 'phase at onset (deg)')
            end
        end
    end

    if plotsave == 1
        if isfolder([save_directory '\Figures_StochResMulti']) == false
            mkdir([save_directory '\Figures_StochResMulti'])
        end
        savefig(phfig,[save_directory '\Figures_StochResMulti\State_PhaseAtOnset_PerFile'],'compact')
        savefig(phallfig,[save_directory '\Figures_StochResMulti\State_PhaseAtOnset_AllFiles'],'compact')
    end
end




%Now the local function for the slider figures. MATLAB wants these at the very end of the script

function fileslider_keypress(fig,evt)
%keys for the slider figures, no need to click a slider bar first: left / right = previous / next file (or animal) on
%the 'fileslider', up / down = the 'viewslider' if the figure has one (the scatter: which response measure)
switch evt.Key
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
