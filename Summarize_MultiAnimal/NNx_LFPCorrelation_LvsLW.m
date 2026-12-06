% NNx_LFPCorrelation_LvsLW.m
%
% Description: does adding whisker (LW) make the V1 LFP response more consistent than light alone (L)?
%   Straight from the LFP files, for the kept channels of one probe (region), in L/LW condition pairs
%   (condis_L(i) vs condis_LW(i)), across animals. Reworked 2026-12-06: the ACF and spectrum measures and the
%   within- / between-shank channel correlations are gone (older versions in git history), the statistics are across animals in Fisher z.
%     1) trial classes, on every good trial: rhythmic response (the trial's P2 oscillation power above its
%        1/f background beats rhythm_null_prct of same-length pre-stim windows) and P1 response (the trial's
%        P1 matches its channels' leave-one-out P1 template better than p1_null_prct of fake no-stim windows).
%        Compared L vs LW (stats_class, stats_class_glme) and used to make the "rhythmic" trial set.
%     2) trial-to-trial correlation (corr_ms) per channel: each trial's mean Fisher z with the other trials
%        of its group (how alike / time-locked the trials are; not ERP-removed)
%     3) channel-to-channel correlation (corr_ms) per trial, whole probe: each channel's mean z with all other
%        channels (+ the probe mean over all channel pairs)
%   Statistics (animal = replicate, means and differences in Fisher z), each for 2 trial sets: all good
%   trials (main result) and rhythmic trials only (conditional result, "given a rhythmic response"):
%     channel level: mixed model z ~ Cond + (1 + Cond|Animal) + (1|ChanKey) (main test for TrialCorr)
%     probe level: one number per animal, LW - L paired across animals (main test for ChanCorr)
%     shank level: channels pooled over depth per shank column around each animal's top shank for the
%       alignment label; per-column paired t-tests (FDR, descriptive) + z ~ Cond * ShankPos + (1 + Cond|Animal),
%       whose interaction asks whether the LW effect is focal or probe-wide
%   Plots: trial class counts (stacked bars), a key-driven trial viewer (every trial of each file in its class colour,
%   plot_trialview), per-animal LW - L channel maps with each animal's Light / Whisker shank scores on top, channel x
%   channel matrices (one figure, slider over animal x pair), an animal-level summary (box and whiskers of L and LW
%   per pair, each animal's two points joined), ranked-shank heatmaps (NNx_plotPairedCond_intensitycompare_multianimal / NNx_plotLWTTXCompare_multianimal).
%   You list the animals and the L and LW condition names in the setup, then pick each condition's LFP
%   files (all animals at once, matched by file name).
%
% Inputs:
%   User-set config (Setup section): mice, region, condis_L, condis_LW, tr_conditional_use, windows (P2_ms,
%     corr_ms, ms), filter, spectrum for the trial classes (spec_fit_hz, line_hz, osc_hz, band_hw, all Hz), trial
%     classes (rhythm_base_end_ms, P1_ms, p1_base_ms, fake_ms (ms), rhythm_null_prct, p1_null_prct (percentiles),
%     chan_z_min (z)), shank_alignlabel (string, 1 x n, [] = dialog), statistics (min_animals, shank_maxdepth),
%     toggles, heat_stimlabels (string, 1 x 2, [] = dialog). shank_alignlabel / heat_stimlabels are
%     ProbeInfo.ShankLabels field names [inferred: shank_alignlabel must also be one of the shank scores kept in
%     the "Shank scores" dialog, or there is no ShankRank_ column to centre on; the script stops if not]
%   LFP files picked per condition with uipickfiles, <lfp_dir>\<animal>\<animal>-<stim>-LFP.mat:
%     stim_lfp_stimchunks (double, trials x samples x channels) - peri-stimulus LFP, 1 kHz,
%       presumably uV [inferred: units not stated upstream]
%     tr_keep (double, 1 x nTrials) - trial numbers (indices into dim 1)
%     tr_remove (0/1, 1 x nTrials) - mask over tr_keep (updated format from
%       NNx_TrialRemove_Conditional(_callable).m); only tr_keep(tr_remove == 0) are used. Old format
%       (different length) stops the script with an error
%     tr_remove_conditional (table, optional) - Name (string) / TrialIdx (double, tr_keep values; NaN =
%       evaluated, none flagged) named trial sets; trials under any tr_conditional_use name are left out too.
%       A file never evaluated for a name keeps all its trials and gets a note in the report
%   <probeinfo_dir>\<animal>-ProbeInfo.mat, ProbeInfo fields:
%     .Areas (cell of char, 1 x probes) - region per probe; region picks the probe
%     .ProbeMaps (cell, 1 x probes) - [rows x shanks] raw channel IDs, 0 = no site, row 1 = top
%     .Ch_Remove (cell, 1 x probes) - raw channel IDs to leave out
%     .ShankLabels (cell, 1 x probes, optional) - struct of per-shank scores -> ShankRank_<score> columns
%   INFERRED DATA CONTRACTS (as in NNx_SummaryAnalysis_MultiMouse_allChannels.m, not stated in the files):
%     - stim onset is sample 5001 of stim_lfp_stimchunks (BaseAnalysis epochs with pre = 5000)
%     - channel index (dim 3) of stim_lfp_stimchunks = raw channel ID (true when ChanIds = 1:Chans)
%     - Ch_Remove is indexed by probe number
%     - the 5000 pre-stim samples are there and the pre-stim baseline (-4600 to 0 ms) is free of the
%       previous trial's response (pre-stim rhythm window and fake P1 windows)
%
% Outputs (workspace; nothing saved unless save_csv / plotsave / save_heatpng):
%   lfp (cell, animals x conditions) - (single, trials x keep_ms x channels) every good trial, uV, bandpassed if
%     lfpfilt = 1, files of the same animal + condition pooled; lfp_ind the same minus the ERP if remove_erp = 1
%   lfp_base (cell, animals x conditions) - (single, trials x nP2 x channels) pre-stim window of every good trial
%   trinfo (cell, animals x conditions) - (double, trials x 2) Condition_FileNum, Trial (tr_keep value)
%   ntrials, ntrials_all (double, animals x conditions) - good trials (the same, no filter any more); nrhythmic - rhythmic trials
%   p1score, p1resp (cell, animals x conditions) - (trials x 1) P1 template score (mean z over the responsive
%     channels) and true = P1 response, every good trial; p1null, p1chans (cell, 1 x animals), p1thr (1 x animals)
%   rhythmscore, rhythmic (cell, animals x conditions) - (trials x 1) rhythm score (mean pre-stim z over the
%     oscillating channels) and true = rhythmic response, every good trial; rhythmnull, oscchans (cell, animals x
%     pairs), rhythmthr (animals x pairs)
%   trialclass (table, one row per good trial) - Animal_Name, Condition_Name, Condition_FileNum, Trial, LvsLW,
%     Pair, P1_Score, P1_Resp (0/1), Rhythm_Score, Rhythmic (0/1), TrialClass (Rhythmic+P1 / Rhythmic only /
%     P1 only / Neither)
%   stats_class (table) - per pair x animal: L and LW counts (n, rhythmic, P1, both, neither), % rhythmic out of
%     all trials and out of the P1-response trials, Fisher exact p of each L vs LW
%   stats_class_glme (table) - per pair (>= 2 animals): fitglme(Rhythmic ~ Cond + (1|Animal), binomial) on the
%     P1-response trials, odds ratio LW / L with CI and p
%   linedb (cell, animals x conditions) - (double, trials x channels) line-noise spike over 3-6 Hz either side, dB (report only)
%   tcz (cell, animals x conditions) - (double, trials x channels) each trial's mean Fisher z with the other trials of
%     its group (corr_ms); tcz_rh the same among the rhythmic trials only (NaN for non-rhythmic trials)
%   chz (cell, animals x conditions) - (double, trials x channels) each channel's mean z with all other channels;
%     offz (trials x 1) mean z over all channel pairs
%   chanZsum (cell, animals x conditions) - (double, channels x channels) sum over trials of z (divide by the trial count)
%   metricnames (string, 1 x 2) - All_TrialCorr, All_ChanCorr
%   tableres (table, one row per good trial x channel) - Animal_Name, Condition_Name, Region, LvsLW, Pair (string);
%     Condition_FileNum, Trial, Channel_ID, Chan_Shank, Chan_Depth (1 = top kept channel of the shank),
%     ShankRank_<score> (double), Rhythmic and P1_Resp (0/1, the trial's classes), and in r (z back to r):
%     All_TrialCorr (tcz), All_ChanCorr (chz), All_TrialCorrRh (tcz_rh)
%   trialsets (string, 1 x 2) - "all", "rhythmic"
%   chval (cell, animals x pairs x 2 groups [L LW] x sets) - (double, channels x measures) mean z over the group's trials
%   probeval (double, animals x pairs x 2 x sets x measures) - probe-level z (TrialCorr: mean over channels; ChanCorr: offz)
%   stats_paired (table) - per set x measure x pair (+ "all"): fitlme(z ~ Cond (+ Pair) + (1 + Cond|Animal) +
%     (1|ChanKey), REML, Satterthwaite DF) on the channel values: n animals / channels, mean r L / LW, LW - L in z, CI, p
%   lme_models (cell) - the fitted models, same rows as stats_paired
%   stats_probe (table) - per set x measure x pair: n animals, mean r L / LW, mean LW - L in z, paired t-test and
%     signrank p across animals (at least min_animals); probe_animal (table) - the per-animal z and r behind it
%   stats_shank (table) - per alignment label x set x measure x pair x shank column (-2..2): n animals, mean r L / LW,
%     mean LW - L in z, paired t-test p, BH-FDR q over the 5 columns
%   stats_shank_lme (table) - per alignment label x set x measure x pair: z ~ Cond * ShankPos + (1 + Cond|Animal)
%     (effects coding): F, DF and p of the Cond:ShankPos interaction, p of Cond
%   run_notes (string) - problems hit along the way, shown in the report
%   (heatplot > 0) heatfigs, heatdata (cell) - from the heatmap functions, one per alignment label
%   csv (save_csv = 1) - <csv_directory>\<name>.csv (tableres), <name>_trialclass.csv, <name>_probe.csv (probe_animal)
%   figures (plotsave = 1) - <save_directory>\Figures_LFPCorr\ (the channel x channel figure as one .fig, slider included)
%   vwfig (figure, plot_trialview = 1) - the trial viewer, not saved; its data in getappdata(vwfig,'ud')
%
% Dependencies: NNx_BaseAnalysis*.m (LFP files, ProbeInfo); NNx_TrialRemove_Conditional(_callable).m
%   (tr_remove mask format, tr_remove_conditional sets); ProbeInfo.ShankLabels from the channel/shank labelling
%   scripts (shank alignment); NNx_plotPairedCond_intensitycompare_multianimal.m / NNx_plotLWTTXCompare_multianimal.m
%   (heatplot); uipickfiles.m; Signal Processing Toolbox (butter, zp2sos, filtfilt, pwelch, freqz); Statistics Toolbox
%   (corr, ttest, signrank, fitlme, anova, fishertest, fitglme); MATLAB R2022a+ (clim, tiledlayout).
%

%% Setup: Specify Animals, Conditions, and Analysis Info

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data? (exactly how their LFP file names start: <animal>-<stim>-LFP.mat)
mice = ["20260226-p12","20260411-p9", "20260423-p12",...
    "20261127-p11_1", "20261127-p11_2", "20261129-p11_1", "20261129-p11_2", "20261130-p9", "20261201-p10"]; % "20260508-p9", "20260509-p10", "20260821-p10"

%which probe should I analyze? (must match an entry of ProbeInfo.Areas for every mouse, or a probe number like "1")
region = "V1";

%which conditions are LIGHT (L) and which are LIGHT + WHISKER (LW)? (you'll pick each one's files next)
%same number of each -> paired in list order (1st L with 1st LW, ...) and compared pair by pair.
%otherwise all L vs all LW as one lumped pair. Name them like the summary csv (L_8, LW_8, L_8_TTX...)
%if you want the ranked-shank heatmaps
%condis_L = {'L_4','L_8','L_12', 'L_15'};
%condis_LW = {'LW_4','LW_8','LW_12', 'LW_15'};
%condis_L = {'L_8','L_8_TTX'};
%condis_LW = {'LW_8','LW_8_TTX'};
condis_L = {'L_8'};
condis_LW = {'LW_8'};

%leave out trials flagged under these conditional trial set names? (made with NNx_TrialRemove_Conditional.m,
%e.g. {"whisker_twitch_artifact"}). {} = no, only tr_remove
tr_conditional_use = {};

%where are the LFP and ProbeInfo files?
lfp_dir = 'E:\Roy\Processed Silicon Probe Data\LFP';
probeinfo_dir = 'E:\Roy\Processed Silicon Probe Data\ProbeInfo';

%Where should I, Matlab, put the results?
csv_directory = 'E:\Roy\Processed Silicon Probe Data\BundledAnimalData\csvfiles_forR';
save_directory = 'E:\Roy\Processed Silicon Probe Data\BundledAnimalData\MultAnimal'; %figures go in \Figures_LFPCorr

%%%Analysis details%%%
stim_onset = 5001; %sample of stimulus onset (0 ms) in stim_lfp_stimchunks, 1 kHz
P2_ms = [350 3000]; %ms post stimulus, P2 window: a trial's rhythm (trial classes) is measured here
corr_ms = [1 3000]; %ms post stimulus, window for the trial-trial and channel-channel correlations

%bandpass the LFP first? (slow drift inflates the correlations and the 1/f fits of the trial classes)
lfpfilt = 1;
    % 0 = raw LFP (each window is only demeaned)
    % 1 = zero-phase Butterworth bandpass of lfp_band, on a padded stretch so the window edges are clean
lfp_band = [2 100]; %Hz
filt_pad_ms = 1000; %ms of extra data on each side for the filter to settle

%take out the evoked response first? (trial-class spectrum and channel-channel only, never trial-trial)
remove_erp = 0;
    % 0 = keep it (evoked + induced)
    % 1 = subtract each condition's mean trace from its trials (induced activity only)

%%%Spectrum details (1/f background + oscillation power above it, P2 window, for the rhythm trial classes)%%%
spec_fit_hz = [3 90]; %Hz, range the 1/f background is fit over (keep it inside lfp_band if lfpfilt = 1)
line_hz = [48 52]; %Hz, line noise left out of everything spectral (50 Hz mains). One row per band, e.g. [48 52; 98 102]
osc_hz = [3 45]; %Hz, where to look for each channel's oscillation band
band_hw = 2; %Hz, half width of that band (peak +/- band_hw)

%%%Trial classes (rhythmic response? P1 response?)%%%
%(rhythmic = the P2 oscillation power beats the same measure on a same-length pre-stim window, see Data Analysis: trial classes)
%the statistics always run twice: on every good trial (main result), then on the rhythmic trials only
%("given a rhythmic response", a conditional result)
rhythm_base_end_ms = -50; %ms, the pre-stim window ends here and is as long as P2_ms (-2700 to -50 ms)
rhythm_null_prct = 95; %a trial is rhythmic when its score beats this percentile of the pre-stim scores (~1 window per trial, so 99 is too noisy)
P1_ms = [75 350]; %ms post stimulus, P1 response window (same as the summary script)
p1_base_ms = 200; %ms just before the (real or fake) stimulus, the P1 is measured from its mean
fake_ms = -4400:350:-400; %ms, fake stimulus times in the pre-stim baseline for the P1 no-stim reference
p1_null_prct = 99; %a trial has a P1 response when its score beats this percentile of the fake no-stim scores
chan_z_min = 1; %a channel counts as oscillating / responding when its typical (median) trial z is at least this

%%%Shank alignment (heatmaps AND the shank-level statistics)%%%
%Which label's top shank is the centre column? (a ShankLabels score; several = one set of shank stats + heatmaps each)
shank_alignlabel = "Light";
    % [] = pick in a dialog (spon activity pre-selected)
    % has to be one of the shank scores you keep in the "Shank scores" dialog

%%%Statistics (across animals, in Fisher z)%%%
min_animals = 3; %fewest animals with both L and LW for a paired test across animals
shank_maxdepth = 3; %shank-level stats pool the top this-many kept channels of each shank (3 = the heatmap rows)

%%%Plotting details%%%
%trial class picture? (class counts per animal x condition, stacked bars)
plot_trialclass = 1;
    % 0 = no
    % 1 = yes
%trial viewer? (every trial of each file with its class, scroll with the keys: left/right = file, up/down = channel)
plot_trialview = 1;
    % 0 = no
    % 1 = yes
%per-animal channel maps of LW - L? (one figure per measure (trial corr, chan corr) x pair, one probe tile per animal with its shank scores on top)
plot_chanmaps = 1;
%channel x channel correlation matrices? (one figure, a slider steps through the animals x pairs)
plot_chanchan = 1;
%across-animal summary? (box and whiskers of L and LW per pair, each animal's points joined, one panel per measure x trial set)
plot_summary = 1;
%Want the ranked-shank summary heatmaps too?
heatplot = 1;
    % 0 = no heatmaps
    % 1 = your pairs (NNx_plotPairedCond_intensitycompare_multianimal: condis_L(i) vs condis_LW(i), one row each)
    % 2 = TTX layout (NNx_plotLWTTXCompare_multianimal: L/LW 8 with and without TTX)
    % (one heatmap figure each for trial corr and chan corr)
%Which two stimulus labels in the top row of the heatmaps (columns 2 and 3)? (also the shank-score lines of the channel maps)
heat_stimlabels = ["Light","Whisker"];
    % [] = pick 2 in a dialog
save_heatpng = 0; %1 = save the heatmaps as PNG (you'll get a file name box)
%save the per-trial table as a csv for R?
save_csv = 1;
    % 0 = no
    % 1 = yes (you'll get a file name box)
%save the figures?
plotsave = 0;

%%%nothing else to fill in%%%


%% Data PreProcessing: line up the conditions into L/LW pairs

%all conditions in one list, L first, and the labels the tables use
mice = string(mice); %string array, easier to compare
nmice = numel(mice);
condis = [condis_L condis_LW]; %all conditions, L first
ncond = numel(condis);
condi_L = "L"; %labels used in the tables and plots
condi_LW = "LW";

%make the pairs: 1st L with 1st LW and so on, or everything lumped into one pair if the lists differ in length
if numel(condis_L) == numel(condis_LW)
    pairnames = string(condis_L) + " vs " + string(condis_LW); %one pair per L/LW match
    npairs = numel(pairnames);
    grpconds = cell(npairs,2); %{pair x group} condition indices, group 1 = L, 2 = LW
    for j = 1:npairs
        grpconds{j,1} = j;
        grpconds{j,2} = numel(condis_L) + j;
    end
else
    pairnames = strjoin(string(condis_L),"+") + " vs " + strjoin(string(condis_LW),"+"); %everything lumped together
    npairs = 1;
    grpconds = {1:numel(condis_L), numel(condis_L) + (1:numel(condis_LW))};
end

%the other way round: for each condition, its pair and group
condpair = zeros(1,ncond); %which pair each condition is in
condgrp = zeros(1,ncond); %and which group (1 = L, 2 = LW)
for j = 1:npairs
    for g = 1:2
        condpair(grpconds{j,g}) = j;
        condgrp(grpconds{j,g}) = g;
    end
end

run_notes = strings(0,1); %problems for the report at the end


%% Data Extraction: pick the LFP files of each condition (all animals at once)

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
condiFileNum = cell(1,ncond); %per file, Nth file of that mouse in that condition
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
        condiFileNum{con}(file) = sum(condiFileMice{con} == m); %Nth file of this mouse in this condition
    end
end


%% Data Extraction: each animal's probe, channels, and shank labels (ProbeInfo)

%load each animal's ProbeInfo and find which of its probes is the region you asked for
pinfos = cell(1,nmice); %each animal's ProbeInfo
mouseProbe = zeros(1,nmice); %probe index used per animal
for m = 1:nmice
    pf = fullfile(probeinfo_dir, mice(m) + "-ProbeInfo.mat");
    if isfile(pf) == false
        error(['No ProbeInfo file for ' char(mice(m)) ': ' char(pf)])
    end
    pinfo = load(pf,'ProbeInfo');
    pinfos{m} = pinfo.ProbeInfo;
    prb = find(strcmp(string(pinfos{m}.Areas), region));
    if isempty(prb) %region can also be a probe number
        prb = str2double(region);
    end
    if numel(prb) ~= 1 || isnan(prb)
        error([char(mice(m)) ': region "' char(region) '" does not pick exactly one probe in ProbeInfo.Areas'])
    end
    mouseProbe(m) = prb;
end
clear pinfo

%which shank scores are there? (ShankLabels fields with one number per shank) -> ShankRank_<score> columns
scorenames = strings(1,0);
for m = 1:nmice
    SL = [];
    if isfield(pinfos{m},'ShankLabels') && numel(pinfos{m}.ShankLabels) >= mouseProbe(m)
        SL = pinfos{m}.ShankLabels{mouseProbe(m)};
    end
    if isstruct(SL)
        nshank = size(pinfos{m}.ProbeMaps{mouseProbe(m)},2);
        fn = fieldnames(SL);
        for f = 1:numel(fn)
            if isnumeric(SL.(fn{f})) && numel(SL.(fn{f})) == nshank
                scorenames(end+1) = string(fn{f}); %#ok<SAGROW>
            end
        end
    end
end
scorenames = unique(scorenames,'stable');

%pick which of those scores become ShankRank_ columns (all pre-selected)
shankscore_use = strings(1,0);
if isempty(scorenames) == false
    [sel,ok] = listdlg('ListString',cellstr(scorenames),'SelectionMode','multiple','Name','Shank scores', ...
        'PromptString','Shank scores to add as ShankRank_ columns (for the heatmaps):','ListSize',[350 200], ...
        'InitialValue',1:numel(scorenames));
    if ok == 1
        shankscore_use = scorenames(sel);
    end
end
rankcols = matlab.lang.makeValidName("ShankRank_" + shankscore_use);

%which label's top shank is the centre column? (shank-level stats and heatmaps) from the setup, or pick it here
if isempty(shank_alignlabel)
    firstpick = find(rankcols == "ShankRank_SponActivity",1); %spon activity ranking pre-selected
    if isempty(firstpick)
        firstpick = 1;
    end
    [sel,~] = listdlg('ListString',cellstr(rankcols),'SelectionMode','multiple','Name','Shank alignment', ...
        'PromptString','Centre the shanks on the top shank of which label(s)?','ListSize',[300 150], ...
        'InitialValue',firstpick);
    alignlabels = rankcols(sel);
else
    alignlabels = "ShankRank_" + erase(string(shank_alignlabel),"ShankRank_"); %[1 x labels] same names as the rankcols
end
if all(ismember(alignlabels, rankcols)) == false
    error(['Alignment label(s) ' char(strjoin(setdiff(alignlabels,rankcols),', ')) ' not among the kept shank scores (keep them in the Shank scores dialog)'])
end

%kept channels per animal (probe minus Ch_Remove), where they sit, and their shank ranks
chanlist = cell(1,nmice); %column of kept raw channel IDs (sorted)
chrow = cell(1,nmice); %ProbeMaps row of each kept channel
chshank = cell(1,nmice); %ProbeMaps column (shank)
chdepth = cell(1,nmice); %position among the shank's kept channels, 1 = top
chorder = cell(1,nmice); %channel order shank by shank, top to bottom (for the channel x channel plots)
chrank = cell(1,nmice); %[channels x shank scores] rank of the channel's shank, 1 = highest score
for m = 1:nmice
    prb = mouseProbe(m);
    pmap = pinfos{m}.ProbeMaps{prb}; %[rows x shanks] raw channel IDs, 0 = no site
    chremove = [];
    if numel(pinfos{m}.Ch_Remove) >= prb
        chremove = pinfos{m}.Ch_Remove{prb};
    end
    chanlist{m} = setdiff(nonzeros(pmap), chremove(:)); %sorted column of raw channel IDs

    %kept channels numbered 1..n from the top of each shank (same as the summary script)
    depthmap = nan(size(pmap));
    for s = 1:size(pmap,2)
        kept = pmap(:,s) > 0 & ismember(pmap(:,s), chremove) == false;
        depthmap(kept,s) = 1:nnz(kept);
    end

    nch = numel(chanlist{m});
    chrow{m} = zeros(nch,1);
    chshank{m} = zeros(nch,1);
    for ch = 1:nch
        [chrow{m}(ch), chshank{m}(ch)] = find(pmap == chanlist{m}(ch)); %where this channel sits on the probe
    end
    chdepth{m} = depthmap(sub2ind(size(pmap), chrow{m}, chshank{m}));
    [~,chorder{m}] = sortrows([chshank{m} chrow{m}]);

    %shank ranks: highest score = 1, NaN score -> NaN rank, ties -> lower shank number first
    chrank{m} = nan(nch,numel(shankscore_use));
    SL = [];
    if isfield(pinfos{m},'ShankLabels') && numel(pinfos{m}.ShankLabels) >= prb
        SL = pinfos{m}.ShankLabels{prb};
    end
    for k = 1:numel(shankscore_use)
        sname = char(shankscore_use(k));
        if isstruct(SL) && isfield(SL, sname) && isnumeric(SL.(sname)) && numel(SL.(sname)) == size(pmap,2)
            score = double(SL.(sname));
            shankrank = nan(1,numel(score));
            valid = find(isnan(score) == false);
            [~,ord] = sort(score(valid),'descend');
            shankrank(valid(ord)) = 1:numel(valid);
            chrank{m}(:,k) = shankrank(chshank{m})';
        else
            run_notes(end+1) = mice(m) + ": no ShankLabels." + shankscore_use(k) + ", its ShankRank column is NaN"; %#ok<SAGROW>
        end
    end
end
clear SL


%% Data Extraction: load the good trials of every file

%only the stretch both windows need is kept (plus padding for the filter while filtering)
keep_ms = min(P2_ms(1),corr_ms(1)) : max(P2_ms(2),corr_ms(2)); %ms post stimulus kept in lfp
P2idx = find(keep_ms >= P2_ms(1) & keep_ms <= P2_ms(2)); %P2 window within keep_ms
corridx = find(keep_ms >= corr_ms(1) & keep_ms <= corr_ms(2)); %correlation window within keep_ms

if lfpfilt == 1
    pad = filt_pad_ms; %samples = ms at 1 kHz
    [z,p,k] = butter(2, lfp_band/(1000/2), 'bandpass'); %2nd order per edge, as the summary script
    [lfp_sos,lfp_g] = zp2sos(z,p,k); %second-order sections, stable at low cutoffs
else
    pad = 0;
end
loadsamp = 1:(stim_onset + keep_ms(end) + pad); %from the start of the trial (pre-stim baseline, for the trial classes) to the end of the windows + padding
t_load = loadsamp - stim_onset; %ms of each loaded sample
inkeep = find(t_load >= keep_ms(1) & t_load <= keep_ms(end)); %where keep_ms sits inside loadsamp
nP2 = numel(P2idx); %samples (ms) in the P2 window
inbase = find(t_load > rhythm_base_end_ms - nP2 & t_load <= rhythm_base_end_ms); %pre-stim window as long as P2 (rhythm reference)
inp1 = find(t_load >= P1_ms(1) & t_load <= P1_ms(2)); %P1 window
inp1base = find(t_load > -p1_base_ms & t_load <= 0); %just before the stimulus
nfake = numel(fake_ms);
%(the earliest fake P1 windows start ~400 ms into the trial, inside the filter's settling stretch; the 2 Hz
%highpass settles in ~0.1 s, so that's fine)

lfp = cell(nmice,ncond); %{animal x condition} [trials x keep_ms x kept channels], uV, single
lfp_base = cell(nmice,ncond); %{animal x condition} [trials x nP2 x kept channels] pre-stim window, uV, single
p1w = cell(nmice,ncond); %{animal x condition} [trials x P1 samples x kept channels] P1 minus the mean just before the stimulus
p1fake = cell(nmice,ncond); %{animal x condition} [(trials*fake windows) x P1 samples x kept channels] the same at the fake times
trinfo = cell(nmice,ncond); %{animal x condition} [trials x 2] Condition_FileNum, Trial
filesused = strings(0,4); %animal, condition, file, trials left out by tr_conditional_use (for the report)

tic
for con = 1:ncond
    for file = 1:numel(superCondis_dir{con})
        m = condiFileMice{con}(file);
        [~,fname] = fileparts(superCondis_dir{con}{file});
        disp(['Loading: ' condis{con} ', ' fname])
        d = load(superCondis_dir{con}{file},'stim_lfp_stimchunks','tr_keep','tr_remove');
        if numel(d.tr_remove) ~= numel(d.tr_keep)
            error([fname ': tr_remove is not a 0/1 mask over tr_keep (old format). Run the file through NNx_TrialRemove_Conditional first'])
        end
        if loadsamp(1) < 1 || loadsamp(end) > size(d.stim_lfp_stimchunks,2)
            error([fname ': the windows + filter padding run off the end of the trials (' num2str(size(d.stim_lfp_stimchunks,2)) ' samples)'])
        end
        trs = d.tr_keep(d.tr_remove == 0); %good trials
        trs = trs(:);
        %leave out the trials flagged under tr_conditional_use (TrialIdx = tr_keep values, NaN = evaluated, none flagged)
        nexcl = 0;
        if isempty(tr_conditional_use) == false
            if any(strcmp(who('-file',superCondis_dir{con}{file}),'tr_remove_conditional'))
                tc = load(superCondis_dir{con}{file},'tr_remove_conditional');
                tc = tc.tr_remove_conditional;
            else
                tc = table('Size',[0,2],'VariableTypes',{'string','double'},'VariableNames',{'Name','TrialIdx'});
            end
            for k = 1:numel(tr_conditional_use)
                namerows = strcmp(tc.Name, tr_conditional_use{k});
                if any(namerows) == false
                    run_notes(end+1) = string(fname) + ": never evaluated for " + tr_conditional_use{k} + ", none of its trials left out"; %#ok<SAGROW>
                    continue
                end
                flagged = ismember(trs, tc.TrialIdx(namerows));
                nexcl = nexcl + sum(flagged);
                trs = trs(flagged == false);
            end
        end
        dat = d.stim_lfp_stimchunks(trs, loadsamp, chanlist{m}); %[good trials x samples x kept channels]
        clear d

        [ntr,nsamp,nch] = size(dat);
        if lfpfilt == 1
            X = reshape(permute(dat,[2 1 3]), nsamp, []); %[samples x (trials*channels)], filtfilt works down columns
            X = filtfilt(lfp_sos, lfp_g, X); %zero phase
            dat = permute(reshape(X, nsamp, ntr, nch), [2 1 3]); %back to [trials x samples x channels]
            clear X
        end

        lfp{m,con} = cat(1, lfp{m,con}, single(dat(:,inkeep,:))); %pool the files of the same animal + condition
        lfp_base{m,con} = cat(1, lfp_base{m,con}, single(dat(:,inbase,:)));
        p1w{m,con} = cat(1, p1w{m,con}, single(dat(:,inp1,:) - mean(dat(:,inp1base,:),2)));
        nf = zeros(ntr,nfake,numel(inp1),nch,'single'); %[trials x fake windows x P1 samples x channels]
        for f = 1:nfake
            fw = t_load >= fake_ms(f) + P1_ms(1) & t_load <= fake_ms(f) + P1_ms(2); %fake P1 window
            fb = t_load > fake_ms(f) - p1_base_ms & t_load <= fake_ms(f); %and just before it
            nf(:,f,:,:) = reshape(dat(:,fw,:) - mean(dat(:,fb,:),2), ntr, 1, numel(inp1), nch);
        end
        p1fake{m,con} = cat(1, p1fake{m,con}, reshape(nf, [], numel(inp1), nch));
        clear nf
        trinfo{m,con} = cat(1, trinfo{m,con}, [repmat(condiFileNum{con}(file),numel(trs),1) trs]);
        filesused(end+1,:) = [mice(m) string(condis{con}) string(superCondis_dir{con}{file}) string(nexcl)]; %#ok<SAGROW>
        clear dat
    end
end
elapsed_time = toc;
fprintf('loading execution time: %.2f seconds\n', elapsed_time);

%trial counts, and animals missing a condition
ntrials = zeros(nmice,ncond); %[animals x conditions]
for m = 1:nmice
    for con = 1:ncond
        ntrials(m,con) = size(lfp{m,con},1);
        if ntrials(m,con) == 0
            run_notes(end+1) = mice(m) + ": no trials for " + string(condis{con}); %#ok<SAGROW>
        end
    end
end

%induced-only version for the autocorrelation and channel-channel parts (remove_erp = 1)
if remove_erp == 1
    lfp_ind = cell(nmice,ncond);
    for m = 1:nmice
        for con = 1:ncond
            if ntrials(m,con) > 0
                lfp_ind{m,con} = lfp{m,con} - mean(lfp{m,con},1); %each trial minus the condition's mean trace
            end
        end
    end
else
    lfp_ind = lfp; %same data (no copy is made unless one gets changed)
end


%% Data Analysis: spectrum of every trial (P2 + a same-length pre-stim window), 1/f background, oscillation power

%An oscillation is a bump in the power spectrum sitting on the smooth 1/f background. The background gets
%fit with the knee model (like FOOOF: log10 power = b - log10(k + f^exponent)), first on every point, then
%again on only the points at or under that first fit, so the bumps don't drag it up. Oscillation power =
%how far the spectrum sits above the background, in dB. A change in the background's slope goes into the
%exponent instead of faking a rhythm.
%Each channel gets ONE band per pair: the biggest bump of L + LW pooled (picked without knowing which trial
%is which), peak +/- band_hw. L and LW trials are both measured in that same band.
%The same is done on a pre-stim window as long as P2 (ending at rhythm_base_end_ms), so each trial's rhythm can be
%held up against what the channel does before any stimulus (Data Analysis: trial classes). Uses EVERY good trial;
%the spectrum only feeds the trial classes
disp('Spectrum: fitting the 1/f background of every trial and channel (P2 and pre-stim)')
tic
spec_win = 1000; %samples (= ms) per Welch segment -> 1 Hz steps, 4 half-overlapping segments in the P2 window
[~,spec_f] = pwelch(zeros(nP2,1),hann(spec_win),spec_win/2,spec_win,1000); %frequencies, Hz
if lfpfilt == 1
    filtpow = abs(lfp_g * freqz(lfp_sos,spec_f,1000)).^4; %power the bandpass took (filtfilt runs it twice -> |H|^4), divided back out below
else
    filtpow = ones(size(spec_f));
end
notline = true(size(spec_f)); %leave the line noise out
for i = 1:size(line_hz,1)
    notline(spec_f >= line_hz(i,1) & spec_f <= line_hz(i,2)) = false;
end
fsel = find(spec_f >= spec_fit_hz(1) & spec_f <= spec_fit_hz(2) & notline); %rows of spec_f the background is fit on
fitf = spec_f(fsel); %Hz
nfit = numel(fitf);
oscm = fitf >= osc_hz(1) & fitf <= osc_hz(2); %where to look for each channel's band (within fitf)
fosc = fitf(oscm);
iline = find(abs(spec_f - mean(line_hz(1,:))) < 0.5); %line frequency bin (50 Hz)
nbline = abs(spec_f - spec_f(iline)) >= 3 & abs(spec_f - spec_f(iline)) <= 6; %its neighbours, 3-6 Hz either side

%every trial's spectrum, P2 and pre-stim
specP = cell(nmice,ncond); %{animal x condition} [trials x fitf x channels] log10 P2 power, filter gain divided out
specPbase = cell(nmice,ncond); %{animal x condition} [trials x fitf x channels] the same for the pre-stim window
linedb = cell(nmice,ncond); %{animal x condition} [trials x channels] line-noise spike over its neighbours, dB
for m = 1:nmice
    nch = numel(chanlist{m});
    for con = 1:ncond
        if ntrials(m,con) == 0
            continue
        end
        specP{m,con} = zeros(ntrials(m,con),nfit,nch,'single');
        specPbase{m,con} = zeros(ntrials(m,con),nfit,nch,'single');
        linedb{m,con} = zeros(ntrials(m,con),nch);
        for ch = 1:nch
            x = double(lfp_ind{m,con}(:,P2idx,ch))'; %[P2 samples x trials], pwelch works down columns
            x = x - mean(x,1); %demean each trial's window
            Pw = pwelch(x,hann(spec_win),spec_win/2,spec_win,1000) ./ filtpow; %[freqs x trials]
            specP{m,con}(:,:,ch) = log10(Pw(fsel,:))';
            linedb{m,con}(:,ch) = 10*log10(Pw(iline,:) ./ mean(Pw(nbline,:),1))';
            x = double(lfp_base{m,con}(:,:,ch))'; %same for the pre-stim window
            x = x - mean(x,1);
            Pw = pwelch(x,hann(spec_win),spec_win/2,spec_win,1000) ./ filtpow;
            specPbase{m,con}(:,:,ch) = log10(Pw(fsel,:))';
        end
    end
end

%L + LW pooled spectrum of each channel (every trial of the pair), for the shared band. Mean in power, then log
specpool = cell(nmice,npairs); %{animal x pair} [channels x fitf] log10 power
for m = 1:nmice
    for j = 1:npairs
        if sum(ntrials(m,grpconds{j,1})) == 0 || sum(ntrials(m,grpconds{j,2})) == 0 %pair is missing L or LW
            continue
        end
        S = cat(1, specP{m,[grpconds{j,:}]}); %[trials of the pair x fitf x channels]
        specpool{m,j} = log10(reshape(mean(10.^double(S),1),nfit,[]))';
    end
end
clear S

%the background fit, written once so every fit uses the very same steps. q = [b sqrt(k) exponent], k = q(2)^2 >= 0
apmodel = @(q,f) q(1) - log10(q(2)^2 + f.^q(3)); %knee 1/f model, log10 power
fitopts = optimset('Display','off','MaxFunEvals',3000,'MaxIter',3000);
apfit1 = @(lp,q0) fminsearch(@(q) sum((lp - apmodel(q,fitf)).^2), q0, fitopts); %fit every point
aprefit = @(lp,q1) fminsearch(@(q) sum((lp - apmodel(q,fitf)).^2 .* (lp - apmodel(q1,fitf) <= 0)), q1, fitopts); %refit on the points on or under the first fit q1
apstart = @(c,lp) [lp(end) + log10(8^(-c(1)) + fitf(end)^(-c(1))), sqrt(8^(-c(1))), -c(1)]; %start from a straight line (c = polyfit of log-log): knee at 8 Hz, top end lined up

%pooled fits first (straight-line start)
appq_pool = cell(nmice,npairs); %{animal x pair} [channels x 3]
for m = 1:nmice
    for j = 1:npairs
        if isempty(specpool{m,j})
            continue
        end
        appq_pool{m,j} = nan(size(specpool{m,j},1),3);
        for ch = 1:size(specpool{m,j},1)
            lp = specpool{m,j}(ch,:)'; %log10 power of this spectrum
            if all(isfinite(lp)) %flat channels stay NaN
                appq_pool{m,j}(ch,:) = aprefit(lp, apfit1(lp, apstart(polyfit(log10(fitf),lp,1),lp)));
            end
        end
    end
end

%then every trial, P2 and pre-stim (started from its channel's pooled fit, so they settle fast)
appq_tr = cell(nmice,ncond); %{animal x condition} [trials x channels x 3] P2 fits
appq_trbase = cell(nmice,ncond); %{animal x condition} [trials x channels x 3] pre-stim fits
for m = 1:nmice
    nch = numel(chanlist{m});
    for con = 1:ncond
        if ntrials(m,con) == 0 || isempty(appq_pool{m,condpair(con)})
            continue
        end
        for kind = 1:2
            if kind == 1
                S = specP{m,con};
            else
                S = specPbase{m,con};
            end
            Q = nan(ntrials(m,con),nch,3);
            for ch = 1:nch
                q0 = appq_pool{m,condpair(con)}(ch,:);
                if isnan(q0(1))
                    continue
                end
                for tr = 1:ntrials(m,con)
                    lp = double(S(tr,:,ch))';
                    if all(isfinite(lp))
                        Q(tr,ch,:) = aprefit(lp, apfit1(lp,q0));
                    end
                end
            end
            if kind == 1
                appq_tr{m,con} = Q;
            else
                appq_trbase{m,con} = Q;
            end
        end
    end
end
clear S Q

%each channel's shared band (biggest bump of the pooled spectrum above its background)
specband = cell(nmice,npairs); %{animal x pair} [channels x 1] centre of each channel's shared band, Hz
for m = 1:nmice
    for j = 1:npairs
        if isempty(appq_pool{m,j})
            continue
        end
        specband{m,j} = nan(numel(chanlist{m}),1);
        for ch = 1:numel(chanlist{m})
            if isnan(appq_pool{m,j}(ch,1)) == false
                r = specpool{m,j}(ch,:)' - apmodel(appq_pool{m,j}(ch,:),fitf); %pooled spectrum above its background
                ro = r(oscm);
                [~,im] = max(ro);
                specband{m,j}(ch) = fosc(im);
            end
        end
        if any(specband{m,j} == fosc(1) | specband{m,j} == fosc(end))
            run_notes(end+1) = mice(m) + ", " + pairnames(j) + ": " + sum(specband{m,j} == fosc(1) | specband{m,j} == fosc(end)) + ...
                " channels have their spectrum band at the edge of osc_hz (no real bump?)"; %#ok<SAGROW>
        end
    end
end

%every trial's oscillation power in its channel's shared band, P2 and pre-stim (dB above the trial's own background)
oscP2 = cell(nmice,ncond); %{animal x condition} [trials x channels] dB
oscBase = cell(nmice,ncond); %{animal x condition} [trials x channels] dB
for m = 1:nmice
    nch = numel(chanlist{m});
    for con = 1:ncond
        if isempty(appq_tr{m,con})
            continue
        end
        j = condpair(con);
        oscP2{m,con} = nan(ntrials(m,con),nch);
        oscBase{m,con} = nan(ntrials(m,con),nch);
        for ch = 1:nch
            inband = abs(fitf - specband{m,j}(ch)) <= band_hw; %all false (-> NaN) if the channel has no band
            for tr = 1:ntrials(m,con)
                q = reshape(appq_tr{m,con}(tr,ch,:),1,3);
                if isnan(q(1)) == false
                    oscP2{m,con}(tr,ch) = 10*mean(double(specP{m,con}(tr,inband,ch))' - apmodel(q,fitf(inband)));
                end
                q = reshape(appq_trbase{m,con}(tr,ch,:),1,3);
                if isnan(q(1)) == false
                    oscBase{m,con}(tr,ch) = 10*mean(double(specPbase{m,con}(tr,inband,ch))' - apmodel(q,fitf(inband)));
                end
            end
        end
    end
end
clear specPbase
elapsed_time = toc;
fprintf('Spectrum execution time: %.2f seconds\n', elapsed_time);


%% Data Analysis: P1 response of each trial (template match vs fake no-stim windows)

%Does the trial have a P1 response at all? Each channel's P1 (P1_ms, minus the mean of the p1_base_ms before the
%stimulus) is held up against that channel's average P1 waveform (the template), made from the animal's OTHER
%trials (all its loaded conditions pooled, so the trial can't match itself). The same is done at fake stimulus
%times in the pre-stim baseline (fake_ms): how well the template matches when nothing happened. It's the SHAPE
%that counts: a big spontaneous event only lines up with the template by chance (either sign), whereas just
%counting big deflections got fooled by probe-wide spontaneous events. Matches are in units of the no-stim
%spread (z); responsive channels = typical (median) trial z >= chan_z_min; trial score = mean z over them;
%P1 response = beats p1_null_prct of the fake windows' scores
disp('P1: matching every trial to its channels'' P1 templates')
tic
p1score = cell(nmice,ncond); %{animal x condition} [trials x 1] mean template z over the responsive channels
p1resp = cell(nmice,ncond); %{animal x condition} [trials x 1] true = P1 response
p1null = cell(1,nmice); %{animal} [fake windows x 1] the same score on the fake no-stim windows
p1thr = nan(1,nmice); %p1_null_prct of p1null
p1chans = cell(1,nmice); %{animal} [channels x 1] true = responsive channel
for m = 1:nmice
    cs = find(ntrials(m,:) > 0);
    for con = cs
        p1score{m,con} = nan(ntrials(m,con),1);
        p1resp{m,con} = false(ntrials(m,con),1);
    end
    if isempty(cs)
        continue
    end
    nch = numel(chanlist{m});
    W = double(cat(1, p1w{m,cs})); %[all the animal's trials x P1 samples x channels]
    Fk = double(cat(1, p1fake{m,cs})); %[all its fake windows x P1 samples x channels]
    Wsum = sum(W,1); %for the leave-one-out templates
    z = zeros(size(W,1),nch); %[trials x channels]
    zn = zeros(size(Fk,1),nch); %[fake windows x channels]
    for ch = 1:nch
        tm = Wsum(1,:,ch); %template from every trial, for the fake windows
        nproj = Fk(:,:,ch) * (tm / norm(tm))'; %[fake windows x 1]
        tmloo = Wsum(1,:,ch) - W(:,:,ch); %[trials x P1 samples] each trial's template without itself
        proj = sum(W(:,:,ch) .* tmloo, 2) ./ vecnorm(tmloo,2,2); %[trials x 1]
        z(:,ch) = proj / std(nproj); %in units of the no-stim spread
        zn(:,ch) = nproj / std(nproj);
    end
    p1chans{m} = median(z,1)' >= chan_z_min;
    if any(p1chans{m}) == false
        run_notes(end+1) = mice(m) + ": no channel with a typical P1 z >= chan_z_min, no P1 responses called"; %#ok<SAGROW>
        continue
    end
    sc = mean(z(:,p1chans{m}),2);
    p1null{m} = mean(zn(:,p1chans{m}),2);
    p1thr(m) = prctile(p1null{m}, p1_null_prct);
    %back to the conditions (same order they were stacked in)
    row = 0;
    for con = cs
        idx = row + (1:ntrials(m,con));
        p1score{m,con} = sc(idx);
        p1resp{m,con} = sc(idx) > p1thr(m);
        row = row + ntrials(m,con);
    end
end
clear p1w p1fake W Fk Wsum tmloo
elapsed_time = toc;
fprintf('P1 execution time: %.2f seconds\n', elapsed_time);


%% Data Analysis: trial classes (rhythmic response? P1 response?)

%Rhythmic RESPONSE: per animal x pair, each channel's P2 oscillation power (oscP2) in z units of its pre-stim
%oscillation power (oscBase: same band, same window length, all the pair's L and LW trials pooled). Oscillating
%channels = typical (median) trial z >= chan_z_min, L + LW pooled. Trial score = mean z over them. The same score
%on every pre-stim window is the no-stimulus reference: a trial is rhythmic when it beats rhythm_null_prct of those
rhythmscore = cell(nmice,ncond); %{animal x condition} [trials x 1] mean z over the oscillating channels
rhythmic = cell(nmice,ncond); %{animal x condition} [trials x 1] true = rhythmic response
rhythmnull = cell(nmice,npairs); %{animal x pair} [pre-stim windows x 1] the same score on the pre-stim windows
rhythmthr = nan(nmice,npairs); %rhythm_null_prct of rhythmnull
oscchans = cell(nmice,npairs); %{animal x pair} [channels x 1] true = oscillating channel
for m = 1:nmice
    for con = find(ntrials(m,:) > 0)
        rhythmscore{m,con} = nan(ntrials(m,con),1);
        rhythmic{m,con} = false(ntrials(m,con),1);
    end
    for j = 1:npairs
        if isempty(appq_pool{m,j}) %pair is missing L or LW
            continue
        end
        cs = [grpconds{j,:}];
        cs = cs(ntrials(m,cs) > 0);
        A = cat(1, oscP2{m,cs}); %[trials of the pair x channels] dB, P2
        B = cat(1, oscBase{m,cs}); %[trials of the pair x channels] dB, pre-stim
        mu = mean(B,1,'omitnan');
        sd = std(B,0,1,'omitnan');
        zA = (A - mu) ./ sd; %P2 in pre-stim z units
        zB = (B - mu) ./ sd;
        oscchans{m,j} = median(zA,1,'omitnan')' >= chan_z_min;
        if any(oscchans{m,j}) == false
            run_notes(end+1) = mice(m) + ", " + pairnames(j) + ": no channel whose P2 rhythm typically beats its pre-stim by chan_z_min, no rhythmic trials"; %#ok<SAGROW>
            continue
        end
        sc = mean(zA(:,oscchans{m,j}),2,'omitnan');
        rhythmnull{m,j} = mean(zB(:,oscchans{m,j}),2,'omitnan');
        rhythmthr(m,j) = prctile(rhythmnull{m,j}, rhythm_null_prct);
        row = 0;
        for con = cs
            idx = row + (1:ntrials(m,con));
            rhythmscore{m,con} = sc(idx);
            rhythmic{m,con} = sc(idx) > rhythmthr(m,j);
            row = row + ntrials(m,con);
        end
    end
end
clear A B zA zB

%one row per good trial (all of them, before the filter): which class is it?
classnames = ["Rhythmic+P1","Rhythmic only","P1 only","Neither"];
tc_an = strings(0,1); tc_cn = strings(0,1); tc_lvslw = strings(0,1); tc_pair = strings(0,1);
tc_fnum = []; tc_tr = []; tc_p1s = []; tc_p1 = []; tc_rs = []; tc_rh = [];
for m = 1:nmice
    for con = find(ntrials(m,:) > 0)
        n = ntrials(m,con);
        tc_an = [tc_an; repmat(mice(m),n,1)]; %#ok<AGROW>
        tc_cn = [tc_cn; repmat(string(condis{con}),n,1)]; %#ok<AGROW>
        if condgrp(con) == 1
            tc_lvslw = [tc_lvslw; repmat(condi_L,n,1)]; %#ok<AGROW>
        else
            tc_lvslw = [tc_lvslw; repmat(condi_LW,n,1)]; %#ok<AGROW>
        end
        tc_pair = [tc_pair; repmat(pairnames(condpair(con)),n,1)]; %#ok<AGROW>
        tc_fnum = [tc_fnum; trinfo{m,con}(:,1)]; %#ok<AGROW>
        tc_tr = [tc_tr; trinfo{m,con}(:,2)]; %#ok<AGROW>
        tc_p1s = [tc_p1s; p1score{m,con}]; %#ok<AGROW>
        tc_p1 = [tc_p1; p1resp{m,con}]; %#ok<AGROW>
        tc_rs = [tc_rs; rhythmscore{m,con}]; %#ok<AGROW>
        tc_rh = [tc_rh; rhythmic{m,con}]; %#ok<AGROW>
    end
end
tc_class = classnames(1 + 2*(tc_rh == 0) + (tc_p1 == 0))'; %rhythmic+P1, rhythmic only, P1 only, neither
trialclass = table(tc_an,tc_cn,tc_fnum,tc_tr,tc_lvslw,tc_pair,tc_p1s,double(tc_p1),tc_rs,double(tc_rh),tc_class, ...
    'VariableNames',["Animal_Name","Condition_Name","Condition_FileNum","Trial","LvsLW","Pair","P1_Score","P1_Resp", ...
    "Rhythm_Score","Rhythmic","TrialClass"]);
clear tc_an tc_cn tc_lvslw tc_pair tc_fnum tc_tr tc_p1s tc_p1 tc_rs tc_rh tc_class

%L vs LW: how often rhythmic, out of all trials and out of the P1-response trials only (the second one doesn't
%care how often the animal responds at all). Fisher exact per animal x pair
sk_pair = strings(0,1); sk_animal = strings(0,1); sk_counts = zeros(0,10);
sk_pRall = []; sk_pRp1 = [];
for j = 1:npairs
    for m = 1:nmice
        rows = trialclass.Animal_Name == mice(m) & trialclass.Pair == pairnames(j);
        isL = trialclass.LvsLW(rows) == condi_L;
        rh = trialclass.Rhythmic(rows) == 1;
        p1 = trialclass.P1_Resp(rows) == 1;
        if any(isL) == false || all(isL)
            continue
        end
        %counts: n, rhythmic, P1, both, neither, for L then LW
        cL = [sum(isL) sum(rh & isL) sum(p1 & isL) sum(rh & p1 & isL) sum(~rh & ~p1 & isL)];
        cLW = [sum(~isL) sum(rh & ~isL) sum(p1 & ~isL) sum(rh & p1 & ~isL) sum(~rh & ~p1 & ~isL)];
        sk_pair(end+1,1) = pairnames(j); %#ok<SAGROW>
        sk_animal(end+1,1) = mice(m); %#ok<SAGROW>
        sk_counts(end+1,:) = [cL cLW]; %#ok<SAGROW>
        [~,sk_pRall(end+1,1)] = fishertest([cL(2) cL(1)-cL(2); cLW(2) cLW(1)-cLW(2)]); %#ok<SAGROW> rhythmic out of all trials
        sk_pRp1(end+1,1) = NaN; %#ok<SAGROW>
        if cL(3) > 0 && cLW(3) > 0
            [~,sk_pRp1(end)] = fishertest([cL(4) cL(3)-cL(4); cLW(4) cLW(3)-cLW(4)]); %rhythmic out of the P1-response trials
        end
    end
end
stats_class = table(sk_pair,sk_animal,sk_counts(:,1),sk_counts(:,6),sk_counts(:,2),sk_counts(:,7),sk_counts(:,3),sk_counts(:,8), ...
    sk_counts(:,4),sk_counts(:,9),sk_counts(:,5),sk_counts(:,10), ...
    round(100*sk_counts(:,2)./sk_counts(:,1),1),round(100*sk_counts(:,7)./sk_counts(:,6),1),sk_pRall, ...
    round(100*sk_counts(:,4)./sk_counts(:,3),1),round(100*sk_counts(:,9)./sk_counts(:,8),1),sk_pRp1, ...
    'VariableNames',["Pair","Animal_Name","n_L","n_LW","nRhythmic_L","nRhythmic_LW","nP1_L","nP1_LW","nBoth_L","nBoth_LW", ...
    "nNeither_L","nNeither_LW","pctRhythmic_L","pctRhythmic_LW","p_fisher_rhythmic","pctRhythmicOfP1_L","pctRhythmicOfP1_LW", ...
    "p_fisher_rhythmicOfP1"]);
clear sk_pair sk_animal sk_counts sk_pRall sk_pRp1

%across animals (>= 2): rhythmic or not on the P1-response trials, logistic mixed model with animal as random effect
gl_pair = strings(0,1); gl_nan = []; gl_ntr = []; gl_or = []; gl_lo = []; gl_hi = []; gl_p = [];
for j = 1:npairs
    T = trialclass(trialclass.Pair == pairnames(j) & trialclass.P1_Resp == 1, :);
    if numel(unique(T.Animal_Name)) < 2 || numel(unique(T.Rhythmic)) < 2 || numel(unique(T.LvsLW)) < 2
        continue
    end
    T.Cond = categorical(T.LvsLW,[condi_L condi_LW]); %L is the reference
    T.Animal = categorical(T.Animal_Name);
    glm = fitglme(T,'Rhythmic ~ Cond + (1|Animal)','Distribution','Binomial');
    [~,~,fe] = fixedEffects(glm);
    row = strcmp(fe.Name,['Cond_' char(condi_LW)]);
    gl_pair(end+1,1) = pairnames(j); %#ok<SAGROW>
    gl_nan(end+1,1) = numel(unique(T.Animal_Name)); %#ok<SAGROW>
    gl_ntr(end+1,1) = height(T); %#ok<SAGROW>
    gl_or(end+1,1) = exp(fe.Estimate(row)); %#ok<SAGROW> odds ratio LW / L
    gl_lo(end+1,1) = exp(fe.Lower(row)); %#ok<SAGROW>
    gl_hi(end+1,1) = exp(fe.Upper(row)); %#ok<SAGROW>
    gl_p(end+1,1) = fe.pValue(row); %#ok<SAGROW>
end
stats_class_glme = table(gl_pair,gl_nan,gl_ntr,gl_or,gl_lo,gl_hi,gl_p, ...
    'VariableNames',["Pair","n_animals","n_P1trials","OddsRatio_LWvsL","OR_CIlo","OR_CIhi","p"]);
clear gl_pair gl_nan gl_ntr gl_or gl_lo gl_hi gl_p T

%good trials per animal x condition, kept for the report (every good trial is analyzed now, no filter)
ntrials_all = ntrials; %[animals x conditions]

%the spectrum numbers only fed the trial classes, so free that memory
clear specP appq_tr appq_trbase oscP2 oscBase


%% Data Analysis: trial-to-trial correlation within each channel (corr_ms window)

%For each animal x pair x channel, every trial is correlated with every other trial (L and LW stacked, one corr call).
%A trial's value = its mean Fisher z with the other trials of its own group (L or LW), worked out for two trial sets:
%   tcz:    against every other good trial of its group (main set)
%   tcz_rh: rhythmic trials only, against the other rhythmic trials of its group (conditional set; NaN otherwise)
%Every trial of a group has the same number of partners, so the mean of these over a group's trials is the mean
%over all its trial pairs: channel and animal numbers later are plain means of tcz. Not ERP-removed, so this
%measures how alike (time-locked) the trials are
disp('TrialCorr: correlating trials with each other')
tic
tcz = cell(nmice,ncond); %{animal x condition} [trials x channels] mean z with the other trials of the group
tcz_rh = cell(nmice,ncond); %{animal x condition} [trials x channels] the same within the rhythmic trials, NaN for the others
for m = 1:nmice
    nch = numel(chanlist{m});

    %start every condition as NaN, so pairs that can't be done stay NaN
    for con = 1:ncond
        tcz{m,con} = nan(ntrials(m,con),nch);
        tcz_rh{m,con} = nan(ntrials(m,con),nch);
    end

    for j = 1:npairs
        cs = [grpconds{j,1} grpconds{j,2}];
        if sum(ntrials(m,grpconds{j,1})) < 2 || sum(ntrials(m,grpconds{j,2})) < 2
            run_notes(end+1) = mice(m) + ", " + pairnames(j) + ": fewer than 2 trials in L or LW, no trial-trial correlation"; %#ok<SAGROW>
            continue
        end

        %stack the pair's trials, and note each row's condition, group and class
        rowcond = [];
        rowrh = [];
        for c = cs
            rowcond = [rowcond; repmat(c,ntrials(m,c),1)]; %#ok<AGROW>
            rowrh = [rowrh; rhythmic{m,c}]; %#ok<AGROW>
        end
        isLW = condgrp(rowcond)' == 2;
        samegrp = isLW == isLW'; %[trials x trials] true = both trials in the same group
        X = cat(1, lfp{m,cs}); %[all trials of the pair x keep_ms x channels], NOT erp-removed

        for ch = 1:nch
            %every trial against every other trial, in Fisher z
            C = corr(double(X(:,corridx,ch))'); %[trials x trials]
            C(C > 0.9999) = 0.9999; %keep atanh finite
            Z = atanh(C);
            Z(1:numel(rowcond)+1:end) = NaN; %no trial with itself

            %main set: each trial's mean z with the other trials of its own group
            Z(samegrp == false) = NaN;
            own = mean(Z,2,'omitnan');

            %rhythmic set: the same, but only rhythmic trials, against rhythmic partners
            Z(:,rowrh == false) = NaN;
            ownrh = mean(Z,2,'omitnan');
            ownrh(rowrh == false) = NaN;

            %hand the values back to the conditions they came from
            for c = cs
                tcz{m,c}(:,ch) = own(rowcond == c);
                tcz_rh{m,c}(:,ch) = ownrh(rowcond == c);
            end
        end
    end
end
clear X C Z
elapsed_time = toc;
fprintf('TrialCorr execution time: %.2f seconds\n', elapsed_time);


%% Data Analysis: channel-to-channel correlation on each trial (corr_ms window)

%On every trial, every channel is correlated with every other channel (Fisher z), over the whole probe. Per trial this
%gives each channel's mean z with all the other channels (chz, the channel-level numbers) and the mean z over all
%channel pairs (offz, the probe-level number). A trial's value doesn't depend on the other trials, so the rhythmic set
%is just the rhythmic rows
disp('ChanCorr: correlating channels with each other')
tic
chz = cell(nmice,ncond); %{animal x condition} [trials x channels] mean z with all the other channels
offz = cell(nmice,ncond); %{animal x condition} [trials x 1] mean z over all channel pairs
chanZsum = cell(nmice,ncond); %{animal x condition} [channels x channels] sum of z over trials
for m = 1:nmice
    nch = numel(chanlist{m});
    upmask = triu(true(nch),1); %each channel pair once (upper triangle)

    for con = 1:ncond
        ntr = ntrials(m,con);
        chz{m,con} = nan(ntr,nch);
        offz{m,con} = nan(ntr,1);
        chanZsum{m,con} = zeros(nch);
        for tr = 1:ntr
            %every channel against every other channel on this trial, in Fisher z
            C = corr(reshape(double(lfp_ind{m,con}(tr,corridx,:)), [], nch)); %[channels x channels]
            C(C > 0.9999) = 0.9999; %keep atanh finite
            Z = atanh(C);
            Z(1:nch+1:end) = NaN; %no channel with itself

            %each channel's mean z with the others, and the probe's mean over all pairs
            chz{m,con}(tr,:) = mean(Z,2,'omitnan')';
            offz{m,con}(tr) = mean(Z(upmask),'omitnan');

            chanZsum{m,con} = chanZsum{m,con} + Z; %for the channel x channel matrix plots
        end
    end
end
clear C Z
elapsed_time = toc;
fprintf('ChanCorr execution time: %.2f seconds\n', elapsed_time);


%% Data PreProcessing: one table, one row per trial x channel

%Every good trial x channel gets a row (the csv for R and the heatmaps read this table). The measures are back in r
%here so they read like correlations; the statistics further down work from the z arrays (tcz, tcz_rh, chz, offz).
%Rows go animal -> condition -> channel -> trial (trial fastest), like the summary csv
metricnames = ["All_TrialCorr","All_ChanCorr"]; %the measures (+ All_TrialCorrRh, see below)
nmet = numel(metricnames);

%how many rows: trials x channels of every animal x condition
nrowtot = 0;
for m = 1:nmice
    nrowtot = nrowtot + sum(ntrials(m,:)) * numel(chanlist{m});
end

%empty columns, filled one animal x condition block at a time
col_an = strings(nrowtot,1); col_cn = strings(nrowtot,1); col_lvslw = strings(nrowtot,1); col_pair = strings(nrowtot,1);
col_fnum = zeros(nrowtot,1); col_tr = zeros(nrowtot,1); col_ch = zeros(nrowtot,1); col_shk = zeros(nrowtot,1);
col_dep = zeros(nrowtot,1); col_rh = zeros(nrowtot,1); col_p1 = zeros(nrowtot,1);
col_rank = nan(nrowtot,numel(shankscore_use));
col_met = nan(nrowtot,nmet+1); %[rows x (measures + All_TrialCorrRh)] r
row = 0;
for m = 1:nmice
    nch = numel(chanlist{m});
    for con = 1:ncond
        ntr = ntrials(m,con);
        if ntr == 0
            continue
        end
        idx = row + (1:ntr*nch);

        %who, what, which pair
        col_an(idx) = mice(m);
        col_cn(idx) = string(condis{con});
        if condgrp(con) == 1
            col_lvslw(idx) = condi_L;
        else
            col_lvslw(idx) = condi_LW;
        end
        col_pair(idx) = pairnames(condpair(con));

        %which trial and channel, where the channel sits, and the trial's classes
        col_fnum(idx) = repmat(trinfo{m,con}(:,1),nch,1);
        col_tr(idx) = repmat(trinfo{m,con}(:,2),nch,1);
        col_ch(idx) = repelem(chanlist{m},ntr,1); %each channel ntr times in a row
        col_shk(idx) = repelem(chshank{m},ntr,1);
        col_dep(idx) = repelem(chdepth{m},ntr,1);
        col_rank(idx,:) = repelem(chrank{m},ntr,1);
        col_rh(idx) = repmat(double(rhythmic{m,con}),nch,1);
        col_p1(idx) = repmat(double(p1resp{m,con}),nch,1);

        %the measures, z back to r
        col_met(idx,:) = tanh([tcz{m,con}(:) chz{m,con}(:) tcz_rh{m,con}(:)]);
        row = row + ntr*nch;
    end
end

%put it together
tableres = table(col_an,col_cn,col_fnum,col_tr,repmat(region,nrowtot,1),col_ch,col_shk,col_dep,col_lvslw,col_pair, ...
    'VariableNames',["Animal_Name","Condition_Name","Condition_FileNum","Trial","Region","Channel_ID", ...
    "Chan_Shank","Chan_Depth","LvsLW","Pair"]);
for k = 1:numel(rankcols)
    tableres.(rankcols(k)) = col_rank(:,k);
end
tableres.Rhythmic = col_rh; %1 = rhythmic response
tableres.P1_Resp = col_p1; %1 = P1 response
for k = 1:nmet
    tableres.(metricnames(k)) = col_met(:,k);
end
tableres.All_TrialCorrRh = col_met(:,end); %rhythmic trials vs the group's other rhythmic trials, NaN for non-rhythmic trials
clear col_an col_cn col_fnum col_tr col_ch col_shk col_dep col_lvslw col_pair col_rank col_met col_rh col_p1


%% Data Analysis: statistics across animals (Fisher z, the animal is the replicate), all trials then rhythmic trials

%Every number here is a mean of Fisher z values: correlations are averaged and compared in z, and only go back to r
%for display. The animal is the replicate (trials and channels of one mouse aren't independent). Three levels:
%  1) channel level (stats_paired): a mixed model per trial set x measure x pair (and all pairs together),
%     z ~ Cond + (1 + Cond|Animal) + (1|ChanKey). It uses every channel, but the animals carry the degrees of
%     freedom. The main test for the trial-trial correlation
%  2) probe level (stats_probe, probe_animal): one number per animal x group (ChanCorr: mean z over all channel
%     pairs; TrialCorr: mean over the channels), LW - L paired across animals (t-test, signrank).
%     The main test for the channel-channel correlation
%  3) shank level (stats_shank, stats_shank_lme): each animal's channels pooled over depth (top shank_maxdepth)
%     per shank column around its top shank for the alignment label (-2..+2). Per column a paired t-test across
%     animals (BH-FDR over the 5 columns, descriptive), and one mixed model z ~ Cond * ShankPos + (1 + Cond|Animal):
%     its Cond:ShankPos interaction asks whether the LW effect depends on where the shank is (focal vs probe-wide)
%Each level runs for 2 trial sets: "all" good trials (the main result) and "rhythmic" trials only (a conditional
%result, "given a rhythmic response"; TrialCorr then compares rhythmic trials with the group's other rhythmic trials)
disp('Stats: across animals')
trialsets = ["all","rhythmic"];
nset = numel(trialsets);

%every trial's z for each measure and trial set (rhythmic set: the non-rhythmic trials become NaN)
ztr = cell(nmice,ncond,nset); %{animal x condition x set} [trials x channels x measures] z, metricnames order
ztr_probe = cell(nmice,ncond,nset); %{animal x condition x set} [trials x 1] ChanCorr over all channel pairs (offz)
for m = 1:nmice
    for con = 1:ncond
        if ntrials(m,con) == 0
            continue
        end
        notrh = rhythmic{m,con} == false;
        ztr{m,con,1} = cat(3, tcz{m,con}, chz{m,con});
        ztr{m,con,2} = cat(3, tcz_rh{m,con}, chz{m,con});
        ztr{m,con,2}(notrh,:,:) = NaN;
        ztr_probe{m,con,1} = offz{m,con};
        ztr_probe{m,con,2} = offz{m,con};
        ztr_probe{m,con,2}(notrh,:) = NaN;
    end
end

%each channel's and each probe's mean z over the group's trials
chval = cell(nmice,npairs,2,nset); %{animal x pair x group x set} [channels x measures] z
probeval = nan(nmice,npairs,2,nset,nmet); %[animals x pairs x groups x sets x measures] z
for s = 1:nset
    for m = 1:nmice
        for j = 1:npairs
            for g = 1:2
                cs = grpconds{j,g};
                cs = cs(ntrials(m,cs) > 0);
                if isempty(cs)
                    continue
                end
                chval{m,j,g,s} = reshape(mean(cat(1, ztr{m,cs,s}),1,'omitnan'), [], nmet);
                probeval(m,j,g,s,1) = mean(chval{m,j,g,s}(:,1),'omitnan'); %TrialCorr: mean over the channels
                probeval(m,j,g,s,2) = mean(cat(1, ztr_probe{m,cs,s}),'omitnan'); %ChanCorr: mean over the channel pairs
            end
        end
    end
end


%1) channel level: mixed model per trial set x measure x pair, then all pairs together
pairlist = [pairnames(:); "all"];
npl = numel(pairlist);
nrows = nset*nmet*npl;
st_set = strings(nrows,1); st_metric = strings(nrows,1); st_pair = strings(nrows,1);
n_units = zeros(nrows,1); lme_n_animals = zeros(nrows,1); mean_r_L = nan(nrows,1); mean_r_LW = nan(nrows,1);
lme_effect = nan(nrows,1); lme_CIlo = nan(nrows,1); lme_CIhi = nan(nrows,1); lme_p = nan(nrows,1);
lme_models = cell(nrows,1);
r = 0;
for s = 1:nset
    for k = 1:nmet
        for jp = 1:npl
            r = r + 1;
            st_set(r) = trialsets(s);
            st_metric(r) = metricnames(k);
            st_pair(r) = pairlist(jp);
            if pairlist(jp) == "all"
                js = 1:npairs;
            else
                js = jp;
            end

            %long format: one row per animal x channel x pair x group, only channels with both L and LW
            v = [];
            cnd = strings(0,1); pr = strings(0,1); an = strings(0,1); ck = strings(0,1);
            for m = 1:nmice
                for j = js
                    if isempty(chval{m,j,1,s}) || isempty(chval{m,j,2,s})
                        continue
                    end
                    zL = chval{m,j,1,s}(:,k);
                    zLW = chval{m,j,2,s}(:,k);
                    ok = isnan(zL) == false & isnan(zLW) == false;
                    nu = sum(ok);
                    v = [v; zL(ok); zLW(ok)]; %#ok<AGROW>
                    cnd = [cnd; repmat(condi_L,nu,1); repmat(condi_LW,nu,1)]; %#ok<AGROW>
                    pr = [pr; repmat(pairnames(j),2*nu,1)]; %#ok<AGROW>
                    an = [an; repmat(mice(m),2*nu,1)]; %#ok<AGROW>
                    ck = [ck; repmat(mice(m) + "_ch" + string(chanlist{m}(ok)),2,1)]; %#ok<AGROW> the same channel in L and LW
                end
            end
            n_units(r) = numel(v)/2;
            lme_n_animals(r) = numel(unique(an));
            if lme_n_animals(r) < 2
                continue
            end
            mean_r_L(r) = tanh(mean(v(cnd == condi_L)));
            mean_r_LW(r) = tanh(mean(v(cnd == condi_LW)));

            %the model: each animal gets its own LW effect, each channel its own offset
            lmetab = table(v, categorical(cnd,[condi_L condi_LW]), categorical(pr), an, ck, ... %L is the reference
                'VariableNames',["Value","Cond","Pair","Animal","ChanKey"]);
            if numel(unique(pr)) > 1
                formula = 'Value ~ Cond + Pair + (1 + Cond|Animal) + (1|ChanKey)'; %pair as a fixed effect, LW effect averaged over pairs
            else
                formula = 'Value ~ Cond + (1 + Cond|Animal) + (1|ChanKey)';
            end
            mdl = fitlme(lmetab,formula,'FitMethod','REML'); %REML: better variance estimates with few animals
            lme_models{r} = mdl;
            [~,~,fe] = fixedEffects(mdl,'DFMethod','satterthwaite'); %DF from the animals, not the channel count
            frow = strcmp(fe.Name,['Cond_' char(condi_LW)]);
            lme_effect(r) = fe.Estimate(frow); %LW - L, in z
            lme_CIlo(r) = fe.Lower(frow);
            lme_CIhi(r) = fe.Upper(frow);
            lme_p(r) = fe.pValue(frow);
        end
    end
end
stats_paired = table(st_set,st_metric,st_pair,lme_n_animals,n_units,mean_r_L,mean_r_LW,lme_effect,lme_CIlo,lme_CIhi,lme_p, ...
    'VariableNames',["Set","Metric","Pair","n_animals","n_channels","mean_r_L","mean_r_LW","lme_dz","lme_CIlo","lme_CIhi","lme_p"]);
clear v cnd pr an ck lmetab


%2) probe level: one number per animal x group, LW - L paired across animals
nrows = nset*nmet*npairs;
pb_set = strings(nrows,1); pb_metric = strings(nrows,1); pb_pair = strings(nrows,1);
pb_n = zeros(nrows,1); pb_rL = nan(nrows,1); pb_rLW = nan(nrows,1); pb_dz = nan(nrows,1); pb_pt = nan(nrows,1); pb_ps = nan(nrows,1);
pa_set = strings(0,1); pa_metric = strings(0,1); pa_pair = strings(0,1); pa_animal = strings(0,1); pa_zL = []; pa_zLW = [];
r = 0;
for s = 1:nset
    for k = 1:nmet
        for j = 1:npairs
            r = r + 1;
            pb_set(r) = trialsets(s);
            pb_metric(r) = metricnames(k);
            pb_pair(r) = pairnames(j);

            %animals with both L and LW, their mean values and the paired tests
            zL = probeval(:,j,1,s,k);
            zLW = probeval(:,j,2,s,k);
            ok = isnan(zL) == false & isnan(zLW) == false;
            pb_n(r) = sum(ok);
            if pb_n(r) > 0
                pb_rL(r) = tanh(mean(zL(ok)));
                pb_rLW(r) = tanh(mean(zLW(ok)));
                pb_dz(r) = mean(zLW(ok) - zL(ok));
            end
            if pb_n(r) >= min_animals
                [~,pb_pt(r)] = ttest(zLW(ok) - zL(ok)); %paired t-test = one-sample t-test of the differences
                pb_ps(r) = signrank(zLW(ok) - zL(ok));
            end

            %each animal's numbers, kept for the summary plot and R
            pa_set = [pa_set; repmat(trialsets(s),pb_n(r),1)]; %#ok<AGROW>
            pa_metric = [pa_metric; repmat(metricnames(k),pb_n(r),1)]; %#ok<AGROW>
            pa_pair = [pa_pair; repmat(pairnames(j),pb_n(r),1)]; %#ok<AGROW>
            pa_animal = [pa_animal; mice(ok)']; %#ok<AGROW>
            pa_zL = [pa_zL; zL(ok)]; %#ok<AGROW>
            pa_zLW = [pa_zLW; zLW(ok)]; %#ok<AGROW>
        end
    end
end
stats_probe = table(pb_set,pb_metric,pb_pair,pb_n,pb_rL,pb_rLW,pb_dz,pb_pt,pb_ps, ...
    'VariableNames',["Set","Metric","Pair","n_animals","mean_r_L","mean_r_LW","mean_dz","p_ttest","p_signrank"]);
probe_animal = table(pa_set,pa_metric,pa_pair,pa_animal,pa_zL,pa_zLW,tanh(pa_zL),tanh(pa_zLW), ...
    'VariableNames',["Set","Metric","Pair","Animal_Name","z_L","z_LW","r_L","r_LW"]);
clear pb_set pb_metric pb_pair pb_n pb_rL pb_rLW pb_dz pb_pt pb_ps pa_set pa_metric pa_pair pa_animal pa_zL pa_zLW


%3) shank level, for each alignment label: channels pooled per shank column around each animal's top shank
nalign = numel(alignlabels);
nrows = nalign*nset*nmet*npairs;
ss_align = strings(5*nrows,1); ss_set = strings(5*nrows,1); ss_metric = strings(5*nrows,1); ss_pair = strings(5*nrows,1);
ss_pos = nan(5*nrows,1); ss_n = zeros(5*nrows,1); ss_rL = nan(5*nrows,1); ss_rLW = nan(5*nrows,1); ss_dz = nan(5*nrows,1);
ss_p = nan(5*nrows,1); ss_q = nan(5*nrows,1);
sl_align = strings(nrows,1); sl_set = strings(nrows,1); sl_metric = strings(nrows,1); sl_pair = strings(nrows,1);
sl_n = zeros(nrows,1); sl_F = nan(nrows,1); sl_df1 = nan(nrows,1); sl_df2 = nan(nrows,1); sl_p = nan(nrows,1); sl_pcond = nan(nrows,1);
r = 0;
for a = 1:nalign
    kr = find(rankcols == alignlabels(a));

    %each animal's top shank for this label, and the column (1..5, 3 = top shank) of each channel near it
    chcol = cell(1,nmice); %{animal} [channels x 1] column, NaN = further away or deeper than shank_maxdepth
    for m = 1:nmice
        chcol{m} = nan(numel(chanlist{m}),1);
        top = chshank{m}(find(chrank{m}(:,kr) == 1,1));
        if isempty(top)
            run_notes(end+1) = mice(m) + ": no top shank for " + alignlabels(a) + ", left out of the shank-level stats"; %#ok<SAGROW>
            continue
        end
        col = chshank{m} - top + 3;
        use = col >= 1 & col <= 5 & chdepth{m} <= shank_maxdepth;
        chcol{m}(use) = col(use);
    end

    %shank values: mean z over the column's channels
    shankval = nan(nmice,npairs,2,nset,nmet,5); %[animals x pairs x groups x sets x measures x columns] z
    for s = 1:nset
        for m = 1:nmice
            for j = 1:npairs
                for g = 1:2
                    if isempty(chval{m,j,g,s})
                        continue
                    end
                    for c = 1:5
                        if any(chcol{m} == c)
                            shankval(m,j,g,s,:,c) = mean(chval{m,j,g,s}(chcol{m} == c,:),1,'omitnan');
                        end
                    end
                end
            end
        end
    end

    for s = 1:nset
        for k = 1:nmet
            for j = 1:npairs
                r = r + 1;
                ZL = reshape(shankval(:,j,1,s,k,:), nmice, 5); %[animals x columns]
                ZLW = reshape(shankval(:,j,2,s,k,:), nmice, 5);
                D = ZLW - ZL; %NaN where an animal misses L or LW in that column

                %per column: paired t-test across animals
                P = nan(1,5);
                for c = 1:5
                    d = D(isnan(D(:,c)) == false, c);
                    if numel(d) >= min_animals
                        [~,P(c)] = ttest(d);
                    end
                end

                %Benjamini-Hochberg over the tested columns
                Q = nan(1,5);
                hasp = find(isnan(P) == false);
                [ps,ord] = sort(P(hasp));
                nt = numel(ps);
                qs = ps .* nt ./ (1:nt);
                qs = fliplr(cummin(fliplr(qs))); %make them non-decreasing from the top
                Q(hasp(ord)) = min(qs,1);

                %one row per column
                rr = (r-1)*5 + (1:5);
                ss_align(rr) = alignlabels(a); ss_set(rr) = trialsets(s); ss_metric(rr) = metricnames(k); ss_pair(rr) = pairnames(j);
                ss_pos(rr) = -2:2;
                for c = 1:5
                    ok = isnan(D(:,c)) == false;
                    ss_n(rr(c)) = sum(ok);
                    if any(ok)
                        ss_rL(rr(c)) = tanh(mean(ZL(ok,c)));
                        ss_rLW(rr(c)) = tanh(mean(ZLW(ok,c)));
                        ss_dz(rr(c)) = mean(D(ok,c));
                    end
                end
                ss_p(rr) = P;
                ss_q(rr) = Q;

                %interaction model: one row per animal x column x group, cells with both L and LW
                sl_align(r) = alignlabels(a); sl_set(r) = trialsets(s); sl_metric(r) = metricnames(k); sl_pair(r) = pairnames(j);
                [ia,ic] = find(isnan(D) == false); %animal and column of every usable cell
                sl_n(r) = numel(unique(ia));
                if sl_n(r) < 2 || numel(unique(ic)) < 2
                    continue
                end
                lin = sub2ind(size(D), ia, ic);
                nu = numel(lin);
                lmetab = table([ZL(lin); ZLW(lin)], categorical([repmat(condi_L,nu,1); repmat(condi_LW,nu,1)],[condi_L condi_LW]), ...
                    categorical([ic; ic] - 3), [mice(ia)'; mice(ia)'], 'VariableNames',["Value","Cond","ShankPos","Animal"]);
                mdl = fitlme(lmetab,'Value ~ Cond*ShankPos + (1 + Cond|Animal)','FitMethod','REML', ...
                    'DummyVarCoding','effects'); %effects coding: the Cond term is the LW effect averaged over the columns
                av = anova(mdl,'DFMethod','satterthwaite');
                irow = strcmp(av.Term,'Cond:ShankPos');
                sl_F(r) = av.FStat(irow);
                sl_df1(r) = av.DF1(irow);
                sl_df2(r) = av.DF2(irow);
                sl_p(r) = av.pValue(irow);
                sl_pcond(r) = av.pValue(strcmp(av.Term,'Cond'));
            end
        end
    end
end
stats_shank = table(ss_align,ss_set,ss_metric,ss_pair,ss_pos,ss_n,ss_rL,ss_rLW,ss_dz,ss_p,ss_q, ...
    'VariableNames',["Align","Set","Metric","Pair","ShankPos","n_animals","mean_r_L","mean_r_LW","mean_dz","p_ttest","q_fdr"]);
stats_shank_lme = table(sl_align,sl_set,sl_metric,sl_pair,sl_n,sl_F,sl_df1,sl_df2,sl_p,sl_pcond, ...
    'VariableNames',["Align","Set","Metric","Pair","n_animals","F_interaction","DF1","DF2","p_interaction","p_Cond"]);
clear ss_align ss_set ss_metric ss_pair ss_pos ss_n ss_rL ss_rLW ss_dz ss_p ss_q
clear sl_align sl_set sl_metric sl_pair sl_n sl_F sl_df1 sl_df2 sl_p sl_pcond lmetab


%% Data Visualization: per-animal channel maps of LW - L

%One figure per measure x pair, one tile per animal laid out like its probe (rows top to bottom, columns = shanks).
%Colour = LW - L of each channel's mean over all good trials (averaged in z, shown as the difference in r; blue = LW
%lower, red = LW higher). Dark grey = kept channel with no value, black = removed or no site. No stars: the tests are
%across animals now (stats_paired / stats_probe / stats_shank). Tile title: how many channels have LW higher.
%Above each map: the animal's shank scores for heat_stimlabels (Light, Whisker), each divided by its largest |score| so
%they share one axis; the dotted line = its top shank for the first alignment label
if plot_chanmaps == 1
    disp('Channel maps: Making some pictures for you')
    if plotsave == 1 && isfolder([save_directory '\Figures_LFPCorr']) == false
        mkdir([save_directory '\Figures_LFPCorr'])
    end
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    greyc = [0.4 0.4 0.4];

    %each animal's shank scores for the lines above its map, each label / its largest |score|
    maplabels = string(heat_stimlabels);
    if isempty(maplabels)
        maplabels = ["Light","Whisker"];
    end
    labcols = [0.92 0.38 0.00; 0.18 0.60 0.22]; %Light orange, Whisker green (the heatmap function's label colours)
    shkscore = cell(1,nmice); %{animal} [labels x shanks], NaN = label missing
    topshk = nan(1,nmice); %top shank for alignlabels(1)
    kr = find(rankcols == alignlabels(1));
    for m = 1:nmice
        nshk = size(pinfos{m}.ProbeMaps{mouseProbe(m)},2);
        shkscore{m} = nan(numel(maplabels),nshk);
        SL = [];
        if isfield(pinfos{m},'ShankLabels') && numel(pinfos{m}.ShankLabels) >= mouseProbe(m)
            SL = pinfos{m}.ShankLabels{mouseProbe(m)};
        end
        for i = 1:numel(maplabels)
            if isstruct(SL) && isfield(SL,char(maplabels(i))) && numel(SL.(char(maplabels(i)))) == nshk
                sc = double(SL.(char(maplabels(i)))(:)');
                shkscore{m}(i,:) = sc / max(abs(sc),[],'omitnan');
            else
                run_notes(end+1) = mice(m) + ": no ShankLabels." + maplabels(i) + ", left out of the channel map lines"; %#ok<SAGROW>
            end
        end
        top = chshank{m}(find(chrank{m}(:,kr) == 1,1));
        if isempty(top) == false
            topshk(m) = top;
        end
    end
    clear SL

    %the two measures, always these; k = their column in chval (built as tcz, then chz)
    mapmets = ["All_TrialCorr","All_ChanCorr"];
    for k = 1:2
        for j = 1:npairs
            %every animal's LW - L per channel (all good trials), in r
            dch = cell(1,nmice); %{animal} [channels x 1]
            hasA = false(1,nmice);
            for m = 1:nmice
                if isempty(chval{m,j,1,1}) == false && isempty(chval{m,j,2,1}) == false
                    dch{m} = tanh(chval{m,j,2,1}(:,k)) - tanh(chval{m,j,1,1}(:,k));
                    hasA(m) = true;
                end
            end
            if any(hasA) == false
                continue
            end
            dmax = max(abs(cat(1, dch{hasA}))); %one symmetric colour scale for all tiles
            if isnan(dmax) || dmax == 0
                dmax = 1;
            end

            %a grid of animals; each animal = 2 grid rows of shank scores on top of 3 rows of map
            na = sum(hasA);
            ncol = ceil(sqrt(na));
            nrow = ceil(na/ncol);
            figure('Name',mapmets(k) + ": " + pairnames(j));
            set(gcf, 'Position', get(0, 'Screensize'));
            tl = tiledlayout(5*nrow,ncol,'TileSpacing','tight','Padding','compact');
            title(tl,mapmets(k) + ", LW - L per channel (r, all good trials): " + pairnames(j),'Interpreter','none')
            a = 0;
            for m = find(hasA)
                a = a + 1;
                arow = ceil(a/ncol); %grid row and column of this animal
                acol = a - (arow-1)*ncol;
                pmap = pinfos{m}.ProbeMaps{mouseProbe(m)};

                %shank scores: one line per label, the top shank dotted
                axS = nexttile(tl, (arow-1)*5*ncol + acol, [2 1]);
                hold(axS,'on')
                for i = 1:numel(maplabels)
                    plot(axS,1:size(pmap,2),shkscore{m}(i,:),'-o','LineWidth',1.5,'MarkerSize',4,'Color',labcols(i,:), ...
                        'MarkerFaceColor',labcols(i,:),'DisplayName',maplabels(i))
                end
                if isnan(topshk(m)) == false
                    xline(axS,topshk(m),':','Color',[0.5 0.5 0.5],'LineWidth',1.5,'HandleVisibility','off')
                end
                hold(axS,'off')
                xlim(axS,[0.5 size(pmap,2)+0.5]); ylim(axS,[-1.1 1.1])
                xticks(axS,1:size(pmap,2)); xticklabels(axS,{})
                ylabel(axS,'score / max','FontSize',7)
                grid(axS,'on'); axS.GridAlpha = 0.15;
                title(axS,sprintf('%s: LW higher on %d/%d channels', mice(m), sum(dch{m} > 0), sum(isnan(dch{m}) == false)),'Interpreter','none','FontSize',8)
                if a == 1
                    lgs = legend(axS,'Interpreter','none','Orientation','horizontal');
                    lgs.Layout.Tile = 'north';
                end

                ax = nexttile(tl, (arow-1)*5*ncol + 2*ncol + acol, [3 1]);

                %LW - L into the probe layout; G marks kept channels without a value
                M = nan(size(pmap));
                G = false(size(pmap));
                for ch = 1:numel(chanlist{m})
                    loc = find(pmap == chanlist{m}(ch));
                    M(loc) = dch{m}(ch);
                    G(loc) = isnan(dch{m}(ch));
                end

                %draw it: colour where there's a value, grey for kept channels without one, black for the rest
                h = imagesc(ax,M);
                set(h,'AlphaData',isnan(M) == false) %NaN cells see-through...
                set(ax,'Color','k') %...onto a black background (removed / no site)
                colormap(ax,bwr)
                clim(ax,[-dmax dmax])
                hold(ax,'on')
                image(ax,repmat(reshape(greyc,1,1,3),size(G)),'AlphaData',double(G)) %grey squares only where G
                hold(ax,'off')
                xticks(ax,1:size(pmap,2)); yticks(ax,1:size(pmap,1)); %no axis image: the shank columns line up with the scores above
                xlabel(ax,'shank'); ylabel(ax,'channel (top = 1)')
            end
            cb = colorbar(ax);
            cb.Layout.Tile = 'east';
            cb.Label.String = [char(mapmets(k)) ' LW - L (r)'];
            cb.Label.Interpreter = 'none';

            %legend for the grey and black squares (invisible patches just to make the entries)
            hold(ax,'on')
            lg1 = patch(ax,NaN,NaN,greyc,'EdgeColor','none');
            lg2 = patch(ax,NaN,NaN,'k','EdgeColor','none');
            hold(ax,'off')
            lgd = legend([lg1 lg2],{'No value','Removed / no site'},'Orientation','horizontal');
            lgd.Layout.Tile = 'south';
            lgd.Color = 'w'; %otherwise it copies the black axes background
            lgd.TextColor = 'k';

            if plotsave == 1
                fname = sprintf(['chanmap-' char(mapmets(k)) '_' regexprep(char(pairnames(j)),'\W','_')]);
                savefig(gcf,[save_directory '\Figures_LFPCorr\' fname],'compact')
            end
        end
    end
end


%% Data Visualization: channel x channel correlation matrices

%One figure, a slider steps through the animals x pairs (one panel each): mean r in L, in LW, LW - L (channels shank by
%shank, top to bottom, white lines between shanks), and each trial's mean over all channel pairs.
%What these still mean with the across-animal statistics: they're pictures of one animal, nothing here is tested
%   - the L and LW matrices show the animal's spatial structure (the shank blocks), still worth a look
%   - LW - L is one animal's untested difference on its own colour scale, so panels can't be compared by colour
%   - the per-trial dots treat trials as samples, which they aren't (the test is across animals, stats_probe), so
%     that tile means least
if plot_chanchan == 1
    disp('ChanCorr: Making some pictures for you')
    if plotsave == 1 && isfolder([save_directory '\Figures_LFPCorr']) == false
        mkdir([save_directory '\Figures_LFPCorr'])
    end
    bwr = [linspace(0,1,128)' linspace(0,1,128)' ones(128,1); ones(128,1) linspace(1,0,128)' linspace(1,0,128)'];
    ccfig = figure('Name','Channel x channel correlation (slider = animal / pair)','Color','w');
    set(ccfig, 'Position', get(0, 'Screensize'));
    npan = 0;
    for m = 1:nmice
        ord = chorder{m};
        shk = chshank{m}(ord);
        bounds = find(diff(shk)) + 0.5; %between shanks
        for j = 1:npairs
            cL = grpconds{j,1};
            cLW = grpconds{j,2};
            nL = sum(ntrials(m,cL));
            nLW = sum(ntrials(m,cLW));
            if nL == 0 || nLW == 0
                continue
            end

            %mean z over all trials of the group, back to r
            nch = numel(ord);
            zL = zeros(nch,nch); zLW = zeros(nch,nch);
            for c = cL
                zL = zL + chanZsum{m,c};
            end
            for c = cLW
                zLW = zLW + chanZsum{m,c};
            end
            rL = tanh(zL(ord,ord) / nL); %[channels x channels], shank order
            rLW = tanh(zLW(ord,ord) / nLW);
            rlim = [min([rL(:); rLW(:)]) max([rL(:); rLW(:)])];
            dlim = max(abs(rLW(:) - rL(:)));
            if isnan(dlim) || dlim == 0
                dlim = 1;
            end

            %this animal x pair's panel (only the first one starts visible); Tag + UserData let the slider find it
            npan = npan + 1;
            pan = uipanel(ccfig, 'Units','normalized', 'Position',[0 0.05 1 0.95], 'BorderType','none', ...
                'BackgroundColor','w', 'Tag','condpanel', 'UserData',npan, 'Visible', npan == 1);
            tl = tiledlayout(pan,1,4,'TileSpacing','compact','Padding','compact');
            title(tl,{char(mice(m) + " " + region + "-Probe channel x channel correlation (" + corr_ms(1) + "-" + corr_ms(2) + ...
                " ms): " + pairnames(j)), 'one animal, descriptive (no test here)'},'Interpreter','none')

            %the three matrices: L and LW on one scale, LW - L on its own symmetric scale
            mats = {rL, rLW, rLW - rL};
            ttls = {char(condi_L + " (n = " + nL + ")"), char(condi_LW + " (n = " + nLW + ")"), 'LW - L'};
            for i = 1:3
                ax = nexttile(tl);
                h = imagesc(ax,mats{i});
                set(h,'AlphaData',isnan(mats{i}) == false)
                axis(ax,'image')
                if i < 3
                    colormap(ax,parula)
                    clim(ax,rlim)
                else
                    colormap(ax,bwr)
                    clim(ax,[-dlim dlim])
                end
                colorbar(ax)
                hold(ax,'on')
                for bd = bounds'
                    xline(ax,bd,'w','LineWidth',1)
                    yline(ax,bd,'w','LineWidth',1)
                end
                hold(ax,'off')
                ticks = 1:numel(ord);
                set(ax,'XTick',ticks,'XTickLabel',chanlist{m}(ord),'YTick',ticks,'YTickLabel',chanlist{m}(ord),'FontSize',5)
                title(ax,ttls{i},'FontSize',10)
            end

            %each trial's mean over all channel pairs (z back to r)
            ax = nexttile(tl);
            oL = cat(1, offz{m,cL});
            oL = tanh(oL(:,1));
            oLW = cat(1, offz{m,cLW});
            oLW = tanh(oLW(:,1));
            hold(ax,'on')
            scatter(ax,1 + 0.15*randn(numel(oL),1),oL,12,[0 0 0],'filled','MarkerFaceAlpha',0.4)
            scatter(ax,2 + 0.15*randn(numel(oLW),1),oLW,12,[0 0.6 0],'filled','MarkerFaceAlpha',0.4)
            plot(ax,[1 2],[median(oL,'omitnan') median(oLW,'omitnan')],'r-o','LineWidth',2)
            hold(ax,'off')
            xlim(ax,[0.5 2.5]); xticks(ax,[1 2]); xticklabels(ax,[condi_L condi_LW])
            ylabel(ax,'mean r over channel pairs (per trial)')
            title(ax,'per trial, not samples (test: stats_probe)','FontSize',10,'Interpreter','none')
        end
    end

    %the slider (finds the panels by their Tag, so it still works in the saved figure)
    if npan > 1
        uicontrol(ccfig, 'Style','text', 'Units','normalized', 'Position',[0.18 0.008 0.11 0.03], ...
            'String','animal / pair:', 'HorizontalAlignment','right', 'BackgroundColor','w')
        uicontrol(ccfig, 'Style','slider', 'Units','normalized', 'Position',[0.3 0.01 0.4 0.03], ...
            'Min',1, 'Max',npan, 'Value',1, 'SliderStep',[1 1]/(npan-1), ...
            'Callback', @(src,evt) set(findobj(src.Parent,'Tag','condpanel'), {'Visible'}, ...
            num2cell(cell2mat(get(findobj(src.Parent,'Tag','condpanel'),'UserData')) == round(src.Value))));
    end
    drawnow %show it now; the script doesn't wait, it carries on

    %one .fig with every panel (the slider keeps working when you open it again)
    if plotsave == 1 && npan > 0
        fname = ['ChanCorr_matrices_' char(region) '_' regexprep(char(strjoin(pairnames,'_')),'\W','_')];
        savefig(ccfig,[save_directory '\Figures_LFPCorr\' fname],'compact')
    end
end


%% Data Visualization: across animals, paired L vs LW per animal (box and whiskers)

%Two columns, trial-to-trial and channel-to-channel correlation (whole probe), one row per trial set, from each animal's probe-level value (r): a box and whiskers over
%the animals for L (black) and LW (green) of every pair, and each animal's L and LW points joined by a line (one colour
%per animal, the same in every panel). Title per pair: the probe-level paired t-test and the channel-level mixed model p
if plot_summary == 1
    acols = lines(nmice); %one colour per animal
    summets = ["All_TrialCorr","All_ChanCorr"]; %the two measures, always these (column order)
    sumnames = ["trial-to-trial correlation","channel-to-channel correlation (whole probe)"]; %their panel titles
    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    tl = tiledlayout(nset,2,'TileSpacing','compact');
    title(tl,'LFP correlations, Light vs Light+Whisker (probe level): box = spread over animals, line = one animal')
    for s = 1:nset
        for k = 1:2
            ax = nexttile;
            hold(ax,'on')
            ttl = strings(npairs,1);
            hA = gobjects(1,nmice); %one line per animal, for the legend
            xpos = zeros(1,2*npairs);
            xlab = strings(1,2*npairs);
            for j = 1:npairs
                %this pair's L and LW positions, with a gap before the next pair
                xL = 3*j - 2;
                xLW = 3*j - 1;
                xpos(2*j-1:2*j) = [xL xLW];
                xlab(2*j-1:2*j) = [strjoin(string(condis(grpconds{j,1})),'+') strjoin(string(condis(grpconds{j,2})),'+')];
                rows = find(probe_animal.Set == trialsets(s) & probe_animal.Metric == summets(k) & probe_animal.Pair == pairnames(j));
                rL = probe_animal.r_L(rows);
                rLW = probe_animal.r_LW(rows);

                %the boxes: the animals' spread in L and in LW (the points below show every animal, so no outlier marks)
                boxchart(ax, xL*ones(numel(rL),1), rL, 'BoxFaceColor',[0 0 0], 'MarkerStyle','none', 'BoxWidth',0.6)
                boxchart(ax, xLW*ones(numel(rLW),1), rLW, 'BoxFaceColor',[0 0.6 0], 'MarkerStyle','none', 'BoxWidth',0.6)

                %each animal's L and LW points, joined
                for i = 1:numel(rows)
                    m = find(mice == probe_animal.Animal_Name(rows(i)));
                    hA(m) = plot(ax,[xL xLW],[rL(i) rLW(i)],'-o','Color',acols(m,:),'LineWidth',1.2,'MarkerSize',5, ...
                        'MarkerFaceColor',acols(m,:));
                end

                %this pair's p values for the title
                pbrow = stats_probe.Set == trialsets(s) & stats_probe.Metric == summets(k) & stats_probe.Pair == pairnames(j);
                strow = stats_paired.Set == trialsets(s) & stats_paired.Metric == summets(k) & stats_paired.Pair == pairnames(j);
                ttl(j) = sprintf('%s: t p = %.3g, lme p = %.3g (n = %d)', pairnames(j), stats_probe.p_ttest(pbrow), ...
                    stats_paired.lme_p(strow), stats_probe.n_animals(pbrow));
            end
            hold(ax,'off')
            xlim(ax,[0.5 3*npairs - 0.5]); xticks(ax,xpos); xticklabels(ax,cellstr(xlab))
            set(ax,'TickLabelInterpreter','none')
            ylabel(ax,'mean r (probe level)')
            title(ax,[{char(sumnames(k) + " (" + trialsets(s) + " trials)")}; cellstr(ttl)],'Interpreter','none','FontSize',8)
            if s == 1 && k == 1
                hasline = isgraphics(hA);
                lgd = legend(ax,hA(hasline),cellstr(mice(hasline)),'Interpreter','none');
                lgd.Layout.Tile = 'east';
            end
        end
    end
    if plotsave == 1
        if isfolder([save_directory '\Figures_LFPCorr']) == false
            mkdir([save_directory '\Figures_LFPCorr'])
        end
        savefig(gcf,[save_directory '\Figures_LFPCorr\LFPCorr_summary_' regexprep(char(strjoin(pairnames,'_')),'\W','_')],'compact')
    end
end


%% Data Visualization: trial classes (rhythmic response vs P1 response)

%the 4 classes as % of each animal x condition's good trials, stacked bars (to look at single trials and their
%class, use the trial viewer below)
if plot_trialclass == 1
    disp('Trial classes: Making some pictures for you')
    if plotsave == 1 && isfolder([save_directory '\Figures_LFPCorr']) == false
        mkdir([save_directory '\Figures_LFPCorr'])
    end
    classcols = [0.85 0.33 0.10; 0.93 0.69 0.13; 0 0.45 0.74; 0.6 0.6 0.6]; %rhythmic+P1, rhythmic only, P1 only, neither

    %each class's % of each animal x condition's good trials
    [grpkeys,~,gi] = unique(trialclass(:,["Animal_Name","Condition_Name"]),'stable');
    pct = zeros(height(grpkeys),4);
    for c = 1:4
        pct(:,c) = accumarray(gi, trialclass.TrialClass == classnames(c)) ./ accumarray(gi,1) * 100;
    end
    figure();
    set(gcf, 'Position', get(0, 'Screensize'));
    b = bar(pct,'stacked','EdgeColor','none');
    for c = 1:4
        b(c).FaceColor = classcols(c,:);
    end
    xticks(1:height(grpkeys))
    xticklabels(cellstr(grpkeys.Animal_Name + " " + grpkeys.Condition_Name))
    set(gca,'TickLabelInterpreter','none')
    xtickangle(30)
    ylabel('% of good trials')
    ylim([0 100])
    legend(b,cellstr(classnames),'Location','eastoutside')
    title('Trial classes per animal x condition')
    box off
    if plotsave == 1
        savefig(gcf,[save_directory '\Figures_LFPCorr\TrialClass_bars'],'compact')
    end
end


%% Data Visualization: every trial of each file and its class (trial viewer, keys)

%Scroll through the files and look at every good trial with the class the trial-class step gave it (like the
%StochRes response-trial check). One row per trial, trial 1 on top, recording order: the pre-stim window the rhythm
%call compares against (left) and 1-3000 ms after the stimulus (right), LFP of one channel. Colour = the trial's class
%(Rhythmic+P1, Rhythmic only, P1 only, Neither), also shown in the strip beside the trials.
%Click the figure first, then the keys:
%   left / right = file (animal by animal, pair by pair, L file(s) then LW file(s))
%   up / down = channel (shank by shank, top to bottom; a new animal starts on kept channel 2 of its top shank for
%   the first alignment label)
%The probe map shows the channel you're looking at (black), the channels the rhythm call used for this pair (darker
%grey) and the ones the P1 call used (+); x = removed. Scale: fixed per animal x channel over all its trials, so files
%compare at real sizes (scale bar on the right). The figure is key-driven, so it isn't saved. Keys don't work while
%zoom / pan is on
if plot_trialview == 1
    disp('Trial viewer: use the arrow keys')

    %every file: animal, then pair (L file(s), then LW file(s)), then file number. lfp{m,con} pools an animal's
    %files of one condition, trinfo says which file each trial came from
    vwfiles = zeros(0,3); %[files x 3] animal, condition, file number
    vwnames = strings(0,1); %file name of each, for the title
    for m = 1:nmice
        for j = 1:npairs
            for con = [grpconds{j,:}]
                if ntrials(m,con) == 0
                    continue
                end
                fu = find(filesused(:,1) == mice(m) & filesused(:,2) == string(condis{con})); %this animal x condition's files, in picking order
                for f = unique(trinfo{m,con}(:,1))'
                    vwfiles(end+1,:) = [m con f]; %#ok<SAGROW>
                    [~,fname] = fileparts(filesused(fu(f),3));
                    vwnames(end+1,1) = fname; %#ok<SAGROW>
                end
            end
        end
    end

    %each animal's start channel: kept channel 2 of its top shank for the first alignment label (else the shank's first)
    kr = find(rankcols == alignlabels(1));
    startpos = ones(1,nmice); %place in chorder{m}
    for m = 1:nmice
        top = chshank{m}(find(chrank{m}(:,kr) == 1,1));
        if isempty(top)
            continue
        end
        onshank = find(chshank{m} == top);
        [~,o] = sort(chrow{m}(onshank)); %top to bottom
        onshank = onshank(o);
        startpos(m) = find(chorder{m} == onshank(min(2,numel(onshank))));
    end

    %everything the keys need, kept with the figure (the big arrays aren't copied unless changed)
    ud = struct();
    ud.lfp = lfp;
    ud.lfp_base = lfp_base;
    ud.trinfo = trinfo;
    ud.rhythmic = rhythmic;
    ud.p1resp = p1resp;
    ud.ntrials = ntrials;
    ud.chanlist = chanlist;
    ud.chshank = chshank;
    ud.chrow = chrow;
    ud.chorder = chorder;
    ud.pmaps = cell(1,nmice); %{animal} [rows x shanks] raw channel IDs
    for m = 1:nmice
        ud.pmaps{m} = pinfos{m}.ProbeMaps{mouseProbe(m)};
    end
    ud.oscchans = oscchans;
    ud.p1chans = p1chans;
    ud.condpair = condpair;
    ud.condis = condis;
    ud.mice = mice;
    ud.region = region;
    ud.classnames = classnames;
    ud.classcols = [0.85 0.33 0.10; 0.93 0.69 0.13; 0 0.45 0.74; 0.6 0.6 0.6]; %rhythmic+P1, rhythmic only, P1 only, neither (as the trial class plots)
    ud.files = vwfiles;
    ud.filenames = vwnames;
    ud.tx = [(rhythm_base_end_ms - nP2 + 1):rhythm_base_end_ms, NaN, keep_ms, NaN]; %ms: pre-stim window, gap, post-stim, end of trial
    ud.scale = cell(1,nmice); %{animal} [channels x 1] uV, worked out the first time a channel is shown
    for m = 1:nmice
        ud.scale{m} = nan(numel(chanlist{m}),1);
    end
    ud.startpos = startpos;
    ud.ifile = 1;
    ud.ich = startpos(vwfiles(1,1));
    ud.mapkey = [0 0]; %animal and pair the probe map is drawn for (none yet)

    %the trials: one line per class (NaN between trials), so the colour is the class
    vwfig = figure('Name','LFP trial viewer: every trial and its class','Color','w','WindowKeyPressFcn',@trialview_keypress);
    set(vwfig, 'Position', get(0, 'Screensize'));
    ud.ax = axes(vwfig,'Position',[0.05 0.06 0.69 0.86]);
    hold(ud.ax,'on')
    ud.hl = gobjects(1,4);
    for c = 1:4
        ud.hl(c) = plot(ud.ax, NaN, NaN, 'Color',ud.classcols(c,:), 'LineWidth',0.8);
    end

    %where the windows are: stimulus, P1 window, start of P2, end of the pre-stim reference
    xline(ud.ax,0,'k','stim','LabelVerticalAlignment','top')
    xline(ud.ax,P1_ms(1),'k--','P1','LabelVerticalAlignment','top')
    xline(ud.ax,P1_ms(2),'k--')
    xline(ud.ax,P2_ms(1),'k:','P2','LabelVerticalAlignment','top')
    xline(ud.ax,rhythm_base_end_ms,'k:','pre-stim reference','LabelVerticalAlignment','top','LabelHorizontalAlignment','left')

    %scale bar next to trial 1 (0.9 of a row tall = 2 x the scale)
    xbar = keep_ms(end) + 0.02*(keep_ms(end) - ud.tx(1));
    plot(ud.ax, [xbar xbar], [-0.45 0.45], 'k', 'LineWidth',2)
    ud.txbar = text(ud.ax, xbar, -0.55, '', 'FontSize',8, 'Rotation',-90, 'HorizontalAlignment','left');
    hold(ud.ax,'off')
    xlim(ud.ax,[ud.tx(1) xbar + 0.02*(keep_ms(end) - ud.tx(1))])
    xlabel(ud.ax,'ms from stim onset')
    ylabel(ud.ax,'trial (recording order)')
    ud.lgd = legend(ud.ax, ud.hl, cellstr(classnames), 'Location','southoutside','Orientation','horizontal');

    %the class strip beside the trials
    ud.axs = axes(vwfig,'Position',[0.745 0.06 0.012 0.86]);
    ud.himg = imagesc(ud.axs, 1, [0 -1], [1; 1]);
    colormap(ud.axs, ud.classcols)
    clim(ud.axs,[0.5 4.5])
    set(ud.axs,'YDir','normal','XTick',[],'YTick',[])
    title(ud.axs,'class','FontSize',8)

    %the probe map (drawn by the redraw function whenever the animal or pair changes)
    ud.axm = axes(vwfig,'Position',[0.8 0.3 0.17 0.6]);

    setappdata(vwfig,'ud',ud);
    trialview_redraw(vwfig);
end


%% Data Visualization: ranked-shank heatmaps (same as the summary plots)

%the heatmap functions take the per-trial table as is (all good trials): each cell = mean over trials of the measure,
%averaged in r (display only; the shank-level statistics in stats_shank are done in z). heatplot 1 plots condis_L vs
%condis_LW, whatever they are called; heatplot 2 only plots its own names (L_8/LW_8 with and without _TTX)
if heatplot > 0
    if isempty(rankcols)
        error('No ShankRank_ columns (no shank scores picked/found), the heatmaps need one to align the shanks')
    end
    %which label's top shank is the centre column: alignlabels, picked in the ProbeInfo section

    %which two labels go in the top row (columns 2 and 3)? the functions default to LightOnly / WhiskerOnly
    %if you hand them nothing, whatever the alignment, so always hand them these
    if isempty(heat_stimlabels)
        firstpick = find(ismember(scorenames,["Light","Whisker"])); %light and whisker pre-selected
        if numel(firstpick) ~= 2
            firstpick = find(contains(scorenames,'Spon','IgnoreCase',true) == false, 2); %or the first two non-spon labels
        end
        sel = [];
        while numel(sel) ~= 2 %exactly 2, one per column
            [sel,~] = listdlg('ListString',cellstr(scorenames),'SelectionMode','multiple','Name','Top row labels', ...
                'PromptString','Pick 2 labels for the top row (columns 2 and 3, in list order):','ListSize',[300 150], ...
                'InitialValue',firstpick);
        end
        heatstim = scorenames(sel); %[1 x 2]
    else
        heatstim = string(heat_stimlabels); %[1 x 2]
    end

    heatanimals = unique(tableres.Animal_Name,'stable')'; %animals that made it into the table
    heatpairs = [string(condis_L(:)) string(condis_LW(:))]; %[pairs x 2] L vs LW, one heatmap row each (heatplot 3)
    heatmets = ["All_TrialCorr","All_ChanCorr"]; %the two measures (tableres columns), one heatmap figure each
    heatfigs = cell(1,numel(alignlabels)); %{1 x alignment labels}, one plot function output each
    heatdata = cell(1,numel(alignlabels));
    for k = 1:numel(alignlabels)
        disp(['Heatmaps: centring on ' char(alignlabels(k))])
        if heatplot == 1
            %your pairs, one row each; comparename [] = built from the condition names (L_* vs LW_* -> "LvsLW")
            [heatfigs{k}, heatdata{k}] = NNx_plotPairedCond_intensitycompare_multianimal(heatanimals, tableres, region, heatpairs, ...
                heatmets, heatstim, true, save_heatpng == 1, [], alignlabels(k), true, []);
        elseif heatplot == 2
            [heatfigs{k}, heatdata{k}] = NNx_plotLWTTXCompare_multianimal(heatanimals, tableres, region, heatmets, ...
                heatstim, true, save_heatpng == 1, alignlabels(k), true, []);
        end
        set(heatfigs{k},'Name',"LFP corr, aligned on " + alignlabels(k)) %figure titles look the same, so label the windows
    end
end


%% Save: the per-trial table as a csv for R

if save_csv == 1
    dlgtitle = 'What file name to use for the data?';
    promt = {'Give the file a name (no spaces please, no .csv)'};
    fieldsize = [1 150];
    definput = {'LFPCorr_LvsLW'};
    opts.Resize = 'on';
    opts.WindowStyle = 'normal';
    filename = inputdlg(promt,dlgtitle,fieldsize,definput,opts);

    %does it exist?
    exists = isfile(fullfile(csv_directory, [cell2mat(filename) '.csv']));
    while exists == 1
        dlgtitle = 'Already made a file called that, try again';
        promt = {'Give the file a name (that doesnt already exist this time)'};
        filename = inputdlg(promt,dlgtitle,fieldsize,definput,opts);
        exists = isfile(fullfile(csv_directory, [cell2mat(filename) '.csv']));
    end

    writetable(tableres,fullfile(csv_directory, [cell2mat(filename) '.csv']))
    writetable(trialclass,fullfile(csv_directory, [cell2mat(filename) '_trialclass.csv'])) %one row per good trial, its rhythm / P1 class
    writetable(probe_animal,fullfile(csv_directory, [cell2mat(filename) '_probe.csv'])) %one row per set x measure x pair x animal, the probe-level numbers
    disp('saved')
end


%% report

disp('===== NNx_LFPCorrelation_LvsLW run report =====')
disp('files used:')
disp(filesused)
disp('good trials per animal (rows) x condition (columns):')
disp(array2table(ntrials_all,'RowNames',cellstr(mice),'VariableNames',condis))

%rhythmic trials per animal x condition (the "rhythmic" trial set)
nrhythmic = zeros(nmice,ncond); %[animals x conditions]
for m = 1:nmice
    for con = 1:ncond
        nrhythmic(m,con) = sum(rhythmic{m,con});
    end
end
disp('rhythmic trials per animal (rows) x condition (columns):')
disp(array2table(nrhythmic,'RowNames',cellstr(mice),'VariableNames',condis))
disp(['trial classes: rhythmic = P2 rhythm beats ' num2str(rhythm_null_prct) '% of pre-stim windows, P1 response = beats ' ...
    num2str(p1_null_prct) '% of fake no-stim windows'])
disp(stats_class)
if height(stats_class_glme) > 0
    disp('rhythmic or not on the P1-response trials, across animals (logistic mixed model, animal random):')
    disp(stats_class_glme)
end
%the statistics, main set (all trials) first, then the rhythmic set
for s = 1:nset
    disp(['----- ' char(trialsets(s)) ' trials -----'])
    disp('channel level, mixed model (main test for All_TrialCorr; lme_dz = LW - L in z):')
    disp(stats_paired(stats_paired.Set == trialsets(s),:))
    disp('probe level, paired across animals (main test for the All_ChanCorr measures; mean_dz = LW - L in z):')
    disp(stats_probe(stats_probe.Set == trialsets(s),:))
    disp('shank level, does the LW effect depend on the shank position? (Cond x ShankPos interaction):')
    disp(stats_shank_lme(stats_shank_lme.Set == trialsets(s),:))
    disp('shank level, per column paired t-tests (descriptive, FDR over the 5 columns):')
    disp(stats_shank(stats_shank.Set == trialsets(s),:))
end
%line noise: if it's much bigger in one condition it can leak into the correlations
linemed = nan(nmice,ncond); %[animals x conditions] median over trials and channels, dB
for m = 1:nmice
    for con = 1:ncond
        if isempty(linedb{m,con}) == false
            linemed(m,con) = median(linedb{m,con},'all');
        end
    end
end
disp(['line noise: median ' num2str(spec_f(iline)) ' Hz spike over its neighbours (dB), animals (rows) x conditions (columns):'])
disp(array2table(round(linemed,1),'RowNames',cellstr(mice),'VariableNames',condis))
for i = 1:numel(run_notes)
    disp(['NOTE: ' char(run_notes(i))])
end
%NOTE: the "rhythmic" set is conditional: trials were picked on their P2 rhythm (350-3000 ms), which overlaps the
%correlation window (corr_ms), and L and LW can keep different fractions of their trials. Read it as "given a
%rhythmic response, ..."; how often each condition responds rhythmically is in stats_class / stats_class_glme
%NOTE: per animal the trial counts differ, but every level above averages per animal first, so each animal counts once



%Now the local functions for the trial viewer. MATLAB wants these at the very end of the script

function trialview_keypress(fig,evt)
%keys for the trial viewer: left/right = file, up/down = channel
ud = getappdata(fig,'ud');
mold = ud.files(ud.ifile,1); %animal on screen before the key
switch evt.Key
    case 'rightarrow'
        ud.ifile = min(ud.ifile + 1, size(ud.files,1));
    case 'leftarrow'
        ud.ifile = max(ud.ifile - 1, 1);
    case 'downarrow'
        ud.ich = min(ud.ich + 1, numel(ud.chorder{mold}));
    case 'uparrow'
        ud.ich = max(ud.ich - 1, 1);
    otherwise
        return
end

%a new animal has other channels, so it starts on its own start channel
if ud.files(ud.ifile,1) ~= mold
    ud.ich = ud.startpos(ud.files(ud.ifile,1));
end
setappdata(fig,'ud',ud);
trialview_redraw(fig);
end


function trialview_redraw(fig)
%draws the current file x channel: only the lines' data, the strip and the texts change; the probe map is redrawn
%when the animal or pair changes
ud = getappdata(fig,'ud');
m = ud.files(ud.ifile,1);
con = ud.files(ud.ifile,2);
ch = ud.chorder{m}(ud.ich); %place in chanlist{m}

%this file's trials (rows of lfp{m,con}) and their classes, 1..4 in classnames order
rows = find(ud.trinfo{m,con}(:,1) == ud.files(ud.ifile,3));
ntr = numel(rows);
cls = 1 + 2*(ud.rhythmic{m,con}(rows) == false) + (ud.p1resp{m,con}(rows) == false); %[trials x 1]

%this animal x channel's scale, the first time it's shown: 99.5th percentile of |LFP| over all its trials
if isnan(ud.scale{m}(ch))
    allv = [];
    for k = find(ud.ntrials(m,:) > 0)
        allv = [allv; reshape(abs(ud.lfp{m,k}(:,1:5:end,ch)),[],1); reshape(abs(ud.lfp_base{m,k}(:,1:5:end,ch)),[],1)]; %#ok<AGROW> every 5th ms is plenty
    end
    sc = prctile(double(allv),99.5);
    if isempty(sc) || isnan(sc) || sc <= 0 %a flat channel keeps 1
        sc = 1;
    end
    ud.scale{m}(ch) = sc;
end
sc = ud.scale{m}(ch); %uV, drawn as half of 0.9 of a row

%every trial in its own row (row centres 0, -1, -2, ...): pre-stim window, gap, post-stim, NaN before the next trial
Y = [double(ud.lfp_base{m,con}(rows,:,ch)) nan(ntr,1) double(ud.lfp{m,con}(rows,:,ch)) nan(ntr,1)]'; %[samples x trials] uV
Y = Y / sc * 0.45 - (0:ntr-1);
X = repmat(ud.tx(:), 1, ntr);

%one line per class
counts = zeros(1,4);
for c = 1:4
    inc = cls == c;
    counts(c) = sum(inc);
    Xc = X(:,inc);
    Yc = Y(:,inc);
    set(ud.hl(c),'XData',Xc(:),'YData',Yc(:))
end
ud.lgd.String = cellstr(ud.classnames + " (" + counts + ")");

%the rows: limits, trial numbers (every k-th if there are many), and the class strip
ylim(ud.ax,[-(ntr-1)-0.5 0.5])
lstep = ceil(ntr/50);
lrows = 1:lstep:ntr;
set(ud.ax,'YTick',fliplr(-(lrows-1)),'YTickLabel',fliplr(string(ud.trinfo{m,con}(rows(lrows),2))'),'FontSize',8)
set(ud.himg,'CData',cls,'YData',[0 -(ntr-1)])
ylim(ud.axs,[-(ntr-1)-0.5 0.5])

%probe map, when the animal or pair changed: kept channels, the ones the calls used, removed ones
j = ud.condpair(con);
if isequal(ud.mapkey, [m j]) == false
    pm = ud.pmaps{m};
    cl = ud.chanlist{m};
    osc = false(numel(cl),1);
    if isempty(ud.oscchans{m,j}) == false
        osc = ud.oscchans{m,j};
    end
    p1c = false(numel(cl),1);
    if isempty(ud.p1chans{m}) == false
        p1c = ud.p1chans{m};
    end

    %grey squares: light = kept, darker = used by the rhythm call
    cla(ud.axm)
    Mk = nan(size(pm)); %1 = kept, 2 = kept and used by the rhythm call, NaN = blank
    for i = 1:numel(cl)
        Mk(pm == cl(i)) = 1 + osc(i);
    end
    h = imagesc(ud.axm, Mk);
    set(h,'AlphaData',isnan(Mk) == false)
    colormap(ud.axm,[0.92 0.92 0.92; 0.65 0.65 0.65])
    clim(ud.axm,[1 2])
    hold(ud.axm,'on')

    %the square of the shown channel, then the channel numbers on top (+ = used by the P1 call)
    ud.sq = rectangle(ud.axm,'Position',[0.5 0.5 1 1],'FaceColor','k','EdgeColor','none');
    ud.num = gobjects(1,numel(cl));
    for i = 1:numel(cl)
        if p1c(i) == true
            lab = [num2str(cl(i)) '+'];
        else
            lab = num2str(cl(i));
        end
        ud.num(i) = text(ud.axm, ud.chshank{m}(i), ud.chrow{m}(i), lab, 'HorizontalAlignment','center', 'FontSize',7);
    end

    %removed channels
    [rrow,rshank] = find(pm > 0 & ismember(pm, cl) == false);
    for i = 1:numel(rrow)
        text(ud.axm, rshank(i), rrow(i), 'x', 'HorizontalAlignment','center', 'Color',[.5 .5 .5], 'FontSize',7)
    end
    hold(ud.axm,'off')
    set(ud.axm,'YDir','reverse','XTick',1:size(pm,2),'YTick',[],'TickLength',[0 0],'FontSize',8,'Box','on')
    xlim(ud.axm,[0.5 size(pm,2)+0.5])
    ylim(ud.axm,[0.5 size(pm,1)+0.5])
    xlabel(ud.axm,'shank')
    title(ud.axm,{char(ud.mice(m) + " " + ud.region), 'darker = rhythm call, + = P1 call'},'Interpreter','none','FontSize',9)
    ud.mapkey = [m j];
end

%move the black square to the shown channel, its number in white
set(ud.num,'Color','k')
ud.sq.Position = [ud.chshank{m}(ch)-0.5 ud.chrow{m}(ch)-0.5 1 1];
ud.num(ch).Color = 'w';

%scale bar and title
ud.txbar.String = [num2str(2*sc,'%.3g') ' uV'];
title(ud.ax,{char(ud.mice(m) + " " + ud.condis{con} + ", file " + ud.files(ud.ifile,3) + " (" + ud.filenames(ud.ifile) + "): CH" + ...
    ud.chanlist{m}(ch) + " (shank " + ud.chshank{m}(ch) + "), " + ntr + " good trials"), ...
    ['left/right = file (' num2str(ud.ifile) ' of ' num2str(size(ud.files,1)) '), up/down = channel (' num2str(ud.ich) ' of ' num2str(numel(ud.chorder{m})) ')']}, ...
    'Interpreter','none','FontSize',11)
setappdata(fig,'ud',ud);
end
