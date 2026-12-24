%% OscillationEvents_Classification.m
%
% Description: Follow-up to OscillationEvents_Features. Takes one animal's probe
%   events (3-6 recordings, a few hundred events) and asks whether they fall into
%   a few recognizable types, kept small and descriptive with the recording as the
%   replicate:
%     1. QC: drops events with no z_thr crossing, uses each recording's analyzed
%        length (minus the detect.edge_s oshkosh skips at both ends) for rates
%     2. feature table: the clustering features (clust_feats) log / asinh
%        transformed, then scaled by the pooled median and IQR (never per
%        recording). Every event keeps every feature, also the ones with few
%        shanks (their speed / curvature is 0, see Features) and the ones with a
%        stim. Categorical flags stay out and describe clusters.
%        spec_weight = 1 (testing) then divides each scaled spectral feature by
%        sqrt(number of spectral features used), in every run
%     3. PCA on the events that have every feature, 3-5 components by parallel
%        analysis; every event gets PC scores from the features it does have
%     4. Gaussian mixture (diagonal covariance) for K = 2-4, K picked by BIC among
%        the K's that pass the bootstrap stability check; k-means as a check;
%        clusters vs the derived labels (linear / diverging / converging)
%     5. stability: bootstrap within each recording + leave-one-recording-out,
%        events below post_min posterior = ambiguous
%     6. null: onsets shuffled among the participating shanks of each event,
%        curvature and recruitment speed recomputed with the same function as
%        Features, the whole pipeline run again (n_null times)
%     7. counts / rates / proportions per recording, a Poisson test of whether
%        the cluster mix differs across recordings + a permutation test, Poisson
%        bootstrap intervals on the rates
%     8. reports, figures, save
%   Everything is one animal, so differences are within-animal observations.
%   Run time (rough): ~1 min for the real events, ~2-3 min for 20 nulls.
%
% Inputs:
%   animal (string) - animal ID, e.g. '20260921-p8'
%   save_directory (string) - same as OscillationEvents_Features; results go to
%     <save_directory>\OscillationEvents\<animal>\
%   feat_file (string) - <animal>-EventFeatures.mat from OscillationEvents_Features. Loaded:
%     eventFeatures (cell, 1 x probes) - table per probe, one row per prbEvent,
%       columns used: file, onset_ms, shank_onset_ms ([events x shanks] ms, NaN =
%       shank not taking part), n_shanks, shank_onset_range_ms (ms), prop_label,
%       earliest_interior, probe_state, simultaneous, probe_lag_ms, stim_during,
%       single_shank, speed_tie, fallback_within, fallback_between, and every name
%       in clust_feats
%     fileReport (table, files rows) - .rec_s (s) and .condition, row = file index
%     settings (struct) - .detect.edge_s (s), .detect.lo_mad, .z_thr,
%       .shank_pitch (mm), .probes, .initial_window_ms (ms)
%     Files made before the recruitment speed (recruit_speed_mm_ms) won't load,
%     run OscillationEvents_Features again
%   thr_check (0/1), thr2_file (string) - a second EventFeatures .mat made with a
%     different detection threshold (same contents as feat_file)
%   prb (int) - which probe table (position in the Features run's probes)
%   clust_feats (cell, features x 2) - table column name + transform ('log',
%     'asinh', 'none'), 28 of them with band_set = 1
%   timing_pair (1 or 2) - time course as t_centroid + t_crest, or as rise_ms + decay_ms
%   band_set (1, 2 or 3) - all seven bands, the five usual ones, or the two custom
%     ones (8-20, 25-45 Hz)
%   band_measure (1 or 2) - cluster on bandpow_* (event vs quiet periods) or
%     bandshare_* (share of the event's total power). clust_feats lists the
%     bandpow names, 2 swaps them
%   spec_weight (0/1, temporary testing toggle) - turn the spectral features (the
%     bands of band_set + peak_hz) down
%   min_shanks, npc_range, n_pa, Krange, gmm_reps, gmm_reps_boot, gmm_reg,
%     n_boot, stab_frac, jac_min, post_min, n_null, n_boot_null, min_test,
%     n_perm, n_boot_rate, rng_seed - see the setup section
%
% Outputs:
%   dset (struct, 1 x 1 or 2: real, threshold check) - .tab (event table, events
%     with a crossing), .rec (file index per event), .X ([events x features] raw
%     clustering features, NaN = missing), .shape_ok (min_shanks participating
%     shanks or more), .near_simul (those shanks all start within
%     initial_window_ms), .dur_min (files x 1, min)
%   fits (struct, 1 x runs: real, [thr2], nulls) - per run: .type, .Xt
%     (transformed), .med, .sc (scaling), .Z (scaled, not weighted), .feat_wt
%     ([1 x features] weights), .W (PCA coefficients, of Z.*feat_wt),
%     .latent, .pa95, .npc, .mu, .pc_names, .S ([events x npc] scores), .gm
%     ({1 x Kmax} gmdistribution), .bic, .ord (cluster order, biggest first),
%     .stab ({K} [boots x clusters] matched Jaccard), .stab_frac, .pass, .K,
%     .accepted, .post ([events x K]), .pmax, .lab_hard, .lab (0 = ambiguous),
%     .km_ari, .loro_agree, .loro_ari, .loro_jac, .n_cc, .n_noconv
%   classTable (table) - the real event table + rec_dur_min, shape_ok, cluster
%     (0 = ambiguous), cluster_hard, pmax, posterior [events x K], pc_score [events x npc]
%   recReport (table, files rows) - dur_min, n_events, n_ambiguous, count,
%     rate_per_min, rate_ci_lo, rate_ci_hi, prop ([files x K+1], last column =
%     ambiguous); testReport (table) - G test (= Poisson GLM deviance test of
%     cluster x recording) and permutation p
%   clusterProfile, clusterProfile_z (tables) - mean of each feature per cluster,
%     raw units / scaled (both without spec_weight); labelOverlap, flagProfile (tables) - derived labels and flags per cluster
%   kReport, stabReport, loroReport, nullReport, thrReport, qcReport (tables)
%   Saved (savecls = 1): <animal>-EventClasses-probe<N>-<bandpow or bandshare>-bandset<1-3>-timing<1 or 2>-specweight<0 or 1>.mat
%     (all of the above + settings_cls) and the same name .csv (classTable)
%
% Dependencies: OscillationEvents_Features.m (feat_file, and thr2_file for the
%   threshold check), oscillation_shankTravel_funct.m (speed and curvature of the
%   null), Statistics and Machine Learning Toolbox (pca, fitgmdist,
%   kmeans, prctile, poissrnd, chi2cdf), matchpairs (R2019a+).
%
% NOTE (choices made while coding + inferred data contracts):
%   - Detection threshold: oshkosh still sets its threshold per channel and per
%     recording (median + detect.lo_mad robust SDs of that recording), not once
%     from pooled baseline. This script can't change that (see the summary).
%   - The first event of each recording has no previous event, so its iei_ms counts
%     from the recording start (a lower limit, the real interval is longer).
%   - PCA is fit on complete events only; every event (low-shank ones too) gets
%     scores by least squares on the features it has, and the mixture is fit on
%     all events. So low-shank events help shape the clusters, not only get assigned.
%   - Bootstrap and leave-one-recording-out refit the mixture in the PC space of
%     the full fit (scaling and PCA not refit). Stability may be a little optimistic.
%   - Bootstrap / LORO clusters are matched to the full fit by Jaccard overlap of
%     their hard labels on all events (one-to-one, matchpairs). A cluster is
%     reproduced in a run if its Jaccard >= jac_min.
%   - K is accepted only if every cluster is reproduced in >= stab_frac of the
%     bootstraps. LORO is reported, not used to accept.
%   - Negative binomial isn't fit: with one count per recording x cluster the
%     interaction model is saturated, so the dispersion can't be estimated. The
%     permutation test is the check instead.
%   - Rate intervals: each bootstrap draws a Poisson(n events) number of events
%     from the recording, so the count noise is in the interval too.
%   - Speed 0 = no shank added after the initiating ones, so an event where every
%     shank starts together sits next to the slowest ones, not the fastest ones.
%   - shank_onset_ms column = ProbeMaps column = shank position (as in Features:
%     x = (shank - 1) * shank_pitch).


%% NEEDS INPUT FIRST: SET UP ANALYSIS INFO

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data?
animal = '20260921-p8';

%Where should I, Matlab, put the results? (same as OscillationEvents_Features)
save_directory = 'E:\Roy\Processed Silicon Probe Data';
out_dir = [save_directory '\OscillationEvents\' animal];

%Which feature file? (made by OscillationEvents_Features)
feat_file = [out_dir '\' animal '-EventFeatures.mat'];

%Run everything again on events detected at a second threshold?
%(run OscillationEvents_Features with another detect.lo_mad, then rename its .mat so it doesn't overwrite the first one)
thr_check = 0;
    % 0 = no
    % 1 = yes, from thr2_file
thr2_file = [out_dir '\' animal '-EventFeatures-thr2.mat'];

%Which probe's events? (position in the probes of the Features run, e.g. 1 = V1, 2 = S1 there)
prb = 1;

%save the results?
savecls = 1;
    % 0 = no, just keep them in the workspace
    % 1 = yes (.mat + .csv of the event table)

%make the figures?
plotfigs = 1;

%%%Clustering features%%%
%table column + how it gets transformed before scaling. Leave a feature out by deleting its line
%   'log'   = log10 (values under 1 set to 1 first), for heavy-tailed positive features
%   'asinh' = log-like squash that keeps the sign, for heavy-tailed signed features
%   'none'  = as is
%features that are all NaN (e.g. other_overlap when Features ran on one probe) get dropped automatically
%keep last_shank out: it's a shank number (a position), not a size. It stays in the event table
%coll_peak_z and coll_med_z are 'none': a mean over channels can be under 1, and 'log' would flatten all of those to the same value
clust_feats = { ...
    'dur_ms'            'log'
    'iei_ms'            'log'
    't_centroid'        'none'
    't_crest'           'none'
    'frac_ch'           'none'
    'n_shanks'          'none'
    'foot_depth_mm'     'none'
    'spatial_crest'     'none'
    'init_ch_depth_mm'  'none'
    'n_init_shanks'     'none'
    'coll_peak_z'       'none'
    'coll_med_z'        'none'
    'peak_hz'           'log'
    'bandpow_4_8'       'none'
    'bandpow_8_13'      'none'
    'bandpow_13_30'     'none'
    'bandpow_30_45'     'none'
    'bandpow_55_80'     'none'
    'bandpow_8_20'      'none'
    'bandpow_25_45'     'none'
    'recruit_speed_mm_ms' 'asinh'
    'curvature'         'asinh'
    'shank_xc_r_med'    'none'
    'coh_within_8_20'   'none'
    'coh_between_8_20'  'none'
    'coh_within_25_45'  'none'
    'coh_between_25_45' 'none'
    'other_overlap'     'none'
    };
min_shanks = 3; %same as min_shanks_label in OscillationEvents_Features. Only for the flag profiles now, no feature gets blanked below it

%Which pair describes the time course? (never both, they measure the same thing)
timing_pair = 1;
    % 1 = t_centroid + t_crest
    % 2 = rise_ms + decay_ms (swapped in below, both 'log'. NaN if the 10% point wasn't reached)

%Which frequency bands?
band_set = 1;
    % 1 = all seven
    % 2 = the five usual ones (4-8, 8-13, 13-30, 30-45, 55-80 Hz)
    % 3 = the two custom ones (8-20, 25-45 Hz)

%Which band power goes into the clustering? (never both at once, they measure the same thing)
band_measure = 1;
    % 1 = bandpow, event vs quiet periods (log10 ratio, bigger events score higher in every band)
    % 2 = bandshare, share of the event's total power (0-1, leaves event size out)

%TEMPORARY, for testing: turn the spectral features down so the group of them doesn't outvote the rest?
spec_weight = 1;
    % 0 = no, every feature counts the same
    % 1 = yes, each scaled spectral feature gets divided by sqrt(number of spectral features used)
    %the spectral features = the bands of band_set + peak_hz

%%%Analysis details%%%
npc_range = [3 5]; %keep this many principal components at least / at most (parallel analysis picks inside it)
n_pa = 200; %shuffles for the parallel analysis
Krange = 2:4; %numbers of clusters to try
gmm_reps = 20; %mixture fits from different starts, best one kept
gmm_reps_boot = 5; %same, for each bootstrap / null fit (faster)
gmm_reg = 1e-3; %small number added to the variances so a cluster can't collapse on repeated events

%stability
n_boot = 200; %bootstraps (events resampled within each recording)
jac_min = 0.5; %Jaccard overlap at or above this = the cluster came back in that run
stab_frac = 0.8; %a K is accepted only if every cluster comes back in at least this fraction of bootstraps
post_min = 0.8; %posterior below this = ambiguous

%null
n_null = 20; %shuffles of the shank onsets, each runs the whole pipeline
n_boot_null = 50; %bootstraps inside each null run

%counts per recording
min_test = 20; %clusters with fewer confident events in total are only described, not tested
n_perm = 5000; %permutations of the recording labels
n_boot_rate = 2000; %bootstraps for the rate intervals

rng_seed = 1; %same random numbers every run, so results repeat

%%%nothing else to fill in%%%

%only the bands you picked
bands_usual = {'bandpow_4_8','bandpow_8_13','bandpow_13_30','bandpow_30_45','bandpow_55_80'};
bands_custom = {'bandpow_8_20','bandpow_25_45'};
if band_set == 1
    bands_used = [bands_usual bands_custom];
elseif band_set == 2
    bands_used = bands_usual;
else
    bands_used = bands_custom;
end
notused = ismember(clust_feats(:,1),setdiff([bands_usual bands_custom],bands_used));
clust_feats(notused,:) = [];
spec_feats = [bands_used {'peak_hz'}]; %which features are spectral

%swap centroid + crest for rise + decay if you picked those
if timing_pair == 2
    clust_feats(strcmp(clust_feats(:,1),'t_centroid'),:) = {'rise_ms','log'};
    clust_feats(strcmp(clust_feats(:,1),'t_crest'),:) = {'decay_ms','log'};
end

%swap the bandpow features for the bandshare ones if you picked those
band_name = 'bandpow'; %goes in the file name
if band_measure == 2
    band_name = 'bandshare';
    clust_feats(:,1) = strrep(clust_feats(:,1),'bandpow_','bandshare_');
    spec_feats = strrep(spec_feats,'bandpow_','bandshare_');
end


%% Data Extraction: Load the event features (and the second-threshold ones if asked)
files_in = {feat_file};
if thr_check == 1
    files_in{2} = thr2_file;
end

dset = struct();
for d = 1:numel(files_in)
    if isfile(files_in{d}) == false
        error(['Feature file not found: ' files_in{d}])
    end
    L = load(files_in{d},'eventFeatures','fileReport','settings');
    tab = L.eventFeatures{prb};

    %events where no channel crossed z_thr have only NaN features, leave them out
    nocross = isnan(tab.onset_ms);
    dset(d).n_table = height(tab);
    dset(d).n_nocross = sum(nocross);
    tab = tab(nocross == false,:);

    dset(d).tab = tab;
    dset(d).rec = tab.file; %recording = file index of the Features run
    dset(d).fileReport = L.fileReport;
    dset(d).settings = L.settings;
    dset(d).dur_min = (L.fileReport.rec_s - 2*L.settings.detect.edge_s)/60; %min, oshkosh skips edge_s at both ends
    dset(d).shape_ok = tab.n_shanks >= min_shanks; %enough participating shanks for the flag profiles (interior start, starting shanks)
    dset(d).near_simul = dset(d).shape_ok & tab.shank_onset_range_ms <= L.settings.initial_window_ms; %all shanks start together, so speed and curvature are 0

    %raw clustering features, one row per event
    X = zeros(height(tab),size(clust_feats,1)); % [events x features]
    for f = 1:size(clust_feats,1)
        X(:,f) = tab.(clust_feats{f,1});
    end
    dset(d).X = X;
end
clear L tab X

%drop features with nothing in them (decided on the real events, same list for every run)
allnan = all(isnan(dset(1).X),1);
dropped_feats = clust_feats(allnan,1)';
feats = clust_feats(allnan == false,1)';
ftrans = clust_feats(allnan == false,2)';
nf = numel(feats);

%weight of each feature, applied after the median/IQR scaling (before it, the scaling would undo it)
isspec = ismember(feats,spec_feats);
feat_wt = ones(1,nf); % [1 x nf]
if spec_weight == 1
    feat_wt(isspec) = 1/sqrt(sum(isspec));
end

for d = 1:numel(dset)
    dset(d).X = dset(d).X(:,allnan == false); % [events x nf] raw units, NaN = missing
end


%% Data PreProcessing: Null propagation features (shank onsets shuffled within each event)
%only curvature and recruitment speed change; amplitude, duration, spectral and the rest stay as they are
rng(rng_seed)
nrun = 1 + thr_check + n_null;
runtype = ["real" repmat("thr2",1,thr_check) repmat("null",1,n_null)];
rundset = [1 repmat(2,1,thr_check) ones(1,n_null)]; %which dset each run's events come from
runX = cell(1,nrun); %{run} [events x nf] raw clustering features
runX{1} = dset(1).X;
if thr_check == 1
    runX{2} = dset(2).X;
end

so = dset(1).tab.shank_onset_ms; % [events x shanks] ms, NaN = shank not taking part
shank_pitch = dset(1).settings.shank_pitch; %mm
initial_window_ms = dset(1).settings.initial_window_ms; %ms, the one the Features run used, so real and null get the same rule
iC = strcmp(feats,'curvature');
iV = strcmp(feats,'recruit_speed_mm_ms');
for nn = 1:n_null
    Xn = dset(1).X;
    for ev = find(dset(1).tab.n_shanks >= 2)' %with 1 shank there's nothing to shuffle
        Ton = so(ev,:);
        shks = find(isnan(Ton) == false);
        Ton(shks) = Ton(shks(randperm(numel(shks)))); %the shuffle: same onsets, random participating shanks
        [Xn(ev,iV),Xn(ev,iC)] = oscillation_shankTravel_funct(Ton,initial_window_ms,shank_pitch); %same function as OscillationEvents_Features
    end
    runX{1 + thr_check + nn} = Xn;
end
clear Xn so Ton


%% Data Analysis: Scale, PCA, mixture fits and stability, for every run (real, threshold check, nulls)
%a few one-liners used below
comb2 = @(x) sum(x(:).*(x(:)-1)/2); %number of pairs in each count, summed
ari = @(C) (comb2(C) - comb2(sum(C,2))*comb2(sum(C,1))/comb2(sum(C(:)))) / ...
    ((comb2(sum(C,2)) + comb2(sum(C,1)))/2 - comb2(sum(C,2))*comb2(sum(C,1))/comb2(sum(C(:)))); %adjusted Rand index of a contingency table (1 = same partition, 0 = chance)
proj = @(z,W,mu) (W(isnan(z) == false,:) \ (z(isnan(z) == false) - mu(isnan(z) == false))')'; %PC scores from only the features an event has (least squares; = (z-mu)*W when nothing is missing)
gmopts = statset('MaxIter',1000);
Kmax = max(Krange);

%convergence warnings would print hundreds of times, they get counted in n_noconv instead
wids = {'stats:gmdistribution:FailedToConverge','stats:gmdistribution:FailedToConvergeReps', ...
    'stats:kmeans:FailedToConverge','stats:kmeans:FailedToConvergeRep'};
for i = 1:numel(wids)
    warning('off',wids{i})
end

fits = struct();
tic
for r = 1:nrun
    disp(['Classes: Run ' num2str(r) ' of ' num2str(nrun) ' (' char(runtype(r)) ')'])
    rec = dset(rundset(r)).rec;
    recs = unique(rec)';
    nev = numel(rec);
    if runtype(r) == "null"
        nb = n_boot_null;
    else
        nb = n_boot;
    end
    n_noconv = 0;

    %transform the heavy-tailed features
    Xt = runX{r};
    if r == 1
        %asinh_sc = median(abs(Xt),1,'omitnan');  <- replaced: many events have speed or curvature 0, which pulled it down (to 0 if they're half of them)
        Xa = abs(Xt);
        Xa(Xa == 0) = NaN;
        asinh_sc = median(Xa,1,'omitnan'); %typical nonzero size of each feature on the real events, the same for every run
        asinh_sc(isnan(asinh_sc)) = 1;
    end
    for f = 1:nf
        x = Xt(:,f);
        if strcmp(ftrans{f},'log') == true
            x(x < 1) = 1; %NaN stays NaN
            Xt(:,f) = log10(x);
        elseif strcmp(ftrans{f},'asinh') == true
            %asinh only squashes values well above 1, so divide by the typical size first
            %(velocity in mm/ms is mostly << 1, so plain asinh left its tail hundreds of IQRs out and it took over the PCA)
            %Xt(:,f) = asinh(x);  <- replaced, see above
            Xt(:,f) = asinh(x/asinh_sc(f));
        end
    end
    n_inf = sum(isinf(Xt(:)));
    Xt(isinf(Xt)) = NaN; %shouldn't happen anymore, counted in the QC table

    %robust scale from all pooled events (median and IQR), never per recording
    med = median(Xt,1,'omitnan');
    q = prctile(Xt,[25 75],1); %prctile skips NaN
    sc = q(2,:) - q(1,:);
    fb = sc == 0; %IQR of 0 (feature mostly one value): use its SD instead
    sd = std(Xt,0,1,'omitnan');
    sc(fb) = sd(fb);
    sc(sc == 0) = 1; %a constant feature, it's all 0 after centering anyway
    Z = (Xt - med)./sc; % [events x nf]
    Zw = Z.*feat_wt; %weighted copy for the PCA and the clustering. Z stays unweighted for the cluster profiles

    %PCA on the events that have every feature
    cc = all(isnan(Zw) == false,2);
    ncc = sum(cc);
    [W,~,latent] = pca(Zw(cc,:)); %W [nf x components]. More outputs would make pca warn about collinear features (e.g. n_shanks and foot_shank_mm)
    mu = mean(Zw(cc,:),1); % [1 x nf] the centering pca used

    %parallel analysis: eigenvalues of the same data with each feature shuffled on its own
    Zc = Zw(cc,:);
    pa_ev = zeros(n_pa,nf);
    for i = 1:n_pa
        Zs = Zc;
        for f = 1:nf
            Zs(:,f) = Zc(randperm(ncc),f);
        end
        pa_ev(i,:) = sort(eig(cov(Zs)),'descend')';
    end
    pa95 = prctile(pa_ev,95,1); % [1 x nf] 95th percentile of the shuffled eigenvalues
    npc_pa = find(latent(:)' <= pa95(1:numel(latent)),1) - 1; %components above the shuffles, from the first
    if isempty(npc_pa) == true
        npc_pa = numel(latent);
    end
    npc = min(max(npc_pa,npc_range(1)),npc_range(2));

    %scores for every event, from the features it has
    S = zeros(nev,npc); % [events x npc]
    for ev = 1:nev
        S(ev,:) = proj(Zw(ev,:),W(:,1:npc),mu);
    end

    %name each component by its 3 biggest loadings
    pc_names = strings(1,npc);
    for p = 1:npc
        [~,ix] = sort(abs(W(:,p)),'descend');
        nm = "PC" + p + ":";
        for k = 1:min(3,nf)
            if W(ix(k),p) >= 0
                nm = nm + " +" + feats{ix(k)};
            else
                nm = nm + " -" + feats{ix(k)};
            end
        end
        pc_names(p) = nm;
    end

    %Gaussian mixture, diagonal covariance, K = 1 (for the null comparison) up to Kmax
    gm = cell(1,Kmax);
    bic = nan(1,Kmax);
    post = cell(1,Kmax);
    hard = cell(1,Kmax);
    ord = cell(1,Kmax);
    for K = 1:Kmax
        gm{K} = fitgmdist(S,K,'CovarianceType','diagonal','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
        n_noconv = n_noconv + (gm{K}.Converged == false);
        bic(K) = gm{K}.BIC;
        pK = posterior(gm{K},S); % [events x K]
        [~,hK] = max(pK,[],2);
        [~,ord{K}] = sort(accumarray(hK,1,[K 1]),'descend'); %cluster 1 = the biggest
        post{K} = pK(:,ord{K});
        [~,hard{K}] = max(post{K},[],2);
    end

    %bootstrap: resample events within each recording, refit, match each cluster to the full fit
    stab = cell(1,Kmax); %{K} [boots x clusters] Jaccard of each cluster with its match
    stab_fr = cell(1,Kmax); %{K} [1 x clusters] fraction of bootstraps it came back in
    pass = false(1,Kmax);
    for K = Krange
        jac = zeros(nb,K);
        for b = 1:nb
            idx = zeros(nev,1);
            pos = 0;
            for rr = recs
                ii = find(rec == rr);
                idx(pos+1:pos+numel(ii)) = ii(randi(numel(ii),numel(ii),1));
                pos = pos + numel(ii);
            end
            g = fitgmdist(S(idx,:),K,'CovarianceType','diagonal','Replicates',gmm_reps_boot,'RegularizationValue',gmm_reg,'Options',gmopts);
            n_noconv = n_noconv + (g.Converged == false);
            [~,lb] = max(posterior(g,S),[],2); %bootstrap model's labels for every event

            %Jaccard of every full-fit cluster with every bootstrap cluster, then the best one-to-one match
            C = accumarray([hard{K} lb],1,[K K]);
            J = C./(sum(C,2) + sum(C,1) - C);
            J(isnan(J)) = 0;
            M = matchpairs(1 - J,10); % [K x 2] full-fit cluster, bootstrap cluster
            jac(b,M(:,1)) = J(sub2ind([K K],M(:,1),M(:,2)));
        end
        stab{K} = jac;
        stab_fr{K} = mean(jac >= jac_min,1);
        pass(K) = all(stab_fr{K} >= stab_frac);
    end

    %pick K: lowest BIC among the stable K's (if none is stable, lowest BIC, marked not accepted)
    Kok = Krange(pass(Krange));
    if isempty(Kok) == false
        [~,i] = min(bic(Kok));
        Kbest = Kok(i);
        accepted = true;
    else
        [~,i] = min(bic(Krange));
        Kbest = Krange(i);
        accepted = false;
    end

    %labels: confident if the posterior is at least post_min, else ambiguous (0)
    P = post{Kbest};
    [pmax,lab_hard] = max(P,[],2);
    lab = lab_hard;
    lab(pmax < post_min) = 0;

    %k-means on the same scores as a check (adjusted Rand index with the mixture's labels)
    km = kmeans(S,Kbest,'Replicates',20,'MaxIter',1000);
    km_ari = ari(accumarray([lab_hard km],1,[Kbest Kbest]));

    %leave one recording out: fit without it, assign its events, compare with the full fit
    loro_agree = nan(numel(recs),1); %fraction of held-out events with the same cluster
    loro_ari = nan(numel(recs),1);
    loro_jac = nan(numel(recs),Kbest); %does each cluster show up again (Jaccard on the training events)
    for i = 1:numel(recs)
        test = rec == recs(i);
        g = fitgmdist(S(test == false,:),Kbest,'CovarianceType','diagonal','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
        n_noconv = n_noconv + (g.Converged == false);
        [~,lr] = max(posterior(g,S),[],2);
        C = accumarray([lab_hard(test == false) lr(test == false)],1,[Kbest Kbest]);
        J = C./(sum(C,2) + sum(C,1) - C);
        J(isnan(J)) = 0;
        M = matchpairs(1 - J,10);
        map = zeros(Kbest,1);
        map(M(:,2)) = M(:,1); %fold cluster -> full-fit cluster
        loro_jac(i,M(:,1)) = J(sub2ind([Kbest Kbest],M(:,1),M(:,2)));
        lt = map(lr(test));
        loro_agree(i) = mean(lt == lab_hard(test));
        loro_ari(i) = ari(accumarray([lab_hard(test) lt],1,[Kbest Kbest]));
    end

    %keep everything of this run
    fits(r).type = runtype(r);
    fits(r).Xt = Xt;
    fits(r).med = med;
    fits(r).sc = sc;
    fits(r).n_scale_fallback = sum(fb);
    fits(r).n_inf = n_inf;
    fits(r).Z = Z; %unweighted
    fits(r).feat_wt = feat_wt;
    fits(r).n_cc = ncc;
    fits(r).W = W;
    fits(r).latent = latent;
    fits(r).pa95 = pa95;
    fits(r).npc_pa = npc_pa;
    fits(r).npc = npc;
    fits(r).mu = mu;
    fits(r).pc_names = pc_names;
    fits(r).S = S;
    fits(r).gm = gm;
    fits(r).bic = bic;
    fits(r).ord = ord;
    fits(r).stab = stab;
    fits(r).stab_frac = stab_fr;
    fits(r).pass = pass;
    fits(r).K = Kbest;
    fits(r).accepted = accepted;
    fits(r).post = P;
    fits(r).pmax = pmax;
    fits(r).lab_hard = lab_hard;
    fits(r).lab = lab;
    fits(r).km_ari = km_ari;
    fits(r).loro_rec = recs(:);
    fits(r).loro_agree = loro_agree;
    fits(r).loro_ari = loro_ari;
    fits(r).loro_jac = loro_jac;
    fits(r).n_noconv = n_noconv;
end
for i = 1:numel(wids)
    warning('on',wids{i})
end
elapsed_time = toc;
fprintf('execution time: %.2f seconds\n', elapsed_time);
clear Xt Z Zw Zc Zs S W gm post hard P g


%% Data Analysis: Stability reports (real events)
R1 = fits(1);
K = R1.K;
rec = dset(1).rec;

%every K tried: BIC and how stable its clusters are
kReport = table(Krange(:),R1.bic(Krange)',zeros(numel(Krange),1),R1.pass(Krange)', ...
    'VariableNames',{'K','BIC','min_repro_frac','passes'});
for i = 1:numel(Krange)
    kReport.min_repro_frac(i) = min(R1.stab_frac{Krange(i)});
end

%the chosen K, per cluster
stabReport = table((1:K)',accumarray(R1.lab_hard,1,[K 1]),accumarray(R1.lab(R1.lab > 0),1,[K 1]), ...
    R1.stab_frac{K}',mean(R1.stab{K},1)',min(R1.loro_jac,[],1)', ...
    'VariableNames',{'cluster','n_hard','n_confident','boot_repro_frac','boot_mean_jaccard','loro_min_jaccard'});

loroReport = table(R1.loro_rec,dset(1).fileReport.condition(R1.loro_rec),R1.loro_agree,R1.loro_ari,R1.loro_jac, ...
    'VariableNames',{'file','condition','heldout_agree','heldout_ari','cluster_jaccard'});


%% Data Analysis: Null comparison (shuffled shank onsets)
%how clear is each run's clustering? the same numbers for the real run and every null
inull = find(runtype == "null");
irun = [1 inull];
nullReport = table(runtype(irun)',zeros(numel(irun),1),false(numel(irun),1),zeros(numel(irun),1), ...
    zeros(numel(irun),1),zeros(numel(irun),1),zeros(numel(irun),1), ...
    'VariableNames',{'run','K','accepted','dBIC_per_event','frac_confident','min_repro_frac','ari_vs_real'});
for i = 1:numel(irun)
    Rn = fits(irun(i));
    nullReport.K(i) = Rn.K;
    nullReport.accepted(i) = Rn.accepted;
    nullReport.dBIC_per_event(i) = (Rn.bic(1) - Rn.bic(Rn.K))/numel(Rn.lab); %how much better than one cluster
    nullReport.frac_confident(i) = mean(Rn.lab > 0);
    nullReport.min_repro_frac(i) = min(Rn.stab_frac{Rn.K});
    nullReport.ari_vs_real(i) = ari(accumarray([R1.lab_hard Rn.lab_hard],1,[R1.K Rn.K])); %same events, so the partitions compare directly
end

%fraction of nulls at least as clear as the real events (+1 so it's never 0)
nullSummary = table(["dBIC_per_event";"frac_confident";"min_repro_frac"],zeros(3,1),zeros(3,1),zeros(3,1), ...
    'VariableNames',{'measure','real','null_median','p_null'});
nn = nullReport(2:end,:);
meas = nullSummary.measure;
for i = 1:3
    nullSummary.real(i) = nullReport.(meas(i))(1);
    nullSummary.null_median(i) = median(nn.(meas(i)));
    nullSummary.p_null(i) = (1 + sum(nn.(meas(i)) >= nullSummary.real(i)))/(1 + height(nn));
end
clear nn Rn


%% Data Analysis: Threshold check (second detection threshold)
thrReport = table();
thr_ari = NaN; %stay empty without a threshold check, so the save always finds them
thr_jac = [];
if thr_check == 1
    R2 = fits(2);

    %the second threshold's events through the real run's scaling, PCA and mixture
    Zx = (R2.Xt - R1.med)./R1.sc.*R1.feat_wt; %weighted too, the PCA was fit on weighted features
    Sx = zeros(size(Zx,1),R1.npc);
    for ev = 1:size(Zx,1)
        Sx(ev,:) = proj(Zx(ev,:),R1.W(:,1:R1.npc),R1.mu);
    end
    Px = posterior(R1.gm{K},Sx);
    Px = Px(:,R1.ord{K});
    [~,lx] = max(Px,[],2);

    %do the real clusters and the second threshold's own clusters split these events the same way?
    C = accumarray([lx R2.lab_hard],1,[K R2.K]);
    J = C./(sum(C,2) + sum(C,1) - C);
    J(isnan(J)) = 0;
    M = matchpairs(1 - J,10);
    thr_jac = nan(1,K); %each real cluster's best one-to-one match among the second threshold's clusters
    thr_jac(M(:,1)) = J(sub2ind(size(J),M(:,1),M(:,2)));

    thrReport = table(["real";"thr2"],[dset(1).settings.detect.lo_mad; dset(2).settings.detect.lo_mad], ...
        [dset(1).settings.z_thr; dset(2).settings.z_thr],[numel(R1.lab); numel(R2.lab)],[R1.K; R2.K], ...
        [R1.accepted; R2.accepted],[sum(R1.lab == 0); sum(R2.lab == 0)],[min(R1.stab_frac{R1.K}); min(R2.stab_frac{R2.K})], ...
        'VariableNames',{'run','lo_mad','z_thr','n_events','K','accepted','n_ambiguous','min_repro_frac'});
    thr_ari = ari(C); %real model vs the second threshold's own fit, on the second threshold's events
    clear Zx Sx Px C J M
end


%% Data Analysis: Counts per recording, rates, and the cluster x recording test
nfiles = height(dset(1).fileReport);
dur_min = dset(1).dur_min;
lab1 = R1.lab;
lab1(lab1 == 0) = K + 1; %ambiguous = last column

%counts, rate per minute, proportion of each recording's events
count = accumarray([rec lab1],1,[nfiles K+1]); % [files x clusters + ambiguous]
n_events = sum(count,2);
rate = count./dur_min; %events per min
prop = count./n_events; %NaN for a recording without events

%Poisson bootstrap of each recording's rates: a Poisson(n events) number of its events, drawn with replacement
rate_lo = zeros(nfiles,K+1);
rate_hi = zeros(nfiles,K+1);
for i = 1:nfiles
    ii = find(rec == i);
    bt = zeros(n_boot_rate,K+1);
    for b = 1:n_boot_rate
        nstar = poissrnd(numel(ii));
        if nstar > 0 && isempty(ii) == false
            pick = ii(randi(numel(ii),nstar,1));
            bt(b,:) = accumarray(lab1(pick),1,[K+1 1])'/dur_min(i);
        end
    end
    rate_lo(i,:) = prctile(bt,2.5,1);
    rate_hi(i,:) = prctile(bt,97.5,1);
end

recReport = table((1:nfiles)',dset(1).fileReport.condition,dur_min,n_events,count(:,K+1),count,rate,rate_lo,rate_hi,prop, ...
    'VariableNames',{'file','condition','dur_min','n_events','n_ambiguous','count','rate_per_min','rate_ci_lo','rate_ci_hi','prop'});

%does the cluster mix differ across recordings? only confident events of clusters with min_test or more
ktest = find(sum(count(:,1:K),1) >= min_test);
testReport = table(string(num2str(ktest)),NaN,NaN,NaN,NaN,n_perm,'VariableNames',{'clusters_tested','G','df','p_poisson','p_perm','n_perm'});
if numel(ktest) >= 2
    sel = ismember(R1.lab,ktest);
    rs = rec(sel);
    [~,ls] = ismember(R1.lab(sel),ktest); %tested clusters renumbered 1..n
    O = accumarray([rs ls],1,[nfiles numel(ktest)]);
    O = O(sum(O,2) > 0,:); %recordings without any of these events carry no information on the mix
    %G = deviance of the Poisson model count ~ recording + cluster (offset log duration) against
    %the saturated count ~ recording x cluster, so this is the likelihood-ratio test of the interaction
    E = sum(O,2)*sum(O,1)/sum(O(:));
    G = 2*sum(O(O > 0).*log(O(O > 0)./E(O > 0)));
    df = (size(O,1) - 1)*(size(O,2) - 1);

    %permutation: shuffle the recording labels among these events
    Gp = zeros(n_perm,1);
    for i = 1:n_perm
        Op = accumarray([rs(randperm(numel(rs))) ls],1,[nfiles numel(ktest)]);
        Op = Op(sum(Op,2) > 0,:);
        Ep = sum(Op,2)*sum(Op,1)/sum(Op(:));
        Gp(i) = 2*sum(Op(Op > 0).*log(Op(Op > 0)./Ep(Op > 0)));
    end
    testReport.G = G;
    testReport.df = df;
    testReport.p_poisson = 1 - chi2cdf(G,df);
    testReport.p_perm = (1 + sum(Gp >= G))/(1 + n_perm);
end
clear bt pick O E Op Ep Gp


%% Data Analysis: Cluster profiles
tab = dset(1).tab;
rown = [compose("cluster %d",(1:K)'); "ambiguous"];

%mean of each feature per cluster: raw units (the features as clustered) and scaled
prof = nan(K+1,nf);
profz = nan(K+1,nf);
ncl = zeros(K+1,1);
for k = 1:K+1
    sel = lab1 == k;
    ncl(k) = sum(sel);
    prof(k,:) = mean(dset(1).X(sel,:),1,'omitnan');
    profz(k,:) = mean(R1.Z(sel,:),1,'omitnan');
end
clusterProfile = addvars(array2table(prof,'VariableNames',feats,'RowNames',cellstr(rown)),ncl,'Before',1,'NewVariableNames','n_events');
clusterProfile_z = addvars(array2table(profz,'VariableNames',feats,'RowNames',cellstr(rown)),ncl,'Before',1,'NewVariableNames','n_events');

%derived propagation labels in each cluster (counts)
plabs = ["linear","diverging","converging","other","too few shanks"];
ov = zeros(K+1,numel(plabs));
for k = 1:K+1
    for j = 1:numel(plabs)
        ov(k,j) = sum(lab1 == k & tab.prop_label == plabs(j));
    end
end
labelOverlap = array2table(ov,'VariableNames',cellstr(replace(plabs,' ','_')),'RowNames',cellstr(rown));

%the categorical flags, kept out of the clustering, per cluster
%(starting shanks are a clustering feature now, so they're in clusterProfile. The new flags say where a cluster leans on a fallback or a default value)
flagProfile = table(zeros(K+1,1),nan(K+1,1),zeros(K+1,1),zeros(K+1,1),zeros(K+1,1),nan(K+1,1),nan(K+1,1), ...
    zeros(K+1,1),zeros(K+1,1),zeros(K+1,1),zeros(K+1,1), ...
    'VariableNames',{'frac_stim_during','frac_earliest_interior','frac_both_probes','frac_V1_only','frac_S1_only','frac_simultaneous','median_probe_lag_ms', ...
    'frac_single_shank','frac_speed_tie','frac_fallback_within','frac_fallback_between'}, ...
    'RowNames',cellstr(rown));
for k = 1:K+1
    sel = lab1 == k;
    shp = sel & dset(1).shape_ok; %an interior start only means something with enough shanks
    flagProfile.frac_stim_during(k) = mean(tab.stim_during(sel));
    flagProfile.frac_earliest_interior(k) = mean(tab.earliest_interior(shp));
    flagProfile.frac_both_probes(k) = mean(tab.probe_state(sel) == "both");
    flagProfile.frac_V1_only(k) = mean(tab.probe_state(sel) == "V1 only");
    flagProfile.frac_S1_only(k) = mean(tab.probe_state(sel) == "S1 only");
    flagProfile.frac_simultaneous(k) = mean(tab.simultaneous(sel & tab.probe_state == "both"));
    flagProfile.median_probe_lag_ms(k) = median(tab.probe_lag_ms(sel),'omitnan');
    flagProfile.frac_single_shank(k) = mean(tab.single_shank(sel));
    flagProfile.frac_speed_tie(k) = mean(tab.speed_tie(sel));
    flagProfile.frac_fallback_within(k) = mean(tab.fallback_within(sel));
    flagProfile.frac_fallback_between(k) = mean(tab.fallback_between(sel));
end

%the event table with its cluster, for R and later analyses
classTable = tab;
classTable.rec_dur_min = dur_min(rec);
classTable.shape_ok = dset(1).shape_ok;
classTable.cluster = R1.lab; %0 = ambiguous
classTable.cluster_hard = R1.lab_hard;
classTable.pmax = R1.pmax;
classTable.posterior = R1.post; % [events x K]
classTable.pc_score = R1.S; % [events x npc]

%QC of the runs that have their own events
iq = find(runtype ~= "null");
qcReport = table(runtype(iq)',zeros(numel(iq),1),zeros(numel(iq),1),zeros(numel(iq),1),zeros(numel(iq),1), ...
    zeros(numel(iq),1),zeros(numel(iq),1),zeros(numel(iq),1),zeros(numel(iq),1),zeros(numel(iq),1), ...
    'VariableNames',{'run','n_in_table','n_no_crossing','n_used','n_below_min_shanks','n_near_simul','n_complete','n_scale_fallback','n_inf_to_nan','n_noconv'});
for i = 1:numel(iq)
    D = dset(rundset(iq(i)));
    qcReport.n_in_table(i) = D.n_table;
    qcReport.n_no_crossing(i) = D.n_nocross;
    qcReport.n_used(i) = height(D.tab);
    qcReport.n_below_min_shanks(i) = sum(D.shape_ok == false);
    qcReport.n_near_simul(i) = sum(D.near_simul);
    qcReport.n_complete(i) = fits(iq(i)).n_cc;
    qcReport.n_scale_fallback(i) = fits(iq(i)).n_scale_fallback;
    qcReport.n_inf_to_nan(i) = fits(iq(i)).n_inf;
    qcReport.n_noconv(i) = fits(iq(i)).n_noconv;
end
clear D sel shp ov prof


%% Data Visualization: PCA, cluster choice, clusters, rates, null
if plotfigs == 1
    prbname = ['probe ' num2str(dset(1).settings.probes(prb))];
    clr = lines(K);
    grey = [0.6 0.6 0.6];

    %components: eigenvalues vs the shuffles, and the loadings
    figure()
    set(gcf, 'Position', get(0, 'Screensize'));
    subplot(1,2,1)
    hold on
    plot(R1.latent,'o-')
    plot(R1.pa95,'--')
    xline(R1.npc + 0.5)
    hold off
    xlabel('component')
    ylabel('eigenvalue')
    legend({'events','95th pct of shuffles','kept'})
    title(['Parallel analysis: ' num2str(R1.npc_pa) ' above the shuffles, ' num2str(R1.npc) ' kept'])
    subplot(1,2,2)
    lim = max(abs(R1.W(:,1:R1.npc)),[],'all');
    imagesc(R1.W(:,1:R1.npc))
    clim([-lim lim])
    colorbar
    yticks(1:nf)
    yticklabels(strrep(feats,'_','\_'))
    xticks(1:R1.npc)
    title('Loadings')
    sgtitle([animal ' ' prbname ' PCA of event features'])
    annotation('textbox',[0.55 0.01 0.45 0.06],'String',cellstr(strrep(R1.pc_names,'_','\_')),'EdgeColor','none','FontSize',8)

    %number of clusters: BIC and bootstrap stability
    figure()
    subplot(1,2,1)
    hold on
    plot(1:Kmax,R1.bic,'o-')
    plot(K,R1.bic(K),'r*','MarkerSize',12)
    hold off
    xlabel('K')
    ylabel('BIC')
    xticks(1:Kmax)
    if R1.accepted == true
        title(['K = ' num2str(K) ' (lowest BIC that passes)'])
    else
        title(['K = ' num2str(K) ' NOT accepted (no K passes stability)'])
    end
    subplot(1,2,2)
    hold on
    for Kk = Krange
        plot(Kk*ones(1,Kk),R1.stab_frac{Kk},'ko')
    end
    yline(stab_frac,'--')
    hold off
    xlim([Krange(1)-0.5 Krange(end)+0.5])
    ylim([0 1])
    xticks(Krange)
    xlabel('K')
    ylabel('fraction of bootstraps the cluster came back')
    title('Bootstrap stability of each cluster')
    sgtitle([animal ' ' prbname ' cluster number'])

    %events in PC space, by cluster (ambiguous in grey)
    figure()
    set(gcf, 'Position', get(0, 'Screensize'));
    pcpairs = [1 2; 1 3; 2 3];
    pcpairs = pcpairs(all(pcpairs <= R1.npc,2),:);
    for sp = 1:size(pcpairs,1)
        subplot(1,size(pcpairs,1),sp)
        hold on
        plot(R1.S(R1.lab == 0,pcpairs(sp,1)),R1.S(R1.lab == 0,pcpairs(sp,2)),'.','Color',grey,'MarkerSize',10)
        for k = 1:K
            plot(R1.S(R1.lab == k,pcpairs(sp,1)),R1.S(R1.lab == k,pcpairs(sp,2)),'.','Color',clr(k,:),'MarkerSize',14)
        end
        hold off
        xlabel(strrep(R1.pc_names(pcpairs(sp,1)),'_','\_'))
        ylabel(strrep(R1.pc_names(pcpairs(sp,2)),'_','\_'))
    end
    legend(["ambiguous" compose("cluster %d",1:K)])
    sgtitle([animal ' ' prbname ' clusters (k-means ARI ' num2str(R1.km_ari,'%.2f') ')'])

    %cluster profiles (scaled feature means)
    figure()
    lim = max(abs(profz),[],'all');
    imagesc(profz') % [features x clusters]
    clim([-lim lim])
    colorbar
    yticks(1:nf)
    yticklabels(strrep(feats,'_','\_'))
    xticks(1:K+1)
    xticklabels(cellstr(rown))
    title([animal ' ' prbname ' cluster profiles (mean scaled feature)'])

    %rates per recording with bootstrap intervals, and each recording's cluster mix
    figure()
    set(gcf, 'Position', get(0, 'Screensize'));
    subplot(1,2,1)
    hold on
    hb = bar(rate);
    for k = 1:K+1
        if k <= K
            hb(k).FaceColor = clr(k,:);
        else
            hb(k).FaceColor = grey;
        end
        errorbar(hb(k).XEndPoints,rate(:,k),rate(:,k) - rate_lo(:,k),rate_hi(:,k) - rate(:,k),'k','LineStyle','none')
    end
    hold off
    xticks(1:nfiles)
    xticklabels(strrep(cellstr(dset(1).fileReport.condition),'_','\_'))
    ylabel('events per min')
    legend(hb,rown)
    title('Rate per cluster (95% Poisson bootstrap)')
    subplot(1,2,2)
    hb = bar(prop,'stacked');
    for k = 1:K+1
        if k <= K
            hb(k).FaceColor = clr(k,:);
        else
            hb(k).FaceColor = grey;
        end
    end
    xticks(1:nfiles)
    xticklabels(strrep(cellstr(dset(1).fileReport.condition),'_','\_'))
    ylabel('fraction of the recording''s events')
    title(['Cluster mix across recordings (G test p = ' num2str(testReport.p_poisson,'%.3g') ', permutation p = ' num2str(testReport.p_perm,'%.3g') ')'])
    sgtitle([animal ' ' prbname ' events per recording (one animal)'])

    %null: how clear the clustering is with shuffled shank onsets, real value as the line
    if n_null > 0
        figure()
        nn = nullReport(2:end,:);
        nmeas = {'dBIC_per_event','frac_confident','min_repro_frac','ari_vs_real'};
        for i = 1:numel(nmeas)
            subplot(1,numel(nmeas),i)
            histogram(nn.(nmeas{i}))
            xline(nullReport.(nmeas{i})(1),'r','LineWidth',2)
            xlabel(strrep(nmeas{i},'_','\_'))
        end
        sgtitle([animal ' ' prbname ' null (shank onsets shuffled), red = real'])
        clear nn
    end
end


%% Data Extraction: Save
if savecls == 1
    disp('Classes: Saving classification results')
    if isfolder(out_dir) == false
        mkdir(out_dir)
    end
    settings_cls = struct('feat_file',feat_file,'thr_check',thr_check,'thr2_file',thr2_file,'prb',prb, ...
        'min_shanks',min_shanks,'npc_range',npc_range,'n_pa',n_pa,'Krange',Krange,'gmm_reps',gmm_reps, ...
        'gmm_reps_boot',gmm_reps_boot,'gmm_reg',gmm_reg,'n_boot',n_boot,'jac_min',jac_min,'stab_frac',stab_frac, ...
        'post_min',post_min,'n_null',n_null,'n_boot_null',n_boot_null,'min_test',min_test,'n_perm',n_perm, ...
        'n_boot_rate',n_boot_rate,'rng_seed',rng_seed);
    settings_cls.clust_feats = clust_feats;
    settings_cls.feats_used = feats;
    settings_cls.dropped_feats = dropped_feats;
    settings_cls.band_measure = band_measure; %1 = bandpow, 2 = bandshare
    settings_cls.spec_weight = spec_weight;
    settings_cls.spec_feats = spec_feats;
    settings_cls.feat_wt = feat_wt; %same order as feats_used
    settings_cls.band_set = band_set; %1 = all seven, 2 = the five usual, 3 = the two custom
    settings_cls.timing_pair = timing_pair; %1 = centroid + crest, 2 = rise + decay
    settings_cls.initial_window_ms = initial_window_ms; %from the Features run
    fname = sprintf([animal '-EventClasses-probe' num2str(dset(1).settings.probes(prb)) '-' band_name '-bandset' num2str(band_set) '-timing' num2str(timing_pair) '-specweight' num2str(spec_weight)]); %every combination of these settings gets its own files
    save([out_dir '\' fname],'classTable','recReport','testReport','clusterProfile','clusterProfile_z','labelOverlap', ...
        'flagProfile','kReport','stabReport','loroReport','nullReport','nullSummary','thrReport','thr_ari','thr_jac','qcReport','fits','settings_cls');
    writetable(classTable,[out_dir '\' fname '.csv']); %posterior and pc_score split into one column each
    disp('saved')
end


%% Post-run report
disp('---------- Event classification report ----------')
disp(['ONE ANIMAL (' animal ', probe ' num2str(dset(1).settings.probes(prb)) '): every cluster or rate difference below is a within-animal observation, not evidence about the population.'])
disp(['Band power measure clustered: ' band_name ', band_set ' num2str(band_set) ', timing_pair ' num2str(timing_pair)])
disp(['spec_weight = ' num2str(spec_weight) ' (1 = spectral features turned down, each x ' num2str(1/sqrt(sum(isspec)),'%.2f') ' after scaling; 0 = off), ' num2str(sum(isspec)) ' spectral features used'])
disp(['QC (n_near_simul = events with ' num2str(min_shanks) '+ shanks that all start within ' num2str(initial_window_ms) ' ms, speed and curvature 0; n_complete = events with every feature; n_scale_fallback = features with IQR 0 scaled by SD):'])
disp(qcReport)
if isempty(dropped_feats) == false
    disp(['Features dropped (all NaN): ' strjoin(dropped_feats,', ')])
end
disp('Components kept:')
disp(R1.pc_names')
disp('Every K tried (passes = every cluster back in >= stab_frac of bootstraps):')
disp(kReport)
if R1.accepted == false
    disp('NO K passed the stability check: the clusters below are the lowest-BIC fit, describe them, don''t trust them.')
end
disp(['k-means vs mixture ARI = ' num2str(R1.km_ari,'%.2f') ' (well below ~0.5 = they disagree, so the structure is weak)'])
disp('Chosen K, per cluster:')
disp(stabReport)
disp('Leave one recording out:')
disp(loroReport)
disp('Per recording (count / rate_per_min / prop columns = clusters 1..K, then ambiguous):')
disp(recReport)
disp(['Cluster mix across recordings (clusters with >= ' num2str(min_test) ' confident events):'])
disp(testReport)
disp('Cluster profiles (feature means, raw units):')
disp(clusterProfile)
disp('Derived propagation labels per cluster:')
disp(labelOverlap)
disp(flagProfile)
if n_null > 0
    disp('Null (shank onsets shuffled): if the nulls are as clear as the real run (p_null large) and ari_vs_real is high, the clusters come from amplitude / duration / spectra, not propagation')
    disp(nullSummary)
    disp(['median ARI null vs real = ' num2str(median(nullReport.ari_vs_real(2:end)),'%.2f')])
end
if thr_check == 1
    disp('Threshold check:')
    disp(thrReport)
    disp(['real model vs second threshold''s own fit, on its events: ARI = ' num2str(thr_ari,'%.2f') ', matched Jaccard per real cluster = ' num2str(thr_jac,'%.2f ')])
end
