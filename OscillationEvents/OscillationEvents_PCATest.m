%% OscillationEvents_PCATest.m
%
% Description: What do the clustering features do in a PCA, before any clustering? Helps
%   decide whether to take more of them out. Only loads what OscillationEvents_Features
%   saved, no clustering, and changes nothing that's already saved. Every animal and
%   probe gets its own PCA:
%     1. prepare: transform each feature (feat_list), then z-score it. Histograms of
%        before and after, to spot extreme values
%     2. PCA + parallel analysis: a component is kept if its variance is above the 95th
%        percentile of shuffled data, up to the first one that isn't. Nothing gets thrown
%        away: all components are saved, kept only marks them
%     3. heatmap: Pearson r of every feature with every component, and how much of each
%        component is explained by things that were not in the PCA (recording, stim, ...)
%     4. scatter plots of the first components, the same points colored many ways
%     5. repeatability: do the components come back when the events are resampled, and in
%        the other animals?
%     6. leave out: how much do the distances between events change without a feature, or
%        without a whole group?
%     7. all animals together: one PCA on every event of every animal (per probe), with the
%        same checks and figures, to see whether the animals and recordings overlap. Also:
%        do its components come back without one of the animals, and in each one's own PCA?
%   oscillation_pcaViewer(<saved file>) then opens the events in 3D.
%
% Inputs:
%   animals (cell of strings) - animal IDs, e.g. {'20260921-p8'}
%   save_directory (string) - same as OscillationEvents_Features
%   res_dir (string) - results go here, one folder per animal
%   prbs (double, 1 x probes) - probe numbers, looked up in each animal's settings.probes
%   prb_names (cell of strings, 1 x probes) - area of each of prbs, for titles and file names
%   cond_include (cell of strings) - recordings to use, by words in their condition
%     name (case ignored). Empty = all of them
%   savecheck, close_figs (0/1) - save everything / close each figure once it's saved
%   feat_list (cell, features x 3) - column of eventFeatures, group (row of group_names),
%     transform ('log', 'asinh' or 'none'). Same for all animals
%   floor1_feats (cell of strings) - logged features whose values under 1 are set to 1 first
%   spec_feats (cell of strings), spec_weight (0/1) - the spectral features, and whether
%     they get divided by sqrt(how many there are) after the z-scoring
%   meta_list, color_list (cell, n x 2) - eventFeatures columns for the bottom of the
%     heatmap / the scatter colors, 'cat' (categories, in color_list also counts) or
%     'num' (numbers)
%   n_pa, npc_min, npair_pc, n_boot, max_dist_ev, rng_seed, ignore_settings - see setup
%   Loaded per animal from <save_directory>\OscillationEvents\<animal>\<animal>-EventFeatures.mat:
%     eventFeatures (cell, 1 x probes) - table per probe, one row per event. Columns
%       used: onset_ms (ms, NaN = no z_thr crossing), condition (string), file, and every
%       column in feat_list, meta_list and color_list (events x 1), n_pairs_<kind>
%       of the coherence features
%     settings (struct) - every field but ignore_settings has to be the same in all
%       animals (.detect field by field). .probes finds the probe
%
% Outputs:
%   pcaRes (cell, probes x animals) - struct per PCA, [] = not run. nf = features used,
%     components = all nf of them:
%       .animal, .area (string), .probe, .n_events, .file_date
%       .feats, .fgroup, .ftrans, .feat_wt [1 x nf] - name, group, transform, weight
%       .dropped_feats (cell) - features left out because every event has the same value
%       .Z [events x nf] - transformed and z-scored, before feat_wt
%       .loadings [nf x components] - PCA coefficients of Z.*feat_wt, length 1 per column
%       .scores [events x components]
%       .latent, .explained [components x 1] - variance, and % of the total
%       .pa95 [1 x components] - 95th percentile of the shuffled variances
%       .npc_pa - components above the shuffles. .npc_show - shown in the figures =
%         the highest npc_pa of this probe's animals (npc_min or more), so the animals
%         always show the same ones
%       .r_feat [nf x components] - Pearson r of Z with the scores
%       .share_kept [nf x 1] - share of the feature explained by the npc_pa kept ones (0-1)
%       .metaFrac [meta_list rows x components] - fraction of the score variance
%         explained (0-1, NaN = only one value)
%       .meta (table) - raw meta_list + color_list columns, onset_ms and condition,
%         rows like .scores
%       .ev_row [events x 1] - row of eventFeatures
%       .bootReport (table, 1 row per component) - sim_median, sim_p5 (|cosine similarity|
%         with the matched bootstrap component, 0-1), same_rank (fraction of bootstraps
%         where the match had the same PC number)
%       .leaveReport (table) - left_out, is_group (logical), r_dist (Spearman r of all
%         distances between events with and without it, 1 = nothing changed)
%       .settings_pca (struct) - the setup of this run
%   simFirst, simPair (cell, 1 x probes) - [animals x animals x components of the first
%     animal] |cosine similarity| of the loadings. simFirst: every animal matched to the
%     first one, then all pairs compared with those matches. simPair: row animal's PC k
%     against its own best match in the column animal (so not symmetric)
%   rankFirst (cell, 1 x probes) - [animals x components] PC number matched to the first animal's
%   rankPair (cell, 1 x probes) - size of simPair, PC number of the match in the column animal
%   sim_animals (cell, 1 x probes) - which of animals those rows are
%   pcaReport (table, one row per probe x animal) - probe, area, animal, n_events, n_feats,
%     npc_pa, var_kept (% variance of the kept components), dropped_feats, file_date
%   pcaAll (cell, 1 x probes) - struct of the PCA on all animals together, [] = not run.
%     Same fields as pcaRes (no .file_date), but .animal = 'allAnimals', .Z is z-scored over
%     all animals at once and .npc_show only depends on this PCA. .meta also has
%     animal (categorical, in the order of animals) and cond_tidy (string, condition
%     with the repeat number off and one spelling), .animals (cell) - who is in it.
%     .simDrop, .rankDrop, .simOwn, .rankOwn [animals x components] - |cosine similarity| and
%     PC number of the best match, in the combined PCA without that animal / in its own PCA
%   Saved (savecheck = 1), a new run overwrites the old one:
%     <res_dir>\<animal>\<animal>-PCATest-<area>.mat (the fields of pcaRes as variables)
%       and PNGs: -hist, -parallel, -heatmap, -scatter-PC<x>-PC<y>, -leaveout
%     <res_dir>\PCATest-summary.csv (pcaReport), PCATest-acrossAnimals.mat, and PNGs:
%       PCATest-<area>-animals-matchedToFirst, -animals-matchedPairwise, -leaveout
%     <res_dir>\all_animals\PCATest-<area>-allAnimals.mat (pcaAll) and PNGs: -hist, -parallel,
%       -scree, -heatmap, -scatter-PC<x>-PC<y>, -repeatability, -leaveout
%       (all_animals_eqfreqs instead of all_animals if spec_weight = 0)
%
% Dependencies: OscillationEvents_Features.m (run on every animal, same version and
%   settings), Statistics and Machine Learning Toolbox (pca, pdist, corr, prctile,
%   tiedrank, skewness), matchpairs (R2019a or newer).
%
% NOTE (choices made while coding + inferred data contracts):
%   - Stops with one list of every missing value, and every 0 or less in a logged feature.
%     other_overlap would always be missing there if Features ran on only one probe
%     (only tracked now, so that doesn't stop anything).
%   - Unlike Classification: plain log10 (no floor at 1, except floor1_feats) and z-score
%     instead of median / IQR.
%   - Matching (bootstraps and animals) uses all components, not only the kept ones, so a
%     component that changes places still counts as the same one. Each is used once, the
%     total similarity as high as possible. |cosine| ignores the sign, which is arbitrary.
%   - Every bootstrap redoes the z-scoring, but not the transform.
%   - onset_ms counts from the start of each recording, not from the first recording.
%   - Coherence = adjacent channels, once the shanks are aligned to their first kept
%     channel: coh_within100 = next channel on the same shank, coh_between = same row on
%     the next shank. No such channel (n_pairs_<kind> = 0) = 0, also in feature files
%     that still have NaN there.
%   - With 1 shank, shank_xc_r_med is set to 0, see single_shank in the heatmap.
%   - All animals together: every event counts the same, so animals with more events
%     weigh more. Its PCs are not the PCs of the single animals.
%   - cond_tidy takes a one-digit _<number> at the end for a repeat (light22_40 stays).
%   - A feature dropped in one animal has loading 0 there when animals get compared.


%% NEEDS INPUT FIRST: SET UP ANALYSIS INFO

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data?
animals = {'20260616-p7','20260820-p8','20260921-p8','20261011-p7'};

%Where are the OscillationEvents_Features results?
save_directory = 'E:\Roy\Processed Silicon Probe Data';

%Where should I, Matlab, put the results?
res_dir = [save_directory '\OscillationEvents\PCATest'];

%which probes, and what area is each one in? (each gets its own PCA)
prbs = [1 2]; %probe numbers, like probes in OscillationEvents_Features
prb_names = {'V1','S1'};

%which recordings? any condition name containing one of these words (capitals don't matter)
cond_include = {}; %{} = all of them

%save the results and figures?
savecheck = 1;
    % 0 = no
    % 1 = yes

%close each figure once it's saved? (there are 7 per animal and probe)
close_figs = 1;
    % 0 = no, leave them all open
    % 1 = yes (only if savecheck = 1)

%%%Features%%%
%column, group, transform
%   'log'   = log10
%   'asinh' = asinh(x / median of the nonzero |x|), log-like but keeps the sign
%   'none'  = as is
%check the choices against the histograms
group_names = {'Timing and shape','Spatial','Amplitude','Frequency','Travel and correlation','Coherence'};
feat_list = { ...
    'dur_ms'              1  'log'
    %'iei_ms'              1  'log'  <- left out 2026-12-24: goes with nothing else, made up a component by itself. Still in meta_list
    't_crest'             1  'log'
    'frac_ch'             2  'log'
    'spatial_crest'       2  'none'
    'init_ch_depth_mm'    2  'none'
    'coll_peak_z'         3  'log'
    'coll_med_z'          3  'none'
    'peak_hz'             4  'log'
    'bandpow_4_8'         4  'none'
    'bandpow_55_80'       4  'none'
    'bandpow_8_20'        4  'none'
    'bandpow_25_45'       4  'none'
    'shank_xc_r_med'      5  'none'
    'coh_within100_8_20'  6  'none'
    'coh_between_8_20'    6  'none'
    'coh_within100_25_45' 6  'none'
    'coh_between_25_45'   6  'none'
    %'other_overlap'       7  'none' <- left out 2026-12-28: about the other probe, not the event itself. Still in meta_list
    };
floor1_feats = {'iei_ms'}; %values under 1 get set to 1 before the log. Not for the others, it would flatten frac_ch

%turn the spectral features down so the group of them doesn't outvote the rest?
spec_weight = 0; %off since 2026-12-28, every feature counts the same
    % 0 = no, every feature counts the same
    % 1 = yes, each one gets divided by sqrt(number of spectral features), like Classification does
spec_feats = {'peak_hz','bandpow_4_8','bandpow_55_80','bandpow_8_20','bandpow_25_45'};

%%%Things that don't go into the PCA%%%
%bottom of the heatmap: 'cat' = categories, 'num' = numbers
meta_list = { ...
    'file'                 'cat'
    'condition'            'cat'
    'stim_during'          'cat'
    'single_shank'         'cat'
    'onset_ms'             'num'
    'iei_ms'               'num'
    'other_overlap'        'num'
    'curvature'            'num'
    't_centroid'           'num'
    'n_shanks'             'num'
    'foot_depth_mm'        'num'
    'n_init_shanks'        'num'
    'bandpow_8_13'         'num'
    'bandpow_13_30'        'num'
    'bandpow_30_45'        'num'
    'recruit_speed_mm_ms'  'num'
    };

%what to color the scatter plots by (here and in the viewer)
%'cat' = separate values (also counts), one step of the palette each. 'num' = continuous, the same palette as a gradient
color_list = { ...
    'file'                 'cat'
    'condition'            'cat'
    'stim_during'          'cat'
    'onset_ms'             'num'
    'dur_ms'               'num'
    'coll_peak_z'          'num'
    'peak_hz'              'num'
    'n_shanks'             'cat'
    'init_ch_depth_mm'     'num'
    'curvature'            'num'
    };

%%%Analysis details%%%
n_pa = 200; %shuffles for the parallel analysis
npc_min = 3; %show at least this many components, also if fewer are kept
npair_pc = 3; %scatter plots of every pair of the first this many components
n_boot = 200; %bootstraps (events resampled)
max_dist_ev = 2000; %use at most this many events for the distances between all of them
rng_seed = 1; %same random numbers every run, so results repeat

%these settings may differ between animals: file paths, which probes ran, and what only changes the MUA, the stim split, the labels or the xcReport
ignore_settings = {'files','probes','v1_prb','s1_prb','MUA','mua_band','MUAthresh','mua_base_ms','split_conds','ttx_tag','split_win_ms', ...
    'min_shanks_label','curv_lin_max','r2_lin_min','range_cuts','range_pcts','run_tag'};

%%%nothing else to fill in%%%


%% Data Extraction: Load every animal's event features
nanimal = numel(animals);
nprb = numel(prbs);
nf_all = size(feat_list,1);
feats_all = feat_list(:,1)';
ngroup = numel(group_names);
nmeta = size(meta_list,1);
ncolor = size(color_list,1);
metacols = unique([meta_list(:,1); color_list(:,1); {'onset_ms';'condition'}],'stable')'; %everything about an event that gets saved next to its scores

%is everyone there?
feat_files = cell(1,nanimal);
for a = 1:nanimal
    feat_files{a} = [save_directory '\OscillationEvents\' animals{a} '\' animals{a} '-EventFeatures.mat'];
end
nofile = isfile(feat_files) == false;
if any(nofile) == true
    error(['No feature file for ' strjoin(animals(nofile),', ') '. Run OscillationEvents_Features on them first, or take them out of animals'])
end

file_date = strings(1,nanimal);
evTabs = cell(nprb,nanimal); %{probe,animal} event table, [] = this probe wasn't analyzed
sets = cell(1,nanimal); %{animal} settings, with the detect ones as their own fields
oldfiles = {}; %animals whose tables miss columns
for a = 1:nanimal
    disp(['PCATest: Loading ' animals{a}])
    L = load(feat_files{a},'eventFeatures','settings');
    fileinfo = dir(feat_files{a});
    file_date(a) = string(fileinfo.date);

    %take each probe by its number, not by its place in the list
    for p = 1:nprb
        ip = find(L.settings.probes == prbs(p));
        if isempty(ip) == false
            evTabs{p,a} = L.eventFeatures{ip};
            nocol = setdiff([feats_all metacols],evTabs{p,a}.Properties.VariableNames);
            if isempty(nocol) == false
                oldfiles{end+1} = [animals{a} ' probe ' num2str(prbs(p)) ' (' strjoin(nocol,', ') ')']; %#ok<SAGROW>
            end
        end
    end

    %put the detection settings next to the others, so they get compared one by one too
    s = L.settings;
    dn = fieldnames(s.detect);
    for i = 1:numel(dn)
        s.(['detect_' dn{i}]) = s.detect.(dn{i});
    end
    sets{a} = rmfield(s,'detect');
end
clear L s
if isempty(oldfiles) == false
    error(['These feature files are from an older OscillationEvents_Features, run it on them again. Missing columns: ' strjoin(oldfiles,'; ')])
end

%was everyone processed the same way? every animal against the first one
settingDiff = {};
for a = 2:nanimal
    names = setdiff(union(fieldnames(sets{1}),fieldnames(sets{a})),ignore_settings);
    for i = 1:numel(names)
        if isfield(sets{1},names{i}) == false || isfield(sets{a},names{i}) == false || isequal(sets{1}.(names{i}),sets{a}.(names{i})) == false
            settingDiff{end+1} = [animals{a} ' ' names{i}]; %#ok<SAGROW>
        end
    end
end
if isempty(settingDiff) == false
    error(['These settings are not the same as in ' animals{1} ': ' strjoin(settingDiff,', ') '. Run OscillationEvents_Features on them again with the same settings'])
end


%% Data PreProcessing: Pick the events, transform and z-score the features
pcaRes = cell(nprb,nanimal);
rawX = cell(nprb,nanimal); %{probe,animal} [events x features] before the transform, kept for the histograms
allX = cell(nprb,nanimal); %same with every feature, also the dropped ones, kept for the PCA of all animals together
problems = {}; %missing values, or values that can't be logged
skipped = {}; %too few events for a PCA
settings_pca = struct('cond_include',{cond_include},'feat_list',{feat_list},'group_names',{group_names}, ...
    'floor1_feats',{floor1_feats},'spec_weight',spec_weight,'spec_feats',{spec_feats},'meta_list',{meta_list},'color_list',{color_list}, ...
    'n_pa',n_pa,'npc_min',npc_min,'npair_pc',npair_pc,'n_boot',n_boot,'max_dist_ev',max_dist_ev,'rng_seed',rng_seed);
for p = 1:nprb
    for a = 1:nanimal
        T = evTabs{p,a};
        if isempty(T) == true
            skipped{end+1} = [animals{a} ' ' prb_names{p} ' (no events, or probe not analyzed)']; %#ok<SAGROW>
            continue
        end

        %only the recordings you asked for, and no events without a z_thr crossing (they have no features)
        keep = isnan(T.onset_ms) == false;
        if isempty(cond_include) == false
            keep = keep & contains(T.condition,cond_include,'IgnoreCase',true);
        end
        ev_row = find(keep); %row in eventFeatures, to look an event up later
        T = T(keep,:);
        nev = height(T);
        if nev <= nf_all
            skipped{end+1} = [animals{a} ' ' prb_names{p} ' (' num2str(nev) ' events, a PCA needs more events than features)']; %#ok<SAGROW>
            continue
        end

        %transform each feature
        X = zeros(nev,nf_all); % [events x features] raw
        Xt = zeros(nev,nf_all); %transformed
        for f = 1:nf_all
            x = double(T.(feats_all{f}));

            %coherence with no adjacent channel to pair with = 0
            if startsWith(feats_all{f},'coh_') == true
                kind = extractBetween(feats_all{f},'coh_','_'); %within100 or between
                x(T.(['n_pairs_' kind{1}]) == 0) = 0;
            end
            X(:,f) = x;
            if any(isnan(x)) == true
                problems{end+1} = [animals{a} ' ' prb_names{p} ' ' feats_all{f} ': ' num2str(sum(isnan(x))) ' missing']; %#ok<SAGROW>
            end
            if strcmp(feat_list{f,3},'log') == true
                if ismember(feats_all{f},floor1_feats) == true
                    x(x < 1) = 1;
                end
                if any(x <= 0) == true
                    problems{end+1} = [animals{a} ' ' prb_names{p} ' ' feats_all{f} ': ' num2str(sum(x <= 0)) ' at 0 or less, can''t be logged']; %#ok<SAGROW>
                end
                x = log10(max(x,realmin)); %realmin only so it doesn't turn complex before the error below
            elseif strcmp(feat_list{f,3},'asinh') == true
                x = asinh(x/median(abs(x(x ~= 0))));
            end
            Xt(:,f) = x;
        end

        %z-score, and leave out features with the same value in every event
        sd = std(Xt,0,1);
        sd(max(Xt,[],1) == min(Xt,[],1)) = 0; %rounding can leave a tiny SD on a constant
        used = sd ~= 0;
        rawX{p,a} = X(:,used);
        allX{p,a} = X;

        R = struct();
        R.animal = animals{a};
        R.area = prb_names{p};
        R.probe = prbs(p);
        R.n_events = nev;
        R.file_date = file_date(a);
        R.feats = feats_all(used);
        R.fgroup = [feat_list{used,2}];
        R.ftrans = feat_list(used,3)';
        R.dropped_feats = feats_all(used == false);
        R.Z = (Xt(:,used) - mean(Xt(:,used),1))./sd(used);

        %the weights come after the z-scoring (before it, the z-scoring would undo them)
        isspec = ismember(R.feats,spec_feats);
        R.feat_wt = ones(1,sum(used));
        if spec_weight == 1
            R.feat_wt(isspec) = 1/sqrt(sum(isspec));
        end
        R.meta = T(:,metacols);
        R.ev_row = ev_row;
        R.settings_pca = settings_pca;
        pcaRes{p,a} = R;
    end
end
if isempty(problems) == false
    error(['The PCA needs every value, but: ' strjoin(problems,'; ')])
end
done = cellfun(@isempty,pcaRes) == false; % [probes x animals] which ones have a PCA


%% Data Analysis: PCA and parallel analysis
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        disp(['PCATest: PCA on ' R.animal ' ' R.area ', ' num2str(R.n_events) ' events'])
        rng(rng_seed) %again for each one, so the results don't depend on who else is in the list
        nf = numel(R.feats);
        Zw = R.Z.*R.feat_wt;
        [R.loadings,R.scores,R.latent,~,R.explained] = pca(Zw);

        %the variances you'd get if the features had nothing to do with each other
        pa_ev = zeros(n_pa,nf); % [shuffles x components]
        for i = 1:n_pa
            Zs = Zw;
            for f = 1:nf
                Zs(:,f) = Zw(randperm(R.n_events),f);
            end
            pa_ev(i,:) = sort(eig(cov(Zs)),'descend')';
        end
        R.pa95 = prctile(pa_ev,95,1);

        %keep components up to the first one that isn't above the shuffles
        R.npc_pa = find(R.latent' <= R.pa95,1) - 1;

        %how each feature goes with each component
        R.r_feat = corr(R.Z,R.scores); % [nf x components]
        R.share_kept = sum(R.r_feat(:,1:R.npc_pa).^2,2); %components don't correlate with each other, so their r^2 add up

        %how much of each component do the things outside of the PCA explain?
        R.metaFrac = nan(nmeta,nf);
        for m = 1:nmeta
            x = R.meta.(meta_list{m,1});
            if isscalar(unique(x(ismissing(x) == false))) == true
                continue %only one value, stays blank
            end
            if strcmp(meta_list{m,2},'cat') == true
                %between-group sum of squares / total (the scores have mean 0)
                g = findgroups(x);
                for k = 1:nf
                    gm = accumarray(g,R.scores(:,k),[],@mean);
                    R.metaFrac(m,k) = sum(gm(g).^2)/sum(R.scores(:,k).^2);
                end
            else
                R.metaFrac(m,:) = corr(double(x),R.scores,'Type','Spearman','Rows','pairwise').^2;
            end
        end
        pcaRes{p,a} = R;
    end

    %show the same components in every animal of this probe
    npcs = npc_min;
    for a = find(done(p,:))
        npcs = max(npcs,pcaRes{p,a}.npc_pa);
    end
    for a = find(done(p,:))
        pcaRes{p,a}.npc_show = min(npcs,numel(pcaRes{p,a}.feats));
    end
end


%% Data Analysis: Repeatability, do the components come back when the events are resampled?
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        disp(['PCATest: Bootstraps of ' R.animal ' ' R.area])
        rng(rng_seed)
        nf = numel(R.feats);
        sim = zeros(n_boot,nf); % [bootstraps x components]
        whichpc = zeros(n_boot,nf); %PC number of the match
        for b = 1:n_boot
            Zb = R.Z(randi(R.n_events,R.n_events,1),:); %events with replacement
            sd = std(Zb,0,1);
            sd(sd == 0) = 1; %a rare value that didn't get drawn
            Zb = (Zb - mean(Zb,1))./sd;
            Wb = pca(Zb.*R.feat_wt);

            %match the components, each one used once
            C = abs(R.loadings'*Wb); %|cosine similarity|, the loadings have length 1
            M = matchpairs(1 - C,2);
            sim(b,M(:,1)) = C(sub2ind(size(C),M(:,1),M(:,2)));
            whichpc(b,M(:,1)) = M(:,2);
        end
        R.bootReport = table((1:nf)',median(sim,1)',prctile(sim,5,1)',mean(whichpc == 1:nf,1)','VariableNames',{'PC','sim_median','sim_p5','same_rank'});
        pcaRes{p,a} = R;
    end
end


%% Data Analysis: Leave out each feature, then each group
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        disp(['PCATest: Leaving out features of ' R.animal ' ' R.area])
        rng(rng_seed)
        nf = numel(R.feats);
        evs = 1:R.n_events;
        if R.n_events > max_dist_ev
            evs = randperm(R.n_events,max_dist_ev); %the same events every time
        end
        groups = unique(R.fgroup);
        rfull = tiedrank(pdist(R.scores(evs,1:R.npc_show))'); %ranks once, then Pearson on ranks = Spearman
        left_out = [string(R.feats)'; string(group_names(groups))'];
        is_group = [false(nf,1); true(numel(groups),1)];
        r_dist = zeros(numel(left_out),1);
        for i = 1:numel(left_out)
            if is_group(i) == false
                stay = (1:nf) ~= i;
            else
                stay = R.fgroup ~= groups(i - nf);
            end

            %new weights, because there can be fewer spectral features now
            wt = ones(1,sum(stay));
            isspec = ismember(R.feats(stay),spec_feats);
            if spec_weight == 1
                wt(isspec) = 1/sqrt(sum(isspec));
            end
            [~,S] = pca(R.Z(:,stay).*wt);
            S = S(evs,1:min(R.npc_show,size(S,2)));
            r_dist(i) = corr(rfull,tiedrank(pdist(S)')); %are close events still close?
        end
        R.leaveReport = table(left_out,is_group,r_dist);
        pcaRes{p,a} = R;
    end
end


%% Data Analysis: Repeatability, do the components come back in the other animals?
simFirst = cell(1,nprb);
simPair = cell(1,nprb);
rankFirst = cell(1,nprb);
rankPair = cell(1,nprb);
sim_animals = cell(1,nprb);
for p = 1:nprb
    who = find(done(p,:));
    sim_animals{p} = who;
    if numel(who) < 2
        continue %nobody to compare with
    end
    nw = numel(who);

    %loadings on the full feature list, so the rows are the same in every animal
    W = cell(1,nw);
    for i = 1:nw
        R = pcaRes{p,who(i)};
        W{i} = zeros(nf_all,numel(R.feats));
        W{i}(ismember(feats_all,R.feats),:) = R.loadings;
    end
    nk = size(W{1},2); %components of the first animal

    %best match of every pair of animals
    simPair{p} = nan(nw,nw,nk); %row animal's PC k, NaN = no component left to match
    rankPair{p} = nan(nw,nw,nk);
    for i = 1:nw
        for j = 1:nw
            C = abs(W{i}'*W{j});
            M = matchpairs(1 - C,2);
            M = M(M(:,1) <= nk,:);
            for m = 1:size(M,1)
                simPair{p}(i,j,M(m,1)) = C(M(m,1),M(m,2));
                rankPair{p}(i,j,M(m,1)) = M(m,2);
            end
        end
    end

    %everyone's match of the first animal's components, then compare those with each other
    rankFirst{p} = reshape(rankPair{p}(1,:,:),nw,nk); % [animals x components]
    simFirst{p} = nan(nw,nw,nk);
    for k = 1:nk
        for i = 1:nw
            for j = 1:nw
                if isnan(rankFirst{p}(i,k)) == false && isnan(rankFirst{p}(j,k)) == false
                    simFirst{p}(i,j,k) = abs(W{i}(:,rankFirst{p}(i,k))'*W{j}(:,rankFirst{p}(j,k)));
                end
            end
        end
    end
end


%% Data Extraction: Save the results
pcaReport = table();
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        pcaReport = [pcaReport; table(R.probe,string(R.area),string(R.animal),R.n_events,numel(R.feats),R.npc_pa,sum(R.explained(1:R.npc_pa)), ...
            strjoin(string(R.dropped_feats),", "),R.file_date,'VariableNames',{'probe','area','animal','n_events','n_feats','npc_pa','var_kept','dropped_feats','file_date'})]; %#ok<AGROW>
        if savecheck == 1
            if isfolder([res_dir '\' R.animal]) == false
                mkdir([res_dir '\' R.animal])
            end
            fname = [R.animal '-PCATest-' R.area];
            save([res_dir '\' R.animal '\' fname],'-struct','R');
        end
    end
end
if savecheck == 1
    if isfolder(res_dir) == false
        mkdir(res_dir)
    end
    writetable(pcaReport,[res_dir '\PCATest-summary.csv']);
    save([res_dir '\PCATest-acrossAnimals'],'simFirst','simPair','rankFirst','rankPair','sim_animals','animals','prbs','prb_names','pcaReport','settings_pca');
    disp('saved')
end


%% Data Visualization: Colors for all figures
bwr = interp1([-1 0 1],[0.055 0.24 0.494; 1 1 1; 0.76 0.12 0.14],linspace(-1,1,256)); %blue = negative, white = 0, red = positive
blues = interp1([0 0.5 1],[1 1 1; 0.42 0.67 0.945; 0.055 0.24 0.494],linspace(0,1,256));
hues = [37 125 224; 244 114 48; 0 184 148; 242 166 0; 238 127 172; 0 138 23; 106 76 226; 236 70 71]/255; %lines, bars and histograms


%% Data Visualization: Histograms before and after, and the parallel analysis
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        nf = numel(R.feats);
        figbase = [res_dir '\' R.animal '\' R.animal '-PCATest-' R.area];

        %4 features per row, each with its raw values (grey) and what goes into the PCA (blue) next to it
        figure()
        set(gcf,'Position',[20 40 1880 960]);
        tl = tiledlayout(ceil(nf/4),8,'TileSpacing','compact','Padding','compact');
        for f = 1:nf
            for ba = 1:2
                nexttile
                if ba == 1
                    x = rawX{p,a}(:,f);
                    zx = (x - mean(x))/std(x);
                    hcol = [0.6 0.6 0.6];
                    ttl = R.feats{f};
                else
                    x = R.Z(:,f);
                    zx = x;
                    hcol = hues(1,:);
                    ttl = [R.ftrans{f} ' + z-score'];
                end
                histogram(x,30,'FaceColor',hcol,'EdgeColor','none','FaceAlpha',1)
                title({ttl,sprintf('skew %.1f, max |z| %.1f',skewness(x),max(abs(zx)))},'Interpreter','none','FontSize',9)
                set(gca,'FontSize',8,'TickDir','out','Box','off')
            end
        end
        ylabel(tl,'events')
        title(tl,[R.animal ' ' R.area ': features before (grey) and after (blue), ' num2str(R.n_events) ' events'],'FontSize',14)
        if savecheck == 1
            exportgraphics(gcf,[figbase '-hist.png'],'Resolution',200)
            if close_figs == 1
                close(gcf)
            end
        end

        %variance of each component against the shuffles
        figure()
        plot(R.latent,'.-','Color',hues(1,:),'MarkerSize',18,'LineWidth',1.5)
        hold on
        plot(R.pa95,'--','Color',[0.4 0.4 0.4],'LineWidth',1.5)
        xline(R.npc_pa + 0.5,'k:','LineWidth',1.5)
        hold off
        legend({'events','95th percentile of the shuffles','kept: left of this line'},'Box','off')
        xlabel('component')
        ylabel('variance')
        xlim([0.5 nf + 0.5])
        set(gca,'FontSize',13,'TickDir','out','Box','off')
        title({[R.animal ' ' R.area ': ' num2str(R.npc_pa) ' components kept'],sprintf('together %.0f%% of the variance',sum(R.explained(1:R.npc_pa)))})
        if savecheck == 1
            exportgraphics(gcf,[figbase '-parallel.png'],'Resolution',200)
            if close_figs == 1
                close(gcf)
            end
        end
    end
end


%% Data Visualization: Heatmap of features and everything else vs components
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        nf = numel(R.feats);
        npc = R.npc_show;

        %same column positions in both panels, and the same height for every row
        wcol = min(0.075,0.5/npc);
        hrow = 0.77/(nf + nmeta);
        ytop = 0.86 - nf*hrow; %bottom edge of the top panel
        xshare = 0.17 + npc*wcol + 0.015; %extra column
        xbar = min(xshare + wcol + 0.2,0.92); %colorbars, right of the group names
        figure()
        set(gcf,'Position',[40 40 1150 960]);

        %top: Pearson r of each feature with each component
        axes('Position',[0.17 ytop npc*wcol nf*hrow]);
        imagesc(R.r_feat(:,1:npc))
        colormap(gca,bwr)
        clim([-1 1])
        for k = 1:npc
            for f = 1:nf
                tcol = 'k';
                if abs(R.r_feat(f,k)) >= 0.6
                    tcol = 'w'; %on the dark cells
                end
                text(k,f,sprintf('%.2f',R.r_feat(f,k)),'HorizontalAlignment','center','FontSize',8,'Color',tcol)
            end
            lbl = {['PC' num2str(k)],sprintf('%.0f%%',R.explained(k))};
            if k <= R.npc_pa
                lbl{end+1} = 'kept'; %#ok<SAGROW>
            else
                lbl{end+1} = '-'; %#ok<SAGROW>
            end
            text(k,0.4,lbl,'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9,'FontWeight','bold')
        end
        for f = 2:nf
            if R.fgroup(f) ~= R.fgroup(f-1)
                yline(f - 0.5,'k','LineWidth',1.5,'Alpha',1) %between groups
            end
        end
        xticks([])
        yticks(1:nf)
        yticklabels(R.feats)
        set(gca,'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0])
        cb = colorbar('Position',[xbar ytop 0.015 nf*hrow]);
        cb.Label.String = 'Pearson r, feature with PC score';

        %extra column: how much of each feature is in the kept components
        axes('Position',[xshare ytop wcol nf*hrow]);
        imagesc(R.share_kept)
        colormap(gca,blues)
        clim([0 1])
        for f = 1:nf
            tcol = 'k';
            if R.share_kept(f) >= 0.6
                tcol = 'w';
            end
            text(1,f,sprintf('%.2f',R.share_kept(f)),'HorizontalAlignment','center','FontSize',8,'Color',tcol)
        end
        text(1,0.4,{'share in','kept PCs'},'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9,'FontWeight','bold')
        for g = unique(R.fgroup)
            gf = find(R.fgroup == g);
            text(1.65,mean(gf),group_names{g},'FontSize',10,'FontWeight','bold')
            if gf(1) > 1
                yline(gf(1) - 0.5,'k','LineWidth',1.5,'Alpha',1)
            end
        end
        set(gca,'XTick',[],'YTick',[])

        %bottom: what the PCA didn't see
        axes('Position',[0.17 0.05 npc*wcol nmeta*hrow]);
        h = imagesc(R.metaFrac(:,1:npc));
        set(h,'AlphaData',isnan(R.metaFrac(:,1:npc)) == false) %blank = only one value
        colormap(gca,blues)
        clim([0 1])
        for k = 1:npc
            for m = 1:nmeta
                if isnan(R.metaFrac(m,k)) == false
                    tcol = 'k';
                    if R.metaFrac(m,k) >= 0.6
                        tcol = 'w';
                    end
                    text(k,m,sprintf('%.2f',R.metaFrac(m,k)),'HorizontalAlignment','center','FontSize',8,'Color',tcol)
                end
            end
        end
        yline(sum(strcmp(meta_list(:,2),'cat')) + 0.5,'k','LineWidth',1.5,'Alpha',1) %categories above, numbers below
        xticks([])
        yticks(1:nmeta)
        yticklabels(meta_list(:,1))
        set(gca,'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0])
        cb = colorbar('Position',[xbar 0.05 0.015 nmeta*hrow]);
        cb.Label.String = 'fraction of the PC score explained';
        text(npc + 0.7,mean([1 nmeta]),{'not in the PCA','','above the line:','between-group / total','sum of squares','','below the line:','squared Spearman r','','blank = only one value'},'FontSize',9)
        sgtitle([R.animal ' ' R.area ', ' num2str(R.n_events) ' events'],'FontSize',14)
        if savecheck == 1
            exportgraphics(gcf,[res_dir '\' R.animal '\' R.animal '-PCATest-' R.area '-heatmap.png'],'Resolution',200)
            if close_figs == 1
                close(gcf)
            end
        end
    end
end


%% Data Visualization: Scatter plots of the first components, colored by everything in color_list
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        rng(rng_seed)
        mix = randperm(R.n_events); %random plotting order, so one group doesn't cover the rest
        prs = nchoosek(1:min(npair_pc,numel(R.feats)),2);
        for i = 1:size(prs,1)
            x = R.scores(mix,prs(i,1));
            y = R.scores(mix,prs(i,2));
            xl = [min(x) max(x)] + [-0.05 0.05]*(max(x) - min(x));
            yl = [min(y) max(y)] + [-0.05 0.05]*(max(y) - min(y));

            figure()
            set(gcf,'Position',[20 40 1880 900]);
            tl = tiledlayout(2,ceil(ncolor/2),'TileSpacing','compact','Padding','compact');
            for c = 1:ncolor
                nexttile
                val = R.meta.(color_list{c,1})(mix);
                hold on
                if strcmp(color_list{c,2},'cat') == true
                    if iscategorical(val) == false
                        val = categorical(val); %numbers stay in number order, 10 comes after 9
                    end
                    g = double(val);
                    gname = categories(val);
                    ng = numel(gname);
                    gcol = parula(ng); %same palette as the numbers, one step per category
                    scatter(x,y,10,gcol(g,:),'filled')
                    hl = gobjects(1,ng); %empty points for the legend, the real ones are mixed
                    for k = 1:ng
                        hl(k) = plot(NaN,NaN,'.','Color',gcol(k,:),'MarkerSize',16);
                    end
                    legend(hl,gname,'Interpreter','none','FontSize',7,'Location','best')
                else
                    val = double(val);
                    scatter(x,y,10,val,'filled')
                    lims = prctile(val,[2 98]);
                    if lims(1) == lims(2)
                        lims = lims + [-0.5 0.5];
                    end
                    clim(lims)
                    colorbar
                end
                hold off
                axis equal
                xlim(xl)
                ylim(yl)
                set(gca,'FontSize',9,'TickDir','out')
                title(color_list{c,1},'Interpreter','none','FontSize',11)
            end
            xlabel(tl,sprintf('PC%d (%.0f%%)',prs(i,1),R.explained(prs(i,1))),'FontSize',13)
            ylabel(tl,sprintf('PC%d (%.0f%%)',prs(i,2),R.explained(prs(i,2))),'FontSize',13)
            title(tl,[R.animal ' ' R.area ', ' num2str(R.n_events) ' events (color limits: 2nd and 98th percentile)'],'FontSize',14)
            if savecheck == 1
                fname = sprintf('%s-PCATest-%s-scatter-PC%d-PC%d.png',R.animal,R.area,prs(i,1),prs(i,2));
                exportgraphics(gcf,[res_dir '\' R.animal '\' fname],'Resolution',200)
                if close_figs == 1
                    close(gcf)
                end
            end
        end
    end
end


%% Data Visualization: Leave out, per animal
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        figure()
        set(gcf,'Position',[40 40 1300 700]);
        tl = tiledlayout(1,2,'TileSpacing','compact');
        for i = 1:2
            LR = sortrows(R.leaveReport(R.leaveReport.is_group == (i == 2),:),'r_dist','descend'); %barh starts at the bottom, so the biggest change ends up on top
            nexttile
            barh(LR.r_dist,'FaceColor',hues(1,:),'EdgeColor','none')
            for j = 1:height(LR)
                text(max(LR.r_dist(j),0) + 0.01,j,sprintf('%.2f',LR.r_dist(j)),'FontSize',10)
            end
            yticks(1:height(LR))
            yticklabels(LR.left_out)
            xlim([min([0; LR.r_dist]) 1.1])
            set(gca,'TickLabelInterpreter','none','FontSize',12,'TickDir','out','Box','off')
            if i == 1
                title('one feature left out')
            else
                title('one group left out')
            end
        end
        xlabel(tl,'Spearman r of the distances between events, with vs without (1 = nothing changed)','FontSize',13)
        title(tl,[R.animal ' ' R.area ', first ' num2str(R.npc_show) ' components'],'FontSize',14)
        if savecheck == 1
            exportgraphics(gcf,[res_dir '\' R.animal '\' R.animal '-PCATest-' R.area '-leaveout.png'],'Resolution',200)
            if close_figs == 1
                close(gcf)
            end
        end
    end
end


%% Data Visualization: All animals together
for p = 1:nprb
    who = sim_animals{p};
    nw = numel(who);
    if nw < 2
        continue
    end

    %leave out: bar = median over animals, dots = the animals
    acol = parula(nw); %one step of the palette per animal
    figure()
    set(gcf,'Position',[40 40 1300 750]);
    tl = tiledlayout(1,2,'TileSpacing','compact');
    for i = 1:2
        if i == 1
            names = string(feats_all);
        else
            names = string(group_names);
        end
        rr = nan(numel(names),nw); % [left out x animals], NaN = dropped in that animal
        for j = 1:nw
            LR = pcaRes{p,who(j)}.leaveReport;
            LR = LR(LR.is_group == (i == 2),:);
            [there,loc] = ismember(names,LR.left_out);
            rr(there,j) = LR.r_dist(loc(there));
        end
        [~,ord] = sort(median(rr,2,'omitnan'),'descend','MissingPlacement','first');
        rr = rr(ord,:);
        nexttile
        barh(median(rr,2,'omitnan'),'FaceColor',[0.8 0.8 0.8],'EdgeColor','none')
        hold on
        hl = gobjects(1,nw);
        for j = 1:nw
            hl(j) = plot(rr(:,j),1:numel(names),'.','Color',acol(j,:),'MarkerSize',18);
        end
        hold off
        yticks(1:numel(names))
        yticklabels(names(ord))
        xlim([min([0; rr(:)]) 1])
        set(gca,'TickLabelInterpreter','none','FontSize',12,'TickDir','out','Box','off')
        if i == 1
            title('one feature left out')
        else
            title('one group left out')
        end
    end
    lg = legend(hl,animals(who),'NumColumns',min(nw,5),'Interpreter','none','Box','off');
    lg.Layout.Tile = 'south';
    xlabel(tl,'Spearman r of the distances between events, with vs without (1 = nothing changed)','FontSize',13)
    title(tl,[prb_names{p} ': bar = median of ' num2str(nw) ' animals'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[res_dir '\PCATest-' prb_names{p} '-leaveout.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end

    %similarity of the components, matched both ways
    nk = pcaRes{p,who(1)}.npc_show;
    for way = 1:2
        if way == 1
            S = simFirst{p};
            ttl = ['every animal matched to ' animals{who(1)} ', then all pairs compared'];
            fname = ['PCATest-' prb_names{p} '-animals-matchedToFirst.png'];
        else
            S = simPair{p};
            ttl = 'every pair matched on its own: PC of the row animal vs its best match in the column animal (written below)';
            fname = ['PCATest-' prb_names{p} '-animals-matchedPairwise.png'];
        end
        figure()
        set(gcf,'Position',[40 40 1850 960]);
        tl = tiledlayout('flow','TileSpacing','loose');
        for k = 1:nk
            nexttile
            h = imagesc(S(:,:,k));
            set(h,'AlphaData',isnan(S(:,:,k)) == false)
            colormap(gca,blues)
            clim([0 1])
            for i = 1:nw
                for j = 1:nw
                    if isnan(S(i,j,k)) == true
                        continue
                    end
                    tcol = 'k';
                    if S(i,j,k) >= 0.6
                        tcol = 'w';
                    end
                    txt = sprintf('%.2f',S(i,j,k));
                    if way == 2
                        txt = {txt,['PC' num2str(rankPair{p}(i,j,k))]};
                    end
                    text(j,i,txt,'HorizontalAlignment','center','FontSize',7,'Color',tcol)
                end
            end
            axis square
            xticks(1:nw)
            yticks(1:nw)
            xticklabels(animals(who))
            ylab = animals(who);
            if way == 1
                for i = 1:nw
                    ylab{i} = [ylab{i} ' PC' num2str(rankFirst{p}(i,k))]; %which of its components got matched
                end
            end
            yticklabels(ylab)
            set(gca,'TickLabelInterpreter','none','FontSize',7,'TickLength',[0 0])
            if way == 1
                title(['PC' num2str(k) ' of ' animals{who(1)}],'Interpreter','none')
            else
                title(['PC' num2str(k) ' of the row animal'])
            end
        end
        cb = colorbar;
        cb.Layout.Tile = 'east';
        cb.Label.String = '|cosine similarity| of the loadings';
        title(tl,{[prb_names{p} ': do the components come back in other animals?'],ttl},'FontSize',13,'Interpreter','none')
        if savecheck == 1
            exportgraphics(gcf,[res_dir '\' fname],'Resolution',200)
            if close_figs == 1
                close(gcf)
            end
        end
    end
end


%% Post-run report
disp(pcaReport)
if isempty(skipped) == false
    disp(['No PCA for: ' strjoin(skipped,'; ')])
end
for p = 1:nprb
    for a = find(done(p,:))
        R = pcaRes{p,a};
        disp([R.animal ' ' R.area ', do the components come back in the bootstraps? (1 = identical)'])
        disp(R.bootReport(1:R.npc_show,:))
    end
end
if savecheck == 1
    disp('To look around in 3D:')
    for p = 1:nprb
        for a = find(done(p,:))
            disp(['  oscillation_pcaViewer(''' res_dir '\' animals{a} '\' animals{a} '-PCATest-' prb_names{p} '.mat'')'])
        end
    end
end


%% Data Analysis: One PCA on all events of all animals together
pcaAll = cell(1,nprb);
all_dir = [res_dir '\all_animals'];
if spec_weight == 0
    all_dir = [res_dir '\all_animals_eqfreqs']; %spectral features not turned down
end
if savecheck == 1 && isfolder(all_dir) == false
    mkdir(all_dir)
end
rawAll = cell(1,nprb); %{probe} [events x features] before the transform, kept for the histograms

%file is only a number within an animal, so use animal instead
meta_all = meta_list;
meta_all(strcmp(meta_all(:,1),'file'),1) = {'animal'};
meta_all(strcmp(meta_all(:,1),'condition'),1) = {'cond_tidy'};
color_all = color_list;
color_all(strcmp(color_all(:,1),'file'),1) = {'animal'};
color_all(strcmp(color_all(:,1),'condition'),1) = {'cond_tidy'};
for p = 1:nprb
    who = find(done(p,:));
    if numel(who) < 2
        continue %nothing to put together
    end

    %stack the events of every animal
    X = vertcat(allX{p,who}); % [events x features] raw
    meta = table();
    ev_row = [];
    for a = who
        m = pcaRes{p,a}.meta;
        m.animal = repmat(string(animals{a}),height(m),1);
        meta = [meta; m]; %#ok<AGROW>
        ev_row = [ev_row; pcaRes{p,a}.ev_row]; %#ok<AGROW>
    end
    meta.animal = categorical(meta.animal,string(animals(who))); %keeps the order of animals in the legend

    %same recording type = same name in every animal (only for the colors)
    cond = regexprep(string(meta.condition),'_\d$',''); %repeats, e.g. whisker_2
    cond = regexprep(cond,'whiskeractive','whiskerActive','ignorecase');
    meta.cond_tidy = regexprep(cond,'(?<!_)TTX$','_TTX'); %sponTTX

    %same transforms as before
    Xraw = X;
    for f = 1:nf_all
        x = X(:,f);
        if strcmp(feat_list{f,3},'log') == true
            if ismember(feats_all{f},floor1_feats) == true
                x(x < 1) = 1;
            end
            x = log10(x);
        elseif strcmp(feat_list{f,3},'asinh') == true
            x = asinh(x/median(abs(x(x ~= 0))));
        end
        X(:,f) = x;
    end

    %z-score over all animals at once, so differences between animals stay in
    sd = std(X,0,1);
    sd(max(X,[],1) == min(X,[],1)) = 0;
    used = sd ~= 0;
    rawAll{p} = Xraw(:,used);
    R = struct();
    R.animal = 'allAnimals';
    R.animals = animals(who);
    R.area = prb_names{p};
    R.probe = prbs(p);
    R.n_events = size(X,1);
    R.feats = feats_all(used);
    R.fgroup = [feat_list{used,2}];
    R.ftrans = feat_list(used,3)';
    R.dropped_feats = feats_all(used == false);
    R.Z = (X(:,used) - mean(X(:,used),1))./sd(used);
    isspec = ismember(R.feats,spec_feats);
    R.feat_wt = ones(1,sum(used));
    if spec_weight == 1
        R.feat_wt(isspec) = 1/sqrt(sum(isspec));
    end
    R.meta = meta;
    R.ev_row = ev_row; %row in eventFeatures of its own animal
    R.settings_pca = settings_pca;
    R.settings_pca.meta_list = meta_all;
    R.settings_pca.color_list = color_all; %the viewer colors by these

    %PCA and parallel analysis
    disp(['PCATest: PCA on all animals together, ' R.area ', ' num2str(R.n_events) ' events'])
    rng(rng_seed)
    nf = numel(R.feats);
    Zw = R.Z.*R.feat_wt;
    [R.loadings,R.scores,R.latent,~,R.explained] = pca(Zw);
    pa_ev = zeros(n_pa,nf); % [shuffles x components]
    for i = 1:n_pa
        Zs = Zw;
        for f = 1:nf
            Zs(:,f) = Zw(randperm(R.n_events),f);
        end
        pa_ev(i,:) = sort(eig(cov(Zs)),'descend')';
    end
    R.pa95 = prctile(pa_ev,95,1);
    R.npc_pa = find(R.latent' <= R.pa95,1) - 1; %up to the first one that isn't above the shuffles
    R.npc_show = min(max(npc_min,R.npc_pa),nf);

    %how each feature goes with each component
    R.r_feat = corr(R.Z,R.scores); % [features x components]
    R.share_kept = sum(R.r_feat(:,1:R.npc_pa).^2,2);

    %how much of each component do the things outside of the PCA explain?
    R.metaFrac = nan(nmeta,nf);
    for m = 1:nmeta
        x = R.meta.(meta_all{m,1});
        if isscalar(unique(x(ismissing(x) == false))) == true
            continue %only one value, stays blank
        end
        if strcmp(meta_all{m,2},'cat') == true
            g = findgroups(x);
            for k = 1:nf
                gm = accumarray(g,R.scores(:,k),[],@mean);
                R.metaFrac(m,k) = sum(gm(g).^2)/sum(R.scores(:,k).^2); %between-group sum of squares / total
            end
        else
            R.metaFrac(m,:) = corr(double(x),R.scores,'Type','Spearman','Rows','pairwise').^2;
        end
    end

    %do the components come back when the events are resampled?
    rng(rng_seed)
    sim = zeros(n_boot,nf); % [bootstraps x components]
    whichpc = zeros(n_boot,nf); %PC number of the match
    for b = 1:n_boot
        Zb = R.Z(randi(R.n_events,R.n_events,1),:); %events with replacement
        sd = std(Zb,0,1);
        sd(sd == 0) = 1;
        Zb = (Zb - mean(Zb,1))./sd;
        C = abs(R.loadings'*pca(Zb.*R.feat_wt)); %|cosine similarity|
        M = matchpairs(1 - C,2);
        sim(b,M(:,1)) = C(sub2ind(size(C),M(:,1),M(:,2)));
        whichpc(b,M(:,1)) = M(:,2);
    end
    R.bootReport = table((1:nf)',median(sim,1)',prctile(sim,5,1)',mean(whichpc == 1:nf,1)','VariableNames',{'PC','sim_median','sim_p5','same_rank'});

    %do they come back without one of the animals, and are they in each animal's own PCA?
    nw = numel(who);
    R.simDrop = nan(nw,nf); % [animals x components of the combined PCA] without this animal
    R.rankDrop = nan(nw,nf); %PC number of the match
    R.simOwn = nan(nw,nf); %this animal's own PCA
    R.rankOwn = nan(nw,nf);
    for j = 1:nw
        Zd = R.Z(R.meta.animal ~= animals{who(j)},:);
        sd = std(Zd,0,1);
        sd(sd == 0) = 1;
        Zd = (Zd - mean(Zd,1))./sd;
        C = abs(R.loadings'*pca(Zd.*R.feat_wt));
        M = matchpairs(1 - C,2);
        R.simDrop(j,M(:,1)) = C(sub2ind(size(C),M(:,1),M(:,2)));
        R.rankDrop(j,M(:,1)) = M(:,2);

        %own loadings on the features of the combined PCA, a dropped feature is 0
        own = pcaRes{p,who(j)};
        W = zeros(nf,numel(own.feats));
        [there,loc] = ismember(R.feats,own.feats);
        W(there,:) = own.loadings(loc(there),:);
        C = abs(R.loadings'*W);
        M = matchpairs(1 - C,2);
        R.simOwn(j,M(:,1)) = C(sub2ind(size(C),M(:,1),M(:,2)));
        R.rankOwn(j,M(:,1)) = M(:,2);
    end

    %leave out each feature, then each group
    rng(rng_seed)
    evs = 1:R.n_events;
    if R.n_events > max_dist_ev
        evs = randperm(R.n_events,max_dist_ev); %the same events every time
    end
    groups = unique(R.fgroup);
    rfull = tiedrank(pdist(R.scores(evs,1:R.npc_show))');
    left_out = [string(R.feats)'; string(group_names(groups))'];
    is_group = [false(nf,1); true(numel(groups),1)];
    r_dist = zeros(numel(left_out),1);
    for i = 1:numel(left_out)
        if is_group(i) == false
            stay = (1:nf) ~= i;
        else
            stay = R.fgroup ~= groups(i - nf);
        end
        wt = ones(1,sum(stay));
        isspec = ismember(R.feats(stay),spec_feats);
        if spec_weight == 1
            wt(isspec) = 1/sqrt(sum(isspec));
        end
        [~,S] = pca(R.Z(:,stay).*wt);
        S = S(evs,1:min(R.npc_show,size(S,2)));
        r_dist(i) = corr(rfull,tiedrank(pdist(S)')); %are close events still close?
    end
    R.leaveReport = table(left_out,is_group,r_dist);

    pcaAll{p} = R;
    if savecheck == 1
        save([all_dir '\PCATest-' R.area '-allAnimals'],'-struct','R');
    end
end


%% Data Visualization: Scatter plots of all animals together, colored by everything in color_list
for p = 1:nprb
    if isempty(pcaAll{p}) == true
        continue
    end
    R = pcaAll{p};
    nev = size(R.scores,1);
    rng(rng_seed)
    mix = randperm(nev); %random plotting order, so one animal doesn't cover the rest
    prs = nchoosek(1:min(npair_pc,numel(R.feats)),2);
    for i = 1:size(prs,1)
        x = R.scores(mix,prs(i,1));
        y = R.scores(mix,prs(i,2));
        xl = [min(x) max(x)] + [-0.05 0.05]*(max(x) - min(x));
        yl = [min(y) max(y)] + [-0.05 0.05]*(max(y) - min(y));

        figure()
        set(gcf,'Position',[20 40 1880 900]);
        tl = tiledlayout(2,ceil(ncolor/2),'TileSpacing','compact','Padding','compact');
        for c = 1:ncolor
            nexttile
            val = R.meta.(color_all{c,1})(mix);
            hold on
            if strcmp(color_all{c,2},'cat') == true
                if iscategorical(val) == false
                    val = categorical(string(val));
                end
                gname = categories(val);
                g = double(val);
                ng = numel(gname);
                gcol = parula(ng); %same palette as the numbers, one step per category
                scatter(x,y,5,gcol(g,:),'filled')
                hl = gobjects(1,ng); %empty points for the legend, the real ones are mixed
                for k = 1:ng
                    hl(k) = plot(NaN,NaN,'.','Color',gcol(k,:),'MarkerSize',16);
                end
                legend(hl,gname,'Interpreter','none','FontSize',7,'Location','southoutside','NumColumns',2,'Box','off')
            else
                val = double(val);
                scatter(x,y,5,val,'filled')
                lims = prctile(val,[2 98]);
                if lims(1) == lims(2)
                    lims = lims + [-0.5 0.5];
                end
                clim(lims)
                colorbar
            end
            hold off
            axis equal
            xlim(xl)
            ylim(yl)
            set(gca,'FontSize',9,'TickDir','out')
            title(color_list{c,1},'Interpreter','none','FontSize',11)
            if strcmp(color_all{c,1},'animal') == true
                title('animal','FontSize',11)
            end
        end
        xlabel(tl,sprintf('PC%d (%.0f%%)',prs(i,1),R.explained(prs(i,1))),'FontSize',13)
        ylabel(tl,sprintf('PC%d (%.0f%%)',prs(i,2),R.explained(prs(i,2))),'FontSize',13)
        title(tl,['All animals together, ' R.area ': ' num2str(nev) ' events of ' num2str(numel(R.animals)) ' animals (color limits: 2nd and 98th percentile)'],'FontSize',14)
        if savecheck == 1
            fname = sprintf('PCATest-%s-allAnimals-scatter-PC%d-PC%d.png',R.area,prs(i,1),prs(i,2));
            exportgraphics(gcf,[all_dir '\' fname],'Resolution',200)
            if close_figs == 1
                close(gcf)
            end
        end
    end
end


%% Data Visualization: Histograms and parallel analysis of all animals together
for p = 1:nprb
    if isempty(pcaAll{p}) == true
        continue
    end
    R = pcaAll{p};
    nf = numel(R.feats);
    figbase = [all_dir '\PCATest-' R.area '-allAnimals'];

    %4 features per row, each with its raw values (grey) and what goes into the PCA (blue) next to it
    figure()
    set(gcf,'Position',[20 40 1880 960]);
    tl = tiledlayout(ceil(nf/4),8,'TileSpacing','compact','Padding','compact');
    for f = 1:nf
        for ba = 1:2
            nexttile
            if ba == 1
                x = rawAll{p}(:,f);
                zx = (x - mean(x))/std(x);
                hcol = [0.6 0.6 0.6];
                ttl = R.feats{f};
            else
                x = R.Z(:,f);
                zx = x;
                hcol = hues(1,:);
                ttl = [R.ftrans{f} ' + z-score'];
            end
            histogram(x,30,'FaceColor',hcol,'EdgeColor','none','FaceAlpha',1)
            title({ttl,sprintf('skew %.1f, max |z| %.1f',skewness(x),max(abs(zx)))},'Interpreter','none','FontSize',9)
            set(gca,'FontSize',8,'TickDir','out','Box','off')
        end
    end
    ylabel(tl,'events')
    title(tl,[R.animal ' ' R.area ': features before (grey) and after (blue), ' num2str(R.n_events) ' events'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[figbase '-hist.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end

    %variance of each component against the shuffles
    figure()
    plot(R.latent,'.-','Color',hues(1,:),'MarkerSize',18,'LineWidth',1.5)
    hold on
    plot(R.pa95,'--','Color',[0.4 0.4 0.4],'LineWidth',1.5)
    xline(R.npc_pa + 0.5,'k:','LineWidth',1.5)
    hold off
    legend({'events','95th percentile of the shuffles','kept: left of this line'},'Box','off')
    xlabel('component')
    ylabel('variance')
    xlim([0.5 nf + 0.5])
    set(gca,'FontSize',13,'TickDir','out','Box','off')
    title({[R.animal ' ' R.area ': ' num2str(R.npc_pa) ' components kept'],sprintf('together %.0f%% of the variance',sum(R.explained(1:R.npc_pa)))})
    if savecheck == 1
        exportgraphics(gcf,[figbase '-parallel.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Scree plot, variance explained by each component of all animals together
group_cols = [37 125 224; 242 166 0; 106 76 226; 0 138 23; 128 74 28; 220 50 60; 120 120 120]/255; %one per row of group_names
if numel(group_names) > size(group_cols,1)
    group_cols = lines(numel(group_names)); %you added groups
end
for p = 1:nprb
    if isempty(pcaAll{p}) == true
        continue
    end
    R = pcaAll{p};
    nf = numel(R.feats);
    cumvar = cumsum(R.explained);
    n90 = find(cumvar >= 90,1); %components needed for 90% of the variance
    contrib = R.loadings.^2.*R.explained'; % [features x components] % of the variance, each column adds up to its component

    %every feature gets a shade of its group's color, dark to light
    fcol = zeros(nf,3);
    for g = unique(R.fgroup)
        gf = find(R.fgroup == g);
        shade = linspace(-0.35,0.6,numel(gf)); %negative = towards black, positive = towards white
        if isscalar(gf) == true
            shade = 0;
        end
        for i = 1:numel(gf)
            fcol(gf(i),:) = group_cols(g,:)*(1 - abs(shade(i))) + max(shade(i),0);
        end
    end
    figure()
    set(gcf,'Position',[20 40 1880 900]);
    tl = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

    %each component, split into what every feature brings in
    nexttile([1 2])
    b = bar(contrib','stacked','EdgeColor','w','BarWidth',0.9);
    for f = 1:nf
        b(f).FaceColor = fcol(f,:);
    end
    hold on
    for k = 1:nf
        ybot = 0;
        for f = 1:nf
            if contrib(f,k) >= 0.4 %a number doesn't fit in smaller ones
                tcol = 'w';
                if fcol(f,:)*[0.3; 0.59; 0.11] > 0.55
                    tcol = 'k'; %on the light colors
                end
                text(k,ybot + contrib(f,k)/2,num2str(f),'HorizontalAlignment','center','FontSize',8,'Color',tcol)
            end
            ybot = ybot + contrib(f,k);
        end
        text(k,ybot + 0.2,sprintf('%.1f%%',R.explained(k)),'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',10,'FontWeight','bold')
    end
    xline(R.npc_pa + 0.5,'k:','LineWidth',1.5)

    %legend with the group names as headings (empty points, so they have no color box)
    hl = gobjects(1,0);
    names = {};
    for g = unique(R.fgroup)
        for f = find(R.fgroup == g)
            hl(end+1) = b(f); %#ok<SAGROW>
            names{end+1} = [num2str(f) '  ' strrep(R.feats{f},'_','\_')]; %#ok<SAGROW>
        end
        hl(end+1) = plot(NaN,NaN,'LineStyle','none','Marker','none'); %#ok<SAGROW>
        names{end+1} = ['\bf' group_names{g}]; %#ok<SAGROW>
    end
    hold off
    lg = legend(hl,names,'Box','off','Location','northeast','FontSize',11);
    lg.Direction = 'reverse'; %same order as in the bars
    xlabel('component')
    ylabel('variance explained (%)')
    xticks(1:nf)
    xlim([0.4 nf + 0.6])
    ylim([0 max(R.explained)*1.08])
    set(gca,'FontSize',13,'TickDir','out','Box','off')
    title('split by feature (squared loading x variance of the component)')

    %added up
    nexttile
    plot(cumvar,'.-','Color',hues(1,:),'MarkerSize',18,'LineWidth',1.5)
    hold on
    yline(90,'--','90%','Color',[0.4 0.4 0.4],'LineWidth',1.5,'LabelHorizontalAlignment','left','FontSize',12)
    xline(R.npc_pa + 0.5,'k:','kept: left of this line','LineWidth',1.5,'LabelVerticalAlignment','bottom','FontSize',12)
    hold off
    xlabel('component')
    ylabel('variance explained, added up (%)')
    xlim([0.4 nf + 0.6])
    ylim([0 100])
    set(gca,'FontSize',13,'TickDir','out','Box','off')
    title(sprintf('%d components for 90%%, the %d kept ones explain %.0f%%',n90,R.npc_pa,cumvar(R.npc_pa)))
    title(tl,['All animals together, ' R.area ', ' num2str(R.n_events) ' events'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[all_dir '\PCATest-' R.area '-allAnimals-scree.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Heatmap of features and everything else vs components, all animals together
for p = 1:nprb
    if isempty(pcaAll{p}) == true
        continue
    end
    R = pcaAll{p};
    nf = numel(R.feats);
    npc = R.npc_show;

    %same column positions in both panels, and the same height for every row
    wcol = min(0.075,0.5/npc);
    hrow = 0.77/(nf + nmeta);
    ytop = 0.86 - nf*hrow; %bottom edge of the top panel
    xshare = 0.17 + npc*wcol + 0.015; %extra column
    xbar = min(xshare + wcol + 0.2,0.92); %colorbars, right of the group names
    figure()
    set(gcf,'Position',[40 40 1150 960]);

    %top: Pearson r of each feature with each component
    axes('Position',[0.17 ytop npc*wcol nf*hrow]);
    imagesc(R.r_feat(:,1:npc))
    colormap(gca,bwr)
    clim([-1 1])
    for k = 1:npc
        for f = 1:nf
            tcol = 'k';
            if abs(R.r_feat(f,k)) >= 0.6
                tcol = 'w'; %on the dark cells
            end
            text(k,f,sprintf('%.2f',R.r_feat(f,k)),'HorizontalAlignment','center','FontSize',8,'Color',tcol)
        end
        lbl = {['PC' num2str(k)],sprintf('%.0f%%',R.explained(k))};
        if k <= R.npc_pa
            lbl{end+1} = 'kept'; %#ok<SAGROW>
        else
            lbl{end+1} = '-'; %#ok<SAGROW>
        end
        text(k,0.4,lbl,'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9,'FontWeight','bold')
    end
    for f = 2:nf
        if R.fgroup(f) ~= R.fgroup(f-1)
            yline(f - 0.5,'k','LineWidth',1.5,'Alpha',1) %between groups
        end
    end
    xticks([])
    yticks(1:nf)
    yticklabels(R.feats)
    set(gca,'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0])
    cb = colorbar('Position',[xbar ytop 0.015 nf*hrow]);
    cb.Label.String = 'Pearson r, feature with PC score';

    %extra column: how much of each feature is in the kept components
    axes('Position',[xshare ytop wcol nf*hrow]);
    imagesc(R.share_kept)
    colormap(gca,blues)
    clim([0 1])
    for f = 1:nf
        tcol = 'k';
        if R.share_kept(f) >= 0.6
            tcol = 'w';
        end
        text(1,f,sprintf('%.2f',R.share_kept(f)),'HorizontalAlignment','center','FontSize',8,'Color',tcol)
    end
    text(1,0.4,{'share in','kept PCs'},'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9,'FontWeight','bold')
    for g = unique(R.fgroup)
        gf = find(R.fgroup == g);
        text(1.65,mean(gf),group_names{g},'FontSize',10,'FontWeight','bold')
        if gf(1) > 1
            yline(gf(1) - 0.5,'k','LineWidth',1.5,'Alpha',1)
        end
    end
    set(gca,'XTick',[],'YTick',[])

    %bottom: what the PCA didn't see
    axes('Position',[0.17 0.05 npc*wcol nmeta*hrow]);
    h = imagesc(R.metaFrac(:,1:npc));
    set(h,'AlphaData',isnan(R.metaFrac(:,1:npc)) == false) %blank = only one value
    colormap(gca,blues)
    clim([0 1])
    for k = 1:npc
        for m = 1:nmeta
            if isnan(R.metaFrac(m,k)) == false
                tcol = 'k';
                if R.metaFrac(m,k) >= 0.6
                    tcol = 'w';
                end
                text(k,m,sprintf('%.2f',R.metaFrac(m,k)),'HorizontalAlignment','center','FontSize',8,'Color',tcol)
            end
        end
    end
    yline(sum(strcmp(meta_all(:,2),'cat')) + 0.5,'k','LineWidth',1.5,'Alpha',1) %categories above, numbers below
    xticks([])
    yticks(1:nmeta)
    yticklabels(meta_all(:,1))
    set(gca,'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0])
    cb = colorbar('Position',[xbar 0.05 0.015 nmeta*hrow]);
    cb.Label.String = 'fraction of the PC score explained';
    text(npc + 0.7,mean([1 nmeta]),{'not in the PCA','','above the line:','between-group / total','sum of squares','','below the line:','squared Spearman r','','blank = only one value'},'FontSize',9)
    sgtitle([R.animal ' ' R.area ', ' num2str(R.n_events) ' events'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[all_dir '\PCATest-' R.area '-allAnimals-heatmap.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Are the combined components in every animal?
for p = 1:nprb
    if isempty(pcaAll{p}) == true
        continue
    end
    R = pcaAll{p};
    nw = numel(R.animals);
    figure()
    set(gcf,'Position',[40 40 1300 800]);
    tl = tiledlayout(1,2,'TileSpacing','compact');
    for i = 1:2
        if i == 1
            S = R.simDrop(:,1:R.npc_show);
            K = R.rankDrop(:,1:R.npc_show);
            ttl = 'combined PCA again without this animal';
        else
            S = R.simOwn(:,1:R.npc_show);
            K = R.rankOwn(:,1:R.npc_show);
            ttl = 'this animal''s own PCA';
        end
        nexttile
        imagesc(S)
        colormap(gca,blues)
        clim([0 1])
        for k = 1:R.npc_show
            for j = 1:nw
                tcol = 'k';
                if S(j,k) >= 0.6
                    tcol = 'w';
                end
                text(k,j,sprintf('%.2f (PC%d)',S(j,k),K(j,k)),'HorizontalAlignment','center','FontSize',9,'Color',tcol)
            end
        end
        xticks(1:R.npc_show)
        xticklabels(compose('PC%d',1:R.npc_show))
        yticks(1:nw)
        yticklabels(R.animals)
        set(gca,'TickLabelInterpreter','none','FontSize',11,'TickLength',[0 0])
        title(ttl,'FontSize',12)
    end
    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = '|cosine similarity| of the loadings';
    xlabel(tl,'component of the combined PCA (in brackets: PC number of its match)','FontSize',12)
    title(tl,['All animals together, ' R.area ': do the components come back?'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[all_dir '\PCATest-' R.area '-allAnimals-repeatability.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Leave out, all animals together
for p = 1:nprb
    if isempty(pcaAll{p}) == true
        continue
    end
    R = pcaAll{p};
    figure()
    set(gcf,'Position',[40 40 1300 700]);
    tl = tiledlayout(1,2,'TileSpacing','compact');
    for i = 1:2
        LR = sortrows(R.leaveReport(R.leaveReport.is_group == (i == 2),:),'r_dist','descend'); %barh starts at the bottom, so the biggest change ends up on top
        nexttile
        barh(LR.r_dist,'FaceColor',hues(1,:),'EdgeColor','none')
        for j = 1:height(LR)
            text(max(LR.r_dist(j),0) + 0.01,j,sprintf('%.2f',LR.r_dist(j)),'FontSize',10)
        end
        yticks(1:height(LR))
        yticklabels(LR.left_out)
        xlim([min([0; LR.r_dist]) 1.1])
        set(gca,'TickLabelInterpreter','none','FontSize',12,'TickDir','out','Box','off')
        if i == 1
            title('one feature left out')
        else
            title('one group left out')
        end
    end
    xlabel(tl,'Spearman r of the distances between events, with vs without (1 = nothing changed)','FontSize',13)
    title(tl,[R.animal ' ' R.area ', first ' num2str(R.npc_show) ' components'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[all_dir '\PCATest-' R.area '-allAnimals-leaveout.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Post-run report: all animals together
for p = 1:nprb
    if isempty(pcaAll{p}) == true
        continue
    end
    R = pcaAll{p};
    disp(['All animals together, ' R.area ': ' num2str(R.npc_pa) ' components kept, ' sprintf('%.0f%%',sum(R.explained(1:R.npc_pa))) ' of the variance'])
    disp(R.bootReport(1:R.npc_show,:))
    if savecheck == 1
        disp(['  oscillation_pcaViewer(''' all_dir '\PCATest-' R.area '-allAnimals.mat'')'])
    end
end
