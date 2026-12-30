%% OscillationEvents_PCATest_Jaccard.m
%
% Second version of OscillationEvents_PCATest.m. Everything up to the Gaussian mixture is the
%   same. There every Gaussian is a group, here BIC picks the number of Gaussians, and those get
%   merged into groups. Every number of groups is scored by how well its groups come back when
%   the events are resampled (Jaccard), and all of them get saved.
%
% Description: What do the clustering features do in a PCA, and do the events form groups in
%   it? Helps decide whether to take more features out. Only loads what
%   OscillationEvents_Features saved, and doesn't change it. Every animal and probe gets
%   its own PCA:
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
%     8. Gaussian mixture on the kept components of 7, or on enough of them for pc_var % of
%        the variance (pc_rule), clust_areas only. The number of Gaussian components (1 to
%        Kmax) is the one with the lowest BIC. Then they get merged into groups, two at a
%        time, down to one group: always the pair that lowers the entropy most, so the two
%        that overlap most (Baudry et al. 2010, J Comput Graph Stat, 10.1198/jcgs.2010.08111).
%        Loads the saved file of 7, so it also runs with only the Setup section before it
%     9. score every number of groups: a group passes if its mean Jaccard with its best match
%        in gmm_boot refits of resampled events is jac_pass or more, the others are called
%        continuum. Also, no pass rule: do the groups come back without one group of features,
%        and does each animal's own fit find the same ones? Do components fitted on the other
%        animals predict an animal better than one Gaussian?
%    10. provisional pick (n_primary): the elbow of the entropy plot if all its groups pass,
%        else the next smaller number of groups that all pass, 1 = continuum. n_use overrules
%        it. To look at another number of groups later: set n_use and load_saved = 1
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
%   clust_areas (cell of strings) - which of prb_names get the Gaussian mixture
%   n_use ([] or a number of groups), load_saved (0/1) - see setup. load_saved = 1 also loads
%     the saved -GMM.mat (Outputs)
%   pc_rule (0/1), pc_var (%), Kmax, gmm_reps, gmm_reg, gmm_boot, jac_pass, jac_low,
%     n_ari, post_min, n_bins - see setup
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
%   gmmAll (cell, 1 x clust_areas) - struct of the Gaussian mixture. Events in the rows of
%     pcaAll .scores. Components are numbered by size, groups by total probability (1 = biggest):
%       .area, .animals, .feats, .npc (PCs used)
%       .bic, .ICL [1 x Kmax] - lower = better, .ICL = .bic + 2*entropy (only to look at)
%       .p_groupK {1 x Kmax} [events x K], .groupK [events x Kmax] - every number of components:
%         probability of being in each one, and the most likely one
%       .n_comp - components with the lowest BIC, .gm (gmdistribution) - that fit
%       .tau_comp [events x n_comp] - its probabilities
%       .entropy [1 x n_comp] - with 1, 2, ... groups
%       .n_merged [1 x n_comp] - (n) = events in the two groups that merge when n become n-1
%       .n_elbow (NaN = under 4 components), .elbow_line [2 x 2] - slope and intercept of the
%         line before / after the elbow
%       .n_primary (provisional pick, 1 = continuum), .n_use (used), .K (the same number,
%         groups and not components)
%       .jacReport (table, one row per group of every number of groups from 2) - n_groups, group,
%         n_events, jac_mean, frac_low (fraction of refits at jac_low or lower), pass (logical)
%       .n_noconv (fits that didn't converge), .meta, .ev_row (like pcaAll), .settings_gmm
%       .level (struct array, 1 x n_comp) - level(n) = n groups. level(1) only has the first 4:
%         .comp2group [1 x n_comp] - group of each component
%         .p_group [events x n] - its components summed
%         .group, .p_max [events x 1] - the most likely group and its probability
%         .jac [gmm_boot x n] - best Jaccard of each group in each refit
%         .jac_mean, .jac_frac_low, .n_events (events per group), .pass (logical) [1 x n]
%         .glabel {1 x n} - 'group 1', 'group 2 (continuum)', ...
%         .loo [feature groups x n] - best Jaccard without that feature group
%         .leaveGroups (table) - left_out, npc, jac (= .loo)
%         .frac [animals x n] - mean p_group
%         .ari [1 x animals] - adjusted Rand index of the animal's own fit with .group, 1 if
%           both have all events in one group, NaN = too few events for its own fit
%         .ari_range [2 x animals] - 5th and 95th percentile with as many random pooled events
%         .ari_onegroup [1 x animals] (logical) - ARI set to 1, because both fits have all
%           events in one group
%         .n_rand_onegroup [1 x animals] - how many of the n_ari random samples were set to 1
%           for that reason, NaN = too few events
%         .gm_own {1 x animals} - own fit, n_comp components in the order of the fit (same at
%           every level, [] = too few events)
%         .comp2group_own {1 x animals} [1 x n_comp] - pooled group that each of those matches
%         .groupZ [features x n] - mean z-score of each feature, weighted by p_group
%         .pair [1 x 2] - the two PCs that separate the groups best
%     and only if n_comp > 1:
%       .left_out, .loo_npc [feature groups x 1] - feature group, PCs kept without it
%       .age (days, from the name), .n_events [1 x animals]
%       .ll_gain [1 x animals] - log-likelihood per event of the left-out animal, n_comp
%         components minus one
%     and only if K > 1, copied from level(n_use): .p_group, .group, .p_max, .pass, .glabel,
%       .groupZ, .pair, .frac, .ari, .ari_range, .ari_onegroup, .n_rand_onegroup, .leaveGroups,
%       .gm_own, .comp2group, .comp2group_own
%   gmmReport (cell, 1 x clust_areas) - table, one row per animal, [] if K = 1. ari_below_range
%     = ARI under the random samples: 1 / 0, NaN = not tested (too few events)
%   Saved (savecheck = 1), a new run overwrites the old one:
%     <res_dir>\<animal>\<animal>-PCATest-<area>.mat (the fields of pcaRes as variables)
%       and PNGs: -hist, -parallel, -heatmap, -scatter-PC<x>-PC<y>, -leaveout
%     <res_dir>\PCATest-summary.csv (pcaReport), PCATest-acrossAnimals.mat, and PNGs:
%       PCATest-<area>-animals-matchedToFirst, -animals-matchedPairwise, -leaveout
%     <res_dir>\all_animals\PCATest-<area>-allAnimals.mat (pcaAll) and PNGs: -hist, -parallel,
%       -scree, -heatmap, -scatter-PC<x>-PC<y>, -repeatability, -leaveout
%       (all_animals_eqfreqs instead of all_animals if spec_weight = 0)
%     in there, GMM_Jaccard\ (GMM_Jaccard_<pc_var>pct\ if pc_rule = 1):
%       PCATest-<area>-allAnimals-GMM.mat (the fields of gmmAll as variables) and PNGs:
%       -GMM-density, -GMM-chooseK, and if K > 1 also -GMM-leavegroup, -GMM-animals,
%       -GMM-membership, -GMM-features, -GMM-checks. If K > 1, all but -GMM-density have
%       -<n_use>groups at the end
%     The PCA files are the same ones PCATest makes (same settings = same results). The
%       Gaussian mixture has its own folder, so the BIC version stays
%
% Dependencies: OscillationEvents_Features.m (run on every animal, same version and
%   settings), Statistics and Machine Learning Toolbox (pca, pdist, corr, prctile,
%   tiedrank, skewness, fitgmdist), matchpairs (R2019a or newer).
%
% References:
%   Paper: Baudry et al. 2010, J Comput Graph Stat 19:332-353, doi 10.1198/jcgs.2010.08111 - merging
%     Gaussian components by entropy, and the elbow of the entropy plot
%   Paper: Hennig 2007, Comput Stat Data Anal 52:258-271, doi 10.1016/j.csda.2006.11.025 - Jaccard
%     of each group with its best match in resampled data
%   Paper: Schwarz 1978, Ann Stat 6:461-464, doi 10.1214/aos/1176344136 - BIC
%   Paper: Biernacki et al. 2000, IEEE Trans Pattern Anal Mach Intell 22:719-725,
%     doi 10.1109/34.865189 - ICL
%   Paper: Hubert & Arabie 1985, J Classif 2:193-218, doi 10.1007/BF01908075 - adjusted Rand index
%   Paper: Horn 1965, Psychometrika 30:179-185, doi 10.1007/BF02289447 - parallel analysis (here
%     with shuffled data and the 95th percentile, not the mean of random data)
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
%   - The Gaussian mixture always uses the saved file: with savecheck = 0 that's the one of
%     the last saved run. It needs at least 2 kept components and '-p<age>' in every name.
%   - The merging step was adopted after looking at the data.
%   - No null test against data without clusters is done, so the groups are regions of feature
%     space, not established event types. Stable groups can also come from one skewed cloud, and
%     every animal can have the same skew, so look for a dip in -GMM-density.
%   - Merging only adds probabilities up. Components stay together once merged, but an event's
%     most likely group can still change between levels, because it comes from the summed ones.
%   - Elbow: the merged events are counted from their most likely group, and the two lines are
%     fitted separately. Both are choices of this script, not of Baudry et al.
%   - Every refit has the same number of components as the pooled fit and gets merged by itself.
%   - An animal with fewer than n_comp*(npc+1) events gets no fit of its own (ARI = NaN).
%   - Jaccard = events in both groups / events in either one. Each drawn event counts once,
%     and events that weren't drawn don't count. Two groups can have the same best match.
%   - The PCA is not redone in the resamples.
%   - load_saved = 1 keeps the scores of the saved run: changing jac_pass or jac_low does nothing
%     then. It stops if pc_rule, pc_var, npc or the PCA itself are not the ones of the fit.
%   - 'Travel and correlation' is only shank_xc_r_med, so leaving that group out also shows
%     what happens without its spike at zero.
%   - The left-out animal did help make the PCs, only the mixture is fitted without it.
%   - Group numbers go by size, so they can swap with new data or another number of groups. See -GMM-features.


%% NEEDS INPUT FIRST: SET UP ANALYSIS INFO

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data?
animals = {'20260226-p12','20260411-p9','20260423-p12','20260616-p7','20260820-p8','20260921-p8','20261011-p7', ...
    '20261127-p11_1','20261127-p11_2','20261129-p11_1','20261129-p11_2','20261130-p9','20261201-p10'};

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

%%%Gaussian mixture on all animals together%%%
clust_areas = {'V1'}; %which of prb_names? add 'S1' to do that one too
pc_rule = 0; %how many components go into the mixture?
    % 0 = the ones the parallel analysis keeps
    % 1 = as many as it takes to explain pc_var % of the variance (results get their own folder)
pc_var = 90; %only for pc_rule = 1
Kmax = 8; %most Gaussian components to try, the lowest BIC wins. Those get merged into groups
n_use = []; %how many groups for the figures and the scripts after this one?
    % [] = the provisional pick (n_primary)
load_saved = 0; %skip the fitting?
    % 0 = no, fit everything
    % 1 = yes, load the last saved fit and only redraw it with n_use groups
gmm_boot = 100; %resamples of the events, only for the number of components that BIC picks
jac_pass = 0.75; %a group passes if its mean Jaccard is at least this
jac_low = 0.5; %also report how often it's this or lower
gmm_reps = 10; %every fit starts from this many random places, the best one is kept
gmm_reg = 1e-3; %small number added to the variances so a group can't collapse on repeated events
n_ari = 200; %random samples per animal for the expected ARI range (the slow part)
post_min = 0.8; %events less sure than this about their group are grey in the scatter plots
n_bins = 40; %bins per PC in the density plots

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
%Ref: Horn 1965 (parallel analysis)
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


%% Data Analysis: Gaussian mixture on the PCA of all animals together, how many Gaussian components?
%only needs the Setup section and the saved -allAnimals.mat files, not the rest of this script
%all the fitting comes first (this section and the next three), then one merge loop, then the scoring
all_dir = [res_dir '\all_animals'];
if spec_weight == 0
    all_dir = [res_dir '\all_animals_eqfreqs'];
end
gmm_dir = [all_dir '\GMM_Jaccard']; %own folder, so the results of PCATest stay
if pc_rule == 1
    gmm_dir = [gmm_dir '_' num2str(pc_var) 'pct'];
end
if savecheck == 1 && isfolder(gmm_dir) == false
    mkdir(gmm_dir)
end
narea = numel(clust_areas);
gmmPCA = cell(1,narea); %the loaded PCA of each area
gmmAll = cell(1,narea); %the clustering results
gmopts = statset('MaxIter',1000);

%Ref: Hennig 2007 (compares each group with its best match in resampled data)
%Jaccard of every pair of groups from a table of counts, group in one fit x group in the other (events in both / events in either)
%the max(...,1) turns 0/0 (two empty groups) into 0
jacc = @(C) C./max(sum(C,2) + sum(C,1) - C,1);

%Ref: Hubert & Arabie 1985
%adjusted Rand index of a table of counts, group in one fit x group in the other (1 = same groups, 0 = chance)
comb2 = @(x) sum(x(:).*(x(:)-1)/2); %number of pairs in each count, summed
ari = @(C) (comb2(C) - comb2(sum(C,2))*comb2(sum(C,1))/comb2(sum(C(:)))) / ...
    ((comb2(sum(C,2)) + comb2(sum(C,1)))/2 - comb2(sum(C,2))*comb2(sum(C,1))/comb2(sum(C(:))));

%for the merging
xlx = @(p) p.*log(p + (p == 0)); %p*log(p), and 0 for p = 0 instead of NaN
grp_p = @(tau,c2g) tau*double(c2g(:) == 1:max(c2g)); %group probabilities [events x groups]: the components of each group summed

%warnings about fits that didn't converge would print hundreds of times, they get counted in n_noconv instead
wids = {'stats:gmdistribution:FailedToConverge','stats:gmdistribution:FailedToConvergeReps'};
for i = 1:numel(wids)
    warning('off',wids{i})
end
tau_full = cell(1,narea); %component probabilities of the pooled fit
for c = 1:narea
    pca_file = [all_dir '\PCATest-' clust_areas{c} '-allAnimals.mat'];
    if isfile(pca_file) == false
        error(['No PCA of all animals for ' clust_areas{c} '. Run the sections above with savecheck = 1 first: ' pca_file])
    end
    R = load(pca_file);
    gmmPCA{c} = R;
    npc = R.npc_pa;
    if pc_rule == 1
        npc = find(cumsum(R.explained) >= pc_var,1); %the first components that get there together
    end
    S = R.scores(:,1:npc); % [events x components used]
    nev = size(S,1);

    %no fitting? load the last fit, and make sure it belongs to these settings and this PCA
    if load_saved == 1
        gmm_file = [gmm_dir '\PCATest-' R.area '-allAnimals-GMM.mat'];
        if isfile(gmm_file) == false
            error(['No saved Gaussian mixture for ' R.area '. Run it with load_saved = 0 first: ' gmm_file])
        end
        G = load(gmm_file);
        if isfield(G,'level') == false
            error(['This file is from before the merging. Run it with load_saved = 0 first: ' gmm_file])
        end
        if G.n_comp > 1 && isfield(G.level,'ari_onegroup') == false
            error(['This file is from before ari_onegroup and n_rand_onegroup were saved. Run it with load_saved = 0 first: ' gmm_file])
        end
        if G.settings_gmm.pc_rule ~= pc_rule || G.settings_gmm.pc_var ~= pc_var || G.npc ~= npc
            error(['The saved Gaussian mixture of ' R.area ' has another pc_rule, pc_var or number of PCs. Change them back, or run it with load_saved = 0'])
        end
        if size(G.tau_comp,1) ~= nev || any(abs(posterior(G.gm,S) - G.tau_comp) > 1e-6,'all')
            error(['The PCA of ' R.area ' changed since the Gaussian mixture was saved. Run it with load_saved = 0'])
        end
        gmmAll{c} = G;
        continue
    end
    rng(rng_seed)

    G = struct();
    G.area = R.area;
    G.animals = R.animals;
    G.npc = npc;
    G.feats = R.feats;

    %fit every number of components on the pooled events
    %Ref: Schwarz 1978 (BIC), Biernacki et al. 2000 (ICL)
    disp(['PCATest: Gaussian mixture on ' R.area ', ' num2str(nev) ' events'])
    fits = cell(1,Kmax);
    G.bic = zeros(1,Kmax); %picks the number of components
    G.ICL = zeros(1,Kmax); %BIC plus a penalty for overlap, only to look at
    G.n_noconv = 0;
    G.p_groupK = cell(1,Kmax);
    G.groupK = zeros(nev,Kmax);
    for K = 1:Kmax
        gm = fitgmdist(S,K,'CovarianceType','full','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
        G.bic(K) = gm.BIC;
        G.n_noconv = G.n_noconv + (gm.Converged == false);

        %number the components by size, 1 = the biggest
        [~,ord] = sort(gm.ComponentProportion,'descend');
        fits{K} = gmdistribution(gm.mu(ord,:),gm.Sigma(:,:,ord),gm.ComponentProportion(ord));
        G.p_groupK{K} = posterior(fits{K},S); % [events x K] soft membership
        [~,G.groupK(:,K)] = max(G.p_groupK{K},[],2);
        G.ICL(K) = G.bic(K) - 2*sum(xlx(G.p_groupK{K}),'all'); %-sum(p*log(p)) = entropy
    end

    %lowest BIC wins
    [~,G.n_comp] = min(G.bic);
    disp(['PCATest: BIC picks ' num2str(G.n_comp) ' components'])
    if G.n_comp == Kmax
        disp('  careful, that is the most you tried (Kmax). BIC could go lower with more')
    end
    G.gm = fits{G.n_comp};
    G.tau_comp = G.p_groupK{G.n_comp}; % [events x components]
    tau_full{c} = G.tau_comp;

    %one group, until the scoring section finds more
    G.level = struct('comp2group',ones(1,G.n_comp));
    G.entropy = zeros(1,G.n_comp);
    G.n_merged = zeros(1,G.n_comp);
    G.n_elbow = NaN;
    G.elbow_line = nan(2,2);
    G.n_primary = 1;
    G.n_use = 1;
    G.jacReport = table();

    %to find the events back, rows like tau_comp
    G.meta = R.meta;
    G.ev_row = R.ev_row;
    G.settings_gmm = struct('Kmax',Kmax,'gmm_reps',gmm_reps,'gmm_reg',gmm_reg,'gmm_boot',gmm_boot,'jac_pass',jac_pass,'jac_low',jac_low, ...
        'n_ari',n_ari,'post_min',post_min,'rng_seed',rng_seed,'pc_rule',pc_rule,'pc_var',pc_var);
    gmmAll{c} = G;
end


%% Data Analysis: Gaussian mixture, fit the resampled events
draws = cell(1,narea);
tau_boot = cell(1,narea);
for c = 1:narea
    G = gmmAll{c};
    if load_saved == 1 || G.n_comp == 1
        continue %nothing to fit
    end
    disp(['PCATest: Gaussian mixture, resampling ' G.area])
    S = gmmPCA{c}.scores(:,1:G.npc);
    nev = size(S,1);
    rng(rng_seed)
    draws{c} = randi(nev,nev,gmm_boot); % [events x resamples] drawn with replacement
    tau_boot{c} = cell(1,gmm_boot);
    for b = 1:gmm_boot
        Sb = S(draws{c}(:,b),:);
        gm = fitgmdist(Sb,G.n_comp,'CovarianceType','full','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
        G.n_noconv = G.n_noconv + (gm.Converged == false);
        tau_boot{c}{b} = posterior(gm,Sb); %of the drawn events, repeated ones included
    end
    gmmAll{c} = G;
end


%% Data Analysis: Gaussian mixture, fit without one group of features
tau_loo = cell(1,narea);
for c = 1:narea
    R = gmmPCA{c};
    G = gmmAll{c};
    if load_saved == 1 || G.n_comp == 1
        continue %nothing to fit
    end
    disp(['PCATest: Gaussian mixture, leaving out feature groups of ' G.area])
    rng(rng_seed)
    nev = size(R.scores,1);
    groups = unique(R.fgroup);
    G.left_out = string(group_names(groups))';
    npc = zeros(numel(groups),1); %components kept without this feature group
    tau_loo{c} = cell(1,numel(groups));
    for i = 1:numel(groups)
        %take its columns out, and weigh the rest again because there can be fewer spectral features now
        stay = R.fgroup ~= groups(i);
        nf = sum(stay);
        wt = ones(1,nf);
        isspec = ismember(R.feats(stay),spec_feats);
        if spec_weight == 1
            wt(isspec) = 1/sqrt(sum(isspec));
        end
        Zw = R.Z(:,stay).*wt;

        %PCA again, and the number of components by the same rule as before
        [~,Sl,latent,~,explained] = pca(Zw);
        if pc_rule == 1
            npc(i) = find(cumsum(explained) >= pc_var,1);
        else
            pa_ev = zeros(n_pa,nf); % [shuffles x components]
            for j = 1:n_pa
                Zs = Zw;
                for f = 1:nf
                    Zs(:,f) = Zw(randperm(nev),f);
                end
                pa_ev(j,:) = sort(eig(cov(Zs)),'descend')';
            end
            npc(i) = find(latent' <= prctile(pa_ev,95,1),1) - 1; %up to the first one that isn't above the shuffles
        end

        %same number of Gaussian components on all events
        gm = fitgmdist(Sl(:,1:npc(i)),G.n_comp,'CovarianceType','full','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
        G.n_noconv = G.n_noconv + (gm.Converged == false);
        tau_loo{c}{i} = posterior(gm,Sl(:,1:npc(i)));
    end
    G.loo_npc = npc;
    gmmAll{c} = G;
end


%% Data Analysis: Gaussian mixture, fit each animal
%doesn't change anything above
tau_own = cell(1,narea);
own_fits = cell(1,narea);
tau_rand = cell(1,narea);
rand_ev = cell(1,narea); %which events are in each random sample
for c = 1:narea
    R = gmmPCA{c};
    G = gmmAll{c};
    if load_saved == 1 || G.n_comp == 1
        continue %nothing to fit
    end
    S = R.scores(:,1:G.npc);
    nev = size(S,1);
    nw = numel(G.animals);
    rng(rng_seed)
    G.age = zeros(1,nw); %postnatal day, from the animal name
    G.n_events = zeros(1,nw);
    G.ll_gain = nan(1,nw); %left out: log-likelihood per event, n_comp components minus one
    tau_own{c} = cell(1,nw);
    own_fits{c} = cell(1,nw);
    tau_rand{c} = cell(nw,n_ari);
    rand_ev{c} = cell(nw,n_ari);
    for j = 1:nw
        disp(['PCATest: Gaussian mixture, checking ' R.animals{j}])
        mine = R.meta.animal == R.animals{j};
        nm = sum(mine);
        G.n_events(j) = nm;
        tok = regexp(R.animals{j},'-p(\d+)','tokens','once');
        G.age(j) = str2double(tok{1});

        if nm < G.n_comp*(G.npc + 1)
            disp(['  only ' num2str(nm) ' events, too few for its own fit with ' num2str(G.n_comp) ' components. Skipped, its ARI stays NaN'])
        else
            %own fit, only this animal's events
            gm = fitgmdist(S(mine,:),G.n_comp,'CovarianceType','full','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
            G.n_noconv = G.n_noconv + (gm.Converged == false);
            own_fits{c}{j} = gm;
            tau_own{c}{j} = posterior(gm,S(mine,:));

            %as many events from anywhere in the pool, to see what ARI you'd expect
            for i = 1:n_ari
                evs = randperm(nev,nm);
                gm = fitgmdist(S(evs,:),G.n_comp,'CovarianceType','full','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
                G.n_noconv = G.n_noconv + (gm.Converged == false);
                rand_ev{c}{j,i} = evs;
                tau_rand{c}{j,i} = posterior(gm,S(evs,:));
            end
        end

        %leave this animal out: do the components of the others predict its events better than one Gaussian?
        %merging doesn't change the density, so this is the same for every number of groups
        gmK = fitgmdist(S(mine == false,:),G.n_comp,'CovarianceType','full','Replicates',gmm_reps,'RegularizationValue',gmm_reg,'Options',gmopts);
        gm1 = fitgmdist(S(mine == false,:),1,'CovarianceType','full','RegularizationValue',gmm_reg);
        G.n_noconv = G.n_noconv + (gmK.Converged == false);
        [~,nllK] = posterior(gmK,S(mine,:)); %second output = negative log-likelihood of all the events
        [~,nll1] = posterior(gm1,S(mine,:));
        G.ll_gain(j) = (nll1 - nllK)/nm;
    end
    gmmAll{c} = G;
end


%% Data Analysis: Gaussian mixture, merge the components into groups
%Ref: Baudry et al. 2010
%start with one group per component, then keep joining the two groups that overlap most.
%the same loop for every fit above. The Gaussians never get refitted, only their probabilities get added up
c2g_full = cell(1,narea); %which group each component is in, [number of groups x components]
c2g_boot = cell(1,narea);
c2g_loo = cell(1,narea);
c2g_own = cell(1,narea);
c2g_rand = cell(1,narea);
for c = 1:narea
    G = gmmAll{c};
    if load_saved == 1 || G.n_comp == 1
        continue %nothing to merge
    end
    disp(['PCATest: Gaussian mixture, merging the components of ' G.area])
    nc = G.n_comp;
    taus = [tau_full(c) tau_boot{c} tau_loo{c} tau_own{c} tau_rand{c}(:)']; %the pooled fit has to be the first one
    c2g_all = cell(1,numel(taus));
    for t = 1:numel(taus)
        if isempty(taus{t}) == true
            continue %animal with too few events
        end
        P = taus{t}; % [events x groups] gets a column less every step
        c2g = 1:nc; %group of each component
        comp2group = zeros(nc,nc);
        entropy = zeros(1,nc);
        n_merged = zeros(1,nc); %(n) = events in the two groups that merge when n groups become n-1
        for n = nc:-1:1
            %number the groups by total probability, 1 = the biggest
            [~,ord] = sort(sum(P,1),'descend');
            P = P(:,ord);
            [~,newnum] = sort(ord); %old number to new number
            c2g = newnum(c2g);
            comp2group(n,:) = c2g;
            if n == 1
                break %nothing left to merge, and the entropy of one group is 0
            end
            h = sum(xlx(P),1); % [1 x groups]
            entropy(n) = -sum(h);

            %which pair makes the entropy drop most if it becomes one group?
            top = -Inf;
            for a = 1:n-1
                for b = a+1:n
                    drop = sum(xlx(P(:,a) + P(:,b))) - h(a) - h(b);
                    if drop > top
                        top = drop;
                        pr = [a b];
                    end
                end
            end

            %count the events in those two (x axis of the entropy plot), only needed for the pooled fit
            if t == 1
                [~,hard] = max(P,[],2);
                n_merged(n) = sum(hard == pr(1) | hard == pr(2));
            end

            %merge them
            P(:,pr(1)) = P(:,pr(1)) + P(:,pr(2));
            P(:,pr(2)) = [];
            c2g(c2g == pr(2)) = pr(1);
            c2g(c2g > pr(2)) = c2g(c2g > pr(2)) - 1; %close the gap in the numbers
        end
        c2g_all{t} = comp2group;
        if t == 1
            G.entropy = entropy;
            G.n_merged = n_merged;
        end
    end

    %back to one variable per kind of fit, same order as in taus
    nleft = numel(tau_loo{c});
    nw = numel(G.animals);
    c2g_full{c} = c2g_all{1};
    c2g_boot{c} = c2g_all(1 + (1:gmm_boot));
    c2g_loo{c} = c2g_all(1 + gmm_boot + (1:nleft));
    c2g_own{c} = c2g_all(1 + gmm_boot + nleft + (1:nw));
    c2g_rand{c} = reshape(c2g_all(1 + gmm_boot + nleft + nw + 1:end),nw,n_ari);
    gmmAll{c} = G;
end


%% Data Analysis: Gaussian mixture, score every number of groups and pick one
for c = 1:narea
    R = gmmPCA{c};
    G = gmmAll{c};
    if load_saved == 1 || G.n_comp == 1
        continue %nothing to score
    end
    disp(['PCATest: Gaussian mixture, scoring 2 to ' num2str(G.n_comp) ' groups of ' G.area])
    S = R.scores(:,1:G.npc);
    nc = G.n_comp;
    nw = numel(G.animals);
    nleft = numel(tau_loo{c});

    %the pooled groups at every level. The most likely group comes from the summed probabilities
    level = struct('comp2group',cell(1,nc));
    for n = 1:nc
        level(n).comp2group = c2g_full{c}(n,:);
        level(n).p_group = grp_p(tau_full{c},level(n).comp2group); % [events x groups]
        [level(n).p_max,level(n).group] = max(level(n).p_group,[],2);
    end

    %which pair of components separates the groups best? the one that gives the most events the same group as all components do
    prs = nchoosek(1:G.npc,2);
    same = zeros(size(prs,1),nc);
    for i = 1:size(prs,1)
        g2 = gmdistribution(G.gm.mu(:,prs(i,:)),G.gm.Sigma(prs(i,:),prs(i,:),:),G.gm.ComponentProportion); %same model, only these two components
        tau2 = posterior(g2,S(:,prs(i,:)));
        for n = 2:nc
            [~,lab] = max(grp_p(tau2,level(n).comp2group),[],2);
            same(i,n) = mean(lab == level(n).group);
        end
    end

    G.jacReport = table();
    for n = 2:nc
        L = level(n);

        %do the groups come back when the events are resampled?
        L.jac = zeros(gmm_boot,n);
        for b = 1:gmm_boot
            [~,lab] = max(grp_p(tau_boot{c}{b},c2g_boot{c}{b}(n,:)),[],2);
            [evs,first] = unique(draws{c}(:,b)); %each drawn event counts once
            C = accumarray([L.group(evs) lab(first)],1,[n n]); % [reference group x refit group] events
            L.jac(b,:) = max(jacc(C),[],2)'; %best match of each reference group, 0 if none of its events were drawn
        end

        %which groups pass?
        L.jac_mean = mean(L.jac,1);
        L.jac_frac_low = mean(L.jac <= jac_low,1);
        L.n_events = accumarray(L.group,1,[n 1])';
        L.pass = L.jac_mean >= jac_pass;
        L.glabel = compose('group %d',1:n);
        L.glabel(L.pass == false) = strcat(L.glabel(L.pass == false),' (continuum)'); %didn't come back often enough
        G.jacReport = [G.jacReport; table(repmat(n,n,1),(1:n)',L.n_events',L.jac_mean',L.jac_frac_low',L.pass', ...
            'VariableNames',{'n_groups','group','n_events','jac_mean','frac_low','pass'})];

        %do they come back without one group of features?
        L.loo = zeros(nleft,n);
        for i = 1:nleft
            [~,lab] = max(grp_p(tau_loo{c}{i},c2g_loo{c}{i}(n,:)),[],2);
            L.loo(i,:) = max(jacc(accumarray([L.group lab],1,[n n])),[],2)';
        end
        L.leaveGroups = table(G.left_out,G.loo_npc,L.loo,'VariableNames',{'left_out','npc','jac'});

        %does each animal's own fit find the same groups?
        L.frac = zeros(nw,n); %fraction of the animal's events in each group
        L.ari = nan(1,nw); %own fit vs pooled
        L.ari_range = nan(2,nw); %5th and 95th percentile of the random samples
        L.ari_onegroup = false(1,nw); %ARI set to 1, because both fits have all events in one group
        L.n_rand_onegroup = nan(1,nw); %how many random samples got set to 1 like that
        L.gm_own = own_fits{c}; %the same fits at every level, comp2group_own says which group their components are in
        L.comp2group_own = cell(1,nw);
        for j = 1:nw
            mine = R.meta.animal == R.animals{j};
            L.frac(j,:) = mean(L.p_group(mine,:),1);
            if isempty(tau_own{c}{j}) == true
                continue %too few events
            end
            [~,lab] = max(grp_p(tau_own{c}{j},c2g_own{c}{j}(n,:)),[],2);
            C = accumarray([L.group(mine) lab],1,[n n]); % [pooled group x own group] events
            M = matchpairs(-C,1); % [pooled group, own group] the pairs that share the most events
            newnum = zeros(1,n);
            newnum(M(:,2)) = M(:,1); %own number to pooled number
            L.comp2group_own{j} = newnum(c2g_own{c}{j}(n,:));

            %everything in one group in both fits would be 0/0, that counts as the same groups (1)
            L.ari_onegroup(j) = nnz(C) == 1;
            L.ari(j) = 1;
            if L.ari_onegroup(j) == false
                L.ari(j) = ari(C);
            end

            %what ARI do you get with this many events from anywhere in the pool?
            ari_rand = ones(1,n_ari);
            L.n_rand_onegroup(j) = 0;
            for i = 1:n_ari
                [~,lab] = max(grp_p(tau_rand{c}{j,i},c2g_rand{c}{j,i}(n,:)),[],2);
                C = accumarray([L.group(rand_ev{c}{j,i}) lab],1,[n n]);
                if nnz(C) > 1
                    ari_rand(i) = ari(C);
                else
                    L.n_rand_onegroup(j) = L.n_rand_onegroup(j) + 1; %stays 1
                end
            end
            L.ari_range(:,j) = prctile(ari_rand,[5 95]);
        end

        %what is each group? mean z-score of every feature, weighted by the membership
        L.groupZ = (R.Z'*L.p_group)./sum(L.p_group,1); % [features x groups]
        [~,i] = max(same(:,n));
        L.pair = prs(i,:);

        %a struct array needs the same fields everywhere, so go field by field
        fn = fieldnames(L);
        for i = 1:numel(fn)
            level(n).(fn{i}) = L.(fn{i});
        end
    end
    G.level = level;

    %Ref: Baudry et al. 2010
    %elbow of the entropy plot: two straight lines, where do they meet best?
    %my implementation choices: the merged events get counted from their most likely group, and the two
    %lines are fitted separately (both use the breakpoint), so they don't have to touch
    x = zeros(1,nc); %events merged so far, 0 with all components apart
    for n = nc-1:-1:1
        x(n) = x(n+1) + G.n_merged(n+1);
    end
    if nc >= 4
        best = Inf;
        for n = 2:nc-1
            sides = {n:nc,1:n}; %before and after the breakpoint
            lns = zeros(2,2); % [side x (slope, intercept)]
            sq_err = 0;
            for i = 1:2
                X = [x(sides{i})' ones(numel(sides{i}),1)];
                y = G.entropy(sides{i})';
                lns(i,:) = (pinv(X)*y)'; %least squares, pinv doesn't mind two points with the same x
                sq_err = sq_err + sum((y - X*lns(i,:)').^2);
            end
            if sq_err < best
                best = sq_err;
                G.n_elbow = n;
                G.elbow_line = lns;
            end
        end
    end

    %provisional pick: from the elbow down, the first number of groups that all pass. None = 1 = a continuum
    start = G.n_elbow;
    if isnan(start) == true
        start = nc; %too few components for an elbow
    end
    for n = start:-1:2
        if all(G.level(n).pass) == true
            G.n_primary = n;
            break
        end
    end
    G.n_use = G.n_primary;
    gmmAll{c} = G;
end


%% Data Extraction: Save the Gaussian mixture, and take the number of groups to use
for i = 1:numel(wids)
    warning('on',wids{i}) %no more fits after this
end

%save the new fits before anything else, so an n_use that's too high can't cost you the fits
if savecheck == 1 && load_saved == 0
    for c = 1:narea
        G = gmmAll{c};
        save([gmm_dir '\PCATest-' G.area '-allAnimals-GMM'],'-struct','G');
    end
end

%copy the level you want into the names that the figures and other scripts use
lvl_names = {'p_group','group','p_max','pass','glabel','groupZ','pair','frac','ari','ari_range','ari_onegroup','n_rand_onegroup','leaveGroups','gm_own','comp2group','comp2group_own'};
for c = 1:narea
    G = gmmAll{c};
    G.n_use = G.n_primary;
    if isempty(n_use) == false
        G.n_use = n_use;
    end
    if G.n_use > G.n_comp
        error(['n_use = ' num2str(G.n_use) ', but ' G.area ' only has ' num2str(G.n_comp) ' components to merge. The fits are fine: lower n_use and set load_saved = 1 (needs savecheck = 1 in this run)'])
    end
    G = rmfield(G,intersect(lvl_names,fieldnames(G))); %the level of last time
    G.K = G.n_use; %number of groups, 1 = no grouping
    if G.K > 1
        for i = 1:numel(lvl_names)
            G.(lvl_names{i}) = G.level(G.K).(lvl_names{i});
        end
    end
    gmmAll{c} = G;
    if savecheck == 1
        save([gmm_dir '\PCATest-' G.area '-allAnimals-GMM'],'-struct','G');
        disp('saved')
    end
end


%% Data Visualization: Gaussian mixture, pooled density and number of groups
clust_cols = [37 125 224; 244 114 48; 0 184 148; 242 166 0; 238 127 172; 0 138 23; 106 76 226; 236 70 71]/255; %one per group
ncol = max(cellfun(@(g) g.n_comp,gmmAll));
if ncol > size(clust_cols,1)
    clust_cols = lines(ncol);
end
greys = interp1([0 1],[1 1 1; 0.1 0.1 0.1],linspace(0,1,256)); %white = no events
for c = 1:narea
    R = gmmPCA{c};
    G = gmmAll{c};
    S = R.scores(:,1:G.npc);
    npc = G.npc;
    figbase = [gmm_dir '\PCATest-' G.area '-allAnimals-GMM'];

    %histograms on the diagonal, density of every pair below it. No model in here
    figure()
    set(gcf,'Position',[40 40 1250 960]);
    tl = tiledlayout(npc,npc,'TileSpacing','compact','Padding','compact');
    for r = 1:npc
        for k = 1:r
            nexttile((r-1)*npc + k)
            xe = linspace(min(S(:,k)),max(S(:,k)),n_bins + 1);
            if r == k
                histogram(S(:,k),xe,'FaceColor',[0.5 0.5 0.5],'EdgeColor','none','FaceAlpha',1)
                ylabel('events')
            else
                ye = linspace(min(S(:,r)),max(S(:,r)),n_bins + 1);
                N = histcounts2(S(:,k),S(:,r),xe,ye);
                imagesc((xe(1:end-1) + xe(2:end))/2,(ye(1:end-1) + ye(2:end))/2,N')
                axis xy
                colormap(gca,greys)
                ylim(ye([1 end]))
                if k == 1
                    ylabel(sprintf('PC%d (%.0f%%)',r,R.explained(r)))
                end
            end
            xlim(xe([1 end]))
            if r == npc
                xlabel(sprintf('PC%d (%.0f%%)',k,R.explained(k)))
            end
            set(gca,'FontSize',10,'TickDir','out','Box','off')
        end
    end
    title(tl,['All animals together, ' G.area ': density of ' num2str(size(S,1)) ' events (darker = more, each panel its own scale)'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[figbase '-density.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end

    %how many groups? left: components, middle: entropy while they merge, right: does each group come back
    figure()
    set(gcf,'Position',[40 40 1800 600]);
    tl = tiledlayout(1,3,'TileSpacing','compact');
    nexttile
    ntry = numel(G.bic);
    hold on
    hb = plot(1:ntry,G.bic,'.-','Color',[0.2 0.2 0.2],'MarkerSize',18,'LineWidth',1.5);
    hi = plot(1:ntry,G.ICL,'.-','Color',[0.65 0.65 0.65],'MarkerSize',18,'LineWidth',1.5);
    xline(G.n_comp,'k--','LineWidth',1.5)
    hold off
    xlabel('number of Gaussian components')
    ylabel('lower = better')
    xticks(1:ntry)
    xlim([0.5 ntry + 0.5])
    legend([hb hi],{'BIC','ICL (only to look at)'},'Box','off','Location','southoutside','NumColumns',2)
    set(gca,'FontSize',13,'TickDir','out','Box','off')
    title(['BIC picks ' num2str(G.n_comp) ' components'])
    if G.n_comp > 1
        nc = G.n_comp;

        %entropy, one point per number of groups
        x = zeros(1,nc); %events merged so far
        for n = nc-1:-1:1
            x(n) = x(n+1) + G.n_merged(n+1);
        end
        nexttile
        hold on
        ttl = 'too few components for an elbow';
        if isnan(G.n_elbow) == false
            sides = {G.n_elbow:nc,1:G.n_elbow};
            for i = 1:2
                xs = x(sides{i}([1 end]));
                plot(xs,G.elbow_line(i,1)*xs + G.elbow_line(i,2),'-','Color',[0.65 0.65 0.65],'LineWidth',2)
            end
            plot(x(G.n_elbow),G.entropy(G.n_elbow),'o','Color',clust_cols(8,:),'MarkerSize',16,'LineWidth',2)
            ttl = ['elbow at ' num2str(G.n_elbow) ' groups (circle)'];
        end
        plot(x,G.entropy,'k.','MarkerSize',20)
        text(x,G.entropy + 0.04*max(G.entropy),string(1:nc),'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',12) %number of groups
        hold off
        xlim([-0.05 1.05]*max(x))
        ylim([min(0,min(ylim)) 1.15*max(G.entropy)])
        xlabel('events merged so far')
        ylabel('entropy (0 = every event is clear)')
        set(gca,'FontSize',13,'TickDir','out','Box','off')
        title({ttl,'numbers = groups left'})

        %does each group come back?
        nexttile
        hold on
        if G.n_use > 1
            fill(G.n_use + [-0.45 0.45 0.45 -0.45],[0 0 1 1],[0.9 0.9 0.9],'EdgeColor','none') %the one in the other figures
        end
        for n = 2:nc
            L = G.level(n);
            for k = 1:n
                fcol = 'w';
                if L.pass(k) == true
                    fcol = [0.2 0.2 0.2];
                end
                plot(n + (k - (n+1)/2)*0.1,L.jac_mean(k),'o','MarkerSize',8,'MarkerEdgeColor',[0.2 0.2 0.2],'MarkerFaceColor',fcol,'LineWidth',1.5) %next to each other, biggest group on the left
            end
            text(n,1.04,[num2str(sum(L.pass)) ' of ' num2str(n)],'HorizontalAlignment','center','FontSize',12)
        end
        yline(G.settings_gmm.jac_pass,'k--','LineWidth',1.5)
        ttl = 'no number of groups has all of them passing: continuum';
        if G.n_primary > 1
            plot(G.n_primary,1.12,'v','MarkerSize',10,'MarkerEdgeColor','none','MarkerFaceColor',clust_cols(8,:))
            ttl = ['provisional pick (triangle): ' num2str(G.n_primary) ' groups'];
        end
        hold off
        xlabel('number of groups')
        ylabel('mean Jaccard of each group')
        xticks(2:nc)
        xlim([1.5 nc + 0.5])
        ylim([0 1.15])
        yticks(0:0.25:1)
        set(gca,'FontSize',13,'TickDir','out','Box','off')
        title({ttl,['filled = passes (' num2str(G.settings_gmm.jac_pass) ' or more), grey = used (' num2str(G.n_use) ')']})
    end
    title(tl,['All animals together, ' G.area ': how many groups?'],'FontSize',14)
    if savecheck == 1
        fname = [figbase '-chooseK'];
        if G.K > 1
            fname = [fname '-' num2str(G.n_use) 'groups']; %the grey one, so another n_use doesn't overwrite it
        end
        exportgraphics(gcf,[fname '.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Gaussian mixture, do the groups come back without one group of features?
for c = 1:narea
    G = gmmAll{c};
    if G.K == 1
        continue %no groups
    end
    LG = G.leaveGroups;
    nleft = height(LG);
    figure()
    set(gcf,'Position',[40 40 520 + 130*G.K 600]);
    imagesc(LG.jac)
    colormap(gca,interp1([0 0.5 1],[1 1 1; 0.42 0.67 0.945; 0.055 0.24 0.494],linspace(0,1,256)))
    clim([0 1])
    for k = 1:G.K
        for i = 1:nleft
            tcol = 'k';
            if LG.jac(i,k) >= 0.6
                tcol = 'w'; %on the dark cells
            end
            text(k,i,sprintf('%.2f',LG.jac(i,k)),'HorizontalAlignment','center','FontSize',12,'Color',tcol)
        end
    end
    xticks(1:G.K)
    xticklabels(G.glabel)
    xtickangle(30)
    yticks(1:nleft)
    yticklabels(LG.left_out + " (" + LG.npc + " PCs)")
    ylabel('features left out (PCs kept without them)')
    set(gca,'TickLabelInterpreter','none','FontSize',13,'TickLength',[0 0])
    cb = colorbar;
    cb.Label.String = 'best Jaccard with the new groups';
    title({['All animals together, ' G.area ', ' num2str(G.K) ' groups'],['do the groups come back? (' num2str(G.npc) ' PCs with all features)']},'FontSize',13)
    if savecheck == 1
        exportgraphics(gcf,[gmm_dir '\PCATest-' G.area '-allAnimals-GMM-leavegroup-' num2str(G.n_use) 'groups.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Gaussian mixture, each animal
for c = 1:narea
    R = gmmPCA{c};
    G = gmmAll{c};
    if G.K == 1
        continue %no groups
    end
    nw = numel(G.animals);
    pr = G.pair;
    xe = linspace(min(R.scores(:,pr(1))),max(R.scores(:,pr(1))),n_bins + 1); %same bins for everyone
    ye = linspace(min(R.scores(:,pr(2))),max(R.scores(:,pr(2))),n_bins + 1);
    [~,byage] = sort(G.age);

    %density as % of the animal's events, so animals with more events don't look darker
    N = zeros(n_bins,n_bins,nw);
    for j = 1:nw
        mine = R.meta.animal == G.animals{j};
        N(:,:,j) = 100*histcounts2(R.scores(mine,pr(1)),R.scores(mine,pr(2)),xe,ye)/sum(mine);
    end

    figure()
    set(gcf,'Position',[20 40 1500 900]);
    tl = tiledlayout('flow','TileSpacing','compact','Padding','compact');
    th = linspace(0,2*pi,200)';
    for j = byage
        nexttile
        imagesc((xe(1:end-1) + xe(2:end))/2,(ye(1:end-1) + ye(2:end))/2,N(:,:,j)')
        axis xy
        colormap(gca,greys)
        clim([0 max(N(:))])
        hold on

        %outline = 2 SD of each Gaussian in these two components. A group can have several, all in its color
        for way = 1:2
            gm = G.gm;
            c2g = G.comp2group;
            lsty = '-';
            if way == 2
                gm = G.gm_own{j};
                c2g = G.comp2group_own{j};
                lsty = '--';
            end
            for k = 1:numel(c2g) %none if the animal had too few events for its own fit
                [V,D] = eig(gm.Sigma(pr,pr,k));
                oval = 2*[cos(th) sin(th)]*sqrt(D)*V' + gm.mu(k,pr); % [points x 2]
                plot(oval(:,1),oval(:,2),lsty,'Color',clust_cols(c2g(k),:),'LineWidth',2)
            end
        end
        hl = gobjects(1,G.K + 2); %empty lines for the legend
        for k = 1:G.K
            hl(k) = plot(NaN,NaN,'-','Color',clust_cols(k,:),'LineWidth',2);
        end
        hl(G.K + 1) = plot(NaN,NaN,'k-','LineWidth',2);
        hl(G.K + 2) = plot(NaN,NaN,'k--','LineWidth',2);
        hold off
        xlim(xe([1 end]))
        ylim(ye([1 end]))
        set(gca,'FontSize',12,'TickDir','out','Box','off')
        title([G.animals{j} ', ' num2str(G.n_events(j)) ' events'],'Interpreter','none')
    end
    lg = legend(hl,[G.glabel {'pooled model','own fit'}],'NumColumns',min(G.K + 2,5),'Box','off');
    lg.Layout.Tile = 'south';
    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = '% of the animal''s events per bin';
    xlabel(tl,sprintf('PC%d (%.0f%%)',pr(1),R.explained(pr(1))),'FontSize',13)
    ylabel(tl,sprintf('PC%d (%.0f%%)',pr(2),R.explained(pr(2))),'FontSize',13)
    title(tl,[G.area ', ' num2str(G.K) ' groups: outline of each Gaussian at 2 SD, by age'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[gmm_dir '\PCATest-' G.area '-allAnimals-GMM-animals-' num2str(G.n_use) 'groups.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Gaussian mixture, group membership and what each group is
for c = 1:narea
    R = gmmPCA{c};
    G = gmmAll{c};
    if G.K == 1
        continue %no groups
    end
    figbase = [gmm_dir '\PCATest-' G.area '-allAnimals-GMM'];
    nev = numel(G.group);
    prs = nchoosek(1:G.npc,2);

    %color of each event, grey if it's not clear which group it belongs to
    ecol = clust_cols(G.group,:); % [events x 3]
    unclear = G.p_max < post_min;
    ecol(unclear,:) = repmat([0.7 0.7 0.7],sum(unclear),1);
    rng(rng_seed)
    mix = randperm(nev); %random plotting order, so one group doesn't cover the rest

    figure()
    set(gcf,'Position',[20 40 1880 960]);
    tl = tiledlayout('flow','TileSpacing','compact','Padding','compact');
    for i = 1:size(prs,1)
        nexttile
        scatter(R.scores(mix,prs(i,1)),R.scores(mix,prs(i,2)),6,ecol(mix,:),'filled')
        axis tight
        xlabel(sprintf('PC%d (%.0f%%)',prs(i,1),R.explained(prs(i,1))))
        ylabel(sprintf('PC%d (%.0f%%)',prs(i,2),R.explained(prs(i,2))))
        set(gca,'FontSize',10,'TickDir','out','Box','off')
    end
    hold on
    hl = gobjects(1,G.K + 1); %empty points for the legend
    for k = 1:G.K
        hl(k) = plot(NaN,NaN,'.','Color',clust_cols(k,:),'MarkerSize',20);
    end
    hl(G.K + 1) = plot(NaN,NaN,'.','Color',[0.7 0.7 0.7],'MarkerSize',20);
    hold off
    lg = legend(hl,[G.glabel {['unclear (under ' num2str(post_min) ')']}],'NumColumns',G.K + 1,'Box','off','FontSize',12);
    lg.Layout.Tile = 'south';

    %how sure is the model?
    nexttile
    histogram(G.p_max,linspace(1/G.K,1,31),'FaceColor',[0.5 0.5 0.5],'EdgeColor','none','FaceAlpha',1)
    xline(post_min,'k:','LineWidth',1.5)
    xlim([1/G.K 1])
    xlabel('probability of the most likely group')
    ylabel('events')
    set(gca,'FontSize',10,'TickDir','out','Box','off')
    title(sprintf('%.0f%% of the events are clear',100*mean(unclear == false)))
    title(tl,['All animals together, ' G.area ': most likely group of ' num2str(nev) ' events'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[figbase '-membership-' num2str(G.n_use) 'groups.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end

    %what is each group? mean of every feature
    nf = numel(G.feats);
    zlim_max = max(abs(G.groupZ(:)));
    figure()
    set(gcf,'Position',[40 40 420 + 130*G.K 800]);
    imagesc(G.groupZ)
    colormap(gca,interp1([-1 0 1],[0.055 0.24 0.494; 1 1 1; 0.76 0.12 0.14],linspace(-1,1,256))) %blue = below average, red = above
    clim([-1 1]*zlim_max)
    for k = 1:G.K
        for f = 1:nf
            tcol = 'k';
            if abs(G.groupZ(f,k)) >= 0.6*zlim_max
                tcol = 'w'; %on the dark cells
            end
            text(k,f,sprintf('%.2f',G.groupZ(f,k)),'HorizontalAlignment','center','FontSize',10,'Color',tcol)
        end
    end
    for f = 2:nf
        if R.fgroup(f) ~= R.fgroup(f-1)
            yline(f - 0.5,'k','LineWidth',1.5,'Alpha',1) %between feature groups
        end
    end
    xticks(1:G.K)
    xticklabels(string(G.glabel) + compose(", %.0f%%",100*mean(G.p_group,1)))
    yticks(1:nf)
    yticklabels(G.feats)
    set(gca,'TickLabelInterpreter','none','FontSize',11,'TickLength',[0 0])
    cb = colorbar;
    cb.Label.String = 'mean z-score (0 = average event)';
    title({['All animals together, ' G.area],'what is each group?'},'FontSize',13)
    if savecheck == 1
        exportgraphics(gcf,[figbase '-features-' num2str(G.n_use) 'groups.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Data Visualization: Gaussian mixture, checks per animal
for c = 1:narea
    G = gmmAll{c};
    if G.K == 1
        continue %nothing to check
    end
    nw = numel(G.animals);
    [~,byage] = sort(G.age); %youngest on top
    names = cell(1,nw);
    for j = 1:nw
        names{j} = [G.animals{byage(j)} ' (' num2str(G.n_events(byage(j))) ')'];
    end
    figure()
    set(gcf,'Position',[40 40 1600 250 + 60*nw]);
    tl = tiledlayout(1,3,'TileSpacing','compact');

    %own fit vs pooled
    nexttile
    hold on
    for j = 1:nw
        if isnan(G.ari(byage(j))) == true
            text(0.02,j,'n/a','FontSize',12) %too few events for its own fit
            continue
        end
        rg = G.ari_range(:,byage(j));
        fill(rg([1 2 2 1]),j + [-0.3 -0.3 0.3 0.3],[0.8 0.8 0.8],'EdgeColor','none')
        mcol = 'k';
        if G.ari_onegroup(byage(j)) == true
            mcol = 'w'; %hollow = set to 1
        end
        plot(G.ari(byage(j)),j,'o','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor',mcol,'LineWidth',1.5)
    end

    %empty ones for the legend, so it doesn't depend on which animals got plotted
    hl = gobjects(1,3);
    hl(1) = plot(NaN,NaN,'o','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor','k','LineWidth',1.5);
    hl(2) = plot(NaN,NaN,'o','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor','w','LineWidth',1.5);
    hl(3) = fill(NaN,NaN,[0.8 0.8 0.8],'EdgeColor','none');
    hold off
    xlim([min([0 G.ari G.ari_range(1,:)]) - 0.05 1])
    xlabel('ARI (1 = same groups, 0 = chance)')
    lg = legend(hl,{'animal','one group in both fits','random events, same number (5-95%)'},'Box','off','FontSize',10);
    lg.Location = 'southoutside';
    title('own fit vs pooled')

    %left out
    nexttile
    barh(G.ll_gain(byage),'FaceColor',[0.5 0.5 0.5],'EdgeColor','none')
    xline(0,'k')
    xlabel('left out: log-likelihood per event')
    title([num2str(G.n_comp) ' components minus one']) %same for every number of groups

    %composition
    nexttile
    b = barh(G.frac(byage,:),'stacked','EdgeColor','w');
    for k = 1:G.K
        b(k).FaceColor = clust_cols(k,:);
    end
    xlim([0 1])
    xlabel('fraction of the events')
    lg = legend(b,G.glabel,'NumColumns',min(G.K,3),'Box','off','FontSize',10);
    lg.Location = 'southoutside';
    title('composition')

    %same rows in all three
    for i = 1:3
        nexttile(i)
        set(gca,'YDir','reverse','FontSize',12,'TickDir','out','Box','off','TickLabelInterpreter','none')
        ylim([0.4 nw + 0.6])
        yticks(1:nw)
        yticklabels([])
        if i == 1
            yticklabels(names)
        end
    end
    title(tl,[G.area ', ' num2str(G.K) ' groups: animals by age (number of events)'],'FontSize',14)
    if savecheck == 1
        exportgraphics(gcf,[gmm_dir '\PCATest-' G.area '-allAnimals-GMM-checks-' num2str(G.n_use) 'groups.png'],'Resolution',200)
        if close_figs == 1
            close(gcf)
        end
    end
end


%% Post-run report: Gaussian mixture
gmmReport = cell(1,narea);
for c = 1:narea
    G = gmmAll{c};
    disp([G.area ', all animals together: ' num2str(G.n_comp) ' Gaussian components (lowest BIC), merged step by step'])
    if G.n_comp == G.settings_gmm.Kmax
        disp('  WARNING: that is the highest number of components you tried, BIC could go lower with a higher Kmax')
    end
    if G.n_comp == 1
        disp('  no grouping: one Gaussian fits best')
    end

    %one line per number of groups
    for n = G.n_comp:-1:2
        L = G.level(n);
        allpass = 'no';
        if all(L.pass) == true
            allpass = 'yes';
        end
        marks = '';
        if n == G.n_elbow
            marks = [marks ' <- n_elbow'];
        end
        if n == G.n_primary
            marks = [marks ' <- n_primary'];
        end
        if n == G.n_use
            marks = [marks ' <- n_use'];
        end
        disp(sprintf('  %d groups: entropy %.1f, lowest mean Jaccard %.2f, all pass: %s%s',n,G.entropy(n),min(L.jac_mean),allpass,marks))
    end
    if G.n_comp > 1 && G.n_primary == 1
        disp('  n_primary = 1: no number of groups (from the elbow down) has all of them passing, so a continuum')
    end
    if G.n_noconv > 0
        disp(['  ' num2str(G.n_noconv) ' fits did not converge'])
    end
    if G.K > 1
        disp(['  each animal, with ' num2str(G.K) ' groups: ' strjoin(G.glabel,', ')])
        below = double(G.ari' < G.ari_range(1,:)');
        below(isnan(G.ari)) = NaN; %not tested
        gmmReport{c} = table(string(G.animals(:)),G.age',G.n_events',G.ari',G.ari_onegroup',G.ari_range',G.n_rand_onegroup',below,G.ll_gain',G.ll_gain' > 0,G.frac, ...
            'VariableNames',{'animal','age','n_events','ari','ari_onegroup','ari_range','n_rand_onegroup','ari_below_range','ll_gain','leftout_pass','frac_group'});
        gmmReport{c} = sortrows(gmmReport{c},'age');
        disp(gmmReport{c})
        disp(['  left out: ' num2str(G.n_comp) ' components predict ' num2str(sum(G.ll_gain > 0)) ' of ' num2str(numel(G.animals)) ' animals better than one'])
        disp('  descriptive only: with this few animals, animal and age are hard to tell apart')
    end
end
