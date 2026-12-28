%% OscillationEvents_FeatureCheck.m
%
% Description: A look at the event features of several animals side by side, before
%   deciding which ones to keep for the clustering. Only loads what
%   OscillationEvents_Features saved, recalculates no feature and changes nothing.
%   For each probe on its own:
%     1. histograms: one figure per feature group, one panel per feature, one outline
%        per animal (fraction of that animal's events, same bins for every animal)
%     2. correlation matrix: Spearman between all features inside each animal
%        (pairwise complete), then the median over animals
%     3. spread matrix: max - min of each of those correlations over animals (does
%        the correlation hold in every animal?)
%     4. count tables: events per animal, missing and zero values per feature,
%        single shank and fallback events per animal
%
% Inputs:
%   animals (cell of strings) - animal IDs, e.g. {'20260921-p8'}. Age = the number after -p
%   save_directory (string) - same as OscillationEvents_Features
%   prbs (double, 1 x probes) - probe numbers, looked up in each animal's settings.probes
%   prb_names (cell of strings, 1 x probes) - area of each of prbs, for titles and file names
%   cond_include, cond_leave_out (cell of strings) - recordings to use, by words in
%     their condition name (case ignored). Empty = no filter
%   group_by_age (0/1) - color the animals by age, or each its own color
%   savecheck (0/1) - save the figures and tables
%   r_show, spread_show (double) - cells at or above this get their number written in
%   nbins (double) - about how many bins a histogram gets
%   ignore_settings (cell of strings) - settings that may differ between animals
%   feat_list (cell, features x 4) - column of eventFeatures, group (row of
%     group_names), axis label, and how it's binned ('log', 'lin', 'unit' = 0 to 1,
%     'hz' = whole Hz on a log axis, or a number = step between the possible values)
%   group_names (cell of strings), n_clust_groups (double) - the first n_clust_groups
%     groups are the clustered features. After those: the ones taken out of the
%     clustering but still tracked, then the alternatives to compare with
%   Loaded per animal from <save_directory>\OscillationEvents\<animal>\<animal>-EventFeatures.mat:
%     eventFeatures (cell, 1 x probes) - table per probe, one row per event. Columns
%       used: condition (string), onset_ms (ms, NaN = no z_thr crossing),
%       single_shank, fallback_within100, fallback_between (logical) and every feat_list
%       column (double, events x 1)
%     settings (struct) - every field but ignore_settings gets compared between
%       animals (.detect field by field). .probes finds the probe, .spec_range (Hz)
%       sets the peak_hz bins
%
% Outputs:
%   featX (cell, probes x animals) - [events x features] values, columns like
%     feat_list, NaN = missing (velocity_r2 of -1 counts as missing)
%   featCorr (cell, 1 x probes) - [features x features x animals] Spearman r, NaN =
%     can't be computed (a feature with only one value, or no events)
%   corrMed, corrSpread (cell, 1 x probes) - [features x features] median and max - min
%     over animals. The spread is NaN with fewer than 2 animals
%   corrN (cell, 1 x probes) - [features x features] how many animals have that r
%   animalReport (table, one row per probe x animal) - probe, area, animal, age,
%     n_in_file, n_left_out (condition), n_no_crossing (dropped), n_events (used),
%     n_single_shank, n_fallback_within, n_fallback_between (of the used events),
%     conditions (used), file_date (when the feature file was saved)
%   countReport (table, one row per probe x feature x animal, animal "all" = summed) -
%     probe, area, feature, group, clustered (logical), animal, n_events, n_missing, n_zero
%   settingDiff (table) - settings that differ from the first animal's (has to be empty)
%   Saved (savecheck = 1) in <save_directory>\OscillationEvents\FeatureCheck\, a new
%   run overwrites the old one:
%     FeatureCheck.mat (all of the above + settings_check), FeatureCheck-animals.csv,
%     FeatureCheck-counts.csv, FeatureCheck-<area>-hist-<group>.fig,
%     FeatureCheck-<area>-corr-median.fig, FeatureCheck-<area>-corr-spread.fig
%
% Dependencies: OscillationEvents_Features.m (run on every animal, same version and
%   settings), Statistics and Machine Learning Toolbox (corr, prctile).
%
% NOTE (choices made while coding + inferred data contracts):
%   - The settings check can't see changes to the Features code itself. Compare
%     file_date in animalReport with when you last changed it.
%   - frac_ch counts out of the channels active in all recordings of the Features run,
%     so left-out recordings (e.g. TTX) still count in its denominator.
%   - With 1 shank, shank_xc_r_med, curvature, recruit_speed_mm_ms and foot_shank_mm are
%     set to 0. Those shared zeros give correlations too, see n_single_shank.
%   - coll_peak_z and coll_med_z are on linear axes because Classification doesn't log
%     them either, and coll_med_z can be 0.
%   - Log axes can't show 0 or less (iei_ms can go under 0 if two events' crossings
%     overlap). The panel title counts them, they stay in the fractions.
%   - The bins of 'log' and 'lin' features run from the lowest 1st to the highest 99th
%     percentile of the animals, the outermost bins also hold everything beyond.
%   - Steps of 0.1 and 0.2 mm in feat_list = depth_pitch and shank_pitch of Features.


%% NEEDS INPUT FIRST: SET UP ANALYSIS INFO

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data?
animals = {'20260616-p7','20260820-p8','20260921-p8','20261011-p7'};

%Where are the OscillationEvents_Features results? (results of this script go there too)
save_directory = 'E:\Roy\Processed Silicon Probe Data';
res_dir = [save_directory '\OscillationEvents\FeatureCheck'];

%which probes, and what area is each one in? (each gets its own figures)
prbs = [1 2]; %probe numbers, like probes in OscillationEvents_Features
prb_names = {'V1','S1'};

%which recordings? any condition name containing one of these words (capitals don't matter)
cond_include = {}; %{} = all of them
cond_leave_out = {'TTX'}; %{} = leave nothing out

%color the animals by age?
group_by_age = 1;
    % 0 = no, every animal its own color
    % 1 = yes, young = orange, old = dark blue. Animals of the same age get different line styles

%save the figures and tables?
savecheck = 1;
    % 0 = no
    % 1 = yes

%%%Analysis details%%%
r_show = 0.7; %correlations this strong (+ or -) get their number written in the matrix
spread_show = 0.5; %same for the spread matrix
nbins = 30; %about how many bins per histogram

%these settings may differ between animals: file paths, which probes ran, and what only changes the MUA, the stim split, the labels or the xcReport
ignore_settings = {'files','probes','v1_prb','s1_prb','MUA','mua_band','MUAthresh','mua_base_ms','split_conds','ttx_tag','split_win_ms', ...
    'min_shanks_label','curv_lin_max','r2_lin_min','range_cuts','range_pcts','run_tag'};

%%%Features%%%
%column, group, axis label, bins ('log', 'lin', 'unit' = 0 to 1, 'hz' = whole Hz on a log axis, a number = step between the possible values)
group_names = {'Timing and shape','Spatial','Amplitude','Frequency','Travel and correlation','Coherence','Tracked (not clustered)','Alternatives (not clustered)'};
n_clust_groups = 6; %groups after this one aren't clustered
feat_list = { ...
    'dur_ms'              1  'duration (ms)'                          'log'
    't_crest'             1  'max / rms over time (1 = flat)'         'lin'
    'frac_ch'             2  'fraction of active channels'            'unit'
    'spatial_crest'       2  'max / rms over channels (1 = even)'     'lin'
    'init_ch_depth_mm'    2  'depth of first channels (mm)'           0.1
    'coll_peak_z'         3  'peak of the mean envelope (z)'          'lin'
    'coll_med_z'          3  'median of the mean envelope (z)'        'lin'
    'peak_hz'             4  'peak frequency (Hz, mains left out)'    'hz'
    'bandpow_4_8'         4  '4-8 Hz, log10(event / quiet)'           'lin'
    'bandpow_55_80'       4  '55-80 Hz, log10(event / quiet)'         'lin'
    'bandpow_8_20'        4  '8-20 Hz, log10(event / quiet)'          'lin'
    'bandpow_25_45'       4  '25-45 Hz, log10(event / quiet)'         'lin'
    'shank_xc_r_med'      5  'median r between shanks'                'lin'
    'coh_within100_8_20'  6  'same shank, 8-20 Hz coherence'          'unit'
    'coh_between_8_20'    6  'next shank, 8-20 Hz coherence'          'unit'
    'coh_within100_25_45' 6  'same shank, 25-45 Hz coherence'         'unit'
    'coh_between_25_45'   6  'next shank, 25-45 Hz coherence'         'unit'
    %taken out of the clustering on 2026-12-24, still tracked
    'iei_ms'              7  'time since previous event (ms)'         'log' %out since 2026-12-24, goes with nothing else and made up a component by itself
    'other_overlap'       7  'fraction covered by other probe'        'unit' %out since 2026-12-28, about the other probe and not the event itself
    't_centroid'          7  'centroid (0 = onset, 1 = offset)'       'unit'
    'n_shanks'            7  'shanks'                                 1
    'foot_depth_mm'       7  'depth footprint (mm)'                   0.1
    'n_init_shanks'       7  'shanks starting together'               1
    'bandpow_8_13'        7  '8-13 Hz, log10(event / quiet)'          'lin'
    'bandpow_13_30'       7  '13-30 Hz, log10(event / quiet)'         'lin'
    'bandpow_30_45'       7  '30-45 Hz, log10(event / quiet)'         'lin'
    'recruit_speed_mm_ms' 7  'speed (mm/ms, + = to higher shanks)'    'lin'
    'curvature'           7  'curvature (+ = middle shanks first)'    'lin'
    %never clustered in this version, only there to compare with
    'rise_ms'             8  'rise, 10-90% (ms)'                      'log'
    'decay_ms'            8  'decay, 90-10% (ms)'                     'log'
    'rms_sum'             8  'RMS summed over channels (SD)'          'log'
    'peak_z'              8  'biggest peak to trough (SD)'            'log'
    'hm_width_oct'        8  'width of the spectral peak (octaves)'   'lin'
    'foot_shank_mm'       8  'shank footprint (mm)'                   0.2
    'shank_centroid_mm'   8  'centroid along the shanks (mm)'         'lin'
    'depth_centroid_mm'   8  'centroid in depth (mm)'                 'lin'
    'velocity_r2'         8  'R^2 of the velocity fit'                'unit'
    };

%%%nothing else to fill in%%%


%% Data Extraction: Load every animal's event features
nanimal = numel(animals);
nprb = numel(prbs);
nf = size(feat_list,1);
feats = feat_list(:,1)';
fgroup = [feat_list{:,2}]; % [1 x features] group number
ngroup = numel(group_names);

%is everyone there?
feat_files = cell(1,nanimal);
for a = 1:nanimal
    feat_files{a} = [save_directory '\OscillationEvents\' animals{a} '\' animals{a} '-EventFeatures.mat'];
end
nofile = isfile(feat_files) == false;
if any(nofile) == true
    error(['No feature file for ' strjoin(animals(nofile),', ') '. Run OscillationEvents_Features on them first, or take them out of animals'])
end

ages = zeros(1,nanimal); %days
file_date = strings(1,nanimal);
evTabs = cell(nprb,nanimal); %{probe,animal} event table, [] = this probe wasn't analyzed
sets = cell(1,nanimal); %{animal} settings, with the detect ones as their own fields
needed = [feats {'condition','onset_ms','single_shank','fallback_within100','fallback_between'}];
oldfiles = {}; %animals whose tables miss columns
for a = 1:nanimal
    disp(['FeatureCheck: Loading ' animals{a}])
    L = load(feat_files{a},'eventFeatures','settings');
    tok = regexp(animals{a},'-p(\d+)','tokens','once');
    ages(a) = str2double(tok{1});
    fileinfo = dir(feat_files{a});
    file_date(a) = string(fileinfo.date);

    %take each probe by its number, not by its place in the list
    for p = 1:nprb
        ip = find(L.settings.probes == prbs(p));
        if isempty(ip) == false
            evTabs{p,a} = L.eventFeatures{ip};
            nocol = setdiff(needed,evTabs{p,a}.Properties.VariableNames);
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
settingDiff = table(strings(0,1),strings(0,1),'VariableNames',{'animal','setting'});
for a = 2:nanimal
    names = setdiff(union(fieldnames(sets{1}),fieldnames(sets{a})),ignore_settings);
    for i = 1:numel(names)
        if isfield(sets{1},names{i}) == false || isfield(sets{a},names{i}) == false || isequal(sets{1}.(names{i}),sets{a}.(names{i})) == false
            settingDiff(end+1,:) = {string(animals{a}),string(names{i})}; %#ok<SAGROW>
        end
    end
end
if isempty(settingDiff) == false
    disp(settingDiff)
    error(['The settings above are not the same as in ' animals{1} ', so these animals can''t be compared (look in sets). Run OscillationEvents_Features on them again with the same settings'])
end


%% Data PreProcessing: Pick the events and count what's missing
featX = cell(nprb,nanimal);
n_used = zeros(nprb,nanimal);
animalReport = table();
countReport = table();
for p = 1:nprb
    n_miss = zeros(nf,nanimal);
    n_zero = zeros(nf,nanimal);
    for a = 1:nanimal
        T = evTabs{p,a};
        featX{p,a} = zeros(0,nf);
        flags = zeros(1,3);
        conds = "probe not analyzed";
        n_in = 0;
        n_out = 0;
        n_nocross = 0;
        if isempty(T) == false
            %only the recordings you asked for
            keep = true(height(T),1);
            if isempty(cond_include) == false
                keep = contains(T.condition,cond_include,'IgnoreCase',true);
            end
            if isempty(cond_leave_out) == false
                keep(contains(T.condition,cond_leave_out,'IgnoreCase',true)) = false;
            end

            %events where no channel crossed z_thr have no features, leave them out like Classification does
            nocross = isnan(T.onset_ms);
            n_in = height(T);
            n_out = sum(keep == false);
            n_nocross = sum(keep & nocross);
            T = T(keep & nocross == false,:);
            conds = strjoin(unique(T.condition),", ");
            flags = [sum(T.single_shank) sum(T.fallback_within100) sum(T.fallback_between)];

            featX{p,a} = zeros(height(T),nf); % [events x features]
            for f = 1:nf
                featX{p,a}(:,f) = T.(feats{f});
            end
            r2 = featX{p,a}(:,strcmp(feats,'velocity_r2'));
            r2(r2 == -1) = NaN; %-1 = there was no fit
            featX{p,a}(:,strcmp(feats,'velocity_r2')) = r2;
        elseif istable(T) == true
            conds = ""; %analyzed, just no events
        end
        n_used(p,a) = size(featX{p,a},1);
        n_miss(:,a) = sum(isnan(featX{p,a}),1)';
        n_zero(:,a) = sum(featX{p,a} == 0,1)';

        animalReport = [animalReport; table(prbs(p),string(prb_names{p}),string(animals{a}),ages(a),n_in,n_out,n_nocross,n_used(p,a), ...
            flags(1),flags(2),flags(3),conds,file_date(a),'VariableNames',{'probe','area','animal','age','n_in_file','n_left_out','n_no_crossing', ...
            'n_events','n_single_shank','n_fallback_within','n_fallback_between','conditions','file_date'})]; %#ok<AGROW>
    end

    %one block of rows for all animals together, then one per animal
    for a = 0:nanimal
        if a == 0
            who_is_it = "all";
            cols = 1:nanimal;
        else
            who_is_it = string(animals{a});
            cols = a;
        end
        countReport = [countReport; table(prbs(p)*ones(nf,1),repmat(string(prb_names{p}),nf,1),string(feats'),string(group_names(fgroup)'), ...
            fgroup' <= n_clust_groups,repmat(who_is_it,nf,1),sum(n_used(p,cols))*ones(nf,1),sum(n_miss(:,cols),2),sum(n_zero(:,cols),2), ...
            'VariableNames',{'probe','area','feature','group','clustered','animal','n_events','n_missing','n_zero'})]; %#ok<AGROW>
    end
end


%% Data Analysis: Correlations inside each animal, then over animals
featCorr = cell(1,nprb);
corrMed = cell(1,nprb);
corrSpread = cell(1,nprb);
corrN = cell(1,nprb);
for p = 1:nprb
    featCorr{p} = nan(nf,nf,nanimal); % [features x features x animals]
    for a = find(n_used(p,:) >= 2) %no correlation from a single event
        featCorr{p}(:,:,a) = corr(featX{p,a},'Type','Spearman','Rows','pairwise');
    end
    corrN{p} = sum(isnan(featCorr{p}) == false,3);
    corrMed{p} = median(featCorr{p},3,'omitnan');
    corrSpread{p} = max(featCorr{p},[],3) - min(featCorr{p},[],3); %max and min skip NaN
    corrSpread{p}(corrN{p} < 2) = NaN; %one animal has no spread
end

%results folder
if savecheck == 1 && isfolder(res_dir) == false
    mkdir(res_dir)
end


%% Data Visualization: Histograms, one figure per feature group
%every animal keeps its color and line style in all figures
animcol = zeros(nanimal,3);
animline = cell(1,nanimal);
styles = {'-','--',':','-.'};
if group_by_age == 1
    agelist = unique(ages); %young to old
    agecol = interp1([0 0.5 1],[0.957 0.447 0.188; 0.72 0.25 0.55; 0.055 0.24 0.494],linspace(0,1,max(numel(agelist),2))); %orange, purple, dark blue
    for a = 1:nanimal
        animcol(a,:) = agecol(agelist == ages(a),:);
        animline{a} = styles{mod(sum(ages(1:a) == ages(a)) - 1,4) + 1}; %first animal of an age solid, second dashed, ...
    end
else
    hues = [37 125 224; 244 114 48; 0 184 148; 242 166 0; 238 127 172; 0 138 23; 106 76 226; 236 70 71]/255;
    for a = 1:nanimal
        animcol(a,:) = hues(mod(a-1,8) + 1,:);
        animline{a} = styles{mod(floor((a-1)/8),4) + 1}; %after 8 animals the colors repeat with another line style
    end
end

for p = 1:nprb
    used = find(n_used(p,:) > 0); %animals without events are listed in the report
    if isempty(used) == true
        continue
    end
    Xall = vertcat(featX{p,used});
    for g = 1:ngroup
        gf = find(fgroup == g);
        nr = 1 + (numel(gf) > 3) + (numel(gf) > 8);
        nc = max(ceil(numel(gf)/nr),2); %2 columns wide at least, so the title and legend fit
        figure()
        set(gcf,'Position',[40 60 min(460*nc,1850) min(330*nr + 170,960)]);
        tl = tiledlayout(nr,nc,'TileSpacing','compact');
        if isscalar(gf) == true
            tl.GridSize = [1 1];
        end
        for f = gf
            how = feat_list{f,4};
            islog = strcmp(how,'log') || strcmp(how,'hz');
            nexttile
            hold on

            %same bins for every animal
            xf = Xall(:,f);
            xf = xf(isnan(xf) == false);
            if islog == true
                xf = xf(xf > 0);
            end
            if isempty(xf) == true
                title({feats{f},'no values'},'Interpreter','none')
                axis off
                continue
            end
            if isnumeric(how) == true
                edges = ((round(min(xf)/how):round(max(xf)/how) + 1) - 0.5)*how; %one bar per possible value
            elseif strcmp(how,'unit') == true
                edges = 0:0.05:1;
            elseif strcmp(how,'hz') == true
                %peak_hz only comes in whole Hz, so the edges sit on the half Hz (otherwise some bins could never fill)
                sr = sets{1}.spec_range;
                edges = [unique(round(logspace(log10(sr(1)),log10(sr(2)),nbins))) - 0.5, sr(2) + 0.5];
            else
                %lowest 1st to highest 99th percentile of the animals, so a few extreme events don't squash the rest
                lims = nan(numel(used),2);
                for i = 1:numel(used)
                    x = featX{p,used(i)}(:,f);
                    if islog == true
                        x = x(x > 0);
                    end
                    lims(i,:) = prctile(x,[1 99]);
                end
                lo = min(lims(:,1));
                hi = max(lims(:,2));
                if islog == true
                    if lo == hi %every value the same
                        lo = lo/2;
                        hi = hi*2;
                    end
                    edges = logspace(log10(lo),log10(hi),nbins + 1);
                else
                    if lo == hi
                        lo = lo - 0.5;
                        hi = hi + 0.5;
                    end
                    w = (hi - lo)/nbins;
                    edges = ((floor(lo/w + 0.5):ceil(hi/w - 0.5) + 1) - 0.5)*w; %0 is always the middle of a bin, so the events set to 0 sit in one bar
                end
            end

            %each animal's outline
            n_off = 0; %0 or less on a log axis
            novals = {}; %animals where this feature is all NaN, they have no line
            for a = used
                x = featX{p,a}(:,f);
                x = x(isnan(x) == false);
                n_val = numel(x);
                if n_val == 0
                    novals{end+1} = animals{a}; %#ok<SAGROW>
                    continue
                end
                if islog == true
                    n_off = n_off + sum(x <= 0);
                    x = x(x > 0);
                end
                x = min(max(x,edges(1)),edges(end)); %outermost bins take everything beyond
                frac = histcounts(x,edges)/n_val; %fraction of this animal's events that have a value
                histogram('BinEdges',edges,'BinCounts',frac,'DisplayStyle','stairs','EdgeColor',animcol(a,:),'LineStyle',animline{a},'LineWidth',1.8)
            end
            hold off

            %plain numbers on the axes
            xlim([edges(1) edges(end)])
            if islog == true
                set(gca,'XScale','log')
                if strcmp(how,'hz') == true
                    tk = [1 2 4 8 15 30 60];
                else
                    tk = [1;2;5]*10.^(-3:7);
                    if sum(tk(:) >= edges(1) & tk(:) <= edges(end)) > 6
                        tk = [1;3]*10.^(-3:7);
                    end
                    if sum(tk(:) >= edges(1) & tk(:) <= edges(end)) > 6
                        tk = 10.^(-3:7);
                    end
                end
                tk = tk(tk >= edges(1) & tk <= edges(end));
                xticks(tk(:)')
                xticklabels(compose('%g',tk(:)'))
                if any(tk(:) >= 1e5) == true
                    xticklabels(compose('%.0f',tk(:)')) %no 1e+06
                end
                set(gca,'XMinorTick','off')
            else
                ax = gca;
                ax.XAxis.Exponent = 0;
            end
            set(gca,'FontSize',11,'TickDir','out')
            xlabel(feat_list{f,3})
            ttl = feats(f);
            if n_off > 0
                ttl{end+1} = [num2str(n_off) ' events at 0 or less not shown']; %#ok<SAGROW>
            end
            if isempty(novals) == false
                ttl{end+1} = ['no values: ' strjoin(novals,', ')]; %#ok<SAGROW>
            end
            title(ttl,'Interpreter','none','FontSize',12)
        end
        ylabel(tl,'fraction of the animal''s events','FontSize',13)

        %legend from empty lines, so an animal without values in the last panel is in it too
        hold on
        hl = gobjects(1,numel(used));
        leg = cell(1,numel(used));
        for i = 1:numel(used)
            hl(i) = plot(NaN,NaN,'Color',animcol(used(i),:),'LineStyle',animline{used(i)},'LineWidth',1.8);
            leg{i} = [animals{used(i)} ' (' num2str(n_used(p,used(i))) ' events)'];
        end
        hold off
        lg = legend(hl,leg,'NumColumns',min(numel(used),max(2*nc - 1,2)),'Interpreter','none','FontSize',11,'Box','off');
        lg.Layout.Tile = 'south';
        title(tl,{[prb_names{p} ': ' group_names{g}],'outermost bins also hold everything beyond them'},'FontSize',14)

        if savecheck == 1
            fname = ['FeatureCheck-' prb_names{p} '-hist-' strrep(group_names{g},' ','_')];
            savefig(gcf,[res_dir '\' fname],'compact')
        end
    end
end


%% Data Visualization: Correlation matrix and its spread over animals
%grey = can't be computed. Thin black lines between groups, the thick one before the features that aren't clustered
bwr = interp1([-1 0 1],[0.055 0.24 0.494; 1 1 1; 0.76 0.12 0.14],linspace(-1,1,256)); %blue = negative, white = 0, red = positive
blues = interp1([0 0.5 1],[1 1 1; 0.42 0.67 0.945; 0.055 0.24 0.494],linspace(0,1,256));
for p = 1:nprb
    for fig = 1:2
        n_an = sum(n_used(p,:) >= 2);
        if n_an < fig
            continue %nothing to correlate, or only one animal and so no spread
        end
        if fig == 1
            M = corrMed{p};
            show = r_show;
            cmap = bwr;
            lims = [-1 1];
            cblabel = 'Spearman r, median over animals';
            ttl = {[prb_names{p} ': feature correlations, median of ' num2str(n_an) ' animals'],['numbers = |r| of ' num2str(r_show) ' or more, grey = can''t be computed']};
            fname = ['FeatureCheck-' prb_names{p} '-corr-median'];
        else
            M = corrSpread{p};
            show = spread_show;
            cmap = blues;
            lims = [0 1];
            cblabel = 'max - min of r over animals (over 1 = darkest)';
            ttl = {[prb_names{p} ': how much do the correlations differ between ' num2str(n_an) ' animals?'],['numbers = spread of ' num2str(spread_show) ' or more, grey = fewer than 2 animals have that correlation']};
            fname = ['FeatureCheck-' prb_names{p} '-corr-spread'];
        end

        figure()
        set(gcf,'Position',[40 40 1250 960]);
        axes('Position',[0.15 0.17 0.58 0.74]);
        h = imagesc(M);
        set(h,'AlphaData',isnan(M) == false)
        set(gca,'Color',[0.6 0.6 0.6])
        colormap(gca,cmap)
        clim(lims)
        hold on
        for i = 1:nf
            for j = 1:nf
                if i ~= j && abs(M(i,j)) >= show %NaN is never bigger
                    tcol = 'k';
                    if abs(M(i,j)) >= 0.6*lims(2)
                        tcol = 'w'; %on the dark cells
                    end
                    text(j,i,sprintf('%.1f',M(i,j)),'HorizontalAlignment','center','FontSize',7,'Color',tcol)
                end
            end
        end

        %group borders and names
        for g = 1:ngroup
            gf = find(fgroup == g);
            if g > 1
                lw = 1;
                if g == n_clust_groups + 1
                    lw = 3;
                end
                xline(gf(1) - 0.5,'k','LineWidth',lw,'Alpha',1)
                yline(gf(1) - 0.5,'k','LineWidth',lw,'Alpha',1)
            end
            text(nf + 1,mean(gf),group_names{g},'FontSize',11,'FontWeight','bold')
        end
        hold off
        xticks(1:nf)
        yticks(1:nf)
        xticklabels(feats)
        yticklabels(feats)
        xtickangle(90)
        set(gca,'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0])
        cb = colorbar('Position',[0.92 0.17 0.015 0.74]);
        cb.Label.String = cblabel;
        cb.Label.FontSize = 11;
        title(ttl,'FontSize',13)

        if savecheck == 1
            savefig(gcf,[res_dir '\' fname],'compact')
        end
    end
end


%% Data Extraction: Save the tables
if savecheck == 1
    disp('FeatureCheck: Saving tables')
    settings_check = struct('animals',{animals},'prbs',prbs,'prb_names',{prb_names},'cond_include',{cond_include},'cond_leave_out',{cond_leave_out}, ...
        'feat_list',{feat_list},'group_names',{group_names},'n_clust_groups',n_clust_groups,'ignore_settings',{ignore_settings});
    save([res_dir '\FeatureCheck'],'featX','featCorr','corrMed','corrSpread','corrN','animalReport','countReport','settingDiff','settings_check');
    writetable(animalReport,[res_dir '\FeatureCheck-animals.csv']);
    writetable(countReport,[res_dir '\FeatureCheck-counts.csv']);
    disp('saved')
end


%% Post-run report
disp('---------- Feature check: events per animal ----------')
disp(animalReport)
disp('n_left_out = events of recordings you left out. n_no_crossing = events without a z_thr crossing, dropped. n_events = what everything here uses.')
disp('n_fallback_within / between = events without a participating channel pair, their coherence uses neighbors that don''t take part.')
disp('file_date = when the features were saved. The settings check can''t see code changes, so all of these should be newer than your last change to OscillationEvents_Features.')
skipped = animalReport(animalReport.n_events == 0,:);
for i = 1:height(skipped)
    disp(['SKIPPED: ' char(skipped.animal(i)) ' has no events to use on ' char(skipped.area(i))])
end
for p = 1:nprb
    if sum(n_used(p,:) >= 2) < 2
        disp([prb_names{p} ': fewer than 2 animals with events, so no spread matrix'])
    end
end
disp('---------- Missing and zero values per feature, all animals together ----------')
disp(countReport(countReport.animal == "all",{'area','feature','group','clustered','n_events','n_missing','n_zero'}))
bad = countReport(countReport.clustered & countReport.n_missing > 0 & countReport.animal ~= "all",{'area','feature','animal','n_events','n_missing'});
if isempty(bad) == false
    disp('WARNING: these clustered features have missing values. Classification would leave those events out of its PCA fit')
    disp(bad)
else
    disp('No clustered feature has a missing value')
end
