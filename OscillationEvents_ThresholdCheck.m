%% OscillationEvents_ThresholdCheck.m
%
% Description: Which event features change a lot when the threshold changes a little?
%   Compares runs of OscillationEvents_Features made with other thresholds against the
%   normal run of the same animal. Only loads what was saved, recalculates no feature.
%   For each probe and each comparison:
%     1. matches the events of the two runs
%     2. compares every feature over the matched events (same ranking? shifted? how much?)
%     3. scatter plots (normal run against the other run) and one bar chart of all rho's
%
%   The runs to make first, by hand, in OscillationEvents_Features (same animal, same
%   recordings picked in the same order, all other settings the same):
%     run_tag       detect.lo_mad  detect.pk_mad  z_thr                  tests
%     ''            3              4              detect.lo_mad (= 3)    normal run
%     '-detLow'     2.5            3.5            detect.lo_mad (= 2.5)  lower detection
%     '-detHigh'    3.5            4.5            detect.lo_mad (= 3.5)  higher detection
%     '-detHigh2'   4              5              detect.lo_mad (= 4)    even higher detection
%     '-zLow'       3              4              2.5                    measurement only
%     '-zHigh'      3              4              3.5                    measurement only
%   Set run_tag, detect and z_thr back afterwards.
%
% Inputs:
%   animal (string) - animal ID, e.g. '20260921-p8'
%   save_directory (string) - same as OscillationEvents_Features
%   prbs (double, 1 x probes) - probe numbers, looked up in each run's settings.probes
%   prb_names (cell of strings, 1 x probes) - area of each of prbs, for titles and file names
%   cond_include, cond_leave_out (cell of strings) - recordings to use, by words in
%     their condition name (case ignored). Empty = no filter
%   run_tags (cell of strings, 1 x comparisons) - runs to compare with the '' run
%   run_cols (double, comparisons x 3) - RGB color of each comparison in the bar chart
%   savecheck (0/1) - save the figures and tables
%   min_iou (double, 0-1) - overlap / union above this = clean match
%   same_tol (double) - values this close count as identical
%   ignore_settings (cell of strings) - settings that may differ between runs
%   thr_settings (cell of strings) - the settings that are supposed to differ
%   feat_list (cell, features x 4) - like in OscillationEvents_FeatureCheck: column,
%     group (1-7 = clustering, 8 = tracked only), axis label, bins (here only 'log' and
%     'hz' matter, they get log axes)
%   Loaded per run from <save_directory>\OscillationEvents\<animal>\<animal>-EventFeatures<run_tag>.mat:
%     eventFeatures (cell, 1 x probes) - table per probe, one row per event. Columns
%       used: file, event (oshkosh's number within the file), condition (string),
%       osh_start, osh_stop (ms in the recording, without the pad), onset_ms (ms, NaN = no
%       z_thr crossing), single_shank, fallback_within100, fallback_between (logical) and
%       every feat_list column (double, events x 1)
%     settings (struct) - .probes, .files, .z_thr, .detect (struct) and all the others
%
% Outputs:
%   matchPairs (cell, probes x comparisons) - table, one row per matched pair: row_cur,
%     row_other (rows of evTabs{probe,run}), iou (0-1), clean (logical), use (logical,
%     both events have an onset_ms)
%   featureTable (table, one row per probe x comparison x match set x feature) - probe,
%     area, comparison, matches ("all" / "clean"), feature, group, clustered (logical),
%     n_pairs (pairs with a value in both runs), n_one_missing (value in only one run),
%     iqr_current (feature units, over all used events of the normal run), rho (Spearman,
%     NaN = constant), shift (median of other - current, in IQRs), abs_change (median of
%     |other - current|, in IQRs), pct_same (% identical). IQR 0 = shift and abs_change NaN
%   matchTable (table, one row per probe x comparison) - probe, area, comparison,
%     matched_by ("event number" / "overlap"), n_current, n_other (events after the
%     condition filter), n_matched, n_clean, n_current_unmatched, n_other_unmatched,
%     n_splits (current events overlapping 2 or more of the other run), n_merges (the
%     reverse), n_no_onset (matched pairs left out of the features, onset_ms is NaN in
%     either run), n_compared, n_compared_clean
%   runTable (table, one row per probe x run) - probe, area, run, lo_mad, pk_mad, z_thr,
%     n_events (after the condition filter), n_no_onset, n_single_shank,
%     n_fallback_within, n_fallback_between, file_date
%   missingCols (cell of strings) - listed columns a run doesn't have (their results are NaN)
%   Saved (savecheck = 1) in <save_directory>\OscillationEvents\<animal>\ThresholdCheck\,
%   a new run overwrites the old one:
%     ThresholdCheck.mat (all of the above + settings_check), ThresholdCheck-features.csv,
%     ThresholdCheck-matches.csv, ThresholdCheck-runs.csv,
%     ThresholdCheck-<area>-scatter<run_tag>.fig, ThresholdCheck-<area>-rho.fig
%
% Dependencies: OscillationEvents_Features.m (every run in the list above, same version),
%   Statistics and Machine Learning Toolbox (corr, iqr).
%
% NOTE (choices made while coding + inferred data contracts):
%   - Matching by event number or by overlap is decided from the saved detection settings,
%     not from the name of the run: same lo_mad and pk_mad = same events.
%   - The settings check can't see changes to the Features code itself. Compare file_date
%     in runTable with when you last changed it.
%   - In the det runs z_thr moves along with the detection, so they change both which
%     events exist and how they're measured. The z runs only change the second.
%   - Detection also changes the quiet time (= outside events) and the number of active
%     channels, so bandpow_* and frac_ch can shift in the det runs for events that
%     didn't change themselves.


%% NEEDS INPUT FIRST: SET UP ANALYSIS INFO

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data?
animal = '20260921-p8';

%Where are the OscillationEvents_Features results? (results of this script go there too)
save_directory = 'E:\Roy\Processed Silicon Probe Data';

%which probes, and what area is each one in? (each gets its own figures)
prbs = [1 2]; %probe numbers, like probes in OscillationEvents_Features
prb_names = {'V1','S1'};

%which recordings? any condition name containing one of these words (capitals don't matter)
cond_include = {}; %{} = all of them
cond_leave_out = {'TTX'}; %{} = leave nothing out

%which runs get compared with the normal one? (their run_tag in OscillationEvents_Features)
run_tags = {'-detLow','-detHigh','-detHigh2','-zLow','-zHigh'};
run_cols = [134 182 239; 37 125 224; 14 61 126; 247 170 125; 214 84 20]/255; %one color per run: blues = detection, oranges = measurement only

%save the figures and tables?
savecheck = 1;
    % 0 = no
    % 1 = yes

%%%Analysis details%%%
min_iou = 0.5; %overlap / union above this = clean match
same_tol = 1e-6; %values this close count as identical

%these settings may differ between runs (same list as OscillationEvents_FeatureCheck, but without files: the recordings have to be the same here)
ignore_settings = {'probes','v1_prb','s1_prb','MUA','mua_band','MUAthresh','mua_base_ms','split_conds','ttx_tag','split_win_ms', ...
    'min_shanks_label','curv_lin_max','r2_lin_min','range_cuts','range_pcts','run_tag'};
thr_settings = {'detect_lo_mad','detect_pk_mad','z_thr'}; %and these are the ones being tested

%%%Features%%%
%column, group, axis label, bins (groups 1-7 of feat_list in OscillationEvents_FeatureCheck)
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
    %tracked only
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
    };

%%%nothing else to fill in%%%


%% Data Extraction: Load every run
out_dir = [save_directory '\OscillationEvents\' animal];
res_dir = [out_dir '\ThresholdCheck'];
all_tags = [{''} run_tags]; %run 1 = the normal one
run_names = [{'current'} strrep(run_tags,'-','')];
nrun = numel(all_tags);
ncomp = numel(run_tags);
nprb = numel(prbs);
nf = size(feat_list,1);
feats = feat_list(:,1)';
clustered = [feat_list{:,2}] <= n_clust_groups; % [1 x features]

%are all the runs there?
run_files = cell(1,nrun);
for r = 1:nrun
    run_files{r} = [out_dir '\' animal '-EventFeatures' all_tags{r} '.mat'];
end
nofile = isfile(run_files) == false;
if any(nofile) == true
    error(['No feature file for these runs: ' strjoin(run_names(nofile),', ') '. Run OscillationEvents_Features with that run_tag first, or take them out of run_tags'])
end

evTabs = cell(nprb,nrun); %{probe,run} event table
sets = cell(1,nrun); %{run} settings, with the detect ones as their own fields
file_date = strings(1,nrun);
missingCols = {};
for r = 1:nrun
    disp(['ThresholdCheck: Loading run ' run_names{r}])
    L = load(run_files{r},'eventFeatures','settings');
    fileinfo = dir(run_files{r});
    file_date(r) = string(fileinfo.date);

    %take each probe by its number, not by its place in the list
    for p = 1:nprb
        ip = find(L.settings.probes == prbs(p));
        if isempty(ip) == true
            error(['Run ' run_names{r} ' has no probe ' num2str(prbs(p))])
        end
        T = L.eventFeatures{ip};

        %only the recordings you asked for
        keep = true(height(T),1);
        if isempty(cond_include) == false
            keep = contains(T.condition,cond_include,'IgnoreCase',true);
        end
        if isempty(cond_leave_out) == false
            keep(contains(T.condition,cond_leave_out,'IgnoreCase',true)) = false;
        end
        T = T(keep,:);

        %a listed column that isn't there becomes NaN, and goes in the report
        nocol = setdiff(feats,T.Properties.VariableNames);
        for i = 1:numel(nocol)
            T.(nocol{i}) = nan(height(T),1);
            missingCols{end+1} = [run_names{r} ', probe ' num2str(prbs(p)) ': ' nocol{i}]; %#ok<SAGROW>
        end
        evTabs{p,r} = T;
    end

    %put the detection settings next to the others, so they get compared one by one too
    s = L.settings;
    dn = fieldnames(s.detect);
    for i = 1:numel(dn)
        s.(['detect_' dn{i}]) = s.detect.(dn{i});
    end
    sets{r} = rmfield(s,'detect');
end
clear L s T

%is the threshold really the only thing that changed? every run against the normal one
same_detect = false(1,ncomp); %true = same events, so they can be matched by their number
for c = 1:ncomp
    r = c + 1;
    names = setdiff(union(fieldnames(sets{1}),fieldnames(sets{r})),ignore_settings);
    changed = {};
    for i = 1:numel(names)
        if isfield(sets{1},names{i}) == false || isfield(sets{r},names{i}) == false || isequal(sets{1}.(names{i}),sets{r}.(names{i})) == false
            changed{end+1} = names{i}; %#ok<SAGROW>
        end
    end
    wrong = setdiff(changed,thr_settings);
    if isempty(wrong) == false
        error(['Run ' run_names{r} ' differs from the normal run in more than the thresholds: ' strjoin(wrong,', ') ' (files = other recordings, or another order). Look in sets, then run OscillationEvents_Features on it again'])
    end
    if isempty(changed) == true
        error(['Run ' run_names{r} ' has the same thresholds as the normal run. Forgot to change them?'])
    end
    same_detect(c) = any(strcmp(changed,'detect_lo_mad') | strcmp(changed,'detect_pk_mad')) == false;
end


%% Data PreProcessing: Match the events of every run to the normal run
matchPairs = cell(nprb,ncomp);
matchTable = table();
for p = 1:nprb
    A = evTabs{p,1};
    for c = 1:ncomp
        B = evTabs{p,c+1};
        pairs = zeros(0,3); % [matches x (row in A, row in B, iou)]
        n_splits = 0;
        n_merges = 0;
        for file = unique([A.file; B.file])'
            ia = find(A.file == file);
            ib = find(B.file == file);

            %overlap of every event of one run with every event of the other
            ov = min(A.osh_stop(ia),B.osh_stop(ib)') - max(A.osh_start(ia),B.osh_start(ib)'); % [events x events of the other run] ms, negative = none
            len_a = A.osh_stop(ia) - A.osh_start(ia);
            len_b = B.osh_stop(ib) - B.osh_start(ib);
            iou = ov./(len_a + len_b' - ov);
            n_splits = n_splits + sum(sum(ov > 0,2) >= 2);
            n_merges = n_merges + sum(sum(ov > 0,1) >= 2);

            if same_detect(c) == true
                %same detection, so the same event has the same number
                [found,loc] = ismember(A.event(ia),B.event(ib));
                for i = find(found)'
                    pairs(end+1,:) = [ia(i) ib(loc(i)) iou(i,loc(i))]; %#ok<SAGROW>
                end
            else
                %take the pair with the largest overlap, cross both events off, repeat
                left = ov;
                while any(left(:) > 0)
                    [~,k] = max(left(:));
                    [i,j] = ind2sub(size(left),k);
                    pairs(end+1,:) = [ia(i) ib(j) iou(i,j)]; %#ok<SAGROW>
                    left(i,:) = 0;
                    left(:,j) = 0;
                end
            end
        end
        pairs = sortrows(pairs);

        %events without a z_thr crossing have no features, so their pairs aren't compared
        clean = pairs(:,3) > min_iou;
        use = isnan(A.onset_ms(pairs(:,1))) == false & isnan(B.onset_ms(pairs(:,2))) == false;
        matchPairs{p,c} = table(pairs(:,1),pairs(:,2),pairs(:,3),clean,use,'VariableNames',{'row_cur','row_other','iou','clean','use'});

        how = "overlap";
        if same_detect(c) == true
            how = "event number";
        end
        n_match = size(pairs,1);
        matchTable = [matchTable; table(prbs(p),string(prb_names{p}),string(run_names{c+1}),how,height(A),height(B),n_match,sum(clean), ...
            height(A) - n_match,height(B) - n_match,n_splits,n_merges,sum(use == false),sum(use),sum(use & clean), ...
            'VariableNames',{'probe','area','comparison','matched_by','n_current','n_other','n_matched','n_clean', ...
            'n_current_unmatched','n_other_unmatched','n_splits','n_merges','n_no_onset','n_compared','n_compared_clean'})]; %#ok<AGROW>
    end
end

%and what does each run look like on its own?
runTable = table();
for p = 1:nprb
    for r = 1:nrun
        T = evTabs{p,r};
        runTable = [runTable; table(prbs(p),string(prb_names{p}),string(run_names{r}),sets{r}.detect_lo_mad,sets{r}.detect_pk_mad,sets{r}.z_thr, ...
            height(T),sum(isnan(T.onset_ms)),sum(T.single_shank),sum(T.fallback_within100),sum(T.fallback_between),file_date(r), ...
            'VariableNames',{'probe','area','run','lo_mad','pk_mad','z_thr','n_events','n_no_onset','n_single_shank', ...
            'n_fallback_within','n_fallback_between','file_date'})]; %#ok<AGROW>
    end
end


%% Data Analysis: How much does each feature change?
set_names = ["all" "clean"];
featureTable = table();
rho_all = nan(nf,ncomp,nprb); % [features x comparisons x probes] kept for the bar chart, all matches
for p = 1:nprb
    A = evTabs{p,1};
    has_onset = isnan(A.onset_ms) == false;
    for c = 1:ncomp
        B = evTabs{p,c+1};
        M = matchPairs{p,c};
        for m = 1:2
            %every match, then only the clean ones
            sel = M.use;
            if m == 2
                sel = M.use & M.clean;
            end
            n_pairs = zeros(nf,1);
            n_one_missing = zeros(nf,1);
            iqr_current = nan(nf,1);
            rho = nan(nf,1);
            shift = nan(nf,1);
            abs_change = nan(nf,1);
            pct_same = nan(nf,1);
            for f = 1:nf
                x = A.(feats{f})(M.row_cur(sel));
                y = B.(feats{f})(M.row_other(sel));
                both = isnan(x) == false & isnan(y) == false;
                n_pairs(f) = sum(both);
                n_one_missing(f) = sum(isnan(x) ~= isnan(y));
                x = x(both);
                y = y(both);
                iqr_current(f) = iqr(A.(feats{f})(has_onset)); %all used events of the normal run, so every comparison has the same yardstick
                if isempty(x) == true
                    continue
                end

                %same ranking? NaN if either run has only one value
                if numel(x) >= 2
                    rho(f) = corr(x,y,'Type','Spearman');
                end
                %shifted, and how far does a typical event move?
                if iqr_current(f) > 0
                    shift(f) = median(y - x)/iqr_current(f);
                    abs_change(f) = median(abs(y - x))/iqr_current(f);
                end
                pct_same(f) = 100*mean(abs(y - x) <= same_tol);
            end
            if m == 1
                rho_all(:,c,p) = rho;
            end
            featureTable = [featureTable; table(prbs(p)*ones(nf,1),repmat(string(prb_names{p}),nf,1),repmat(string(run_names{c+1}),nf,1), ...
                repmat(set_names(m),nf,1),string(feats'),[feat_list{:,2}]',clustered',n_pairs,n_one_missing,iqr_current,rho,shift,abs_change,pct_same, ...
                'VariableNames',{'probe','area','comparison','matches','feature','group','clustered','n_pairs','n_one_missing', ...
                'iqr_current','rho','shift','abs_change','pct_same'})]; %#ok<AGROW>
        end
    end
end

%results folder
if savecheck == 1 && isfolder(res_dir) == false
    mkdir(res_dir)
end


%% Data Visualization: Normal run against the other run, one panel per feature
%on the grey line = the feature didn't change. Blue = clean match, orange = the two events overlap only a little
for p = 1:nprb
    A = evTabs{p,1};
    for c = 1:ncomp
        B = evTabs{p,c+1};
        M = matchPairs{p,c};
        if any(M.use) == false
            continue %nothing matched, the report says so
        end
        figure()
        set(gcf,'Position',[20 40 1880 960]);
        tl = tiledlayout(4,7,'TileSpacing','compact','Padding','compact');
        for f = 1:nf
            nexttile
            x = A.(feats{f})(M.row_cur(M.use));
            y = B.(feats{f})(M.row_other(M.use));
            clean = M.clean(M.use);
            ok = isnan(x) == false & isnan(y) == false;
            islog = strcmp(feat_list{f,4},'log') || strcmp(feat_list{f,4},'hz');
            n_off = 0;
            if islog == true
                n_off = sum(ok & (x <= 0 | y <= 0)); %can't be drawn on log axes
                ok = ok & x > 0 & y > 0;
            end
            if any(ok) == false
                title({feats{f},'no values'},'Interpreter','none')
                axis off
                continue
            end

            %same limits on both axes, with a bit of room
            lims = [min([x(ok); y(ok)]) max([x(ok); y(ok)])];
            if islog == true
                lims = [lims(1)/1.2 lims(2)*1.2];
            else
                room = 0.05*(lims(2) - lims(1));
                if room == 0
                    room = 0.5; %every value the same
                end
                lims = [lims(1) - room lims(2) + room];
            end
            hold on
            plot(lims,lims,'-','Color',[0.6 0.6 0.6],'LineWidth',1)
            scatter(x(ok & clean),y(ok & clean),12,[0.145 0.49 0.878],'filled','MarkerFaceAlpha',0.4)
            scatter(x(ok & clean == false),y(ok & clean == false),12,[0.957 0.447 0.188],'filled','MarkerFaceAlpha',0.7)
            hold off
            xlim(lims)
            ylim(lims)
            axis square

            %plain numbers on the axes
            if islog == true
                set(gca,'XScale','log','YScale','log')
                if strcmp(feat_list{f,4},'hz') == true
                    tk = [1 2 4 8 15 30 60];
                else
                    tk = 10.^(-3:7);
                end
                tk = tk(tk >= lims(1) & tk <= lims(2));
                if numel(tk) < 2
                    tk = unique(round([lims(1)*1.2 lims(2)/1.2],2,'significant')); %less than a decade
                end
                xticks(tk)
                yticks(tk)
                xticklabels(compose('%.10g',tk))
                yticklabels(compose('%.10g',tk))
                set(gca,'XMinorTick','off','YMinorTick','off')
            end
            set(gca,'FontSize',9,'TickDir','out')
            xlabel(feat_list{f,3},'FontSize',9)
            ttl = {feats{f},sprintf('rho = %.2f',rho_all(f,c,p))};
            if clustered(f) == false
                ttl{1} = [feats{f} ' (tracked only)'];
            end
            if n_off > 0
                ttl{2} = [ttl{2} ', ' num2str(n_off) ' at 0 or less not shown'];
            end
            title(ttl,'Interpreter','none','FontSize',10)
        end
        s1 = sets{1};
        s2 = sets{c+1};
        title(tl,{[animal ' ' prb_names{p} ': current run against ' run_names{c+1} ', ' num2str(sum(M.use)) ' matched events'], ...
            sprintf('edges / peak / z_thr: %g / %g / %g against %g / %g / %g. Blue = clean match, orange = overlap / union of %g or less', ...
            s1.detect_lo_mad,s1.detect_pk_mad,s1.z_thr,s2.detect_lo_mad,s2.detect_pk_mad,s2.z_thr,min_iou)},'Interpreter','none','FontSize',13)
        xlabel(tl,'x = current run','FontSize',13)
        ylabel(tl,['y = ' run_names{c+1}],'FontSize',13)

        if savecheck == 1
            fname = ['ThresholdCheck-' prb_names{p} '-scatter' run_tags{c}];
            savefig(gcf,[res_dir '\' fname],'compact')
        end
    end
end


%% Data Visualization: Which features keep their ranking? (rho of every feature and comparison)
%no bar = NaN, the feature has only one value or nothing matched
[~,forder] = sort(clustered == false); %clustering features first, otherwise in the order of feat_list
for p = 1:nprb
    figure()
    set(gcf,'Position',[40 80 1800 800]);
    b = bar(rho_all(forder,:,p),'grouped','EdgeColor','none');
    for c = 1:ncomp
        b(c).FaceColor = run_cols(c,:);
    end
    hold on
    yline(0.8,'--','Color',[0.4 0.4 0.4],'LineWidth',1)
    yline(0.6,':','Color',[0.4 0.4 0.4],'LineWidth',1.5)
    xline(sum(clustered) + 0.5,'k','LineWidth',1.5) %tracked only from here on
    hold off
    xlim([0.4 nf + 0.6])
    ylim([min([0; rho_all(:)]) 1.02]) %same axis for every probe
    xticks(1:nf)
    xticklabels(feats(forder))
    xtickangle(45)
    set(gca,'TickLabelInterpreter','none','FontSize',13,'TickDir','out','Box','off')
    ylabel('Spearman rho with the current run')
    legend(b,run_names(2:end),'Location','northoutside','Orientation','horizontal','Box','off')
    title({[animal ' ' prb_names{p} ': do the events keep their ranking when the threshold changes?'], ...
        'all matched events, right of the black line = tracked only, lines at 0.8 and 0.6 = rough guides'},'FontSize',14)

    if savecheck == 1
        fname = ['ThresholdCheck-' prb_names{p} '-rho'];
        savefig(gcf,[res_dir '\' fname],'compact')
    end
end


%% Data Extraction: Save the tables
if savecheck == 1
    disp('ThresholdCheck: Saving tables')
    settings_check = struct('animal',animal,'prbs',prbs,'prb_names',{prb_names},'cond_include',{cond_include},'cond_leave_out',{cond_leave_out}, ...
        'run_tags',{run_tags},'min_iou',min_iou,'same_tol',same_tol,'feat_list',{feat_list},'n_clust_groups',n_clust_groups, ...
        'ignore_settings',{ignore_settings});
    save([res_dir '\ThresholdCheck'],'matchPairs','featureTable','matchTable','runTable','missingCols','settings_check');
    writetable(featureTable,[res_dir '\ThresholdCheck-features.csv']);
    writetable(matchTable,[res_dir '\ThresholdCheck-matches.csv']);
    writetable(runTable,[res_dir '\ThresholdCheck-runs.csv']);
    disp('saved')
end


%% Post-run report
disp('---------- Threshold check: the runs ----------')
disp(runTable)
disp('Are the thresholds the ones you meant? file_date: all runs should be newer than your last change to OscillationEvents_Features.')
disp('---------- Matched events ----------')
disp(matchTable)
disp('n_splits = current events that overlap 2 or more events of the other run, n_merges = the reverse.')
disp('n_no_onset = matched pairs without a z_thr crossing in one of the runs, left out of the feature comparison.')
if isempty(missingCols) == false
    disp('WARNING: these runs miss columns, their results are NaN')
    disp(missingCols')
end
disp('---------- Features, all matches (clean matches: see featureTable) ----------')
disp(featureTable(featureTable.matches == "all",{'area','comparison','feature','n_pairs','rho','shift','abs_change','pct_same'}))
