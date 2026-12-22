%% OscillationEvents_StimSplit_multianimal.m
%
% Description: Does a whisker stim that lands inside an ongoing V1 oscillation
%   event shift the event's features, and is that different with TTX? Uses the
%   stim splits OscillationEvents_Features makes (stimSplit): every V1 event with
%   a stim between its onset and offset (no pad) has a window before and a window
%   after the stim (split_win_ms each), with the same features in both. Events
%   grow and fade on their own, and whiskerActive stims were aimed at bursts, so
%   post - pre isn't 0 even without a stim. The control: fake splits of the same
%   recording (non-stim events split at the same time into the event, t_in).
%   Each real split's post value is ranked among the k_match fake splits of its
%   t_in whose pre value is closest to its own pre value (fakes tied with the
%   k_match-th closest are kept too). Percentile 0.5 = the stim did nothing to
%   that feature, above = higher after the stim than expected, below = lower.
%   Event end: share of real splits whose event ended inside the post window,
%   minus the share expected from their fakes.
%   The recording is the unit. normal vs TTX: every way to relabel normal/TTX
%   inside each animal (keeping its TTX count), statistic = TTX - normal mean,
%   summed over animals, exact two-sided p. Each group vs no shift: signrank.
%   For ttx_check (20260921-p8 TTX_3, maybe wearing off) the test is also run
%   without it, and where it sits is reported (recovery index 0 = like the
%   animal's other TTX recordings, 1 = like its normal ones).
%
% Inputs:
%   animals (cell of strings) - animal IDs
%   save_directory (string) - holds OscillationEvents\<animal>\<animal>-EventFeatures.mat
%   feats (cell of strings) - window features (stimSplit has pre_<f> and post_<f>)
%   feat_units (cell of strings) - axis units, same order as feats
%   k_match (double) - fake splits closest in pre value per real split
%   ttx_check (cell, 1x2) - animal and condition of the TTX recording checked on its own
%   saveresults, savefigs (0/1)
%   Loaded per animal from <animal>-EventFeatures.mat (OscillationEvents_Features):
%     stimSplit (table, one row per split) - columns used: file, kind ("stim" /
%       "fake"), split_id (fakes carry the id of the real split they copy),
%       ends_in_post (0/1), pre_<f>, post_<f> for every f in feats
%     splitReport (table, one row per recording) - condition, group ("normal" /
%       "TTX" / "" = not split)
%
% Outputs:
%   pct (cell, 1 x animals) - [real splits x features] percentile of the real
%     post value among its matched fakes (NaN if the real pre or post is NaN, or no fakes)
%   nref (cell, 1 x animals) - [real splits x features] matched fakes behind each percentile
%   dlt (cell, 1 x animals) - [splits x features] post - pre of every split (real and fake), feature units
%   endexp (cell, 1 x animals) - [real splits x 1] share of its fakes that ended in the post window
%   recT (table, one row per split recording) - animal, file, condition, group,
%     n_hit (real splits), n_fake, med_matched (median matched fakes per
%     percentile), ended_obs_minus_exp, and per feature: pct_<f> (mean
%     percentile), dstim_<f> (median post - pre, real), dfake_<f> (median post -
%     pre, fake)
%   testT (table) - per pass ("all recordings" / "without ttx_check") and measure:
%     medians per group, TTX - normal per animal, n per group, p_perm (normal vs
%     TTX), p_normal_vs_null, p_ttx_vs_null (signrank; vs 0.5 for percentiles, vs 0
%     for ended, stim vs fake delta of the same recording for dstim)
%   tcT (table) - ttx_check recording's value per measure, its animal's normal and
%     other-TTX means, recovery index
%   Figures - percentiles (+ event end) and post - pre, normal vs TTX, one point
%     per recording, per-animal colors (ttx_check = hollow square)
%   Saved (saveresults = 1) in <save_directory>\OscillationEvents\StimSplit_multianimal\:
%     StimSplit_multianimal.mat (everything above + settings) and StimSplit_recordings.csv (recT, for R)
%
% Dependencies: OscillationEvents_Features.m run on every animal with the stim
%   split part (stimSplit, splitReport in its .mat). Statistics and Machine
%   Learning Toolbox (signrank).
%
% NOTE (inferred data contracts):
%   - split_id is unique within an animal's run, and a fake split's split_id
%     points at a real split of the same recording (how Features builds them).
%   - Recordings are taken as independent within an animal.


%% NEEDS INPUT FIRST: SET UP ANALYSIS INFO

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Who is the data?
animals = {'20260616-p7','20260820-p8','20260921-p8','20261011-p7'};

%Where are the OscillationEvents_Features results? (results of this script go there too)
save_directory = 'E:\Roy\Processed Silicon Probe Data';
res_dir = [save_directory '\OscillationEvents\StimSplit_multianimal'];

%which window features, and their units for the axes
feats = {'peak_z','rms_sum','n_ch','frac_ch','n_shanks','foot_shank_mm','foot_depth_mm','depth_mm','s1_frac','peak_hz','hm_width_oct'};
feat_units = {'robust SD','robust SD','channels','fraction','shanks','mm','mm','mm','fraction','Hz','octaves'};

%how many fake splits (closest in pre value) does each real split get compared to?
k_match = 10;

%TTX recording to also leave out and check on its own (maybe wearing off)
ttx_check = {'20260921-p8','whiskerActive_TTX_3'};

%save the tables?
saveresults = 0;
    % 0 = no, just keep them in the workspace
    % 1 = yes (.mat + .csv)

%save the figures?
savefigs = 0;

%%%nothing else to fill in%%%


%% Data Extraction: Load every animal's stim splits
nmice = numel(animals);
nf = numel(feats);
S = cell(1,nmice); %{animal} stimSplit table
SR = cell(1,nmice); %{animal} splitReport table
for m = 1:nmice
    ff = [save_directory '\OscillationEvents\' animals{m} '\' animals{m} '-EventFeatures.mat'];
    if isfile(ff) == false
        error(['No feature file for ' animals{m} ', run OscillationEvents_Features on it first'])
    end
    if any(strcmp(who('-file',ff),'stimSplit')) == false
        error(['The feature file of ' animals{m} ' has no stimSplit, run OscillationEvents_Features on it again'])
    end
    L = load(ff,'stimSplit','splitReport');
    S{m} = L.stimSplit;
    SR{m} = L.splitReport;
end
clear L


%% Data PreProcessing: Each real split against the fake splits with the closest pre value
pct = cell(1,nmice);
nref = cell(1,nmice);
dlt = cell(1,nmice);
endexp = cell(1,nmice);
for m = 1:nmice
    T = S{m};
    ir = find(T.kind == "stim"); %real splits

    %post - pre of every split
    dlt{m} = nan(height(T),nf); % [splits x features]
    for f = 1:nf
        dlt{m}(:,f) = T.(['post_' feats{f}]) - T.(['pre_' feats{f}]);
    end

    pct{m} = nan(numel(ir),nf); % [real splits x features]
    nref{m} = zeros(numel(ir),nf);
    endexp{m} = nan(numel(ir),1);
    for h = 1:numel(ir)
        %the fake splits made for this real split (same recording, same t_in)
        fk = find(T.kind == "fake" & T.split_id == T.split_id(ir(h)));
        if isempty(fk) == false
            endexp{m}(h) = mean(T.ends_in_post(fk));
        end

        %rank the real post value among the fakes whose pre value is closest to the real pre value
        for f = 1:nf
            x0 = T.(['pre_' feats{f}])(ir(h));
            x1 = T.(['post_' feats{f}])(ir(h));
            y0 = T.(['pre_' feats{f}])(fk);
            y1 = T.(['post_' feats{f}])(fk);
            ok = isnan(y0) == false & isnan(y1) == false;
            if isnan(x0) == true || isnan(x1) == true || any(ok) == false
                continue
            end
            dd = abs(y0(ok) - x0);
            ds = sort(dd);
            near = dd <= ds(min(k_match,numel(ds))); %k_match closest, plus any tied with the last one
            yy = y1(ok);
            yy = yy(near);
            nref{m}(h,f) = numel(yy);
            pct{m}(h,f) = (sum(yy < x1) + 0.5*sum(yy == x1))/numel(yy); %mid-rank percentile, 0.5 = no shift
        end
    end
end


%% Data Analysis: One value per recording
recT = table();
for m = 1:nmice
    T = S{m};
    R = SR{m};
    ir = find(T.kind == "stim");
    for file = find(R.group ~= "")'
        hs = T.file(ir) == file; %this recording's real splits
        fks = T.kind == "fake" & T.file == file;
        row = table(string(animals{m}),file,R.condition(file),R.group(file),sum(hs),sum(fks), ...
            'VariableNames',{'animal','file','condition','group','n_hit','n_fake'});
        nr = nref{m}(hs,:);
        row.med_matched = median(nr(nr > 0)); %percentiles that got made (0 = NaN percentile)
        row.ended_obs_minus_exp = mean(T.ends_in_post(ir(hs))) - mean(endexp{m}(hs),'omitnan');
        for f = 1:nf
            row.(['pct_' feats{f}]) = mean(pct{m}(hs,f),'omitnan');
            row.(['dstim_' feats{f}]) = median(dlt{m}(ir(hs),f),'omitnan');
            row.(['dfake_' feats{f}]) = median(dlt{m}(fks,f),'omitnan');
        end
        recT = [recT; row]; %#ok<AGROW>
    end
end


%% Data Analysis: normal vs TTX (relabeled inside each animal) and each group vs no shift
meas = [strcat('pct_',feats) {'ended_obs_minus_exp'} strcat('dstim_',feats)];
istc = recT.animal == ttx_check{1} & strcmpi(recT.condition,ttx_check{2}); %the TTX recording checked on its own
passname = ["all recordings","without " + ttx_check{1} + " " + ttx_check{2}];
testT = table();
for pass = 1:2
    incl = true(height(recT),1);
    if pass == 2
        incl = istc == false;
    end

    %every way to pick which of an animal's recordings are called TTX (keeping its TTX count)
    blk = cell(1,nmice);
    combos = cell(1,nmice);
    ncomb = ones(1,nmice);
    for m = 1:nmice
        blk{m} = find(recT.animal == animals{m} & incl);
        combos{m} = nchoosek(1:numel(blk{m}),sum(recT.group(blk{m}) == "TTX"));
        ncomb(m) = size(combos{m},1);
    end
    nperm = prod(ncomb);
    Lab = false(height(recT),nperm); %column q = one relabeling, true = called TTX
    sub = cell(1,nmice);
    for q = 1:nperm
        [sub{:}] = ind2sub(ncomb,q);
        for m = 1:nmice
            Lab(blk{m}(combos{m}(sub{m},:)),q) = true;
        end
    end

    for k = 1:numel(meas)
        v = recT.(meas{k});

        %TTX - normal inside each animal, real labels and every relabeling
        obs = 0;
        nul = zeros(1,nperm);
        dA = nan(1,nmice);
        for m = 1:nmice
            b = blk{m}(isnan(v(blk{m})) == false);
            if isempty(b) == true
                continue
            end
            M = Lab(b,:);
            dq = sum(v(b).*M,1)./sum(M,1) - sum(v(b).*(M == false),1)./sum(M == false,1);
            dq(isnan(dq)) = 0; %an animal with no usable normal or TTX value adds nothing
            nul = nul + dq;
            g = recT.group(b) == "TTX";
            dA(m) = mean(v(b(g))) - mean(v(b(g == false)));
            if isnan(dA(m)) == false
                obs = obs + dA(m);
            end
        end
        p_perm = mean(abs(nul) >= abs(obs) - 1e-12);

        %each group vs no shift: percentile vs 0.5, ended vs 0, stim post - pre vs fake post - pre of the same recording
        pg = nan(1,2);
        grp = ["normal","TTX"];
        for gi = 1:2
            sel = incl & recT.group == grp(gi);
            if startsWith(meas{k},'pct_') == true
                x = v(sel) - 0.5;
            elseif startsWith(meas{k},'dstim_') == true
                x = v(sel) - recT.(strrep(meas{k},'dstim_','dfake_'))(sel);
            else
                x = v(sel);
            end
            x = x(isnan(x) == false);
            if numel(x) >= 2
                pg(gi) = signrank(x);
            end
        end

        nsel = incl & isnan(v) == false;
        testT = [testT; table(passname(pass),string(meas{k}),median(v(nsel & recT.group == "normal")),median(v(nsel & recT.group == "TTX")), ...
            dA,sum(nsel & recT.group == "normal"),sum(nsel & recT.group == "TTX"),p_perm,pg(1),pg(2), ...
            'VariableNames',{'recordings','measure','median_normal','median_TTX','TTXminusNormal_per_animal','n_normal','n_TTX', ...
            'p_perm','p_normal_vs_null','p_TTX_vs_null'})]; %#ok<AGROW>
    end
end

%where the ttx_check recording sits between its animal's other TTX recordings (0) and its normal ones (1)
tcT = table();
if any(istc) == true
    oth = recT.animal == ttx_check{1} & recT.group == "TTX" & istc == false;
    nrm = recT.animal == ttx_check{1} & recT.group == "normal";
    for k = 1:numel(meas)
        v = recT.(meas{k});
        mo = mean(v(oth),'omitnan');
        mn = mean(v(nrm),'omitnan');
        tcT = [tcT; table(string(meas{k}),v(istc),mo,mn,(v(istc) - mo)/(mn - mo), ...
            'VariableNames',{'measure','checked_recording','other_TTX_mean','normal_mean','recovery_index'})]; %#ok<AGROW>
    end
end


%% Data Visualization: normal vs TTX, one point per recording
animcol = lines(nmice);
grp = ["normal","TTX"];
for fig = 1:2
    %figure 1 = percentiles + event end, figure 2 = post - pre (filled = real stim, hollow = fake splits)
    if fig == 1
        pmeas = [strcat('pct_',feats) {'ended_obs_minus_exp'}];
    else
        pmeas = strcat('dstim_',feats);
    end
    figure()
    set(gcf, 'Position', get(0, 'Screensize'));
    tiledlayout(3,4,'TileSpacing','compact');
    hl = gobjects(1,nmice);
    for k = 1:numel(pmeas)
        nexttile
        hold on
        v = recT.(pmeas{k});
        for m = 1:nmice
            for gi = 1:2
                sel = recT.animal == animals{m} & recT.group == grp(gi);
                xs = gi + (m - (nmice+1)/2)*0.1; %animals side by side inside each group
                if fig == 2
                    vf = recT.(strrep(pmeas{k},'dstim_','dfake_'));
                    plot(xs*ones(sum(sel),1) + 0.03,vf(sel),'o','Color',animcol(m,:)) %fake splits
                end
                h = plot(xs*ones(sum(sel & istc == false),1),v(sel & istc == false),'o','Color',animcol(m,:),'MarkerFaceColor',animcol(m,:));
                plot(xs*ones(sum(sel & istc),1),v(sel & istc),'s','Color',animcol(m,:),'MarkerSize',9) %ttx_check recording
                if isempty(h) == false
                    hl(m) = h;
                end
            end
        end
        if fig == 1 && k <= nf
            yline(0.5,'k--')
        else
            yline(0,'k--')
        end
        hold off
        xlim([0.5 2.5])
        xticks(1:2)
        xticklabels(grp)

        %labels, and the p values of the tests this panel draws (all recordings)
        r = testT(testT.recordings == passname(1) & testT.measure == pmeas{k},:);
        if fig == 1 && k <= nf
            ylabel('post percentile among matched fakes')
            nm = feats{k};
        elseif fig == 1
            ylabel('ended in post window, obs - exp')
            nm = 'event end';
        else
            ylabel(['post - pre (' feat_units{k} ')'])
            nm = feats{k};
        end
        title({strrep(nm,'_','\_'),sprintf('normal vs TTX (relabel in animal) p = %.3g',r.p_perm), ...
            sprintf('vs no shift (signrank): normal p = %.3g, TTX p = %.3g',r.p_normal_vs_null,r.p_TTX_vs_null)},'FontSize',8)
    end
    keep = isgraphics(hl);
    lg = legend(hl(keep),animals(keep),'Orientation','horizontal');
    lg.Layout.Tile = 'south';
    if fig == 1
        sgtitle({'V1 events hit by a whisker stim: post-stim value vs fake splits with the same t\_in and closest pre value (0.5 = no shift)', ...
            ['one point per recording, square = ' strrep(ttx_check{1},'_','\_') ' ' strrep(ttx_check{2},'_','\_')]})
    else
        sgtitle({'V1 events hit by a whisker stim: post - pre, median per recording (filled = real stim, hollow = fake splits)', ...
            'signrank = real vs fake of the same recording'})
    end
    if savefigs == 1
        if isfolder(res_dir) == false
            mkdir(res_dir)
        end
        fname = sprintf(['StimSplit_multianimal-fig' num2str(fig)]);
        savefig(gcf,[res_dir '\' fname],'compact')
    end
end


%% Data Extraction: Save
if saveresults == 1
    disp('StimSplit: Saving results')
    if isfolder(res_dir) == false
        mkdir(res_dir)
    end
    settings = struct('animals',{animals},'feats',{feats},'k_match',k_match,'ttx_check',{ttx_check});
    save([res_dir '\StimSplit_multianimal'],'pct','nref','dlt','endexp','recT','testT','tcT','settings');
    writetable(recT,[res_dir '\StimSplit_recordings.csv']);
    disp('saved')
end


%% Post-run report
disp('---------- Stim split, V1, normal vs TTX ----------')
disp(recT(:,{'animal','condition','group','n_hit','n_fake','med_matched','ended_obs_minus_exp'}))
disp('n_hit = V1 events with a stim inside. med_matched = median fakes behind each percentile (k_match, more with ties). Few fakes = noisy percentiles, nothing is dropped.')
format short g
disp(testT)
if isempty(tcT) == false
    fprintf('%s %s: recovery index 0 = like its other TTX recordings, 1 = like its normal ones\n',ttx_check{1},ttx_check{2})
    disp(tcT)
end
