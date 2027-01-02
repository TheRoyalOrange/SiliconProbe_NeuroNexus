%Specifiy the animal name (as it appears in the file system) and the
%directory where the phy output is located (assuming you curated with phy)

animal = '20260423-p12';
age = 12;
region = 'V1';
probeind = 1; %which probe in the recording?
PhyDir = 'E:\Roy\SpikingSorting_Data\20260423-p12\KS4_sorting_ThU12L11_250Hz_nt81_mcd10_nc1_batch10_ccgp2\0\Phy_output';

%which conditions to analyze? %should be in same order as was for spike
%sorting
anacondi = {'W'
'L22_32'
'LW22_32'
'L22_40'
'LW22_40'
'L22_48'
'LW22_48'
'L22_56'
'LW22_56'}

%% Load all the nice data 

load(fullfile(['E:\Roy\Processed Silicon Probe Data\ProbeInfo\' animal '-ProbeInfo.mat']));

%load labels given in phy (good, noise, mua) and select which ones you want
clusGroups = readtable(fullfile(PhyDir,"cluster_group.tsv"),"FileType","text","Delimiter",'\t');
clusGroups_good = clusGroups(string(clusGroups.group) =='good',:);

%Get channel assignments for good clusters
clusInfo = readtable(fullfile(PhyDir,"cluster_info.tsv"),"FileType","text","Delimiter",'\t');

clusChan = clusInfo.ch(string(clusGroups.group) =='good',:);
clusChan = clusChan+1;

%load spike times and spike cluster assignments (for good clusters)
spikeClus = readNPY(fullfile(PhyDir,'spike_clusters.npy'));
spikeTimes = readNPY(fullfile(PhyDir,'spike_times.npy'));
spikeTimes = spikeTimes(ismember(spikeClus,clusGroups_good.cluster_id));

spikeClus = spikeClus(ismember(spikeClus,clusGroups_good.cluster_id));
spikeTimes = double(spikeTimes)/30000; %to convert time to seconds


%load computed quality and template metrics
metrics = readtable(fullfile([PhyDir '\Analyzer\ComputedMetrics']),"ReadRowNames",true);
metrics_good = metrics(ismember(metrics.cluster_id,clusGroups_good.cluster_id),:);

%get the waveforms (not totally sure this is done correctly in terms of
%scaling, since I changed the scaling/unwhitening steps in the function. 
 tempScalingAmps = readNPY(fullfile(PhyDir,'amplitudes.npy'));
 spikeTemplates = readNPY(fullfile(PhyDir,'spike_templates.npy'));
 temps = readNPY(fullfile(PhyDir,'templates.npy'));
 [spikeAmps, tempAmps, temps, templateDuration, waveforms] = ...
     templatePositionsAmplitudes_basic(temps, spikeTemplates, tempScalingAmps);

%% load the experiment condition labels and times (MAY NEED EDITING)

conditionInfo = readtable(fullfile([PhyDir '\ConditionInfo']));

%select only the conditions you wrote down
conditionInfo = conditionInfo(ismember(conditionInfo.Conditions,anacondi),:); 

%% for template info, but is not usable after phy

% 

% 
% tempScalingAmps = tempScalingAmps(ismember(spikeClus,clusGroups_good.cluster_id));
% spikeTemplates = spikeTemplates(ismember(spikeClus,clusGroups_good.cluster_id));
% %temps = temps(clusGroups_good.cluster_id+1,:,:);
% tempPos = readNPY(fullfile(PhyDir,'template_ind.npy'));
% 
% tempSimilarity = readNPY(fullfile(PhyDir,'similar_templates.npy'));
% figure()
% heatmap(tempSimilarity(clusGroups_good.cluster_id,clusGroups_good.cluster_id))
% figure()
% heatmap(tempSimilarity)




%% make a vector of event times (eventTimes) and vector of event time labels (trialGroups)

%uipickfiles to get all spiketimes by converting the LFP 1khz spike times files for the given animal
LFPstimFiles = uipickfiles('FilterSpec',fullfile(['E:\Roy\Processed Silicon Probe Data\LFP\' animal]),'Prompt', 'Choose corresponding LFP Data, in same order as condition info [IMMEDIATE SUBFOLDERS SHOULD BE -Record Node ###-]'); %loads file names'E:\Roy\Ungrouped Whiskers\20251011-p11\20251011-p11-light4l22_40'; %for example
trialGroups = [];
eventTimes = [];
for cond = 1:length(LFPstimFiles)
timesstruct = load(LFPstimFiles{cond},'stim_times','tr_keep');
eventTimes = cat(1,eventTimes,((((timesstruct.stim_times(timesstruct.tr_keep)-1)*30)+(conditionInfo.Condition_StartFrames(cond)+1))/30000)); %convert to seconds
trialGroups = cat(1,trialGroups,repmat(cond,length(timesstruct.stim_times(timesstruct.tr_keep)),1)); %get condition labels for each eventTime
end

%% plot results in probe shape

datwind =  [-3.0 3.0]; %peristimulus window to get, in seconds
[unit_resps, bins] = makeAllBA(spikeTimes, spikeClus, eventTimes, .001, datwind);


%this will not work if a middle shank/channels are missing, only outer
%shanks and upper channels
%get chan depths/positions for relevant probe channels
chanDepths = readNPY(fullfile(PhyDir,'channel_positions.npy'));
chanmap = readNPY(fullfile(PhyDir,'channel_map.npy'));

xposis = [0 150 300 450 600 750 900 1050];
chanDepths(:,1) = chanDepths(:,1)+1050-max(chanDepths(ismember(chanDepths(:,1),xposis),1));

for sh = 1:length(xposis)
    chanDepths(chanDepths(:,1)==xposis(sh),2) = chanDepths(chanDepths(:,1)==xposis(sh),2) + (700-max(chanDepths(chanDepths(:,1)==xposis(sh),2)));
end


%make a full probe chanDepths variable
xposis = repmat([0 150 300 450 600 750 900 1050],1,8)';
yposis = reshape(repmat([0 100 200 300 400 500 600 700],8,1),64,1);
chanDepths_full = cat(2,xposis,yposis,[1:64]');

clusChan_probe = chanDepths_full(:,3);
clusChan_probe(ProbeInfo.Ch_Remove{probeind}) = [];

%% plot results in probe shape

%which number condition?
condinum = 5; %condition number to plot

%plot
figure()
for loc = 1:64
    loc_posis = chanDepths_full(chanDepths_full(:,3)==loc,[1 2]);
    exists = ismember(chanDepths(:,1), loc_posis(1)) & ismember(chanDepths(:,2), loc_posis(2));
    subplot(8,8,loc)
    hold on
    if sum(exists) == 1
        if sum(clusChan == find(exists))>0
        for chunit = 1:length(clusChan(clusChan == find(exists)))
           uniti = find(clusChan == find(exists));
           uniti =uniti(chunit);
           plot(smooth(mean(movmean(squeeze(unit_resps(uniti,trialGroups==condinum,:)),50,2),1)*1000,25));
           ylim([0 450])
        end
        end   
    end
   
end
hold off
%% Plot lots of nice stuff together for each unit (scrollable) [code from Cortex Lab, "Spikes"]
%plot(bins, psth)
wind =  [-0.1 2.5]; %peristimulus window to plot, in seconds

psthViewer(spikeTimes, spikeClus, eventTimes, wind, trialGroups)







%% Now some stuff specfic to the visual-whisker experiements


%% CALCULATE AUC AND PEAK SPIKERATES PER UNIT for phases 1 and 2 of vis response
Prewind = [400:500];
P1wind = [575:850]; %remember to adjust times for the window chosen above
P2wind = [850:3000];

for uniti = 1:size(unit_resps,1)
    
    clusSpikeRate(uniti,:,:) = movmean(squeeze(unit_resps(uniti,:,:)),50,2)*1000;
    clusSpikePeak_P1(uniti,:) = max(squeeze(clusSpikeRate(uniti,:,P1wind)./(mean(clusSpikeRate(uniti,:,Prewind),3)+.01))');
    clusSpikePeak_P2(uniti,:) = max(squeeze(clusSpikeRate(uniti,:,P2wind)./(mean(clusSpikeRate(uniti,:,Prewind),3)+.01))');
    clusSpikeAUC_P1(uniti,:) = max(cumtrapz(squeeze(clusSpikeRate(uniti,:,P1wind)./(mean(clusSpikeRate(uniti,:,Prewind),3)+.01))'));
    clusSpikeAUC_P2(uniti,:) = max(cumtrapz(squeeze(clusSpikeRate(uniti,:,P2wind)./(mean(clusSpikeRate(uniti,:,Prewind),3)+.01))'));

        
end


%and now can calculate these or plot them in R I think just like with the
%other one. Or actually no, can't do that. Will have to make a different
%method. But either way, now each unit can be compared based on these
%features across whatever combination of conditions is of interest


%%  PLOT AUC AND PEAK SPIKERATES PER UNIT for phases 1 and 2 of vis response


%SET CONDITION GROUPINGS to plot as tuning curve
condGroups = {[2 4 6 8],
              [3 5 7 9]
             }; 
    

%get condition means for stats
for cond = 1:size(conditionInfo,1)
    clusSpikePeak_P1_condavg(:,cond) = mean(clusSpikePeak_P1(:,trialGroups==cond),2);
    clusSpikePeak_P2_condavg(:,cond) = mean(clusSpikePeak_P2(:,trialGroups==cond),2);
    clusSpikeAUC_P1_condavg(:,cond) = mean(clusSpikeAUC_P1(:,trialGroups==cond),2);
    clusSpikeAUC_P2_condavg(:,cond) = mean(clusSpikeAUC_P2(:,trialGroups==cond),2);
end



%colors to use (have >= highest number of units on a single channel 
colors = colormap(turbo(5));

%line styles to use for each condition group (should match condGroups size)
lstyles = {'-','--'};



figure()
sgtitle('Peak Spike Rate Phase 1')
for loc = 1:64
    loc_posis = chanDepths_full(chanDepths_full(:,3)==loc,[1 2]);
    exists = ismember(chanDepths(:,1), loc_posis(1)) & ismember(chanDepths(:,2), loc_posis(2));
    subplot(8,8,loc)
    hold on
    if sum(exists) == 1
        if sum(clusChan == find(exists))>0
        for chunit = 1:length(clusChan(clusChan == find(exists)))
           uniti = find(clusChan == find(exists));
           uniti =uniti(chunit);
           for grp = 1:size(condGroups,1)
           plot(clusSpikePeak_P1_condavg(uniti,condGroups{grp}),'Marker','.','MarkerSize',24,'LineStyle',lstyles{grp},'Color',colors(chunit,:));
           end
        end
        end   
    end
   
end
hold off




figure()
sgtitle('Peak Spike Rate Phase 2')
for loc = 1:64
    loc_posis = chanDepths_full(chanDepths_full(:,3)==loc,[1 2]);
    exists = ismember(chanDepths(:,1), loc_posis(1)) & ismember(chanDepths(:,2), loc_posis(2));
    subplot(8,8,loc)
    hold on
    if sum(exists) == 1
        if sum(clusChan == find(exists))>0
        for chunit = 1:length(clusChan(clusChan == find(exists)))
           uniti = find(clusChan == find(exists));
           uniti =uniti(chunit);
           for grp = 1:size(condGroups,1)
           plot(clusSpikePeak_P2_condavg(uniti,condGroups{grp}),'Marker','.','MarkerSize',24,'LineStyle',lstyles{grp},'Color',colors(chunit,:));
           end
        end
        end   
    end
   
end
hold off


figure()
sgtitle('Spiking AUC Phase 1')
for loc = 1:64
    loc_posis = chanDepths_full(chanDepths_full(:,3)==loc,[1 2]);
    exists = ismember(chanDepths(:,1), loc_posis(1)) & ismember(chanDepths(:,2), loc_posis(2));
    subplot(8,8,loc)
    hold on
    if sum(exists) == 1
        if sum(clusChan == find(exists))>0
        for chunit = 1:length(clusChan(clusChan == find(exists)))
           uniti = find(clusChan == find(exists));
           uniti =uniti(chunit);
           for grp = 1:size(condGroups,1)
           plot(clusSpikeAUC_P1_condavg(uniti,condGroups{grp}),'Marker','.','MarkerSize',24,'LineStyle',lstyles{grp},'Color',colors(chunit,:));
           end
        end
        end   
    end
   
end
hold off




figure()
sgtitle('Spiking AUC Phase 2')
for loc = 1:64
    loc_posis = chanDepths_full(chanDepths_full(:,3)==loc,[1 2]);
    exists = ismember(chanDepths(:,1), loc_posis(1)) & ismember(chanDepths(:,2), loc_posis(2));
    subplot(8,8,loc)
    hold on
    if sum(exists) == 1
        if sum(clusChan == find(exists))>0
        for chunit = 1:length(clusChan(clusChan == find(exists)))
           uniti = find(clusChan == find(exists));
           uniti =uniti(chunit);
           for grp = 1:size(condGroups,1)
           plot(clusSpikeAUC_P2_condavg(uniti,condGroups{grp}),'Marker','.','MarkerSize',24,'LineStyle',lstyles{grp},'Color',colors(chunit,:));
           end
        end
        end   
    end
   
end
hold off

%% pairwise correlation by grouping
% for i = 1:length(clusChan)
%     clusDepths(i,:) = chanDepths(clusChan(i),2);
%     clusWidths(i,:) = templateDuration(table2array(clusGroups_good(i,1)),1);
% end
% [B,order] = sort(clusWidths);
% 
% 
% %straighten out the data into one nice line
% for cond = 1:size(conditionInfo,1)
%     clusCorr_P1(cond,:,:) = corr(reshape(allba(:,trialGroups==cond,P1wind),size(allba,1),[])');
%     clusCorr_P2(cond,:,:) = corr(reshape(allba(:,trialGroups==cond,P2wind),size(allba,1),[])');
% end
% 
% figure()
% for grp = 1:size(condGroups,1)
%     for cond = 1:length(condGroups{grp})
%         subplot(size(condGroups,1),length(condGroups{grp}), cond+(length(condGroups{grp})*(grp-1)))
%         heatmap(squeeze(clusCorr_P1(condGroups{grp}(cond),order,order)),'ColorLimits',[0 .05],'MissingDataColor',[1,1,1])
%     end
% end
% 
% 
% 
% figure()
% for grp = 1:size(condGroups,1)
%     for cond = 1:length(condGroups{grp})
%         subplot(size(condGroups,1),length(condGroups{grp}), cond+(length(condGroups{grp})*(grp-1)))
%         heatmap(squeeze(clusCorr_P2(condGroups{grp}(cond),order,order)),'ColorLimits',[0 .05],'MissingDataColor',[1,1,1])
%     end
% end
% 
% %figure()
% %for grp = 1:size(condGroups,1)
% %    for cond = 1:length(condGroups{grp})
% %        subplot(size(condGroups,1),length(condGroups{grp}), cond+(length(condGroups{grp})*(grp-1)))
% %        heatmap(squeeze(clusCorr_P1(condGroups{grp}(cond),:,:)),'ColorLimits',[0 .25])
% %    end
% %end
% 
% %% 
% for i = 1:length(clusChan)
%     clusDepths(i,:) = chanDepths(clusChan(i),2);
%     clusWidths(i,:) = templateDuration(table2array(clusGroups_good(i,1)),1);
% end
% [B,order] = sort(clusWidths);
% %
% 
% figure()
% sgtitle('Response Phase 1 Unit Correlation Diff from Light - LightWhisker')
% %for grp = 1:size(condGroups,1)
%     for cond = 1:length(condGroups{grp})
%         subplot(1,length(condGroups{1}), cond)
%         heatmap(squeeze(clusCorr_P1(condGroups{2}(cond),order,order)-clusCorr_P1(condGroups{1}(cond),order,order)),'ColorLimits',[-.15 .15],'MissingDataColor',[1,1,1])
%         colormap(slanCM('bwr'))
%     end
% 
% figure()
% sgtitle('Response Phase 2 Unit Correlation Diff from Light - LightWhisker')
% %for grp = 1:size(condGroups,1)
%     for cond = 1:length(condGroups{grp})
%         subplot(1,length(condGroups{1}), cond)
%         heatmap(squeeze(clusCorr_P2(condGroups{2}(cond),order,order)-clusCorr_P2(condGroups{1}(cond),order,order)),'ColorLimits',[-.15 .15],'MissingDataColor',[1,1,1])
%         colormap(slanCM('bwr'))
%     end
% %end
% 
% % %% quick cluster of waveforms
% % 
% % clusDuration = templateDuration(clusGroups_good.cluster_id);
% % clusAmplitude = tempAmps(clusGroups_good.cluster_id);
% % 
% % figure()
% % scatter(clusDuration,clusAmplitude)
% % 
% % waveinfo = cat(2,clusDuration,clusAmplitude);
% % 
% % idx = kmeans(waveinfo,3);
% % 
% % figure()
% % plot(clusDuration(idx==1),clusAmplitude(idx==1),'r.','MarkerSize',12)
% % hold on
% % plot(clusDuration(idx==2),clusAmplitude(idx==2),'b.','MarkerSize',12)
% % plot(clusDuration(idx==3),clusAmplitude(idx==3),'g.','MarkerSize',12)
% % 
% % 
% % %% better cluster using all
% % tempmetrics = metrics_good(:,14:end);
% % tempmetrics_use = tempmetrics(:,sum(isnan(table2array(tempmetrics)),1)==0);
% % [coeff,score,latent,tsquared,explained,mu] = pca(table2array(tempmetrics_use));
% % 
% % figure();
% % bar(explained)
% % gscatter
% % figure();
% % scatter3(score(:,1),score(:,2),score(:,3),'filled')
% % 
% % temp_pcakmeans = kmeans(score(:,1:2),2);
% % figure();
% % scatter(score(:,1),score(:,2),ones(length(temp_pcakmeans),1)*20,temp_pcakmeans,'filled')
% % 
% % 
% % 
% % waveinfo = cat(2,tempmetrics_use.peak_to_trough_duration, tempmetrics_use.trough_half_width, tempmetrics_use.recovery_slope);
% % 
% % idx = kmeans(waveinfo(:,1:2),2);
% % 
% % figure()
% % %scatter3(waveinfo(:,1),waveinfo(:,2),waveinfo(:,3),ones(length(idx),1)*20,idx,'filled')
% % scatter(waveinfo(:,1),waveinfo(:,2),ones(length(idx),1)*20,idx,'filled')
% % 
% % plot(clusDuration(idx==1),clusAmplitude(idx==1),'r.','MarkerSize',12)
% % hold on
% % plot(clusDuration(idx==2),clusAmplitude(idx==2),'b.','MarkerSize',12)
% % plot(clusDuration(idx==3),clusAmplitude(idx==3),'g.','MarkerSize',12)

%% now get power spectrum


fs = 1000;
movingwin = 500; %in ms
pad = zeros(1+(movingwin/2),1);

unit_tfspec = [];

for uniti = 1:2%size(unit_resps,1)
    disp(num2str(uniti))

    for tr = 1:size(unit_resps,2)
      [P, f, t] = spectrogram(cat(1,pad,squeeze(unit_resps(uniti,tr,:)),pad),movingwin, movingwin-1, movingwin*2,fs,"reassigned","onesided");
      unit_tfspec(uniti,tr,:,:) = abs(P(2:152,3:end-1)).^2;
    end

end

basesub_power = [];
basediv_power = [];
basedB_power = [];

%baselining
for uniti = 1:size(unit_tfspec,1)
    disp(num2str(uniti))

    for tr = 1:size(unit_tfspec,2)
    
    baseline = repmat(squeeze(mean(unit_tfspec(uniti,tr,:,2000:2999),4)),1,size(unit_tfspec,4));
    basesub_power(uniti,tr,:,:) = squeeze(unit_tfspec(uniti,tr,:,:))-baseline;
    % basediv_power(uniti,tr,:,:) = squeeze(unit_tfspec(uniti,tr,:,:))./baseline;
    % basedB_power(uniti,tr,:,:) = 10*log10(squeeze(unit_tfspec(uniti,tr,:,:))./baseline);
 
    end
end


%% plot time-frequency means for a selected condition
condition = 1;

%get mean response

basesub_power_cmean = squeeze(mean(basesub_power(:,trialGroups == condition,:,:),2));
% basediv_power_cmean = squeeze(mean(basediv_power(:,trialGroups == condition,:,:),2));
% basedB_power_cmean = squeeze(mean(basedB_power(:,trialGroups == condition,:,:),2));

figure();
sgtitle(['All Units Mean Frequency Power' cell2mat(table2array(conditionInfo(condition,"Conditions"))) ' Condition'])
for uniti = 1:size(unit_resps,1)
subplot(1,2,uniti)
contour(squeeze(basesub_power_cmean(uniti,:,:)),'fill', 50)
title(['Unit ' num2str(clusGroups_good.cluster_id(uniti))])
xline(3000,'r');
clim([0 5])
end


%% plot time-frequency means for all conditions for a selected unit
unitchk = 0; %unit number, not index

figure();
sgtitle(['Units Mean Frequency Power' cell2mat(table2array(conditionInfo(condition,"Conditions"))) ' Condition'])
for condi = 1:8%size(unit_resps,1)

    basesub_power_cmean = squeeze(mean(basesub_power(clusGroups_good.cluster_id==unitchk,trialGroups == condi,:,:),2));

    subplot(1,8,condi)
    contour(basesub_power_cmean,'fill', 50)
    title(['Unit ' num2str(clusGroups_good.cluster_id(clusGroups_good.cluster_id==unitchk))])
    xline(3000,'r');
    clim([0 5])

end


%% Make a scatter plot to compare modulation by light intensity vs. Whisker pairing

%make a condition matrix (rows denote one condition variable, columns a
%second
condmat = [2, 4, 6, 8; 
           3, 5, 7, 9];

%subtract across rows
for i = 1:size(condmat,2)-1
    L_eff_P1(:,i) = abs(clusSpikeAUC_P1_condavg(:,condmat(1,i))-clusSpikeAUC_P1_condavg(:,condmat(1,i+1)));
    L_eff_P2(:,i) = abs(clusSpikeAUC_P2_condavg(:,condmat(1,i))-clusSpikeAUC_P2_condavg(:,condmat(1,i+1)));
end

%subtract across columns
for i = 1:size(condmat,2)
    W_eff_P1(:,i) = abs(clusSpikeAUC_P1_condavg(:,condmat(1,i))-clusSpikeAUC_P1_condavg(:,condmat(2,i)));
    W_eff_P2(:,i) = abs(clusSpikeAUC_P2_condavg(:,condmat(1,i))-clusSpikeAUC_P2_condavg(:,condmat(2,i)));
end

%get means
L_eff_P1_avg = mean(L_eff_P1,2)/max(mean(L_eff_P1,2));
L_eff_P2_avg = mean(L_eff_P2,2)/max(mean(L_eff_P2,2));
W_eff_P1_avg = mean(W_eff_P1,2)/max(mean(W_eff_P1,2));
W_eff_P2_avg = mean(W_eff_P2,2)/max(mean(W_eff_P2,2));


%make color variables
for i = 1:size(clusChan,1)
    depth(i) = chanDepths(clusChan(i),2);
end
for i = 1:size(clusChan,1)
    shank(i) = chanDepths(clusChan(i),1);
end
peaktrough_dur = metrics_good.peak_to_trough_duration;
trough_width = metrics_good.trough_half_width;


%choose color variable
colordat = trough_width;
sizedat = ones(length(colordat),1)*20;


%observe
figure()
sgtitle("Unit Phase 1 Response Modulation, Light Change vs. Whisker Addition")
scatter(L_eff_P1_avg,W_eff_P1_avg,sizedat,colordat,'filled')
ylabel('Mean Change Across Light Intensities')
xlabel('Mean Change when Light Paired with Whisker')
line([0 max(L_eff_P1_avg)],[0 max(W_eff_P1_avg)])


figure()
sgtitle("Unit Phase 2 Response Modulation, Light Change vs. Whisker Addition")
scatter(L_eff_P2_avg,W_eff_P2_avg,sizedat,colordat,'filled')
ylabel('Mean Change Across Light Intensities')
xlabel('Mean Change when Light Paired with Whisker')
line([0 max(L_eff_P2_avg)],[0 max(W_eff_P2_avg)])

%% Cool cool, now save that stuff to combine with other animals or data later
for i = 1:size(clusChan,1)
    depth(i) = chanDepths(clusChan(i),2);
end

for i = 1:length(LFPstimFiles)
 fpiece =  [extractBefore(LFPstimFiles{i},'-LFP.mat') '_TF_results.mat'];
 fpiece = replace(fpiece,"LFP", "TF");
 TFfilenames{i} = fpiece;
end

useful_unit_info.unit_ids = clusInfo.cluster_id(clusInfo.group == "good");
useful_unit_info.waveforms = waveforms(clusInfo.group == "good",:);
useful_unit_info.sortingchan_ids = clusChan;
useful_unit_info.probechan_ids = clusChan_probe;
useful_unit_info.unit_depths = depth;
useful_unit_info.computed_unit_metrics = metrics_good;
useful_unit_info.animal_id = animal;
useful_unit_info.animal_age = age;
useful_unit_info.condition_info = conditionInfo;
useful_unit_info.phy_dir = PhyDir;
useful_unit_info.assoc_lfpFiles = LFPstimFiles;
useful_unit_info.assoc_tfFiles = TFfilenames;
useful_unit_info.brain_area = region;
useful_unit_info.trial_window = datwind;
useful_unit_info.spiketimes_bytrial = unit_resps;
useful_unit_info.trialcondition_index = trialGroups;
%useful_unit_info.tfresponse_bytrial = unit_tfspec;      


savdir = ['E:\Roy\SpikingSorting_Data\' animal '\SortingResults_forMatlab'];

if ~isfolder(savdir)
    mkdir(savdir)
end

save(fullfile([savdir '\' region '_sortedUnits']),"useful_unit_info",'-v7.3')

