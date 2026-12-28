% NNx_SummaryPlots_run.m
%
% Description: One place to make every plot from the summary table (the csv written by
%   NNx_SummaryAnalysis_MultiMouse_allChannels.m). Each %% section sets up and calls one plotting
%   function in Functions\Plotting. The sections are NOT meant to be run top to bottom:
%   run the Setup section first (loads the table), then run only the section(s) you want
%   (Ctrl+Enter in the section). Each section has its own little input block at its top.
%   In those blocks, [] means "ask me in a dialog" (not "" - an empty string is not empty to Matlab).
%   Nothing here saves anything, except the functions that have their own save_png option.
%
% Inputs:
%   User-set config (Setup section):
%     use_tableres (0/1) - 1 = use tableres already in the workspace (straight from the summary
%       script) instead of loading csvs
%     csv_directory (char) - folder with the summary csvs
%   Dialog (Setup section, when use_tableres = 0):
%     csvfiles (cell array of char, 1 x nFiles) - full paths of the csv(s) picked from a list of
%       every .csv in csv_directory; loaded and stacked
%     probeinfo_directory (char) - folder with <animal>-ProbeInfo.mat (probe-label section)
%   <csv_directory>\<csvfiles> - tableres from NNx_SummaryAnalysis_MultiMouse_allChannels.m, one row per
%     good trial x channel. Columns used by the plotting functions:
%       Animal_Name, Condition_Name, Region (text), Channel_ID (double)
%       Chan_Shank, Chan_Depth, ShankRank_<score> (double) - from the summary script's label section
%       measure columns named <P1|P2|All>_<LFP|MUA|TF>... (double) - the plotted features
%     Several csvs are stacked into one table, so they must have the same columns
%   <probeinfo_directory>\<animal>-ProbeInfo.mat - ProbeInfo (.Areas, .ProbeMaps, .Ch_Remove,
%     .ShankLabels, .ChanLabels); the plotting functions read it themselves (see their headers)
%
% Outputs (workspace, one set per section so sections don't overwrite each other):
%   summaryTable (table) - the loaded / stacked summary table
%   figs_labels (struct) - NNx_plotProbeLabels figures, one field per mouse
%   figs_LWint (figure handles) - NNx_plotLWIntensityCompare
%   figs_paired (figure handles) - NNx_plotPairedCond_intensitycompare
%   figs_LWint_multi, data_LWint_multi - NNx_plotLWIntensityCompare_multianimal
%   figs_LWpool, data_LWpool - NNx_plotLWIntensityCompare_multianimal, pooled box figure only
%     (per-animal values in data_LWpool(f).pooled)
%   figs_LWTTX, data_LWTTX - NNx_plotLWTTXCompare_multianimal
%   figs_shankprof, data_shankprof - NNx_plotRankedShankProfile
%   figs_shankrowprof, data_shankrowprof - NNx_plotRankedShankRows
%   (data_* struct fields: see each function's header)
%
% Dependencies: NNx_SummaryAnalysis_MultiMouse_allChannels.m (makes the csv, including its section that
%   adds Chan_Shank / Chan_Depth / ShankRank_<score>); the plotting functions in Functions\Plotting
%   (that folder must be on the Matlab path); NNx_editProbeInfo_ChLabel_SponData.m /
%   NNx_editProbeInfo_ChLabel_StimData.m (labels in ProbeInfo).



%% Setup: Load the Summary Table (ALWAYS RUN THIS FIRST)

%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY
%THERE ARE VARIABLES IN THIS SECTION THAT YOU MUST MODIFY

%Is the table still in the workspace from the summary script?
use_tableres = 0;
    % 0 = load the csv(s) below
    % 1 = use tableres from the workspace

%Where are the summary csvs?
csv_directory = 'E:\Roy\Processed Silicon Probe Data\BundledAnimalData\csvfiles_forR';

%Which csv(s)? you pick them from a list of the csvs in csv_directory when this section runs
%(more than one gets stacked into one table, so they need the same columns)
%typed file names replaced by the list dialog below, so nobody has to type them:
% csvfiles = {'LvsLW_variedIntensity_n4.csv'};
%     % {} = pick them in a file dialog
%     % e.g. {'LvsLW_variedIntensity_n4.csv','LvsLW_TTXtreatmentS1_n3.csv'}

%Where are the ProbeInfo files? (only the probe-label section uses this)
probeinfo_directory = 'E:\Roy\Processed Silicon Probe Data\ProbeInfo';

%%%nothing else to fill in%%%

if use_tableres == 1
    summaryTable = tableres; %the table straight from NNx_SummaryAnalysis_MultiMouse_allChannels.m
else
    %replaced by the list dialog below (no typed file names anymore):
    % if isempty(csvfiles) == true
    %     csvfiles = uipickfiles('FilterSpec',csv_directory); %full paths of the picked csvs
    % else
    %     for i = 1:numel(csvfiles)
    %         csvfiles{i} = fullfile(csv_directory, csvfiles{i}); %file name -> full path
    %     end
    % end

    %list every csv in the folder and let the user pick one or more
    csvlist = dir(fullfile(csv_directory,'*.csv')); %all csvs in csv_directory
    csvnames = {csvlist.name}; %cell {1 x number of csvs} of file names
    [sel, ok] = listdlg('ListString',csvnames,'SelectionMode','multiple','ListSize',[400 300], ...
        'Name','Pick summary csv(s)','PromptString','Which csv(s)? (ctrl+click for more than one)');
    if ok == 0
        error('No csv picked - rerun the Setup section and pick at least one')
    end
    csvfiles = fullfile(csv_directory, csvnames(sel)); %cell {1 x picked csvs} of full paths

    summaryTable = table();
    for i = 1:numel(csvfiles)
        summaryTable = cat(1, summaryTable, readtable(csvfiles{i},'TextType','string')); %stack csv i under the others
    end
end
disp(['Setup: summary table loaded, ' num2str(height(summaryTable)) ' rows from ' num2str(numel(unique(summaryTable.Animal_Name))) ' animals'])




%Everything below is one plot type per section. Run only the ones you want.



%% Data Visualization: Probe activity labels, single animals (NNx_plotProbeLabels)
%one figure per label and mouse: shank scores on top, channel-score heatmap (ProbeMaps layout) below
%doesn't need the summary table, just ProbeInfo

%Who is the data?
mice = {"20261011-p11"};

%Which brain area per mouse? (picks the probe: must match one entry of that mouse's ProbeInfo.Areas)
region = {"V1"};

%Which labels?
labelnames = strings(1,0);
    % strings(1,0) = every label found for that probe
    % e.g. ["SponActivity","LightOnly_mixedIntensity"]

figs_labels = struct();
for m = 1:numel(mice)
    prbinfo = load(fullfile(probeinfo_directory, [char(mice{m}) '-ProbeInfo.mat']),'ProbeInfo');
    prb = find(strcmp(prbinfo.ProbeInfo.Areas, region{m})); %probe whose area matches the region
    figs_labels.(matlab.lang.makeValidName(char(mice{m}))) = NNx_plotProbeLabels(prbinfo.ProbeInfo, prb, labelnames);
end
clear prbinfo



%% Data Visualization: L vs LW across light intensities, one animal (NNx_plotLWIntensityCompare)
%one figure per feature: activity labels on top, then L, LW and LW - L channel maps for 4, 8, 12, 15 uW

%Who is the data? (as in the Animal_Name column)
animal = "20261127-p11_1";

%Which region? (as in the Region column, or a probe number)
region_LWint = []; %int stands for intensities
    % [] = pick in a dialog

%Which features? (measure columns, one figure each)
features_LWint = [];
    % [] = pick in a dialog
    % e.g. ["All_MUAAUC","P1_LFPmin"]

%Which two stimulus labels in the top row (columns 2 and 3)?
stimlabels_LWint = [];
    % [] = pick in two dialogs (light only and whisker only pre-selected)

%Star channels where LW and L differ? (Wilcoxon rank-sum, FDR)
do_stats_LWint = 1;
    % 0 = no stats
    % 1 = test and star

%Save the figures as PNGs? (asks about the folder if it already exists)
save_png_LWint = 0;
    % 0 = just show them
    % 1 = also save

figs_LWint = NNx_plotLWIntensityCompare(animal, summaryTable, region_LWint, features_LWint, ...
    stimlabels_LWint, do_stats_LWint, save_png_LWint);



%% Data Visualization: Paired conditions, you pick the rows, one animal (NNx_plotPairedCond_intensitycompare)
%same figure as the L vs LW section above, but each row is a condition pair you choose:
%light intensities, light positions, whisker intensities, whatever is in the Condition_Name column
%one figure per feature: activity labels on top, then condition A, condition B and B - A channel maps per row

%Who is the data? (as in the Animal_Name column)
animal_paired = "20261201-p10";

%Which region? (as in the Region column, or a probe number)
region_paired = [];
    % [] = pick in a dialog

%Which condition pairs? one row of the figure per pair, top to bottom: [column 1 (A), column 2 (B)]
condpairs_paired = ["L_8"  "LW_8"];
                    % "L_8_TTX" "LW_8_TTX";
                    % "W"   "W_TTX"
                    % "L_8" "L_8_TTX";
                    % "LW_8" "LW_8_TTX"];
    % [] = pick in dialogs: one pair at a time (A, then B), then set the order of the pairs
    % e.g. ["L_4" "LW_4"; "L_8" "LW_8"; "L_12" "LW_12"; "L_15" "LW_15"]  (light intensities)
    % names must match Condition_Name exactly, or that tile is a black "No Data"

%Which features? (measure columns, one figure each)
features_paired = [];
    % [] = pick in a dialog
    % e.g. ["All_MUAAUC","P1_LFPmin"]

%Which two stimulus labels in the top row (columns 2 and 3)?
stimlabels_paired = [];
    % [] = pick in two dialogs (light only and whisker only pre-selected)

%Star channels where B and A differ? (Wilcoxon rank-sum, FDR)
do_stats_paired = 0;
    % 0 = no stats
    % 1 = test and star

%Save the figures as PNGs? (asks about the folder if it already exists)
save_png_paired = 1;
    % 0 = just show them
    % 1 = also save

%What do you call this comparison? (goes in the titles and the save folder / file names)
comparename_paired = ['Condition Compare'];
    % [] = built from the condition names (L_* vs LW_* -> "LvsLW"), or "PairedCond"
    % e.g. "LvsLW_position"

figs_paired = NNx_plotPairedCond_intensitycompare(animal_paired, summaryTable, region_paired, condpairs_paired, ...
    features_paired, stimlabels_paired, do_stats_paired, save_png_paired, comparename_paired);



%% Data Visualization: L vs LW across light intensities, multi-animal (NNx_plotLWIntensityCompare_multianimal)
%one figure per feature: shanks of each animal re-centred on its top shank for alignlabel,
%labels on top, then L, LW and LW - L heatmaps (shank x depth) for 4, 8, 12, 15 uW

%Who is the data? (Animal_Name values)
animals_LWint_multi = [];
    % [] = pick in a dialog
    % e.g. ["20260423-p12","20260425-p14"]

%Which region?
region_LWint_multi = [];
    % [] = the only region of those animals, or a dialog

%Which features?
features_LWint_multi = [];
    % [] = pick in a dialog

%Which two stimulus labels in the top row (columns 2 and 3)?
stimlabels_LWint_multi = ["Light","Whisker"];

%Which label's top shank is the centre column?
alignlabel_LWint_multi = "Light";

%Star cells where LW and L differ? (paired t-test across animals, at least 3 animals, FDR)
do_stats_LWint_multi = 1;
    % 0 = no stats
    % 1 = test and star

%Draw the stretched row lines on the L / LW heatmaps?
rowlines_LWint_multi = 1;
    % 0 = plain heatmaps
    % 1 = row lines

%Only keep some trials? ("<column> <op> <value>", all combined with AND)
trialfilter_LWint_multi = [];
    % [] = keep everything
    % e.g. ["P1_MUAAUC > 100"]

%Save the figures as PNGs (+ a txt with the run info)? (asks for the file name)
save_png_LWint_multi = 0;
    % 0 = just show them
    % 1 = also save

[figs_LWint_multi, data_LWint_multi] = NNx_plotLWIntensityCompare_multianimal(animals_LWint_multi, summaryTable, ...
    region_LWint_multi, features_LWint_multi, stimlabels_LWint_multi, do_stats_LWint_multi, ...
    save_png_LWint_multi, alignlabel_LWint_multi, rowlines_LWint_multi, trialfilter_LWint_multi);



%% Data Visualization: Conditions A vs B, channels pooled, multi-animal (NNx_plotLWIntensityCompare_multianimal)
%one figure per feature: one box per condition, in the A | B pairs you pick (e.g. L_8 LW_8 | L_15 LW_15), instead of a map per channel
%same channels as the heatmaps above: the 5 shanks around each animal's top alignlabel shank x the top 3 channels
%each animal's value: channels averaged within each trial, then trials averaged (channels -> trials -> animals)
%box = spread over animals, grey line = one animal's A and B; works from tableres or the csvs picked in Setup

%Who is the data? (Animal_Name values)
animals_LWpool = [];
    % [] = pick in a dialog
    % e.g. ["20260423-p12","20260425-p14"]

%Which region?
region_LWpool = [];
    % [] = the only region of those animals, or a dialog

%Which conditions should I compare? a list of A's and a list of B's (as in the Condition_Name column)
%1st A is paired with 1st B, 2nd with 2nd, ... so both lists need the same number of conditions
condA_LWpool = [];
condB_LWpool = [];
    % both [] = pick in dialogs: one pair at a time (A, then B), then set the order of the pairs
    % e.g. condA = ["L_8" "L_15"] and condB = ["LW_8" "LW_15"]
    % all intensities: ["L_4" "L_8" "L_12" "L_15"] and ["LW_4" "LW_8" "LW_12" "LW_15"]

%Which features? (one figure each)
features_LWpool = [];
    % [] = pick in a dialog
    % e.g. ["All_MUAAUC","P1_LFPmin"]

%Which label's top shank is the centre of the channel window? (light-responding shanks by default)
alignlabel_LWpool = "Light";
    % must be a ShankRank_<label> column of the table

%Star the pairs where B and A differ? (paired t-test across animals, at least 3 animals, raw p)
do_stats_LWpool = 1;
    % 0 = no stats
    % 1 = test and star (p values in data_LWpool(f).pooled.p and the saved txt)

%Only keep some trials? ("<column> <op> <value>", all combined with AND)
trialfilter_LWpool = [];
    % [] = keep everything
    % e.g. ["P1_MUAAUC > 100"]

%Save the figures as PNGs (+ a txt with the run info)? (asks for the file name; files end in _pooled)
save_png_LWpool = 0;
    % 0 = just show them
    % 1 = also save

%pooled = 2: only the pooled box figure (no heatmaps); stimlabels and rowlines ([]) are heatmap-only
[figs_LWpool, data_LWpool] = NNx_plotLWIntensityCompare_multianimal(animals_LWpool, summaryTable, ...
    region_LWpool, features_LWpool, [], do_stats_LWpool, save_png_LWpool, alignlabel_LWpool, [], ...
    trialfilter_LWpool, 2, condA_LWpool, condB_LWpool);



%% Data Visualization: paired conditions, multi-animal (NNx_plotPairedCond_intensitycompare_multianimal)
%like the section above, but you pick the condition pairs: shanks of each animal re-centred on its
%top shank for alignlabel (+/- 2 shanks), labels on top, then A, B and B - A heatmaps (shank x depth) per pair

%Who is the data? (Animal_Name values)
animals_paired_multi = [];
    % [] = pick in a dialog
    % e.g. ["20260423-p12","20260425-p14"]

%Which region?
region_paired_multi = [];
    % [] = the only region of those animals, or a dialog

%Which condition pairs? one row of the figure per pair, top to bottom: [column 1 (A), column 2 (B)]
condpairs_paired_multi = [];
    % [] = pick in dialogs: one pair at a time (A, then B), then set the order of the pairs
    % e.g. ["L_4" "LW_4"; "L_8" "LW_8"; "L_12" "LW_12"; "L_15" "LW_15"]  (light intensities)
    % names must match Condition_Name exactly, or that tile is a black "No Data"

%Which features?
features_paired_multi = [];
    % [] = pick in a dialog

%Which two stimulus labels in the top row (columns 2 and 3)?
stimlabels_paired_multi = ["Light","Whisker"];

%Which label's top shank is the centre column?
alignlabel_paired_multi = "Light";

%Star cells where B and A differ? (paired t-test across animals, at least 3 animals, FDR)
do_stats_paired_multi = 1;
    % 0 = no stats
    % 1 = test and star

%Draw the stretched row lines on the A / B heatmaps?
rowlines_paired_multi = 1;
    % 0 = plain heatmaps
    % 1 = row lines

%Only keep some trials? ("<column> <op> <value>", all combined with AND)
trialfilter_paired_multi = ["P1_MUAAUC > 100"];
    % [] = keep everything
    % e.g. ["P1_MUAAUC > 100"]

%Save the figures as PNGs (+ a txt with the run info)? (asks for the file name)
save_png_paired_multi = 1;
    % 0 = just show them
    % 1 = also save

%What do you call this comparison? (goes in the titles and the default file name)
comparename_paired_multi = [];
    % [] = built from the condition names (L_* vs LW_* -> "LvsLW"), or "PairedCond"

[figs_paired_multi, data_paired_multi] = NNx_plotPairedCond_intensitycompare_multianimal(animals_paired_multi, summaryTable, ...
    region_paired_multi, condpairs_paired_multi, features_paired_multi, stimlabels_paired_multi, do_stats_paired_multi, ...
    save_png_paired_multi, comparename_paired_multi, alignlabel_paired_multi, rowlines_paired_multi, trialfilter_paired_multi);



%% Data Visualization: L vs LW before and with TTX, multi-animal (NNx_plotLWTTXCompare_multianimal)
%one figure per feature: same alignment as above, then L_8 / LW_8 before and with TTX, their ratios
%and ratio comparisons. The table needs the L_8, LW_8, L_8_TTX, LW_8_TTX conditions

%Who is the data? (Animal_Name values)
animals_LWTTX = [];
    % [] = pick in a dialog

%Which region?
region_LWTTX = [];
    % [] = the only region of those animals, or a dialog

%Which features?
features_LWTTX = [];
    % [] = pick in a dialog

%Which two stimulus labels in the top row (columns 2 and 3)?
stimlabels_LWTTX = ["LightOnly","WhiskerOnly"];

%Which label's top shank is the centre column?
alignlabel_LWTTX = [];
    % [] = pick in a dialog (LightOnly pre-selected)

%Test the ratio tiles and ratio comparisons?
do_stats_LWTTX = 1;
    % 0 = no stats
    % 1 = test and star

%Draw the stretched row lines on the single-condition heatmaps?
rowlines_LWTTX = 1;
    % 0 = plain heatmaps
    % 1 = row lines

%Only keep some trials?
trialfilter_LWTTX = [];
    % [] = keep everything
    % e.g. ["P1_MUAAUC > 100"]

%Save the figures as PNGs (+ a txt with the run info)?
save_png_LWTTX = 0;
    % 0 = just show them
    % 1 = also save

[figs_LWTTX, data_LWTTX] = NNx_plotLWTTXCompare_multianimal(animals_LWTTX, summaryTable, region_LWTTX, features_LWTTX, ...
    stimlabels_LWTTX, do_stats_LWTTX, save_png_LWTTX, alignlabel_LWTTX, rowlines_LWTTX, trialfilter_LWTTX);



%% Data Visualization: Ranked shank profile, multi-animal (NNx_plotRankedShankProfile)
%one figure per feature: per-animal line plots across the 5 shanks around each animal's top shank
%(+ normalized version), and heatmaps of condA (or condB - condA)

%Who is the data? (Animal_Name values)
animals_shankprof = [];
    % [] = pick in a dialog

%Main condition (Condition_Name)
condA_shankprof = [];
    % [] = pick in a dialog
    % e.g. "L_8"

%Comparison condition (heatmap becomes B - A, dashed B lines)
condB_shankprof = [];
    % [] = no comparison
    % e.g. "LW_8"

%Which shank ranking re-centres the shanks? (ShankRank_<score>, prefix optional)
rankfield_shankprof = [];
    % [] = pick in a dialog
    % e.g. "SponActivity"

%Which features?
features_shankprof = [];
    % [] = pick in a dialog

%Which region?
region_shankprof = [];
    % [] = the only region of those animals, or a dialog

%Only keep some trials?
trialfilter_shankprof = [];
    % [] = keep everything
    % e.g. ["P1_MUAAUC > 100"]

%Star cells where A and B differ? (only with condB)
do_stats_shankprof = 0;
    % 0 = no stats
    % 1 = test and star

%What should the normalized line plot be normalized to?
normto_shankprof = 3;
    % 1-5 = that column (3 = top shank, 1/2 = -2/-1, 4/5 = +1/+2)
    % "peak" = each line's highest value
    % "none" = no normalized plot

[figs_shankprof, data_shankprof] = NNx_plotRankedShankProfile(summaryTable, animals_shankprof, condA_shankprof, condB_shankprof, ...
    rankfield_shankprof, features_shankprof, region_shankprof, trialfilter_shankprof, do_stats_shankprof, normto_shankprof);



%% Data Visualization: Ranked shank rows, multi-animal (NNx_plotRankedShankRows)
%one figure per feature: shank scores of the ranking label on top, then condA (or condB - condA)
%heatmaps with a normalized line across each row

%Who is the data? (Animal_Name values)
animals_shankrowprof = [];
    % [] = pick in a dialog

%Main condition (Condition_Name)
condA_shankrowprof = [];
    % [] = pick in a dialog
    % e.g. "L_8"

%Comparison condition (heatmap becomes B - A, dashed B row lines)
condB_shankrowprof = [];
    % [] = no comparison
    % e.g. "LW_8"

%Which shank ranking re-centres the shanks? (must also be a ProbeInfo.ShankLabels field)
rankfield_shankrowprof = [];
    % [] = pick in a dialog
    % e.g. "SponActivity"

%Which features?
features_shankrowprof = [];
    % [] = pick in a dialog

%Which region?
region_shankrowprof = [];
    % [] = the only region of those animals, or a dialog

%Only keep some trials?
trialfilter_shankrowprof = [];
    % [] = keep everything
    % e.g. ["P1_MUAAUC > 100"]

%Star cells where A and B differ? (only with condB)
do_stats_shankrowprof = 0;
    % 0 = no stats
    % 1 = test and star

%What should the row lines be normalized to?
normto_shankrowprof = 3;
    % 1-5 = that column (3 = top shank, 1/2 = -2/-1, 4/5 = +1/+2)
    % "peak" = each line's highest value
    % "none" = no row lines

%Divide each animal's shank scores (top plot) by its top shank's score?
scorenorm_shankrowprof = 0;
    % 0 = raw scores
    % 1 = top shank = 1

[figs_shankrowprof, data_shankrowprof] = NNx_plotRankedShankRows(summaryTable, animals_shankrowprof, condA_shankrowprof, condB_shankrowprof, rankfield_shankrowprof, ...
    features_shankrowprof, region_shankrowprof, trialfilter_shankrowprof, do_stats_shankrowprof, normto_shankrowprof, scorenorm_shankrowprof);



%% Data Visualization: Shank distance vs condition difference, multi-animal (NNx_plotShankDistance_ConditionCompare)
%ARCHIVED 2026-11-08: NNx_plotShankDistance_ConditionCompare.m was moved out of the repo (kept in a local
%archive folder, and still in git history), so this section stays off. Old note, in case it comes back:
%will be fixed later - NNx_plotShankDistance_ConditionCompare.m is a script, not a function, and its first
%section still loads its own hardcoded csvs into summaryTable (it would overwrite the one from Setup)
%and its settings section resets everything set here. Until then, open it and run it there:
%   edit NNx_plotShankDistance_ConditionCompare
%
% %How many channels down the alignment peak shank? (rows of the figure)
% maxdepth = 3;
%
% %Which ShankLabels field is spontaneous activity?
% sponlabel = "";
%     % "" = the first field containing "Spon"
%
% %Test condition 2 vs condition 1 at each shank distance? (mixed model, FDR)
% do_stats = true;
%
% %Save the figure as a PNG (+ a txt with the run info)?
% save_png = false;
%
% run('NNx_plotShankDistance_ConditionCompare.m') %uses summaryTable from Setup; dialogs ask for animals, conditions, features
