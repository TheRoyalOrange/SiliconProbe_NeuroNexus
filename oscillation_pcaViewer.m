function fig = oscillation_pcaViewer(results_file)
% oscillation_pcaViewer.m
%
% Description: Opens the events of one PCATest results file in 3D, to turn around and
%   color by different things. Popups pick the component on each axis, the color, and the
%   axis the arrow keys turn around.
%     left / right arrow = turn around the chosen axis
%     up / down arrow    = tilt
%     1 / 2 / 3          = look straight down X / Y / Z
%     r                  = back to the starting view
%     p                  = save this view as a PNG next to the results file
%     mouse drag turns it too, scroll zooms, clicking a point shows which event it is
%
% Inputs:
%   results_file (string) - <animal>-PCATest-<area>.mat of OscillationEvents_PCATest, or
%     PCATest-<area>-allAnimals.mat for all animals together.
%     Fields used:
%       animal, area (string)
%       scores (double, events x components), explained (double, components x 1, %)
%       npc_pa (double) - how many components were kept, only marked in the popups
%       meta (table, events rows) - file, condition, onset_ms (ms from the recording
%         start) and every color_list column
%       ev_row (double, events x 1) - row of eventFeatures
%       settings_pca (struct) - .color_list (cell, n x 2: column of meta, 'cat' or 'num')
%
% Outputs:
%   fig (figure handle)
%   p saves <animal>-PCATest-<area>-view-PC<x>-PC<y>-PC<z>-<color>-<number>.png, a new
%     number every time
%
% Dependencies: OscillationEvents_PCATest.m (makes results_file), Statistics and Machine
%   Learning Toolbox (prctile)
%
% NOTE: rotate3d mode stays off on purpose, it blocks the key presses. The mouse uses the
%   normal axes interactions.

if isfile(results_file) == false
    error(['Results file not found: ' results_file '. Run OscillationEvents_PCATest first'])
end
R = load(results_file,'animal','area','scores','explained','npc_pa','meta','ev_row','settings_pca');
color_list = R.settings_pca.color_list;
npc = size(R.scores,2);
turn = 5; %degrees per key press

%names of the components for the popups
pcnames = cell(1,npc);
for k = 1:npc
    pcnames{k} = sprintf('PC%d (%.0f%%)',k,R.explained(k));
    if k <= R.npc_pa
        pcnames{k} = [pcnames{k} ' kept'];
    end
end

%figure with the popups on the right
fig = figure('Position',[80 80 1250 850],'Name',[R.animal ' ' R.area]);
ax = axes('Parent',fig,'Position',[0.07 0.1 0.6 0.8]);
labels = {'PC on X','PC on Y','PC on Z','color by','arrow keys turn around'};
choices = {pcnames,pcnames,pcnames,color_list(:,1)',{'X','Y','Z'}};
start = [1 min(2,npc) min(3,npc) 1 3];
pop = gobjects(1,5);
for i = 1:5
    ypos = 0.88 - (i-1)*0.075;
    uicontrol(fig,'Style','text','Units','normalized','Position',[0.82 ypos 0.16 0.025],'String',labels{i},'HorizontalAlignment','left');
    pop(i) = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.82 ypos-0.03 0.16 0.03],'String',choices{i},'Value',start(i),'Callback',@popup_changed);
end
uicontrol(fig,'Style','text','Units','normalized','Position',[0.82 0.2 0.17 0.25],'HorizontalAlignment','left', ...
    'String',{'left / right: turn','up / down: tilt','1 / 2 / 3: look down X / Y / Z','r: reset the view','p: save as PNG','','drag to turn, scroll to zoom,','click a point to see which event it is'});
set(fig,'WindowKeyPressFcn',@key_pressed)
draw_events
reset_view


    function popup_changed(src,~)
        cam = {ax.CameraPosition,ax.CameraUpVector};
        if src ~= pop(5)
            draw_events
        end
        if src == pop(4)
            set(ax,'CameraPosition',cam{1},'CameraUpVector',cam{2}) %other color, same view
        elseif src ~= pop(5)
            reset_view
        end
        %a popup that was just used keeps the arrow keys to itself, off and on again gives them back
        set(src,'Enable','off')
        drawnow
        set(src,'Enable','on')
    end


    function draw_events
        cla(ax)
        colorbar(ax,'off')
        legend(ax,'off')
        X = R.scores(:,[pop(1).Value pop(2).Value pop(3).Value]); % [events x 3]
        c = pop(4).Value;
        val = R.meta.(color_list{c,1});
        hold(ax,'on')
        if strcmp(color_list{c,2},'cat') == true
            if iscategorical(val) == false
                val = categorical(val); %numbers stay in number order, 10 comes after 9
            end
            val = removecats(val); %only the ones that are there
            g = double(val);
            gname = categories(val);
            gcol = parula(numel(gname)); %same palette as the numbers, one step per category
            h = scatter3(ax,X(:,1),X(:,2),X(:,3),18,gcol(g,:),'filled');
            hl = gobjects(1,numel(gname)); %empty points for the legend
            for j = 1:numel(gname)
                hl(j) = plot3(ax,NaN,NaN,NaN,'.','Color',gcol(j,:),'MarkerSize',18);
            end
            lg = legend(ax,hl,gname,'Interpreter','none');
            lg.Title.String = strrep(color_list{c,1},'_',' ');
            lg.Position(1:2) = [0.69 0.9 - lg.Position(4)];
        else
            val = double(val);
            h = scatter3(ax,X(:,1),X(:,2),X(:,3),18,val,'filled');
            lims = prctile(val,[2 98]);
            if lims(1) == lims(2)
                lims = lims + [-0.5 0.5];
            end
            clim(ax,lims)
            cb = colorbar(ax,'Position',[0.72 0.3 0.015 0.4]);
            cb.Label.String = strrep(color_list{c,1},'_',' ');
        end
        hold(ax,'off')

        %click on a point = which event is it?
        h.DataTipTemplate.Interpreter = 'none';
        h.DataTipTemplate.DataTipRows = [dataTipTextRow('row in eventFeatures',R.ev_row); dataTipTextRow('file',R.meta.file); ...
            dataTipTextRow('condition',cellstr(R.meta.condition)); dataTipTextRow('onset_ms',R.meta.onset_ms,'%.0f')];
        if ismember('animal',R.meta.Properties.VariableNames) == true %all animals together
            h.DataTipTemplate.DataTipRows = [dataTipTextRow('animal',cellstr(R.meta.animal)); h.DataTipTemplate.DataTipRows];
        end

        %same scale on every axis, with fixed limits so nothing jumps while turning
        lo = min(X,[],1);
        hi = max(X,[],1);
        pad = 0.05*max(hi - lo);
        axis(ax,'equal')
        set(ax,'XLim',[lo(1)-pad hi(1)+pad],'YLim',[lo(2)-pad hi(2)+pad],'ZLim',[lo(3)-pad hi(3)+pad])
        grid(ax,'on')
        xlabel(ax,sprintf('PC%d (%.0f%%)',pop(1).Value,R.explained(pop(1).Value)))
        ylabel(ax,sprintf('PC%d (%.0f%%)',pop(2).Value,R.explained(pop(2).Value)))
        zlabel(ax,sprintf('PC%d (%.0f%%)',pop(3).Value,R.explained(pop(3).Value)))
        title(ax,[R.animal ' ' R.area ', ' num2str(size(X,1)) ' events'],'Interpreter','none')
        set(ax,'FontSize',12)
    end


    function reset_view
        set(ax,'CameraPositionMode','auto','CameraTargetMode','auto','CameraUpVectorMode','auto','CameraViewAngleMode','auto')
        view(ax,3)
        axis(ax,'vis3d') %no stretching while turning
    end


    function key_pressed(~,evt)
        axname = {'x','y','z'};
        d = pop(5).Value; %axis to turn around
        switch evt.Key
            case {'leftarrow','rightarrow'}
                deg = turn;
                if strcmp(evt.Key,'rightarrow') == true
                    deg = -turn;
                end
                sight = ax.CameraTarget - ax.CameraPosition;
                sight = sight/norm(sight);
                if abs(sight(d)) > 0.999
                    camroll(ax,deg*sign(sight(d))) %looking straight down that axis, turning around it = rolling the picture
                else
                    camorbit(ax,deg,0,'data',axname{d})
                end
            case 'uparrow'
                camorbit(ax,0,-turn,'camera')
            case 'downarrow'
                camorbit(ax,0,turn,'camera')
            case {'1','numpad1'}
                look_down([1 0 0],[0 0 1])
            case {'2','numpad2'}
                look_down([0 -1 0],[0 0 1])
            case {'3','numpad3'}
                look_down([0 0 1],[0 1 0])
            case 'r'
                reset_view
            case 'p'
                save_view
        end
    end


    function look_down(from,up)
        %same distance from the middle as now, so the size stays
        dist = norm(ax.CameraPosition - ax.CameraTarget);
        set(ax,'CameraPosition',ax.CameraTarget + from*dist,'CameraUpVector',up)
    end


    function save_view
        base = sprintf('%s-PCATest-%s-view-PC%d-PC%d-PC%d-%s-',R.animal,R.area,pop(1).Value,pop(2).Value,pop(3).Value,color_list{pop(4).Value,1});
        folder = fileparts(results_file);
        n = 1;
        while isfile(fullfile(folder,[base num2str(n) '.png'])) == true
            n = n + 1; %never over an older one
        end
        exportgraphics(ax,fullfile(folder,[base num2str(n) '.png']),'Resolution',200)
        disp(['saved ' base num2str(n) '.png'])
    end

end
