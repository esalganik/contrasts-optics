%% LOAD PROCESSED DATA
close all; clc; clear
scriptDir = fileparts(mfilename('fullpath'));
inputFile = fullfile(scriptDir,'processed','map_forcing_precipitation.mat');
assert(isfile(inputFile),'Run A01_process_map_forcing_precipitation.m first.');
load(inputFile);

%% PLOTTING
% All processing is complete above. This section only constructs the figure.
% Six equal, independent tiles: map, radiation, rain, SIC, snow, and surface water.

close all
figure('Color','w')
set(gcf, 'Units','inches', 'Position',[0.5 1.5 11.5 8.2])

tl = tiledlayout(3,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

lineWidthMain = 1.8;
shadeAlpha = 0.13;
sicContours = 0:5:100;

% -------------------------------------------------------------------------
% (a) Study-area map
% -------------------------------------------------------------------------
axMap = nexttile(1);
m_proj('lambert','lons',[-21 40],'lat',[79.9 85.3]);
hold on

m_contourf( ...
    lon_sic_w, lat_sic, sic_map, sicContours, ...
    'LineStyle','none');

sicRGB = [145 171 195; 180 199 217; 207 219 229; ...
          228 233 239; 250 250 250] / 255;
sicCmap = interp1(linspace(0,100,size(sicRGB,1)), ...
    sicRGB,linspace(0,100,256),'linear');
colormap(axMap,sicCmap)
clim(axMap,[0 100])

m_gshhs_i('patch',[0.7 0.7 0.7], 'edgecolor','none');
m_grid('linewi',0.7,'linestyle',':','layer','top', ...
    'FontSize',fs, ...
    'xtick',-20:10:40, ...
    'ytick',80:1:85);

m_line(D.lon(idx1), D.lat(idx1), 'color',c_reg{1}, 'linewi',2.6);
m_line(D.lon(idx2), D.lat(idx2), 'color',c_reg{2}, 'linewi',2.6);
m_line(D.lon(idx3), D.lat(idx3), 'color',c_reg{3}, 'linewi',2.6);

for i = 1:4
    m_line(lon_1(i),lat_1(i),'marker','o','color','k', ...
        'markerfacecolor',c_reg{1},'linewi',0.8,'markersize',7);
    m_line(lon_2(i),lat_2(i),'marker','o','color','k', ...
        'markerfacecolor',c_reg{2},'linewi',0.8,'markersize',7);
    m_line(lon_3(i),lat_3(i),'marker','o','color','k', ...
        'markerfacecolor',c_reg{3},'linewi',0.8,'markersize',7);
end

for i = 1:4
    if i == 3
        p = m_text(lon_1(i)-2.5,lat_1(i)+0.5,lbl_1{i});
        set(p,'HorizontalAlignment','left','FontSize',fs)
    elseif i == 4
        p = m_text(lon_1(i)-1,lat_1(i)-0.2,lbl_1{i});
        set(p,'HorizontalAlignment','left','FontSize',fs)
    else
        p = m_text(lon_1(i),lat_1(i)-0.3,lbl_1{i});
        set(p,'HorizontalAlignment','center','FontSize',fs)
    end
end

for i = 1:4
    if i == 3  % 2C
        p = m_text(lon_2(i)+2,lat_2(i)+0.30,lbl_2{i});
    else
        p = m_text(lon_2(i)-4.0,lat_2(i)+0.1,lbl_2{i});
    end
    set(p,'HorizontalAlignment','center','FontSize',fs)

    p = m_text(lon_3(i)+3.5,lat_3(i),lbl_3{i});
    set(p,'HorizontalAlignment','center','FontSize',fs)
end

p = m_text(-19.7,80.75,'Greenland');
set(p,'Rotation',18,'Color',[0.2 0.2 0.2], ...
    'HorizontalAlignment','left','FontSize',fs-1)
p = m_text(25,80.4,'Svalbard');
set(p,'Rotation',20,'Color',[0.2 0.2 0.2], ...
    'HorizontalAlignment','left','FontSize',fs-1)
p = m_text(2,80.4,'Fram Strait');
set(p,'Rotation',-5,'Color',[.2 .2 .2], ...
    'HorizontalAlignment','center','FontSize',fs-1)

% title('Study area and sea-ice concentration', 'FontSize',fs-1,'FontWeight','normal')

cb = colorbar(axMap);
cb.Label.String = 'Sea ice concentration (%)';
cb.FontSize = fs;
pos = cb.Position;
pos(1) = pos(1)-0.03;   % move the colorbar left
pos(2) = pos(2)+0.135;  % move the colorbar upward
pos(3) = pos(3)*0.65;   % reduce the colorbar width
pos(4) = pos(4)*0.45;   % reduce the colorbar height
cb.Position = pos;

% -------------------------------------------------------------------------
% (b) Shortwave radiation
% -------------------------------------------------------------------------
axRad = nexttile(2);
hold(axRad,'on'); box(axRad,'on')

hF1 = plot(axRad,datenum(D.Date(idx1)),D.MeanFluxPlot(idx1),'-', ...
    'Color',c_reg{1},'LineWidth',2);
hF2 = plot(axRad,datenum(D.Date(idx2)),D.MeanFluxPlot(idx2),'-', ...
    'Color',c_reg{2},'LineWidth',2);
hF3 = plot(axRad,datenum(D.Date(idx3)),D.MeanFluxPlot(idx3),'-', ...
    'Color',c_reg{3},'LineWidth',2);

plot(axRad,datenum(D.Date(eraIdx1)),D.MeanFluxPlot(eraIdx1),'o', ...
    'Color',c_reg{1},'MarkerFaceColor','w','LineWidth',1.2,'MarkerSize',5)
plot(axRad,datenum(D.Date(eraIdx2)),D.MeanFluxPlot(eraIdx2),'o', ...
    'Color',c_reg{2},'MarkerFaceColor','w','LineWidth',1.2,'MarkerSize',5)
plot(axRad,datenum(D.Date(eraIdx3)),D.MeanFluxPlot(eraIdx3),'o', ...
    'Color',c_reg{3},'MarkerFaceColor','w','LineWidth',1.2,'MarkerSize',5)

hSmooth = plot(axRad,NaN,NaN,'-k','LineWidth',2);
hEra = plot(axRad,NaN,NaN,'ok','MarkerFaceColor','w', ...
    'LineWidth',1.2,'MarkerSize',5);

legend(axRad,[hF1 hF2 hF3 hSmooth hEra], ...
    {'Regime 1','Regime 2','Regime 3', ...
    sprintf('%d-day moving average',window_rad), ...
    'ERA5 gap-fill days'}, ...
    'Location','best','FontSize',fs-1,'Box','off')

ylabel(axRad,'Shortwave radiation (W m^{-2})')
ylim(axRad,[0 250]); xlim(axRad,[xStart xEnd])

% -------------------------------------------------------------------------
% (d) Sea-ice concentration along trajectories
% -------------------------------------------------------------------------
axSIC = nexttile(4);
hold(axSIC,'on'); box(axSIC,'on')

plot(axSIC,datenum(D.Date(idx1)),D.SIC_smooth(idx1),'-', ...
    'Color',c_reg{1},'LineWidth',2)
plot(axSIC,datenum(D.Date(idx2)),D.SIC_smooth(idx2),'-', ...
    'Color',c_reg{2},'LineWidth',2)
plot(axSIC,datenum(D.Date(idx3)),D.SIC_smooth(idx3),'-', ...
    'Color',c_reg{3},'LineWidth',2)

ylabel(axSIC,'Sea ice concentration (%)')
ylim(axSIC,[45 105]); xlim(axSIC,[xStart xEnd])
datetick(axSIC,'x','mmm dd','keeplimits')

% -------------------------------------------------------------------------
% (c) Rainfall: middle-left, above snowfall
% -------------------------------------------------------------------------
axRain = nexttile(3);
hold(axRain,'on'); box(axRain,'on')
shadeEvent(axRain,rainEventStart,rainEventEnd,10,c_reg{3},shadeAlpha)

for reg = 1:3
    idx = D.floe == floeNames(reg);
    plot(axRain,datenum(D.Date(idx)),D.Rain_mm_day(idx),'-', ...
        'LineWidth',lineWidthMain,'Color',c_reg{reg})
end

% ylabel(axRain,{'Rainfall';'(mm w.e. day^{-1})'})
ylabel(axRain,'Rainfall (mm w.e. day^{-1})')
ylim(axRain,[0 10]); xlim(axRain,[xStart xEnd])
addVisitLabels(axRain,visitNum,stationLabel,visitColors,fs)

% -------------------------------------------------------------------------
% (e) Snowfall: bottom-left, below rainfall
% -------------------------------------------------------------------------
axSnow = nexttile(5);
hold(axSnow,'on'); box(axSnow,'on')
shadeEvent(axSnow,snowEventStart,snowEventEnd,10,c_reg{1},shadeAlpha)

for reg = 1:3
    idx = D.floe == floeNames(reg);
    plot(axSnow,datenum(D.Date(idx)),D.Snow_mm_day(idx),'-', ...
        'LineWidth',lineWidthMain,'Color',c_reg{reg})
end

% ylabel(axSnow,{'Snowfall';'(mm w.e. day^{-1})'})
ylabel(axSnow,'Snowfall (mm w.e. day^{-1})')
ylim(axSnow,[0 10]); xlim(axSnow,[xStart xEnd])
addVisitLabels(axSnow,visitNum,stationLabel,visitColors,fs)
datetick(axSnow,'x','mmm dd','keeplimits')

% -------------------------------------------------------------------------
% (f) Surface-water thermal state: bottom-right
% -------------------------------------------------------------------------
axDT = nexttile(6);
hold(axDT,'on'); box(axDT,'on')

for f = 1:3

    if f == 1
        idx = contains(floeName,'Floe 1');
    elseif f == 2
        idx = strcmp(floeName,'Floe 2');
    else
        idx = strcmp(floeName,'Floe 3');
    end

    x = datenum(visitMidDate(idx));
    y = meanDeltaT(idx);
    labels = stationLabel(idx);

    [x,order] = sort(x);
    y = y(order);
    labels = labels(order);

    plot(axDT,x,y,'-','Color',c_reg{f},'LineWidth',2)
    plot(axDT,x,y,'o','Color','k','MarkerFaceColor',c_reg{f}, ...
        'MarkerSize',7,'LineWidth',0.8)

    for k = 1:numel(x)
        if labels(k) == "3B"
            dy = -0.04;
        elseif labels(k) == "2A"
            dy = 0.06;
        elseif labels(k) == "1D"
            dy = -0.05;
        else
            dy = 0.04;
        end

        text(axDT,x(k),y(k)+dy,labels(k), ...
            'HorizontalAlignment','center','FontSize',fs-1)
    end
end

ylabel(axDT,'Surface water T - T_f (°C)')
ylim(axDT,[0.15 0.85]); xlim(axDT,[xStart xEnd])
datetick(axDT,'x','mmm dd','keeplimits')

ylabel(axDT,'Surface water T - T_f (°C)')
ylim(axDT,[0.15 0.85]); 
xlim(axDT,[xStart xEnd])

% Match time limits and date ticks across all time-series panels.
timeAxes = [axRad axRain axSIC axSnow axDT];

linkaxes(timeAxes,'x')

commonTicks = datenum( ...
    datetime(2025,7,6):days(7):datetime(2025,8,31));

for k = 1:numel(timeAxes)
    ax = timeAxes(k);

    xlim(ax,[xStart xEnd])
    set(ax,'XTick',commonTicks)

    datetick(ax,'x','mmm dd', ...
        'keepticks','keeplimits')
end

% Show date labels only in the bottom row.
set([axRad axRain axSIC],'XTickLabel',[]);
set([axSnow axDT],'XTickLabelRotation',0);

% Add panel letters in the actual tile order.
panelAxes = [axMap axRad axRain axSIC axSnow axDT];
panelLabels = {'(a)','(b)','(c)','(d)','(e)','(f)'};
panelX = [-0.242 -0.11 -0.11 -0.11 -0.11 -0.11];

for k = 1:numel(panelAxes)
    text(panelAxes(k),panelX(k),1.04,panelLabels{k}, ...
        'Units','normalized','FontSize',10)
end

figureDir = fullfile(scriptDir,'figures');
if ~isfolder(figureDir), mkdir(figureDir); end
exportgraphics(gcf,fullfile(figureDir,'map_forcing_precipitation.png'),'Resolution',300)

%% PLOTTING HELPERS
function addVisitLabels(ax,visitNum,stationLabel,visitColors,fs)

limits = ylim(ax);
for k = 1:numel(stationLabel)
    text(ax,visitNum(k),limits(2)*0.94,stationLabel(k), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',fs-1, ...
        'Color',visitColors(k,:))
end

end


function shadeEvent(ax,t1,t2,yMaximum,shadeColor,shadeAlpha)

p = patch(ax, ...
    [t1 t2 t2 t1], ...
    [0 0 yMaximum yMaximum], ...
    shadeColor, ...
    'EdgeColor','none', ...
    'FaceAlpha',shadeAlpha, ...
    'HandleVisibility','off');

uistack(p,'bottom')

end
