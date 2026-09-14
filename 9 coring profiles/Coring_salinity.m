close all; clc; clear;

load('batlow.mat');
cmap = batlow;

salFile = fullfile("C:\Users\evsalg001\Documents\MATLAB\PS149\Contrasts coring\Data\final\netcdf", ...
                   "Contrasts_coring_salinity.nc");

coreID_sal  = ncread(salFile, "Core_number_SALO18");
station_sal = ncread(salFile, "Ice_station_number");
visitLabel  = ncread(salFile, "Ice_station_visit");
iceThick    = ncread(salFile, "Sea_ice_thickness");
zTop        = ncread(salFile, "Depth_ice_snow_top_minimum");
zBot        = ncread(salFile, "Depth_ice_snow_bottom_maximum");
S_sal       = ncread(salFile, "Sea_ice_salinity");
timeDays    = ncread(salFile, "DATE_TIME");

timeAll = datetime(1979,1,1) + days(timeDays);

zMid = 0.5 * (zTop + zBot);

coreList = unique(coreID_sal(~isnan(coreID_sal) & coreID_sal > 0), "stable");
nCores   = numel(coreList);

visits = {'a','b','c','d'};

visitColors = struct( ...
    'a', cmap(10,:), ...
    'b', cmap(80,:), ...
    'c', cmap(150,:), ...
    'd', cmap(240,:) ...
);

selectedCore = struct();
for regime = 1:3
    selectedCore(regime).cores = struct();
    for v = visits
        vv = v{1};
        coresThisVisit = [];
        thicknessThisVisit = [];
        for i = 1:nCores
            rows = find(coreID_sal == coreList(i));
            if isempty(rows), continue; end
            if mode(station_sal(rows)) ~= regime, continue; end
            vLabel = lower(strtrim(char(visitLabel(:, rows(1)))'));
            if ~strcmp(vLabel, vv), continue; end
            H = median(iceThick(rows), "omitnan");
            coresThisVisit(end+1) = coreList(i);
            thicknessThisVisit(end+1) = H;
        end
        if ~isempty(coresThisVisit)
            [~, idxMax] = max(thicknessThisVisit);
            selectedCore(regime).cores.(vv) = coresThisVisit(idxMax);
        end
    end
end

% ---- FIGURE SETTINGS ----
figure("Color","w","Units","inches","Position",[1 1 11 3.5]);
tiledlayout(1,4,"TileSpacing","tight","Padding","compact");

fsz_s      = 8;   % small font
markerSize = 4;
lineWidth  = 1.5;

% ---- PANELS 1–3 ----
for regime = 1:3
    ax = nexttile;
    hold(ax,"on"); grid(ax,"on"); box(ax,"on");

    title(ax, sprintf("Regime %d", regime), "FontSize", fsz_s);
    xlabel(ax,"Salinity","FontSize",fsz_s);

    if regime == 1
        ylabel(ax,"Depth (m)","FontSize",fsz_s);
    else
        ylabel(ax,"","FontSize",fsz_s);
    end

    set(ax,"YDir","reverse");
    set(ax,"FontSize",fsz_s);
    xlim(ax,[0 6]);

    legendHandles = [];
    legendLabels  = {};

    for v = visits
        vv = v{1};
        if ~isfield(selectedCore(regime).cores, vv), continue; end

        coreID_sel = selectedCore(regime).cores.(vv);
        rows = find(coreID_sal == coreID_sel);

        z = zMid(rows);
        S = S_sal(rows);

        valid = ~isnan(z) & ~isnan(S);
        z = z(valid);
        S = S(valid);

        [z, I] = sort(z);
        S = S(I);

        col = visitColors.(vv);

        hPlot = plot(ax, S, z, ...
            "LineStyle", "-", ...
            "Color", col, ...
            "Marker", "o", ...
            "MarkerFaceColor", col, ...
            "MarkerSize", markerSize, ...
            "LineWidth", lineWidth);

        legendHandles(end+1) = hPlot;

        coreDate = timeAll(rows(1));
        dateStr  = datestr(coreDate, 'mmm dd');
        legendLabels{end+1} = sprintf("%s — %s", vv, dateStr);
    end

    if ~isempty(legendHandles)
        if regime == 3
            leg = legend(ax, legendHandles, legendLabels, ...
                "Location","northeast","Orientation","vertical");
        else
            leg = legend(ax, legendHandles, legendLabels, ...
                "Location","southwest","Orientation","vertical");
        end

        % ---- YOUR CORRECT LEGEND STYLE ----
        set(leg,'FontSize',fsz_s);                 % small font
        leg.ItemTokenSize = [30*0.4, 18*0.4];      % shorter legend lines
        leg.BoxFace.ColorType = 'truecoloralpha';  % transparent legend box
        leg.BoxFace.ColorData = uint8(255*[1 1 1 0.7]');  % 70% opacity
    end
end

% ---- PANEL 4: mean salinity vs time (thickest cores only) ----
ax4 = nexttile;
hold(ax4,"on"); grid(ax4,"on"); box(ax4,"on");

title(ax4,"Mean salinity vs time","FontSize",fsz_s);
xlabel(ax4,"Date","FontSize",fsz_s);
ylabel(ax4,"Mean salinity","FontSize",fsz_s);
set(ax4,"FontSize",fsz_s);

regimeColors = [
    1,   61, 115;
    58, 174, 140;
    245,174, 16
] / 255;

for regime = 1:3
    coreTimes = datetime.empty(0,1);
    coreMeans = [];

    for v = visits
        vv = v{1};
        if ~isfield(selectedCore(regime).cores, vv), continue; end

        coreID_sel = selectedCore(regime).cores.(vv);
        rows = find(coreID_sal == coreID_sel);

        coreMeans(end+1) = mean(S_sal(rows),"omitnan");
        coreTimes(end+1) = min(timeAll(rows));
    end

    if isempty(coreTimes), continue; end

    [coreTimesSorted, idxSort] = sort(coreTimes);
    coreMeansSorted = coreMeans(idxSort);

    plot(ax4, coreTimesSorted, coreMeansSorted, ...
        "Color", regimeColors(regime,:), ...
        "LineWidth", lineWidth, ...
        "Marker", "o", ...
        "MarkerSize", markerSize, ...
        "MarkerFaceColor", regimeColors(regime,:), ...
        "MarkerEdgeColor", regimeColors(regime,:));
end

leg4 = legend(ax4, {"Regime 1","Regime 2","Regime 3"}, ...
    "Location","northeast","Orientation","vertical");

set(leg4,'FontSize',fsz_s);
leg4.ItemTokenSize = [30*0.4, 18*0.4];
leg4.BoxFace.ColorType = 'truecoloralpha';
leg4.BoxFace.ColorData = uint8(255*[1 1 1 0.7]');

% ---- EXPORT ----
outFile = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\9 coring profiles\coring_profiles.png';
exportgraphics(gcf, outFile, 'Resolution', 300);
