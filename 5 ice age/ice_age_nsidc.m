%% plot_NSIDC_ice_age_map_and_regime_summary.m
%
% Improved figure for NSIDC sea-ice age along PS149 floe trajectories.
%
% Main changes relative to the previous version:
%   1. Uses a discrete colormap for categorical NSIDC age classes.
%   2. Keeps the map panel.
%   3. Replaces the daily line plot with a regime-level age-class summary.
%      This avoids implying that ice age changes daily along a floe.
%   4. Shows fractional occurrence of age classes along each floe trajectory.
%   5. Adds jittered raw/spatial-median samples to show the underlying scatter.
%
% Interpretation:
%   NSIDC ice age is a gridded categorical weekly product. Along-floe changes
%   should therefore be interpreted as changes in sampled grid-cell class,
%   not true temporal evolution of the same ice floe.

close all; clc; clear

% Settings

selectedDate = datetime(2025,7,16);

nsidcFile = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\ice_age_ncidc\iceage_nh_12.5km_20250101_20251202_ql.nc";

outFig = "map_and_regime_summary_ice_age_NSIDC.png";

% Spatial smoothing radius in grid cells.
% NSIDC grid is 12.5 km, so radius = 1 uses a 3 x 3 grid-cell window.
spatialRadius = 1;

% Regime colors
c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

% Discrete colors for NSIDC age classes 1, 2, 3, 4, 5+
% These are intentionally simple and ordered.
ageColors = [
    49 54 149
    69 117 180
    116 173 209
    253 174 97
    215 25 28
] / 255;

fs = 9;

% Input files

gps326 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P326_data\2025P326_300534067527860_proc.csv';
gps323 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P323_data\2025P323_300534067521880_proc.csv';
gps333 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P333_data\2025P333_300534067624300_proc.csv';

baseDir = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\Polarstern\";

% Read station positions and labels

readStation = @(f) readtable(baseDir + f, 'VariableNamingRule','preserve');

T1 = readStation("stations_R1.dat");
T2 = readStation("stations_R2.dat");
T3 = readStation("stations_R3.dat");

lat_1 = T1{:,1}; lon_1 = T1{:,2}; lbl_1 = upper(T1{:,4});
lat_2 = T2{:,1}; lon_2 = T2{:,2}; lbl_2 = upper(T2{:,4});
lat_3 = T3{:,1}; lon_3 = T3{:,2}; lbl_3 = upper(T3{:,4});

% Read Polarstern daily position for missing early buoy days

Tps = readtable(baseDir + "PS149_mastertrack.tab", ...
    'FileType','text', ...
    'Delimiter','\t', ...
    'HeaderLines',21, ...
    'VariableNamingRule','preserve');

t_ps = datetime(Tps{:,1}, 'InputFormat','yyyy-MM-dd''T''HH:mm');
lat_ps = Tps{:,2};
lon_ps = Tps{:,3};

PS = table(t_ps, lat_ps, lon_ps);
PSd = groupsummary(PS, 't_ps', 'day', {'mean','mean','mean'});

PSd = table( ...
    datetime(string(PSd.day_t_ps)), ...
    PSd.mean_lat_ps, ...
    PSd.mean_lon_ps, ...
    'VariableNames', {'Date','lat','lon'} );

% Build daily floe trajectories

D326 = makeDailyGPS(gps326, datetime(2025,8,21), datetime(2025,7,9),  PSd, "Floe1_P326");
D333 = makeDailyGPS(gps333, datetime(2025,8,24), datetime(2025,7,14), PSd, "Floe2_P333");
D323 = makeDailyGPS(gps323, datetime(2025,8,27), datetime(2025,7,19), PSd, "Floe3_P323");

D = [D326; D333; D323];
D = sortrows(D, {'floe','Date'});
D.Date = dateshift(D.Date, 'start','day');

idx1 = D.floe == "Floe1_P326";
idx2 = D.floe == "Floe2_P333";
idx3 = D.floe == "Floe3_P323";

% Read NSIDC sea-ice age data

lon_age = double(ncread(nsidcFile, "longitude"));
lat_age = double(ncread(nsidcFile, "latitude"));
age_all = double(ncread(nsidcFile, "age_of_sea_ice"));
time_raw = double(ncread(nsidcFile, "time"));

% Time units are days since 1970-01-01.
t_age = datetime(1970,1,1) + days(time_raw);
t_age = dateshift(t_age, "start", "day");

% Convert longitude to -180 to 180.
lon_age_w = mod(lon_age + 180, 360) - 180;

% Select map field nearest to selectedDate

[dtMap, itMap] = min(abs(t_age - selectedDate));
mapDate = t_age(itMap);

age_map_plot = squeeze(age_all(:,:,itMap));
age_map_plot = cleanNSIDCAge(age_map_plot);

% Collapse age classes >5 to 5 for plotting as 5+.
age_map_plot(age_map_plot > 5) = 5;

% Regional mask for PS149 map.
age_map_plot(lat_age > 87 | lon_age_w < -35 | lon_age_w > 50) = NaN;

fprintf('Selected map date: %s, nearest NSIDC date: %s, difference %.1f days\n', ...
    datestr(selectedDate), datestr(mapDate), days(dtMap));

% Sample NSIDC ice age along floe trajectories

D.IceAge_NSIDC_raw = NaN(height(D),1);
D.IceAge_NSIDC_spatialMedian = NaN(height(D),1);
D.IceAge_NSIDC_Date = NaT(height(D),1);

for r = 1:height(D)

    % Use nearest weekly NSIDC field.
    [dtmin, it] = min(abs(t_age - D.Date(r)));

    % Skip if nearest weekly field is too far away.
    if days(dtmin) > 5
        continue
    end

    age_map = squeeze(age_all(:,:,it));
    age_map = cleanNSIDCAge(age_map);

    lon0 = mod(D.lon(r) + 180, 360) - 180;
    lat0 = D.lat(r);

    dlon = lon_age_w - lon0;
    dlon = mod(dlon + 180, 360) - 180;

    dist2 = (lat_age - lat0).^2 + ...
            (dlon .* cosd(lat0)).^2;

    valid = isfinite(age_map) & isfinite(lat_age) & isfinite(lon_age_w);
    dist2(~valid) = Inf;

    [dmin, ind] = min(dist2(:));

    if isinf(dmin)
        continue
    end

    [I0, J0] = ind2sub(size(age_map), ind);

    % Raw nearest grid-cell value.
    D.IceAge_NSIDC_raw(r) = age_map(I0,J0);

    % Spatial median around nearest grid cell.
    Imin = max(1, I0 - spatialRadius);
    Imax = min(size(age_map,1), I0 + spatialRadius);
    Jmin = max(1, J0 - spatialRadius);
    Jmax = min(size(age_map,2), J0 + spatialRadius);

    block = age_map(Imin:Imax, Jmin:Jmax);

    D.IceAge_NSIDC_spatialMedian(r) = median(block(:), "omitnan");
    D.IceAge_NSIDC_Date(r) = t_age(it);
end

% Collapse age classes >5 to 5 for summary.
D.AgeClass_raw_5plus = D.IceAge_NSIDC_raw;
D.AgeClass_med_5plus = D.IceAge_NSIDC_spatialMedian;

D.AgeClass_raw_5plus(D.AgeClass_raw_5plus > 5) = 5;
D.AgeClass_med_5plus(D.AgeClass_med_5plus > 5) = 5;

% Summary statistics

floeList = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];
regimeLabel = ["Regime 1"; "Regime 2"; "Regime 3"];

nF = numel(floeList);

AgeSummary_NSIDC = table( ...
    regimeLabel, ...
    NaN(nF,1), ...
    NaN(nF,1), NaN(nF,1), NaN(nF,1), NaN(nF,1), ...
    NaN(nF,1), NaN(nF,1), NaN(nF,1), NaN(nF,1), ...
    'VariableNames', {'Regime','N', ...
    'MedianRawClass','MeanRawClass','MinRawClass','MaxRawClass', ...
    'MedianSpatialClass','MeanSpatialClass','MinSpatialClass','MaxSpatialClass'} );

for i = 1:nF

    idx = D.floe == floeList(i) & isfinite(D.IceAge_NSIDC_raw);

    AgeSummary_NSIDC.N(i) = sum(idx);

    AgeSummary_NSIDC.MedianRawClass(i) = median(D.IceAge_NSIDC_raw(idx), "omitnan");
    AgeSummary_NSIDC.MeanRawClass(i) = mean(D.IceAge_NSIDC_raw(idx), "omitnan");
    AgeSummary_NSIDC.MinRawClass(i) = min(D.IceAge_NSIDC_raw(idx));
    AgeSummary_NSIDC.MaxRawClass(i) = max(D.IceAge_NSIDC_raw(idx));

    AgeSummary_NSIDC.MedianSpatialClass(i) = median(D.IceAge_NSIDC_spatialMedian(idx), "omitnan");
    AgeSummary_NSIDC.MeanSpatialClass(i) = mean(D.IceAge_NSIDC_spatialMedian(idx), "omitnan");
    AgeSummary_NSIDC.MinSpatialClass(i) = min(D.IceAge_NSIDC_spatialMedian(idx));
    AgeSummary_NSIDC.MaxSpatialClass(i) = max(D.IceAge_NSIDC_spatialMedian(idx));

end

disp(AgeSummary_NSIDC)

% Calculate age-class fractions for panel b

ageClasses = 1:5;
ageClassLabels = {'1', '2', '3', '4', '5+'};

fracMat = NaN(nF, numel(ageClasses));

for i = 1:nF
    idx = D.floe == floeList(i) & isfinite(D.AgeClass_med_5plus);
    vals = D.AgeClass_med_5plus(idx);

    for a = 1:numel(ageClasses)
        fracMat(i,a) = sum(vals == ageClasses(a)) ./ numel(vals);
    end
end

% Plot map and regime summary

figure
set(gcf,'Units','inches','Position',[1 3 10.8 4.8])

tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% Panel a: map

axMap = nexttile(1);

m_proj('lambert','lons',[-30 40],'lat',[80 85.5]);
hold on

m_pcolor(lon_age_w, lat_age, age_map_plot);
shading flat

colormap(axMap, ageColors)
clim([0.5 5.5])

m_gshhs_i('patch',[0.72 0.72 0.72], 'edgecolor','none');
m_grid('linewi',0.7,'linestyle',':','layer','top','FontSize',fs);

% Floe trajectories
m_line(D.lon(idx1), D.lat(idx1), 'color', c_reg{1}, 'linewi', 2.8);
m_line(D.lon(idx2), D.lat(idx2), 'color', c_reg{2}, 'linewi', 2.8);
m_line(D.lon(idx3), D.lat(idx3), 'color', c_reg{3}, 'linewi', 2.8);

% Station markers
n1 = min(4, numel(lat_1));
n2 = min(4, numel(lat_2));
n3 = min(4, numel(lat_3));

for i = 1:n1
    m_line(lon_1(i), lat_1(i), 'marker','o','color','k', ...
        'markerfacecolor',c_reg{1},'linewi',0.8,'markersize',6.5);
end

for i = 1:n2
    m_line(lon_2(i), lat_2(i), 'marker','o','color','k', ...
        'markerfacecolor',c_reg{2},'linewi',0.8,'markersize',6.5);
end

for i = 1:n3
    m_line(lon_3(i), lat_3(i), 'marker','o','color','k', ...
        'markerfacecolor',c_reg{3},'linewi',0.8,'markersize',6.5);
end

% Station labels, slightly simplified
for i = 1:n1
    p = m_text(lon_1(i)+0.7, lat_1(i), lbl_1{i});
    set(p, 'HorizontalAlignment','left', 'FontSize',fs);
end

for i = 1:n2
    p = m_text(lon_2(i)-2.6, lat_2(i)+0.08, lbl_2{i});
    set(p, 'HorizontalAlignment','center', 'FontSize',fs);
end

for i = 1:n3
    p = m_text(lon_3(i)+1.2, lat_3(i), lbl_3{i});
    set(p, 'HorizontalAlignment','left', 'FontSize',fs);
end

% Geographical labels
p = m_text(-29, 80.3, 'Greenland');
set(p,'Rotation',-30,'Color', [.4 .4 .4], ...
    'HorizontalAlignment','left','FontSize',fs-2);

p = m_text(25, 80.5, 'Svalbard');
set(p,'Rotation',23,'Color', [.65 .65 .65], ...
    'HorizontalAlignment','left','FontSize',fs-2);

p = m_text(0, 80.35, 'Fram Strait');
set(p,'Rotation',0,'Color', [.65 .65 .65], ...
    'HorizontalAlignment','left','FontSize',fs-2);

title(sprintf('NSIDC sea-ice age on %s', datestr(mapDate,'dd mmm yyyy')), ...
    'FontSize',fs, 'FontWeight','normal');

cb = colorbar(axMap);
cb.Label.String = 'Sea-ice age class';
cb.FontSize = fs;
cb.Ticks = 1:5;
cb.TickLabels = ageClassLabels;

text(axMap, -0.13, 1.05, '(a)', ...
    'Units','normalized', ...
    'FontSize',10)

% Panel b: age-class fractions by regime

axBar = nexttile(2);
hold on

% Stacked bar plot only.
% No jittered dots, because their vertical position is artificial
% and can be misleading on a percentage axis.
b = bar(fracMat * 100, ...
    'stacked', ...
    'EdgeColor','none', ...
    'BarWidth',0.8);

for a = 1:numel(ageClasses)
    b(a).FaceColor = ageColors(a,:);
end

% Axis formatting
set(axBar, ...
    'XTick', 1:nF, ...
    'XTickLabel', regimeLabel, ...
    'FontSize', fs)

ylabel('Trajectory samples (%)')
ylim([0 108])
yticks(0:20:100)
box on
grid on
axBar.Layer = 'top';

% Add percentage labels inside bar segments.
% Only label segments that are large enough to avoid clutter.
for i = 1:nF

    yBottom = 0;

    for a = 1:numel(ageClasses)

        fracPercent = fracMat(i,a) * 100;

        if fracPercent >= 7
            yText = yBottom + fracPercent / 2;

            if a <= 2
                txtColor = 'w';
            else
                txtColor = 'k';
            end

            text(i, yText, sprintf('%.0f%%', fracPercent), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontSize',fs-1, ...
                'Color',txtColor)
        end

        yBottom = yBottom + fracPercent;
    end

end

% Add N above each bar
for i = 1:nF
    idx = D.floe == floeList(i) & isfinite(D.AgeClass_med_5plus);
    nHere = sum(idx);

    text(i, 104, sprintf('N = %d', nHere), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', ...
        'FontSize',fs-1)
end

% Legend, MATLAB-version-safe
lgd = legend(ageClassLabels, ...
    'Location','eastoutside', ...
    'Box','off', ...
    'FontSize',fs-1);

try
    title(lgd, 'Age class')
catch
    % Older MATLAB versions do not support legend titles.
end

title(sprintf('Age-class fractions along trajectories\nspatial median, %d-cell radius', spatialRadius), ...
    'FontSize',fs, ...
    'FontWeight','normal')

text(axBar, -0.12, 1.05, '(b)', ...
    'Units','normalized', ...
    'FontSize',10)

% Export

exportgraphics(gcf, outFig, 'Resolution', 300)
fprintf('Saved figure: %s\n', outFig)

%% Helper functions

function age_map = cleanNSIDCAge(age_map)

age_map = double(age_map);

% NSIDC flags:
% 20 = dilated land mask
% 21 = ocean or invalid where ice age cannot be calculated
age_map(age_map >= 20) = NaN;

% Valid ice-age classes
age_map(age_map < 1 | age_map > 19) = NaN;

end

function D = makeDailyGPS(gpsFile, endDate, prependStartDate, PSd, floeName)

G = readtable(gpsFile, 'ReadVariableNames', false);

t = datetime(G.Var1, 'InputFormat','yyyy-MM-dd''T''HH:mm:ss');
lat = G.Var2;
lon = G.Var3;

idx = t <= endDate;
t = t(idx);
lat = lat(idx);
lon = lon(idx);

Tmp = groupsummary(table(t,lat,lon), 't', 'day', ...
    {'mean','mean','mean'}, 'IncludeEmptyGroups',false);

D = table( ...
    forceDatetime(Tmp.day_t), ...
    Tmp.GroupCount, ...
    Tmp.mean_lat, ...
    Tmp.mean_lon, ...
    'VariableNames', {'Date','N','lat','lon'} );

D.floe = repmat(floeName, height(D), 1);

D = prependMissing(D, prependStartDate, PSd, floeName);

end

function D = prependMissing(D, startDate, PSd, floeName)

firstDate = min(D.Date);
missingDates = (dateshift(startDate,'start','day'):days(1):firstDate-days(1))';

if isempty(missingDates)
    return
end

P = table();
P.Date = missingDates;
P.N = NaN(size(missingDates));
P.lat = NaN(size(missingDates));
P.lon = NaN(size(missingDates));
P.floe = repmat(floeName, height(P), 1);

for i = 1:height(P)
    idx = dateshift(PSd.Date, 'start','day') == P.Date(i);
    if any(idx)
        P.lat(i) = PSd.lat(find(idx,1));
        P.lon(i) = PSd.lon(find(idx,1));
    end
end

D = [P; D];

end

function t = forceDatetime(x)

if isdatetime(x)
    t = x;
elseif isnumeric(x)
    t = datetime(x, 'ConvertFrom','datenum');
else
    t = datetime(string(x));
end

t = dateshift(t, 'start','day');

end