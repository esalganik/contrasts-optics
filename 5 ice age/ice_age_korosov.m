close all; clc; clear

% Settings

selectedDate = datetime(2025,7,15);

iceAgeFolder = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\ice_age_korosov";
iceAgeFile   = fullfile(iceAgeFolder, "arctic25km_sea_ice_age_v2p1_20250701.nc");

outFig = "map_and_trajectory_ice_age_korosov25km.png";

% Spatial sampling radius in grid cells.
% 0 = nearest grid cell only.
% 1 = mean over 3 x 3 grid cells around nearest grid cell.
% 2 = mean over 5 x 5 grid cells.
searchRadius = 1;

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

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

% Read selected Korosov 25 km sea-ice age map

[lon_age, lat_age, ice_age_map, ageUnits, ageVarName] = readKorosovIceAge(iceAgeFile);

lon_age_w = mod(lon_age + 180, 360) - 180;

% Regional mask for PS149 map
ice_age_map(lat_age > 87 | lon_age_w < -35 | lon_age_w > 50) = NaN;

fprintf('Map file: %s\n', iceAgeFile)
fprintf('Ice-age variable used: %s\n', ageVarName)
fprintf('Ice-age units: %s\n', ageUnits)

% Sample daily sea-ice age along floe trajectories

D.IceAge_Korosov_raw = NaN(height(D),1);
D.IceAge_Korosov_spatialMean = NaN(height(D),1);
D.IceAge_Korosov_Date = NaT(height(D),1);

ageFiles = dir(fullfile(iceAgeFolder, "arctic25km_sea_ice_age_v2p1_*.nc"));

if isempty(ageFiles)
    error("No daily ice-age files found in %s", iceAgeFolder)
end

for k = 1:numel(ageFiles)

    thisFile = fullfile(ageFiles(k).folder, ageFiles(k).name);

    tok = regexp(ageFiles(k).name, ...
        'arctic25km_sea_ice_age_v2p1_(\d{8})\.nc', ...
        'tokens', 'once');

    if isempty(tok)
        continue
    end

    fileDate = datetime(tok{1}, 'InputFormat','yyyyMMdd');
    fileDate = dateshift(fileDate, 'start','day');

    idxDate = D.Date == fileDate;

    if ~any(idxDate)
        continue
    end

    [lon_tmp, lat_tmp, age_tmp] = readKorosovIceAge(thisFile);
    lon_tmp_w = mod(lon_tmp + 180, 360) - 180;

    rows = find(idxDate);

    for rr = rows'

        lon0 = mod(D.lon(rr) + 180, 360) - 180;
        lat0 = D.lat(rr);

        dlon = lon_tmp_w - lon0;
        dlon = mod(dlon + 180, 360) - 180;

        dist2 = (lat_tmp - lat0).^2 + ...
                (dlon .* cosd(lat0)).^2;

        valid = isfinite(age_tmp) & isfinite(lat_tmp) & isfinite(lon_tmp_w);
        dist2(~valid) = Inf;

        [dmin, ind] = min(dist2(:));

        if isinf(dmin)
            continue
        end

        [I0, J0] = ind2sub(size(age_tmp), ind);

        % Raw nearest grid-cell value
        D.IceAge_Korosov_raw(rr) = age_tmp(I0,J0);

        % Spatial mean around nearest grid cell
        Imin = max(1, I0 - searchRadius);
        Imax = min(size(age_tmp,1), I0 + searchRadius);
        Jmin = max(1, J0 - searchRadius);
        Jmax = min(size(age_tmp,2), J0 + searchRadius);

        block = age_tmp(Imin:Imax, Jmin:Jmax);

        D.IceAge_Korosov_spatialMean(rr) = mean(block(:), "omitnan");
        D.IceAge_Korosov_Date(rr) = fileDate;

    end
end

% Summary statistics

floeList = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];
regimeLabel = ["Regime 1"; "Regime 2"; "Regime 3"];

nF = numel(floeList);

AgeSummary_Korosov = table( ...
    regimeLabel, ...
    NaN(nF,1), ...
    NaN(nF,1), NaN(nF,1), NaN(nF,1), NaN(nF,1), ...
    NaN(nF,1), NaN(nF,1), NaN(nF,1), NaN(nF,1), ...
    'VariableNames', {'Regime','N', ...
    'MedianRawAge_yr','MeanRawAge_yr','MinRawAge_yr','MaxRawAge_yr', ...
    'MedianSpatialAge_yr','MeanSpatialAge_yr','MinSpatialAge_yr','MaxSpatialAge_yr'} );

for i = 1:nF

    idx = D.floe == floeList(i) & isfinite(D.IceAge_Korosov_raw);

    AgeSummary_Korosov.N(i) = sum(idx);

    AgeSummary_Korosov.MedianRawAge_yr(i) = median(D.IceAge_Korosov_raw(idx), "omitnan");
    AgeSummary_Korosov.MeanRawAge_yr(i) = mean(D.IceAge_Korosov_raw(idx), "omitnan");
    AgeSummary_Korosov.MinRawAge_yr(i) = min(D.IceAge_Korosov_raw(idx));
    AgeSummary_Korosov.MaxRawAge_yr(i) = max(D.IceAge_Korosov_raw(idx));

    AgeSummary_Korosov.MedianSpatialAge_yr(i) = median(D.IceAge_Korosov_spatialMean(idx), "omitnan");
    AgeSummary_Korosov.MeanSpatialAge_yr(i) = mean(D.IceAge_Korosov_spatialMean(idx), "omitnan");
    AgeSummary_Korosov.MinSpatialAge_yr(i) = min(D.IceAge_Korosov_spatialMean(idx));
    AgeSummary_Korosov.MaxSpatialAge_yr(i) = max(D.IceAge_Korosov_spatialMean(idx));

end

disp(AgeSummary_Korosov)

%% Plot map and trajectory time series

figure
set(gcf,'Units','inches','Position',[1 3 10.5 4.8])

tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% Panel a: sea-ice age map

axMap = nexttile(1);

m_proj('lambert','lons',[-30 40],'lat',[80 85.5]);
hold on

m_pcolor(lon_age_w, lat_age, ice_age_map);
shading flat

% colormap(axMap, parula)
% clim([0 3])
load batlow.mat
colormap(axMap, batlow)
clim(axMap, [0 3])

m_gshhs_i('patch',[0.7 0.7 0.7], 'edgecolor','none');
m_grid('linewi',0.7,'linestyle',':','layer','top','FontSize',fs);

% Floe trajectories
m_line(D.lon(idx1), D.lat(idx1), 'color', c_reg{1}, 'linewi', 2.6);
m_line(D.lon(idx2), D.lat(idx2), 'color', c_reg{2}, 'linewi', 2.6);
m_line(D.lon(idx3), D.lat(idx3), 'color', c_reg{3}, 'linewi', 2.6);

% Station markers
n1 = min(4, numel(lat_1));
n2 = min(4, numel(lat_2));
n3 = min(4, numel(lat_3));

for i = 1:n1
    m_line(lon_1(i), lat_1(i), 'marker','o','color','k', ...
        'markerfacecolor',c_reg{1},'linewi',0.8,'markersize',7);
end

for i = 1:n2
    m_line(lon_2(i), lat_2(i), 'marker','o','color','k', ...
        'markerfacecolor',c_reg{2},'linewi',0.8,'markersize',7);
end

for i = 1:n3
    m_line(lon_3(i), lat_3(i), 'marker','o','color','k', ...
        'markerfacecolor',c_reg{3},'linewi',0.8,'markersize',7);
end

% Station labels
for i = 1:n1
    if i == 3
        p = m_text(lon_1(i)-2.5, lat_1(i)+0.5, lbl_1{i});
        set(p, 'HorizontalAlignment','left', 'FontSize',fs);
    elseif i == 4
        p = m_text(lon_1(i)-1, lat_1(i)-0.2, lbl_1{i});
        set(p, 'HorizontalAlignment','left', 'FontSize',fs);
    else
        p = m_text(lon_1(i), lat_1(i)-0.3, lbl_1{i});
        set(p, 'HorizontalAlignment','center', 'FontSize',fs);
    end
end

for i = 1:n2
    p = m_text(lon_2(i)-4.0, lat_2(i)+0.1, lbl_2{i});
    set(p, 'HorizontalAlignment','center', 'FontSize',fs);
end

for i = 1:n3
    p = m_text(lon_3(i)+3.5, lat_3(i), lbl_3{i});
    set(p, 'HorizontalAlignment','center', 'FontSize',fs);
end

% Geographical labels
p = m_text(-29, 80.3, 'Greenland');
set(p,'Rotation',-30,'Color', [.4 .4 .4], ...
    'HorizontalAlignment','left','FontSize',fs-2);

p = m_text(25, 80.5, 'Svalbard');
set(p,'Rotation',23,'Color', [.7 .7 .7], ...
    'HorizontalAlignment','left','FontSize',fs-2);

p = m_text(1, 80.3, 'Fram Strait');
set(p,'Rotation',0,'Color', [.7 .7 .7], ...
    'HorizontalAlignment','left','FontSize',fs-2);

title(sprintf('Sea-ice age on %s', datestr(selectedDate,'dd mmm yyyy')), ...
    'FontSize',fs, 'FontWeight','normal');

cb = colorbar(axMap);
cb.Label.String = 'Sea-ice age (years)';
cb.FontSize = fs;
cb.Ticks = 0:3;

text(axMap, -0.16, 1.05, '(a)', ...
    'Units','normalized', ...
    'FontSize',10)

% Panel b: age along trajectories

axAge = nexttile(2);
hold on

% Raw nearest-grid-cell values as open markers
plot(D.Date(idx1), D.IceAge_Korosov_raw(idx1), 'o', ...
    'Color', c_reg{1}, ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c_reg{1}, ...
    'LineWidth', 1.0, ...
    'MarkerSize', 4)

plot(D.Date(idx2), D.IceAge_Korosov_raw(idx2), 'o', ...
    'Color', c_reg{2}, ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c_reg{2}, ...
    'LineWidth', 1.0, ...
    'MarkerSize', 4)

plot(D.Date(idx3), D.IceAge_Korosov_raw(idx3), 'o', ...
    'Color', c_reg{3}, ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c_reg{3}, ...
    'LineWidth', 1.0, ...
    'MarkerSize', 4)

% Spatial mean values as lines
h1 = plot(D.Date(idx1), D.IceAge_Korosov_spatialMean(idx1), '-', ...
    'Color', c_reg{1}, ...
    'LineWidth', 2.2);

h2 = plot(D.Date(idx2), D.IceAge_Korosov_spatialMean(idx2), '-', ...
    'Color', c_reg{2}, ...
    'LineWidth', 2.2);

h3 = plot(D.Date(idx3), D.IceAge_Korosov_spatialMean(idx3), '-', ...
    'Color', c_reg{3}, ...
    'LineWidth', 2.2);

hRaw = plot(NaT, NaN, 'ok', ...
    'MarkerFaceColor', 'w', ...
    'LineWidth', 1.0, ...
    'MarkerSize', 4);

hSmooth = plot(NaT, NaN, '-k', ...
    'LineWidth', 2.2);

ylabel('Sea-ice age (years)')
xlabel('Date in 2025')
ylim([0 3])
yticks(0:3)
box on
grid on

legend([h1 h2 h3 hRaw hSmooth], ...
    {'Regime 1','Regime 2','Regime 3', ...
    'Raw nearest grid cell', ...
    sprintf('Spatial mean %d-cell radius', searchRadius)}, ...
    'Location','best', ...
    'FontSize',fs-1, ...
    'Box','off')

datetick(axAge, 'x', 'mmm dd', 'keeplimits')
xtickangle(axAge, 0)

title('Sea-ice age along floe trajectories', ...
    'FontSize',fs, ...
    'FontWeight','normal')

text(axAge, -0.12, 1.05, '(b)', ...
    'Units','normalized', ...
    'FontSize',10)

exportgraphics(gcf, outFig, 'Resolution', 300)

fprintf('Saved figure: %s\n', outFig)

%% Helpers

function [lon, lat, age, units, ageVarName] = readKorosovIceAge(ncfile)

% Exact reader for:
% arctic25km_sea_ice_age_v2p1_YYYYMMDD.nc
%
% File variables:
% x, y, sea_ice_age, status_flag

x = double(ncread(ncfile, "x"));
y = double(ncread(ncfile, "y"));

[X, Y] = meshgrid(x, y);

% meshgrid gives y-by-x orientation.
% Data are stored as x-by-y, so transpose to match sea_ice_age.
X = X';
Y = Y';

[lat, lon] = inversePolarLAEA(X, Y);

ageVarName = "sea_ice_age";
age = double(ncread(ncfile, ageVarName));
age = squeeze(age);

flag = double(ncread(ncfile, "status_flag"));
flag = squeeze(flag);

% Status flag:
% 1 = nominal
% 2 = land
% 3 = invalid
age(flag ~= 1) = NaN;

% Metadata valid range
age(age < 0 | age > 20) = NaN;

units = "years";

end

function [lat, lon] = inversePolarLAEA(x, y)

% Inverse Lambert azimuthal equal-area projection for:
% +proj=laea +lat_0=90 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84
%
% This spherical inverse is accurate enough for plotting and nearest-grid
% extraction at 25 km resolution.

R = 6378137; % m, semi_major_axis from metadata

rho = sqrt(x.^2 + y.^2);

arg = rho ./ (2 * R);
arg(arg > 1) = NaN;

c = 2 .* asin(arg);

lat = 90 - rad2deg(c);
lon = rad2deg(atan2(x, -y));

lon = mod(lon + 180, 360) - 180;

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