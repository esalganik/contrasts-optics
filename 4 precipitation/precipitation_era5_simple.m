%% plot_era5_precipitation_rain_snow.m
%
% Plot ERA5-derived rainfall and snowfall at CONTRASTS floe positions.
%
% Rain/snow classification:
%   Rain  = ERA5 ptype 1 (rain) + 3 (freezing rain)
%   Snow  = ERA5 ptype 5 (snow) + 6 (wet snow)
%   Mixed = ERA5 ptype 4 (ice pellets/mixed) + 7 (rain/snow mix)
%
% Mixed precipitation is not included in rain or snow panels.

clear; clc; close all

% USER SETTINGS

% Floe GPS files
fileGPS326 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P326_data\2025P326_300534067527860_proc.csv';
fileGPS333 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P333_data\2025P333_300534067624300_proc.csv';
fileGPS323 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P323_data\2025P323_300534067521880_proc.csv';

% Polarstern master track
filePS = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\Polarstern\PS149_mastertrack.tab';

% ERA5 files
fileERA5acc  = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-accum.nc';
fileERA5inst = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-instant.nc';

% Output
outputFile = 'precipitation_era5_rain_snow.png';
exportDPI = 300;

% Regime colors
c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

floeNames = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];

% GPS end dates
endDate326 = datetime(2025,8,21);
endDate333 = datetime(2025,8,24);
endDate323 = datetime(2025,8,27);

% Dates before floe GPS are filled with daily Polarstern positions
startDate326 = datetime(2025,7,9);
startDate333 = datetime(2025,7,14);
startDate323 = datetime(2025,7,19);

% READ POLARSTERN DAILY POSITIONS

Tps = readtable(filePS, 'FileType','text', ...
    'Delimiter','\t', 'HeaderLines',21, 'VariableNamingRule','preserve');

t_ps = datetime(Tps{:,1}, 'InputFormat','yyyy-MM-dd''T''HH:mm');
lat_ps = Tps{:,2};
lon_ps = Tps{:,3};

PS = table(t_ps, lat_ps, lon_ps, ...
    'VariableNames', {'time','lat','lon'});

PSd0 = groupsummary(PS, 'time', 'day', {'mean','mean'});
PSd = table( ...
    forceDatetime(PSd0.day_time), ...
    PSd0.mean_lat, ...
    PSd0.mean_lon, ...
    'VariableNames', {'Date','lat','lon'});

% READ FLOE GPS AND MAKE DAILY POSITION TABLE

D326 = readFloeGPS(fileGPS326, endDate326, startDate326, PSd, "Floe1_P326");
D333 = readFloeGPS(fileGPS333, endDate333, startDate333, PSd, "Floe2_P333");
D323 = readFloeGPS(fileGPS323, endDate323, startDate323, PSd, "Floe3_P323");

D = [D326; D333; D323];
D = sortrows(D, {'floe','Date'});

% READ ERA5 PRECIPITATION DATA

era_time_acc = ncTime(fileERA5acc,'valid_time');
era_time_inst = ncTime(fileERA5inst,'valid_time');

era_lat = double(ncread(fileERA5acc,'latitude'));
era_lon = wrapTo180local(double(ncread(fileERA5acc,'longitude')));

tp = double(ncread(fileERA5acc,'tp'));        % total precipitation [m]
ptype = double(ncread(fileERA5inst,'ptype')); % precipitation type

% Sort lon/lat for interp2
[era_lon, ix] = sort(era_lon);
tp = tp(ix,:,:);
ptype = ptype(ix,:,:);

[era_lat, iy] = sort(era_lat);
tp = tp(:,iy,:);
ptype = ptype(:,iy,:);

% Convert total precipitation to mm per hour
tp_mm_hour = tp * 1000;

% INTERPOLATE HOURLY ERA5 TO FLOE POSITIONS

H = table();

for r = 1:height(D)

    thisDate = dateshift(D.Date(r),'start','day');
    idxHour = dateshift(era_time_acc,'start','day') == thisDate;

    if ~any(idxHour)
        continue
    end

    lon0 = wrapTo180local(D.lon(r));
    lat0 = D.lat(r);

    hoursToday = era_time_acc(idxHour);
    ih = find(idxHour);

    for k = 1:numel(ih)

        tp_grid = tp_mm_hour(:,:,ih(k));
        tp_here = interp2(era_lon, era_lat, tp_grid', lon0, lat0, 'linear');

        idxInst = era_time_inst == hoursToday(k);

        if any(idxInst)
            ptype_grid = ptype(:,:,find(idxInst,1));
            ptype_here = interp2(era_lon, era_lat, ptype_grid', lon0, lat0, 'nearest');
        else
            ptype_here = NaN;
        end

        H = [H; table( ...
            hoursToday(k), D.Date(r), D.floe(r), D.lat(r), D.lon(r), ...
            tp_here, ptype_here, ...
            'VariableNames', {'time','Date','floe','lat','lon','tp_mm','ptype'})]; %#ok<AGROW>
    end
end

% CLASSIFY PRECIPITATION TYPE

% simpleType:
%   1 = rain
%   2 = snow
%   3 = mixed
H.simpleType = NaN(height(H),1);

% CLASSIFY PRECIPITATION TYPE

% simpleType:
%   1 = rain-like precipitation
%   2 = snow

H.simpleType = NaN(height(H),1);

% % Rain-like:
% % rain + freezing rain + mixed precipitation + rain/snow mix
% H.simpleType(ismember(round(H.ptype), [1 3 4 7])) = 1;
% 
% % Snow:
% % snow + wet snow
% H.simpleType(ismember(round(H.ptype), [5 6])) = 2;

% Rain:
% rain only
H.simpleType(ismember(round(H.ptype), 1)) = 1;

% Snow:
% snow + wet snow
H.simpleType(ismember(round(H.ptype), [5 6])) = 2;

% 4 = ice pellets/mixed, 7 = rain/snow mix
% Treat mixed precipitation as rain-like wet precipitation
H.simpleType(ismember(round(H.ptype), [1 3 4 7])) = 1;  % rain / freezing rain / mixed
H.simpleType(ismember(round(H.ptype), [5 6])) = 2;      % snow / wet snow

% DAILY AGGREGATION

D.TotalPrecip_mm_day = NaN(height(D),1);
D.Rain_mm_day = NaN(height(D),1);
D.Snow_mm_day = NaN(height(D),1);

precipThresholdHour = 0.05; % mm h^-1

for r = 1:height(D)

    idx = H.Date == D.Date(r) & H.floe == D.floe(r);

    if ~any(idx)
        continue
    end

    D.TotalPrecip_mm_day(r) = sum(H.tp_mm(idx), 'omitnan');

    idxWet = idx & H.tp_mm >= precipThresholdHour & isfinite(H.simpleType);

    D.Rain_mm_day(r) = sum(H.tp_mm(idxWet & H.simpleType == 1), 'omitnan');
    D.Snow_mm_day(r) = sum(H.tp_mm(idxWet & H.simpleType == 2), 'omitnan');
end

% VISIT LABELS

stationLabel = [
    "1A"; "2A"; "3A"
    "1B"; "2B"; "3B"
    "1C"; "2C"; "3C"
    "1D"; "2D"; "3D"
];

startDate = datetime([
    "2025-07-09 06:32"
    "2025-07-14 12:36"
    "2025-07-19 17:45"
    "2025-07-25 16:30"
    "2025-07-30 07:00"
    "2025-08-04 07:28"
    "2025-08-09 13:00"
    "2025-08-12 06:52"
    "2025-08-16 19:55"
    "2025-08-21 16:15"
    "2025-08-23 06:51"
    "2025-08-26 07:10"
], "InputFormat","yyyy-MM-dd HH:mm");

endDate = datetime([
    "2025-07-12 18:25"
    "2025-07-17 17:58"
    "2025-07-22 18:00"
    "2025-07-28 16:40"
    "2025-08-01 20:45"
    "2025-08-06 19:30"
    "2025-08-10 22:07"
    "2025-08-14 17:22"
    "2025-08-18 22:30"
    "2025-08-22 01:00"
    "2025-08-24 18:32"
    "2025-08-27 20:15"
], "InputFormat","yyyy-MM-dd HH:mm");

visitMidDate = startDate + (endDate-startDate)/2;
visitMidDate(12) = startDate(12);

%% FINAL FIGURE: RAIN AND SNOW FROM PRECIPITATION TYPE

figure
set(gcf,'Units','inches','Position',[3 3 8 3.8])

tl = tiledlayout(2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% Panel a: rain
ax1 = nexttile;
hold on; box on

for reg = 1:3
    idx = D.floe == floeNames(reg);
    plot(D.Date(idx), D.Rain_mm_day(idx), '-', ...
        'LineWidth',2, ...
        'Color',c_reg{reg});
end

ylabel({'Rainfall'; '(mm day^{-1})'})
ylim([0 10])
legend({'Regime 1','Regime 2','Regime 3'}, ...
    'Location','west','Box','off')

datetick(ax1,'x','mmm dd')
ax1.XTickLabel = [];

text(ax1,-0.08,1.05,'(a)', ...
    'Units','normalized', ...
    'FontSize',9)

yl = ylim(ax1);
for k = 1:numel(stationLabel)
    text(ax1, visitMidDate(k), yl(2)*0.96, stationLabel(k), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',8)
end

% Panel b: snow
ax2 = nexttile;
hold on; box on

for reg = 1:3
    idx = D.floe == floeNames(reg);
    plot(D.Date(idx), D.Snow_mm_day(idx), '-', ...
        'LineWidth',2, ...
        'Color',c_reg{reg});
end

ylabel({'Snow'; '(mm day^{-1})'})
ylim([0 10])

datetick(ax2,'x','mmm dd')

text(ax2,-0.08,1.05,'(b)', ...
    'Units','normalized', ...
    'FontSize',9)

yl = ylim(ax2);
for k = 1:numel(stationLabel)
    text(ax2, visitMidDate(k), yl(2)*0.96, stationLabel(k), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',8)
end

linkaxes([ax1 ax2],'x')
xlim([datetime(2025,7,6) datetime(2025,8,31)])

exportgraphics(gcf, outputFile, 'Resolution', exportDPI)

fprintf('\nSaved figure: %s\n', outputFile)

%% LOCAL FUNCTIONS

function Dnew = readFloeGPS(fileGPS, endDate, startDate, PSd, floeName)

G = readtable(fileGPS, 'ReadVariableNames', false);

t = datetime(G.Var1, 'InputFormat','yyyy-MM-dd''T''HH:mm:ss');
lat = G.Var2;
lon = G.Var3;

idx = t <= endDate;
t = t(idx);
lat = lat(idx);
lon = lon(idx);

Tin = table(t, lat, lon, 'VariableNames', {'t','lat','lon'});
Td = groupsummary(Tin, 't', 'day', {'mean','mean'});

Dfloe = table( ...
    forceDatetime(Td.day_t), ...
    Td.GroupCount, ...
    Td.mean_lat, ...
    Td.mean_lon, ...
    'VariableNames', {'Date','N','lat','lon'});

Dnew = prependMissing(Dfloe, startDate, PSd, floeName);

end

function Dnew = prependMissing(Dfloe, startDate, PSd, floeName)

allDates = (startDate : days(1) : max(Dfloe.Date))';

Dnew = table( ...
    allDates, ...
    NaN(size(allDates)), ...
    NaN(size(allDates)), ...
    NaN(size(allDates)), ...
    'VariableNames', {'Date','N','lat','lon'});

[~, ia, ib] = intersect(Dnew.Date, Dfloe.Date);
Dnew.N(ia) = Dfloe.N(ib);
Dnew.lat(ia) = Dfloe.lat(ib);
Dnew.lon(ia) = Dfloe.lon(ib);

missing = isnan(Dnew.lat);
[~, ia2, ib2] = intersect(Dnew.Date(missing), PSd.Date);

idxMissing = find(missing);
Dnew.lat(idxMissing(ia2)) = PSd.lat(ib2);
Dnew.lon(idxMissing(ia2)) = PSd.lon(ib2);
Dnew.N(idxMissing(ia2)) = 1;

Dnew.floe = repmat(floeName, height(Dnew), 1);

end

function dt = forceDatetime(x)

if isdatetime(x)
    dt = x;
elseif iscell(x)
    dt = vertcat(x{:});
elseif iscategorical(x)
    dt = datetime(string(x));
elseif isstring(x) || ischar(x)
    dt = datetime(x);
else
    error('Unsupported date format in groupsummary output')
end

dt = dateshift(dt, 'start','day');

end

function t = ncTime(ncfile,varname)

x = double(ncread(ncfile,varname));
u = string(ncreadatt(ncfile,varname,'units'));

ref = strtrim(extractAfter(u,"since"));

if strlength(ref) == 10
    ref = ref + " 00:00:00";
end

t0 = datetime(ref,'InputFormat','yyyy-MM-dd HH:mm:ss');

if startsWith(u,"seconds")
    t = t0 + seconds(x);
elseif startsWith(u,"hours")
    t = t0 + hours(x);
elseif startsWith(u,"days")
    t = t0 + days(x);
else
    error("Unsupported NetCDF time units: %s",u)
end

t = t(:);

end

function lon = wrapTo180local(lon)

lon = mod(lon + 180, 360) - 180;

end