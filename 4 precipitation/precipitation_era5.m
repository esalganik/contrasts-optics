%% plot_heat_budget_clean.m
%
% Clean script that only produces the final heat-budget figure from the original script:
%   (a) basal melt heat flux / OHF
%   (b) open-water absorbed shortwave flux
%   (c) transmitted shortwave flux through sea ice
%
% Required input files:
%   - Floe GPS CSV files
%   - AMSR2 SIC HDF files and LongitudeLatitudeGrid-n6250-Arctic.hdf
%   - ERA5 SSRD NetCDF file
%   - Radiation station merged MAT files
%   - SIMBA NetCDF files
%   - PS149_mastertrack.tab
%
% Update paths in the USER SETTINGS block if needed.

clear; clc; close all

% USER SETTINGS

% --- Floe GPS files
fileGPS326 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P326_data\2025P326_300534067527860_proc.csv';
fileGPS333 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P333_data\2025P333_300534067624300_proc.csv';
fileGPS323 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P323_data\2025P323_300534067521880_proc.csv';

% --- Polarstern master track
filePS = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\Polarstern\PS149_mastertrack.tab';

% --- AMSR2 SIC
sicFolder = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\AMSR2_SIC';
gridFile  = fullfile(sicFolder, 'LongitudeLatitudeGrid-n6250-Arctic.hdf');
sicRadiusPixels = 2;

% --- ERA5 shortwave radiation
fileERA5 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\era5_sr.nc';

% --- Radiation stations
stationFiles = [
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R29_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R30_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R31_merged.mat"
];

stationNames = ["2025R29"; "2025R30"; "2025R31"];

% --- SIMBA data
simbaDir = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SIMBA';
buoyIDs = {'T143','T144','T145','T135','T136'};

% --- Physics and plotting
alpha_ow = 0.066;        % open-water albedo
Lvol = 260e6;            % effective volumetric latent heat [J m^-3]
smoothWindow = 7;        % smoothing window for final plot [days]
exportDPI = 300;
outputFile = 'heat_budget_components.png';

% Regime colors
c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

% Floe labels and dates
floeNames = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];

% GPS end dates used in the original script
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

% READ FLOE GPS AND MAKE DAILY TABLE

D326 = readFloeGPS(fileGPS326, endDate326, startDate326, PSd, "Floe1_P326");
D333 = readFloeGPS(fileGPS333, endDate333, startDate333, PSd, "Floe2_P333");
D323 = readFloeGPS(fileGPS323, endDate323, startDate323, PSd, "Floe3_P323");

D = [D326; D333; D323];
D = sortrows(D, {'floe','Date'});

%% HOURLY ERA5 PRECIPITATION, SNOWFALL, AND PRECIPITATION TYPE

fileERA5acc  = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-accum.nc';
fileERA5inst = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-instant.nc';

% Check variable names once:
% ncdisp(fileERA5acc)
% ncdisp(fileERA5inst)

% --- Time and coordinates
era_time_acc = ncTime(fileERA5acc,'valid_time');
era_lat = double(ncread(fileERA5acc,'latitude'));
era_lon = wrapTo180local(double(ncread(fileERA5acc,'longitude')));

era_time_inst = ncTime(fileERA5inst,'valid_time');

% --- Read hourly variables
tp = double(ncread(fileERA5acc,'tp'));       % total precipitation [m]
sf = double(ncread(fileERA5acc,'sf'));       % snowfall [m water equivalent]
ptype = double(ncread(fileERA5inst,'ptype')); % precipitation type, code table 4.201

% --- Sort lon/lat for interp2
[era_lon, ix] = sort(era_lon);
tp = tp(ix,:,:);
sf = sf(ix,:,:);
ptype = ptype(ix,:,:);

[era_lat, iy] = sort(era_lat);
tp = tp(:,iy,:);
sf = sf(:,iy,:);
ptype = ptype(:,iy,:);

% --- Convert accumulated hourly values to mm
tp_mm_hour = tp * 1000;
sf_mm_hour = sf * 1000;

%% INTERPOLATE HOURLY ERA5 TO FLOE POSITIONS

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
        sf_grid = sf_mm_hour(:,:,ih(k));

        tp_here = interp2(era_lon, era_lat, tp_grid', lon0, lat0, 'linear');
        sf_here = interp2(era_lon, era_lat, sf_grid', lon0, lat0, 'linear');

        % precipitation type from instant file
        idxInst = era_time_inst == hoursToday(k);

        if any(idxInst)
            ptype_grid = ptype(:,:,find(idxInst,1));
            ptype_here = interp2(era_lon, era_lat, ptype_grid', lon0, lat0, 'nearest');
        else
            ptype_here = NaN;
        end

        H = [H; table( ...
            hoursToday(k), D.Date(r), D.floe(r), D.lat(r), D.lon(r), ...
            tp_here, sf_here, ptype_here, ...
            'VariableNames', {'time','Date','floe','lat','lon', ...
                              'tp_mm','sf_mm','ptype'})]; %#ok<AGROW>
    end
end

% DAILY AGGREGATION FOR PLOTTING

D.Precip_mm_day = NaN(height(D),1);
D.Snowfall_mm_day = NaN(height(D),1);
D.PrecipType = NaN(height(D),1);

precipThresholdHour = 0.05; % mm hour^-1

for r = 1:height(D)

    idx = H.Date == D.Date(r) & H.floe == D.floe(r);

    if ~any(idx)
        continue
    end

    D.Precip_mm_day(r) = sum(H.tp_mm(idx),'omitnan');
    D.Snowfall_mm_day(r) = sum(H.sf_mm(idx),'omitnan');

    % Daily precipitation type = type during the largest precipitation event

    idxWet = idx & H.tp_mm >= precipThresholdHour & isfinite(H.ptype);

    if any(idxWet)

        precip = H.tp_mm(idxWet);
        ptype  = round(H.ptype(idxWet));

        [~,imax] = max(precip);

        D.PrecipType(r) = ptype(imax);

    end
end

%% Visit labels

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

%% FINAL FIGURE: PRECIPITATION, SNOWFALL, AND TYPE

% Thresholds
precipThreshold = 0.05; % mm day^-1
isPrecip = D.Precip_mm_day >= precipThreshold;

% Optional derived rainfall
D.Rainfall_mm_day = D.Precip_mm_day - D.Snowfall_mm_day;
D.Rainfall_mm_day(D.Rainfall_mm_day < 0) = 0;

% Figure
figure
set(gcf,'Units','inches','Position',[3 3 8 5.2])

tl = tiledlayout(5,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% Panel a: total precipitation

ax1 = nexttile([2 1]);   % precipitation: double height
hold on
box on

for reg = 1:3
    idx = D.floe == floeNames(reg);

    plot(D.Date(idx), D.Precip_mm_day(idx), '-', ...
        'LineWidth',2, ...
        'Color',c_reg{reg});
end

ylabel({'Total precip.'; '(mm day^{-1})'})
legend({'Regime 1','Regime 2','Regime 3'}, ...
    'Location','west','Box','off')

% xlim([datetime(2025,7,9) datetime(2025,8,27)])
% datetick(ax1,'x','mmm dd','keeplimits')
% ax1.XTickLabel = [];
datetick(ax1,'x','mmm dd'); ax1.XTickLabel = [];

text(ax1,-0.08,1.05,'(a)', ...
    'Units','normalized', ...
    'FontSize',9)

% Visit labels (panel a)
yl = ylim(ax1);
for k = 1:numel(stationLabel)
    yNow = yl(2)*0.96;
    text(ax1, visitMidDate(k), yNow, stationLabel(k), ...   % <-- ax1 added
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',8)
end

% Panel b: snowfall

ax2 = nexttile([2 1]);   % snowfall: double height
hold on
box on

for reg = 1:3
    idx = D.floe == floeNames(reg);

    plot(D.Date(idx), D.Snowfall_mm_day(idx), '-', ...
        'LineWidth',2, ...
        'Color',c_reg{reg});
end

ylabel({'Snowfall'; '(mm day^{-1})'})

datetick(ax2,'x','mmm dd'); ax2.XTickLabel = [];
ylim(ax2,[0 10]);   % set AFTER datetick so it isn't reset

text(ax2,-0.08,1.05,'(b)', ...
    'Units','normalized', ...
    'FontSize',9)

% Visit labels (panel b) — ax2 explicit in both ylim and text()
yl = ylim(ax2);
for k = 1:numel(stationLabel)
    yNow = yl(2)*0.96;
    text(ax2, visitMidDate(k), yNow, stationLabel(k), ...   % <-- ax2 added
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',8)
end

% Panel c: precipitation type, compact panel

ax3 = nexttile;
hold on
box on

ypos = [3 2 1];

for reg = 1:3

    idxReg = D.floe == floeNames(reg);
    idx = idxReg & isPrecip & isfinite(D.PrecipType);

    % 1 = Rain
    ii = idx & D.PrecipType == 1;
    scatter(D.Date(ii), ypos(reg)*ones(sum(ii),1), 36, 'o', 'filled', ...
        'MarkerFaceColor', c_reg{reg}, 'MarkerEdgeColor', 'k')

    % 2 = Thunderstorm
    ii = idx & D.PrecipType == 2;
    scatter(D.Date(ii), ypos(reg)*ones(sum(ii),1), 40, 'x', ...
        'MarkerEdgeColor', c_reg{reg}, 'LineWidth', 1.2)

    % 3 = Freezing rain
    ii = idx & D.PrecipType == 3;
    scatter(D.Date(ii), ypos(reg)*ones(sum(ii),1), 40, 'd', 'filled', ...
        'MarkerFaceColor', c_reg{reg}, 'MarkerEdgeColor', 'k')

    % 4 = Mixed/ice
    ii = idx & D.PrecipType == 4;
    scatter(D.Date(ii), ypos(reg)*ones(sum(ii),1), 40, 's', 'filled', ...
        'MarkerFaceColor', c_reg{reg}, 'MarkerEdgeColor', 'k')

    % 5 = Snow
    ii = idx & D.PrecipType == 5;
    scatter(D.Date(ii), ypos(reg)*ones(sum(ii),1), 40, '^', 'filled', ...
        'MarkerFaceColor', c_reg{reg}, 'MarkerEdgeColor', 'k')

    % 6 = Wet snow
    ii = idx & D.PrecipType == 6;
    scatter(D.Date(ii), ypos(reg)*ones(sum(ii),1), 40, 'v', 'filled', ...
        'MarkerFaceColor', c_reg{reg}, 'MarkerEdgeColor', 'k')

    % 7 = Rain/snow mix
    ii = idx & D.PrecipType == 7;
    scatter(D.Date(ii), ypos(reg)*ones(sum(ii),1), 42, 'p', 'filled', ...
        'MarkerFaceColor', c_reg{reg}, 'MarkerEdgeColor', 'k')
end

ylim([0.5 3.5])
yticks([1 2 3])
yticklabels({'R3','R2','R1'})

ylabel('Type')

% xlim([datetime(2025,7,9) datetime(2025,8,27)])
% datetick(ax3,'x','mmm dd','keeplimits')
datetick(ax3,'x','mmm dd');

text(ax3,-0.08,1.10,'(c)', ...
    'Units','normalized', ...
    'FontSize',9)

% Legend for precipitation type, only shown types

legendHandles = [];
legendLabels  = {};

if any(D.PrecipType == 1)
    h = scatter(NaN,NaN,36,'o','filled', ...
        'MarkerFaceColor',[0.6 0.6 0.6], ...
        'MarkerEdgeColor','k');
    legendHandles(end+1) = h;
    legendLabels{end+1} = 'Rain';
end

if any(D.PrecipType == 2)
    h = scatter(NaN,NaN,40,'x', ...
        'MarkerEdgeColor',[0.6 0.6 0.6], ...
        'LineWidth',1.2);
    legendHandles(end+1) = h;
    legendLabels{end+1} = 'Thunderstorm';
end

if any(D.PrecipType == 3)
    h = scatter(NaN,NaN,40,'d','filled', ...
        'MarkerFaceColor',[0.6 0.6 0.6], ...
        'MarkerEdgeColor','k');
    legendHandles(end+1) = h;
    legendLabels{end+1} = 'Freezing rain';
end

if any(D.PrecipType == 4)
    h = scatter(NaN,NaN,40,'s','filled', ...
        'MarkerFaceColor',[0.6 0.6 0.6], ...
        'MarkerEdgeColor','k');
    legendHandles(end+1) = h;
    legendLabels{end+1} = 'Mixed/ice';
end

if any(D.PrecipType == 5)
    h = scatter(NaN,NaN,40,'^','filled', ...
        'MarkerFaceColor',[0.6 0.6 0.6], ...
        'MarkerEdgeColor','k');
    legendHandles(end+1) = h;
    legendLabels{end+1} = 'Snow';
end

if any(D.PrecipType == 6)
    h = scatter(NaN,NaN,40,'v','filled', ...
        'MarkerFaceColor',[0.6 0.6 0.6], ...
        'MarkerEdgeColor','k');
    legendHandles(end+1) = h;
    legendLabels{end+1} = 'Wet snow';
end

if any(D.PrecipType == 7)
    h = scatter(NaN,NaN,42,'p','filled', ...
        'MarkerFaceColor',[0.6 0.6 0.6], ...
        'MarkerEdgeColor','k');
    legendHandles(end+1) = h;
    legendLabels{end+1} = 'Rain/snow mix';
end

if ~isempty(legendHandles)
    legend(legendHandles, legendLabels, ...
        'Location','southoutside', ...
        'Orientation','horizontal', ...
        'Box','off')
end

linkaxes([ax1 ax2 ax3],'x')
ylim(ax2,[0 10])

exportgraphics(gcf,'precipitation_era5.png','Resolution',300)

fprintf('\nSaved figure: precipitation_snowfall_type.png\n')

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

% Some ERA5 files say: seconds since 1970-01-01
% Add midnight if time is missing.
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

function t = epochDaysToDatetime(timeDays)

timeDays = double(timeDays(:));
t = datetime(1970,1,1,0,0,0) + days(timeDays);

end

function [t, keepIdx] = matchCleanToRaw(t_raw, rawSignal, cleanSignal)

keepIdx = NaN(size(cleanSignal));
j0 = 1;

for j = 1:numel(cleanSignal)

    ii = find(abs(rawSignal(j0:end) - cleanSignal(j)) < 1e-10, 1, 'first');

    if isempty(ii)
        error('Could not match clean signal value %d to raw signal.', j)
    end

    keepIdx(j) = j0 + ii - 1;
    j0 = keepIdx(j) + 1;
end

t = t_raw(keepIdx);

end

function lon = wrapTo180local(lon)

lon = mod(lon + 180, 360) - 180;

end

function addMeanText(ax, Budget, varName, titleText, c_reg, side)

m1 = mean(Budget.(varName)(Budget.regime == 1), 'omitnan');
m2 = mean(Budget.(varName)(Budget.regime == 2), 'omitnan');
m3 = mean(Budget.(varName)(Budget.regime == 3), 'omitnan');

txt = sprintf('%s\nR1: %.1f W m^{-2}\nR2: %.1f W m^{-2}\nR3: %.1f W m^{-2}', ...
    titleText, m1, m2, m3);

if strcmpi(side, 'right')
    x = 0.98;
    hAlign = 'right';
else
    x = 0.02;
    hAlign = 'left';
end

text(ax, x, 0.95, txt, ...
    'Units','normalized', ...
    'HorizontalAlignment', hAlign, ...
    'VerticalAlignment','top', ...
    'FontSize', 8)

% Add small colored regime markers near the mean text for visual consistency.
% Kept deliberately simple to avoid clutter.
unusedColors = c_reg; %#ok<NASGU>

end
