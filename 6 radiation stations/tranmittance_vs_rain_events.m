%% plot_rain_snow_station_transmittance_3x3.m
%
% Combined 3x3 figure:
%
%   Rows:
%       Regime 1
%       Regime 2
%       Regime 3
%
%   Columns:
%       1. ERA5 rainfall
%       2. ERA5 snowfall
%       3. Radiation-station-derived broadband transmittance
%
% Radiation-station processing:
%   1. Match cleaned BB2 incoming and transmitted values back to BB1 timestamps.
%   2. Join incoming and transmitted data at common timestamps.
%   3. Calculate instantaneous transmittance:
%        tau = transmitted / incoming
%   4. Average instantaneous transmittance by day.
%
% ERA5 precipitation processing:
%   Rain-like precipitation:
%       ptype 1 = rain
%       ptype 3 = freezing rain
%       ptype 4 = ice pellets / mixed
%       ptype 7 = rain/snow mix
%
%   Snow-like precipitation:
%       ptype 5 = snow
%       ptype 6 = wet snow
%
% If you do NOT want mixed precipitation included in rain,
% change rainPtypes below to [1 3].

clear; close all; clc

% USER SETTINGS

% -------------------------------------------------------------------------
% Radiation-station files
% -------------------------------------------------------------------------

stationFiles = [
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R29_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R30_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R31_merged.mat"
];

stationNames = ["2025R29"; "2025R30"; "2025R31"];
regimeNames  = ["Regime 1"; "Regime 2"; "Regime 3"];

% -------------------------------------------------------------------------
% Floe GPS files
% -------------------------------------------------------------------------

fileGPS326 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P326_data\2025P326_300534067527860_proc.csv';
fileGPS333 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P333_data\2025P333_300534067624300_proc.csv';
fileGPS323 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P323_data\2025P323_300534067521880_proc.csv';

% Polarstern master track
filePS = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\Polarstern\PS149_mastertrack.tab';

% ERA5 files
fileERA5acc  = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-accum.nc';
fileERA5inst = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-instant.nc';

% -------------------------------------------------------------------------
% Output
% -------------------------------------------------------------------------

outputFile = 'rain_snow_station_transmittance_3x3.png';
exportDPI = 300;

% -------------------------------------------------------------------------
% Plot dates
% -------------------------------------------------------------------------

xStart = datetime(2025,7,6);
xEnd   = datetime(2025,8,31);

x1 = datenum(xStart);
x2 = datenum(xEnd);

% -------------------------------------------------------------------------
% Colors
% -------------------------------------------------------------------------

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

floeNames = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];

% -------------------------------------------------------------------------
% Radiation-station filtering
% -------------------------------------------------------------------------

minIncoming = 20;        % W m^-2
maxTransmittance = 0.5;  % remove unrealistic values
smoothWindow = 1;        % days; set to 1 for no smoothing

% -------------------------------------------------------------------------
% ERA5 precipitation classification
% -------------------------------------------------------------------------

precipThresholdHour = 0.05;  % mm h^-1

% Include mixed precipitation as rain-like, as in your current script.
% To exclude mixed precipitation from rain, use:
% rainPtypes = [1 3];
rainPtypes = [1 3 4 7];

snowPtypes = [5 6];

% -------------------------------------------------------------------------
% Floe GPS date ranges
% -------------------------------------------------------------------------

gpsEndDate326 = datetime(2025,8,21);
gpsEndDate333 = datetime(2025,8,24);
gpsEndDate323 = datetime(2025,8,27);

startDate326 = datetime(2025,7,9);
startDate333 = datetime(2025,7,14);
startDate323 = datetime(2025,7,19);

% READ POLARSTERN DAILY POSITIONS

Tps = readtable(filePS, ...
    'FileType','text', ...
    'Delimiter','\t', ...
    'HeaderLines',21, ...
    'VariableNamingRule','preserve');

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

D326 = readFloeGPS(fileGPS326, gpsEndDate326, startDate326, PSd, "Floe1_P326");
D333 = readFloeGPS(fileGPS333, gpsEndDate333, startDate333, PSd, "Floe2_P333");
D323 = readFloeGPS(fileGPS323, gpsEndDate323, startDate323, PSd, "Floe3_P323");

D = [D326; D333; D323];
D = sortrows(D, {'floe','Date'});

% READ ERA5 PRECIPITATION DATA

era_time_acc  = ncTime(fileERA5acc,  'valid_time');
era_time_inst = ncTime(fileERA5inst, 'valid_time');

era_lat = double(ncread(fileERA5acc,'latitude'));
era_lon = wrapTo180local(double(ncread(fileERA5acc,'longitude')));

tp    = double(ncread(fileERA5acc,'tp'));       % total precipitation [m]
ptype = double(ncread(fileERA5inst,'ptype'));   % precipitation type

% Sort longitude and latitude for interp2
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

    thisDate = dateshift(D.Date(r), 'start', 'day');
    idxHour = dateshift(era_time_acc, 'start', 'day') == thisDate;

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

% CLASSIFY AND AGGREGATE DAILY PRECIPITATION

H.simpleType = NaN(height(H),1);

% 1 = rain-like
H.simpleType(ismember(round(H.ptype), rainPtypes)) = 1;

% 2 = snow-like
H.simpleType(ismember(round(H.ptype), snowPtypes)) = 2;

D.TotalPrecip_mm_day = NaN(height(D),1);
D.Rain_mm_day        = NaN(height(D),1);
D.Snow_mm_day        = NaN(height(D),1);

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

% READ BB2 STATION DATA AND CALCULATE DAILY TRANSMITTANCE

Tall = table();

for s = 1:numel(stationFiles)

    S = load(stationFiles(s));

    t_raw = datetime(S.gps.time(:), 'ConvertFrom','datenum');

    % Cleaned BB2 incoming with timestamps
    [tIn, incoming] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.incom_bb_1, ...
        S.data_f.incom_bb_2);

    % Cleaned BB2 transmitted with timestamps
    [tTr, transmitted] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.irrad_bb_1, ...
        S.data_f.irrad_bb_2);

    Tin = table(tIn, incoming, ...
        'VariableNames', {'time','Incoming'});

    Ttr = table(tTr, transmitted, ...
        'VariableNames', {'time','Transmitted'});

    % Only use timestamps where both signals are available
    Tinst = innerjoin(Tin, Ttr, 'Keys','time');

    % Instantaneous transmittance
    Tinst.Transmittance = Tinst.Transmitted ./ Tinst.Incoming;

    % Quality control
    Tinst.Transmittance(Tinst.Incoming < minIncoming) = NaN;
    Tinst.Transmittance(Tinst.Transmittance < 0) = NaN;
    Tinst.Transmittance(Tinst.Transmittance > maxTransmittance) = NaN;

    % Daily mean of instantaneous transmittance
    Tinst.Date = dateshift(Tinst.time, 'start','day');

    G = groupsummary(Tinst, 'Date', 'mean', ...
        {'Incoming','Transmitted','Transmittance'});

    T = table();
    T.Date          = G.Date;
    T.Incoming      = G.mean_Incoming;
    T.Transmitted   = G.mean_Transmitted;
    T.Transmittance = G.mean_Transmittance;

    % Optional smoothing
    if smoothWindow > 1
        T.TransmittanceSmooth = movmean(T.Transmittance, ...
            smoothWindow, 'omitnan');
    else
        T.TransmittanceSmooth = T.Transmittance;
    end

    T.station    = repmat(stationNames(s), height(T), 1);
    T.regime     = repmat(s, height(T), 1);
    T.regimeName = repmat(regimeNames(s), height(T), 1);

    Tall = [Tall; T]; %#ok<AGROW>

end

% VISIT LABELS

stationLabel = [
    "1A"; "2A"; "3A"
    "1B"; "2B"; "3B"
    "1C"; "2C"; "3C"
    "1D"; "2D"; "3D"
];

visitStart = datetime([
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

visitEnd = datetime([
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

visitMidDate = visitStart + (visitEnd - visitStart)/2;
visitMidDate(12) = visitStart(12);

visitNum = datenum(visitMidDate);

visitColors = zeros(numel(stationLabel),3);
for k = 1:numel(stationLabel)
    thisReg = str2double(extractBefore(stationLabel(k),2));
    visitColors(k,:) = c_reg{thisReg};
end

%% FINAL FIGURE: 3 x 3 PANELS
% Columns = regimes
% Rows    = rain, snow, station transmittance

close all

figure
set(gcf, 'Units','inches', 'Position',[2 2 10.5 7.2])

tl = tiledlayout(3,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

ax = gobjects(3,3);

panelLetters = ["(a)","(b)","(c)"; ...
                "(d)","(e)","(f)"; ...
                "(g)","(h)","(i)"];

rainYLim = [0 10];
snowYLim = [0 10];
tauYLim  = [0 0.25];

lineWidthMain = 1.5;

for reg = 1:3

    idxP = D.floe == floeNames(reg);
    idxS = Tall.regime == reg;

    % ---------------------------------------------------------------------
    % Row 1: rainfall
    % ---------------------------------------------------------------------

    ax(1,reg) = nexttile(reg);
    hold on; box on

    plot(D.Date(idxP), D.Rain_mm_day(idxP), '-', ...
        'Color', c_reg{reg}, ...
        'LineWidth', lineWidthMain)

    xlim([xStart xEnd])
    ylim(rainYLim)

    title(sprintf('Regime %d', reg), ...
        'FontWeight','normal')

    if reg == 1
        ylabel({'Rainfall'; '(mm w.e. day^{-1})'})
    end

    text(-0.12, 1.05, panelLetters(1,reg), ...
        'Units','normalized', ...
        'FontSize',9)

    % ---------------------------------------------------------------------
    % Row 2: snowfall
    % ---------------------------------------------------------------------

    ax(2,reg) = nexttile(3 + reg);
    hold on; box on

    plot(D.Date(idxP), D.Snow_mm_day(idxP), '-', ...
        'Color', c_reg{reg}, ...
        'LineWidth', lineWidthMain)

    xlim([xStart xEnd])
    ylim(snowYLim)

    if reg == 1
        ylabel({'Snowfall'; '(mm w.e. day^{-1})'})
    end

    text(-0.12, 1.05, panelLetters(2,reg), ...
        'Units','normalized', ...
        'FontSize',9)

    % ---------------------------------------------------------------------
    % Row 3: radiation-station transmittance
    % ---------------------------------------------------------------------

    ax(3,reg) = nexttile(6 + reg);
    hold on; box on

    plot(Tall.Date(idxS), Tall.TransmittanceSmooth(idxS), '-', ...
        'Color', c_reg{reg}, ...
        'LineWidth', lineWidthMain)

    xlim([xStart xEnd])
    ylim(tauYLim)

    if reg == 1
        ylabel({'Transmittance'; '(-)'})
    end

    xlabel('Date')

    text(-0.12, 1.05, panelLetters(3,reg), ...
        'Units','normalized', ...
        'FontSize',9)

end

% Shared formatting

tickDates = datetime(2025,7,15):caldays(14):datetime(2025,8,26);

for row = 1:3
    for reg = 1:3

        set(ax(row,reg), 'FontSize', 9)

        xlim(ax(row,reg), [xStart xEnd])
        ax(row,reg).XTick = tickDates;
        ax(row,reg).XTickLabelRotation = 0;

        if row < 3
            ax(row,reg).XTickLabel = [];
        else
            ax(row,reg).XTickLabel = cellstr(datestr(tickDates, 'mmm dd'));
        end

    end
end

linkaxes(ax(:), 'x')

% Optional visit labels
% Only labels belonging to the regime column are shown.

showVisitLabels = true;

if showVisitLabels

    for reg = 1:3

        for row = 1:3

            yl = ylim(ax(row,reg));

            for k = 1:numel(stationLabel)

                thisReg = str2double(extractBefore(stationLabel(k),2));

                if thisReg ~= reg
                    continue
                end

                text(ax(row,reg), visitMidDate(k), yl(2)*0.94, stationLabel(k), ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','top', ...
                    'FontSize',7.5, ...
                    'Color', c_reg{reg}, ...
                    'FontWeight','normal')
            end
        end
    end
end

% Optional event markers without datenum

showEventMarkers = true;

if showEventMarkers

    % Snow before 1B
    snowStart = datetime(2025,7,22);
    snowEnd   = datetime(2025,7,25);

    idxEvent = D.floe == floeNames(1) & ...
               D.Date >= snowStart & ...
               D.Date <= snowEnd;

    if any(idxEvent)
        [~, imax] = max(D.Snow_mm_day(idxEvent));
        eventDates = D.Date(idxEvent);
        eventVals  = D.Snow_mm_day(idxEvent);

        plot(ax(2,1), eventDates(imax), eventVals(imax), 'o', ...
            'MarkerSize',6, ...
            'MarkerFaceColor', c_reg{1}, ...
            'MarkerEdgeColor','k', ...
            'LineWidth',0.8)

        text(ax(2,1), datetime(2025,7,24), 3.0, ...
            'Snow before 1B', ...
            'HorizontalAlignment','right', ...
            'VerticalAlignment','middle', ...
            'FontSize',8, ...
            'Color', c_reg{1})
    end

    % Rain before 3B
    rainStart = datetime(2025,8,4);
    rainEnd   = datetime(2025,8,6);

    idxEvent = D.floe == floeNames(3) & ...
               D.Date >= rainStart & ...
               D.Date <= rainEnd;

    if any(idxEvent)
        [~, imax] = max(D.Rain_mm_day(idxEvent));
        eventDates = D.Date(idxEvent);
        eventVals  = D.Rain_mm_day(idxEvent);

        plot(ax(1,3), eventDates(imax), eventVals(imax), 'o', ...
            'MarkerSize',6, ...
            'MarkerFaceColor', c_reg{3}, ...
            'MarkerEdgeColor','k', ...
            'LineWidth',0.8)

        text(ax(1,3), datetime(2025,8,4,12,0,0), 7.5, ...
            'Rain before 3B', ...
            'HorizontalAlignment','right', ...
            'VerticalAlignment','middle', ...
            'FontSize',8, ...
            'Color', c_reg{3})
    end

end

% Export

exportgraphics(gcf, outputFile, 'Resolution', exportDPI)

fprintf('\nSaved figure: %s\n', outputFile)

%% Export

exportgraphics(gcf, outputFile, 'Resolution', exportDPI)

fprintf('\nSaved figure: %s\n', outputFile)

%% LOCAL FUNCTIONS

function [t, x] = signalFromCleaned(t_raw, rawSignal, cleanSignal)

rawSignal = double(rawSignal(:));
cleanSignal = double(cleanSignal(:));
t_raw = t_raw(:);

n = min(numel(t_raw), numel(rawSignal));

if numel(t_raw) ~= numel(rawSignal)
    warning('Raw time length (%d) and raw signal length (%d) differ. Truncating to %d samples before matching.', ...
        numel(t_raw), numel(rawSignal), n)
end

t_raw = t_raw(1:n);
rawSignal = rawSignal(1:n);

[~, keepIdx] = matchCleanToRaw(t_raw, rawSignal, cleanSignal);

t = t_raw(keepIdx);
x = cleanSignal(:);

n2 = min(numel(t), numel(x));
t = t(1:n2);
x = x(1:n2);

good = isfinite(x) & ~isnat(t);

t = t(good);
x = x(good);

end

function [t, keepIdx] = matchCleanToRaw(t_raw, rawSignal, cleanSignal)

rawSignal = double(rawSignal(:));
cleanSignal = double(cleanSignal(:));
t_raw = t_raw(:);

keepIdx = NaN(size(cleanSignal));
j0 = 1;

for j = 1:numel(cleanSignal)

    if j0 > numel(rawSignal)
        warning('Reached end of raw signal before matching all cleaned values.')
        break
    end

    ii = find(abs(rawSignal(j0:end) - cleanSignal(j)) < 1e-10, ...
        1, 'first');

    if isempty(ii)
        warning('Could not match clean signal value %d to raw signal. Skipping.', j)
        continue
    end

    keepIdx(j) = j0 + ii - 1;
    j0 = keepIdx(j) + 1;

end

valid = ~isnan(keepIdx);
keepIdx = keepIdx(valid);
keepIdx = keepIdx(:);

t = t_raw(keepIdx);

end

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

Dnew.N(ia)   = Dfloe.N(ib);
Dnew.lat(ia) = Dfloe.lat(ib);
Dnew.lon(ia) = Dfloe.lon(ib);

missing = isnan(Dnew.lat);

[~, ia2, ib2] = intersect(Dnew.Date(missing), PSd.Date);

idxMissing = find(missing);

Dnew.lat(idxMissing(ia2)) = PSd.lat(ib2);
Dnew.lon(idxMissing(ia2)) = PSd.lon(ib2);
Dnew.N(idxMissing(ia2))   = 1;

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

function shadeEvent(ax, t1, t2, yMax, shadeColor, shadeAlpha)

p = patch(ax, ...
    [t1 t2 t2 t1], ...
    [0 0 yMax yMax], ...
    shadeColor, ...
    'EdgeColor','none', ...
    'FaceAlpha', shadeAlpha, ...
    'HandleVisibility','off');

uistack(p,'bottom')

end