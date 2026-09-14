%% plot_albedo_rain_snow_events_by_regime.m
%
% One panel per regime:
%   Left axis  = radiation-station-derived albedo
%   Right axis = ERA5 precipitation events
%
% Rain is shown as reddish upward vertical lines.
% Snow is shown as blueish downward vertical lines.
%
% Mixed precipitation is excluded:
%   Rain-like: ptype 1 = rain, ptype 3 = freezing rain
%   Snow-like: ptype 5 = snow, ptype 6 = wet snow
%
% Excluded:
%   ptype 4 = ice pellets / mixed
%   ptype 7 = rain/snow mix
%
% OPTIMIZED VERSION:
%   - H table preallocated instead of grown row-by-row in nested loop
%   - ERA5 bilinear interpolation weights computed once per floe/day
%     and applied vectorized across all hours that day (was interp2
%     called once per hour)
%   - D.TotalPrecip/Rain/Snow_mm_day computed via groupsummary + join
%     instead of an O(height(D) x height(H)) scan loop
%   - Rain/snow event vertical lines drawn as a single vectorized plot
%     call per panel (NaN/NaT-separated segments) instead of one
%     plot() call per event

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

outputFile = 'albedo_rain_snow_events_by_regime.png';
exportDPI = 300;

% -------------------------------------------------------------------------
% Plot dates
% -------------------------------------------------------------------------

xStart = datetime(2025,7,6);
xEnd   = datetime(2025,8,31);

% -------------------------------------------------------------------------
% Regime colors
% -------------------------------------------------------------------------

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

floeNames = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];

% -------------------------------------------------------------------------
% Weather-event colors
% -------------------------------------------------------------------------

c_rain = [178, 34, 34] / 255;      % reddish
c_snow = [70, 130, 180] / 255;     % blueish

% -------------------------------------------------------------------------
% Radiation-station filtering
% -------------------------------------------------------------------------

minIncoming = 20;          % W m^-2
minSamplesPerDay = 10;     % minimum matched samples per day
smoothWindow = 1;          % 1 = no smoothing; 3 = smoother visual line

% -------------------------------------------------------------------------
% ERA5 precipitation classification
% -------------------------------------------------------------------------

precipThresholdHour = 0.05;  % mm h^-1

% Mixed events are excluded.
% Rain only:
%   1 = rain
%   3 = freezing rain
rainPtypes = [1 3];

% Snow only:
%   5 = snow
%   6 = wet snow
snowPtypes = [5 6];

% Ignored:
%   4 = ice pellets / mixed
%   7 = rain/snow mix

% -------------------------------------------------------------------------
% Plot precipitation threshold
% -------------------------------------------------------------------------

plotPrecipThreshold = 0.05;  % mm w.e. day^-1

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
%
% Preallocated instead of growing H row-by-row. Bilinear interpolation
% weights are computed once per (floe, day) since lon0/lat0 are fixed
% for all hours in that day, then applied vectorized across hours.
% ptype uses nearest-neighbor grid cell, also computed once per day.

maxRows = height(D) * 24;   % upper bound: up to 24 hourly rows per D row

time_v  = NaT(maxRows,1);
Date_v  = NaT(maxRows,1);
floe_v  = strings(maxRows,1);
lat_v   = nan(maxRows,1);
lon_v   = nan(maxRows,1);
tp_v    = nan(maxRows,1);
ptype_v = nan(maxRows,1);
n = 0;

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

    % --- bilinear weights, computed once per row ---
    i1 = find(era_lon <= lon0, 1, 'last'); if isempty(i1), i1 = 1; end
    i2 = min(i1 + 1, numel(era_lon));
    j1 = find(era_lat <= lat0, 1, 'last'); if isempty(j1), j1 = 1; end
    j2 = min(j1 + 1, numel(era_lat));

    if era_lon(i2) ~= era_lon(i1)
        wx = (lon0 - era_lon(i1)) / (era_lon(i2) - era_lon(i1));
    else
        wx = 0;
    end

    if era_lat(j2) ~= era_lat(j1)
        wy = (lat0 - era_lat(j1)) / (era_lat(j2) - era_lat(j1));
    else
        wy = 0;
    end

    % vectorized bilinear interpolation across all hours in this day
    q11 = squeeze(tp_mm_hour(i1,j1,ih));
    q21 = squeeze(tp_mm_hour(i2,j1,ih));
    q12 = squeeze(tp_mm_hour(i1,j2,ih));
    q22 = squeeze(tp_mm_hour(i2,j2,ih));

    tp_here_vec = (1-wx)*(1-wy)*q11 + wx*(1-wy)*q21 + ...
                  (1-wx)*wy*q12     + wx*wy*q22;

    % nearest-neighbor grid cell for ptype, computed once per row
    [~, i0] = min(abs(era_lon - lon0));
    [~, j0] = min(abs(era_lat - lat0));

    for k = 1:numel(ih)

        idxInst = era_time_inst == hoursToday(k);

        if any(idxInst)
            ptype_here = ptype(i0, j0, find(idxInst,1));
        else
            ptype_here = NaN;
        end

        n = n + 1;
        time_v(n)  = hoursToday(k);
        Date_v(n)  = D.Date(r);
        floe_v(n)  = D.floe(r);
        lat_v(n)   = D.lat(r);
        lon_v(n)   = D.lon(r);
        tp_v(n)    = tp_here_vec(k);
        ptype_v(n) = ptype_here;
    end
end

H = table(time_v(1:n), Date_v(1:n), floe_v(1:n), lat_v(1:n), lon_v(1:n), ...
          tp_v(1:n), ptype_v(1:n), ...
          'VariableNames', {'time','Date','floe','lat','lon','tp_mm','ptype'});

% CLASSIFY AND AGGREGATE DAILY PRECIPITATION

H.simpleType = NaN(height(H),1);

% 1 = rain
H.simpleType(ismember(round(H.ptype), rainPtypes)) = 1;

% 2 = snow
H.simpleType(ismember(round(H.ptype), snowPtypes)) = 2;

% ptype 4 and 7 remain NaN and are excluded

% Daily totals via groupsummary + join instead of an O(height(D) x
% height(H)) row-by-row scan.

H.wet = H.tp_mm >= precipThresholdHour & isfinite(H.simpleType);
H.rain_mm = H.tp_mm .* (H.wet & H.simpleType == 1);
H.snow_mm = H.tp_mm .* (H.wet & H.simpleType == 2);

Gtot = groupsummary(H, {'Date','floe'}, 'sum', 'tp_mm');
Gws  = groupsummary(H, {'Date','floe'}, 'sum', {'rain_mm','snow_mm'});

D = outerjoin(D, Gtot(:,{'Date','floe','sum_tp_mm'}), ...
    'Keys', {'Date','floe'}, 'MergeKeys', true, 'Type', 'left');
D = outerjoin(D, Gws(:,{'Date','floe','sum_rain_mm','sum_snow_mm'}), ...
    'Keys', {'Date','floe'}, 'MergeKeys', true, 'Type', 'left');

D.TotalPrecip_mm_day = D.sum_tp_mm;
D.Rain_mm_day        = D.sum_rain_mm;
D.Snow_mm_day        = D.sum_snow_mm;

D = removevars(D, {'sum_tp_mm','sum_rain_mm','sum_snow_mm'});

% READ BB2 STATION DATA AND CALCULATE DAILY ALBEDO

Tall = table();

for s = 1:numel(stationFiles)

    S = load(stationFiles(s));

    t_raw = datetime(S.gps.time(:), 'ConvertFrom','datenum');

    % Cleaned BB2 incoming
    [tIn, incoming] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.incom_bb_1, ...
        S.data_f.incom_bb_2);

    % Cleaned BB2 reflected
    [tRe, reflected] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.refl_bb_1, ...
        S.data_f.refl_bb_2);

    Tin = table(tIn, incoming, ...
        'VariableNames', {'time','Incoming'});

    Tre = table(tRe, reflected, ...
        'VariableNames', {'time','Reflected'});

    % Only use timestamps where both signals are available
    Tinst = innerjoin(Tin, Tre, 'Keys','time');

    % Basic QC
    Tinst.Incoming(Tinst.Incoming < 0) = NaN;
    Tinst.Reflected(Tinst.Reflected < 0) = NaN;

    % Instantaneous albedo
    Tinst.Albedo = Tinst.Reflected ./ Tinst.Incoming;

    % Ratio QC
    lowLight = Tinst.Incoming < minIncoming;

    Tinst.Albedo(lowLight) = NaN;
    Tinst.Albedo(Tinst.Albedo < 0 | Tinst.Albedo > 1.2) = NaN;

    % Daily mean of instantaneous albedo
    Tinst.Date = dateshift(Tinst.time, 'start','day');

    G = groupsummary(Tinst, 'Date', 'mean', ...
        {'Incoming','Reflected','Albedo'});

    T = table();
    T.Date      = G.Date;
    T.N         = G.GroupCount;
    T.Incoming  = G.mean_Incoming;
    T.Reflected = G.mean_Reflected;
    T.Albedo    = G.mean_Albedo;

    % Minimum samples per day
    badDay = T.N < minSamplesPerDay;

    T.Incoming(badDay) = NaN;
    T.Reflected(badDay) = NaN;
    T.Albedo(badDay) = NaN;

    % Optional smoothing
    if smoothWindow > 1
        T.AlbedoSmooth = movmean(T.Albedo, smoothWindow, 'omitnan');
    else
        T.AlbedoSmooth = T.Albedo;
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

%% FINAL FIGURE

close all

figure
set(gcf, 'Units','inches', 'Position',[2 2 8.4 6.8])

tl = tiledlayout(3,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

ax = gobjects(3,1);

panelLetters = ["(a)","(b)","(c)"];

albYLim    = [0 1];
precipYLim = [-10 10];

tickDates = datetime(2025,7,15):caldays(7):datetime(2025,8,26);

for reg = 1:3

    ax(reg) = nexttile;
    hold on; box on

    idxP = D.floe == floeNames(reg);
    idxS = Tall.regime == reg;

    thisDate = D.Date(idxP);
    thisRain = D.Rain_mm_day(idxP);
    thisSnow = D.Snow_mm_day(idxP);

    keepP = thisDate >= xStart & thisDate <= xEnd;

    thisDate = thisDate(keepP);
    thisRain = thisRain(keepP);
    thisSnow = thisSnow(keepP);

    thisAlbDate = Tall.Date(idxS);
    thisAlb     = Tall.AlbedoSmooth(idxS);

    keepA = thisAlbDate >= xStart & thisAlbDate <= xEnd;

    thisAlbDate = thisAlbDate(keepA);
    thisAlb     = thisAlb(keepA);

    % ---------------------------------------------------------------------
    % Right axis: precipitation event lines
    % ---------------------------------------------------------------------

    yyaxis right
    hold on

    ylim(precipYLim)

    yline(0, '-', ...
        'Color', [0.45 0.45 0.45], ...
        'LineWidth', 0.7, ...
        'HandleVisibility','off');

    % Rain: upward reddish lines, drawn as a single vectorized plot call
    % using NaN/NaT-separated segments instead of one plot() per event.
    idxRain = isfinite(thisRain) & thisRain > plotPrecipThreshold;

    xr = thisDate(idxRain);
    yr = thisRain(idxRain);

    if ~isempty(xr)
        Xr = NaT(3*numel(xr),1);
        Yr = nan(3*numel(xr),1);
        Xr(1:3:end) = xr; Xr(2:3:end) = xr;
        Yr(1:3:end) = 0;  Yr(2:3:end) = yr;
        plot(Xr, Yr, '-', ...
            'Color', c_rain, ...
            'LineWidth', 4.0, ...
            'HandleVisibility','off');
    end

    % Snow: downward blueish lines, same vectorized approach
    idxSnow = isfinite(thisSnow) & thisSnow > plotPrecipThreshold;

    xs = thisDate(idxSnow);
    ys = thisSnow(idxSnow);

    if ~isempty(xs)
        Xs = NaT(3*numel(xs),1);
        Ys = nan(3*numel(xs),1);
        Xs(1:3:end) = xs; Xs(2:3:end) = xs;
        Ys(1:3:end) = 0;  Ys(2:3:end) = -ys;
        plot(Xs, Ys, '-', ...
            'Color', c_snow, ...
            'LineWidth', 4.0, ...
            'HandleVisibility','off');
    end

    % Dummy handles for clean legend
    hRain = plot(NaT, NaN, '-', ...
        'Color', c_rain, ...
        'LineWidth', 4.0, ...
        'DisplayName','Rainfall');

    hSnow = plot(NaT, NaN, '-', ...
        'Color', c_snow, ...
        'LineWidth', 4.0, ...
        'DisplayName','Snowfall');


    ylabel({'Precipitation'; '(mm w.e. day^{-1})'})

    ax(reg).YColor = [0.35 0.35 0.35];

    % ---------------------------------------------------------------------
    % Left axis: albedo line
    % ---------------------------------------------------------------------

    yyaxis left
    hold on

    hAlb = plot(thisAlbDate, thisAlb, '-', ...
        'Color', c_reg{reg}, ...
        'LineWidth', 2.2, ...
        'DisplayName','Albedo');

    ylim(albYLim)
    ylabel('Albedo')
    ax(reg).YColor = [0 0 0];

    % ---------------------------------------------------------------------
    % Formatting
    % ---------------------------------------------------------------------

    xlim([xStart xEnd])

    title(sprintf('Regime %d', reg), ...
        'FontWeight','normal')

    text(-0.08, 1.05, panelLetters(reg), ...
        'Units','normalized', ...
        'FontSize',10)

    ax(reg).FontSize = 9;
    ax(reg).XTick = tickDates;
    ax(reg).XTickLabelRotation = 0;

    if reg < 3
        ax(reg).XTickLabel = [];
    else
        ax(reg).XTickLabel = cellstr(datestr(tickDates, 'mmm dd'));
        xlabel('Date')
    end

    if reg == 1
        legend([hAlb hRain hSnow], ...
            {'Albedo','Rainfall','Snowfall'}, ...
            'Location','southwest', ...
            'Box','off', ...
            'FontSize',8)
    end

end

linkaxes(ax, 'x')
for reg = 1:3
    xlim(ax(reg), [xStart xEnd])
    ax(reg).Clipping = 'on';
end

% VISIT LABELS

showVisitLabels = true;

if showVisitLabels

    for reg = 1:3

        yyaxis(ax(reg), 'left')
        yl = ylim(ax(reg));

        for k = 1:numel(stationLabel)

            thisReg = str2double(extractBefore(stationLabel(k),2));

            if thisReg ~= reg
                continue
            end

            text(ax(reg), visitMidDate(k), yl(2)*0.96, stationLabel(k), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','top', ...
                'FontSize',7.5, ...
                'Color', c_reg{reg}, ...
                'FontWeight','normal')
        end
    end
end

% EXPORT

exportgraphics(gcf, outputFile, 'Resolution', exportDPI)

fprintf('\nSaved figure: %s\n', outputFile)

%% EVENT-RESPONSE ANALYSIS: ALBEDO CHANGE AFTER RAIN AND SNOW

% This analysis compares mean albedo before and after precipitation events.
%
% deltaAlpha = mean(albedo after event) - mean(albedo before event)
%
% Negative deltaAlpha after rain suggests albedo decrease after rain.
% Positive deltaAlpha after snow suggests albedo increase after snow.

eventThreshold = 1.0;   % mm w.e. day^-1; only analyze stronger events
beforeDays = 3;         % days before event
afterDays  = 3;         % days after event

EventResponse = table();

row = 0;

for reg = 1:3

    idxP = D.floe == floeNames(reg);
    idxA = Tall.regime == reg;

    precipDate = D.Date(idxP);
    rainDaily  = D.Rain_mm_day(idxP);
    snowDaily  = D.Snow_mm_day(idxP);

    albDate = Tall.Date(idxA);
    alb     = Tall.AlbedoSmooth(idxA);

    % Restrict to plot window
    keepP = precipDate >= xStart & precipDate <= xEnd;
    precipDate = precipDate(keepP);
    rainDaily  = rainDaily(keepP);
    snowDaily  = snowDaily(keepP);

    keepA = albDate >= xStart & albDate <= xEnd;
    albDate = albDate(keepA);
    alb     = alb(keepA);

    % ---------------------------------------------------------------------
    % Rain events
    % ---------------------------------------------------------------------

    rainEventIdx = find(isfinite(rainDaily) & rainDaily >= eventThreshold);

    for ii = rainEventIdx(:)'

        eventDate = precipDate(ii);

        idxBefore = albDate >= eventDate - days(beforeDays) & ...
                    albDate <  eventDate;

        idxAfter  = albDate >  eventDate & ...
                    albDate <= eventDate + days(afterDays);

        alphaBefore = mean(alb(idxBefore), 'omitnan');
        alphaAfter  = mean(alb(idxAfter),  'omitnan');

        if ~isfinite(alphaBefore) || ~isfinite(alphaAfter)
            continue
        end

        row = row + 1;

        EventResponse.regime(row,1) = reg;
        EventResponse.regimeName(row,1) = regimeNames(reg);
        EventResponse.eventType(row,1) = "Rain";
        EventResponse.eventDate(row,1) = eventDate;
        EventResponse.precip_mm(row,1) = rainDaily(ii);
        EventResponse.alphaBefore(row,1) = alphaBefore;
        EventResponse.alphaAfter(row,1) = alphaAfter;
        EventResponse.deltaAlpha(row,1) = alphaAfter - alphaBefore;

    end

    % ---------------------------------------------------------------------
    % Snow events
    % ---------------------------------------------------------------------

    snowEventIdx = find(isfinite(snowDaily) & snowDaily >= eventThreshold);

    for ii = snowEventIdx(:)'

        eventDate = precipDate(ii);

        idxBefore = albDate >= eventDate - days(beforeDays) & ...
                    albDate <  eventDate;

        idxAfter  = albDate >  eventDate & ...
                    albDate <= eventDate + days(afterDays);

        alphaBefore = mean(alb(idxBefore), 'omitnan');
        alphaAfter  = mean(alb(idxAfter),  'omitnan');

        if ~isfinite(alphaBefore) || ~isfinite(alphaAfter)
            continue
        end

        row = row + 1;

        EventResponse.regime(row,1) = reg;
        EventResponse.regimeName(row,1) = regimeNames(reg);
        EventResponse.eventType(row,1) = "Snow";
        EventResponse.eventDate(row,1) = eventDate;
        EventResponse.precip_mm(row,1) = snowDaily(ii);
        EventResponse.alphaBefore(row,1) = alphaBefore;
        EventResponse.alphaAfter(row,1) = alphaAfter;
        EventResponse.deltaAlpha(row,1) = alphaAfter - alphaBefore;

    end
end

disp(' ')
disp('Event-response analysis:')
disp(EventResponse)

% writetable(EventResponse, 'albedo_event_response.csv')

% SUMMARY OF EVENT RESPONSE BY PRECIPITATION TYPE

EventSummary = groupsummary(EventResponse, 'eventType', ...
    {'mean','median','std'}, 'deltaAlpha');

disp(' ')
disp('Summary of albedo response by precipitation type:')
disp(EventSummary)

%% PRECIPITATION-EPISODE RESPONSE ANALYSIS
% Groups consecutive precipitation days into episodes.
% This avoids double-counting multi-day storms and allows rain/snow
% cancellation to be represented explicitly.
%
% phaseIndex = (rain - snow) / (rain + snow)
%
%   +1 = pure rain
%    0 = balanced rain/snow
%   -1 = pure snow

episodeThreshold = 1.0;   % mm w.e. day^-1 total rain+snow to define an episode day
beforeDays = 3;
afterDays  = 3;
maxGapDays = 1;           % merge precip days separated by <= 1 day

EpisodeResponse = table();
row = 0;

for reg = 1:3

    idxP = D.floe == floeNames(reg);
    idxA = Tall.regime == reg;

    precipDate = D.Date(idxP);
    rainDaily  = D.Rain_mm_day(idxP);
    snowDaily  = D.Snow_mm_day(idxP);

    albDate = Tall.Date(idxA);
    alb     = Tall.AlbedoSmooth(idxA);

    % Restrict to plot window
    keepP = precipDate >= xStart & precipDate <= xEnd;
    precipDate = precipDate(keepP);
    rainDaily  = rainDaily(keepP);
    snowDaily  = snowDaily(keepP);

    keepA = albDate >= xStart & albDate <= xEnd;
    albDate = albDate(keepA);
    alb     = alb(keepA);

    totalDaily = rainDaily + snowDaily;

    % Days with meaningful precipitation
    eventDays = find(isfinite(totalDaily) & totalDaily >= episodeThreshold);

    if isempty(eventDays)
        continue
    end

    % Group consecutive / near-consecutive precipitation days into episodes
    episodeStartIdx = eventDays(1);
    episodeEndIdx   = eventDays(1);

    for jj = 2:numel(eventDays)

        prevDay = precipDate(episodeEndIdx);
        thisDay = precipDate(eventDays(jj));

        gapDays = days(thisDay - prevDay);

        if gapDays <= maxGapDays
            episodeEndIdx = eventDays(jj);
        else
            % Process completed episode
            [EpisodeResponse, row] = addEpisodeResponse( ...
                EpisodeResponse, row, ...
                reg, regimeNames(reg), ...
                precipDate, rainDaily, snowDaily, ...
                albDate, alb, ...
                episodeStartIdx, episodeEndIdx, ...
                beforeDays, afterDays);

            % Start new episode
            episodeStartIdx = eventDays(jj);
            episodeEndIdx   = eventDays(jj);
        end
    end

    % Process final episode
    [EpisodeResponse, row] = addEpisodeResponse( ...
        EpisodeResponse, row, ...
        reg, regimeNames(reg), ...
        precipDate, rainDaily, snowDaily, ...
        albDate, alb, ...
        episodeStartIdx, episodeEndIdx, ...
        beforeDays, afterDays);

end

disp(' ')
disp('Episode-response analysis with rain/snow cancellation:')
disp(EpisodeResponse)

% EPISODE SUMMARY BY TYPE

EpisodeSummary = groupsummary(EpisodeResponse, 'episodeType', ...
    {'mean','median','std'}, 'deltaAlpha');

disp(' ')
disp('Episode-response summary:')
disp(EpisodeSummary)

%% FIGURE: ALBEDO RESPONSE BY EPISODE TYPE
% Clearer alternative to phase-index scatter plot.
% Shows whether rain-dominated episodes tend to reduce albedo and
% snow-dominated episodes tend to increase or stabilize albedo.

if ~isempty(EpisodeResponse)

    figure
    set(gcf, 'Units','inches', 'Position',[2 2 5.2 4.0])
    hold on; box on

    % ---------------------------------------------------------------------
    % Reclassify into three simple groups
    % ---------------------------------------------------------------------

    simpleType = strings(height(EpisodeResponse),1);

    for i = 1:height(EpisodeResponse)

        if EpisodeResponse.phaseIndex(i) >= 0.33
            simpleType(i) = "Rain-dominated";
        elseif EpisodeResponse.phaseIndex(i) <= -0.33
            simpleType(i) = "Snow-dominated";
        else
            simpleType(i) = "Mixed";
        end

    end

    EpisodeResponse.simpleType = simpleType;

    typeNames = ["Snow-dominated", "Mixed", "Rain-dominated"];
    xPos = [1 2 3];

    c_type{1} = c_snow;
    c_type{2} = [0.45 0.45 0.45];
    c_type{3} = c_rain;

    % ---------------------------------------------------------------------
    % Plot individual episodes
    % ---------------------------------------------------------------------

    rng(1)   % reproducible jitter

    for t = 1:numel(typeNames)

        idx = EpisodeResponse.simpleType == typeNames(t);

        if ~any(idx)
            continue
        end

        x = xPos(t) + 0.08 * randn(sum(idx),1);
        y = EpisodeResponse.deltaAlpha(idx);

        scatter(x, y, 55, ...
            'MarkerFaceColor', c_type{t}, ...
            'MarkerEdgeColor', 'k', ...
            'LineWidth', 0.6, ...
            'MarkerFaceAlpha', 0.75)

        % Median response
        medY = median(y, 'omitnan');

        plot([xPos(t)-0.22 xPos(t)+0.22], [medY medY], '-', ...
            'Color', 'k', ...
            'LineWidth', 2.0)

    end

    % ---------------------------------------------------------------------
    % Zero line and formatting
    % ---------------------------------------------------------------------

    yline(0, '-', ...
        'Color', [0.35 0.35 0.35], ...
        'LineWidth', 0.9)

    xlim([0.5 3.5])
    xticks(xPos)
    xticklabels(typeNames)

    ylabel('\Delta albedo')
    xlabel('Precipitation episode type')

    title(sprintf('Albedo response, %d days before/after episodes', beforeDays), ...
        'FontWeight','normal')

    set(gca, 'FontSize', 10)
    xtickangle(0)

    % ---------------------------------------------------------------------
    % Add sample size labels
    % ---------------------------------------------------------------------

    yl = ylim;

    for t = 1:numel(typeNames)

        idx = EpisodeResponse.simpleType == typeNames(t);
        n = sum(idx);

        text(xPos(t), yl(1) + 0.05*range(yl), sprintf('n = %d', n), ...
            'HorizontalAlignment','center', ...
            'FontSize',8)

    end

    exportgraphics(gcf, 'albedo_response_by_episode_type.png', ...
        'Resolution', exportDPI)

    fprintf('\nSaved figure: albedo_response_by_episode_type.png\n')

end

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

function [EpisodeResponse, row] = addEpisodeResponse( ...
    EpisodeResponse, row, ...
    reg, regimeName, ...
    precipDate, rainDaily, snowDaily, ...
    albDate, alb, ...
    episodeStartIdx, episodeEndIdx, ...
    beforeDays, afterDays)

episodeStart = precipDate(episodeStartIdx);
episodeEnd   = precipDate(episodeEndIdx);

idxEpisode = precipDate >= episodeStart & precipDate <= episodeEnd;

rainTotal = sum(rainDaily(idxEpisode), 'omitnan');
snowTotal = sum(snowDaily(idxEpisode), 'omitnan');
precipTotal = rainTotal + snowTotal;

if precipTotal <= 0
    return
end

phaseIndex = (rainTotal - snowTotal) / precipTotal;

% Classify episode type
if rainTotal > 0 && snowTotal == 0
    episodeType = "Rain only";
elseif snowTotal > 0 && rainTotal == 0
    episodeType = "Snow only";
elseif phaseIndex >= 0.33
    episodeType = "Rain dominated";
elseif phaseIndex <= -0.33
    episodeType = "Snow dominated";
else
    episodeType = "Mixed balanced";
end

% Use whole episode as reference.
% Before window ends before episode start.
% After window starts after episode end.
idxBefore = albDate >= episodeStart - days(beforeDays) & ...
            albDate <  episodeStart;

idxAfter  = albDate >  episodeEnd & ...
            albDate <= episodeEnd + days(afterDays);

alphaBefore = mean(alb(idxBefore), 'omitnan');
alphaAfter  = mean(alb(idxAfter),  'omitnan');

if ~isfinite(alphaBefore) || ~isfinite(alphaAfter)
    return
end

row = row + 1;

EpisodeResponse.regime(row,1) = reg;
EpisodeResponse.regimeName(row,1) = regimeName;
EpisodeResponse.episodeType(row,1) = episodeType;
EpisodeResponse.episodeStart(row,1) = episodeStart;
EpisodeResponse.episodeEnd(row,1) = episodeEnd;
EpisodeResponse.duration_days(row,1) = days(episodeEnd - episodeStart) + 1;
EpisodeResponse.rainTotal_mm(row,1) = rainTotal;
EpisodeResponse.snowTotal_mm(row,1) = snowTotal;
EpisodeResponse.precipTotal_mm(row,1) = precipTotal;
EpisodeResponse.phaseIndex(row,1) = phaseIndex;
EpisodeResponse.alphaBefore(row,1) = alphaBefore;
EpisodeResponse.alphaAfter(row,1) = alphaAfter;
EpisodeResponse.deltaAlpha(row,1) = alphaAfter - alphaBefore;

end

function name = ptypeNameERA5(p)

switch p
    case 0
        name = "No precip / undefined";
    case 1
        name = "Rain";
    case 3
        name = "Freezing rain";
    case 4
        name = "Ice pellets / mixed";
    case 5
        name = "Snow";
    case 6
        name = "Wet snow";
    case 7
        name = "Rain/snow mix";
    case 8
        name = "Ice pellets / mixed";
    otherwise
        name = "Unknown";
end

end

function plotVerticalEvents(t, y, direction, colorVal, lineWidthVal, thresholdVal)

idx = isfinite(y) & y > thresholdVal;

if ~any(idx)
    return
end

tt = t(idx);
yy = y(idx) * direction;

X = NaT(3*numel(tt),1);
Y = nan(3*numel(tt),1);

X(1:3:end) = tt;
X(2:3:end) = tt;

Y(1:3:end) = 0;
Y(2:3:end) = yy;

plot(X, Y, '-', ...
    'Color', colorVal, ...
    'LineWidth', lineWidthVal, ...
    'HandleVisibility','off');

end