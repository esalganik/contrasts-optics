%% plot_backtracked_era5_precipitation.m
%
% Backtrack CONTRASTS GPS buoy trajectories using OSI SAF sea-ice drift
% and sample ERA5 precipitation along observed + backtracked trajectories.
%
% Uses:
%   - GPS buoy data only after deployment
%   - OSI SAF backtracking before deployment
%   - ERA5 precipitation and precipitation type
%
% Rain/snow classification follows the previous ERA5 script:
%   Rain-like = ptype 1, 3, 4, 7
%   Snow-like = ptype 5, 6
%
% Mixed precipitation is included in rain-like here, as in your latest script.

close all; clc; clear

% Settings

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;
fs = 9;

% GPS buoy files
gps326 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P326_data\2025P326_300534067527860_proc.csv';
gps333 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P333_data\2025P333_300534067624300_proc.csv';
gps323 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P323_data\2025P323_300534067521880_proc.csv';

% OSI SAF folder
osisafFolder = "C:\Users\evsalg001\Downloads\ice_drift_osisaf";

% ERA5 files
fileERA5acc  = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-accum.nc';
fileERA5inst = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-instant.nc';

% Output
outputFile = 'precipitation_era5_backtracked_buoys.png';
exportDPI = 300;

% Backtracking period
backStart = datetime(2025,6,1);
backEnd   = datetime(2025,7,31);

% Plot period
plotStart = datetime(2025,6,1);
plotEnd   = datetime(2025,8,31);

% GPS end dates
endDate326 = datetime(2025,8,21);
endDate333 = datetime(2025,8,24);
endDate323 = datetime(2025,8,27);

floeNames = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];

% Read GPS buoy data only

D326 = makeDailyGPS(gps326, endDate326, "Floe1_P326");
D333 = makeDailyGPS(gps333, endDate333, "Floe2_P333");
D323 = makeDailyGPS(gps323, endDate323, "Floe3_P323");

Dgps = [D326; D333; D323];
Dgps = sortrows(Dgps, {'floe','Date'});
Dgps.Date = dateshift(Dgps.Date, 'start','day');
Dgps.source = repmat("gps_buoy", height(Dgps), 1);

% OSI SAF back trajectories

Back = table();

for i = 1:numel(floeNames)

    floe = floeNames(i);

    Di = Dgps(Dgps.floe == floe, :);
    Di = sortrows(Di, 'Date');

    startDate = Di.Date(1);
    startLat  = Di.lat(1);
    startLon  = Di.lon(1);

    fprintf('Backtracking %s from %s\n', floe, datestr(startDate));

    Bi = backtrackOSISAF_latlon1( ...
        osisafFolder, startDate, startLat, startLon, backStart, floe);

    Back = [Back; Bi]; %#ok<AGROW>

end

Back = sortrows(Back, {'floe','Date'});
Back = Back(Back.Date >= backStart & Back.Date <= backEnd, :);
Back.source = repmat("osisaf_backtrack", height(Back), 1);

% Combined trajectory for ERA5 sampling

Traj = [Back(:, {'Date','lat','lon','floe','source'}); ...
        Dgps(:, {'Date','lat','lon','floe','source'})];

Traj = sortrows(Traj, {'floe','Date'});

% Remove duplicate dates per floe.
% If both backtracked and GPS exist for the same day, keep GPS.
Traj.priority = double(Traj.source == "gps_buoy");
Traj = sortrows(Traj, {'floe','Date','priority'});
[~, ia] = unique(Traj(:, {'floe','Date'}), 'rows', 'last');
Traj = Traj(sort(ia), :);
Traj.priority = [];

Traj = Traj(Traj.Date >= plotStart & Traj.Date <= plotEnd, :);

% Read ERA5 precipitation data

fprintf('Reading ERA5 precipitation files...\n')

era_time_acc  = ncTime(fileERA5acc,  'valid_time');
era_time_inst = ncTime(fileERA5inst, 'valid_time');

era_lat = double(ncread(fileERA5acc,'latitude'));
era_lon = wrapTo180local(double(ncread(fileERA5acc,'longitude')));

tp    = double(ncread(fileERA5acc,'tp'));        % total precipitation [m]
ptype = double(ncread(fileERA5inst,'ptype'));    % precipitation type

% Sort lon/lat for interp2
[era_lon, ix] = sort(era_lon);
tp = tp(ix,:,:);
ptype = ptype(ix,:,:);

[era_lat, iy] = sort(era_lat);
tp = tp(:,iy,:);
ptype = ptype(:,iy,:);

% Convert total precipitation to mm per hour
tp_mm_hour = tp * 1000;

% Interpolate hourly ERA5 data to trajectory positions

fprintf('Interpolating ERA5 precipitation to trajectories...\n')

H = table();

for r = 1:height(Traj)

    thisDate = dateshift(Traj.Date(r),'start','day');
    idxHour = dateshift(era_time_acc,'start','day') == thisDate;

    if ~any(idxHour)
        continue
    end

    lon0 = wrapTo180local(Traj.lon(r));
    lat0 = Traj.lat(r);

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
            hoursToday(k), ...
            Traj.Date(r), ...
            Traj.floe(r), ...
            Traj.source(r), ...
            Traj.lat(r), ...
            Traj.lon(r), ...
            tp_here, ...
            ptype_here, ...
            'VariableNames', ...
            {'time','Date','floe','source','lat','lon','tp_mm','ptype'})]; %#ok<AGROW>

    end
end

% Classify precipitation type

H.simpleType = NaN(height(H),1);

% Rain-like precipitation:
% ERA5 ptype 1 = rain
% ERA5 ptype 3 = freezing rain
% ERA5 ptype 4 = ice pellets / mixed
% ERA5 ptype 7 = rain/snow mix
H.simpleType(ismember(round(H.ptype), [1 3 4 7])) = 1;

% Snow-like precipitation:
% ERA5 ptype 5 = snow
% ERA5 ptype 6 = wet snow
H.simpleType(ismember(round(H.ptype), [5 6])) = 2;

% Daily aggregation along trajectory

Traj.TotalPrecip_mm_day = NaN(height(Traj),1);
Traj.Rain_mm_day        = NaN(height(Traj),1);
Traj.Snow_mm_day        = NaN(height(Traj),1);

precipThresholdHour = 0.05; % mm h^-1

for r = 1:height(Traj)

    idx = H.Date == Traj.Date(r) & H.floe == Traj.floe(r);

    if ~any(idx)
        continue
    end

    Traj.TotalPrecip_mm_day(r) = sum(H.tp_mm(idx), 'omitnan');

    idxWet = idx & H.tp_mm >= precipThresholdHour & isfinite(H.simpleType);

    Traj.Rain_mm_day(r) = sum(H.tp_mm(idxWet & H.simpleType == 1), 'omitnan');
    Traj.Snow_mm_day(r) = sum(H.tp_mm(idxWet & H.simpleType == 2), 'omitnan');

end

% Visit labels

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
fprintf('Done')

%% Plot ERA5 precipitation along observed + backtracked buoy trajectories

figure
set(gcf,'Units','inches','Position',[3 3 8.2 4.2])

tl = tiledlayout(2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

x1 = datenum(plotStart);
x2 = datenum(plotEnd);

lineWidthMain = 1.8;
shadeAlpha = 0.13;

% Event windows discussed in the previous precipitation figure
rain_start = datenum(datetime(2025,8,4));
rain_end   = datenum(datetime(2025,8,6));

snow_start = datenum(datetime(2025,7,22));
snow_end   = datenum(datetime(2025,7,25));

% -------------------------------------------------------------------------
% Panel a: rainfall
% -------------------------------------------------------------------------

ax1 = nexttile;
hold(ax1,'on'); box(ax1,'on')

ylim(ax1,[0 10])
xlim(ax1,[x1 x2])

shadeEvent(ax1, rain_start, rain_end, 10, c_reg{3}, shadeAlpha)

hRain = gobjects(3,1);

for reg = 1:3

    floe = floeNames(reg);
    idx = Traj.floe == floe;

    hRain(reg) = plot(ax1, datenum(Traj.Date(idx)), Traj.Rain_mm_day(idx), '-', ...
        'LineWidth', lineWidthMain, ...
        'Color', c_reg{reg}, ...
        'DisplayName', sprintf('Regime %d', reg));

    % Mark transition from OSI SAF backtrack to GPS buoy data
    idxGps = Traj.floe == floe & Traj.source == "gps_buoy";
    if any(idxGps)
        firstGpsDate = min(Traj.Date(idxGps));
        xline(ax1, datenum(firstGpsDate), ':', ...
            'Color', c_reg{reg}, ...
            'HandleVisibility','off');
    end

end

ylabel(ax1, {'Rainfall'; '(mm w.e. day^{-1})'})

legend(ax1, hRain, {'Regime 1','Regime 2','Regime 3'}, ...
    'Location','west', ...
    'Box','off')

ax1.XTickLabel = [];

text(ax1,-0.08,1.05,'(a)', ...
    'Units','normalized', ...
    'FontSize',9)

yl = ylim(ax1);
for k = 1:numel(stationLabel)
    text(ax1, visitNum(k), yl(2)*0.94, stationLabel(k), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',8, ...
        'Color', visitColors(k,:), ...
        'FontWeight','normal')
end

% -------------------------------------------------------------------------
% Panel b: snowfall
% -------------------------------------------------------------------------

ax2 = nexttile;
hold(ax2,'on'); box(ax2,'on')

ylim(ax2,[0 10])
xlim(ax2,[x1 x2])

shadeEvent(ax2, snow_start, snow_end, 10, c_reg{1}, shadeAlpha)

hSnow = gobjects(3,1);

for reg = 1:3

    floe = floeNames(reg);
    idx = Traj.floe == floe;

    hSnow(reg) = plot(ax2, datenum(Traj.Date(idx)), Traj.Snow_mm_day(idx), '-', ...
        'LineWidth', lineWidthMain, ...
        'Color', c_reg{reg}, ...
        'DisplayName', sprintf('Regime %d', reg));

    % Mark transition from OSI SAF backtrack to GPS buoy data
    idxGps = Traj.floe == floe & Traj.source == "gps_buoy";
    if any(idxGps)
        firstGpsDate = min(Traj.Date(idxGps));
        xline(ax2, datenum(firstGpsDate), ':', ...
            'Color', c_reg{reg}, ...
            'HandleVisibility','off');
    end

end

ylabel(ax2, {'Snowfall'; '(mm w.e. day^{-1})'})
xlabel(ax2, 'Date')

text(ax2,-0.08,1.05,'(b)', ...
    'Units','normalized', ...
    'FontSize',9)

yl = ylim(ax2);
for k = 1:numel(stationLabel)
    text(ax2, visitNum(k), yl(2)*0.94, stationLabel(k), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',8, ...
        'Color', visitColors(k,:), ...
        'FontWeight','normal')
end

linkaxes([ax1 ax2],'x')
xlim(ax1,[x1 x2])
xlim(ax2,[x1 x2])

datetick(ax2,'x','mmm dd','keeplimits')

set([ax1 ax2], 'FontSize', fs)

exportgraphics(gcf, outputFile, 'Resolution', exportDPI)
fprintf('\nSaved figure: %s\n', outputFile)

%% Optional exports

% writetable(Traj, 'trajectory_backtracked_plus_gps_precipitation.csv')
% writetable(H,    'hourly_era5_precipitation_along_trajectories.csv')
% writetable(Back, 'osisaf_backtracked_trajectories.csv')
% writetable(Dgps, 'daily_gps_buoys_only.csv')

%% Local functions

function D = makeDailyGPS(gpsFile, endDate, floeName)

    G = readtable(gpsFile, 'ReadVariableNames', false);

    t = datetime(G.Var1, 'InputFormat','yyyy-MM-dd''T''HH:mm:ss');
    lat = G.Var2;
    lon = G.Var3;

    idx = t <= endDate;
    t = t(idx);
    lat = lat(idx);
    lon = lon(idx);

    Tin = table(t, lat, lon, 'VariableNames', {'t','lat','lon'});

    Td = groupsummary(Tin, 't', 'day', ...
        {'mean','mean'}, ...
        'IncludeEmptyGroups',false);

    D = table( ...
        forceDatetime(Td.day_t), ...
        Td.GroupCount, ...
        Td.mean_lat, ...
        Td.mean_lon, ...
        'VariableNames', {'Date','N','lat','lon'} );

    D.floe = repmat(string(floeName), height(D), 1);

end


function Back = backtrackOSISAF_latlon1(osisafFolder, startDate, startLat, startLon, backStart, floeName)

    curDate = dateshift(startDate, 'start', 'day');
    curLat  = startLat;
    curLon  = startLon;

    Date = curDate;
    lat  = curLat;
    lon  = curLon;

    while curDate > backStart

        ncfile = findOSISAFfileByEnd(osisafFolder, curDate);

        if ncfile == ""
            warning('No OSI SAF file found for %s. Stopping %s.', ...
                datestr(curDate), floeName);
            break
        end

        try
            [prevLat, prevLon] = interpPreviousPositionOSISAF(ncfile, curLat, curLon);
        catch ME
            warning('Could not process %s: %s', ncfile, ME.message);
            break
        end

        if isnan(prevLat) || isnan(prevLon)
            warning('No valid OSI SAF backtrack at %.3f %.3f on %s. Stopping %s.', ...
                curLat, curLon, datestr(curDate), floeName);
            break
        end

        curDate = curDate - days(1);
        curLat  = prevLat;
        curLon  = prevLon;

        Date(end+1,1) = curDate; %#ok<AGROW>
        lat(end+1,1)  = curLat;  %#ok<AGROW>
        lon(end+1,1)  = curLon;  %#ok<AGROW>

    end

    Back = table(Date, lat, lon);
    Back.floe = repmat(string(floeName), height(Back), 1);

end


function [prevLat, prevLon] = interpPreviousPositionOSISAF(ncfile, curLat, curLon)

    LAT0 = squeeze(double(ncread(ncfile, 'lat')));
    LON0 = squeeze(double(ncread(ncfile, 'lon')));

    LAT1 = squeeze(double(ncread(ncfile, 'lat1')));
    LON1 = squeeze(double(ncread(ncfile, 'lon1')));

    status = squeeze(double(ncread(ncfile, 'status_flag')));

    LAT0 = cleanFill(LAT0);
    LON0 = cleanFill(LON0);
    LAT1 = cleanFill(LAT1);
    LON1 = cleanFill(LON1);

    % Valid or usable OSI SAF vectors:
    % 20 = smaller matching window
    % 21 = corrected by neighbours
    % 22 = interpolated from neighbours
    % 30 = nominal quality
    goodStatus = ismember(status, [20 21 22 30]);

    good = isfinite(LAT0) & isfinite(LON0) & ...
           isfinite(LAT1) & isfinite(LON1) & goodStatus;

    if nnz(good) < 10
        prevLat = NaN;
        prevLon = NaN;
        return
    end

    % Current position corresponds approximately to the end position
    % of the OSI SAF vector. Interpolate the corresponding start position.
    Flat = scatteredInterpolant(LON1(good), LAT1(good), LAT0(good), ...
        'linear', 'none');

    Flon = scatteredInterpolant(LON1(good), LAT1(good), LON0(good), ...
        'linear', 'none');

    prevLat_48h = Flat(curLon, curLat);
    prevLon_48h = Flon(curLon, curLat);

    % Fallback to nearest valid vector if linear interpolation fails.
    if isnan(prevLat_48h) || isnan(prevLon_48h)

        maxDistKm = 150;

        prevLat_48h = nearestValidValue(LAT1, LON1, LAT0, good, curLat, curLon, maxDistKm);
        prevLon_48h = nearestValidValue(LAT1, LON1, LON0, good, curLat, curLon, maxDistKm);

    end

    if isnan(prevLat_48h) || isnan(prevLon_48h)
        prevLat = NaN;
        prevLon = NaN;
        return
    end

    % OSI SAF vector is 48 h. Use half for one daily backward step.
    dlat_48h = curLat - prevLat_48h;
    dlon_48h = lonDifference(curLon, prevLon_48h);

    prevLat = curLat - 0.5 * dlat_48h;
    prevLon = curLon - 0.5 * dlon_48h;

    prevLon = wrapTo180local(prevLon);

end


function ncfile = findOSISAFfileByEnd(osisafFolder, targetDate)

    files = dir(fullfile(osisafFolder, "*.nc"));

    if isempty(files)
        ncfile = "";
        return
    end

    endTimes = NaT(numel(files),1);

    for k = 1:numel(files)

        fname = string(files(k).name);

        tok = regexp(fname, '_(\d{12})-(\d{12})\.nc$', 'tokens', 'once');

        if ~isempty(tok)
            endTimes(k) = datetime(tok{2}, 'InputFormat','yyyyMMddHHmm');
        end

    end

    good = ~isnat(endTimes);

    if ~any(good)
        ncfile = "";
        return
    end

    files = files(good);
    endTimes = endTimes(good);

    targetTime = dateshift(targetDate, 'start', 'day') + hours(12);

    [dtMin, idx] = min(abs(endTimes - targetTime));

    if dtMin > days(2)
        ncfile = "";
    else
        ncfile = string(fullfile(files(idx).folder, files(idx).name));
    end

end


function value = nearestValidValue(LATgrid, LONgrid, FIELD, good, lat0, lon0, maxDistKm)

    latv = LATgrid(good);
    lonv = LONgrid(good);
    valv = FIELD(good);

    d = haversine_km(lat0, lon0, latv, lonv);

    [dmin, idx] = min(d);

    if isempty(dmin) || isnan(dmin) || dmin > maxDistKm
        value = NaN;
    else
        value = valv(idx);
    end

end


function dt = forceDatetime(x)

    if isdatetime(x)
        dt = x;
    elseif isnumeric(x)
        dt = datetime(x, 'ConvertFrom','datenum');
    elseif iscell(x)
        dt = datetime(string(x));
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


function X = cleanFill(X)

    X(abs(X) > 1e6) = NaN;

end


function dlon = lonDifference(lonA, lonB)

    dlon = lonA - lonB;
    dlon = mod(dlon + 180, 360) - 180;

end


function lon = wrapTo180local(lon)

    lon = mod(lon + 180, 360) - 180;

end


function d = haversine_km(lat1, lon1, lat2, lon2)

    R = 6371.0;

    lat1 = deg2rad(lat1);
    lon1 = deg2rad(lon1);
    lat2 = deg2rad(lat2);
    lon2 = deg2rad(lon2);

    dlat = lat2 - lat1;
    dlon = lon2 - lon1;

    a = sin(dlat/2).^2 + cos(lat1).*cos(lat2).*sin(dlon/2).^2;
    c = 2 .* atan2(sqrt(a), sqrt(1-a));

    d = R .* c;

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