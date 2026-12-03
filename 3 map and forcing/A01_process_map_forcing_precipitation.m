%% USER SETTINGS
% Paths, colors, plotting parameters, and analysis dates.

close all; clc; clear

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;
fs = 9;

gps326 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P326_data\2025P326_300534067527860_proc.csv';
gps323 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P323_data\2025P323_300534067521880_proc.csv';
gps333 = 'C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\SVP buoys\2025P333_data\2025P333_300534067624300_proc.csv';

sicFolder = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\AMSR2_SIC\";
gridFile = sicFolder + "LongitudeLatitudeGrid-n6250-Arctic.hdf";

eraFile = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\era5_sr.nc";
surfFile = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\Polarstern\PS149_surf_oce.tab";

% ERA5 precipitation files
precipAccFile = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-accum.nc";
precipInstFile = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\era5\data_stream-oper_stepType-instant.nc";

stationFiles = [
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R29_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R30_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R31_merged.mat"
];

stationNames = ["2025R29", "2025R30", "2025R31"];

baseDir = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\Polarstern\";
readStation = @(f) readtable(baseDir + f, 'VariableNamingRule','preserve');

T1 = readStation("stations_R1.dat");
T2 = readStation("stations_R2.dat");
T3 = readStation("stations_R3.dat");

lat_1 = T1{:,1}; lon_1 = T1{:,2}; lbl_1 = upper(T1{:,4});
lat_2 = T2{:,1}; lon_2 = T2{:,2}; lbl_2 = upper(T2{:,4});
lat_3 = T3{:,1}; lon_3 = T3{:,2}; lbl_3 = upper(T3{:,4});


%% PROCESSING
% Import, collocate, aggregate, and prepare all variables used by the figure.

Tps = readtable('C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\Polarstern\PS149_mastertrack.tab', 'FileType','text', ...
    'Delimiter','\t', 'HeaderLines',21, 'VariableNamingRule','preserve');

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

D326 = makeDailyGPS(gps326, datetime(2025,8,21), datetime(2025,7,9),  PSd, "Floe1_P326");
D333 = makeDailyGPS(gps333, datetime(2025,8,24), datetime(2025,7,14), PSd, "Floe2_P333");
D323 = makeDailyGPS(gps323, datetime(2025,8,27), datetime(2025,7,19), PSd, "Floe3_P323");

D = [D326; D333; D323];
D = sortrows(D, {'floe','Date'});
D.Date = dateshift(D.Date, 'start','day');

R = table();

for s = 1:numel(stationFiles)

    S = load(stationFiles(s));

    t_raw = datetime(S.gps.time(:), 'ConvertFrom','datenum');

    % Corrected BB2 import:
    % cleaned incoming BB2 values are matched back to BB1 timestamps
    [t, rad] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.incom_bb_1, ...
        S.data_f.incom_bb_2);

    % Basic QC for incoming shortwave
    rad(rad < 0) = NaN;

    % Daily mean incoming shortwave
    Tst = table(t, rad, ...
        'VariableNames', {'time','rad'});

    Td = groupsummary(Tst, 'time', 'day', 'mean', 'rad');

    Rtmp = table();
    Rtmp.Date = forceDatetime(Td.day_time);
    Rtmp.N = Td.GroupCount;
    Rtmp.MeanFlux = Td.mean_rad;
    Rtmp.station = repmat(stationNames(s), height(Rtmp), 1);

    R = [R; Rtmp]; %#ok<AGROW>

end

era_time = nc_time_any_units(eraFile, "valid_time");
era_lat = double(ncread(eraFile, "latitude"));
era_lon = double(ncread(eraFile, "longitude"));
era_ssrd = double(ncread(eraFile, "ssrd"));

era_lon = mod(era_lon + 180, 360) - 180;

[era_lon, sortLonIdx] = sort(era_lon);
era_ssrd = era_ssrd(sortLonIdx,:,:);

[era_lat, sortLatIdx] = sort(era_lat);
era_ssrd = era_ssrd(:,sortLatIdx,:);

dt_sec = seconds(median(diff(era_time)));
era_sw = era_ssrd ./ dt_sec;

D.RadStationFlux = NaN(height(D), 1);
D.ERA5Flux = NaN(height(D), 1);
D.MeanFlux = NaN(height(D), 1);
D.RadSource = strings(height(D), 1);
D.RadStation = strings(height(D), 1);

D.RadStation(D.floe == "Floe1_P326") = "2025R29";
D.RadStation(D.floe == "Floe2_P333") = "2025R30";
D.RadStation(D.floe == "Floe3_P323") = "2025R31";

for r = 1:height(D)

    thisDate = dateshift(D.Date(r), 'start','day');
    thisStation = D.RadStation(r);

    idxR = R.Date == thisDate & R.station == thisStation;

    if any(idxR)

        ii = find(idxR, 1);

        D.RadStationFlux(r) = R.MeanFlux(ii);
        D.MeanFlux(r) = R.MeanFlux(ii);
        D.RadSource(r) = thisStation;

    else

        idxEra = dateshift(era_time, 'start','day') == thisDate;

        if any(idxEra)

            era_day = mean(era_sw(:,:,idxEra), 3, 'omitnan');

            lon0 = mod(D.lon(r) + 180, 360) - 180;
            lat0 = D.lat(r);

            D.ERA5Flux(r) = interp2(era_lon, era_lat, era_day', ...
                lon0, lat0, 'linear');

            D.MeanFlux(r) = D.ERA5Flux(r);
            D.RadSource(r) = "ERA5";
        end
    end
end

radius = 2;

lon_sic = double(hdfread(gridFile, 'Longitudes'));
lat_sic = double(hdfread(gridFile, 'Latitudes'));
lon_sic_w = mod(lon_sic + 180, 360) - 180;

F = dir(fullfile(sicFolder, 'asi-AMSR2-n6250-2025*.hdf'));

D.SIC = NaN(height(D), 1);

mapSICsum = NaN(size(lat_sic));
mapSICcount = zeros(size(lat_sic));

for k = 1:length(F)

    fname = F(k).name;
    tok = regexp(fname, 'asi-AMSR2-n6250-(\d{8})-v', 'tokens', 'once');

    if isempty(tok)
        continue
    end

    fileDate = datetime(tok{1}, 'InputFormat','yyyyMMdd');

    sic = double(hdfread(fullfile(F(k).folder, fname), ...
        'ASI Ice Concentration'));
    sic(sic < 0 | sic > 100) = NaN;

    if fileDate >= datetime(2025,7,9) && fileDate <= datetime(2025,8,27)

        valid = isfinite(sic);

        if all(isnan(mapSICsum(:)))
            mapSICsum = zeros(size(sic));
            mapSICcount = zeros(size(sic));
        end

        mapSICsum(valid) = mapSICsum(valid) + sic(valid);
        mapSICcount(valid) = mapSICcount(valid) + 1;
    end

    idx = dateshift(D.Date, 'start','day') == dateshift(fileDate, 'start','day');

    if ~any(idx)
        continue
    end

    rows = find(idx);

    for r = rows'

        lon0 = mod(D.lon(r) + 180, 360) - 180;
        lat0 = D.lat(r);

        dlon = lon_sic_w - lon0;
        dlon = mod(dlon + 180, 360) - 180;

        dist2 = (lat_sic - lat0).^2 + ...
            (dlon .* cosd(lat0)).^2;

        [~, ind] = min(dist2(:));
        [I0, J0] = ind2sub(size(sic), ind);

        Imin = max(1, I0 - radius);
        Imax = min(size(sic,1), I0 + radius);
        Jmin = max(1, J0 - radius);
        Jmax = min(size(sic,2), J0 + radius);

        block = sic(Imin:Imax, Jmin:Jmax);

        D.SIC(r) = mean(block(:), 'omitnan');
    end
end

sic_map = mapSICsum ./ mapSICcount;
sic_map(mapSICcount == 0) = NaN;
sic_map(lat_sic > 87 | lon_sic_w < -35 | lon_sic_w > 50) = NaN;

window_rad = 3;
window_sic = 3;

D.MeanFluxPlot = D.MeanFlux;
D.SIC_smooth = D.SIC;

floeNames = unique(D.floe);

for i = 1:numel(floeNames)

    idx = D.floe == floeNames(i);

    if window_rad > 1
        D.MeanFluxPlot(idx) = movmean(D.MeanFlux(idx), ...
            window_rad, 'omitnan');
    end

    if window_sic > 1
        D.SIC_smooth(idx) = movmean(D.SIC(idx), ...
            window_sic, 'omitnan');
    end
end

idx1 = D.floe == "Floe1_P326";
idx2 = D.floe == "Floe2_P333";
idx3 = D.floe == "Floe3_P323";

eraIdx1 = idx1 & D.RadSource == "ERA5";
eraIdx2 = idx2 & D.RadSource == "ERA5";
eraIdx3 = idx3 & D.RadSource == "ERA5";

lines = readlines(surfFile);
headerLine = find(startsWith(lines,"Date/Time"),1);

opts = detectImportOptions(surfFile, ...
    "FileType","text", ...
    "Delimiter","\t", ...
    "NumHeaderLines",headerLine-1, ...
    "VariableNamingRule","preserve");

Tsurf = readtable(surfFile,opts);

time = datetime(Tsurf.("Date/Time"), ...
    "InputFormat","yyyy-MM-dd'T'HH:mm:ss");

latSurf  = Tsurf.("Latitude");
lonSurf  = Tsurf.("Longitude");
tempSurf = Tsurf.("Temp [°C]");
salSurf  = Tsurf.("Sal");
depthSurf = Tsurf.("Depth water [m]");
tempFlag = Tsurf.("QF water temp");
salFlag  = Tsurf.("QF sal");

p = gsw_p_from_z(-depthSurf, latSurf);
SA = gsw_SA_from_SP(salSurf,p,lonSurf,latSurf);
Tf = gsw_t_freezing(SA,p,0);
deltaT = tempSurf - Tf;

good = ~isnat(time) & ...
       ~isnan(latSurf) & ~isnan(lonSurf) & ...
       ~isnan(tempSurf) & ~isnan(salSurf) & ...
       ~isnan(depthSurf) & ...
       ~isnan(deltaT) & ...
       tempFlag <= 2 & ...
       salFlag <= 2;

time = time(good);
latSurf = latSurf(good);
lonSurf = lonSurf(good);
tempSurf = tempSurf(good);
salSurf = salSurf(good);
Tf = Tf(good);
deltaT = deltaT(good);

visitName = [
    "Visit 1"; "Visit 1"; "Visit 1"
    "Visit 2"; "Visit 2"; "Visit 2"
    "Visit 3"; "Visit 3"; "Visit 3"
    "Visit 4"; "Visit 4"; "Visit 4"
];

floeName = [
    "Floe 1"; "Floe 2"; "Floe 3"
    "Floe 1"; "Floe 2"; "Floe 3"
    "Floe 1 new"; "Floe 2"; "Floe 3"
    "Floe 1 recovery"; "Floe 2"; "Floe 3"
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

nStations = numel(visitName);
meanDeltaT = nan(nStations,1);

for i = 1:nStations
    idx = time >= startDate(i) & time <= endDate(i);
    meanDeltaT(i) = mean(deltaT(idx),"omitnan");
end

visitMidDate = startDate + (endDate - startDate)/2;



% -------------------------------------------------------------------------
% ERA5 rain and snow at daily floe positions
% -------------------------------------------------------------------------
precip_time_acc = nc_time_any_units(precipAccFile, "valid_time");
precip_time_inst = nc_time_any_units(precipInstFile, "valid_time");

precip_lat = double(ncread(precipAccFile, "latitude"));
precip_lon = mod(double(ncread(precipAccFile, "longitude")) + 180, 360) - 180;

total_precip = double(ncread(precipAccFile, "tp"));
precip_type = double(ncread(precipInstFile, "ptype"));

% Sort coordinates so interp2 receives monotonically increasing axes.
[precip_lon, sortPrecipLon] = sort(precip_lon);
total_precip = total_precip(sortPrecipLon,:,:);
precip_type = precip_type(sortPrecipLon,:,:);

[precip_lat, sortPrecipLat] = sort(precip_lat);
total_precip = total_precip(:,sortPrecipLat,:);
precip_type = precip_type(:,sortPrecipLat,:);

% ERA5 total precipitation is stored in metres of water equivalent.
total_precip_mm = total_precip .* 1000;

hourlyPrecip = table();

for r = 1:height(D)

    thisDate = dateshift(D.Date(r), 'start', 'day');
    idxHour = dateshift(precip_time_acc, 'start', 'day') == thisDate;

    if ~any(idxHour)
        continue
    end

    lon0 = mod(D.lon(r) + 180, 360) - 180;
    lat0 = D.lat(r);

    hourIndices = find(idxHour);
    hoursToday = precip_time_acc(idxHour);

    for k = 1:numel(hourIndices)

        precipGrid = total_precip_mm(:,:,hourIndices(k));
        precipHere = interp2( ...
            precip_lon, precip_lat, precipGrid', ...
            lon0, lat0, 'linear');

        idxInstant = precip_time_inst == hoursToday(k);

        if any(idxInstant)
            typeGrid = precip_type(:,:,find(idxInstant,1));
            typeHere = interp2( ...
                precip_lon, precip_lat, typeGrid', ...
                lon0, lat0, 'nearest');
        else
            typeHere = NaN;
        end

        hourlyPrecip = [hourlyPrecip; table( ...
            hoursToday(k), thisDate, D.floe(r), ...
            precipHere, typeHere, ...
            'VariableNames', ...
            {'time','Date','floe','precip_mm','ptype'})]; %#ok<AGROW>
    end
end

% Classification follows the supplied precipitation script:
% rain-like = rain, freezing rain, ice pellets, or mixed rain/snow;
% snow-like = snow or wet snow.
hourlyPrecip.simpleType = NaN(height(hourlyPrecip),1);
hourlyPrecip.simpleType( ...
    ismember(round(hourlyPrecip.ptype), [1 3 4 7])) = 1;
hourlyPrecip.simpleType( ...
    ismember(round(hourlyPrecip.ptype), [5 6])) = 2;

D.TotalPrecip_mm_day = NaN(height(D),1);
D.Rain_mm_day = NaN(height(D),1);
D.Snow_mm_day = NaN(height(D),1);

precipThresholdHour = 0.05;  % mm w.e. h^-1

for r = 1:height(D)

    idx = hourlyPrecip.Date == D.Date(r) & ...
        hourlyPrecip.floe == D.floe(r);

    if ~any(idx)
        continue
    end

    D.TotalPrecip_mm_day(r) = ...
        sum(hourlyPrecip.precip_mm(idx), 'omitnan');

    idxWet = idx & ...
        hourlyPrecip.precip_mm >= precipThresholdHour & ...
        isfinite(hourlyPrecip.simpleType);

    D.Rain_mm_day(r) = sum( ...
        hourlyPrecip.precip_mm(idxWet & ...
        hourlyPrecip.simpleType == 1), 'omitnan');

    D.Snow_mm_day(r) = sum( ...
        hourlyPrecip.precip_mm(idxWet & ...
        hourlyPrecip.simpleType == 2), 'omitnan');
end

% Common plotting dates and visit labels.
stationLabel = [
    "1A"; "2A"; "3A"
    "1B"; "2B"; "3B"
    "1C"; "2C"; "3C"
    "1D"; "2D"; "3D"
];

visitMidDate(12) = startDate(12);
visitNum = datenum(visitMidDate);

visitColors = zeros(numel(stationLabel),3);
for k = 1:numel(stationLabel)
    regimeNumber = str2double(extractBefore(stationLabel(k),2));
    visitColors(k,:) = c_reg{regimeNumber};
end

xStart = datenum(datetime(2025,7,6));
xEnd = datenum(datetime(2025,8,31));

rainEventStart = datenum(datetime(2025,8,4));
rainEventEnd = datenum(datetime(2025,8,6));
snowEventStart = datenum(datetime(2025,7,22));
snowEventEnd = datenum(datetime(2025,7,25));

%% SAVE PROCESSED DATA
scriptDir = fileparts(mfilename('fullpath'));
outputDir = fullfile(scriptDir,'processed');
if ~isfolder(outputDir), mkdir(outputDir); end
save(fullfile(outputDir,'map_forcing_precipitation.mat'), ...
    'c_reg', 'fs', 'D', 'idx1', 'idx2', ...
    'idx3', 'eraIdx1', 'eraIdx2', 'eraIdx3', 'lon_sic_w', ...
    'lat_sic', 'sic_map', 'lon_1', 'lat_1', 'lbl_1', ...
    'lon_2', 'lat_2', 'lbl_2', 'lon_3', 'lat_3', ...
    'lbl_3', 'window_rad', 'floeNames', 'visitNum', 'stationLabel', ...
    'visitColors', 'xStart', 'xEnd', 'rainEventStart', 'rainEventEnd', ...
    'snowEventStart', 'snowEventEnd', 'floeName', 'visitMidDate', 'meanDeltaT', '-v7.3');

%% HELPERS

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

function [t, x, keepIdx] = signalFromCleaned(t_raw, rawSignal, cleanSignal)

rawSignal = double(rawSignal(:));
cleanSignal = double(cleanSignal(:));
t_raw = t_raw(:);

% Make sure raw signal and raw time are compatible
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

% In case some clean values could not be matched
n2 = min([numel(t), numel(x), numel(keepIdx)]);

t = t(1:n2);
x = x(1:n2);
keepIdx = keepIdx(1:n2);

good = isfinite(x) & ~isnat(t);

t = t(good);
x = x(good);
keepIdx = keepIdx(good);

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

function t = nc_time_any_units(ncfile, varname)

time_raw = double(ncread(ncfile, varname));
info = ncinfo(ncfile, varname);

units = "";
for i = 1:numel(info.Attributes)
    if strcmpi(info.Attributes(i).Name, 'units')
        units = string(info.Attributes(i).Value);
    end
end

tok = regexp(units, ...
    '(seconds|hours|days) since ([0-9]{4}-[0-9]{2}-[0-9]{2})([ T][0-9]{2}:[0-9]{2}:[0-9]{2})?', ...
    'tokens', 'once');

if isempty(tok)
    t = datetime(time_raw, 'ConvertFrom','posixtime');
else
    unit = tok{1};
    date0 = tok{2};

    if numel(tok) >= 3 && ~isempty(tok{3})
        time0 = strtrim(tok{3});
        t0 = datetime(date0 + " " + time0, ...
            'InputFormat','yyyy-MM-dd HH:mm:ss');
    else
        t0 = datetime(date0, 'InputFormat','yyyy-MM-dd');
    end

    switch unit
        case "seconds"
            t = t0 + seconds(time_raw);
        case "hours"
            t = t0 + hours(time_raw);
        case "days"
            t = t0 + days(time_raw);
    end
end

end


