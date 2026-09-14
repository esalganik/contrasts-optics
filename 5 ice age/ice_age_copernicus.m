close all; clc; clear

% Settings

selectedDate = datetime(2025,7,1);

iceAgeFolder = "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\ice_age_nersc";
iceAgeFile   = fullfile(iceAgeFolder, "nersc_siage_arctic65_20250701.nc");

outFig = "map_ice_age_20250701.png";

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

% Read Polarstern daily position, used for missing early buoy days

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

% Read NERSC sea-ice age NetCDF

lon_age = double(ncread(iceAgeFile, "longitude"));
lat_age = double(ncread(iceAgeFile, "latitude"));
ice_age = double(ncread(iceAgeFile, "siage"));
flag    = double(ncread(iceAgeFile, "status_flag"));

ice_age = squeeze(ice_age);
flag    = squeeze(flag);

% Convert longitude to -180 to 180.
lon_age_w = mod(lon_age + 180, 360) - 180;

% Keep only nominal retrievals.
% status_flag: 1 nominal, 2 land, 3 invalid.
ice_age(flag ~= 1) = NaN;

% Valid range from file attributes.
ice_age(ice_age < 0 | ice_age > 20) = NaN;

% Regional mask for PS149 map.
ice_age(lat_age > 87 | lon_age_w < -35 | lon_age_w > 50) = NaN;

ageUnits = "years";
ageVarName = "siage";

%% Estimate sea-ice age along floe trajectories

D.IceAge = NaN(height(D),1);

ageFiles = dir(fullfile(iceAgeFolder, "nersc_siage_arctic65_2025*.nc"));

searchRadius = 1; % grid cells around nearest pixel. Use 0 for nearest pixel only.

for k = 1:numel(ageFiles)

    thisFile = fullfile(ageFiles(k).folder, ageFiles(k).name);

    tok = regexp(ageFiles(k).name, 'nersc_siage_arctic65_(\d{8})\.nc', 'tokens', 'once');

    if isempty(tok)
        continue
    end

    fileDate = datetime(tok{1}, 'InputFormat','yyyyMMdd');

    idxDate = D.Date == dateshift(fileDate, 'start','day');

    if ~any(idxDate)
        continue
    end

    lon_age = double(ncread(thisFile, "longitude"));
    lat_age = double(ncread(thisFile, "latitude"));
    ice_age = double(squeeze(ncread(thisFile, "siage")));
    flag    = double(squeeze(ncread(thisFile, "status_flag")));

    lon_age_w = mod(lon_age + 180, 360) - 180;

    % Keep only nominal retrievals.
    ice_age(flag ~= 1) = NaN;
    ice_age(ice_age < 0 | ice_age > 20) = NaN;

    rows = find(idxDate);

    for rr = rows'

        lon0 = mod(D.lon(rr) + 180, 360) - 180;
        lat0 = D.lat(rr);

        dlon = lon_age_w - lon0;
        dlon = mod(dlon + 180, 360) - 180;

        dist2 = (lat_age - lat0).^2 + ...
            (dlon .* cosd(lat0)).^2;

        [~, ind] = min(dist2(:), [], 'omitnan');
        [I0, J0] = ind2sub(size(ice_age), ind);

        Imin = max(1, I0 - searchRadius);
        Imax = min(size(ice_age,1), I0 + searchRadius);
        Jmin = max(1, J0 - searchRadius);
        Jmax = min(size(ice_age,2), J0 + searchRadius);

        block = ice_age(Imin:Imax, Jmin:Jmax);

        D.IceAge(rr) = mean(block(:), 'omitnan');
    end
end

%% Summary statistics for manuscript

floeList = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];
regimeLabel = ["Regime 1"; "Regime 2"; "Regime 3"];

AgeSummary = table();

for i = 1:numel(floeList)

    idx = D.floe == floeList(i) & isfinite(D.IceAge);

    AgeSummary.Regime(i,1) = regimeLabel(i);
    AgeSummary.N(i,1) = sum(idx);
    AgeSummary.MedianAge_yr(i,1) = median(D.IceAge(idx), "omitnan");
    AgeSummary.MeanAge_yr(i,1) = mean(D.IceAge(idx), "omitnan");
    AgeSummary.MinAge_yr(i,1) = min(D.IceAge(idx));
    AgeSummary.MaxAge_yr(i,1) = max(D.IceAge(idx));
    AgeSummary.P25Age_yr(i,1) = prctile(D.IceAge(idx), 25);
    AgeSummary.P75Age_yr(i,1) = prctile(D.IceAge(idx), 75);
end

disp(AgeSummary)

%% Plot map and ice-age time series

close all; clc

figure
set(gcf,'Units','inches','Position',[1 3 10.5 4.8])

tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% Panel a: sea-ice age map

axMap = nexttile(1);

m_proj('lambert','lons',[-30 40],'lat',[80 85.5]);
hold on

m_pcolor(lon_age_w, lat_age, ice_age);
shading flat

colormap(axMap, parula)
clim([0 5])

m_gshhs_i('patch',[0.7 0.7 0.7], 'edgecolor','none');
m_grid('linewi',0.7,'linestyle',':','layer','top','FontSize',fs);

m_line(D.lon(idx1), D.lat(idx1), 'color', c_reg{1}, 'linewi', 2.6);
m_line(D.lon(idx2), D.lat(idx2), 'color', c_reg{2}, 'linewi', 2.6);
m_line(D.lon(idx3), D.lat(idx3), 'color', c_reg{3}, 'linewi', 2.6);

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

p = m_text(-30+1, 80+0.3, 'Greenland');
set(p,'Rotation',-30,'Color', [.4 .4 .4], ...
    'HorizontalAlignment','left','FontSize',fs-2);

p = m_text(25, 80+0.5, 'Svalbard');
set(p,'Rotation',+23,'Color', [.7 .7 .7], ...
    'HorizontalAlignment','left','FontSize',fs-2);

p = m_text(1, 80+0.3, 'Fram Strait');
set(p,'Rotation',+0,'Color', [.7 .7 .7], ...
    'HorizontalAlignment','left','FontSize',fs-2);

title(sprintf('Sea-ice age on %s', datestr(selectedDate,'dd mmm yyyy')), ...
    'FontSize',fs, 'FontWeight','normal');

cb = colorbar(axMap);
cb.Label.String = 'Sea-ice age (years)';
cb.FontSize = fs;

text(axMap, -0.16, 1.05, '(a)', ...
    'Units','normalized', ...
    'FontSize',10)

% Panel b: sea-ice age along trajectories

axAge = nexttile(2);
hold on

plot(D.Date(idx1), D.IceAge(idx1), '-o', ...
    'Color', c_reg{1}, ...
    'MarkerFaceColor', c_reg{1}, ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 2, ...
    'MarkerSize', 5)

plot(D.Date(idx2), D.IceAge(idx2), '-o', ...
    'Color', c_reg{2}, ...
    'MarkerFaceColor', c_reg{2}, ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 2, ...
    'MarkerSize', 5)

plot(D.Date(idx3), D.IceAge(idx3), '-o', ...
    'Color', c_reg{3}, ...
    'MarkerFaceColor', c_reg{3}, ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 2, ...
    'MarkerSize', 5)

yline(1, ':', 'FYI threshold', ...
    'FontSize', fs-1, ...
    'LabelHorizontalAlignment','left');

ylabel('Sea-ice age (years)')
xlabel('Date in 2025')
ylim([0 2])
box on
grid on

legend({'Regime 1','Regime 2','Regime 3'}, ...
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

% exportgraphics(gcf, 'map_and_trajectory_ice_age.png', ...
%     'Resolution', 300)

%% Helpers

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

function [lon, lat, age, units, ageVarName] = readIceAgeNersc(ncfile)

info = ncinfo(ncfile);
varNames = string({info.Variables.Name});

% Try common longitude and latitude names
lonCandidates = ["lon","longitude","Longitudes","nav_lon","TLON"];
latCandidates = ["lat","latitude","Latitudes","nav_lat","TLAT"];

lonName = findFirstExisting(varNames, lonCandidates);
latName = findFirstExisting(varNames, latCandidates);

if lonName == ""
    error('Could not find longitude variable. Run ncdisp("%s") and set lonName manually.', ncfile)
end

if latName == ""
    error('Could not find latitude variable. Run ncdisp("%s") and set latName manually.', ncfile)
end

lon = double(ncread(ncfile, lonName));
lat = double(ncread(ncfile, latName));

% Try to identify the sea-ice-age variable
lowerNames = lower(varNames);

isAge = contains(lowerNames, "age") | contains(lowerNames, "siage");
notCoord = ~ismember(lowerNames, lower([lonName, latName, "time", "x", "y"]));
notUncertainty = ~contains(lowerNames, "uncert") & ...
                 ~contains(lowerNames, "error") & ...
                 ~contains(lowerNames, "std");

cand = varNames(isAge & notCoord & notUncertainty);

if isempty(cand)
    disp("Variables in file:")
    disp(varNames')
    error('Could not automatically identify ice-age variable. Set ageVarName manually in readIceAgeNersc.')
end

ageVarName = cand(1);
age = double(ncread(ncfile, ageVarName));
age = squeeze(age);

% If age is transposed relative to lon/lat, fix it
if ~isequal(size(age), size(lon)) && isequal(size(age'), size(lon))
    age = age';
end

% Read attributes
units = getAttString(ncfile, ageVarName, "units");

fillValue = getAttNumeric(ncfile, ageVarName, "_FillValue");
missingValue = getAttNumeric(ncfile, ageVarName, "missing_value");
scaleFactor = getAttNumeric(ncfile, ageVarName, "scale_factor");
addOffset = getAttNumeric(ncfile, ageVarName, "add_offset");

if ~isnan(fillValue)
    age(age == fillValue) = NaN;
end

if ~isnan(missingValue)
    age(age == missingValue) = NaN;
end

if ~isnan(scaleFactor)
    age = age .* scaleFactor;
end

if ~isnan(addOffset)
    age = age + addOffset;
end

% Handle 1D lon/lat grids if needed
if isvector(lon) && isvector(lat)
    [lon, lat] = meshgrid(lon, lat);
    if isequal(size(age), fliplr(size(lon)))
        age = age';
    end
end

end

function name = findFirstExisting(varNames, candidates)

name = "";
for i = 1:numel(candidates)
    idx = strcmpi(varNames, candidates(i));
    if any(idx)
        name = varNames(find(idx,1));
        return
    end
end

end

function value = getAttString(ncfile, varname, attname)

value = "";
try
    value = string(ncreadatt(ncfile, varname, attname));
catch
end

end

function value = getAttNumeric(ncfile, varname, attname)

value = NaN;
try
    value = double(ncreadatt(ncfile, varname, attname));
catch
end

end