clear; clc; close all

file = "C:\Users\evsalg001\Downloads\PS149_surf_oce.tab";

lines = readlines(file);
headerLine = find(startsWith(lines,"Date/Time"),1);

opts = detectImportOptions(file,...
    "FileType","text",...
    "Delimiter","\t",...
    "NumHeaderLines",headerLine-1,...
    "VariableNamingRule","preserve");

T = readtable(file,opts);

time = datetime(T.("Date/Time"),...
    "InputFormat","yyyy-MM-dd'T'HH:mm:ss");

lat  = T.("Latitude");
lon  = T.("Longitude");
temp = T.("Temp [°C]");
sal  = T.("Sal");
depth = T.("Depth water [m]");
tempFlag = T.("QF water temp");
salFlag  = T.("QF sal");

% TEOS-10 freezing point calculation
% Sal = Practical Salinity, PSS-78
% Temp = in-situ temperature
% p = gsw_p_from_z(-11 .* ones(size(sal)), lat);  % inlet depth 11 m
p = gsw_p_from_z(-depth, lat);
saturation_fraction = 0;                        % 0 = air-free
SA = gsw_SA_from_SP(sal,p,lon,lat);
Tf = gsw_t_freezing(SA,p,saturation_fraction);
deltaT = temp - Tf;

good = ~isnat(time) & ...
       ~isnan(lat) & ~isnan(lon) & ...
       ~isnan(temp) & ~isnan(sal) & ...
       ~isnan(depth) & ...
       ~isnan(deltaT) & ...
       tempFlag <= 2 & ...
       salFlag <= 2;

time = time(good);
lat = lat(good);
lon = lon(good);
temp = temp(good);
sal = sal(good);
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

n = numel(visitName);

N = zeros(n,1);
meanDeltaT = nan(n,1);
medianDeltaT = nan(n,1);
stdDeltaT = nan(n,1);
minDeltaT = nan(n,1);
maxDeltaT = nan(n,1);
meanTemp = nan(n,1);
meanTf = nan(n,1);
meanSal = nan(n,1);
meanLat = nan(n,1);
meanLon = nan(n,1);

for i = 1:n

    idx = time >= startDate(i) & time <= endDate(i);

    x = deltaT(idx);

    N(i) = sum(~isnan(x));

    meanDeltaT(i) = mean(x,"omitnan");
    medianDeltaT(i) = median(x,"omitnan");
    stdDeltaT(i) = std(x,"omitnan");
    minDeltaT(i) = min(x,[],"omitnan");
    maxDeltaT(i) = max(x,[],"omitnan");

    meanTemp(i) = mean(temp(idx),"omitnan");
    meanTf(i) = mean(Tf(idx),"omitnan");
    meanSal(i) = mean(sal(idx),"omitnan");
    meanLat(i) = mean(lat(idx),"omitnan");
    meanLon(i) = mean(lon(idx),"omitnan");

end

summaryTable = table(visitName(:), floeName(:), startDate(:), endDate(:), N(:), ...
    meanDeltaT(:), medianDeltaT(:), stdDeltaT(:), minDeltaT(:), maxDeltaT(:), ...
    meanTemp(:), meanTf(:), meanSal(:), meanLat(:), meanLon(:), ...
    'VariableNames', {'Visit','Floe','StartDate','EndDate','N', ...
    'Mean_T_minus_Tf','Median_T_minus_Tf','Std_T_minus_Tf', ...
    'Min_T_minus_Tf','Max_T_minus_Tf', ...
    'Mean_T','Mean_Tf','Mean_Salinity','Mean_Latitude','Mean_Longitude'});

%% Simple timeline: T - Tf between first and last visits

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

visitMidDate = startDate + (endDate - startDate)/2;

figure('Color','w','Position',[100 100 1000 420])
hold on

for f = 1:3

    if f == 1
        idx = contains(floeName,'Floe 1');
        floeLabel = 'Floe 1';
    elseif f == 2
        idx = strcmp(floeName,'Floe 2');
        floeLabel = 'Floe 2';
    else
        idx = strcmp(floeName,'Floe 3');
        floeLabel = 'Floe 3';
    end

    x = visitMidDate(idx);
    y = meanDeltaT(idx);

    [x,ord] = sort(x);
    y = y(ord);

    plot(x,y,'-o', ...
        'Color',c_reg{f}, ...
        'MarkerFaceColor',c_reg{f}, ...
        'MarkerEdgeColor','k', ...
        'LineWidth',2, ...
        'MarkerSize',8, ...
        'DisplayName',floeLabel)
end

ylabel('Mean T - T_f [°C]')
title('Timeline of Surface Water Temperature Relative to Freezing Point')

legend('Location','best')
box on

xlim([min(startDate)-days(2), max(endDate)+days(2)])
ylim([0 0.8])
xtickformat('dd-MMM')

%% Simple map: ship track colored by T - Tf, with floe visit markers

campaignStart = min(startDate);
campaignEnd = max(endDate);

idxCampaign = time >= campaignStart & time <= campaignEnd;

% Map only between first and last floe visits

campaignStart = min(startDate);
campaignEnd   = max(endDate) + days(1);

idxCampaign = time >= campaignStart & time <= campaignEnd;

figure('Color','w')

scatter(lon(idxCampaign),lat(idxCampaign),10,deltaT(idxCampaign),'filled')
hold on

plot(lon(idxCampaign),lat(idxCampaign), ...
    'Color',[0.7 0.7 0.7], ...
    'LineWidth',0.5)

for f = 1:3

    if f == 1
        idx = contains(floeName,'Floe 1');
    elseif f == 2
        idx = strcmp(floeName,'Floe 2');
    else
        idx = strcmp(floeName,'Floe 3');
    end

    scatter(meanLon(idx),meanLat(idx),150,...
        c_reg{f},...
        'filled',...
        'MarkerEdgeColor','k')
end

xlabel('Longitude')
ylabel('Latitude')
colorbar
title('Surface Ocean T - T_f During Floe Campaign')

xlim([-20 35])
ylim([82 86])

grid on