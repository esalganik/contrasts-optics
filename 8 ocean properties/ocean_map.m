clear; clc; close all

file = "C:\Users\evsalg001\Downloads\PS149_surf_oce.tab";

lines = readlines(file);
headerLine = find(startsWith(lines,"Date/Time"),1);

opts = detectImportOptions(file, ...
    "FileType","text", ...
    "Delimiter","\t", ...
    "NumHeaderLines",headerLine-1, ...
    "VariableNamingRule","preserve");

T = readtable(file,opts);

time = datetime(T.("Date/Time"), ...
    "InputFormat","yyyy-MM-dd'T'HH:mm:ss");

lat  = T.("Latitude");
lon  = T.("Longitude");
temp = T.("Temp [°C]");
sal  = T.("Sal");

% TEOS-10 freezing point calculation
% Sal = Practical Salinity, PSS-78
% Temp = in-situ temperature
p = gsw_p_from_z(-11 .* ones(size(sal)), lat);  % inlet depth 11 m
saturation_fraction = 0;                        % 0 = air-free
SA = gsw_SA_from_SP(sal,p,lon,lat);
Tf = gsw_t_freezing(SA,p,saturation_fraction);
deltaT = temp - Tf;

good = ~isnat(time) & ...
       ~isnan(lat) & ~isnan(lon) & ...
       ~isnan(temp) & ~isnan(sal) & ...
       ~isnan(deltaT);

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
    "Floe 1"; "Floe 2"; "Floe 3"
    "Floe 1"; "Floe 2"; "Floe 3"
];

startDate = datetime([
    "2025-07-09"; "2025-07-14"; "2025-07-19"
    "2025-07-25"; "2025-07-30"; "2025-08-04"
    "2025-08-09"; "2025-08-12"; "2025-08-16"
    "2025-08-21"; "2025-08-23"; "2025-08-26"
]);

endDate = datetime([
    "2025-07-12"; "2025-07-17"; "2025-07-22"
    "2025-07-28"; "2025-08-01"; "2025-08-06"
    "2025-08-10"; "2025-08-14"; "2025-08-18"
    "2025-08-21"; "2025-08-24"; "2025-08-27"
]);

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

n = numel(visitName);

N = zeros(n,1);
meanDeltaT = nan(n,1);
medianDeltaT = nan(n,1);
stdDeltaT = nan(n,1);
meanTemp = nan(n,1);
meanTf = nan(n,1);
meanSal = nan(n,1);
meanLat = nan(n,1);
meanLon = nan(n,1);

for i = 1:n
    idx = time >= startDate(i) & time < endDate(i) + days(1);

    N(i) = sum(idx);

    meanDeltaT(i) = mean(deltaT(idx),"omitnan");
    medianDeltaT(i) = median(deltaT(idx),"omitnan");
    stdDeltaT(i) = std(deltaT(idx),"omitnan");

    meanTemp(i) = mean(temp(idx),"omitnan");
    meanTf(i) = mean(Tf(idx),"omitnan");
    meanSal(i) = mean(sal(idx),"omitnan");

    meanLat(i) = mean(lat(idx),"omitnan");
    meanLon(i) = mean(lon(idx),"omitnan");
end

summaryTable = table(visitName(:), floeName(:), startDate(:), endDate(:), N(:), ...
    meanDeltaT(:), medianDeltaT(:), stdDeltaT(:), ...
    meanTemp(:), meanTf(:), meanSal(:), meanLat(:), meanLon(:), ...
    'VariableNames', {'Visit','Floe','StartDate','EndDate','N', ...
    'Mean_T_minus_Tf','Median_T_minus_Tf','Std_T_minus_Tf', ...
    'Mean_T','Mean_Tf','Mean_Salinity','Mean_Latitude','Mean_Longitude'});

% disp(summaryTable)
% 
% writetable(summaryTable,"T_minus_Tfreezing_summary_by_visit_floe.csv")

visitMidDate = startDate + (endDate - startDate)/2;

%% ==========================================================
% MAP OF T - Tf WITH VISIT MARKERS
% ===========================================================
close all;

campaignStart = min(startDate);
campaignEnd   = max(endDate) + days(1);

idxCampaign = time >= campaignStart & time <= campaignEnd;

% Color limits for T-Tf
dTmin = 0.0;
dTmax = 0.5;

figure('Color','w','Position',[100 100 1000 500])
hold on

% -----------------------------------------------------------
% Track colored by instantaneous T-Tf
% -----------------------------------------------------------

scatter(lon(idxCampaign), ...
        lat(idxCampaign), ...
        20, ...
        deltaT(idxCampaign), ...
        'filled')

% Large visit markers
scatter(meanLon,...
        meanLat,...
        350,...
        meanDeltaT,...
        'filled',...
        'MarkerEdgeColor','k',...
        'LineWidth',1.5)

% Labels
visitLetter = {'A','B','C','D'};

for i = 1:length(meanLon)

    floeNum = mod(i-1,3) + 1;
    visitNum = ceil(i/3);

    label = sprintf('%d%s',floeNum,visitLetter{visitNum});

    text(meanLon(i),...
         meanLat(i)+0.2,...
         label,...
         'Color','k',...
         'FontSize',11,...
         'FontWeight','bold',...
         'HorizontalAlignment','center');

end

colormap(turbo)
clim([dTmin dTmax])

cb = colorbar;
cb.Label.String = 'T - T_f [°C]';

xlabel('Longitude')
ylabel('Latitude')
title('Surface Ocean T - T_f During Floe Campaign')

xlim([-20 35])
ylim([82 85.5])

box on

exportgraphics(gcf, 'Ocean_temperature.png', ...
    'Resolution', 300)