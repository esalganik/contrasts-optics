%% plot_transflectance_BB2_three_panels_instantaneous_ratio.m
%
% Three-panel comparison of:
%   - radiation-station-derived broadband transflectance from cleaned BB2 data
%   - ROV-derived broadband transflectance at visit dates
%
% Main processing:
%   1. Match cleaned BB2 incoming and transmitted values back to BB1 timestamps.
%   2. Join incoming and transmitted data at common timestamps.
%   3. Calculate instantaneous transmittance:
%        tau = transmitted / incoming
%   4. Convert to transflectance:
%        transflectance = tau / 1.68
%   5. Average instantaneous transflectance by day.
%
% This differs from ratio-of-daily-means:
%   mean(transmitted) / mean(incoming)
%
% Here we use:
%   mean(transmitted / incoming)

clear; close all; clc

% USER SETTINGS

stationFiles = [
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R29_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R30_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R31_merged.mat"
];

stationNames = ["2025R29"; "2025R30"; "2025R31"];
regimeNames  = ["Regime 1"; "Regime 2"; "Regime 3"];

% Regime colors
c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

% Filtering
minIncoming = 20;          % W m^-2, removes low-light noisy ratios
maxTransflectance = 0.5;   % remove unrealistic values
smoothWindow = 1;          % days; set to 1 for no smoothing

% Conversion from transmittance to transflectance
transflectanceFactor = 1.68;

% Plot range
xStart = datetime(2025,7,9);
xEnd   = datetime(2025,8,31);

% Export
outputFile = 'transflectance_3_panels.png';
exportDPI = 300;

% ROV-DERIVED BROADBAND TRANSMITTANCE VALUES

% ROV-derived broadband transmittance at visit dates.
% Regime 3 values use the corrected transmittance series.
Trov = table();

Trov.Date = [
    datetime(2025,7,11,12,0,0)
    datetime(2025,7,27,12,0,0)
    datetime(2025,8,9,12,0,0)

    datetime(2025,7,16,12,0,0)
    datetime(2025,7,31,12,0,0)
    datetime(2025,8,12,12,0,0)
    datetime(2025,8,23,12,0,0)

    datetime(2025,7,22,12,0,0)
    datetime(2025,8,4,12,0,0)
    datetime(2025,8,17,12,0,0)
    datetime(2025,8,26,12,0,0)
];

Trov.regime = [
    1; 1; 1
    2; 2; 2; 2
    3; 3; 3; 3
];

Trov.Visit = [
    "A"
    "B"
    "C"

    "A"
    "B"
    "C"
    "D"

    "A"
    "B"
    "C"
    "D"
];

Trov.Transmittance = [
    0.2082
    0.1018
    0.0891

    0.0662
    0.0986
    0.1169
    0.1019

    0.0538
    0.0601
    0.0552
    0.0562
];

% Convert ROV transmittance to transflectance
Trov.Transflectance = Trov.Transmittance ./ transflectanceFactor;

% READ BB2 STATION DATA AND CALCULATE DAILY TRANSFLECTANCE

Tall = table();

for s = 1:numel(stationFiles)

    S = load(stationFiles(s));

    t_raw = datetime(S.gps.time(:), 'ConvertFrom','datenum');

    % Get cleaned BB2 incoming with timestamps
    [tIn, incoming] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.incom_bb_1, ...
        S.data_f.incom_bb_2);

    % Get cleaned BB2 transmitted with timestamps
    [tTr, transmitted] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.irrad_bb_1, ...
        S.data_f.irrad_bb_2);

    % Put both signals into tables
    Tin = table(tIn, incoming, ...
        'VariableNames', {'time','Incoming'});

    Ttr = table(tTr, transmitted, ...
        'VariableNames', {'time','Transmitted'});

    % Join only timestamps where both incoming and transmitted are available
    Tinst = innerjoin(Tin, Ttr, 'Keys','time');

    % Instantaneous transmittance
    Tinst.Transmittance = Tinst.Transmitted ./ Tinst.Incoming;

    % Convert instantaneous transmittance to transflectance
    Tinst.Transflectance = Tinst.Transmittance ./ transflectanceFactor;

    % Quality control
    Tinst.Transflectance(Tinst.Incoming < minIncoming) = NaN;
    Tinst.Transflectance(Tinst.Transflectance < 0) = NaN;
    Tinst.Transflectance(Tinst.Transflectance > maxTransflectance) = NaN;

    % Daily mean of instantaneous transflectance
    Tinst.Date = dateshift(Tinst.time, 'start','day');

    G = groupsummary(Tinst, 'Date', 'mean', ...
        {'Incoming','Transmitted','Transmittance','Transflectance'});

    T = table();
    T.Date = G.Date;
    T.Incoming = G.mean_Incoming;
    T.Transmitted = G.mean_Transmitted;
    T.Transmittance = G.mean_Transmittance;
    T.Transflectance = G.mean_Transflectance;

    % Optional smoothing
    if smoothWindow > 1
        T.TransflectanceSmooth = movmean(T.Transflectance, ...
            smoothWindow, 'omitnan');
    else
        T.TransflectanceSmooth = T.Transflectance;
    end

    % Add metadata
    T.station = repmat(stationNames(s), height(T), 1);
    T.regime = repmat(s, height(T), 1);
    T.regimeName = repmat(regimeNames(s), height(T), 1);

    Tall = [Tall; T]; %#ok<AGROW>

end

%% PLOT: THREE PANELS, CLEAN VERSION
figure
set(gcf, 'Units','inches', 'Position',[2 2 7.5 6.2])
tl = tiledlayout(3,1, ...
'TileSpacing','compact', ...
'Padding','compact');
ax = gobjects(3,1);
hROV_all = gobjects(3,1);
hStation_all = gobjects(3,1);
for reg = 1:3
    ax(reg) = nexttile;
    hold on; box on;
    idxS = Tall.regime == reg;
    idxR = Trov.regime == reg;
% Radiation-station BB2 daily transflectance
% De-emphasized: thinner line, no markers
    hStation = plot(Tall.Date(idxS), Tall.TransflectanceSmooth(idxS), '-', ...
'Color', c_reg{reg}, ...
'LineWidth', 0.9, ...
'DisplayName','Radiation station');
% ROV-derived transflectance
% Markers only, no connecting line, filled for visibility
    hROV = plot(Trov.Date(idxR), Trov.Transflectance(idxR), 'd', ...
'Color', c_reg{reg}, ...
'MarkerFaceColor', c_reg{reg}, ...
'MarkerEdgeColor', 'k', ...
'MarkerSize', 9, ...
'LineWidth', 1, ...
'DisplayName','ROV mean');

% Visit labels next to ROV markers
for k = find(idxR)'
    text(Trov.Date(k) + days(1.0), Trov.Transflectance(k), Trov.Visit(k), ...
        'Color', c_reg{reg}, ...
        'FontSize', 8, ...
        'FontWeight','normal', ...
        'VerticalAlignment','middle', ...
        'HorizontalAlignment','left', ...
        'HandleVisibility','off');
end

    hROV_all(reg) = hROV;
    hStation_all(reg) = hStation;
    ylabel('Transflectance (sr^{-1})')
% Cleaner title: only regime number
    title(sprintf('Regime %d', reg), ...
'FontWeight','normal')
    ylim([0 0.15])
    xlim([xStart xEnd])
end
% SHARED FORMATTING
linkaxes(ax, 'x')
for reg = 1:3
    set(ax(reg), 'FontSize', 10)
    ax(reg).XTick = datetime(2025,7,11):caldays(7):datetime(2025,8,29);
    ax(reg).XTickLabelRotation = 0;
end
ax(1).XTickLabel = [];
ax(2).XTickLabel = [];
xlabel(ax(3), 'Date')
% Panel labels
text(ax(1), -0.08, 1.04, '(a)', ...
'Units','normalized', ...
'FontSize',10)
text(ax(2), -0.08, 1.04, '(b)', ...
'Units','normalized', ...
'FontSize',10)
text(ax(3), -0.08, 1.04, '(c)', ...
'Units','normalized', ...
'FontSize',10)
% Compact legend inside panel (a), reclaiming vertical space
lgd = legend(ax(1), [hROV_all(1) hStation_all(1)], {'ROV mean','Radiation station'}, ...
'Location','northeast', ...
'Box','off', ...
'FontSize',9);
exportgraphics(gcf, outputFile, 'Resolution', exportDPI)

%% LOCAL FUNCTIONS

function [t, x] = signalFromCleaned(t_raw, rawSignal, cleanSignal)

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