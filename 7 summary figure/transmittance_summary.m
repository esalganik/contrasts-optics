%% plot_transmittance_BB2_three_panels_instantaneous_ratio.m
%
% Three-panel comparison of:
%   - radiation-station-derived broadband transmittance from cleaned BB2 data
%   - ROV-derived broadband transmittance at visit dates
%
% Main processing:
%   1. Match cleaned BB2 incoming and transmitted values back to BB1 timestamps.
%   2. Join incoming and transmitted data at common timestamps.
%   3. Calculate instantaneous transmittance:
%        tau = transmitted / incoming
%   4. Average instantaneous transmittance by day.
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
minIncoming = 20;        % W m^-2, removes low-light noisy ratios
maxTransmittance = 0.8;  % remove unrealistic values
smoothWindow = 1;        % days; set to 1 for no smoothing

% Plot range
xStart = datetime(2025,7,9);
xEnd   = datetime(2025,8,31);

% Export
outputFile = 'transmittance_3_panels.png';
outputFilePDF = 'transmittance_3_panels.pdf';
exportDPI = 300;

% ROV-DERIVED BROADBAND TRANSMITTANCE VALUES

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

% ROV-derived broadband transmittance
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

% READ BB2 STATION DATA AND CALCULATE DAILY TRANSMITTANCE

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

    % Quality control
    Tinst.Transmittance(Tinst.Incoming < minIncoming) = NaN;
    Tinst.Transmittance(Tinst.Transmittance < 0) = NaN;
    Tinst.Transmittance(Tinst.Transmittance > maxTransmittance) = NaN;

    % Daily mean of instantaneous transmittance
    Tinst.Date = dateshift(Tinst.time, 'start','day');

    G = groupsummary(Tinst, 'Date', 'mean', ...
        {'Incoming','Transmitted','Transmittance'});

    T = table();
    T.Date = G.Date;
    T.Incoming = G.mean_Incoming;
    T.Transmitted = G.mean_Transmitted;
    T.Transmittance = G.mean_Transmittance;

    % Optional smoothing
    if smoothWindow > 1
        T.TransmittanceSmooth = movmean(T.Transmittance, ...
            smoothWindow, 'omitnan');
    else
        T.TransmittanceSmooth = T.Transmittance;
    end

    % Add metadata
    T.station = repmat(stationNames(s), height(T), 1);
    T.regime = repmat(s, height(T), 1);
    T.regimeName = repmat(regimeNames(s), height(T), 1);

    Tall = [Tall; T]; %#ok<AGROW>

end

%% PLOT: THREE PANELS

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
    hold on; box on

    idxS = Tall.regime == reg;
    idxR = Trov.regime == reg;

    % Radiation-station daily transmittance
    hStation = plot(Tall.Date(idxS), 100 * Tall.TransmittanceSmooth(idxS), '-', ...
        'Color', c_reg{reg}, ...
        'LineWidth', 0.9, ...
        'DisplayName','Radiation station');

    % ROV-derived transmittance
    hROV = plot(Trov.Date(idxR), 100 * Trov.Transmittance(idxR), 'd', ...
        'Color', c_reg{reg}, ...
        'MarkerFaceColor', c_reg{reg}, ...
        'MarkerEdgeColor', 'k', ...
        'MarkerSize', 9, ...
        'LineWidth', 1, ...
        'DisplayName','ROV mean');

    % Visit labels next to ROV markers
    for k = find(idxR)'
        text(Trov.Date(k) + days(1.0), 100 * Trov.Transmittance(k), Trov.Visit(k), ...
            'Color', c_reg{reg}, ...
            'FontSize', 8, ...
            'FontWeight','normal', ...
            'VerticalAlignment','middle', ...
            'HorizontalAlignment','left', ...
            'HandleVisibility','off');
    end

    hROV_all(reg) = hROV;
    hStation_all(reg) = hStation;

    title(sprintf('Regime %d', reg), ...
        'FontWeight','normal')

    ylabel('Transmittance (%)')

    ylim([0 25])
    xlim([xStart xEnd])

    set(ax(reg), 'FontSize', 10)

    ax(reg).XTick = datetime(2025,7,11):caldays(7):datetime(2025,8,29);
    ax(reg).XTickLabelRotation = 0;

end

% SHARED FORMATTING

linkaxes(ax, 'x')

ax(1).XTickLabel = [];
ax(2).XTickLabel = [];

xlabel(ax(3), 'Date')

% Panel labels
text(ax(1), -0.07, 1.04, '(a)', ...
    'Units','normalized', ...
    'FontSize',10)

text(ax(2), -0.07, 1.04, '(b)', ...
    'Units','normalized', ...
    'FontSize',10)

text(ax(3), -0.07, 1.04, '(c)', ...
    'Units','normalized', ...
    'FontSize',10)

% Legend
legend(ax(1), [hROV_all(1) hStation_all(1)], ...
    {'ROV mean','Radiation station'}, ...
    'Location','northeast', ...
    'Box','off', ...
    'FontSize',9)

% EXPORT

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