%% plot_albedo_transmittance_BB2_three_panels.m
%
% Simple comparison of station-derived albedo and transmittance.
%
% Processing:
%   1. Match cleaned BB2 incoming, reflected, and transmitted signals
%      back to BB1 timestamps.
%   2. Join all three variables at common timestamps.
%   3. Calculate instantaneous ratios:
%        albedo        = reflected / incoming
%        transmittance = transmitted / incoming
%   4. Average instantaneous ratios by day.
%   5. Compare daily values between regimes.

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
minSamplesPerDay = 10;     % minimum matched samples per day
smoothWindow = 1;          % 1 = no smoothing; use 3 for visual smoothing

% Plot range
xStart = datetime(2025,7,9);
xEnd   = datetime(2025,8,31);

% Export
outputFigure = 'albedo_transmittance_BB2_three_panels.png';
outputStats  = 'albedo_transmittance_statistics.csv';
exportDPI = 300;

% READ BB2 STATION DATA AND CALCULATE DAILY ALBEDO AND TRANSMITTANCE

Tall = table();

for s = 1:numel(stationFiles)

    S = load(stationFiles(s));

    t_raw = datetime(S.gps.time(:), 'ConvertFrom','datenum');

    % Incoming BB2
    [tIn, incoming] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.incom_bb_1, ...
        S.data_f.incom_bb_2);

    % Reflected BB2
    [tRe, reflected] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.refl_bb_1, ...
        S.data_f.refl_bb_2);

    % Transmitted BB2
    [tTr, transmitted] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.irrad_bb_1, ...
        S.data_f.irrad_bb_2);

    % Put signals into tables
    Tin = table(tIn, incoming, ...
        'VariableNames', {'time','Incoming'});

    Tre = table(tRe, reflected, ...
        'VariableNames', {'time','Reflected'});

    Ttr = table(tTr, transmitted, ...
        'VariableNames', {'time','Transmitted'});

    % Keep only common timestamps
    Tinst = innerjoin(Tin, Tre, 'Keys','time');
    Tinst = innerjoin(Tinst, Ttr, 'Keys','time');

    % Basic QC
    Tinst.Incoming(Tinst.Incoming < 0) = NaN;
    Tinst.Reflected(Tinst.Reflected < 0) = NaN;
    Tinst.Transmitted(Tinst.Transmitted < 0) = NaN;

    % Instantaneous ratios
    Tinst.Albedo = Tinst.Reflected ./ Tinst.Incoming;
    Tinst.Transmittance = Tinst.Transmitted ./ Tinst.Incoming;

    % Ratio QC
    lowLight = Tinst.Incoming < minIncoming;

    Tinst.Albedo(lowLight) = NaN;
    Tinst.Transmittance(lowLight) = NaN;

    Tinst.Albedo(Tinst.Albedo < 0 | Tinst.Albedo > 1.2) = NaN;
    Tinst.Transmittance(Tinst.Transmittance < 0 | Tinst.Transmittance > 0.6) = NaN;

    % Daily means of instantaneous ratios
    Tinst.Date = dateshift(Tinst.time, 'start','day');

    G = groupsummary(Tinst, 'Date', 'mean', ...
        {'Incoming','Reflected','Transmitted','Albedo','Transmittance'});

    T = table();
    T.Date = G.Date;
    T.N = G.GroupCount;
    T.Incoming = G.mean_Incoming;
    T.Reflected = G.mean_Reflected;
    T.Transmitted = G.mean_Transmitted;
    T.Albedo = G.mean_Albedo;
    T.Transmittance = G.mean_Transmittance;

    % Minimum samples per day
    badDay = T.N < minSamplesPerDay;

    T.Incoming(badDay) = NaN;
    T.Reflected(badDay) = NaN;
    T.Transmitted(badDay) = NaN;
    T.Albedo(badDay) = NaN;
    T.Transmittance(badDay) = NaN;

    % Optional smoothing for plotting
    if smoothWindow > 1
        T.AlbedoSmooth = movmean(T.Albedo, smoothWindow, 'omitnan');
        T.TransmittanceSmooth = movmean(T.Transmittance, smoothWindow, 'omitnan');
    else
        T.AlbedoSmooth = T.Albedo;
        T.TransmittanceSmooth = T.Transmittance;
    end

    % Metadata
    T.station = repmat(stationNames(s), height(T), 1);
    T.regime = repmat(s, height(T), 1);
    T.regimeName = repmat(regimeNames(s), height(T), 1);

    Tall = [Tall; T]; %#ok<AGROW>

end

% STATISTICS BY REGIME

Stats = table();

for reg = 1:3

    idx = Tall.regime == reg;

    a = Tall.Albedo(idx);
    t = Tall.Transmittance(idx);

    Stats.regime(reg,1) = reg;
    Stats.station(reg,1) = stationNames(reg);

    Stats.N_albedo(reg,1) = sum(isfinite(a));
    Stats.mean_albedo(reg,1) = mean(a, 'omitnan');
    Stats.median_albedo(reg,1) = median(a, 'omitnan');
    Stats.std_albedo(reg,1) = std(a, 'omitnan');
    Stats.min_albedo(reg,1) = min(a, [], 'omitnan');
    Stats.max_albedo(reg,1) = max(a, [], 'omitnan');

    Stats.N_transmittance(reg,1) = sum(isfinite(t));
    Stats.mean_transmittance(reg,1) = mean(t, 'omitnan');
    Stats.median_transmittance(reg,1) = median(t, 'omitnan');
    Stats.std_transmittance(reg,1) = std(t, 'omitnan');
    Stats.min_transmittance(reg,1) = min(t, [], 'omitnan');
    Stats.max_transmittance(reg,1) = max(t, [], 'omitnan');

end

disp(' ')
disp('Daily statistics by regime:')
disp(Stats)

writetable(Stats, outputStats)

% PAIRWISE MEAN DIFFERENCES IN ALBEDO

Pairwise = table();

pairs = [1 2; 1 3; 2 3];

for p = 1:size(pairs,1)

    r1 = pairs(p,1);
    r2 = pairs(p,2);

    a1 = Tall.Albedo(Tall.regime == r1);
    a2 = Tall.Albedo(Tall.regime == r2);

    m1 = mean(a1, 'omitnan');
    m2 = mean(a2, 'omitnan');

    Pairwise.comparison(p,1) = sprintf("R%d - R%d", r1, r2);
    Pairwise.mean_albedo_difference(p,1) = m1 - m2;
    Pairwise.relative_difference_percent(p,1) = 100 * (m1 - m2) / m2;

end

disp(' ')
disp('Pairwise mean albedo differences:')
disp(Pairwise)

%% PLOT: ALBEDO AND TRANSMITTANCE IN SAME FIGURE
close all; clc

figure
set(gcf, 'Units','inches', 'Position',[2 2 7.5 6.2])

tl = tiledlayout(3,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

ax = gobjects(3,1);

for reg = 1:3

    ax(reg) = nexttile;
    hold on; box on

    idx = Tall.regime == reg;

    % Left axis: albedo
    yyaxis left

    hAlb = plot(Tall.Date(idx), Tall.AlbedoSmooth(idx), '-', ...
        'Color', c_reg{reg}, ...
        'LineWidth', 2.0, ...
        'DisplayName','Albedo');

    ylabel('Albedo')
    ylim([0 1])
    ax(reg).YColor = [0 0 0];

    % Right axis: transmittance
    yyaxis right

    hTr = plot(Tall.Date(idx), Tall.TransmittanceSmooth(idx), '--', ...
        'Color', c_reg{reg}, ...
        'LineWidth', 1.7, ...
        'DisplayName','Transmittance');

    ylabel('Transmittance')
    ylim([0 0.25])
    ax(reg).YColor = [0 0 0];

    xlim([xStart xEnd])

    title(sprintf('Regime %d', reg), ...
        'FontWeight','normal')

    % Add mean values as text
    yyaxis left
    txt = sprintf(['Mean daily values\n' ...
                   'Albedo: %.2f\n' ...
                   'Transmittance: %.2f'], ...
                   Stats.mean_albedo(reg), ...
                   Stats.mean_transmittance(reg));

    text(0.80, 0.60, txt, ...
        'Units','normalized', ...
        'VerticalAlignment','top', ...
        'FontSize',8)

    % Only one clean legend per panel
    legend([hAlb hTr], {'Albedo','Transmittance'}, ...
        'Location','eastoutside', ...
        'Box','off', ...
        'FontSize',8)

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

exportgraphics(gcf, outputFigure, 'Resolution', exportDPI)

fprintf('\nSaved figure: %s\n', outputFigure)
fprintf('Saved statistics: %s\n', outputStats)

%% LOCAL FUNCTIONS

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