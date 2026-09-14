clear; close all; clc

stationFiles = [
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R29_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R30_merged.mat"
    "C:\Users\evsalg001\Documents\MATLAB\Zimmer\data\radiation stations\2025R31_merged.mat"
];

stationNames = ["2025R29", "2025R30", "2025R31"];

c_reg{1} = [1, 61, 115] / 255;
c_reg{2} = [58, 174, 140] / 255;
c_reg{3} = [245, 174, 16] / 255;

figure
set(gcf,'Units','inches','Position',[2 2 10 9]);

for s = 1:numel(stationFiles)

    S = load(stationFiles(s));

    t_raw = datetime(S.gps.time(:), 'ConvertFrom','datenum');

    % Cleaned BB2 signals matched back to BB1 timestamps
    [tIn, incoming] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.incom_bb_1, ...
        S.data_f.incom_bb_2);

    [tRe, reflected] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.refl_bb_1, ...
        S.data_f.refl_bb_2);

    [tTr, transmitted] = signalFromCleaned( ...
        t_raw, ...
        S.data_f.irrad_bb_1, ...
        S.data_f.irrad_bb_2);

    % Put all signals into tables
    Tin = table(tIn, incoming, ...
        'VariableNames', {'time','Incoming'});

    Tre = table(tRe, reflected, ...
        'VariableNames', {'time','Reflected'});

    Ttr = table(tTr, transmitted, ...
        'VariableNames', {'time','Transmitted'});

    % Join only timestamps where all three signals exist
    Tinst = innerjoin(Tin, Tre, 'Keys','time');
    Tinst = innerjoin(Tinst, Ttr, 'Keys','time');

    % Basic QC
    Tinst.Incoming(Tinst.Incoming < 0) = NaN;
    Tinst.Reflected(Tinst.Reflected < 0) = NaN;
    Tinst.Transmitted(Tinst.Transmitted < 0) = NaN;

    % Instantaneous flux budget
    Tinst.Absorbed = Tinst.Incoming - Tinst.Reflected - Tinst.Transmitted;

    % Optional: remove physically impossible absorbed values
    % This can happen during bad sensor periods or imperfect matching.
    Tinst.Absorbed(Tinst.Absorbed < 0) = NaN;

    % Instantaneous ratios
    Tinst.Albedo = Tinst.Reflected ./ Tinst.Incoming;
    Tinst.Transmittance = Tinst.Transmitted ./ Tinst.Incoming;
    Tinst.Absorptance = Tinst.Absorbed ./ Tinst.Incoming;

    % Remove unstable low-light ratios
    minIncoming = 20;  % W m^-2
    lowLight = Tinst.Incoming < minIncoming;

    Tinst.Albedo(lowLight) = NaN;
    Tinst.Transmittance(lowLight) = NaN;
    Tinst.Absorptance(lowLight) = NaN;

    % Daily means from matched instantaneous values
    Tinst.Date = dateshift(Tinst.time, 'start','day');

    G = groupsummary(Tinst, 'Date', 'mean', ...
        {'Incoming','Reflected','Transmitted','Absorbed', ...
         'Albedo','Transmittance','Absorptance'});

    T = table();
    T.Date = G.Date;
    T.N = G.GroupCount;
    T.Incoming = G.mean_Incoming;
    T.Reflected = G.mean_Reflected;
    T.Transmitted = G.mean_Transmitted;
    T.Absorbed = G.mean_Absorbed;
    T.Albedo = G.mean_Albedo;
    T.Transmittance = G.mean_Transmittance;
    T.Absorptance = G.mean_Absorptance;

    % Optional minimum number of samples per day
    minSamplesPerDay = 10;
    badDay = T.N < minSamplesPerDay;

    T.Incoming(badDay) = NaN;
    T.Reflected(badDay) = NaN;
    T.Transmitted(badDay) = NaN;
    T.Absorbed(badDay) = NaN;
    T.Albedo(badDay) = NaN;
    T.Transmittance(badDay) = NaN;
    T.Absorptance(badDay) = NaN;

    % Mean daily fluxes
    mean_in = mean(T.Incoming, 'omitnan');
    mean_re = mean(T.Reflected, 'omitnan');
    mean_tr = mean(T.Transmitted, 'omitnan');
    mean_abs = mean(T.Absorbed, 'omitnan');

    subplot(3,1,s)
    hold on; box on; grid on

    plot(T.Date, T.Incoming, ':', ...
        'Color', [0.4 0.4 0.4], ...
        'LineWidth', 1.2, ...
        'DisplayName','Incoming');

    plot(T.Date, T.Reflected, '--', ...
        'Color', c_reg{s}, ...
        'LineWidth', 1.5, ...
        'DisplayName','Reflected');

    plot(T.Date, T.Transmitted, '-.', ...
        'Color', c_reg{s}, ...
        'LineWidth', 1.5, ...
        'DisplayName','Transmitted');

    plot(T.Date, T.Absorbed, '-', ...
        'Color', c_reg{s}, ...
        'LineWidth', 2.5, ...
        'DisplayName','Absorbed');

    txt = sprintf(['Mean fluxes (W m^{-2})\n' ...
                   'Incoming: %.1f\n' ...
                   'Reflected: %.1f\n' ...
                   'Transmitted: %.1f\n' ...
                   'Absorbed: %.1f'], ...
                   mean_in, mean_re, mean_tr, mean_abs);

    text(0.02, 0.94, txt, ...
        'Units','normalized', ...
        'VerticalAlignment','top', ...
        'FontSize',9, ...
        'BackgroundColor','w', ...
        'Margin',5);

    ylim([0 250])
    ylabel('SW flux (W m^{-2})')
    title(stationNames(s), 'FontWeight','normal')
    legend('Location','best', 'Box','off')
end

xlabel('Date')
sgtitle('Daily shortwave radiation budget at radiation stations', ...
    'FontWeight','normal')

%% Helpers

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