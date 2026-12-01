%% script_05_emg_control.m
% Does reduced DA sigma(beta_hi) in SZ survive control for muscle activity?
% Covariates per participant over the first120 window, using the same
% 8 s / 2 s windows as IRASA:
%   EMG channel (raw Curry, 1000 Hz): log10 20-45 Hz power, mean and SD
%   Scalp DA network (cleaned data, 256 Hz): log10 20-45 Hz power, mean and SD

repo = fileparts(mfilename('fullpath')); cd(repo)
addpath(genpath(fullfile(repo, 'functions'))); addpath(fullfile(repo, 'miscellaneous'))
raw_dir = 'C:\Users\250143997\Downloads\sch_resting_64ch_ec\sch_resting_64ch_ec';
PRE = 'data_rerun_first120_mat';
RES = 'results_IRASA_rerun_first120';
W = 8; wstep = 2; band = [20 45];

load('ws_55ch_montage.mat'); Mr = func_map_to_RSN(M);
da = find(strcmp(Mr.labels, 'DA'));
f  = dir(fullfile(RES, '*_IRASA_res.mat')); ns = numel(f);
id = erase({f.name}', '_IRASA_res.mat');
isSZ = cellfun(@(s) str2double(s(5:7)) < 100, id);

eeglab nogui
[sigma, emg_rms, emg_m, emg_sd, scalp_m, scalp_sd] = deal(nan(ns, 1));

for s = 1:ns
    tic
    % sigma(beta_hi), DA, full window
    R  = load(fullfile(RES, f(s).name), 'results_seg_ec');
    nw = numel(R.results_seg_ec);
    v  = zeros(nw, 55);
    for t = 1:nw, v(t, :) = R.results_seg_ec(t).plaw.Beta_hi; end
    v_rsn = func_aggregate_RSNs_batch(v, Mr);
    sigma(s) = std(v_rsn(:, da));

    % scalp 20-45 Hz power, DA network, per window
    P  = load(fullfile(PRE, [id{s} '_first120.mat']), 'data_ec', 'win');
    X  = P.data_ec(1:55, :)'; fs = 256;
    bp = zeros(nw, 55);
    for t = 1:nw
        idx = (t-1)*wstep*fs + (1:W*fs);
        [pxx, fr] = pwelch(X(idx, :), hamming(2*fs), fs, 2*fs, fs);
        bp(t, :) = mean(pxx(fr >= band(1) & fr <= band(2), :), 1);
    end
    b_rsn = func_aggregate_RSNs_batch(log10(bp), Mr);
    scalp_m(s) = mean(b_rsn(:, da)); scalp_sd(s) = std(b_rsn(:, da));

    % EMG channel 20-45 Hz power, same windows, raw 1000 Hz
    EEG = loadcurry(fullfile(raw_dir, [id{s} '.dat']));
    fsr = EEG.srate;
    e   = double(EEG.data(strcmpi({EEG.chanlocs.labels}, 'EMG'), :));
    i0  = round(P.win(1)*fsr) + 1;
    e   = e(i0 : i0 + round((P.win(2) - P.win(1))*fsr)); e = e(:);
    emg_rms(s) = rms(detrend(e));
    ebp = zeros(nw, 1);
    for t = 1:nw
        idx = (t-1)*wstep*fsr + (1:W*fsr);
        [pxx, fr] = pwelch(detrend(e(idx)), hamming(2*fsr), fsr, 2*fsr, fsr);
        ebp(t) = mean(pxx(fr >= band(1) & fr <= band(2)));
    end
    emg_m(s) = mean(log10(ebp)); emg_sd(s) = std(log10(ebp));

    fprintf('%s | nw %d | %.1f s\n', id{s}, nw, toc)
end

T = table(id, categorical(isSZ, [false true], {'HC', 'SZ'}), sigma, emg_rms, emg_m, emg_sd, scalp_m, scalp_sd, ...
    'VariableNames', {'id', 'group', 'sigma', 'emg_rms', 'emg_m', 'emg_sd', 'scalp_m', 'scalp_sd'});
writetable(T, fullfile(repo, 'emg_control_first120.csv'))

%% 1. Is the EMG channel live?
fprintf('\nEMG RMS: median %.2f, range %.2f-%.2f\n', median(emg_rms), min(emg_rms), max(emg_rms))

%% 2. Do covariates differ by group, and do they track sigma?
fprintf('\n%-9s %9s %9s %10s %12s\n', 'covariate', 'HC med', 'SZ med', 'group p', 'rho(sigma)')
vars = {'emg_m', 'emg_sd', 'scalp_m', 'scalp_sd'};
for k = 1:numel(vars)
    x = T.(vars{k});
    [rho, prho] = corr(x, sigma, 'type', 'Spearman');
    fprintf('%-9s %9.3f %9.3f %10.3f %6.2f (p=%.3f)\n', vars{k}, median(x(~isSZ)), median(x(isSZ)), ...
        ranksum(x(~isSZ), x(isSZ)), rho, prho)
end

%% 3. Group effect on sigma, with and without covariates
fprintf('\n')
mods = {'sigma ~ group', ...
        'sigma ~ group + emg_m + emg_sd', ...
        'sigma ~ group + scalp_m + scalp_sd', ...
        'sigma ~ group + emg_m + emg_sd + scalp_m + scalp_sd'};
for k = 1:numel(mods)
    m = fitlm(T, mods{k});
    c = m.Coefficients('group_SZ', :);
    fprintf('%-52s SZ-HC = %+.4f (SE %.4f) p = %.4f | R2adj = %.2f\n', ...
        mods{k}, c.Estimate, c.SE, c.pValue, m.Rsquared.Adjusted)
end