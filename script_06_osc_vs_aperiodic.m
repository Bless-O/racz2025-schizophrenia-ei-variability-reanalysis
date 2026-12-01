%% script_06_osc_vs_aperiodic.m
% Is reduced DA sigma(beta_hi) in SZ driven by oscillatory beta variability
% or by the aperiodic (fractal) component? Uses first120 IRASA outputs.
% Per 8 s window and channel:
%   ob : log10(mixd/frac), 20-30 Hz  (oscillatory beta above aperiodic)
%   oh : log10(mixd/frac), 30-45 Hz  (oscillatory, upper band)
%   fr : log10(frac),      20-45 Hz  (aperiodic power level)
%   hf : log10 scalp power, 55-95 Hz (muscle proxy, from cleaned data)
% Summarised in DA as mean and SD over windows.

repo = fileparts(mfilename('fullpath')); cd(repo)
addpath(genpath(fullfile(repo, 'functions'))); addpath(fullfile(repo, 'miscellaneous'))
RES = 'results_IRASA_rerun_first120';
PRE = 'data_rerun_first120_mat';
W = 8; wstep = 2; fs = 256;

load('ws_55ch_montage.mat'); Mr = func_map_to_RSN(M);
da  = find(strcmp(Mr.labels, 'DA'));
agg = @(X) func_aggregate_RSNs_batch(X, Mr);

f  = dir(fullfile(RES, '*_IRASA_res.mat')); ns = numel(f);
id = erase({f.name}', '_IRASA_res.mat');
isSZ = cellfun(@(s) str2double(s(5:7)) < 100, id);

[sigma, ob_m, ob_sd, oh_m, oh_sd, fr_m, fr_sd, hf_m, hf_sd] = deal(nan(ns, 1));

for s = 1:ns
    R  = load(fullfile(RES, f(s).name), 'results_seg_ec');
    nw = numel(R.results_seg_ec);
    [vb, ob, oh, fr] = deal(zeros(nw, 55));
    for t = 1:nw
        r  = R.results_seg_ec(t);
        fq = r.spec.freq(:);
        mx = r.spec.mixd; fc = r.spec.frac;
        if s == 1 && t == 1
            assert(size(mx, 1) == numel(fq) && size(mx, 2) == 55, 'unexpected spec layout')
            fprintf('IRASA spectrum: %d freqs, %.2f-%.2f Hz\n', numel(fq), fq(1), fq(end))
        end
        b1 = fq >= 20 & fq <= 30; b2 = fq > 30 & fq <= 45; b3 = fq >= 20 & fq <= 45;
        vb(t, :) = r.plaw.Beta_hi;
        ob(t, :) = log10(mean(mx(b1, :), 1) ./ mean(fc(b1, :), 1));
        oh(t, :) = log10(mean(mx(b2, :), 1) ./ mean(fc(b2, :), 1));
        fr(t, :) = log10(mean(fc(b3, :), 1));
    end
    a = agg(vb); sigma(s) = std(a(:, da));
    a = agg(ob); ob_m(s) = mean(a(:, da)); ob_sd(s) = std(a(:, da));
    a = agg(oh); oh_m(s) = mean(a(:, da)); oh_sd(s) = std(a(:, da));
    a = agg(fr); fr_m(s) = mean(a(:, da)); fr_sd(s) = std(a(:, da));

    % 55-95 Hz scalp power variability (muscle proxy), same windows
    P = load(fullfile(PRE, [id{s} '_first120.mat']), 'data_ec');
    X = P.data_ec(1:55, :)';
    bp = zeros(nw, 55);
    for t = 1:nw
        idx = (t-1)*wstep*fs + (1:W*fs);
        [pxx, fq2] = pwelch(X(idx, :), hamming(2*fs), fs, 2*fs, fs);
        bp(t, :) = mean(pxx(fq2 >= 55 & fq2 <= 95, :), 1);
    end
    a = agg(log10(bp)); hf_m(s) = mean(a(:, da)); hf_sd(s) = std(a(:, da));
end

T = table(id, categorical(isSZ, [false true], {'HC', 'SZ'}), sigma, ob_m, ob_sd, oh_m, oh_sd, fr_m, fr_sd, hf_m, hf_sd, ...
    'VariableNames', {'id', 'group', 'sigma', 'ob_m', 'ob_sd', 'oh_m', 'oh_sd', 'fr_m', 'fr_sd', 'hf_m', 'hf_sd'});
writetable(T, fullfile(repo, 'osc_vs_aperiodic_first120.csv'))

%% covariates: group difference and association with sigma
fprintf('\n%-6s %8s %8s %9s %14s\n', 'var', 'HC med', 'SZ med', 'group p', 'rho(sigma)')
vars = {'ob_m', 'ob_sd', 'oh_m', 'oh_sd', 'fr_m', 'fr_sd', 'hf_sd'};
for k = 1:numel(vars)
    x = T.(vars{k});
    [rho, prho] = corr(x, sigma, 'type', 'Spearman');
    fprintf('%-6s %8.3f %8.3f %9.3f %6.2f (p=%.3f)\n', vars{k}, median(x(~isSZ)), median(x(isSZ)), ...
        ranksum(x(~isSZ), x(isSZ)), rho, prho)
end

%% group effect, muscle-adjusted baseline, then each component added
fprintf('\n')
mods = {'sigma ~ group + hf_m + hf_sd', ...
        'sigma ~ group + hf_m + hf_sd + ob_m + ob_sd', ...
        'sigma ~ group + hf_m + hf_sd + oh_m + oh_sd', ...
        'sigma ~ group + hf_m + hf_sd + fr_m + fr_sd'};
for k = 1:numel(mods)
    m = fitlm(T, mods{k});
    c = m.Coefficients('group_SZ', :);
    fprintf('%-46s SZ-HC = %+.4f (SE %.4f) p = %.4f | R2adj = %.2f\n', ...
        mods{k}, c.Estimate, c.SE, c.pValue, m.Rsquared.Adjusted)
end