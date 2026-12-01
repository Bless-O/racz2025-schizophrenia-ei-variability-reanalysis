%% script_04_segment_blocks.m
% Segment-choice sensitivity for sigma(beta) (Racz et al. 2025 re-analysis).
% Uses the first120 IRASA results (8 s windows, 2 s step). Splits each
% recording into four non-overlapping 30 s blocks (12 windows each, as in
% the paper) and runs the authors' RSN-level group test on each block and
% on the full 120 s. Adds Cohen's d and standard Benjamini-Hochberg q.
% Participants without all 12 windows of a block are excluded from that
% block only (sch_009, sch_044, sch_123 in block 4).
% Ends with a mixed model (sigma ~ group*block + (1|participant)) for DA
% across the four blocks, and the pooled group effect without the interaction.
% Reference (paper, 30 s): DA var_Beta_hi t = 2.735, p = 0.0082, FDR p = 0.049.

repo = fileparts(mfilename('fullpath'));
cd(repo)
addpath(genpath(fullfile(repo, 'functions')))
addpath(fullfile(repo, 'miscellaneous'))

RES = 'results_IRASA_rerun_first120';
iv  = 'Beta_hi';                     % 'Beta_lo' | 'Beta_hi' | 'Beta_bb'

f = dir(fullfile(RES, '*_IRASA_res.mat'));
load('ws_55ch_montage.mat')          
Mr = func_map_to_RSN(M);
rsnlab = Mr.labels; nrsn = numel(rsnlab);

blocks = {1:12, 16:27, 31:42, 46:57, []};          
blab   = {'0-30 s', '30-60 s', '60-90 s', '90-120 s', 'full 120 s'};
nb = numel(blocks);

ns   = numel(f);
isSZ = cellfun(@(s) str2double(s(5:7)) < 100, {f.name})';
sig  = nan(ns, nrsn, nb);

%% sigma(beta) per participant, network and block
for s = 1:ns
    R  = load(fullfile(f(s).folder, f(s).name), 'results_seg_ec');
    nw = numel(R.results_seg_ec);
    v  = zeros(nw, 55);
    for t = 1:nw
        v(t, :) = R.results_seg_ec(t).plaw.(iv);
    end
    v_rsn = func_aggregate_RSNs_batch(v, Mr);
    for b = 1:nb
        idx = blocks{b};
        if isempty(idx), idx = 1:nw; end
        if max(idx) <= nw
            sig(s, :, b) = std(v_rsn(idx, :), [], 1);
        end
    end
end

%% group comparison per block (authors' test) + d + BH
out = table();
for b = 1:nb
    ok = all(~isnan(sig(:, :, b)), 2);
    hc = sig(ok & ~isSZ, :, b);
    sz = sig(ok &  isSZ, :, b);

    T = func_pairwise_RSN_stat(hc, sz, rsnlab, ['var_' iv]);
    [~, ii] = ismember(rsnlab, T.rsn);              % align to rsnlab order
    T = T(ii, :);

    n1 = size(hc, 1); n2 = size(sz, 1);
    d  = (mean(hc) - mean(sz)) ./ sqrt(((n1-1)*var(hc) + (n2-1)*var(sz)) / (n1+n2-2));

    p = T.p(:); m = numel(p);
    [ps, o] = sort(p);
    qs = min(1, cummin(ps .* m ./ (1:m)', 'reverse'));
    q = zeros(m, 1); q(o) = qs;

    out = [out; table(repmat(blab(b), nrsn, 1), rsnlab(:), repmat(n1, nrsn, 1), repmat(n2, nrsn, 1), ...
        mean(hc)', mean(sz)', T.ttype, T.tstat, p, q, d', ...
        'VariableNames', {'block', 'rsn', 'n_hc', 'n_sz', 'mean_hc', 'mean_sz', 'test', 'stat', 'p', 'q_BH', 'd'})]; %#ok<AGROW>
end

%% report
fprintf('\n%s, DA network, by block:\n', ['var_' iv])
disp(out(strcmp(out.rsn, 'DA'), :))

fprintf('Networks with SZ < HC, per block:\n')
for b = 1:nb
    r = strcmp(out.block, blab{b});
    fprintf('  %-10s %d/6 | min p = %.3f | min q_BH = %.3f\n', blab{b}, ...
        sum(out.mean_sz(r) < out.mean_hc(r)), min(out.p(r)), min(out.q_BH(r)));
end

writetable(out, fullfile(repo, ['segment_blocks_first120_' iv '.csv']))

%% mixed model: DA sigma across the four 30 s blocks
da = find(strcmp(rsnlab, 'DA'));
[s_i, b_i] = ndgrid(1:ns, 1:4);
L = table(categorical(s_i(:)), categorical(isSZ(s_i(:)), [false true], {'HC', 'SZ'}), ...
          categorical(b_i(:)), reshape(sig(:, da, 1:4), [], 1), ...
          'VariableNames', {'subj', 'group', 'block', 'sigma'});
L = L(~isnan(L.sigma), :);
lme_int = fitlme(L, 'sigma ~ group*block + (1|subj)');
fprintf('\nGroup x block interaction:\n'), disp(anova(lme_int))
lme_add = fitlme(L, 'sigma ~ group + block + (1|subj)');
fprintf('Pooled group effect (no interaction):\n')
disp(lme_add.Coefficients(strcmp(lme_add.Coefficients.Name, 'group_SZ'), :))