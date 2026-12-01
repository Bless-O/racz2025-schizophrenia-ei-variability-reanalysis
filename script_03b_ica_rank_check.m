%% script_03b_ica_rank_check.m
% Recovers the number of ICA components kept in original publication
%  per participant from the rank of their preprocessed data 
% (largest gap in the singular
% values), and compares it with the paper30 re-run. The method is
% validated against the re-run's known counts (n_ics_kept).

repo = fileparts(mfilename('fullpath')); cd(repo)
d_o = dir('data_ec_mara_avg_256Hz_mat/*.mat');
d_r = dir('data_rerun_paper30_mat/*.mat');
assert(numel(d_o) == 61 && numel(d_r) == 61, 'expected 61 files in each folder')

[n_o, n_r, k, gap_o] = deal(zeros(61, 1));
for i = 1:61
    o = load(fullfile(d_o(i).folder, d_o(i).name), 'data_ec');
    r = load(fullfile(d_r(i).folder, d_r(i).name), 'data_ec', 'n_ics_kept');
    s = svd(o.data_ec(1:55, :)); [gap_o(i), n_o(i)] = max(s(1:end-1) ./ s(2:end));
    s = svd(r.data_ec(1:55, :)); [~,        n_r(i)] = max(s(1:end-1) ./ s(2:end));
    k(i) = r.n_ics_kept;
end
assert(isequal(n_r, k), 'rank estimate does not match n_ics_kept in the re-run')

T = table(erase({d_r.name}', '_ec_paper30.mat'), n_o, k, gap_o, ...
          'VariableNames', {'id', 'kept_orig', 'kept_rerun', 'gap_orig'});
fprintf('Removed: original %.1f%% | rerun %.1f%% | rho = %.2f | rerun kept more in %d/61\n', ...
        100*mean(55 - n_o)/55, 100*mean(55 - k)/55, corr(n_o, k, 'type', 'Spearman'), sum(k > n_o))
writetable(T, fullfile(repo, 'ica_kept_original_vs_rerun_paper30.csv'))