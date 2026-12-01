%% script_07_medication.m
% Within-patient medication checks for DA sigma(beta_hi), first120.
% Uses osc_vs_aperiodic_first120.csv (script_06) and the Zenodo clinical table.

repo = fileparts(mfilename('fullpath')); cd(repo)
xl = 'C:\Users\250143997\SidePro\schizophrenia_EI_variability-main\schizophrenia_EI_dynamics_table.xlsx';   % adjust if needed

% medication sheet, read as text (some cells hold dosing schedules like '0,5-0-0,5')
opts = detectImportOptions(xl, 'Sheet', 'pharmacotheraphy', 'VariableNamingRule', 'preserve');
opts = setvartype(opts, opts.VariableNames, 'char');
Ph = readtable(xl, opts);
present = @(c) ~cellfun(@(x) isempty(strtrim(x)), Ph.(c));
cloz  = present('Leponex');
benzo = present('Clonazepam') | present('Alprazolam');
cpz   = str2double(strrep(Ph.('CPZ equivalent dose'), ',', '.'));

% sigma and muscle proxy
D = readtable('osc_vs_aperiodic_first120.csv');
D.code  = extractBefore(D.id, '_ec');
D.group = categorical(D.group);
[tf, loc] = ismember(D.code, Ph.code);
sz = D.group == 'SZ';
assert(all(tf(sz)), 'some patients missing from the medication sheet')
D.cloz = false(height(D), 1); D.benzo = D.cloz; D.cpz = nan(height(D), 1);
D.cloz(tf) = cloz(loc(tf)); D.benzo(tf) = benzo(loc(tf)); D.cpz(tf) = cpz(loc(tf));

% sigma adjusted for the 55-95 Hz muscle proxy (fitted across all 61)
m0 = fitlm(D, 'sigma ~ hf_m + hf_sd');
D.sig_adj = m0.Residuals.Raw;

fprintf('\nPatients: n = %d | clozapine %d | benzodiazepine %d | either %d | CPZ median %.0f (n = %d)\n', ...
    sum(sz), sum(D.cloz(sz)), sum(D.benzo(sz)), sum(D.cloz(sz) | D.benzo(sz)), ...
    median(D.cpz(sz), 'omitnan'), sum(~isnan(D.cpz(sz))))

%% 1. dose-response within patients
fprintf('\nDose (within patients):\n')
for v = {'sigma', 'sig_adj'}
    [r, p] = corr(D.cpz(sz), D.(v{1})(sz), 'type', 'Spearman', 'rows', 'complete');
    fprintf('  %-8s vs CPZ: rho = %+.2f, p = %.3f\n', v{1}, r, p)
end

%% 2. drug class within patients (muscle-adjusted sigma)
fprintf('\nDrug class (within patients, sig_adj):\n')
for c = {'cloz', 'benzo'}
    on = sz & D.(c{1}); off = sz & ~D.(c{1});
    fprintf('  %-6s on n=%2d median %+.4f | off n=%2d median %+.4f | ranksum p = %.3f\n', c{1}, ...
        sum(on), median(D.sig_adj(on)), sum(off), median(D.sig_adj(off)), ranksum(D.sig_adj(on), D.sig_adj(off)))
end

%% 3. group effect after removing medicated subgroups
fprintf('\nGroup effect (sigma ~ group + hf_m + hf_sd):\n')
subs = {true(height(D), 1), ~(sz & D.cloz), ~(sz & D.benzo), ~(sz & (D.cloz | D.benzo))};
lab  = {'all patients', 'excluding clozapine', 'excluding benzodiazepine', 'excluding either'};
for k = 1:numel(subs)
    m = fitlm(D(subs{k}, :), 'sigma ~ group + hf_m + hf_sd');
    c = m.Coefficients('group_SZ', :);
    fprintf('  %-26s n_SZ = %2d | SZ-HC = %+.4f (SE %.4f) p = %.4f\n', lab{k}, sum(sz & subs{k}), ...
        c.Estimate, c.SE, c.pValue)
end