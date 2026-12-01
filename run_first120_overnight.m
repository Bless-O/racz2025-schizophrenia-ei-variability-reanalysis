%% Overnight runner: first120 preprocessing -> IRASA -> statistics
run_repo = fileparts(mfilename('fullpath'));
cd(run_repo)
run_log = fullfile(run_repo, ['log_first120_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm')) '.txt']);
diary(run_log)

run_steps = {'script_00b_rerun_preproc', 'script_01b_rerun_IRASA', 'script_02b_rerun_stats'};
for run_k = 1:numel(run_steps)
    fprintf('\n===== %s | start %s =====\n', run_steps{run_k}, char(datetime('now')));
    try
                eval(run_steps{run_k})
    catch run_err
        fprintf(2, '\n!!!!! %s failed: %s\n', run_steps{run_k}, run_err.message);
        if run_k < 3, diary off, return, end    % stop: later steps need this output
    end
    fprintf('===== %s | done %s =====\n', run_steps{run_k}, char(datetime('now')));
end

% headline result, printed into the log
disp(struct_stat_rsn_beta.Beta_hi.var(:, {'rsn', 'E_hc', 'E_sz', 'p', 'ttype', 'tstat', 'p_FDR'}))
diary off