%% script_00a_edf_to_mat.m
% Converts the authors' preprocessed EDFs (data_ec_mara_avg_256Hz) to the
% .mat format. sch_002 is shipped as .mat and its header is used as a template, 
% with channel labels taken
% from each EDF.

repo = fileparts(mfilename('fullpath')); cd(repo)
M = load(fullfile('data_ec_mara_avg_256Hz_mat', 'sch_002_ec_30s.mat'));
H = M.hdr;
e = dir('data_ec_mara_avg_256Hz/*.edf');
for k = 1:numel(e)
    out = fullfile('data_ec_mara_avg_256Hz_mat', strrep(e(k).name, '.edf', '.mat'));
    if isfile(out), continue, end
    f    = fullfile(e(k).folder, e(k).name);
    info = edfinfo(f);
    tt   = edfread(f, 'DataRecordOutputType', 'vector');
    data_ec = cell2mat(cellfun(@(v) vertcat(tt.(v){:})', tt.Properties.VariableNames', 'UniformOutput', false));
    hdr = H; hdr.label = cellstr(info.SignalLabels)';
    save(out, 'data_ec', 'hdr');
end
fprintf('%d .mat files in data_ec_mara_avg_256Hz_mat\n', numel(dir('data_ec_mara_avg_256Hz_mat/*.mat')))