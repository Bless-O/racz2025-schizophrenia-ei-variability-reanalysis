%% Re-run Racz et al. (2025) preprocessing from raw Curry files
WINDOW = 'first120';    
raw_dir = 'C:\Users\250143997\Downloads\sch_resting_64ch_ec\sch_resting_64ch_ec';
repo    = fileparts(mfilename('fullpath'));
out_dir = fullfile(repo, ['data_rerun_' WINDOW '_mat']);
if ~exist(out_dir, 'dir'), mkdir(out_dir), end
S = load(fullfile(repo, 'miscellaneous', 'fnames_times_ec.mat'));
eeglab nogui
elp = fullfile(fileparts(which('eeglab')), 'plugins', 'dipfit', 'standard_BESA', 'standard-10-5-cap385.elp');
chans = {'FP1' 'FPZ' 'FP2' 'AF3' 'AF4' 'F7' 'F5' 'F3' 'FZ' 'F4' 'F6' 'F8' 'FT7' 'FC5' 'FC3' 'FC1' 'FC2' 'FC4' 'FC6' 'FT8' ...
         'T7' 'C5' 'C3' 'C1' 'CZ' 'C2' 'C4' 'C6' 'T8' 'CP5' 'CP3' 'CP1' 'CPZ' 'CP2' 'CP4' 'CP6' 'P7' 'P5' 'P3' 'P1' 'PZ' ...
         'P2' 'P4' 'P6' 'P8' 'PO7' 'PO5' 'PO3' 'POZ' 'PO4' 'PO6' 'PO8' 'O1' 'OZ' 'O2'};

for subj = 1:numel(S.fnames_ec)
    id  = erase(S.fnames_ec(subj).name, '_30s.edf');           % e.g. 'sch_002_ec'
    out = fullfile(out_dir, [id '_' WINDOW '.mat']);
    if isfile(out), continue, end
    tic
    EEG = loadcurry(fullfile(raw_dir, [id '.dat']));
    EEG = pop_chanedit(EEG, 'lookup', elp);
    EEG = pop_select(EEG, 'channel', chans);

   switch WINDOW
        case 'paper30',  win = [S.fnames_ec(subj).start, S.fnames_ec(subj).stop - 1/1000];
        case 'first120', win = [0, min(120, EEG.xmax) - 1/1000];
                         if strcmp(id, 'sch_123_ec'), win = [10.9, EEG.xmax]; end
    end
    EEG = pop_select(EEG, 'time', win);

    EEG = pop_eegfiltnew(EEG, 'locutoff', 0.5);
    EEG = pop_resample(EEG, 256);
    EEG = pop_eegfiltnew(EEG, 'locutoff', 49.5, 'hicutoff', 50.5, 'revfilt', 1);
    EEG = pop_eegfiltnew(EEG, 'locutoff', 99.5, 'hicutoff', 100.5, 'revfilt', 1);
    EEG = pop_eegfiltnew(EEG, 'hicutoff', 100);

    rng(subj, 'twister');                                       
    EEG = pop_runica(EEG, 'icatype', 'runica', 'extended', 1, 'interrupt', 'off', 'rndreset', 'no');
        artcomps = MARA(EEG);                              % same classifier processMARA calls
    if ~isempty(artcomps)
        EEG = pop_subcomp(EEG, artcomps, 0);           % explicit list, no plot, no prompt
    end
    n_ics_kept = size(EEG.icaweights, 1);

    EEG = pop_reref(EEG, []);

    data_ec = [double(EEG.data); zeros(1, EEG.pnts)];           
    hdr.label = [{EEG.chanlocs.labels}, {'dummy'}];
    save(out, 'data_ec', 'hdr', 'n_ics_kept', 'win');
    fprintf('%s | %s | ICs kept %d | %.1f s\n', id, WINDOW, n_ics_kept, toc);
end