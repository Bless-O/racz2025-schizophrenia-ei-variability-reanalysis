%% IRASA on re-run preprocessing (adapted from Racz et al. 2025, script_01)
WINDOW = 'first120';                       
repo = fileparts(mfilename('fullpath'));
IN   = fullfile(repo, ['data_rerun_' WINDOW '_mat']);
OUT  = fullfile(repo, ['results_IRASA_rerun_' WINDOW]);
if ~exist(OUT, 'dir'), mkdir(OUT), end
addpath(genpath(fullfile(repo, 'functions')))
addpath(fullfile(repo, 'miscellaneous'))

fnames_ec = dir(fullfile(IN, '*.mat'));
nch = 55; fs = 256; ns = numel(fnames_ec);
frange_bb = [1 45]; frange_lo = [1 4]; frange_hi = [20 45];
hset = 1.1:0.1:2.6;
W = 8; wstep = 2;

for subj = 1:ns
    tic
    load(fullfile(IN, fnames_ec(subj).name), 'data_ec', 'hdr')
    eeg_ec = data_ec(1:nch, :);
    nseg = floor((size(eeg_ec, 2)/fs - W)/wstep) + 1;   % 12 for 30 s

    % full-signal IRASA 
    spec_ec = amri_sig_fractal(eeg_ec', fs, 'hset', hset);
    plaw_ec = func_IRASA_plawfit_multi(spec_ec, frange_bb, frange_lo, frange_hi);

    % 8 s windows, 2 s step
    results_seg_ec = struct('ID', [], 'spec', [], 'plaw', [], 'flag_af', []);
    for seg = 1:nseg
        idx = (seg-1)*wstep*fs + (1:W*fs);
        spec_seg = amri_sig_fractal(eeg_ec(:, idx)', fs, 'hset', hset);
        results_seg_ec(seg).ID      = seg;
        results_seg_ec(seg).spec    = spec_seg;
        results_seg_ec(seg).plaw    = func_IRASA_plawfit_multi(spec_seg, frange_bb, frange_lo, frange_hi);
        results_seg_ec(seg).flag_af = 0;
    end

    subj_saved = subj; hdr_saved = hdr;
    fname_ec = [erase(fnames_ec(subj).name, ['_' WINDOW '.mat']) '_IRASA_res.mat'];
    save(fullfile(OUT, fname_ec), 'spec_ec', 'plaw_ec', 'results_seg_ec', 'hdr_saved', 'subj_saved');
    fprintf('%s | nseg %d | %.1f s\n', fname_ec, nseg, toc)
end