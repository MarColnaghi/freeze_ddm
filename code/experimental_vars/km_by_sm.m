% Freeze-exit curves stratified by social motion (Kaplan-Meier, contact right-censored).
%
dataset = 'CS';   % 'CS' or 'LC11', picks the table and the figure folder
id_code = 'imm3_mob3_pc4';
paths_out = path_generator('folder', fullfile('experimental_vars', 'freeze_durations', dataset), ...
    'bouts_id', id_code, 'imfirst', false, 'dataset', dataset);

col = cmapper();
thresholds = define_thresholds('min_dur', 30);

bouts = importdata(fullfile(paths_out.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, thresholds);

% By default the first loom and the bouts of looms that found the fly already
% frozen are left out, as in the analyses before the new definition. 'nloom', 1:20
% and 'already_frozen', true keep them, as the loom-evoked diagnostics do.
%
% The collisions are applied in this call (loom_evoked_freezes > loom_evoked_bouts >
% impose_contact_threshold): a freeze is cut at the first frame the nearest fly is
% closer than contact_threshold, and is_censored says which freezes were cut, by a
% contact or by the end of the loom cycle. The length rule is then applied to the
% time observed before the contact, so a freeze that is touched within min_dur
% frames is not in the analysis. fd_distr_withparam_new and fd_summary_by_control
% take is_censored as the censoring of the curves

contact_threshold = 80;
bouts_proc = loom_evoked_freezes(bouts, 'already_frozen', true, 'min_dur', thresholds.min_dur, 'contact_threshold', contact_threshold);

n_freezes = height(bouts_proc);
n_end_of_record = sum(bouts_proc.is_censored & ~bouts_proc.censored_contacts & ~bouts_proc.censored_loom);
fprintf(['%d loom-evoked freezes, at least %d frames, contact threshold %g: %.1f%% cut by a contact, ' ...
    '%.1f%% by the end of the loom cycle, %.1f%% by the end of the recording\n'], n_freezes, thresholds.min_dur, ...
    contact_threshold, 100 * mean(bouts_proc.censored_contacts), 100 * mean(bouts_proc.censored_loom), 100 * n_end_of_record / n_freezes);


%% Entry rule and social-motion exposure. The contact censoring is already in the table,
% and build_freeze_survival sees that and does not apply it again
landmark = 60;      % frames: 30 keeps the most bouts, 60 and 120 give a longer exposure window
bouts_proc = bouts_proc(bouts_proc.genotype == 3, :);
bouts_surv = build_freeze_survival(bouts_proc, 'contact_threshold', contact_threshold, 'trunc_point',  thresholds.min_dur, ...
    'landmark', landmark, 'sm_max', 10.5);

%% Figure
[fh, st] = fd_km_by_param('bouts', bouts_surv, 'param', 'sm_early', 'export', false, 'paths', paths_out, ...
    'name', sprintf('km_sm_landmark%d.pdf', landmark));
