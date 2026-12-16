% Social motion aligned to the moment the focal fly breaks its freeze, overall and
% split by the control variables (loom speed, number of moving flies, ...), one
% curve per level with a SEM band over freezes. The work is in
% freeze_break_sm_by_param.
%
% The freezes are those of loom_evoked_freezes, as in
% experimental_vars/fd_distr_withparam: loom-evoked, at least thresholds.min_dur
% frames, contact-censored. Only the ones that ended by themselves have a break
% to align to, so the figure is conditional on that (no contact, shorter than the
% observation window): the contact censoring is driven by social motion.

dataset = 'MF';      % 'CS' or 'LC11', see load_sm_freezes
[bouts_proc, paths_out] = load_sm_freezes('folder', 'event_locked/sta', 'dataset', dataset);

% 'all' is the single grand average. Measured covariates can be added, 'sm_1s'
% for the social motion in the first second of the freeze and 'fs' for the focal speed before it
params = {'moving_flies'};

% 'break' is the freezes that ended by themselves. 'contact' and 'nextloom' are the
% censored ones, aligned to the moment they were cut: by a contact, or by the end of
% the loom cycle (censored_loom)
events = {'break', 'contact', 'nextloom'};

for event = events
    fh = freeze_break_sm_by_param('bouts', bouts_proc, 'params', params, 'event', event{1}, 'export', true, 'paths', paths_out, 'split_sloom', false, 'show_all', true, 'cache', 'motion_cache');
end

