function [freezes, paths, bouts, thresholds] = load_sm_freezes(varargin)
% LOAD_SM_FREEZES  The loom-evoked freezes every social_motion script starts from.
%
%   [freezes, paths] = load_sm_freezes('folder', 'event_locked')
%   [freezes, paths] = load_sm_freezes('folder', 'event_locked', 'dataset', 'LC11', 'genotype', 3)
%
% One place for the experiment, the selection and the figure folder. The freezes are
% those of loom_evoked/loom_evoked_freezes, as in fd_distr_withparam and km_by_sm:
% immobility bouts of at least min_dur frames whose onset falls in the loom-evoked
% window of define_thresholds, without the flies that freeze a lot at baseline, cut
% at the first contact.
%
% durations, durations_s and ends hold the time each freeze was OBSERVED for, and
% duration_raw the one it really had. is_censored says which freezes did not end with
% a break: cut by a contact (censored_contacts), by the end of the loom cycle
% (censored_loom) or by the end of the recording. Do not call
% impose_contact_threshold on this table, it is already applied.
%
% Options
%   folder             ''     folder of the script in code/social_motion, see sm_paths
%   dataset            'CS'   'CS', 'LC11', 'MF', 'DGRP' or 'CS_single'
%   genotype           []     genotype codes to keep, all if empty. LC11 holds two:
%                             2 is LC11TNT and 3 is EmptyTNT
%   min_dur            30     frames
%   contact_threshold  70     distance to the nearest fly that cuts a freeze, 0 for no
%                             contact censoring (a freeze is still cut at 10.5 s)
%   nloom              2:20   loom numbers to keep
%   already_frozen     false  keep the looms that found the fly already frozen
%   le_window          []     one [first last] loom-evoked window for both loom speeds,
%                             the windows of define_thresholds if empty
%
% Outputs
%   freezes     the table described above
%   paths       see sm_paths
%   bouts       the whole bouts table, with bouts_formatting applied
%   thresholds  the define_thresholds struct that was used

opt = inputParser;
addParameter(opt, 'folder', '');
addParameter(opt, 'dataset', 'CS', @(x) any(strcmp(x, {'CS', 'LC11', 'MF', 'DGRP', 'CS_single'})));
addParameter(opt, 'genotype', []);
addParameter(opt, 'min_dur', 30);
addParameter(opt, 'contact_threshold', 70);
addParameter(opt, 'nloom', 2:20);
addParameter(opt, 'already_frozen', false);
addParameter(opt, 'le_window', []);
parse(opt, varargin{:});
o = opt.Results;

paths = sm_paths(o.folder, o.dataset);

window_args = {};
if ~isempty(o.le_window)
    window_args = {'le_window', struct('le_window_sl', o.le_window, 'le_window_fl', o.le_window)};
end
thresholds = define_thresholds('min_dur', o.min_dur, window_args{:});

bouts = importdata(fullfile(paths.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, thresholds);

freezes = loom_evoked_freezes(bouts, 'already_frozen', o.already_frozen, 'nloom', o.nloom, ...
    'min_dur', o.min_dur, 'contact_threshold', o.contact_threshold);
if ~isempty(o.genotype)
    freezes = freezes(ismember(freezes.genotype, o.genotype), :);
end

fprintf(['load_sm_freezes: %d loom-evoked freezes of %d flies (%s, genotype %s), at least %d frames, ' ...
    'contact threshold %g: %.1f%% cut by a contact, %.1f%% by the end of the loom cycle\n'], ...
    height(freezes), numel(unique(freezes.fly)), o.dataset, mat2str(unique(freezes.genotype)'), o.min_dur, ...
    o.contact_threshold, 100 * mean(freezes.censored_contacts), 100 * mean(freezes.censored_loom));
end
