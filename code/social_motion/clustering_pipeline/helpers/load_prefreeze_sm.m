function out = load_prefreeze_sm(varargin)
% LOAD_PREFREEZE_SM  Load the loom-evoked freezes and the social motion after
% their onset. Shared setup for the clustering_pipeline scripts.
%
%   out = load_prefreeze_sm()                uses the defaults below
%   out = load_prefreeze_sm('name', value)   overrides individual options
%
% The freezes are those of loom_evoked_freezes, the same selection as
% fd_distr_withparam and the event_locked scripts: immobility bouts of at least
% min_dur frames whose onset falls in the loom-evoked window of define_thresholds,
% flies that freeze a lot at baseline excluded, contact-censored. A freeze is cut
% at the first frame the nearest fly is closer than contact_threshold and stays in
% the table (is_censored, censored_contacts, censored_loom), so durations /
% durations_s / ends are the time OBSERVED and only the freezes with
% is_censored == 0 ended with a break. duration_raw is the duration the freeze
% really had.
%
% Options:
%   dataset           'CS'     'CS' or 'LC11' (path_generator)
%   le_window         []       loom-evoked window as one [first last] for both speeds;
%                              empty takes the windows of define_thresholds
%   nloom             2:20
%   already_frozen    false    keep the looms that found the fly already frozen
%   min_dur           30       minimum freeze duration (frames)
%   contact_threshold 70       distance to the nearest fly (px) that cuts a freeze
%   window            [0 630]  SM window (frames, from onset)
%   norm_factor       10
%   mask_contact      false    zero the SM frames in which the nearest fly is
%                              closer than contact_threshold
%
% Fields of OUT:
%   bouts_proc          the loom-evoked freezes
%   sm_freeze_full      trials x time social motion from the onset (window)
%   is_below_threshold  trials x time logical, frames in contact
%   inizio, fine        window bounds (frames) used for sm_freeze_full
%   thresholds          the define_thresholds struct used
%   paths               path_generator struct of the dataset

opt = inputParser;
addParameter(opt, 'dataset', 'CS');
addParameter(opt, 'le_window', []);
addParameter(opt, 'nloom', 2:20);
addParameter(opt, 'already_frozen', false);
addParameter(opt, 'min_dur', 30);
addParameter(opt, 'contact_threshold', 70);
addParameter(opt, 'window', [0 630]);
addParameter(opt, 'norm_factor', 10);
addParameter(opt, 'mask_contact', false);
parse(opt, varargin{:});
o = opt.Results;

% Load the table
id_code = 'imm3_mob3_pc4';
paths = path_generator('folder', 'social_motion/clustering', 'bouts_id', id_code, ...
    'imfirst', false, 'dataset', o.dataset);
bouts = importdata(fullfile(paths.dataset, 'bouts.mat'));

if isempty(o.le_window)
    thresholds = define_thresholds('min_dur', o.min_dur);
else
    w = o.le_window;
    thresholds = define_thresholds('min_dur', o.min_dur, ...
        'le_window', struct('le_window_sl', w, 'le_window_fl', w));
end
bouts = bouts_formatting(bouts, thresholds);

% Loom-evoked freezes, contact-censored
bouts_proc = loom_evoked_freezes(bouts, 'already_frozen', o.already_frozen, 'nloom', o.nloom, ...
    'min_dur', thresholds.min_dur, 'contact_threshold', o.contact_threshold);

n = height(bouts_proc);
fprintf(['load_prefreeze_sm: %d loom-evoked freezes (%s), at least %d frames, contact threshold %g: ' ...
    '%.1f%% cut by a contact, %.1f%% by the end of the loom cycle\n'], n, o.dataset, thresholds.min_dur, ...
    o.contact_threshold, 100 * mean(bouts_proc.censored_contacts), 100 * mean(bouts_proc.censored_loom));

% Social motion from the onset, whatever happens to the freeze
inizio = o.window(1);
fine   = o.window(2);
sm_freeze_full = extract_sm_from_bouts(bouts_proc, 'type', 'onsets', 'output_type', 'mat', ...
    'window', [inizio fine], 'norm_factor', o.norm_factor, 'cache', 'motion_cache');

% Frames in contact, on the same window
distance = extract_sm_from_bouts(bouts_proc, 'type', 'onsets', 'output_type', 'mat', ...
    'window', [inizio fine], 'cache', 'mindist_cache');
is_below_threshold = distance < o.contact_threshold;
if o.mask_contact
    sm_freeze_full = sm_freeze_full .* ~is_below_threshold;
end

out = struct('bouts_proc', bouts_proc, 'sm_freeze_full', sm_freeze_full, ...
    'is_below_threshold', is_below_threshold, 'inizio', inizio, 'fine', fine, ...
    'thresholds', thresholds, 'paths', paths);
end
