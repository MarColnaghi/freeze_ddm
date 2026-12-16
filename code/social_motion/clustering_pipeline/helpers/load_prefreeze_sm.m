function out = load_prefreeze_sm(varargin)
% LOAD_PREFREEZE_SM  Load the loom-evoked freezes and the social motion after
% their onset. Shared setup for the clustering_pipeline scripts.
%
%   out = load_prefreeze_sm()                uses the defaults below
%   out = load_prefreeze_sm('name', value)   overrides individual options
%
% The freezes are those of load_sm_freezes (loom_evoked_freezes), the same selection as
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

% Loom-evoked freezes, contact-censored
[bouts_proc, paths, ~, thresholds] = load_sm_freezes('folder', 'clustering', 'dataset', o.dataset, ...
    'le_window', o.le_window, 'already_frozen', o.already_frozen, 'nloom', o.nloom, ...
    'min_dur', o.min_dur, 'contact_threshold', o.contact_threshold);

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
