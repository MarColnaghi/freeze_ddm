function M = resolve_experiment(raw_dir, experiment, params)
% Rebuilds one experiment of dataset_resolved from its raw files. Columns come
% out in the order of out_cols in generate_dataset_resolved.
%
% By default (CS, LC11) there are five raw files: raw fly1 is the focal fly,
% raw fly2-fly5 are surrounding flies 1-4, and M is one matrix.
%
% Two optional fields of params cover recordings where every fly is wild-type
% and any of them can be the focal one (005--mirjam_mf-multflies):
%   n_flies  number of raw files, 1-5 (default 5)
%   focal    raw index of the focal fly, or a vector of them (default 1)
% The surrounding slots 1-4 take the other flies in raw order, and the slots
% left over when n_flies < 5 are NaN. Their sums use omitnan, so with one fly
% sum_motion is 0 and dist_min is NaN. With a vector of focal flies M is a cell
% array, one matrix per focal fly, and each raw file is read only once.
%
% A third optional field covers raw files that do not follow the
% <experiment>.fly<N>_scored_frames.csv naming (007--dgrp_single):
%   files    cell array of raw file names in raw_dir, in raw order. Sets n_flies

if isfield(params, 'files')
    params.n_flies = numel(params.files);
end
if ~isfield(params, 'n_flies')
    params.n_flies = 5;
end
if ~isfield(params, 'focal')
    params.focal = 1;
end

raw = cell(1, params.n_flies);
for idx_fly = 1:params.n_flies
    if isfield(params, 'files')
        raw_name = params.files{idx_fly};
    else
        raw_name = sprintf('%s.fly%d_scored_frames.csv', experiment, idx_fly);
    end
    raw{idx_fly} = read_raw(fullfile(raw_dir, raw_name));
end

assert(all(cellfun(@(fly) numel(fly.velocity), raw) == numel(raw{1}.velocity)), 'resolve_experiment:frameCount', ...
    'The raw files of %s do not have the same number of frames.', experiment);

M = cell(1, numel(params.focal));
for idx_focal = 1:numel(params.focal)
    M{idx_focal} = resolve_focal(raw, params.focal(idx_focal), params, experiment);
end

if isscalar(params.focal)
    M = M{1};
end

end


function M = resolve_focal(raw, idx_focal, params, experiment)
% One focal fly of a recording, the others are its surrounding flies

focal = raw{idx_focal};
others = raw(setdiff(1:numel(raw), idx_focal));
n_frames = numel(focal.velocity);

assert(numel(others) <= 4, 'resolve_experiment:tooManyFlies', ...
    '%s has %d surrounding flies, the schema has room for 4.', experiment, numel(others));

%% Surrounding flies

speed_sur = nan(n_frames, 4);
angle_sur = nan(n_frames, 4);
sur_block = nan(n_frames, 12);

for idx_sur = 1:numel(others)
    sur = others{idx_sur};
    dist_mm = hypot(sur.fly_x_mm - focal.fly_x_mm, sur.fly_y_mm - focal.fly_y_mm);

    % 'includenan' keeps the NaN velocity of frame 0, plain min would turn it into the cap
    speed_sur(:, idx_sur) = min(sur.velocity, params.speed_cap, 'includenan');
    angle_sur(:, idx_sur) = 2 * atan(params.fly_radius ./ dist_mm);

    sur_block(:, 3*idx_sur - 2 : 3*idx_sur) = [speed_sur(:, idx_sur), angle_sur(:, idx_sur), ...
        speed_sur(:, idx_sur) .* angle_sur(:, idx_sur)];
end

% Same formula, and so the same units, as build_distance_cache: mm x 50/3
dist = params.dist_scale ./ tan(angle_sur / 2);

%% Focal fly labels

% A freeze ends at the first change in pixelchange or in velocity. pixelchange
% alone misses most jumps, it often drops to 0 while the fly is in the air.
% Fast frames are removed after the gap filling, so a gap fill never bridges them
fast = focal.velocity >= params.still_vel;

freeze = ~bwareaopen(~(focal.pixelchange == 0), params.freeze_gap + 1) & ~fast; % fill short moving gaps

% freeze_bout is the freeze runs of at least bout_min frames, which is the
% immobility definition of the bouts table at fill-in freeze_gap + 1 (imm3 for
% freeze_gap = 3), bouts of 30 frames or more. pixelchange == 0 stands in for
% the table's pixelchange < thresholds.pc, the same thing while pixelchange is
% only ever 0 or >= 7. If the table's fill-in changes, so must freeze_gap
freeze_bout = bwareaopen(freeze, params.bout_min);

% Upstream the two labels never overlap. Without this the flies repaired by
% the new freeze_bout would be freezing and low-velocity at the same time
low_vel_bout = focal.low_vel_bout;
low_vel_bout(freeze_bout) = 0;

% Only the LC11 raw files need it, which set loom_first_row
looming_bout = focal.looming_bout;
if isfield(params, 'loom_first_row')
    looming_bout = clean_loom_channel(looming_bout, params, experiment);
end

M = [focal.row_index, looming_bout, focal.velocity, focal.pixelchange, focal.walk_bout, ...
    freeze_bout, focal.jumps, low_vel_bout, focal.fly_x_mm, focal.fly_y_mm, sur_block, ...
    sum(speed_sur, 2, 'omitnan'), sum(angle_sur, 2, 'omitnan'), sum(sur_block(:, 3:3:12), 2, 'omitnan'), ...
    freeze, dist, min(dist, [], 2)];

end


function loom = clean_loom_channel(loom, params, experiment)
% The loom channel of the LC11 raw files carries stray pulses: blips of 1-10
% frames, one before the first loom, two long ones of 57 and 105 frames, and in
% one recording a dropped frame splits a loom in two. Gaps of up to loom_bridge
% frames are closed first. Then only the runs of a loom are kept: starting at or
% after loom_first_row (a row index of the file, so 1 more in MATLAB), the first
% loom of the window, and lasting loom_min to loom_max frames (real looms are
% 23-31). What is left must be the n_looms looms.

d = diff([0; double(loom(:) > 0); 0]);
starts = find(d == 1);
ends = find(d == -1) - 1;

join = (starts(2:end) - ends(1:end-1) - 1) <= params.loom_bridge;
starts([false; join]) = [];
ends(join) = [];

len = ends - starts + 1;
is_loom = starts > params.loom_first_row & len >= params.loom_min & len <= params.loom_max;

assert(nnz(is_loom) == params.n_looms, 'resolve_experiment:loomCount', ...
    '%s has %d looms after cleaning the loom channel, expected %d.', experiment, nnz(is_loom), params.n_looms);

loom = zeros(size(loom));
for idx_loom = find(is_loom)'
    loom(starts(idx_loom) : ends(idx_loom)) = 1;
end

end


function fly = read_raw(file_path)
% One field per column, looked up by name since a few raw files carry an
% extra looming_flip column. textscan is much faster than readtable here

fid = fopen(file_path);
assert(fid > 0, 'resolve_experiment:missingFile', 'Cannot open %s.', file_path);

% strtrim drops the \r of the Windows line endings
col_names = strsplit(strtrim(fgetl(fid)), ',');
data = textscan(fid, repmat('%f', 1, numel(col_names)), 'Delimiter', ',', 'EmptyValue', NaN, 'CollectOutput', true);
fclose(fid);

for idx_col = 1:numel(col_names)
    fly.(matlab.lang.makeValidName(col_names{idx_col})) = data{1}(:, idx_col);
end

% The first column is the row index, 'Unnamed: 0' in the CS files and unnamed in the LC11 ones
fly.row_index = data{1}(:, 1);

% The DGRP files name the position columns fly_x_norm_mm / fly_y_norm_mm
if ~isfield(fly, 'fly_x_mm') && isfield(fly, 'fly_x_norm_mm')
    fly.fly_x_mm = fly.fly_x_norm_mm;
    fly.fly_y_mm = fly.fly_y_norm_mm;
end

end
