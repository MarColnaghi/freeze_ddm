% Builds the dataset_resolved of 005--mirjam_mf-multflies (Mirjam's mixed-group
% recordings) straight from the raw per-fly files, the same way
% generate_dataset_resolved does it for CS. See there for the columns and the
% labels; the parameters are the same.
%
% What differs from CS:
%   - every fly is wild-type CS, so every fly of a recording is a focal fly in
%     turn, with the others as its surrounding flies. A recording of N flies
%     gives N files, one per focal fly
%   - N is 1-5 (file names CF-CS_<N><F|M>-...), so the surrounding slots left
%     over are NaN: with one fly there is no social motion (sum_motion 0) and no
%     distance (dist_min NaN)
%   - all of it is 50 cm
%
% Files are named <recording>.focal<k>.fly<N>.csv, with k the raw index of the
% focal fly and N the fly ID of the bouts table and of the caches. IDs run over
% the group size (1-5), then the recording name (F before M), then k, which is
% the order load_flies_new visits them in.
%
% The loom channel needs no cleaning: every raw file has 20 looms, the first at
% row 18000. One recording (4M FH1, 2022-10-04T16_20_17, both arenas) has a
% 10 frame loom at row 23225, kept as it is.

clearvars

%% Paths and parameters

raw_dir = '/Users/marcocolnaghi/experimental_data/005--mirjam_mf-multflies/all_flies';
out_dir = '/Users/marcocolnaghi/experimental_data/005--mirjam_mf-multflies/dataset_resolved';

if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

% Same as generate_dataset_resolved, see there
params.speed_cap = 75;
params.fly_radius = 1.5;
params.dist_scale = 25;
params.still_vel = 20;
params.freeze_gap = 3;
params.bout_min = 30;

%% Recording list, numbered as load_flies_new visits them

group_sizes = 1:5;
token = 'CF-CS_%d*.fly1_scored_frames.csv';

recordings = {};
n_flies = [];
for idx_n = 1:length(group_sizes)
    listing = dir(fullfile(raw_dir, sprintf(token, group_sizes(idx_n))));
    names = erase(sort({listing.name}), '.fly1_scored_frames.csv');
    recordings = [recordings, names]; %#ok<AGROW>
    n_flies = [n_flies, group_sizes(idx_n) * ones(1, numel(names))]; %#ok<AGROW>
end

n_rec = numel(recordings);
assert(n_rec == numel(dir(fullfile(raw_dir, '*.fly1_scored_frames.csv'))), 'generate_dataset_resolved_mf:missedRecordings', ...
    'The listing found %d recordings but the raw folder holds more.', n_rec);

% The group size in the name must match the raw files on disk
for idx_rec = 1:n_rec
    n_files = numel(dir(fullfile(raw_dir, [recordings{idx_rec}, '.fly*_scored_frames.csv'])));
    assert(n_files == n_flies(idx_rec), 'generate_dataset_resolved_mf:groupSize', ...
        '%s should have %d raw files, found %d.', recordings{idx_rec}, n_flies(idx_rec), n_files);
end

% Fly ID of the first focal fly of each recording
first_id = cumsum([1, n_flies(1:end-1)]);
n_out = sum(n_flies);

%% Output columns, as in generate_dataset_resolved

sur_cols = cell(1, 12);
for idx_sur = 1:4
    sur_cols(3*idx_sur - 2 : 3*idx_sur) = {sprintf('speed_sur_fly_%d', idx_sur), ...
        sprintf('angle_sur_fly_%d', idx_sur), sprintf('motion_sur_fly_%d', idx_sur)};
end

out_cols = [{'frame', 'looming_bout', 'velocity', 'pixelchange', 'walk_bout', 'freeze_bout', ...
    'jumps', 'low_vel_bout', 'fly_x_mm', 'fly_y_mm'}, sur_cols, ...
    {'sum_speed', 'sum_angle', 'sum_motion', 'freeze', 'dist_1', 'dist_2', 'dist_3', 'dist_4', 'dist_min'}];
n_cols = numel(out_cols);

header = strjoin(out_cols, ',');

is_geometric = startsWith(out_cols, {'angle_', 'motion_', 'dist_'}) | ismember(out_cols, {'sum_angle', 'sum_motion'});
col_fmt = repmat({'%.15g'}, 1, n_cols);
col_fmt(is_geometric) = {'%.7g'};
fmt = [strjoin(col_fmt, ','), '\n'];

out_name = @(idx_rec, k) sprintf('%s.focal%d.fly%d.csv', recordings{idx_rec}, k, first_id(idx_rec) + k - 1);

%% Resolve and write every recording

tic
parfor idx_rec = 1:n_rec
    p = params;
    p.n_flies = n_flies(idx_rec);
    p.focal = 1:n_flies(idx_rec);

    M = resolve_experiment(raw_dir, recordings{idx_rec}, p);
    if ~iscell(M)
        M = {M};
    end

    for k = 1:numel(M)
        assert(size(M{k}, 2) == n_cols, 'generate_dataset_resolved_mf:columnCount', ...
            '%s came out with %d columns instead of %d.', recordings{idx_rec}, size(M{k}, 2), n_cols);

        fid = fopen(fullfile(out_dir, out_name(idx_rec, k)), 'w');
        fprintf(fid, '%s\n', header);
        fprintf(fid, fmt, M{k}');
        fclose(fid);
    end

    fprintf('Recording %d out of %d (%d flies). \n', idx_rec, n_rec, n_flies(idx_rec))
end
fprintf('Done in %.1f min. \n', toc / 60)

%% Sanity check

fprintf('%d files in dataset_resolved, %d expected. \n', numel(dir(fullfile(out_dir, '*.csv'))), n_out)

% One recording of each group size, every focal fly: 20 looms, no social cue for
% a lone fly, and the recomputed labels against the raw ones. sum_motion of the
% raw files is the upstream social motion; it is compared only as a correlation,
% its units are not those of dataset_resolved
for n = group_sizes
    idx_rec = find(n_flies == n, 1) + floor(sum(n_flies == n) / 2);
    for k = 1:n
        new = readtable(fullfile(out_dir, out_name(idx_rec, k)), 'VariableNamingRule', 'preserve');
        old = readtable(fullfile(raw_dir, sprintf('%s.fly%d_scored_frames.csv', recordings{idx_rec}, k)), ...
            'VariableNamingRule', 'preserve');

        d = diff([0; new.looming_bout > 0]);
        fprintf(['N=%d focal %d (fly %d): %d looms, %d surrounding, sum_motion mean %.3g, dist_min NaN %.3f, ', ...
            'freeze_bout agreement %.4f, sum_motion corr with raw %.3f. \n'], n, k, first_id(idx_rec) + k - 1, ...
            sum(d == 1), sum(any(~isnan(new{:, {'speed_sur_fly_1', 'speed_sur_fly_2', 'speed_sur_fly_3', 'speed_sur_fly_4'}}), 1)), ...
            mean(new.sum_motion, 'omitnan'), mean(isnan(new.dist_min)), mean(new.freeze_bout == old.freeze_bout), ...
            corr(new.sum_motion, old.sum_motion, 'Rows', 'complete'))
    end
end
