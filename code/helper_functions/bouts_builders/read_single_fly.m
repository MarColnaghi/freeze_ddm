function Fly1 = read_single_fly(directory, name)
% READ_SINGLE_FLY  One lone fly as a dataset_resolved table, built in memory
%
%   Fly1 = read_single_fly(directory, name)
%
% For the datasets where every fly is alone, DGRP (007--dgrp_single) and
% CS_single (003--cs_single). resolve_experiment gets the raw file as its only
% fly, so the surrounding columns are NaN, their sums 0 and dist_min NaN.
% Columns as out_cols in generate_dataset_resolved. Used by load_flies_new and
% build_cs_single_caches.

params = struct('speed_cap', 75, 'fly_radius', 1.5, 'dist_scale', 25, 'still_vel', 20, ...
    'freeze_gap', 3, 'bout_min', 30, 'n_looms', 20, 'loom_first_row', 18000, ...
    'loom_bridge', 3, 'loom_min', 20, 'loom_max', 40);

sur_cols = cell(1, 12);
for idx_sur = 1:4
    sur_cols(3*idx_sur - 2 : 3*idx_sur) = {sprintf('speed_sur_fly_%d', idx_sur), ...
        sprintf('angle_sur_fly_%d', idx_sur), sprintf('motion_sur_fly_%d', idx_sur)};
end
out_cols = [{'frame', 'looming_bout', 'velocity', 'pixelchange', 'walk_bout', 'freeze_bout', ...
    'jumps', 'low_vel_bout', 'fly_x_mm', 'fly_y_mm'}, sur_cols, ...
    {'sum_speed', 'sum_angle', 'sum_motion', 'freeze', 'dist_1', 'dist_2', 'dist_3', 'dist_4', 'dist_min'}];

params.files = {name};
M = resolve_experiment(directory, erase(name, '_scored_frames.csv'), params);
Fly1 = array2table(M, 'VariableNames', out_cols);
end
