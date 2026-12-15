function caches = build_caches(var_name, varargin)
% BUILD_CACHES - Builds caches for signal data from fly CSVs
%   - var_name: column name (or 'sur_speed'/'sur_angle'/'sur_distance'/'fly_xy' for multi-column)
%   - 'dataset': 'CS' (default) reads 004 dataset_resolved and saves to datasets/CS/caches.
%     'LC11' reads 006--lc11/dataset_resolved and saves to datasets/LC11/caches, so the two sets of
%     caches, whose fly numbers overlap, never replace each other. Files without dist_* columns
%     get the distances rebuilt from the angles (distance_from_angle).
%     'MF' reads 005--mirjam_mf-multflies/dataset_resolved and saves to datasets/MF/caches.
%     There the empty surrounding slots of groups under 5 are NaN, and dist_min is NaN for lone flies
%
% Returns:
%   caches: containers.Map where key = fly number, value = numeric vector or matrix

opt = inputParser;
addParameter(opt, 'dataset', 'CS', @(x) any(strcmp(x, {'CS', 'LC11', 'MF'})));
parse(opt, varargin{:});

switch opt.Results.dataset
    case 'CS'
        folder = '/Users/marcocolnaghi/experimental_data/004--social_ddm/dataset_resolved';
    case 'LC11'
        folder = '/Users/marcocolnaghi/experimental_data/006--lc11/dataset_resolved';
    case 'MF'
        folder = '/Users/marcocolnaghi/experimental_data/005--mirjam_mf-multflies/dataset_resolved';
end
files = dir(fullfile(folder, "*.csv"));

% All files share the same header, read it once to name the readmatrix columns
fid = fopen(fullfile(folder, files(1).name));
header = strsplit(strtrim(fgetl(fid)), ',');
fclose(fid);

angle_cols = {'angle_sur_fly_1', 'angle_sur_fly_2', 'angle_sur_fly_3', 'angle_sur_fly_4'};

% Initialize the map
caches = containers.Map('KeyType','double','ValueType','any');

% Extract fly numbers for sorting
fly_num = nan(numel(files), 1);
for i = 1:numel(files)
    fname = files(i).name;
    fly_num_str = regexp(fname, '(?<=fly)\d+', 'match', 'once');
    fly_num(i) = str2double(fly_num_str);
end

% Sort indices by fly number
[~, idx] = sort(fly_num);

for i = idx'
    fname = files(i).name;
    fprintf('Processing fly %d: %s\n', fly_num(i), fname);

    fpath = fullfile(files(i).folder, fname);
    % readmatrix is ~1.7x faster than readtable on these files
    T = array2table(readmatrix(fpath), 'VariableNames', header);

    % --- Handle Multi-column extraction for 'sur' cases ---
    if strcmp(var_name, 'sur_speed')
        col_names = {'speed_sur_fly_1', 'speed_sur_fly_2', 'speed_sur_fly_3', 'speed_sur_fly_4'};
        x = T{:, col_names};

    elseif strcmp(var_name, 'sur_distance')
        col_names = {'dist_1', 'dist_2', 'dist_3', 'dist_4'};

        % Check if all specified columns exist in table T
        if all(ismember(col_names, T.Properties.VariableNames))
            x = T{:, col_names};
        elseif all(ismember(angle_cols, T.Properties.VariableNames))
            x = distance_from_angle(T);
        else
            % If they are missing, create an array of NaNs matching T's height
            x = nan(height(T), numel(col_names));
        end

    elseif strcmp(var_name, 'sur_angle')
        col_names = {'angle_sur_fly_1', 'angle_sur_fly_2', 'angle_sur_fly_3', 'angle_sur_fly_4'};
        x = T{:, col_names};

    elseif strcmp(var_name, 'fly_xy')
        % Focal fly coordinates in mm (N x 2)
        col_names = {'fly_x_mm', 'fly_y_mm'};
        x = T{:, col_names};
    else
        % Default single column case
        % Check if all specified columns exist in table T
        if all(ismember(var_name, T.Properties.VariableNames))
            x = T{:, var_name};
        elseif strcmp(var_name, 'dist_min') && all(ismember(angle_cols, T.Properties.VariableNames))
            x = min(distance_from_angle(T), [], 2);
        else
            % If they are missing, create an array of NaNs matching T's height
            x = nan(height(T), numel(var_name));
        end
    end

    % Coerce to numeric (handles strings or numeric columns)
    if isstring(x) || ischar(x) || iscell(x)
        x = str2double(string(x));
    else
        x = double(x);
    end

    % Store in map: use (:) for vectors to ensure column orientation,
    % but keep as matrix (N x 4) for surrounding fly data.
    if size(x, 2) > 1
        caches(fly_num(i)) = x;
    else
        caches(fly_num(i)) = x(:);
    end
end

% --- Save Logic ---
base_path = path_generator('dataset', opt.Results.dataset).cache_path;
if ~isfolder(base_path)
    mkdir(base_path);
end
switch var_name
    case 'sum_motion'
        save(fullfile(base_path, 'motion_cache.mat'), 'caches')
    case 'sum_speed'
        save(fullfile(base_path, 'sumspeed_cache.mat'), 'caches')
    case 'sum_angle'
        save(fullfile(base_path, 'sumangle_cache.mat'), 'caches')
    case 'dist_min'
        save(fullfile(base_path, 'mindist_cache.mat'), 'caches')
    case 'pixelchange'
        save(fullfile(base_path, 'pixel_cache.mat'), 'caches')
    case 'looming_bout'
        save(fullfile(base_path, 'loom_cache.mat'), 'caches')
    case 'velocity'
        save(fullfile(base_path, 'speed_cache.mat'), 'caches')
    case 'freeze_bout'
        save(fullfile(base_path, 'freeze_cache.mat'), 'caches')
    case 'sur_speed'
        save(fullfile(base_path, 'surspeed_cache.mat'), 'caches')
    case 'sur_angle'
        save(fullfile(base_path, 'surangle_cache.mat'), 'caches')
    case 'sur_distance'
        save(fullfile(base_path, 'surdistance_cache.mat'), 'caches')
    case 'jumps'
        save(fullfile(base_path, 'jumps_cache.mat'), 'caches')
    case 'freeze'
        save(fullfile(base_path, 'freezeframe_cache.mat'), 'caches')
    case 'fly_xy'
        save(fullfile(base_path, 'flyxy_cache.mat'), 'caches')
end

end

function d = distance_from_angle(T)
% Distance to each surrounding fly, in the dataset_resolved units (mm x 50/3), for a
% dataset that only has the angle columns. The same formula as resolve_experiment, which
% reproduces dist_min of dataset_resolved to its 7 digit rounding (relative diff < 1e-6)
d = 25 ./ tan(T{:, {'angle_sur_fly_1', 'angle_sur_fly_2', 'angle_sur_fly_3', 'angle_sur_fly_4'}} / 2);
end