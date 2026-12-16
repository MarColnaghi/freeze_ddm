function build_dgrp_caches()
% BUILD_DGRP_CACHES  The caches extract_sm_from_bouts needs for the DGRP bouts
% table (see load_flies_new), saved to datasets/DGRP/caches.
%
% Every DGRP fly is alone, so there is nothing to read for the social ones:
%   motion_cache   sum_motion, 0 on every frame (the omitnan sum of no flies,
%                  as in dataset_resolved)
%   mindist_cache  dist_min, NaN on every frame, so impose_contact_threshold
%                  never finds a contact
%   loom_cache     looming_bout, read from the raw files
%
% Keys are the fly IDs of the bouts table: the position of the raw file in name
% order, as in load_flies_new. build_caches is not used because it reads a
% dataset_resolved folder, which DGRP does not have.

raw_dir = '/Users/marcocolnaghi/experimental_data/007--dgrp_single/all_flies';
listing = dir(fullfile(raw_dir, '*_scored_frames.csv'));
files = sort({listing.name});
n_flies = numel(files);

loom = cell(n_flies, 1);
n_frames = nan(n_flies, 1);
parfor idx_fly = 1:n_flies
    fid = fopen(fullfile(raw_dir, files{idx_fly}));
    header = strsplit(strtrim(fgetl(fid)), ',');
    col = find(strcmp(header, 'looming_bout'));
    fmt = repmat({'%*s'}, 1, numel(header));
    fmt{col} = '%f';
    data = textscan(fid, strjoin(fmt, ''), 'Delimiter', ',', 'EmptyValue', NaN);
    fclose(fid);
    loom{idx_fly} = data{1};
    n_frames(idx_fly) = numel(data{1});
end

base_path = path_generator('dataset', 'DGRP').cache_path;
if ~isfolder(base_path)
    mkdir(base_path);
end

caches = containers.Map(num2cell(1:n_flies), loom');
save(fullfile(base_path, 'loom_cache.mat'), 'caches')

caches = containers.Map(num2cell(1:n_flies), arrayfun(@(n) zeros(n, 1), n_frames', 'UniformOutput', false));
save(fullfile(base_path, 'motion_cache.mat'), 'caches')

caches = containers.Map(num2cell(1:n_flies), arrayfun(@(n) nan(n, 1), n_frames', 'UniformOutput', false));
save(fullfile(base_path, 'mindist_cache.mat'), 'caches')

fprintf('DGRP caches for %d flies saved to %s\n', n_flies, base_path)
end
