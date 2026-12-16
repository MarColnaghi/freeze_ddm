function build_cs_single_caches()
% BUILD_CS_SINGLE_CACHES  The caches of the CS_single dataset (003--cs_single),
% saved to datasets/CS_single/caches under the names build_caches uses.
%
% Every fly is alone, so the social ones are constant, as for DGRP:
%   motion_cache       sum_motion, 0 on every frame
%   mindist_cache      dist_min, NaN on every frame, so impose_contact_threshold
%                      never finds a contact
% and these describe the fly itself:
%   loom_cache         looming_bout
%   freeze_cache       freeze_bout, freezes of 30 frames or more (imm3 fill-in)
%   freezeframe_cache  freeze, the same without the minimum duration
%   pixel_cache        pixelchange
%   speed_cache        velocity
%   jumps_cache        jumps
%   flyxy_cache        fly_x_mm, fly_y_mm (N x 2)
%
% Keys are the fly IDs of the bouts table: the position of the raw file in name
% order, as in load_flies_new. build_caches is not used because the folder
% 003--cs_single/dataset_resolved holds the raw per-fly files, despite its name.

raw_dir = '/Users/marcocolnaghi/experimental_data/003--cs_single/dataset_resolved';
listing = dir(fullfile(raw_dir, 'CS_1F-*_scored_frames.csv'));
files = sort({listing.name});
n_flies = numel(files);
assert(n_flies > 0, 'build_cs_single_caches:noFiles', 'No raw files in %s.', raw_dir);

% cache file, columns
specs = {'motion_cache',      {'sum_motion'}
         'mindist_cache',     {'dist_min'}
         'loom_cache',        {'looming_bout'}
         'freeze_cache',      {'freeze_bout'}
         'freezeframe_cache', {'freeze'}
         'pixel_cache',       {'pixelchange'}
         'speed_cache',       {'velocity'}
         'jumps_cache',       {'jumps'}
         'flyxy_cache',       {'fly_x_mm', 'fly_y_mm'}};

values = cell(n_flies, size(specs, 1));
for idx_fly = 1:n_flies
    Fly1 = read_single_fly(raw_dir, files{idx_fly});
    for idx_spec = 1:size(specs, 1)
        values{idx_fly, idx_spec} = Fly1{:, specs{idx_spec, 2}};
    end
end

base_path = path_generator('dataset', 'CS_single').cache_path;
if ~isfolder(base_path)
    mkdir(base_path);
end
for idx_spec = 1:size(specs, 1)
    caches = containers.Map(num2cell(1:n_flies), values(:, idx_spec)');
    save(fullfile(base_path, [specs{idx_spec, 1}, '.mat']), 'caches')
end

fprintf('CS_single caches for %d flies saved to %s\n', n_flies, base_path)
end
