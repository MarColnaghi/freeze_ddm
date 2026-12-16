function paths = sm_paths(folder, dataset)
% SM_PATHS  Where a social_motion script reads its data and writes its figures.
%
%   paths = sm_paths('event_locked/sta')           % CS
%   paths = sm_paths('event_locked/sta', 'LC11')
%   paths = sm_paths('hazard_kernel/visual_aid', '')   % a figure that uses no data
%
% folder is the folder of the script inside code/social_motion. The figures go to
% figures/social_motion/<folder>/<dataset>, as in experimental_vars, so that two
% datasets never overwrite each other. export_all makes the folder.
% paths.dataset, paths.cache_path and paths.results are those of path_generator.

if nargin < 2, dataset = 'CS'; end
args = {};
if ~isempty(dataset), args = {'dataset', dataset}; end

paths = path_generator('folder', fullfile('social_motion', folder, dataset), ...
    'bouts_id', 'imm3_mob3_pc4', 'imfirst', false, args{:});
end
