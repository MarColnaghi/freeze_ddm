function status = python_bundle_status(varargin)
% Says whether the newest reference bundle still matches the MATLAB pipeline and
% the data it runs on, and what changed if not.
%
%   python_bundle_status
%   status = python_bundle_status('verbose', false);
%
% It compares file hashes, so an edit counts whether it is committed or not. The
% files of the pipeline come from a dependency analysis of the functions in
% pipeline_functions below, so a helper they start calling is picked up by itself.
% A new stage of the pipeline has to be added there and in reference_configs of
% export_for_python.
%
% status has up_to_date, the bundle_id and bundle_path of the newest bundle (empty
% if there is none), its manifest, the lists changed_sources and changed_inputs, and
% state, the hashes of the files as they are now.
%
% Options
%   datasets  {'CS', 'LC11'}
%   bouts_id  'imm3_mob3_pc4'
%   out_dir   []     where the bundles are, datasets/python_bundles if empty
%   verbose   true

opt = inputParser;
addParameter(opt, 'datasets', {'CS', 'LC11'}, @iscellstr);
addParameter(opt, 'bouts_id', 'imm3_mob3_pc4');
addParameter(opt, 'out_dir', []);
addParameter(opt, 'verbose', true);
parse(opt, varargin{:});

paths = path_generator;
root = fileparts(paths.code);
out_dir = opt.Results.out_dir;
if isempty(out_dir)
    out_dir = fullfile(root, 'datasets', 'python_bundles');
end

state = current_state(root, opt.Results.datasets, opt.Results.bouts_id);
state.out_dir = out_dir;

status = struct('up_to_date', false, 'bundle_id', '', 'bundle_path', '', 'manifest', [], ...
    'changed_sources', {{}}, 'changed_inputs', {{}}, 'state', state);

bundle_id = newest_bundle(out_dir);
if isempty(bundle_id)
    status.changed_sources = {state.sources.name};
    if opt.Results.verbose
        fprintf('No bundle yet in %s, run export_for_python.\n', out_dir);
    end
    return
end

status.bundle_id = bundle_id;
status.bundle_path = fullfile(out_dir, bundle_id);
status.manifest = jsondecode(fileread(fullfile(status.bundle_path, 'manifest.json')));

status.changed_sources = changed_names(state.sources, status.manifest.sources);
for idx = 1:numel(opt.Results.datasets)
    dataset = opt.Results.datasets{idx};
    if isfield(status.manifest.inputs, dataset)
        names = changed_names(state.inputs.(dataset), status.manifest.inputs.(dataset).source_files);
    else
        names = {state.inputs.(dataset).name};
    end
    names = cellfun(@(x) [dataset '/' x], names, 'UniformOutput', false);
    status.changed_inputs = [status.changed_inputs, names];
end
status.up_to_date = isempty(status.changed_sources) && isempty(status.changed_inputs);

if opt.Results.verbose
    fprintf('Newest bundle: %s\n', bundle_id);
    if status.up_to_date
        fprintf('Up to date with the MATLAB pipeline and its data.\n');
    else
        fprintf('Out of date, run export_for_python.\n');
        cellfun(@(x) fprintf('  MATLAB file changed: %s\n', x), status.changed_sources);
        cellfun(@(x) fprintf('  data changed: %s\n', x), status.changed_inputs);
    end
end
end


function names = pipeline_functions
% What the Python port has to reproduce, and the export that says how it was run
names = {'bouts_formatting', 'data_parser_new', 'define_thresholds', 'extract_sm_from_bouts', ...
    'impose_contact_threshold', 'loom_evoked_bouts', 'loom_evoked_freezes', ...
    'build_freeze_survival', 'export_for_python'};
end


function state = current_state(root, datasets, bouts_id)
state.root = root;

files = matlab.codetools.requiredFilesAndProducts(pipeline_functions);
files = sort(files(:));
state.sources = struct('name', {}, 'path', {}, 'full_path', {}, 'sha256', {});
for idx = 1:numel(files)
    [~, name, ext] = fileparts(files{idx});
    state.sources(idx).name = [name ext];
    state.sources(idx).path = strrep(files{idx}, [root filesep], '');
    state.sources(idx).full_path = files{idx};
    state.sources(idx).sha256 = file_sha256(files{idx});
end

hashes = {state.sources.sha256};
for idx = 1:numel(datasets)
    dataset = datasets{idx};
    paths = path_generator('bouts_id', bouts_id, 'dataset', dataset);
    files = [{fullfile(paths.dataset, 'bouts.mat')}, ...
        fullfile(paths.cache_path, {'motion_cache.mat', 'mindist_cache.mat', 'loom_cache.mat'})];
    inputs = struct('name', {}, 'path', {}, 'sha256', {});
    for idx_file = 1:numel(files)
        [~, name, ext] = fileparts(files{idx_file});
        inputs(idx_file).name = [name ext];
        inputs(idx_file).path = strrep(files{idx_file}, [root filesep], '');
        inputs(idx_file).sha256 = file_sha256(files{idx_file});
    end
    state.inputs.(dataset) = inputs;
    hashes = [hashes, {inputs.sha256}]; %#ok<AGROW>
end

% One short tag for the whole state, the same files always give the same one
list = [tempname '.txt'];
fid = fopen(list, 'w');
fprintf(fid, '%s\n', hashes{:});
fclose(fid);
tag = file_sha256(list);
delete(list);
state.tag = tag(1:8);
end


function bundle_id = newest_bundle(out_dir)
% The names start with the date, so they sort by age. An export that did not finish
% stays in .partial and is not looked at
bundle_id = '';
if ~isfolder(out_dir)
    return
end
listing = dir(out_dir);
names = {listing([listing.isdir]).name};
names = names(~cellfun(@isempty, regexp(names, '^\d{8}-\d{6}_[0-9a-f]{8}$', 'once')));
if ~isempty(names)
    names = sort(names);
    bundle_id = names{end};
end
end


function names = changed_names(current, recorded)
% Files whose hash differs, plus the ones that are only on one side
recorded_names = {recorded.name};
recorded_hashes = {recorded.sha256};
names = {};
for idx = 1:numel(current)
    match = strcmp(recorded_names, current(idx).name);
    if ~any(match) || ~strcmp(recorded_hashes{match}, current(idx).sha256)
        names{end + 1} = current(idx).name; %#ok<AGROW>
    end
end
names = [names, setdiff(recorded_names, {current.name})];
end
