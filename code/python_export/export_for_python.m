function bundle_path = export_for_python(varargin)
% Writes a reference bundle: what the Python port of the processing pipeline needs,
% on a computer that has neither MATLAB nor this repo. MATLAB is the reference, and
% this folder is the only thing that goes from here to the fitting code.
%
%   bundle_path = export_for_python                       % CS and LC11
%   bundle_path = export_for_python('datasets', {'CS'})
%   bundle_path = export_for_python('force', true)        % even if nothing changed
%
% A bundle is one folder in datasets/python_bundles, named by the date and by a hash
% of the MATLAB files and the data it comes from:
%
%   inputs/<dataset>/     bouts.parquet and signals.h5, where the pipeline starts
%   reference/<dataset>/  what each function returns for each entry of
%                         reference_configs below
%   matlab_source/        a copy of the .m files behind those results
%   CHANGES.diff          what changed in them since the previous bundle
%   thresholds.json       define_thresholds as it is now
%   manifest.json         the commit, the hashes, and how each reference file was made
%   README.md             how to read all of this
%
% It takes a few minutes per dataset, most of it in the contact censoring. inputs/
% is about 500 MB per dataset, so when the data has not changed its files are hard
% links to the ones of the previous bundle and take no space here.
%
% python_bundle_status says when a new bundle is needed. The bundle is built in
% .partial and moved at the end, so one that crashed never looks finished.
%
% Options
%   datasets  {'CS', 'LC11'}
%   bouts_id  'imm3_mob3_pc4'
%   out_dir   []     datasets/python_bundles if empty
%   force     false  write a bundle even when the newest one is up to date

opt = inputParser;
addParameter(opt, 'datasets', {'CS', 'LC11'}, @iscellstr);
addParameter(opt, 'bouts_id', 'imm3_mob3_pc4');
addParameter(opt, 'out_dir', []);
addParameter(opt, 'force', false);
parse(opt, varargin{:});

datasets = opt.Results.datasets;
bouts_id = opt.Results.bouts_id;

status = python_bundle_status('datasets', datasets, 'bouts_id', bouts_id, ...
    'out_dir', opt.Results.out_dir, 'verbose', false);
state = status.state;

if status.up_to_date && ~opt.Results.force
    fprintf('Nothing changed since %s, no new bundle.\n', status.bundle_id);
    bundle_path = status.bundle_path;
    return
end

out_dir = state.out_dir;
bundle_id = [char(datetime('now', 'Format', 'yyyyMMdd-HHmmss')) '_' state.tag];
bundle_path = fullfile(out_dir, bundle_id);
partial_root = fullfile(out_dir, '.partial');
if isfolder(partial_root)
    rmdir(partial_root, 's');
end
partial = fullfile(partial_root, bundle_id);
mkdir(partial);

thresholds = define_thresholds;
write_text(fullfile(partial, 'thresholds.json'), jsonencode(thresholds, 'PrettyPrint', true));

% The data and what the pipeline makes of it
inputs = struct();
reference = {};
for idx = 1:numel(datasets)
    dataset = datasets{idx};
    fprintf('%s: inputs\n', dataset);
    inputs.(dataset) = export_inputs(dataset, bouts_id, state, status, partial);
    fprintf('%s: reference\n', dataset);
    reference = [reference, export_reference(dataset, bouts_id, thresholds, partial)]; %#ok<AGROW>
end

% The code behind it
source_dir = fullfile(partial, 'matlab_source');
mkdir(source_dir);
for idx = 1:numel(state.sources)
    copyfile(state.sources(idx).full_path, source_dir);
end
write_changes(status, partial_root, bundle_id, out_dir, partial);

manifest.bundle_id = bundle_id;
manifest.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
manifest.matlab_release = version('-release');
manifest.previous_bundle = status.bundle_id;
manifest.freeze_ddm = git_info(state);
manifest.sources = rmfield(state.sources, 'full_path');
manifest.inputs = inputs;
manifest.reference = [reference{:}];

write_text(fullfile(partial, 'README.md'), readme_text(bundle_id));
manifest.files = list_files(partial);
write_text(fullfile(partial, 'manifest.json'), jsonencode(manifest, 'PrettyPrint', true));

movefile(partial, bundle_path);
rmdir(partial_root, 's');

if ~isempty(manifest.freeze_ddm.dirty_files)
    fprintf('Uncommitted changes in: %s\n', strjoin(manifest.freeze_ddm.dirty_files, ', '));
    fprintf('matlab_source has them, but the commit in the manifest does not.\n');
end
fprintf('Bundle written: %s\n', bundle_path);
end


function configs = reference_configs
% What is run for each dataset, in this order. from is the table a step starts from:
% 'bouts' is the table as it is in inputs, the others are the output of an earlier
% step. The arguments are all given, so the port does not depend on any default
entry = @(stage, name, from, args) struct('stage', stage, 'name', name, 'from', from, 'args', args);
parser = @(min_dur) struct('type', 'immobility', 'min_dur', min_dur, 'exclude_flies', true);
candidates = @(period, min_dur, contact) struct('period', period, 'min_dur', min_dur, 'contact_threshold', contact);
freezes = @(min_dur, contact, frozen) struct('min_dur', min_dur, 'contact_threshold', contact, ...
    'already_frozen', frozen, 'nloom', 2:20);
formatted = 'bouts_formatting/default';
reference = 'loom_evoked_freezes/dur30_contact70';
thresholds = define_thresholds;

configs = [ ...
    entry('bouts_formatting', 'default', 'bouts', struct()), ...
    entry('data_parser_new', 'dur12', formatted, parser(12)), ...
    entry('data_parser_new', 'dur30', formatted, parser(30)), ...
    entry('loom_evoked_bouts', 'loom_dur12_contact70', formatted, candidates('loom', 12, 70)), ...
    entry('loom_evoked_bouts', 'loom_dur30_contact70', formatted, candidates('loom', 30, 70)), ...
    entry('loom_evoked_bouts', 'loom_dur30_contact0', formatted, candidates('loom', 30, 0)), ...
    entry('loom_evoked_bouts', 'bsl_dur30_contact70', formatted, candidates('bsl', 30, 70)), ...
    entry('loom_evoked_freezes', 'dur12_contact70', formatted, freezes(12, 70, false)), ...
    entry('loom_evoked_freezes', 'dur30_contact70', formatted, freezes(30, 70, false)), ...
    entry('loom_evoked_freezes', 'dur30_contact0', formatted, freezes(30, 0, false)), ...
    entry('loom_evoked_freezes', 'dur30_contact70_frozen', formatted, freezes(30, 70, true)), ...
    entry('build_freeze_survival', 'landmark30', reference, ...
        struct('contact_threshold', 70, 'trunc_point', 30, 'landmark', 30, 'partial', false, 'guard', 0, 'verbose', false)), ...
    entry('build_freeze_survival', 'landmark60_partial', reference, ...
        struct('contact_threshold', 70, 'trunc_point', 30, 'landmark', 60, 'partial', true, 'guard', 5, 'verbose', false)), ...
    entry('extract_sm_from_bouts', 'motion_onsets', reference, ...
        struct('type', 'onsets', 'output_type', 'mat', 'window', [0 thresholds.sm_window], 'norm_factor', 10, 'cache', 'motion_cache')), ...
    entry('extract_sm_from_bouts', 'motion_pre_onset', reference, ...
        struct('type', 'onsets', 'output_type', 'mat', 'window', [-25 5], 'norm_factor', 1, 'cache', 'motion_cache')), ...
    entry('extract_sm_from_bouts', 'motion_onlyfreeze', reference, ...
        struct('type', 'onlyfreeze', 'output_type', 'mat', 'align', 'onset', 'norm_factor', 10, 'cache', 'motion_cache')), ...
    entry('extract_sm_from_bouts', 'mindist_onlyfreeze', reference, ...
        struct('type', 'onlyfreeze', 'output_type', 'mat', 'align', 'onset', 'norm_factor', 1, 'cache', 'mindist_cache'))];
end


function info = export_inputs(dataset, bouts_id, state, status, partial)
relative = fullfile('inputs', dataset);
dest = fullfile(partial, relative);
mkdir(dest);
files = {'bouts.parquet', 'signals.h5'};

info.source_files = state.inputs.(dataset);
info.bouts = strjoin({'inputs', dataset, files{1}}, '/');
info.signals = strjoin({'inputs', dataset, files{2}}, '/');

% Same data as in the previous bundle: link to its files
if ~isempty(status.manifest) && isfield(status.manifest.inputs, dataset)
    previous = status.manifest.inputs.(dataset);
    if isequal({previous.source_files.sha256}, {info.source_files.sha256})
        for idx = 1:numel(files)
            source = fullfile(status.bundle_path, relative, files{idx});
            [failed, out] = system(sprintf('ln "%s" "%s"', source, fullfile(dest, files{idx})));
            if failed
                error('export_for_python:link', 'Could not link %s: %s', source, out);
            end
        end
        info.n_bouts = previous.n_bouts;
        info.n_flies = previous.n_flies;
        info.n_frames = previous.n_frames;
        info.same_as_previous = true;
        return
    end
end

paths = path_generator('bouts_id', bouts_id, 'dataset', dataset);
bouts = importdata(fullfile(paths.dataset, 'bouts.mat'));
parquetwrite(fullfile(dest, files{1}), bouts);

signals_file = fullfile(dest, files{2});
caches = {'motion_cache', 'mindist_cache', 'loom_cache'};
for idx = 1:numel(caches)
    cache = importdata(fullfile(paths.cache_path, [caches{idx} '.mat']));
    flies = cell2mat(cache.keys);
    % Rows are found by fly number, in Python as much as in the cache
    if ~isequal(flies, 1:numel(flies))
        error('export_for_python:flies', '%s of %s does not have flies 1 to %d', caches{idx}, dataset, numel(flies));
    end
    traces = cellfun(@(x) x(:)', cache.values, 'UniformOutput', false);
    if numel(unique(cellfun(@numel, traces))) > 1
        error('export_for_python:length', 'The flies of %s of %s differ in length', caches{idx}, dataset);
    end
    write_matrix(signals_file, ['/' caches{idx}], vertcat(traces{:}));
end
write_matrix(signals_file, '/fly', flies(:));

info.n_bouts = height(bouts);
info.n_flies = numel(flies);
info.n_frames = numel(traces{1});
info.same_as_previous = false;
end


function entries = export_reference(dataset, bouts_id, thresholds, partial)
paths = path_generator('bouts_id', bouts_id, 'dataset', dataset);
mkdir(fullfile(partial, 'reference', dataset));

results = containers.Map;
results('bouts') = importdata(fullfile(paths.dataset, 'bouts.mat'));

configs = reference_configs;
entries = cell(1, numel(configs));
for idx = 1:numel(configs)
    config = configs(idx);
    fprintf('  %s %s\n', config.stage, config.name);
    source = results(config.from);
    args = namedargs2cell(config.args);

    switch config.stage
        case 'bouts_formatting'
            result = bouts_formatting(source, thresholds);
            % Only the columns it writes, the rest is in inputs
            saved = result(:, {'id', 'onsets_loomwin', 'nloom_loomwin', 'le'});
        case 'data_parser_new'
            result = data_parser_new(source, args{:});
            saved = result;
        case 'loom_evoked_bouts'
            result = loom_evoked_bouts(source, args{:});
            saved = result;
        case 'loom_evoked_freezes'
            result = loom_evoked_freezes(source, args{:});
            saved = result;
        case 'build_freeze_survival'
            result = build_freeze_survival(source, args{:});
            saved = result;
        case 'extract_sm_from_bouts'
            result = extract_sm_from_bouts(source, args{:});
            saved = [];
    end
    results([config.stage '/' config.name]) = result;

    name = [config.stage '__' config.name];
    if istable(saved)
        file = strjoin({'reference', dataset, [name '.parquet']}, '/');
        parquetwrite(fullfile(partial, file), saved);
        shape = size(saved);
    else
        file = strjoin({'reference', dataset, [name '.h5']}, '/');
        write_matrix(fullfile(partial, file), '/values', result);
        write_matrix(fullfile(partial, file), '/id', source.id);
        shape = size(result);
    end

    entries{idx} = struct('dataset', dataset, 'stage', config.stage, 'name', config.name, ...
        'from', config.from, 'args', config.args, 'file', file, 'rows', shape(1), 'cols', shape(2));
end
end


function write_matrix(file, name, values)
% h5py shows the dimensions of a MATLAB array the other way round, so the transpose
% is what comes out as rows x columns in Python. A column vector is stored as 1-D.
% One chunk per row: one fly or one bout is read at a time
if iscolumn(values)
    h5create(file, name, numel(values), 'Datatype', 'double');
    h5write(file, name, values);
    return
end
stored = values.';
h5create(file, name, size(stored), 'Datatype', 'double', 'ChunkSize', [size(stored, 1) 1], ...
    'Deflate', 4, 'Shuffle', true);
h5write(file, name, stored);
end


function write_changes(status, partial_root, bundle_id, out_dir, partial)
changes = fullfile(partial, 'CHANGES.diff');
if isempty(status.bundle_id)
    write_text(changes, 'First bundle, there is nothing to compare it with.');
    return
end
% diff exits with 1 when the files differ, which is not a failure
new_source = fullfile(strrep(partial_root, [out_dir filesep], ''), bundle_id, 'matlab_source');
[failed, out] = system(sprintf('cd "%s" && diff -ruN "%s" "%s" > "%s"', out_dir, ...
    fullfile(status.bundle_id, 'matlab_source'), new_source, changes));
if failed > 1
    error('export_for_python:diff', 'diff failed: %s', out);
end
end


function info = git_info(state)
[~, commit] = system(sprintf('git -C "%s" rev-parse HEAD', state.root));
info.commit = strtrim(commit);

% Only the files of the pipeline, the rest of the repo does not enter the bundle
listed = sprintf(' "%s"', state.sources.path);
[~, out] = system(sprintf('git -C "%s" status --porcelain --%s', state.root, listed));
lines = splitlines(out)';
lines = lines(~cellfun(@isempty, lines));
info.dirty_files = cellfun(@(x) x(4:end), lines, 'UniformOutput', false);
end


function files = list_files(folder)
% Every file with its hash, so that a copy can be checked at the other end
listing = dir(fullfile(folder, '**', '*'));
listing = listing(~[listing.isdir]);
files = struct('path', {}, 'bytes', {}, 'sha256', {});
for idx = 1:numel(listing)
    full_path = fullfile(listing(idx).folder, listing(idx).name);
    files(idx).path = strrep(full_path, [folder filesep], '');
    files(idx).bytes = listing(idx).bytes;
    files(idx).sha256 = file_sha256(full_path);
end
end


function write_text(file, text)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', text);
fclose(fid);
end


function text = readme_text(bundle_id)
lines = {
    ['# Reference bundle ' bundle_id]
    ''
    'Written by `export_for_python.m` in freeze_ddm. MATLAB is the reference: the Python'
    'port of the processing pipeline has to reproduce everything in `reference/` from'
    'what is in `inputs/`. Do not edit this folder.'
    ''
    '## What is here'
    ''
    '- `inputs/<dataset>/bouts.parquet`: the bouts table as it is saved, before `bouts_formatting`.'
    '- `inputs/<dataset>/signals.h5`: `motion_cache`, `mindist_cache` and `loom_cache`, each flies x frames, and `fly`.'
    '- `reference/<dataset>/`: one file per step, listed in `manifest.json` under `reference`.'
    '- `matlab_source/`: the code that made these results. `CHANGES.diff`: what changed since the previous bundle.'
    '- `thresholds.json`: `define_thresholds`. Read the constants from here rather than copying them.'
    '- `manifest.json`: for each reference file its `stage` (the MATLAB function), `args`, `from` (the step whose output'
    '  it starts from, or `bouts` for the table in `inputs`) and shape. `files` has a hash for every file, to check a copy.'
    ''
    '## Reading it'
    ''
    'Needs pandas, pyarrow and h5py.'
    ''
    '```python'
    'import h5py, pandas as pd'
    'bouts = pd.read_parquet("inputs/CS/bouts.parquet")'
    'with h5py.File("inputs/CS/signals.h5") as f:'
    '    motion = f["motion_cache"][fly - 1]        # one fly, all frames'
    'with h5py.File("reference/CS/extract_sm_from_bouts__motion_onsets.h5") as f:'
    '    values, ids = f["values"][:], f["id"][:]   # bouts x samples, and the id of each row'
    '```'
    ''
    '## Conventions'
    ''
    '- Frame numbers in the tables (`onsets`, `ends`) are MATLAB ones, starting at 1. Keep them, and subtract 1 only'
    '  when indexing: frame `onsets` of fly `fly` is `signals[fly - 1, onsets - 1]`.'
    '- A freeze covers frames `onsets` to `ends - 1`.'
    '- `id` is set by `bouts_formatting` and is the row key: match rows on it, not on their position.'
    '- `impose_contact_threshold` cannot be run twice on a table, and MATLAB keeps a note of it in'
    '  `Properties.UserData`, which is not in the parquet files. The port needs its own record of it.'
    ''
    '## Comparing'
    ''
    'The set of `id`, the integer columns and the logical columns have to match exactly, and the rest within about'
    '1e-9. NaN has to match NaN. Compare step by step in the order of `reference` in the manifest, so that a difference'
    'points at the function it comes from.'
    };
text = strjoin(lines', newline);
end
