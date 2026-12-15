% snapshots_freeze_break.m
% Snapshot of the moment each loom-evoked freeze of a focal fly ends (break)
% or is cut (censored), to see where the other flies are at that moment. One
% figure per fly, one panel per freeze in loom order. DATASET picks the
% experiment: 'CS' (004--social_ddm) or 'LC11' (006--lc11).
%
% - The freezes are those of loom_evoked_freezes (bouts table of DATASET,
%   min_dur MIN_DUR, contact censoring at CONTACT_THRESHOLD, looms NLOOM).
%   The snapshot is the frame at row `ends` of dataset_resolved (bouts table
%   convention: `onsets` is the first frozen row, `ends` the first row after
%   the freeze as observed, MATLAB indexing):
%     break    the first frame the fly moves again
%     contact  the first frame the nearest fly is closer than the threshold
%              (impose_contact_threshold cuts the freeze there)
%     cap      the frame the freeze reached the end of the loom cycle
%              (obs_cap, 630 frames); the fly is still frozen
%     end      the freeze ran into the end of the recording
%   Durations and dist_min of each snapshot are in snapshots.csv.
% - Each panel is a CROP_MM crop of the original video around the focal fly
%   (+), in the tile of its loom (5 x 4 grid, loom 7 = row 2, column 2, the
%   same size for every fly), framed in the colour of its outcome (Set2:
%   green break, orange contact, blue cap, grey end), with a dashed circle
%   in the contact colour at the contact threshold (CONTACT_THRESHOLD in
%   dist_min units, mm x 50/3: CS video pixels, ~97 px of an LC11 video at
%   70) and, in yellow, the pixels the pixel change counts, in the 72x72 px
%   patch centred on the mean of the last 6 valid centroids (current frame
%   included):
%     CS    Mirjam's hand-drawn polygon (her Bonsai workflow; reproduced
%           exactly from the video on 23/24 frames)
%     LC11  the 30 px circle of _code/pixel_change/pixel_change.py (the
%           `pixelchange` column, reproduced exactly)
%   At a break it is the window whose count stopped being 0.
% - Videos: original .avi on the lab computer (VIDEO_HOST). Video frame of
%   MATLAB row r = frame0 + r - 1:
%     CS    frame0 = offset per recording, found by matching the focal
%           positions to <video>.trajectories.csv and cached in
%           datasets/CS/caches/video_metadata/cs_video_offsets.csv (shared
%           with snapshot_maxproj_at_distance.m). 324 of the 983 CS flies
%           have no video there; they are skipped.
%     LC11  frame0 = window_start of _metadata/index.csv.
% - Positions are fly_x_mm / mm_per_px (CS 0.06, LC11 0.04315). Note that the
%   CS and LC11 mm calibrations differ by ~21% and CS rigs by up to ~10%
%   among themselves.
% - Figures go to <fig>/collision_analysis/video_analysis/<DATASET>/
%   freeze_break_snapshots_contact<threshold>/<group>/flyN.png, group = loom
%   distance (CS: 25cm / 50cm) or genotype (LC11: LC11TNT / EmptyTNT).
%
% Requires: ssh key access to VIDEO_HOST, ffmpeg on VIDEO_HOST,
%           Image Processing Toolbox.

% --- CONFIGURATION ---
DATASET           = 'LC11';   % 'CS' or 'LC11'
MIN_DUR           = 30;     % frames, shortest freeze (as in the duration analyses)
CONTACT_THRESHOLD = 70;     % dist_min units: a nearer fly cuts the freeze
NLOOM             = 2:20;   % looms kept (loom_evoked_freezes default)
ALREADY_FROZEN    = false;  % true keeps looms that found the fly already frozen
CROP_MM           = 20;     % crop width in mm
N_COLS            = 5;      % panels per row
FLY_SUBSET        = [];     % fly IDs of DATASET; [] = every fly with loom-evoked freezes
OVERWRITE         = true;
FIG_FORMATS       = {'png'};    % add 'pdf' for a vector copy
FPS               = 60;
PC.half           = 36;     % pixel-change patch is 2*half x 2*half px (72x72)
PC.radius         = 30;     % LC11 circular mask: pixels within 30 px are counted
PC.smooth         = 6;      % pixel-change centre: mean of the last 6 valid centroids
VIDEO_HOST        = '100.108.236.33';
% ---------------------

ds = dataset_config(DATASET);
PC.shape = ds.pc_shape;

% --- Loom-evoked freezes, with their censoring ---
bouts = loom_evoked_data('dataset', DATASET);
freezes = loom_evoked_freezes(bouts, 'min_dur', MIN_DUR, 'contact_threshold', CONTACT_THRESHOLD, ...
    'nloom', NLOOM, 'already_frozen', ALREADY_FROZEN);
outcome = repmat({'break'}, height(freezes), 1);
outcome(freezes.is_censored & ~freezes.censored_contacts & ~freezes.censored_loom) = {'end'};
outcome(freezes.censored_loom) = {'cap'};
outcome(freezes.censored_contacts) = {'contact'};
freezes.outcome = outcome;
fprintf('%s: %d loom-evoked freezes from %d flies: %d breaks, %d contact, %d cap, %d end of recording.\n', ...
    DATASET, height(freezes), numel(unique(freezes.fly)), sum(strcmp(outcome, 'break')), ...
    sum(strcmp(outcome, 'contact')), sum(strcmp(outcome, 'cap')), sum(strcmp(outcome, 'end')));

paths    = path_generator('dataset', DATASET);
OUT_DIR  = fullfile(paths.fig, 'collision_analysis', 'video_analysis', DATASET, ...
    sprintf('freeze_break_snapshots_contact%g', CONTACT_THRESHOLD));
META_DIR = fullfile(paths.cache_path, 'video_metadata');
CROP_SIZE = 2 * round(CROP_MM / ds.mm_per_px / 2);

run_snapshots(ds, freezes, FLY_SUBSET, OVERWRITE, FIG_FORMATS, CROP_SIZE, N_COLS, FPS, ...
    CONTACT_THRESHOLD, PC, VIDEO_HOST, OUT_DIR, META_DIR);

% =========================================================

function ds = dataset_config(name)
switch name
    case 'LC11'
        ds.name         = 'LC11';
        ds.video_root   = 'E:/unprocessed_experimental_data/006--lc11';
        ds.resolved_dir = '/Users/marcocolnaghi/experimental_data/006--lc11/dataset_resolved';
        ds.mm_per_px    = 0.04315;
        ds.pc_shape     = 'circle';
    case 'CS'
        ds.name         = 'CS';
        ds.video_root   = 'E:/unprocessed_experimental_data/004--social_ddm';
        ds.resolved_dir = '/Users/marcocolnaghi/experimental_data/004--social_ddm/dataset_resolved';
        ds.mm_per_px    = 0.06;
        ds.pc_shape     = 'polygon';
    otherwise
        error('DATASET must be ''LC11'' or ''CS''.');
end
end

% ---------------------------------------------------------

function run_snapshots(ds, freezes, FLY_SUBSET, OVERWRITE, FIG_FORMATS, CROP_SIZE, N_COLS, FPS, ...
        CONTACT_THRESHOLD, PC, VIDEO_HOST, OUT_DIR, META_DIR)

half_crop = CROP_SIZE / 2;
MM_PER_PX = ds.mm_per_px;
meta = load_video_metadata(ds, VIDEO_HOST, META_DIR);

fly_ids = unique(freezes.fly);
if ~isempty(FLY_SUBSET); fly_ids = intersect(fly_ids, FLY_SUBSET); end
fprintf('%d flies to process.\n', numel(fly_ids));
if ~exist(OUT_DIR, 'dir'); mkdir(OUT_DIR); end
tmp_png = [tempname '.png'];

summary = cell(numel(fly_ids), 1);
for k = 1:numel(fly_ids)
    fly_id = fly_ids(k);
    try
        f = dir(fullfile(ds.resolved_dir, sprintf('*.fly%d.csv', fly_id)));
        if numel(f) ~= 1; error('no dataset_resolved csv'); end
        exp_id = regexprep(f.name, '\.fly\d+\.csv$', '');
        v = locate_video(ds, meta, f.name, exp_id);

        group_dir = fullfile(OUT_DIR, v.group);
        if ~exist(group_dir, 'dir'); mkdir(group_dir); end
        fig_base = fullfile(group_dir, sprintf('fly%d', fly_id));
        if ~OVERWRITE && exist([fig_base '.' FIG_FORMATS{1}], 'file')
            fprintf('fly %d: exists, skipped.\n', fly_id);
            continue;
        end

        M = readtable(fullfile(f.folder, f.name), 'Delimiter', ',', 'TreatAsMissing', 'NaN');
        if isnan(v.frame0)                              % CS: offset from the tracking file
            v.frame0 = cs_frame_offset(v, M, ds.video_root, MM_PER_PX, VIDEO_HOST, META_DIR);
        end

        F = sortrows(freezes(freezes.fly == fly_id, :), 'onsets');
        rows = min(F.ends, height(M));                  % MATLAB row of the snapshot
        % focal position: that row, or the last tracked one before it
        x = M.fly_x_mm / MM_PER_PX;  y = M.fly_y_mm / MM_PER_PX;
        valid = find(~isnan(x) & ~isnan(y));
        pos_row = arrayfun(@(r) valid(find(valid <= r, 1, 'last')), rows);
        cx = round(x(pos_row));  cy = round(y(pos_row));
        src_frames = v.frame0 + rows - 1;               % 0-based video frame

        % --- One ssh + ffmpeg call per fly ---
        cmd = build_ffmpeg_cmd(v.video_path, src_frames, cx, cy, half_crop, FPS);
        % a dropped connection fails after ~1 min (keep-alive) instead of
        % hanging, and is tried once more
        ssh_cmd = sprintf('ssh -o BatchMode=yes -o ConnectTimeout=20 -o ServerAliveInterval=15 -o ServerAliveCountMax=4 %s "%s" > "%s"', VIDEO_HOST, cmd, tmp_png);
        [status, msg] = system(ssh_cmd);
        if status ~= 0; pause(10); [status, msg] = system(ssh_cmd); end
        if status ~= 0; error('ssh/ffmpeg failed: %s', msg); end
        strip = imread(tmp_png);
        if size(strip, 3) > 1; strip = strip(:, :, 1); end
        n = height(F);
        crops = reshape(strip, CROP_SIZE, CROP_SIZE, n);

        d = M.dist_min(rows);
        % focal centre and pixel-change centre (mean of the last 6 valid
        % centroids), 0-based crop coordinates
        u = [x(pos_row) - cx, y(pos_row) - cy] + half_crop;
        u_pc = nan(n, 2);
        for i = 1:n
            last = valid(valid <= rows(i));
            last = last(max(1, end - PC.smooth + 1):end);
            u_pc(i, :) = [mean(x(last)) - cx(i), mean(y(last)) - cy(i)] + half_crop;
        end

        info.title = sprintf('fly %d', fly_id);
        info.pc_centres = u_pc;
        info.contact_px = CONTACT_THRESHOLD * 3 / 50 / MM_PER_PX;   % dist units are mm x 50/3
        info.pc = PC;
        info.mm_per_px = MM_PER_PX;
        info.outcome = F.outcome;
        info.nloom = F.nloom;
        fh = snapshot_figure(crops, u, N_COLS, info);
        % print, not exportgraphics, which crops to the content and so would
        % give each fly a different size
        set(fh, 'PaperPositionMode', 'auto', 'PaperUnits', 'points', ...
            'PaperSize', fh.Position(3:4) * 72 / get(groot, 'ScreenPixelsPerInch'));
        for j = 1:numel(FIG_FORMATS)
            if strcmp(FIG_FORMATS{j}, 'pdf')
                print(fh, [fig_base '.pdf'], '-dpdf', '-vector');
            else
                print(fh, [fig_base '.' FIG_FORMATS{j}], ['-d' FIG_FORMATS{j}], '-r150');
            end
        end
        close(fh);

        summary{k} = table(repmat(fly_id, n, 1), repmat({v.video_name}, n, 1), repmat({v.group}, n, 1), ...
            F.nloom, F.onsets, F.ends, F.outcome, F.durations, F.duration_raw, rows - 1, src_frames, d, ...
            'VariableNames', {'fly', 'video_id', 'group', 'nloom', 'onset_row', 'end_row', 'outcome', ...
            'frames_observed', 'frames_full', 'snapshot_frame_resolved', 'snapshot_frame_video', 'dist_min'});
        fprintf('fly %d (%s): %d freezes.\n', fly_id, v.group, n);

    catch ME
        fprintf('fly %d: skipped: %s\n', fly_id, ME.message);
        if exist('fh', 'var') && isgraphics(fh); close(fh); end
    end
end
if exist(tmp_png, 'file'); delete(tmp_png); end

% --- One row per snapshot, appended to earlier runs ---
summary = vertcat(summary{:});
if ~isempty(summary)
    sum_path = fullfile(OUT_DIR, 'snapshots.csv');
    if exist(sum_path, 'file')
        old = readtable(sum_path, 'Delimiter', ',', 'TextType', 'char');
        if ismember('loom', old.Properties.VariableNames)   % files written before LC11 was added
            old = renamevars(old, 'loom', 'group');
        end
        old = old(~ismember(old.fly, summary.fly), :);
        summary = [old; summary];
    end
    writetable(sortrows(summary, {'fly', 'onset_row'}), sum_path);
end
fprintf('Done: %s\n', OUT_DIR);
end

% ---------------------------------------------------------

function fh = snapshot_figure(crops, u, n_cols, info)
% One tile per loom (n_looms tiles, row by row, so every figure has the same
% size and loom k is always in tile k), the freezes in the tiles of their
% looms: the frame, framed in the outcome colour, the focal centre, the
% contact-threshold circle, the pixel-change polygon and a 1 mm scale bar in
% the first freeze.
n_looms = 20;
n_rows = ceil(n_looms / n_cols);
S = size(crops, 1);
tile_px = 300;
fh = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', ...
    'Position', [100 100 tile_px * n_cols, tile_px * n_rows + 70]);
tl = tiledlayout(fh, n_rows, n_cols, 'TileSpacing', 'tight', 'Padding', 'tight');
title(tl, info.title, 'FontSize', 32, 'FontWeight', 'bold');
set2 = cbrewer2('Set2', 8);                          % pastel qualitative palette
col.break   = set2(1, :);                            % green
col.contact = set2(2, :);                            % orange, also the contact circle
col.cap     = set2(3, :);                            % blue
col.end     = set2(8, :);                            % grey
col.pc      = set2(6, :);                            % yellow, pixel-change polygon
a = linspace(0, 2 * pi, 200);
[~, first] = unique(info.nloom, 'stable');           % one freeze per loom
for i = first'
    ax = nexttile(tl, info.nloom(i));
    imshow(crops(:, :, i), 'Parent', ax);
    hold(ax, 'on');
    c = u(i, :) + 1;                                   % display coordinates
    plot(ax, c(1) + info.contact_px * cos(a), c(2) + info.contact_px * sin(a), '--', ...
        'Color', col.contact, 'LineWidth', 2);
    draw_pc_window(ax, info.pc_centres(i, :), info.pc, col.pc);
    plot(ax, c(1), c(2), '+', 'Color', 'w', 'MarkerSize', 6, 'LineWidth', 1);
    k = 3;                                             % inset, so the frame is not clipped
    rectangle(ax, 'Position', [0.5 + k, 0.5 + k, S - 2*k, S - 2*k], ...
        'EdgeColor', col.(info.outcome{i}), 'LineWidth', 5);
    if i == first(1)
        bar_px = 1 / info.mm_per_px;  m = round(S / 15);
        plot(ax, S - m - [bar_px 0], [S S] - m, 'w-', 'LineWidth', 3);
        text(ax, S - m - bar_px / 2, S - m - 8, '1 mm', 'Color', 'w', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
    end
end
end

% ---------------------------------------------------------

function draw_pc_window(ax, c, PC, colour)
% Counted pixels of the pixel change at smoothed centroid c (0-based pixels;
% image pixel p is drawn at p + 1): |p - c| <= radius (LC11 circle), or inside
% Mirjam's polygon (CS), whose vertices are pixels of the 72x72 patch, whose
% pixel 36 is the centroid, so patch pixel v is video pixel c + v - 36. As in
% snapshot_maxproj_at_distance.m.
if strcmp(PC.shape, 'circle')
    a = linspace(0, 2 * pi, 200);
    px = c(1) + 1 + PC.radius * cos(a);
    py = c(2) + 1 + PC.radius * sin(a);
else
    P = [14 56; 10 50; 7 36; 8 29; 10 23; 24 9; 37 7; 49 9; 61 19; 65 30; ...
         66 43; 61 54; 50 64; 33 66; 17 59];    % POLYGON in pixel_change.py
    px = c(1) + P([1:end 1], 1) - PC.half + 1;
    py = c(2) + P([1:end 1], 2) - PC.half + 1;
end
plot(ax, px, py, '-', 'Color', colour, 'LineWidth', 2);
end

% ---------------------------------------------------------
% Video lookup, as in snapshot_maxproj_at_distance.m

function meta = load_video_metadata(ds, host, meta_dir)
% LC11: flies_index.csv (folder of each recording) and _metadata/index.csv
% (window_start). CS: flies_index.csv and the list of its videos. Copied
% once from the video computer.
if ~exist(meta_dir, 'dir'); mkdir(meta_dir); end
ssh_opt = '-o BatchMode=yes -o ConnectTimeout=20 -o ServerAliveInterval=15 -o ServerAliveCountMax=4';
switch ds.name
    case 'LC11'
        files = {'flies_index.csv', '_metadata/index.csv'};
        local = {fullfile(meta_dir, 'flies_index.csv'), fullfile(meta_dir, 'index.csv')};
    case 'CS'
        files = {'flies_index.csv'};
        local = {fullfile(meta_dir, 'cs_flies_index.csv')};
end
for i = 1:numel(files)
    if ~exist(local{i}, 'file')
        status = system(sprintf('scp -q %s "%s:%s/%s" "%s"', ssh_opt, host, ds.video_root, files{i}, local{i}));
        if status ~= 0; error('Could not copy %s from %s.', files{i}, host); end
    end
end
opt = detectImportOptions(local{1}, 'Delimiter', ',', 'Encoding', 'UTF-8');
opt = setvartype(opt, opt.VariableNames, 'char');
fi  = readtable(local{1}, opt);
switch ds.name
    case 'LC11'
        opt = detectImportOptions(local{2}, 'Delimiter', ',');
        opt.SelectedVariableNames = {'video_id', 'window_start'};
        opt = setvartype(opt, 'video_id', 'char');
        idx = readtable(local{2}, opt);
        [~, ia, ib] = intersect(fi.video_id, idx.video_id, 'stable');
        meta.video_id     = fi.video_id(ia);
        meta.folder       = fi.folder(ia);
        meta.window_start = idx.window_start(ib);
    case 'CS'
        meta.fly_file  = fi.fly_file;
        meta.folder    = fi.folder;
        meta.distance  = fi.distance;
        meta.condition = fi.condition;
        % original videos (not the *.w_led.avi copies), relative to the root
        avi_list = fullfile(meta_dir, 'cs_avi_list.txt');
        if ~exist(avi_list, 'file')
            status = system(sprintf('ssh %s %s "dir /s /b %s\\*.avi" > "%s"', ...
                ssh_opt, host, strrep(ds.video_root, '/', '\'), avi_list));
            if status ~= 0; error('Could not list the CS videos on %s.', host); end
        end
        L = strtrim(splitlines(fileread(avi_list)));
        L = strrep(L(~cellfun(@isempty, L)), '\', '/');
        L = L(~endsWith(lower(L), '.w_led.avi'));
        rel = erase(L, [ds.video_root '/']);
        [meta.avi_folder, name, ext] = cellfun(@fileparts, rel, 'UniformOutput', false);
        meta.avi_path = strcat(meta.avi_folder, '/', name, ext);
end
end

function v = locate_video(ds, meta, csv_name, exp_id)
% Video path, video frame of row 1 (NaN for CS: found later from the
% tracking) and output group of one focal fly.
switch ds.name
    case 'LC11'
        mi = find(strcmp(meta.video_id, exp_id), 1);
        if isempty(mi); error('video_id not in the remote index'); end
        v.video_path = sprintf('%s/%s/%s.avi', ds.video_root, strrep(meta.folder{mi}, '\', '/'), exp_id);
        v.video_name = exp_id;
        v.frame0 = meta.window_start(mi);
        if contains(exp_id, 'LC11TNT'); v.group = 'LC11TNT'; else; v.group = 'EmptyTNT'; end
    case 'CS'
        mi = find(strcmp(meta.fly_file, csv_name), 1);
        if isempty(mi); error('not in the remote flies_index'); end
        folder = strrep(meta.folder{mi}, '\', '/');
        ai = find(strcmp(meta.avi_folder, folder), 1);
        if isempty(ai); error('no video on the lab computer for %s', folder); end
        v.video_path = sprintf('%s/%s', ds.video_root, meta.avi_path{ai});
        [~, v.video_name] = fileparts(meta.avi_path{ai});
        v.folder = folder;
        v.frame0 = NaN;
        v.group = meta.distance{mi};                    % loom: 25cm or 50cm
end
end

function frame0 = cs_frame_offset(v, M, root, mm_per_px, host, meta_dir)
% Video frame of row 1 (frame 0 of dataset_resolved): the offset at which the
% focal positions match one fly of <video>.trajectories.csv (one row per
% video frame, pixels). Cached per recording.
cache = fullfile(meta_dir, 'cs_video_offsets.csv');
if exist(cache, 'file')
    C = readtable(cache, 'Delimiter', ',', 'TextType', 'char');
    hit = find(strcmp(C.folder, v.folder), 1);
    if ~isempty(hit); frame0 = C.offset(hit); return; end
end
tmp = [tempname '.csv'];
remote = sprintf('%s/%s/%s.trajectories.csv', root, v.folder, v.video_name);
status = system(sprintf('scp -q -o BatchMode=yes -o ConnectTimeout=20 -o ServerAliveInterval=15 -o ServerAliveCountMax=4 "%s:%s" "%s"', host, remote, tmp));
if status ~= 0; error('no trajectories.csv for %s', v.folder); end
T = readmatrix(tmp, 'NumHeaderLines', 1);
delete(tmp);
x = M.fly_x_mm / mm_per_px;  y = M.fly_y_mm / mm_per_px;
rows = find(~isnan(x) & ~isnan(y));
rows = rows(round(linspace(1, numel(rows), min(300, numel(rows)))));
best = [-1, 0, 0];
for f = 1:size(T, 2) / 2
    for o = 0:(size(T, 1) - height(M))
        d = hypot(T(rows + o, 2*f - 1) - x(rows), T(rows + o, 2*f) - y(rows));
        frac = mean(d < 0.3);
        if frac > best(1); best = [frac, o, f]; end
    end
end
if best(1) < 0.9
    error('could not match the positions to %s.trajectories.csv (best %.0f%%)', v.video_name, 100 * best(1));
end
frame0 = best(2);
row = table({v.folder}, frame0, best(3), best(1), ...
    'VariableNames', {'folder', 'offset', 'tracking_fly', 'match_fraction'});
if exist(cache, 'file'); row = [C; row]; end
writetable(row, cache);
end

function cmd = build_ffmpeg_cmd(video_path, frames, cx, cy, half_crop, fps)
% One input per frame (fast seek to frame/fps, which lands on the exact
% frame), padded white and cropped around the fly, put side by side, one png
% to stdout.
n = numel(frames);
inputs = '';  filt = '';  labels = '';
for i = 1:n
    inputs = [inputs sprintf(' -ss %.6f -i \\"%s\\"', frames(i) / fps, video_path)]; %#ok<AGROW>
    filt   = [filt sprintf('[%d:v]format=gray,pad=iw+%d:ih+%d:%d:%d:color=white,crop=%d:%d:%d:%d[c%d];', ...
        i-1, 2*half_crop, 2*half_crop, half_crop, half_crop, ...
        2*half_crop, 2*half_crop, cx(i), cy(i), i-1)]; %#ok<AGROW>
    labels = [labels sprintf('[c%d]', i-1)]; %#ok<AGROW>
end
if n > 1
    filt = [filt labels sprintf('hstack=inputs=%d[out]', n)];
else
    filt = [filt(1:end-5) '[out]'];
end
cmd = sprintf(['ffmpeg -v error%s -filter_complex \\"%s\\" -map \\"[out]\\" ' ...
    '-frames:v 1 -f image2pipe -vcodec png -'], inputs, filt);
end
