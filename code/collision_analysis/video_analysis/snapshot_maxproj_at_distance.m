% lc11_maxproj_at_distance.m
% For every focal fly of the LC11 (006--lc11) or CS (004--social_ddm)
% experiment, picks N_FRAMES frames where dist_min is (about) TARGET_DIST,
% crops them around the focal fly from the original video and stacks them
% into a max projection. Each fly gets one figure: the frames on top, the
% max projection below. DATASET picks the experiment.
%
% - dist_min comes from the local dataset_resolved csvs, in the project's
%   distance units (mm x 50/3, the same as the contact threshold of 70):
%   80 = 4.8 mm = ~111 px of an LC11 video (0.04315 mm/px), 80 px of a CS
%   video (0.06 mm/px). The crop is CROP_MM wide in both, so the figures
%   show the same area (300 px in LC11, 216 px in CS).
% - The videos stay on the lab computer (VIDEO_HOST). For each fly a single
%   ssh call runs ffmpeg there: it seeks to the chosen frames, crops them and
%   sends back one small png strip, so no video is copied.
% - The flies are dark on a light background, so the crops are inverted
%   before the max projection (flies bright on dark). Set INVERT = false for
%   the max projection of the raw grey levels.
% - Video frame of row r (0-based) of a dataset_resolved csv:
%   LC11: window_start + r, window_start from _metadata/index.csv.
%   CS:   offset + r, the offset found per recording by matching the focal
%         positions to the five-fly <video>.trajectories.csv (one row per
%         video frame) and cached in META_DIR/cs_video_offsets.csv.
%   ffmpeg is sought to frame/60 s exactly: it snaps to the nearest frame,
%   checked against a full decode (a half-frame earlier time can return the
%   previous frame). Checked on LC11 (4 flies) and CS: the tracked position
%   matches the fly in the video at offset 0, and the flies are ~4.8 mm
%   apart at 80.
% - With OVERLAY_PC the pixel-change window is drawn: the 72x72 px patch
%   (cyan) centred on the mean of the last 6 valid centroids (current frame
%   included) and the pixels inside it that are counted (yellow).
%   LC11: the 30 px circle of _code/pixel_change/pixel_change.py ("classic",
%   the `pixelchange` column). CS: Mirjam's hand-drawn polygon (her Bonsai
%   workflow, POLYGON in pixel_change.py); `pixelchange` of CS comes from her
%   files. Both reproduce the stored pixelchange when recomputed from the
%   video at that centre (LC11 exact, CS exact on 23/24 frames). Each frame's
%   window sits at its own smoothed centroid, so the max projection carries
%   one outline per frame. The patch is 72 px of the video in both, so it
%   covers 3.1 mm in LC11 and 4.3 mm in CS.
% - CS: 324 of the 983 flies have no video on the lab computer (no raw or
%   aligned video in their recording folder); they are skipped.
%
% Requires: ssh key access to VIDEO_HOST, ffmpeg on VIDEO_HOST,
%           Image Processing Toolbox.

% --- CONFIGURATION ---
DATASET       = 'CS'; % 'LC11' or 'CS'
TARGET_DIST   = 70;     % dist_min value (project units, mm x 50/3)
EPSILON       = 1.0;    % frames with |dist_min - TARGET_DIST| < EPSILON
N_FRAMES      = 5;      % frames per fly
MIN_GAP       = 300;     % min frames between chosen frames (1 s, distinct encounters)
CROP_MM       = 300 * 0.04315;  % crop width in mm (= 300 px of an LC11 video)
INVERT        = true;   % invert grey levels before the max projection
FPS           = 60;
FLY_SUBSET    = [randi(990, 50, 1)];    % focal fly IDs to process; [] = all flies
OVERWRITE     = false;

OVERLAY_PC    = true;   % draw the pixel-change window
PC.half       = 36;     % patch is 2*half x 2*half px (72x72)
PC.radius     = 30;     % LC11 circular mask: pixels within 30 px are counted
PC.smooth     = 6;      % centroid = mean of the last 6 valid centroids
FIG_FORMATS   = {'png'};    % add 'pdf' for a vector copy

VIDEO_HOST    = '100.108.236.33';
% ---------------------

ds = dataset_config(DATASET);
PC.shape = ds.pc_shape;
paths    = path_generator('dataset', DATASET);
OUT_DIR  = fullfile(paths.fig, 'collision_analysis', 'video_analysis', DATASET, ...
    sprintf('maxproj_dist_%g', TARGET_DIST));
META_DIR = fullfile(paths.cache_path, 'video_metadata');
CROP_SIZE = 2 * round(CROP_MM / ds.mm_per_px / 2);     % even number of pixels

run_maxproj(ds, TARGET_DIST, EPSILON, N_FRAMES, MIN_GAP, CROP_SIZE, INVERT, FPS, ...
    FLY_SUBSET, OVERWRITE, VIDEO_HOST, OUT_DIR, META_DIR, OVERLAY_PC, PC, FIG_FORMATS);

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

function run_maxproj(ds, TARGET_DIST, EPSILON, N_FRAMES, MIN_GAP, CROP_SIZE, INVERT, FPS, ...
        FLY_SUBSET, OVERWRITE, VIDEO_HOST, OUT_DIR, META_DIR, OVERLAY_PC, PC, FIG_FORMATS)

half_crop = CROP_SIZE / 2;

% --- Recording metadata (fetched once from the video computer) ---
meta = load_video_metadata(ds, VIDEO_HOST, META_DIR);

% --- Focal flies: <experiment>.fly<N>.csv ---
listing = dir(fullfile(ds.resolved_dir, '*.fly*.csv'));
tok     = regexp({listing.name}, '^(.*)\.fly(\d+)\.csv$', 'tokens', 'once');
keep    = ~cellfun(@isempty, tok);
listing = listing(keep);
tok     = vertcat(tok{keep});
exp_ids = tok(:, 1);
fly_ids = str2double(tok(:, 2));
if ~isempty(FLY_SUBSET)
    sel = ismember(fly_ids, FLY_SUBSET);
    listing = listing(sel); exp_ids = exp_ids(sel); fly_ids = fly_ids(sel);
end
fprintf('%s: %d flies to process.\n', ds.name, numel(fly_ids));

if ~exist(OUT_DIR, 'dir'); mkdir(OUT_DIR); end
tmp_png = [tempname '.png'];

summary = cell(numel(fly_ids), 1);
for k = 1:numel(fly_ids)
    fly_id = fly_ids(k);
    try
        % --- Video, frame of row 0 and labels of this fly ---
        v = locate_video(ds, meta, listing(k).name, exp_ids{k});

        group_dir = fullfile(OUT_DIR, v.group);
        if ~exist(group_dir, 'dir'); mkdir(group_dir); end
        fig_base = fullfile(group_dir, sprintf('fly%d', fly_id));
        if ~OVERWRITE && exist([fig_base '.' FIG_FORMATS{1}], 'file')
            fprintf('fly %d: exists, skipped.\n', fly_id);
            continue;
        end

        % --- Candidate frames ---
        M = readtable(fullfile(listing(k).folder, listing(k).name), ...
            'Delimiter', ',', 'TreatAsMissing', 'NaN');
        cand = find(abs(M.dist_min - TARGET_DIST) < EPSILON & ...
            ~isnan(M.fly_x_mm) & ~isnan(M.fly_y_mm));
        rng(fly_id);                       % reproducible per fly
        rows = pick_spaced(cand, N_FRAMES, MIN_GAP);
        if isempty(rows)
            fprintf('fly %d: no frame at dist_min %g.\n', fly_id, TARGET_DIST);
            continue;
        end

        if isnan(v.frame0)                 % CS: offset from the tracking file
            v.frame0 = cs_frame_offset(v, M, ds, VIDEO_HOST, META_DIR);
        end
        src_frames = v.frame0 + M.frame(rows);                   % 0-based
        cx = round(M.fly_x_mm(rows) / ds.mm_per_px);             % 0-based pixels
        cy = round(M.fly_y_mm(rows) / ds.mm_per_px);

        % --- One ssh + ffmpeg call: seek, crop, hstack ---
        cmd = build_ffmpeg_cmd(v.video_path, src_frames, cx, cy, half_crop, FPS);
        [status, msg] = system(sprintf('ssh -o BatchMode=yes %s "%s" > "%s"', ...
            VIDEO_HOST, cmd, tmp_png));
        if status ~= 0; error('ssh/ffmpeg failed: %s', msg); end
        strip = imread(tmp_png);
        if size(strip, 3) > 1; strip = strip(:, :, 1); end

        n = numel(rows);
        crops = reshape(strip, CROP_SIZE, CROP_SIZE, n);   % hstack [H, W*n] -> [H, W, n]
        proj_in = crops;
        if INVERT; proj_in = 255 - proj_in; end
        max_proj = normalize_minmax(max(proj_in, [], 3));

        % --- Pixel-change window: smoothed centroid, 0-based crop coords ---
        % (crop pixel 0 is source pixel round(cx) - half_crop)
        u = nan(n, 2);
        if OVERLAY_PC
            x_px = M.fly_x_mm / ds.mm_per_px;
            y_px = M.fly_y_mm / ds.mm_per_px;
            valid = find(~isnan(x_px) & ~isnan(y_px));
            for i = 1:n
                last = valid(valid <= rows(i));
                last = last(max(1, end - PC.smooth + 1):end);
                u(i, :) = [mean(x_px(last)) - cx(i), mean(y_px(last)) - cy(i)] + half_crop;
            end
        end

        % --- One figure per fly ---
        info.title = sprintf('fly %d  |  %s  |  %s  |  dist\\_min \\approx %g (%.1f mm)', ...
            fly_id, v.label, v.mix, TARGET_DIST, TARGET_DIST * 3 / 50);
        info.subtitle = strrep(v.video_name, '_', '\_');
        info.t = src_frames / FPS;     % s since the start of the video (frame 0)
        info.dist = M.dist_min(rows);
        info.mm_per_px = ds.mm_per_px;
        info.invert = INVERT;
        fh = fly_figure(crops, max_proj, u, OVERLAY_PC, PC, info);
        for f = 1:numel(FIG_FORMATS)
            if strcmp(FIG_FORMATS{f}, 'pdf')
                exportgraphics(fh, [fig_base '.pdf'], 'ContentType', 'vector');
            else
                exportgraphics(fh, [fig_base '.' FIG_FORMATS{f}], 'Resolution', 200);
            end
        end
        close(fh);

        summary{k} = table(fly_id, {v.video_name}, {v.group}, numel(cand), n, ...
            {mat2str(M.frame(rows)')}, {mat2str(src_frames')}, {mat2str(M.dist_min(rows)', 4)}, ...
            'VariableNames', {'fly', 'video_id', 'group', 'n_candidates', 'n_frames', ...
            'rows', 'video_frames', 'dist_min'});
        fprintf('fly %d (%s): %d frames from %d candidates.\n', fly_id, v.group, n, numel(cand));

    catch ME
        fprintf('fly %d: skipped: %s\n', fly_id, ME.message);
        if exist('fh', 'var') && isgraphics(fh); close(fh); end
    end
end
if exist(tmp_png, 'file'); delete(tmp_png); end

% --- Frames used, appended to the summary of earlier runs ---
summary = vertcat(summary{:});
if ~isempty(summary)
    sum_path = fullfile(OUT_DIR, 'frames_used.csv');
    if exist(sum_path, 'file')
        old = readtable(sum_path, 'Delimiter', ',', 'TextType', 'char');
        if ismember('genotype', old.Properties.VariableNames)   % files written before CS was added
            old = renamevars(old, 'genotype', 'group');
        end
        old = old(~ismember(old.fly, summary.fly), :);
        summary = [old; summary];
    end
    writetable(sortrows(summary, 'fly'), sum_path);
end
fprintf('Done: %s\n', OUT_DIR);
end

% ---------------------------------------------------------

function v = locate_video(ds, meta, csv_name, exp_id)
% Video path, video frame of row 0 (NaN for CS: found later from the
% tracking), output group and figure labels of one focal fly.
switch ds.name
    case 'LC11'
        mi = find(strcmp(meta.video_id, exp_id), 1);
        if isempty(mi); error('video_id not in the remote index'); end
        v.video_path = sprintf('%s/%s/%s.avi', ds.video_root, ...
            strrep(meta.folder{mi}, '\', '/'), exp_id);
        v.video_name = exp_id;
        v.frame0 = meta.window_start(mi);
        if contains(exp_id, 'LC11TNT'); v.group = 'LC11TNT'; else; v.group = 'EmptyTNT'; end
        v.label = v.group;
        v.mix = strtok(meta.folder{mi}, '\');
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
        v.group = meta.distance{mi};                  % loom: 25cm or 50cm
        v.label = sprintf('CS, %s loom', meta.distance{mi});
        v.mix = meta.condition{mi};
end
end

% ---------------------------------------------------------

function frame0 = cs_frame_offset(v, M, ds, host, meta_dir)
% Video frame of row 0 for a CS recording: the offset at which the focal
% positions of dataset_resolved (0.01 mm, i.e. 0.17 px) match one fly of the
% five-fly <video>.trajectories.csv (one row per video frame, pixels).
cache = fullfile(meta_dir, 'cs_video_offsets.csv');
if exist(cache, 'file')
    C = readtable(cache, 'Delimiter', ',', 'TextType', 'char');
    hit = find(strcmp(C.folder, v.folder), 1);
    if ~isempty(hit); frame0 = C.offset(hit); return; end
end
tmp = [tempname '.csv'];
remote = sprintf('%s/%s/%s.trajectories.csv', ds.video_root, v.folder, v.video_name);
status = system(sprintf('scp -q -o BatchMode=yes "%s:%s" "%s"', host, remote, tmp));
if status ~= 0; error('no trajectories.csv for %s', v.folder); end
T = readmatrix(tmp, 'NumHeaderLines', 1);
delete(tmp);

x = M.fly_x_mm / ds.mm_per_px;
y = M.fly_y_mm / ds.mm_per_px;
rows = find(~isnan(x) & ~isnan(y));
rows = rows(round(linspace(1, numel(rows), min(300, numel(rows)))));
max_off = size(T, 1) - height(M);
best = [-1, 0, 0];                                % [match fraction, offset, fly]
for f = 1:size(T, 2) / 2
    for o = 0:max_off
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

% ---------------------------------------------------------

function fh = fly_figure(crops, max_proj, u, overlay, PC, info)
% Top row: the frames (raw grey levels), each with its pixel-change window.
% Below: the max projection with every frame's window and a 1 mm scale bar.
n  = size(crops, 3);
S  = size(crops, 1);
fh = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [100 100 1000 760]);
tl = tiledlayout(fh, 3, 5, 'TileSpacing', 'tight', 'Padding', 'compact');
title(tl, {info.title, ['\fontsize{8}\color[rgb]{0.4,0.4,0.4}\rm' info.subtitle], ''}, ...
    'FontSize', 12, 'FontWeight', 'bold');

for i = 1:n
    ax = nexttile(tl, i);
    imshow(crops(:, :, i), 'Parent', ax);
    hold(ax, 'on');
    if overlay; draw_window(ax, u(i, :), PC, 1); end
    title(ax, sprintf('t = %.1f s (video),  dist = %.1f', info.t(i), info.dist(i)), ...
        'FontSize', 8, 'FontWeight', 'normal');
end

ax = nexttile(tl, 7, [2 3]);
imshow(max_proj, 'Parent', ax);
hold(ax, 'on');
if overlay
    for i = 1:n; draw_window(ax, u(i, :), PC, 0.75); end
end
bar_px = 1 / info.mm_per_px;                    % 1 mm
m = round(S / 20);                              % margin
plot(ax, S - m - [bar_px 0], [S S] - m, 'w-', 'LineWidth', 3);
text(ax, S - m - bar_px / 2, S - m - 10 * S / 300, '1 mm', 'Color', 'w', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
if info.invert; lab = 'max projection (inverted)'; else; lab = 'max projection'; end
title(ax, sprintf('%s of %d frames', lab, n), 'FontSize', 10, 'FontWeight', 'normal');
if overlay
    if strcmp(PC.shape, 'circle')
        mask_lab = sprintf('counted pixels (r = %d px)', PC.radius);
    else
        mask_lab = 'counted pixels (Mirjam''s polygon)';
    end
    plot(ax, nan, nan, '-', 'Color', [0 0.8 1]);
    plot(ax, nan, nan, '-', 'Color', [1 0.86 0]);
    legend(ax, {sprintf('pixel-change patch (%d px)', 2 * PC.half), mask_lab}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', ...
        'TextColor', 'k', 'FontSize', 8, 'AutoUpdate', 'off');
end
end

% ---------------------------------------------------------

function draw_window(ax, c, PC, lw)
% c: smoothed centroid, 0-based pixel coordinates (image pixel p is drawn
% at p + 1). Patch pixels: -half <= p - c < half (warpAffine puts c at
% pixel half). Counted pixels: |p - c| <= radius (circle), or inside the
% polygon, whose vertices are patch pixels (pixel v of the patch is
% video pixel c + v - half).
p0 = ceil(c - PC.half);                         % first patch pixel, 0-based
p1 = ceil(c + PC.half) - 1;                     % last patch pixel
x  = [p0(1) p1(1) + 1] + 0.5;                   % pixel edges, display coords
y  = [p0(2) p1(2) + 1] + 0.5;
plot(ax, x([1 2 2 1 1]), y([1 1 2 2 1]), '-', 'Color', [0 0.8 1], 'LineWidth', lw);
if strcmp(PC.shape, 'circle')
    a = linspace(0, 2 * pi, 200);
    px = c(1) + 1 + PC.radius * cos(a);
    py = c(2) + 1 + PC.radius * sin(a);
else
    P = mirjam_polygon();
    px = c(1) + P([1:end 1], 1) - PC.half + 1;
    py = c(2) + P([1:end 1], 2) - PC.half + 1;
end
plot(ax, px, py, '-', 'Color', [1 0.86 0], 'LineWidth', lw);
end

% ---------------------------------------------------------

function P = mirjam_polygon()
% Mirjam's hand-drawn pixel-change mask (Bonsai), x y in the 72x72 patch
% (POLYGON in _code/pixel_change/pixel_change.py).
P = [14 56; 10 50; 7 36; 8 29; 10 23; 24 9; 37 7; 49 9; 61 19; 65 30; ...
     66 43; 61 54; 50 64; 33 66; 17 59];
end

% ---------------------------------------------------------

function meta = load_video_metadata(ds, host, meta_dir)
% LC11: flies_index.csv (folder of each recording) and _metadata/index.csv
% (window_start). CS: flies_index.csv and the list of its videos. Copied
% once from the video computer.
if ~exist(meta_dir, 'dir'); mkdir(meta_dir); end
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
        status = system(sprintf('scp -q -o BatchMode=yes "%s:%s/%s" "%s"', ...
            host, ds.video_root, files{i}, local{i}));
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
        % Original videos (not the *.w_led.avi copies), relative to the root
        avi_list = fullfile(meta_dir, 'cs_avi_list.txt');
        if ~exist(avi_list, 'file')
            root_win = strrep(ds.video_root, '/', '\');
            status = system(sprintf('ssh -o BatchMode=yes %s "dir /s /b %s\\*.avi" > "%s"', ...
                host, root_win, avi_list));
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

% ---------------------------------------------------------

function rows = pick_spaced(cand, n, min_gap)
% Up to n random candidates, at least min_gap frames apart.
rows = [];
for c = cand(randperm(numel(cand)))'
    if all(abs(rows - c) >= min_gap)
        rows(end+1, 1) = c; %#ok<AGROW>
        if numel(rows) == n; break; end
    end
end
rows = sort(rows);
end

% ---------------------------------------------------------

function cmd = build_ffmpeg_cmd(video_path, frames, cx, cy, half_crop, fps)
% Every frame is a separate input with its own fast seek. Each is padded with
% white by half_crop (so crops at the arena edge stay square and the padding
% is 0 after inversion) and cropped CROP_SIZE x CROP_SIZE around the fly:
% pixel cx of the frame is at cx + half_crop after padding, so the crop
% starts at cx. The crops are put side by side and written as one png to stdout.
n = numel(frames);
inputs = '';
filt   = '';
labels = '';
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

% ---------------------------------------------------------

function out = normalize_minmax(img)
    img_d = double(img);
    mn = min(img_d(:));
    mx = max(img_d(:));
    if mx > mn
        out = uint8(255 * (img_d - mn) / (mx - mn));
    else
        out = uint8(img_d);
    end
end
