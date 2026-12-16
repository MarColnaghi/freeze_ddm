% clips_freeze_break.m
% Short video clip around the moment each loom-evoked freeze of a CS fly ends
% (break) or is cut (censored): PRE_S seconds before to POST_S seconds after,
% cropped around the focal fly. The video companion of
% snapshots_freeze_break.m (same freezes, same event frame, same crop).
%
% - The freezes are those of loom_evoked_freezes (CS bouts table, min_dur
%   MIN_DUR, contact censoring at CONTACT_THRESHOLD, looms NLOOM). The event
%   frame is row `ends` of dataset_resolved (the first row after the freeze
%   as observed, MATLAB indexing):
%     break    the first frame the fly moves again
%     contact  the first frame the nearest fly is closer than the threshold
%     cap      the frame the freeze reached the end of the loom cycle
%     end      the freeze ran into the end of the recording (the clip is
%              shorter: the video ends)
% - Each clip is a CROP_MM square of the original video, fixed for the whole
%   clip and centred on the focal fly at the event frame (its frozen
%   position; at a break it walks out of the centre during the last POST_S
%   s). Outside the video is white. From the event frame on, a border in the
%   outcome colour (Set2: green break, orange contact, blue cap, grey end)
%   marks the event. H.264, CRF, no audio, FPS frames per second.
% - One file per freeze: <OUT_DIR>/<25cm|50cm>/fly<ID>_loom<NN>_<outcome>.mp4,
%   and one row per clip in clips.csv (event_index = 0-based frame of the
%   event in the clip; PRE_S * FPS unless the clip hit the video start).
%   jump_start = 1 when the fly jumped in the bout right before the freeze
%   (bouts table).
%   ~40-80 KB a clip at CROP_MM 20, ~3200 clips in all (~120-250 MB).
% - WRITE_CLIPS = false writes only clips.csv (with the video path of each
%   clip): the index the clip viewer (clip_viewer/server.py) streams the
%   clips from on demand, without storing them.
% - Videos: original .avi on the lab computer (VIDEO_HOST), frame = offset +
%   row - 1, offsets cached in datasets/CS/caches/video_metadata/
%   cs_video_offsets.csv (as in snapshots_freeze_break.m). Flies without a
%   video there are skipped.
%
% Requires: ssh key access to VIDEO_HOST, ffmpeg on VIDEO_HOST and locally
%           (/opt/homebrew/bin/ffmpeg, to make the mp4s seekable).

% --- CONFIGURATION ---
MIN_DUR           = 30;     % frames, shortest freeze (as in the duration analyses)
CONTACT_THRESHOLD = 70;     % dist_min units: a nearer fly cuts the freeze
NLOOM             = 2:20;   % looms kept (loom_evoked_freezes default)
ALREADY_FROZEN    = false;  % true keeps looms that found the fly already frozen
PRE_S             = 2;      % seconds before the event
POST_S            = 1;      % seconds after the event
CROP_MM           = 20;     % crop width in mm
CRF               = 18;     % x264 quality (18 near-lossless, 23 default: half the size)
BORDER_PX         = 4;      % event border width, pixels
WRITE_CLIPS       = false;  % false: only clips.csv, the index for clip_viewer/server.py
FLY_SUBSET        = [];     % CS fly IDs; [] = every fly with loom-evoked freezes
OVERWRITE         = false;
FPS               = 60;
MM_PER_PX         = 0.06;
VIDEO_HOST        = '100.108.236.33';
VIDEO_ROOT        = 'E:/unprocessed_experimental_data/004--social_ddm';
RESOLVED_DIR      = '/Users/marcocolnaghi/experimental_data/004--social_ddm/dataset_resolved';
LOCAL_FFMPEG      = '/opt/homebrew/bin/ffmpeg';
% ---------------------

% --- Loom-evoked freezes, with their censoring ---
bouts = loom_evoked_data('dataset', 'CS');
freezes = loom_evoked_freezes(bouts, 'min_dur', MIN_DUR, 'contact_threshold', CONTACT_THRESHOLD, ...
    'nloom', NLOOM, 'already_frozen', ALREADY_FROZEN);
outcome = repmat({'break'}, height(freezes), 1);
outcome(freezes.is_censored & ~freezes.censored_contacts & ~freezes.censored_loom) = {'end'};
outcome(freezes.censored_loom) = {'cap'};
outcome(freezes.censored_contacts) = {'contact'};
freezes.outcome = outcome;
fprintf('%d loom-evoked freezes from %d flies: %d breaks, %d contact, %d cap, %d end of recording.\n', ...
    height(freezes), numel(unique(freezes.fly)), sum(strcmp(outcome, 'break')), ...
    sum(strcmp(outcome, 'contact')), sum(strcmp(outcome, 'cap')), sum(strcmp(outcome, 'end')));

paths    = path_generator('dataset', 'CS');
OUT_DIR  = fullfile(paths.fig, 'collision_analysis', 'video_analysis', 'CS', ...
    sprintf('freeze_break_clips_contact%g', CONTACT_THRESHOLD));
META_DIR = fullfile(paths.cache_path, 'video_metadata');

opt.crop_size = 2 * round(CROP_MM / MM_PER_PX / 2);
opt.pre = round(PRE_S * FPS);  opt.post = round(POST_S * FPS);
opt.crf = CRF;  opt.border = BORDER_PX;  opt.fps = FPS;  opt.mm_per_px = MM_PER_PX;
opt.overwrite = OVERWRITE;  opt.host = VIDEO_HOST;  opt.root = VIDEO_ROOT;
opt.resolved_dir = RESOLVED_DIR;  opt.out_dir = OUT_DIR;  opt.meta_dir = META_DIR;
opt.local_ffmpeg = LOCAL_FFMPEG;  opt.write_clips = WRITE_CLIPS;

run_clips(freezes, FLY_SUBSET, opt);

% =========================================================

function run_clips(freezes, FLY_SUBSET, opt)

half_crop = opt.crop_size / 2;
n_clip = opt.pre + opt.post;
meta = load_cs_metadata(opt.host, opt.root, opt.meta_dir);
set2 = cbrewer2('Set2', 8);
col = struct('break', set2(1, :), 'contact', set2(2, :), 'cap', set2(3, :), 'end', set2(8, :));

% one ssh connection shared by all the calls (ControlMaster), so each clip
% does not pay a new handshake
ssh = sprintf(['ssh -o BatchMode=yes -o ConnectTimeout=20 -o ServerAliveInterval=15 ' ...
    '-o ServerAliveCountMax=4 -o ControlMaster=auto -o ControlPath=/tmp/cm_clips_%%C ' ...
    '-o ControlPersist=120 %s'], opt.host);

fly_ids = unique(freezes.fly);
if ~isempty(FLY_SUBSET); fly_ids = intersect(fly_ids, FLY_SUBSET); end
fprintf('%d flies to process.\n', numel(fly_ids));
if ~exist(opt.out_dir, 'dir'); mkdir(opt.out_dir); end
tmp_mp4 = [tempname '.mp4'];

summary = cell(numel(fly_ids), 1);
t0 = tic;
for k = 1:numel(fly_ids)
    fly_id = fly_ids(k);
    try
        f = dir(fullfile(opt.resolved_dir, sprintf('*.fly%d.csv', fly_id)));
        if numel(f) ~= 1; error('no dataset_resolved csv'); end
        v = locate_cs_video(meta, f.name, opt.root);
        group_dir = fullfile(opt.out_dir, v.group);
        if opt.write_clips && ~exist(group_dir, 'dir'); mkdir(group_dir); end

        M = readtable(fullfile(f.folder, f.name), 'Delimiter', ',', 'TreatAsMissing', 'NaN');
        v.frame0 = cs_frame_offset(v, M, opt.root, opt.mm_per_px, opt.host, opt.meta_dir);

        F = sortrows(freezes(freezes.fly == fly_id, :), 'onsets');
        n = height(F);
        rows = min(F.ends, height(M));                  % MATLAB row of the event
        x = M.fly_x_mm / opt.mm_per_px;  y = M.fly_y_mm / opt.mm_per_px;
        valid = find(~isnan(x) & ~isnan(y));
        pos_row = arrayfun(@(r) valid(find(valid <= r, 1, 'last')), rows);
        cx = round(x(pos_row));  cy = round(y(pos_row));
        ev_frames = v.frame0 + rows - 1;                % 0-based video frame of the event
        start = max(0, ev_frames - opt.pre);
        ev_idx = ev_frames - start;                     % 0-based event frame in the clip

        files = cell(n, 1);  ok = false(n, 1);
        for i = 1:n
            files{i} = fullfile(group_dir, sprintf('fly%d_loom%02d_%s.mp4', fly_id, F.nloom(i), F.outcome{i}));
            if ~opt.write_clips; ok(i) = exist(files{i}, 'file') > 0; continue; end
            if ~opt.overwrite && exist(files{i}, 'file'); ok(i) = true; continue; end
            c = round(255 * col.(F.outcome{i}));
            cmd = build_clip_cmd(v.video_path, start(i), ev_idx(i) + opt.post, ev_idx(i), ...
                cx(i), cy(i), half_crop, c, opt);
            % fragmented mp4 to stdout, remuxed locally with the index in
            % front (plays and seeks everywhere)
            ssh_cmd = sprintf('%s "%s" > "%s"', ssh, cmd, tmp_mp4);
            [status, msg] = system(ssh_cmd);
            if status ~= 0; pause(10); [status, msg] = system(ssh_cmd); end
            if status ~= 0; fprintf('fly %d loom %d: ssh/ffmpeg failed: %s\n', fly_id, F.nloom(i), msg); continue; end
            [status, msg] = system(sprintf('"%s" -v error -y -i "%s" -c copy -movflags +faststart "%s"', ...
                opt.local_ffmpeg, tmp_mp4, files{i}));
            if status ~= 0; fprintf('fly %d loom %d: remux failed: %s\n', fly_id, F.nloom(i), msg); continue; end
            ok(i) = true;
        end

        [~, names] = cellfun(@fileparts, files, 'UniformOutput', false);
        summary{k} = table(repmat(fly_id, n, 1), repmat({v.video_name}, n, 1), repmat({v.distance}, n, 1), ...
            F.nloom, F.onsets, F.ends, F.outcome, F.durations, F.duration_raw, F.jump_start, ev_frames, start, ...
            ev_idx, min(n_clip, ev_idx + opt.post), cx, cy, M.dist_min(rows), strcat(names, '.mp4'), ok, ...
            repmat({v.video_path}, n, 1), ...
            'VariableNames', {'fly', 'video_id', 'loom', 'nloom', 'onset_row', 'end_row', 'outcome', ...
            'frames_observed', 'frames_full', 'jump_start', 'event_frame_video', 'clip_start_frame_video', ...
            'event_index', 'n_frames_requested', 'crop_cx_px', 'crop_cy_px', 'dist_min', 'file', 'written', ...
            'video_path'});
        fprintf('fly %d (%s): %d/%d clips on disk (%d/%d flies, %.0f min).\n', fly_id, v.distance, ...
            sum(ok), n, k, numel(fly_ids), toc(t0) / 60);

    catch ME
        fprintf('fly %d: skipped: %s\n', fly_id, ME.message);
    end
end
if exist(tmp_mp4, 'file'); delete(tmp_mp4); end

% --- One row per clip, appended to earlier runs ---
summary = vertcat(summary{:});
if ~isempty(summary)
    sum_path = fullfile(opt.out_dir, 'clips.csv');
    if exist(sum_path, 'file')
        old = readtable(sum_path, 'Delimiter', ',', 'TextType', 'char');
        old = old(~ismember(old.fly, summary.fly), :);
        summary = [old; summary];
    end
    writetable(sortrows(summary, {'fly', 'onset_row'}), sum_path);
end
fprintf('Done: %s\n', opt.out_dir);
end

% ---------------------------------------------------------

function cmd = build_clip_cmd(video_path, start, n_frames, ev_idx, cx, cy, half_crop, rgb, opt)
% Input seek to the first frame (frame/fps lands on the exact frame), grey,
% padded white and cropped around the fly, a border in the outcome colour
% from the event frame on, H.264 as fragmented mp4 to stdout.
S = 2 * half_crop;
filt = sprintf(['format=gray,pad=iw+%d:ih+%d:%d:%d:color=white,crop=%d:%d:%d:%d,format=yuv420p,' ...
    'drawbox=x=0:y=0:w=iw:h=ih:color=0x%02X%02X%02X:t=%d:enable=gte(n\\,%d)'], ...
    S, S, half_crop, half_crop, S, S, cx, cy, rgb, opt.border, ev_idx);
cmd = sprintf(['ffmpeg -v error -ss %.6f -i \\"%s\\" -frames:v %d -vf \\"%s\\" -an ' ...
    '-c:v libx264 -preset medium -crf %d -pix_fmt yuv420p -r %d ' ...
    '-f mp4 -movflags frag_keyframe+empty_moov -'], ...
    start / opt.fps, video_path, n_frames, filt, opt.crf, opt.fps);
end

% ---------------------------------------------------------
% CS video lookup, as in snapshots_freeze_break.m

function meta = load_cs_metadata(host, root, meta_dir)
% flies_index.csv and the list of the original videos, copied once.
if ~exist(meta_dir, 'dir'); mkdir(meta_dir); end
idx_file = fullfile(meta_dir, 'cs_flies_index.csv');
if ~exist(idx_file, 'file')
    status = system(sprintf('scp -q -o BatchMode=yes -o ConnectTimeout=20 -o ServerAliveInterval=15 -o ServerAliveCountMax=4 "%s:%s/flies_index.csv" "%s"', host, root, idx_file));
    if status ~= 0; error('Could not copy flies_index.csv from %s.', host); end
end
opt = detectImportOptions(idx_file, 'Delimiter', ',', 'Encoding', 'UTF-8');
opt = setvartype(opt, opt.VariableNames, 'char');
fi  = readtable(idx_file, opt);
meta.fly_file  = fi.fly_file;
meta.folder    = fi.folder;
meta.distance  = fi.distance;
meta.condition = fi.condition;
avi_list = fullfile(meta_dir, 'cs_avi_list.txt');
if ~exist(avi_list, 'file')
    status = system(sprintf('ssh -o BatchMode=yes -o ConnectTimeout=20 -o ServerAliveInterval=15 -o ServerAliveCountMax=4 %s "dir /s /b %s\\*.avi" > "%s"', ...
        host, strrep(root, '/', '\'), avi_list));
    if status ~= 0; error('Could not list the CS videos on %s.', host); end
end
L = strtrim(splitlines(fileread(avi_list)));
L = strrep(L(~cellfun(@isempty, L)), '\', '/');
L = L(~endsWith(lower(L), '.w_led.avi'));
rel = erase(L, [root '/']);
[meta.avi_folder, name, ext] = cellfun(@fileparts, rel, 'UniformOutput', false);
meta.avi_path = strcat(meta.avi_folder, '/', name, ext);
end

function v = locate_cs_video(meta, csv_name, root)
mi = find(strcmp(meta.fly_file, csv_name), 1);
if isempty(mi); error('not in the remote flies_index'); end
folder = strrep(meta.folder{mi}, '\', '/');
ai = find(strcmp(meta.avi_folder, folder), 1);
if isempty(ai); error('no video on the lab computer for %s', folder); end
v.video_path = sprintf('%s/%s', root, meta.avi_path{ai});
[~, v.video_name] = fileparts(meta.avi_path{ai});
v.folder = folder;
v.group = meta.distance{mi};
v.distance = meta.distance{mi};
v.mix = meta.condition{mi};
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
