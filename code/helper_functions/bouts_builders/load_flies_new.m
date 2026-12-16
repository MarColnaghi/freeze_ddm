function [bouts, soc_mot] = load_flies_new(thresholds, varargin)


opt = inputParser;
addParameter(opt, 'save', 'both');
addParameter(opt, 'paths', '');
addParameter(opt, 'imfirst', false);
addParameter(opt, 'dataset', 'CS', @(x) any(strcmp(x, {'CS', 'LC11', 'MF', 'DGRP', 'CS_single'})));

parse(opt, varargin{:});

%%

% Each file is named based on the genotype of the focal fly (1CS) and of the surrounding flies (number of moving NorpA flies and number of freezing flies LC6Chr flies),
% as well as the loom speed they were exposed to (25cm or 50cm). Within each file you will find the following columns: 1. Frame number, 2. Looming bout (1 every time
% the loom is on - should have 20 x 30 frames, which is the loom duration), 3. Velocity (actually the speed of the focal fly), 4. Walk_bout (0 or 1), 5. Freeze_bout (0 or 1),
% 5. Low_vel (low velocity behaviours 0 or 1), 6. Sum_motion (the summed motion cue the other surrounding, controlled, flies produce.

%% Output columns
%
% One row per behavioural bout, per fly. Each file's bouts are built up as `z`
% in the loop below and concatenated, so the order here is assignment order.
%
%   fly                 fly ID, parsed from the .flyN.csv suffix
%   type                1 immobility, 0 mobility
%   le                  placeholder, filled in by bouts_formatting
%   period              0 baseline, 1 loom block
%   onsets_loomaligned  bout onset relative to the previous loom
%   durations           bout duration in frames
%   nloom               index of the previous loom, 1-20 within its block
%   sloom               loom speed, 25 or 50 cm
%   bout_with_loom      number of looms starting inside the bout
%   frozen_start        per-loom flag, broadcast to every bout sharing that
%                       nloom: true when a loom started an immobility bout of
%                       at least 30 frames
%   avg_sm              mean sum_motion over the bout, capped at 630 frames
%   avg_ss              mean sum_speed over the bout, capped at 630 frames
%   avg_sa              mean sum_angle over the bout, capped at 630 frames
%   avg_fs_1s           mean focal velocity over the second before bout onset,
%                       NaN when the bout starts before frame 61
%   avg_fs_loom         mean focal velocity over the second before the previous
%                       loom, NaN when that loom lands before frame 61
%   avg_fs              mean focal velocity over the whole bout, uncapped
%   avg_pc              mean pixelchange over the whole bout, uncapped
%   genotype            1 for the CS dataset. 2 LC11TNT and 3 EmptyTNT for the LC11 one.
%                       1 for MF, where every fly is CS
%   moving_flies        number of moving flies around the focal fly, 0-4. In MF
%                       the number of other flies in the arena, group size - 1,
%                       all of them wild-type and loom-responsive
%   onsets              bout onset in frames
%   ends                one past the bout's last frame, so a bout spans
%                       onsets : ends - 1
%   onsets_loomwin      bout onset relative to the next loom, rewritten by
%                       bouts_formatting
%   nloom_loomwin       loom index aligned to the next loom, likewise
%   loom_ts             frame of the previous loom
%   loom_ts_n           frame of the next loom
%   loom_durs           span of the previous loom counted in frame gaps rather
%                       than frames, so one short. Nothing reads it
%   jump_flies          number of surrounding flies jumping at bout onset
%   jump                true when the focal fly jumps within the bout. Fast
%                       frames are never immobile, so only mobility bouts can
%                       have it
%   x_onset, y_onset    focal fly position at bout onset, in mm
%   jump_start          true for an immobility bout whose preceding bout has
%                       `jump`. Per-bout, unlike frozen_start, so it is not
%                       broadcast to the other bouts sharing its nloom
%   censored_end        true for the last bout of each fly, which runs into the
%                       end of the recording. Its true end is unknown, so it is
%                       right-censored and `durations` / `ends` are only lower
%                       bounds on it. Those two are also one frame short for
%                       this bout, from how the last run is closed below. It is
%                       left uncorrected on purpose, a censored length is not
%                       an exact one
%
% MF only, after censored_end:
%   sex                 1 female, 2 male group (all flies of a recording share it)
%   focal               raw index of the focal fly in its recording, 1-5
%   recording           recording ID, shared by the flies of one arena, which
%                       are each other's surrounding flies and so not
%                       independent
%
% DGRP only, after censored_end. Every fly is alone, so moving_flies is 0, the
% social averages are 0 and jump_flies is 0. genotype is 3, EmptyTNT as in LC11:
%   dgrp                DGRP line number
%   source              1 AL, 2 MH, the prefix of the file name
%   rig                 FH number, 0-3
%   rig_v2              true for the _V2 rigs
%   camera              0 none in the name, 1 CamA, 2 CamB
%   age_min, age_max    age range in days, from <min>to<max>days
%   arena               fly index within its recording, 0-3
%   simple              true for the _simple_scored_frames tracking
%   recording           recording ID, shared by the flies filmed together
%                       (same source, rig, camera and time stamp)
%
% CS_single only, after censored_end. Every fly is alone, as in DGRP, and
% genotype is 1. Each file is a recording of its own:
%   rig                 1-3, the FH number
%   arena               1-2, the number after it (FH<rig>_<arena>)
%   day                 recording date as yyyymmdd
%
% bouts_formatting then adds `id` and overwrites `le`, `onsets_loomwin` and
% `nloom_loomwin`.
%
% The 630-frame cap on avg_sm / avg_ss / avg_sa is deliberate, not an
% oversight. Those three are the social variables, describing what the
% surrounding flies did, and 630 frames is about one loom cycle at 60 fps: a
% ~570 frame ITI plus the 30 frame loom. It is the same window as `fine` in
% impose_contact_threshold. avg_fs and avg_pc describe the focal fly's own
% behaviour during the bout and so run the full length. The consequence worth
% remembering is that for any bout longer than 630 frames the two groups are
% averaged over different supports, so they are not directly comparable.

soc_mot = table();
soc_mot.ts_sm = zeros(0);

% Restored on the way out, including on error, so a failed run does not leave
% the warning suppressed for the rest of the session
prev_warn = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames'); % readtable warning
restore_warn = onCleanup(@() warning(prev_warn)); %#ok<NASGU>

%% Enter the directory and extract properties from

% Function to compute means
compute_means = @(data, start_idx, end_indx) ...
    cell2mat(arrayfun(@(start, ends) mean(data(start:ends)), ...
    start_idx, end_indx, 'UniformOutput', false));

extract_vec = @(data, start_idx, end_indx) ...
    cell2mat(arrayfun(@(start, ends) data(start:ends), ...
    start_idx, end_indx, 'UniformOutput', false));

bouts = table();

fly_id = 0;

% Every dir and readtable call below prefixes `directory`, so there is no
% need to cd in here and leave the session somewhere else on the way out
n_moving = 0:4;

% The table is built the same way for every dataset, only the source differs.
% token is filled with token_args, which puts the number of moving (NorpA)
% flies and the number of freezing ones in the order the file names have them
switch opt.Results.dataset
    case 'CS'
        % dataset_0 rebuilt from the raw files, see generate_dataset_resolved
        directory = '/Users/marcocolnaghi/experimental_data/004--social_ddm/dataset_resolved/';
        token = '1CS%dNorpA%dLC6ChR_5F-%dcm*';
        token_args = @(n_mov, speed) [n_mov, 4 - n_mov, speed];
        speeds = [25,50];
        genotype = 1;

    case 'LC11'
        % The raw per-fly files rebuilt like CS, see generate_dataset_resolved_lc11.
        % The names carry no loom speed, it is 50 cm for all. The genotype is read per file
        directory = '/Users/marcocolnaghi/experimental_data/006--lc11/dataset_resolved/';
        token = '*_%dTrh%dNorpA-*';
        token_args = @(n_mov, speed) [4 - n_mov, n_mov];
        speeds = 50;

    case 'MF'
        % Mirjam's groups of 1-5 wild-type flies, see generate_dataset_resolved_mf.
        % Every fly is a focal fly in turn, so n_mov is the group size - 1. 50 cm for all
        directory = '/Users/marcocolnaghi/experimental_data/005--mirjam_mf-multflies/dataset_resolved/';
        token = 'CF-CS_%d*';
        token_args = @(n_mov, speed) n_mov + 1;
        speeds = 50;
        genotype = 1;
        rec_ids = containers.Map('KeyType', 'char', 'ValueType', 'double');

    case 'DGRP'
        % Single flies of the DGRP lines, read straight from the raw per-fly
        % files: each is resolved in memory by resolve_experiment, exactly as
        % generate_dataset_resolved_lc11 does it, but not written out (a
        % dataset_resolved of 5600 flies would take ~30 GB). Every fly is alone,
        % so the surrounding columns are NaN and their sums 0. The fly ID is
        % the file's position in name order. No surrounding flies, so one pass
        % with n_mov = 0. 25 cm for all
        directory = '/Users/marcocolnaghi/experimental_data/007--dgrp_single/all_flies/';
        token = '*_scored_frames.csv';
        token_args = @(n_mov, speed) [];
        speeds = 25;
        n_moving = 0;
        genotype = 3;
        rec_ids = containers.Map('KeyType', 'char', 'ValueType', 'double');

    case 'CS_single'
        % Single wild-type flies, read from the raw per-fly files like DGRP. The
        % folder is called dataset_resolved but holds raw files. Both loom speeds.
        % The fly ID is the file's position in name order, 25 cm flies first
        directory = '/Users/marcocolnaghi/experimental_data/003--cs_single/dataset_resolved/';
        token = 'CS_1F-%dcm-*_scored_frames.csv';
        token_args = @(n_mov, speed) speed;
        speeds = [25,50];
        n_moving = 0;
        genotype = 1;
end

single_flies = any(strcmp(opt.Results.dataset, {'DGRP', 'CS_single'}));
n_files = numel(dir(fullfile(directory, '*.csv')));

% Built up per file and stacked once at the end. Growing the tables row by row
% is quadratic, which starts to show with thousands of flies
z_all = {};
l_all = {};

for idx_sloom = 1:length(speeds)

    for moving_flies = 1:length(n_moving)

        listing = dir([directory, sprintf(token, token_args(n_moving(moving_flies), speeds(idx_sloom)))]);

        loom_speed = speeds(idx_sloom);

        if single_flies
            [~, name_order] = sort({listing.name});
            listing = listing(name_order);
        end

        for kf = 1:length(listing)

            fly_id = fly_id + 1;
            if single_flies
                Fly1 = read_single_fly(directory, listing(kf).name);
                fly_number = fly_id;
            else
                Fly1 = readtable([directory, listing(kf).name]);
                Fly1.Properties.VariableNames{1} = 'frame';
                tokens = regexp(listing(kf).name, '\.fly(\d+)\.csv', 'tokens');
                fly_number = str2double(tokens{1}{1});
            end

            if strcmp(opt.Results.dataset, 'LC11')
                geno_name = regexp(listing(kf).name, '-(\w+TNT)_', 'tokens', 'once');
                assert(~isempty(geno_name) && ismember(geno_name{1}, {'LC11TNT', 'EmptyTNT'}), 'load_flies_new:genotype', ...
                    'Cannot read the genotype (LC11TNT or EmptyTNT) from %s.', listing(kf).name);
                genotype = 2 + strcmp(geno_name{1}, 'EmptyTNT');
            end

            loom_frames = Fly1.frame(Fly1.looming_bout==1);
            loom_starts = loom_frames([true; diff(loom_frames)>1])+1;
            loom_ends = loom_frames([diff(loom_frames)>1;true])+1;

            % The two masks used to disagree, >2 against >1, so a single
            % dropped frame mid-loom surfaced as a dimension mismatch on
            % the subtraction below. Check the structure directly instead
            assert(numel(loom_starts) == 20 && numel(loom_ends) == 20, ...
                'load_flies_new:loomCount', ...
                'Expected 20 looms in %s, found %d starts and %d ends.', ...
                listing(kf).name, numel(loom_starts), numel(loom_ends));

            loom_durs = repmat(loom_ends - loom_starts, 2, 1);

            event_indices = repmat(loom_starts, 2, 1);
            event_indices(1:20,:) = event_indices(1:20,:) - 18001;

            % interp1 needs a monotonic grid. The -18001 shift on the first
            % block only keeps it monotonic while the baseline is longer
            % than the span of the loom block
            assert(all(diff(event_indices) > 0), 'load_flies_new:eventOrder', ...
                'Loom event grid is not strictly increasing in %s.', listing(kf).name);

            imm_frames = Fly1.pixelchange < thresholds.pc;

            % pixelchange often drops to 0 while the fly is mid-jump, so
            % fast frames count as moving whatever pixelchange says. They
            % are removed after the moving gaps are filled, so a fill never
            % bridges them, as for freeze and freeze_bout in dataset_resolved
            fast = Fly1.velocity >= thresholds.still_vel;

            % Filling in is done here - might make sense potentially to
            % switch around the filling in process. used to be small
            % imm first

            if opt.Results.imfirst
                imm_frames = bwareaopen(imm_frames & ~fast, thresholds.fill_in_imm); % Remove small immobile bouts
                imm_frames = ~bwareaopen(~imm_frames, thresholds.fill_in_mob) & ~fast; % Remove small moving bouts
            else
                imm_frames = ~bwareaopen(~imm_frames, thresholds.fill_in_mob) & ~fast; % Remove small moving bouts
                imm_frames = bwareaopen(imm_frames, thresholds.fill_in_imm); % Remove small immobile bouts
            end

            diff_ts = [0; diff(imm_frames)]; % Detect changes
            run_ends = [find(diff_ts ~= 0); length(imm_frames)]; % Indices of run ends
            run_lengths = diff([1; run_ends]); % Calculate run lengths
            run_values = imm_frames(run_ends - 1); % Values of the runs (0 or 1)

            z = table();
            l = table();

            z.fly = fly_number .* ones(length(run_lengths), 1);
            z.type = run_values;
            z.le = zeros(length(run_lengths), 1);

            onsets = run_ends - run_lengths;

            loom_ts_previous = interp1(event_indices, event_indices, onsets, 'previous', 'extrap');
            loom_ts_next = interp1(event_indices, event_indices, onsets, 'next', 'extrap');
            [~, nloom] = ismember(loom_ts_previous, event_indices);

            % A bout with no previous loom lands here as nloom == 0. That
            % is then dropped by the histcounts edges further down and only
            % surfaces as a height mismatch on the loom_durs assignment, a
            % long way from the cause
            assert(all(nloom > 0), 'load_flies_new:onsetBeforeGrid', ...
                '%d bouts in %s have no preceding loom event (earliest onset %d, first event %d).', ...
                sum(nloom == 0), listing(kf).name, min(onsets), event_indices(1));

            z.period = nloom > 20;

            z.onsets_loomaligned =  onsets - loom_ts_previous;
            z.durations = run_lengths;

            z.nloom = nloom;
            z.sloom = loom_speed .* ones(length(run_lengths), 1);

            % Bounds match the bout's actual span, onsets : run_ends - 1.
            % The old form paired a strict > against onsets with a strict <
            % against run_ends, so a loom landing on the bout's first frame
            % was dropped while one on its last frame was kept
            z.bout_with_loom = sum((event_indices >= onsets') & (event_indices <= (run_ends - 1)'), 1)';

            if any(z.bout_with_loom > 0 & z.type == 1 & z.durations >= 30)
                frozen_starts = unique(z.nloom(z.bout_with_loom > 0 & z.type == 1 & z.durations >= 30) + z.bout_with_loom(z.bout_with_loom > 0 & z.type == 1 & z.durations >= 30));
                % long_freezes = z.bout_with_loom == 1 & z.type == 1 & z.durations >= 30;
                z.frozen_start = ismember(z.nloom, frozen_starts);
            else
                z.frozen_start = false(size(z.nloom)); % Ensure correct output format
            end

            capped_lengths = min(run_lengths, 630);
            z.avg_sm = compute_means(Fly1.sum_motion(1:end), onsets , onsets + capped_lengths - 1);
            z.avg_ss = compute_means(Fly1.sum_speed(1:end), onsets, onsets + capped_lengths - 1);
            z.avg_sa = compute_means(Fly1.sum_angle(1:end), onsets, onsets + capped_lengths - 1);

            l.ts_sm = arrayfun(@(start_idx, end_idx) ...
                Fly1.sum_motion(start_idx:end_idx), ...
                run_ends - run_lengths, run_ends - 1, ...
                'UniformOutput', false);

            z.avg_fs_1s = nan(length(run_lengths), 1);
            z.avg_fs_1s(onsets >= 61, :) = compute_means(Fly1.velocity(1:end), onsets(onsets >= 61, :) - 60, onsets(onsets >= 61, :) - 1);

            % Needs a full second of history before the loom, so the guard
            % is >= 61 to match avg_fs_1s above. The old > 0 admitted looms
            % at frames 1-60, where the window start goes non-positive and
            % the indexing throws
            z.avg_fs_loom = nan(length(run_lengths), 1);
            has_pre_loom = loom_ts_previous >= 61;
            z.avg_fs_loom(has_pre_loom) = compute_means(Fly1.velocity(1:end), loom_ts_previous(has_pre_loom) - 60, loom_ts_previous(has_pre_loom) - 1);

            z.avg_fs = compute_means(Fly1.velocity(1:end), run_ends - run_lengths, run_ends - 1);
            z.avg_pc = compute_means(Fly1.pixelchange(1:end), run_ends - run_lengths, run_ends - 1);

            z.genotype = genotype .* ones(length(run_lengths), 1);
            z.moving_flies = n_moving(moving_flies) .* ones(length(run_lengths), 1);

            z.onsets = onsets;
            z.ends = run_ends;

            z.onsets_loomwin =  onsets - loom_ts_next;
            z.nloom_loomwin = z.nloom;

            z.loom_ts = loom_ts_previous;
            z.loom_ts_n = loom_ts_next;
            z.loom_durs = repelem(loom_durs, histcounts(nloom, 0.5:1:40.5));

            jumps = nan(4, height(Fly1));

            for idx_surr_fly = 1:4
                jumps(idx_surr_fly, :) = movmean(Fly1.(sprintf('speed_sur_fly_%d',idx_surr_fly)), 10) > 20;
            end

            z.jump_flies = interp1(1:height(Fly1), sum(jumps), onsets);

            % Focal fly jumps at least once within the bout (upstream label,
            % a velocity >= 75 mm/s event)
            z.jump = compute_means(Fly1.jumps(1:end), onsets, run_ends - 1) > 0;

            % Focal fly position at bout onset, in mm. A dataset without position
            % columns gets NaN
            if all(ismember({'fly_x_mm', 'fly_y_mm'}, Fly1.Properties.VariableNames))
                z.x_onset = Fly1.fly_x_mm(onsets);
                z.y_onset = Fly1.fly_y_mm(onsets);
            else
                z.x_onset = nan(height(z), 1);
                z.y_onset = nan(height(z), 1);
            end

            % Immobility bout directly after a bout with a focal jump. z is
            % one fly in time order, so the previous row is the previous
            % bout, and the first bout of a fly has no predecessor
            z.jump_start = [false; z.jump(1:end-1)] & z.type == 1;

            % The last bout of the fly runs to the last frame, so when it
            % ended is not known: right-censored, whatever its type
            z.censored_end = false(height(z), 1);
            z.censored_end(end) = true;

            if strcmp(opt.Results.dataset, 'MF')
                % MATLAB does not return nested tokens, so the recording name and
                % the focal index come first and the sex is read from the name
                mf = regexp(listing(kf).name, '^(CF-CS_\d[FM]-.*)\.focal(\d)\.fly\d+\.csv$', 'tokens', 'once');
                assert(numel(mf) == 2, 'load_flies_new:mfName', ...
                    'Cannot read the recording and the focal fly from %s.', listing(kf).name);
                sex = regexp(mf{1}, '^CF-CS_\d([FM])-', 'tokens', 'once');
                if ~isKey(rec_ids, mf{1})
                    rec_ids(mf{1}) = rec_ids.Count + 1;
                end
                z.sex = (1 + strcmp(sex{1}, 'M')) .* ones(height(z), 1);
                z.focal = str2double(mf{2}) .* ones(height(z), 1);
                z.recording = rec_ids(mf{1}) .* ones(height(z), 1);
            end

            if strcmp(opt.Results.dataset, 'DGRP')
                dg = regexp(listing(kf).name, ['^(AL|MH)-DGRP(\d+)_Empty_25cm_TNTonX_Female_(\d+)to(\d+)days_20Loom_' ...
                    'FH(\d)(_V2|)_(NA|CamA|CamB)_(\d{4}-\d\d-\d\dT[\d_]+?)_fly(\d)(_simple|)_scored_frames\.csv$'], 'tokens', 'once');
                assert(numel(dg) == 10, 'load_flies_new:dgrpName', ...
                    'Cannot read the DGRP metadata from %s.', listing(kf).name);
                rec_key = strjoin(dg([1 5 6 7 8]), '|');
                if ~isKey(rec_ids, rec_key)
                    rec_ids(rec_key) = rec_ids.Count + 1;
                end
                n_z = height(z);
                z.dgrp = str2double(dg{2}) .* ones(n_z, 1);
                z.source = (1 + strcmp(dg{1}, 'MH')) .* ones(n_z, 1);
                z.rig = str2double(dg{5}) .* ones(n_z, 1);
                z.rig_v2 = ~isempty(dg{6}) & true(n_z, 1);
                z.camera = (find(strcmp(dg{7}, {'NA', 'CamA', 'CamB'})) - 1) .* ones(n_z, 1);
                z.age_min = str2double(dg{3}) .* ones(n_z, 1);
                z.age_max = str2double(dg{4}) .* ones(n_z, 1);
                z.arena = str2double(dg{9}) .* ones(n_z, 1);
                z.simple = ~isempty(dg{10}) & true(n_z, 1);
                z.recording = rec_ids(rec_key) .* ones(n_z, 1);
            end

            if strcmp(opt.Results.dataset, 'CS_single')
                cs = regexp(listing(kf).name, ['^CS_1F-\d+cm-FH(\d)_(\d)-(\d{4})-(\d\d)-(\d\d)T[\d_]+' ...
                    '\.fly1_scored_frames\.csv$'], 'tokens', 'once');
                assert(numel(cs) == 5, 'load_flies_new:csSingleName', ...
                    'Cannot read the rig and the date from %s.', listing(kf).name);
                z.rig = str2double(cs{1}) .* ones(height(z), 1);
                z.arena = str2double(cs{2}) .* ones(height(z), 1);
                z.day = str2double([cs{3:5}]) .* ones(height(z), 1);
            end

            l_all{end + 1} = l; %#ok<AGROW>
            z_all{end + 1} = z; %#ok<AGROW>

            fprintf('i%d-m%d-pc%d. Fly %d out of %d. \n', thresholds.fill_in_imm - 1, thresholds.fill_in_mob - 1, thresholds.pc, fly_id, n_files)
        end
    end
end


bouts = vertcat(bouts, z_all{:});
soc_mot = vertcat(soc_mot, l_all{:});
clear z_all l_all

bouts.nloom(bouts.nloom > 20) = bouts.nloom(bouts.nloom > 20) - 20;
bouts.nloom_loomwin(bouts.nloom_loomwin > 20) = bouts.nloom_loomwin(bouts.nloom_loomwin > 20) - 20;

[bouts, soc_mot] = bouts_formatting(bouts, thresholds, soc_mot);

% Mark the table with its dataset, extract_sm_from_bouts finds the caches by it. The
% default dataset is not marked, so its tables stay as they were
if ~strcmp(opt.Results.dataset, 'CS')
    bouts.Properties.UserData = struct('dataset', opt.Results.dataset);
end

% Guarding on nargin was wrong: with varargin it counts every name-value
% element, so passing any option at all sent this block into a field reference
% on the default '' and threw. Test for the thing actually needed instead.
% Saving by full path also removes the second cd
if ~isempty(opt.Results.paths)
    bouts_file   = fullfile(opt.Results.paths.dataset, 'bouts.mat');
    soc_mot_file = fullfile(opt.Results.paths.dataset, 'soc_mot.mat');

    switch opt.Results.save
        case 'both'
            save(bouts_file, 'bouts', '-v7.3')
            save(soc_mot_file, 'soc_mot', '-v7.3')
        case 'soc_mot'
            save(soc_mot_file, 'soc_mot', '-v7.3')   % used to save `bouts` here
        case 'bouts'
            save(bouts_file, 'bouts', '-v7.3')
    end
end

end
