
dataset = 'LC11';   % 'CS' or 'LC11', picks the table, the caches and the figure folder

id_code = 'imm3_mob3_pc4';
paths_out = path_generator('folder', fullfile('spontaneous_process','time_spent_freezing_bsl'), 'dataset', dataset);

col = cmapper();
thresholds = define_thresholds;

bouts = importdata(fullfile(paths_out.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, thresholds);

paths_out = path_generator('folder', '/spontaneous_process', 'bouts_id', id_code, 'imfirst', false);
bouts_spontaneous = data_parser_new(bouts, 'period', 'bsl', 'window', 'le', 'type', 'immobility', 'nloom', 10:20);
bouts_le = data_parser_new(bouts, 'period', 'loom', 'window', 'le', 'type', 'immobility', 'nloom', 2:20, 'min_dur', 30);
bouts_all = data_parser_new(bouts);

% A bout belongs to the period it starts in, so a freeze that starts late in
% baseline can run far into the loom period. Split every freeze at the
% baseline/loom edge and give each period only the frames that fall in it.
edge = max(bouts.onsets(bouts.period == 0));    % last baseline frame (18000)
in_bsl  = max(0, min(bouts_all.ends, edge) - bouts_all.onsets) / 60;
in_loom = max(0, bouts_all.ends - max(bouts_all.onsets, edge)) / 60;

[G, fly_ids] = findgroups(bouts_all.fly);
T_wide = table(fly_ids, splitapply(@sum, in_bsl, G), splitapply(@sum, in_loom, G), ...
    'VariableNames', {'fly','bsl','loom'});

threshold_duration = 100;
T_wide = sortrows(T_wide, 'bsl');
long_freezes_during_bsl = T_wide.bsl > threshold_duration;

sprintf('The flies with more than %ds of freeze are: %s', threshold_duration, num2str(T_wide.fly(long_freezes_during_bsl)'))
fh = figure('Position', [100 100 500 600], 'Color', 'w'); hold on
scatter(T_wide.bsl, T_wide.loom, 24, long_freezes_during_bsl, 'filled', 'MarkerFaceAlpha', .55)
colormap(cbrewer2('RdBu', []))
clim([-.15 1.15])
xline(threshold_duration, 'r--')
xlabel('Total freeze time — Baseline (s)')
ylabel('Total freeze time — Loom (s)')
axis square
grid on
apply_generic(gca)