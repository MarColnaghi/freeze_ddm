% Example freezes for the figures: the social motion of 70 freezes, stacked from low
% to high, aligned to the onset and to the break, and the same as a raster with the
% average of each freeze. Circshift control rasters: see sm_circshift_example.

clearvars

dataset = 'CS';      % 'CS' or 'LC11', see load_sm_freezes
[bouts_proc, paths] = load_sm_freezes('folder', 'visual_aid', 'dataset', dataset);
bouts_proc = sortrows(bouts_proc, 'sm');

% If set, keep only the freezes that ended on their own within the window: no
% contact, not cut at the cap, not running into the end of the recording.
remove_censored = true;
if remove_censored
    bouts_proc = bouts_proc(~bouts_proc.is_censored, :);
end

inizio = 0;
fine = 630;

sm_freeze_onset = extract_sm_from_bouts(bouts_proc, 'type', 'onlyfreeze', 'output_type', 'mat', 'norm_factor', 10, 'cache', 'motion_cache');
sm_freeze_offset = extract_sm_from_bouts(bouts_proc, 'type', 'onlyfreeze', 'output_type', 'mat', 'norm_factor', 10, 'cache', 'motion_cache', 'align', 'offset');
sm_ili = extract_sm_from_bouts(bouts_proc, 'type', 'onsets', 'output_type', 'mat', 'window', [inizio fine], 'norm_factor', 10, 'cache', 'motion_cache');

% The same bouts are shown in the onset- and offset-aligned figures. Rows
% are sorted by sm, so the stacked traces go from low to high sm.
rng(55);
n_trials = 70;
trials = sort(randperm(height(bouts_proc), n_trials));
spacing = 0.7;

%% Onset-aligned
fh = figure('color','w','Position', [100, 100, 600, 900]);
tiledlayout(1, 1, 'TileSpacing', 'compact', 'Padding', 'compact')

nexttile
hold on

t_ili = inizio:fine;
t_freeze = inizio:size(sm_freeze_onset, 2) - 1;
for idx_counter = 1:n_trials
    current_bout = trials(idx_counter);

    plot(t_ili, sm_ili(current_bout, :) + spacing * idx_counter, 'Color', [0.8 0.8 0.8], 'LineWidth', 1)
    plot(t_freeze, sm_freeze_onset(current_bout, :) + spacing * idx_counter, 'Color', [0.2 0.2 0.2], 'LineWidth', 1.25)
end

plot(t_freeze(end) + [15 15], spacing * idx_counter + [0 3], 'Color', 'k', 'LineWidth', 2, 'Clipping', 'off')
text(t_freeze(end) + 20, spacing * idx_counter + 0, '0', 'FontSize', 14, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle')
text(t_freeze(end) + 20, spacing * idx_counter + 3, '3', 'FontSize', 14, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle')

y_top = spacing * n_trials + max([sm_ili(trials, :), sm_freeze_onset(trials, 1:min(end, fine + 1))], [], 'all', 'omitnan') + spacing;
apply_generic(gca, 'font_size', 24, 'tick_length', 0.015, 'line_width', 2, 'no_y', true, 'xlim', [inizio fine], 'xticks', 0:120:600, 'ylim', [-spacing y_top]);
xticklabels({'Onset', '2', '4', '6', '8', '10'});
xtickangle(0);
xlabel('Time (s)')
export_all(fh, paths, 'traces_examples')

%% Offset-aligned
fh = figure('color','w','Position', [100, 100, 450, 570]);
tiledlayout(1, 1, 'TileSpacing', 'compact', 'Padding', 'compact')

nexttile
hold on
col = cmapper();
moving_cmap = cmapper([], 5).vars.moving_flies(2:end, :);

t_freeze = -size(sm_freeze_offset, 2):-1;
for idx_counter = 1:n_trials
    current_bout = trials(idx_counter);

    plot(t_freeze, sm_freeze_offset(current_bout, :) + spacing * idx_counter, 'Color', moving_cmap(bouts_proc.moving_flies(current_bout,:) + 1,:), 'LineWidth', 1.5, 'Clipping', 'off')
end

y_top = spacing * n_trials + max(sm_freeze_offset(trials, max(1, end - fine):end), [], 'all', 'omitnan') + spacing;
apply_generic(gca, 'font_size', 24, 'tick_length', 0.015, 'line_width', 2, 'no_y', true, 'xlim', [-fine 0], 'xticks', -600:120:0, 'ylim', [-spacing y_top]);
xticklabels({'-10', '-8', '-6', '-4', '-2', 'Break'});
xtickangle(0);
xlabel('Time (s)')
xlim([-400 0])
export_all(fh, paths, 'traces_examples_offset')


%%
fh = figure('color','w','Position', [100, 100, 450, 570]);
tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'compact')

nexttile(1, [1 3])
hold on
col = cmapper();
imh = imagesc(t_freeze, 1:numel(trials), sm_freeze_offset(trials,:));
imh.AlphaData = ~isnan(sm_freeze_offset(trials,:));
colormap(cbrewer2('Reds', []))
clim([0 1])
apply_generic(gca, 'font_size', 24, 'tick_length', 0.015, 'line_width', 2, 'no_y', true, 'xlim', [-fine 0], 'xticks', -600:120:0, 'ylim', [-1 numel(trials) + 1]);
xticklabels({'-10', '-8', '-6', '-4', '-2', 'Break'});
xtickangle(0);
xlabel('Time (s)')
xlim([-400 0])

nexttile
hold on
imhscalar = imagesc(0, 1:numel(trials), mean(sm_freeze_offset(trials,:), 2, 'omitnan'));
colormap(cbrewer2('Reds', []))
clim([0 1])
apply_generic(gca, 'font_size', 24, 'tick_length', 0.015, 'line_width', 2, 'no_y', true, 'ylim', [-1 numel(trials) + 1]);
xticks(0)
xticklabels('Avg')
xtickangle(0);
export_all(fh, paths, 'avg_examples')

view(90,90)

