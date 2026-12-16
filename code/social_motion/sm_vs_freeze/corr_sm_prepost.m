% Is the social motion during a freeze predicted by the one before it? The mean over
% the freeze as observed (the sm column, cut at a contact) against the mean over a
% window before it:
%   scatters_sm_pre_post       four window lengths, slow loom
%   corr_timeshifts_onset      correlation against the length of the window, for windows
%   corr_timeshifts_loom       that end at the freeze onset, or at the loom
%   sm_change_by_moving_flies  during minus the last second before, per group
%   sm_change_vs_freeze        the same against latency, duration and loom number

clearvars

dataset = 'CS';      % 'CS' or 'LC11', see load_sm_freezes
[freezes, paths] = load_sm_freezes('folder', 'sm_vs_freeze', 'dataset', dataset, 'nloom', 1:20);

max_window = 1200;   % frames
speeds = unique(freezes.sloom)';
groups = unique(freezes.moving_flies)';
speed_name = {'Slow Loom', 'Fast Loom'};
col = cmapper([], 5);

% Mean over the last k frames before the freeze onset and before the loom, k = 1 in the
% first column. A window that starts before the recording is NaN
pre_onset = running_mean_before(freezes, freezes.onsets, max_window);
pre_loom  = running_mean_before(freezes, freezes.loom_ts, max_window);

%% Scatters for four windows
windows = [600 300 180 60];
sel = freezes.sloom == speeds(1);

fh = figure('color', 'w', 'Position', [100, 100, 1300, 500]);
tiledlayout(1, numel(windows), 'TileSpacing', 'loose', 'Padding', 'loose')
for w = windows
    nexttile;
    hold on
    plot([-1 3], [-1 3], 'k--', 'LineWidth', 1)
    scatter(freezes.sm(sel), pre_onset(sel, w), 12, freezes.durations_s(sel), 'o', 'filled', 'MarkerFaceAlpha', .35)
    axis square
    apply_generic(gca, 'xlim', [-0.1 2.1], 'ylim', [-0.1 2.1], 'xticks', [0 2], 'yticks', [0 2])
    clim([0 4])
    xlabel({'Avg. Soc.', 'Mot. Freeze'}, 'FontSize', 20)
    ylabel({'Avg. Soc.', 'Mot. Before'}, 'FontSize', 20)
    title(sprintf('Window: [%d 0]', -w), 'FontSize', 18, 'FontWeight', 'normal')
end
colormap(colorcet('L20'))
export_all(fh, paths, 'scatters_sm_pre_post')

%% Correlation against the length of the window
% Black pools the groups. Its correlation is in good part between groups, since social
% motion grows with the number of moving flies; the coloured lines are within a group
anchors = {'onset', pre_onset; 'loom', pre_loom};
for a = 1:size(anchors, 1)
    fh = figure('color', 'w', 'Position', [100, 100, 150 + 400 * numel(speeds), 400]);
    tiledlayout(1, numel(speeds), 'TileSpacing', 'compact', 'Padding', 'compact')
    for s = 1:numel(speeds)
        ax = nexttile;
        hold on
        in_speed = freezes.sloom == speeds(s);
        for g = groups
            rows = in_speed & freezes.moving_flies == g;
            r = corr(freezes.sm(rows), anchors{a, 2}(rows, :), 'Rows', 'pairwise');
            plot(-(1:max_window), r, 'LineWidth', 1.5, 'Color', col.n_mov_flies(g + 1, :), 'DisplayName', sprintf('%d moving', g))
        end
        r = corr(freezes.sm(in_speed), anchors{a, 2}(in_speed, :), 'Rows', 'pairwise');
        plot(-(1:max_window), r, 'k', 'LineWidth', 2.5, 'DisplayName', 'pooled')
        xline(-60, 'k--', 'HandleVisibility', 'off')
        apply_generic(ax, 'ylim', [0 1], 'xlim', [-600 0], 'xticks', -600:200:0, 'font_size', 18)
        title(speed_name{1 + (speeds(s) == 50)}, 'FontWeight', 'normal')
        xlabel(sprintf('Window start, frames from %s', anchors{a, 1}))
        if s == 1
            ylabel('Correlation with SM in freeze')
            legend('Location', 'north', 'NumColumns', 2, 'Box', 'off', 'FontSize', 14)
        end
    end
    export_all(fh, paths, ['corr_timeshifts_' anchors{a, 1}])
end

%% Change from the last second before the freeze
change = freezes.sm - pre_onset(:, 60);

fh = figure('color', 'w', 'Position', [100, 100, 900, 400]);
tiledlayout(1, numel(groups), 'TileSpacing', 'compact', 'Padding', 'loose')
for g = groups
    nexttile
    histogram(change(freezes.moving_flies == g), -3:.05:3, 'Normalization', 'probability', 'Orientation', 'horizontal', ...
        'EdgeColor', 'none', 'FaceColor', col.n_mov_flies(g + 1, :))
    apply_generic(gca, 'ylim', [-2 2], 'no_ylabels', g ~= groups(1), 'font_size', 18)
    title(sprintf('%d moving', g), 'FontWeight', 'normal')
    if g == groups(1), ylabel('SM in freeze - SM before'), end
end
export_all(fh, paths, 'sm_change_by_moving_flies')

fh = figure('color', 'w', 'Position', [100, 100, 1100, 400]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'loose')
against = {'onsets_loomaligned', 'Latency (frames)'; 'durations_s', 'Observed duration (s)'; 'nloom', 'Loom number'};
for i = 1:size(against, 1)
    nexttile
    scatter(change, freezes.(against{i, 1}), 8, 'k', 'filled', 'MarkerFaceAlpha', 0.2)
    apply_generic(gca, 'xlim', [-2 2], 'font_size', 18)
    xlabel('SM in freeze - SM before')
    ylabel(against{i, 2})
end
export_all(fh, paths, 'sm_change_vs_freeze')

%% Local functions
function M = running_mean_before(freezes, anchor, max_window)
% Row per freeze, column k: mean social motion over the k frames before anchor
freezes.onsets = anchor;
sm = extract_sm_from_bouts(freezes, 'type', 'onsets', 'window', [-max_window -1], 'norm_factor', 10);
M = cumsum(fliplr(sm), 2) ./ (1:max_window);
end
