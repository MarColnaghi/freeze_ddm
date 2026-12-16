% Signal of the surrounding flies around each loom, one panel per number of moving
% flies (columns) and loom speed (rows), one curve per loom number. Every loom of
% every fly is in, whether the focal fly froze or not. The blue bar is the
% loom-evoked window of define_thresholds, the black one the loom.
% Freeze-aligned counterpart: onset_locked_sm.

clearvars

dataset = 'CS';              % 'CS' or 'LC11', see sm_paths
cache   = 'sumspeed_cache';  % 'motion_cache' social motion, or on CS only 'sumspeed_cache' speed and 'sumangle_cache' angular size
export  = false;

paths = sm_paths('event_locked', dataset);
bouts = importdata(fullfile(paths.dataset, 'bouts.mat'));
thresholds = define_thresholds;

window = [-300 300];
offsets = window(1) : window(2);

% flies x looms x time, and the condition of each fly
signal = extract_sm_from_bouts(bouts, 'type', 'loom', 'window', window, 'cache', cache);
total_looms = size(signal, 2);
[~, first_bout] = unique(bouts.fly);
n_moving_flies = bouts.moving_flies(first_bout);
sloom = bouts.sloom(first_bout);

speeds = unique(sloom)';
groups = unique(n_moving_flies)';
col = cmapper('', 30);
col_looms = col.vars.ln(end - total_looms + 1:end, :);

%% One curve per loom number
fh = figure('color', 'w', 'Position', [100, 100, 1400, 225 * numel(speeds)]);
tiledlayout(numel(speeds), numel(groups), 'TileSpacing', 'compact')

for idx_sloom = speeds
    for idx_moving_flies = groups

        nt = nexttile;
        hold on

        mask = n_moving_flies == idx_moving_flies & sloom == idx_sloom;
        colororder(gca, col_looms)
        plot(offsets, squeeze(mean(signal(mask, :, :), 1, 'omitnan'))')

        apply_generic(gca, 'no_y', true, 'ylims', [-1 21], 'xlims', [-60 180], ...
            'xticks', [-60 0 180], 'yticks', [0 10 20], 'tick_length', 0.04)

        xl = xlim;   yl = ylim;
        wx = diff(xl);
        wy = diff(yl);

        % Scale bar of the signal
        plot([xl(1) - 0.02*wx xl(1) - 0.02*wx], [0 10], 'k-', 'LineWidth', 2, 'Clipping', 'off');
        if idx_moving_flies == groups(1) && idx_sloom == speeds(1)
            for v = [0 10]
                text(xl(1) - 0.04*wx, v, num2str(v), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Clipping', 'off', 'FontSize', 16)
            end
        end

        % Loom (black) and loom-evoked window (blue)
        if idx_sloom == 25, x_thr = thresholds.le_window_sl; else, x_thr = thresholds.le_window_fl; end
        fill([0 0 30 30], yl(1) - [0.02 0.05 0.05 0.02] * wy, 'k', 'Clipping', 'off', 'EdgeColor', 'none');
        fill([x_thr fliplr(x_thr)], yl(1) - [0.09 0.09 0.06 0.06] * wy, 'b', 'Clipping', 'off', 'EdgeColor', 'none');

        if idx_sloom == speeds(1)
            txtpos = nt.Position;
            txtpos(2) = txtpos(2) + 0.03;
            annotation('textbox', txtpos, 'String', sprintf('Moving Flies: %d', idx_moving_flies), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
                'LineStyle', 'none', 'FontSize', 18);
        end
    end
end

if export
    export_all(fh, paths, ['loom_locked_' erase(cache, '_cache')])
end

%% One panel per loom number: every fly and the mean
for idx_sloom = speeds
    for idx_moving_flies = groups

        mask = n_moving_flies == idx_moving_flies & sloom == idx_sloom;
        if ~any(mask), continue, end

        fh = figure('color', 'w', 'Position', [100, 100, 800, 1080]);
        tiledlayout(4, 5, 'TileSpacing', 'compact')

        for idx_nloom = 1:total_looms
            nexttile;
            hold on
            flies_loom = reshape(signal(mask, idx_nloom, :), sum(mask), []);
            plot(offsets, flies_loom, 'Color', [col.vars.ln(10 + idx_nloom, :) 0.1], 'LineWidth', 0.02)
            plot(offsets, mean(flies_loom, 1, 'omitnan'), 'k-', 'LineWidth', 2)
            apply_generic(gca, 'no_y', true, 'ylims', [-2 22], 'xlims', [-60 180], ...
                'no_xlabels', true, 'xticks', [-60 0 180], 'tick_length', 0.04)
        end

        if export
            export_all(fh, paths, sprintf('loom_locked_%s_ls%d_mf%d', erase(cache, '_cache'), idx_sloom, idx_moving_flies), {'pdf', 'png'})
        end
    end
end
