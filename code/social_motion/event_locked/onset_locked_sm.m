% Signal of the surrounding flies around the onset of the loom-evoked freezes, one
% panel per number of moving flies (columns) and loom speed (rows), one curve per loom
% number, the median over freezes. The signal after the freeze is kept.
% Loom-aligned counterpart: loom_locked_sm.

clearvars

dataset = 'CS';              % 'CS' or 'LC11', see load_sm_freezes
cache   = 'sumspeed_cache';  % 'motion_cache' social motion, or on CS only 'sumspeed_cache' speed and 'sumangle_cache' angular size
export  = false;

[freezes, paths] = load_sm_freezes('folder', 'event_locked', 'dataset', dataset);

window = [-300 630];
offsets = window(1) : window(2);
signal = extract_sm_from_bouts(freezes, 'type', 'onsets', 'window', window, 'cache', cache);

speeds = unique(freezes.sloom)';
groups = unique(freezes.moving_flies)';
looms  = unique(freezes.nloom)';
col = cmapper('', 30);

fh = figure('color', 'w', 'Position', [100, 100, 1400, 315 * numel(speeds)]);
tiledlayout(numel(speeds), numel(groups), 'TileSpacing', 'compact')

for idx_sloom = speeds
    for idx_moving_flies = groups

        nt = nexttile;
        hold on

        mask = freezes.moving_flies == idx_moving_flies & freezes.sloom == idx_sloom;
        for idx_nloom = looms
            rows = mask & freezes.nloom == idx_nloom;
            if ~any(rows), continue, end
            plot(offsets, median(signal(rows, :), 1, 'omitnan'), 'Color', col.vars.ln(10 + idx_nloom, :))
        end

        plot([-70 -70], [0 10], 'k-', 'LineWidth', 2, 'Clipping', 'off');
        if idx_moving_flies == groups(1) && idx_sloom == speeds(1)
            for v = [0 10]
                text(-75, v, num2str(v), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Clipping', 'off', 'FontSize', 16)
            end
        end

        apply_generic(gca, 'no_y', true, 'ylims', [-2 45], 'xlims', [-60 180], ...
            'no_xlabels', idx_sloom ~= speeds(end), 'xticks', [-60 -30 0 30 60 120 180], 'tick_length', 0.04, 'font_size', 18)

        plot([0 0], [-1 31], 'k-.', 'LineWidth', 1);
        text(1, 34, 'Freeze Onset', 'FontSize', 18)
        xtickangle(0);

        if idx_sloom == speeds(1)
            txtpos = nt.Position;
            txtpos(2) = txtpos(2) + 0.03;
            annotation('textbox', txtpos, 'String', sprintf('Moving Flies: %d', idx_moving_flies), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
                'LineStyle', 'none', 'FontSize', 18);
        end
    end
end

if export
    export_all(fh, paths, ['onset_locked_' erase(cache, '_cache')])
end
