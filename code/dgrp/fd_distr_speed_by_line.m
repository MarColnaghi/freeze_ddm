% Loom-evoked freeze duration against the focal speed before the loom, one panel per
% DGRP line. The figure of fd_distr_withparam for every line at once: on top the
% histogram of the speed with its quartiles coloured, below the cumulative
% distribution of the freeze durations in each quartile (Kaplan-Meier, freezes cut
% by the end of the loom cycle or of the recording are censored).
%
% Saves a linear and a log version, and the table of numbers behind them.

param      = 'avg_fs_loom';   % speed over the second before the loom, mm/s ('avg_fs_1s': before the freeze)
quart_from = 'line';          % 'line': quartiles of each line, 'pooled': same edges for all the lines
nq         = 4;
n_boot     = 1000;            % fly bootstrap of the Q4 - Q1 difference
cap_s      = 10.5;            % end of the loom cycle, s

paths = path_generator('folder', fullfile('experimental_vars', 'freeze_durations', 'DGRP'), ...
    'bouts_id', 'imm3_mob3_pc4', 'imfirst', false, 'dataset', 'DGRP');
col  = cmapper([], nq);
cmap = col.vars.(param)(2:end, :);

%% Freezes, the selection of fd_distr_withparam
bouts = loom_evoked_data('dataset', 'DGRP');
F = loom_evoked_freezes(bouts, 'already_frozen', false, 'min_dur', 12);
F = F(~isnan(F.(param)), :);
lines = unique(F.dgrp)';

edges_pooled = quantile(F.(param), linspace(0, 1, nq + 1));
F.q = nan(height(F), 1);
edges = nan(numel(lines), nq + 1);
for k = 1:numel(lines)
    in_line = F.dgrp == lines(k);
    edges(k, :) = edges_pooled;
    if strcmp(quart_from, 'line')
        edges(k, :) = quantile(F.(param)(in_line), linspace(0, 1, nq + 1));
    end
    F.q(in_line) = discretize(F.(param)(in_line), edges(k, :));
end

%% Figures
for scale = {'linear', 'log'}
    fh = figure('Color', 'w', 'Position', [50 50 1750 900]);
    outer = tiledlayout(fh, 2, 7, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(lines)
        L = F(F.dgrp == lines(k), :);
        inner = tiledlayout(outer, 10, 1, 'TileSpacing', 'tight', 'Padding', 'tight');
        inner.Layout.Tile = k;

        % Speed, same bins and limits for all the lines
        ax = nexttile(inner, 1, [2 1]); hold(ax, 'on')
        bin_e = 0:1:30;
        counts = nan(numel(bin_e) - 1, nq);
        for q = 1:nq
            counts(:, q) = histcounts(L.(param)(L.q == q), bin_e);
        end
        hb = bar(ax, bin_e(1:end-1) + 0.5, counts, 1, 'stacked', 'EdgeColor', 'none');
        for q = 1:nq, hb(q).FaceColor = cmap(q, :); end
        apply_generic(ax, 'no_y', true, 'font_size', 13, 'line_width', 1.5, 'xlims', [0 30], 'xticks', [0 15 30])
        title(ax, sprintf('DGRP %d', lines(k)), 'FontSize', 17, 'FontWeight', 'normal')
        subtitle(ax, sprintf('%d freezes, %d flies', height(L), numel(unique(L.fly))), 'FontSize', 11)

        % Durations
        ax = nexttile(inner, 4, [7 1]); hold(ax, 'on')
        if strcmp(scale{1}, 'log')
            xline(ax, [0.5 1], '-', 'Color', [.8 .8 .8], 'LineWidth', 1)
        end
        h = gobjects(1, nq);
        for q = 1:nq
            [f, x] = ecdf(L.durations_s(L.q == q), 'Censoring', L.is_censored(L.q == q));
            h(q) = stairs(ax, x, f, 'LineWidth', 2.5, 'Color', cmap(q, :));
        end
        apply_generic(ax, 'font_size', 15, 'line_width', 1.5, 'ylims', [-0.02 1.02], 'yticks', [0 0.5 1])
        if strcmp(scale{1}, 'log')
            set(ax, 'XScale', 'log', 'XMinorTick', 'off')
            xlim(ax, [0.2 10.5]); xticks(ax, [0.2 0.5 1 3 10])
        else
            xlim(ax, [0 10.5]); xticks(ax, [0 5 10])
        end
        if ~ismember(k, [1 8]), yticklabels(ax, {}); end
        if k == 1
            lg = legend(ax, h, {'Q1 slowest', 'Q2', 'Q3', 'Q4 fastest'}, 'Location', 'southeast', 'Box', 'off', 'FontSize', 13);
            lg.ItemTokenSize = [14 10];
        end
    end
    ylabel(outer, 'Fraction of freezes ended', 'FontSize', 20, 'FontName', 'Helvetica-Light')
    xlabel(outer, 'Top: focal speed before the loom (mm/s).   Bottom: freeze duration (s)', 'FontSize', 20, 'FontName', 'Helvetica-Light')
    if ~isfolder(paths.fig), mkdir(paths.fig); end
    name = sprintf('fd_%s_by_line_%s_%s', param, quart_from, scale{1});
    exporter(fh, paths, [name '.pdf'])
    exportgraphics(fh, fullfile(paths.fig, [name '.png']), 'Resolution', 150)
end

%% Numbers: mean duration up to cap_s in each quartile, and Q4 - Q1 with a fly bootstrap
rng(1)
T = table();
for k = 1:numel(lines)
    L = F(F.dgrp == lines(k), :);
    r = table(lines(k), height(L), 'VariableNames', {'dgrp', 'n'});
    r.edges = round(edges(k, 2:end-1), 1);
    for q = 1:nq
        in_q = L.q == q;
        r.(sprintf('mean_q%d', q)) = km_mean(L.durations_s(in_q), L.is_censored(in_q), cap_s);
    end
    r.diff = r.(sprintf('mean_q%d', nq)) - r.mean_q1;
    [g, ids] = findgroups(L.fly);
    rows = splitapply(@(i) {i}, (1:height(L))', g);
    d = nan(n_boot, 1);
    for b = 1:n_boot
        B = L(vertcat(rows{randi(numel(ids), numel(ids), 1)}), :);
        lo = B.q == 1; hi = B.q == nq;
        d(b) = km_mean(B.durations_s(hi), B.is_censored(hi), cap_s) - km_mean(B.durations_s(lo), B.is_censored(lo), cap_s);
    end
    r.ci = prctile(d, [2.5 97.5]);
    T = [T; r]; %#ok<AGROW>
end
disp(T)
writetable(T, fullfile(paths.fig, sprintf('fd_%s_by_line_%s.csv', param, quart_from)))
fprintf('saved to %s\n', paths.fig)

function m = km_mean(d, c, cap_s)
% Area under the Kaplan-Meier survival up to cap_s
[s, x] = ecdf(d, 'Censoring', c, 'Function', 'survivor');
keep = x < cap_s;
x = [0; x(keep)]; s = [1; s(keep)];
m = sum(s .* diff([x; cap_s]));
end
