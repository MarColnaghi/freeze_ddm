% Loom-evoked freeze durations of all the DGRP lines on the same axes: density, break
% hazard and fraction at risk, as fd_km_density draws them, in a single column.
%
% Colours are those of the lines in cmapper (col.dgrp). The legend is sorted by the
% fraction of freezes still going at t_sort: from the line that breaks most freezes early
% to the one that breaks fewest. The order comes from the same freezes that are drawn, so it is a description,
% not a test.
%
% Slow loom only, flies alone: no contacts, freezes are only cut at the end of the loom
% cycle. With 14 lines the bands and bars hide the curves, so they are off; show_errors
% puts them back (density: 5-95% of a freeze bootstrap, hazard: Poisson).

min_dur     = 12;          % frames
t_sort      = 0.5;        % s
show_errors = false;
log_x       = [false true];   % one figure each
only_lines  = [];         % e.g. [57 399], empty for all

%% Load
bouts = loom_evoked_data('dataset', 'DGRP');
F = loom_evoked_freezes(bouts, 'already_frozen', false, 'min_dur', min_dur);
if ~isempty(only_lines)
    F = F(ismember(F.dgrp, only_lines), :);
end

%% Sort the lines
line_ids = unique(F.dgrp);
n_lines  = numel(line_ids);

% Nothing is cut before t_sort (checked), so the plain fraction is the Kaplan-Meier one
assert(~any(F.is_censored & F.durations < t_sort * 60), 'Freezes cut before t_sort.');
still = arrayfun(@(v) mean(F.durations(F.dgrp == v) >= t_sort * 60), line_ids);
[still, order] = sort(still);
line_ids = line_ids(order);

[~, F.line_rank] = ismember(F.dgrp, line_ids);
names = arrayfun(@(v) sprintf('%d', v), line_ids, 'uni', 0);

fprintf('\n%-6s %8s %8s %18s\n', 'line', 'freezes', 'flies', sprintf('lasting > %.1f s', t_sort));
for k = 1:n_lines
    in = F.line_rank == k;
    fprintf('%-6d %8d %8d %17.0f%%\n', line_ids(k), sum(in), numel(unique(F.fly(in))), 100 * still(k));
end

col = cmapper();
[known, idx_line] = ismember(line_ids, col.dgrp.line);
assert(all(known), 'A line has no colour in cmapper (col.dgrp).');
cmap = col.dgrp.col(idx_line, :);

%% Figures
paths = path_generator('folder', 'experimental_vars/freeze_durations');
out_dir = fullfile(paths.fig, 'fd_km_density', 'DGRP');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

for lx = log_x
    fh = fd_km_density('bouts', F, 'param', 'line_rank', 'max_levels', n_lines, 'col_names', names, ...
        'colors', cmap, 'same_axes', true, 'log_x', lx, 'n_boot', 500 * show_errors, 'export', false);
    fh.Position(3:4) = [760 820];

    if ~show_errors
        h = findobj(fh, 'Type', 'errorbar');
        for k = 1:numel(h)
            set(h(k), 'YNegativeDelta', [], 'YPositiveDelta', [], 'MarkerSize', 3.5);
        end
    end

    lgd = findobj(fh, 'Type', 'legend');
    lgd.NumColumns = 2;
    title(lgd, 'DGRP line');

    name = sprintf('fd_km_density_all_lines_mindur%d', min_dur);
    if ~isempty(only_lines), name = [name sprintf('_%d', line_ids)]; end %#ok<AGROW>
    if show_errors, name = [name '_errors']; end %#ok<AGROW>
    if lx, name = [name '_logx']; end %#ok<AGROW>
    exportgraphics(fh, fullfile(out_dir, [name '.png']), 'Resolution', 200);
    exportgraphics(fh, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
    fprintf('saved %s\n', fullfile(out_dir, name));
end
