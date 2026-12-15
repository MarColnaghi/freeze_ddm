out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
load(fullfile(out_dir, 'dgrp_bsl_bouts_mindur4.mat'), 'B');
lines = unique(F.dgrp)';
pal = [0.12 0.47 0.71; 0.85 0.37 0.01; 0.17 0.63 0.17; 0.84 0.15 0.16; 0.58 0.40 0.74; 0.55 0.34 0.29; 0.89 0.47 0.76];
sets = {lines(1:7), lines(8:14), []};
for h = 1:3
    if isempty(sets{h})
        Fh = F; Bh = B; names = {'all DGRP lines'}; args = {'param', 'ls'}; tag = 'pooled';
    else
        Fh = F(ismember(F.dgrp, sets{h}), :); Bh = B(ismember(B.dgrp, sets{h}), :);
        names = arrayfun(@(v) sprintf('DGRP %d', v), sets{h}, 'uni', 0);
        args = {'param', 'dgrp', 'max_levels', 20}; tag = sprintf('bylines_%d', h);
    end
    fh = fd_km_density('bouts', Fh, 'overlay', Bh, args{:}, 'col_names', names, 'split_by', '', 'export', false);
    ax = findobj(fh, 'Type', 'axes');
    xs = round(arrayfun(@(a) a.Position(1), ax), 3); ys = arrayfun(@(a) a.Position(2), ax);
    [~, ~, colk] = unique(xs); top = ys == max(ys);
    grey = [0.45 0.45 0.45];
    for i = 1:numel(ax)
        c = pal(colk(i), :);
        L = findobj(ax(i), 'Type', 'line');
        for j = 1:numel(L), if ~isequal(L(j).Color, grey), L(j).Color = c; end, end
        set(findobj(ax(i), 'Type', 'errorbar', '-not', 'Color', grey), 'Color', c, 'MarkerFaceColor', c);
        set(findobj(ax(i), 'Type', 'patch'), 'FaceColor', c);
        t = ax(i).Title.String;
        if iscell(t) && numel(t) >= 2
            tok = regexp(t{2}, '(\d+)% reach', 'tokens', 'once');
            ax(i).Title.String = {t{1}, sprintf('%s%% reach 10.5 s', tok{1})};
        end
        if top(i)
            set(ax(i), 'YScale', 'log'); ylim(ax(i), [1e-4 20]);
            set(ax(i), 'YTick', 10.^(-4:1), 'YTickLabelMode', 'auto');
        end
    end
    % log time axis; the 'end' bar (fraction at 10.5 s) is left off-axis, it is in the titles
    for i = 1:numel(ax)
        set(ax(i), 'XScale', 'log', 'XTick', [0.1 0.3 1 3 10], 'XTickLabel', {'0.1', '0.3', '1', '3', '10'});
        xlim(ax(i), [0.05 10.6]);
        if ys(i) ~= min(ys), ax(i).XTickLabel = {}; end
    end
    t0 = ax(top & colk == 1); t0.YTickLabelMode = 'auto';
    for i = find(top & colk > 1)', ax(i).YTickLabel = {}; end
    title(fh.Children(1), 'Loom-evoked (colour) vs baseline (grey)', 'FontSize', 16);
    name = sprintf('fd_km_density_loglog_%s', tag);
    exportgraphics(fh, fullfile(out_dir, [name '.png']), 'Resolution', 150);
    exportgraphics(fh, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
    close all
end
