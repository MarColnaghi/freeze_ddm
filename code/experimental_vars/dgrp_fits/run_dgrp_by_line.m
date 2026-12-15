out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
lines = unique(F.dgrp)';
halves = {lines(1:7), lines(8:14)};
pal = [0.12 0.47 0.71; 0.85 0.37 0.01; 0.17 0.63 0.17; 0.84 0.15 0.16; 0.58 0.40 0.74; 0.55 0.34 0.29; 0.89 0.47 0.76];
for h = 1:2
    Fh = F(ismember(F.dgrp, halves{h}), :);
    names = arrayfun(@(v) sprintf('DGRP %d', v), halves{h}, 'uni', 0);
    fh = fd_km_density('bouts', Fh, 'param', 'dgrp', 'max_levels', 20, 'col_names', names, ...
        'split_by', '', 'export', false);
    ax = findobj(fh, 'Type', 'axes');
    xs = arrayfun(@(a) a.Position(1), ax);
    [~, ~, colk] = unique(round(xs, 3));
    for i = 1:numel(ax)
        c = pal(colk(i), :);
        set(findobj(ax(i), 'Type', 'line'), 'Color', c);
        set(findobj(ax(i), 'Type', 'errorbar'), 'Color', c, 'MarkerFaceColor', c);
        set(findobj(ax(i), 'Type', 'patch'), 'FaceColor', c);
        t = ax(i).Title.String;
        if iscell(t) && numel(t) == 2
            tok = regexp(t{2}, '(\d+)% reach', 'tokens', 'once');
            ax(i).Title.String = {t{1}, sprintf('%s%% reach 10.5 s', tok{1})};
        end
    end
    title(fh.Children(1), 'DGRP loom-evoked freezes (slow loom), by line', 'FontSize', 16);
    name = sprintf('fd_km_density_bylines_%d', h);
    exportgraphics(fh, fullfile(out_dir, [name '.png']), 'Resolution', 150);
    exportgraphics(fh, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
    close all
end
