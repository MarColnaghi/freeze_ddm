% DGRP loom-evoked freeze durations: KM density, hazard, at risk (fd_km_density)
out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
bouts = loom_evoked_data('dataset', 'DGRP');
F = loom_evoked_freezes(bouts, 'already_frozen', false, 'min_dur', 4, 'contact_threshold', 70);
save(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
fprintf('DGRP freezes: %d, flies %d, lines %d\n', height(F), numel(unique(F.fly)), numel(unique(F.dgrp)));
% pooled over lines, slow vs fast
fh = fd_km_density('bouts', F, 'param', 'ls', 'split_by', '', 'export', false);
exportgraphics(fh, fullfile(out_dir, 'fd_km_density_ls_DGRPpooled.png'), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, 'fd_km_density_ls_DGRPpooled.pdf'), 'ContentType', 'vector');
close all
% one figure per line, slow vs fast
fh = fd_km_density('bouts', F, 'param', 'ls', 'split_by', 'dgrp', 'export', false);
lines = unique(F.dgrp)';
for g = 1:numel(fh)
    name = sprintf('fd_km_density_ls_DGRP%d', lines(g));
    exportgraphics(fh(g), fullfile(out_dir, [name '.png']), 'Resolution', 200);
    exportgraphics(fh(g), fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
end
fprintf('saved to %s\n', out_dir);
