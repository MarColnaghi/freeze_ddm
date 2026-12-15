out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
load(fullfile(out_dir, 'dgrp_bsl_bouts_mindur4.mat'), 'B');
fps = 60; cap = 630;
E = unique([4:8:60, 60:15:120, 120:30:240, 240:60:600, cap + 1]);
T = (E - 0.5) / fps; Wd = diff(T);
lines = unique(F.dgrp)'; nL = numel(lines);
cm = turbo(nL + 2); cm = cm(2:end-1, :);
fh = figure('Color', 'w', 'Position', [100 100 900 700]); hold on
x = reshape([T(1:end-1); T(2:end)], 1, []);
dB = dens(B, E, cap, Wd);
plot(x, reshape([dB; dB], 1, []), 'Color', [0.5 0.5 0.5], 'LineWidth', 3);
for l = 1:nL
    d = dens(F(F.dgrp == lines(l), :), E, cap, Wd);
    plot(x, reshape([d; d], 1, []), 'Color', cm(l, :), 'LineWidth', 1.5);
end
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 14, 'Box', 'off', 'TickDir', 'out', ...
    'XTick', [0.1 0.3 1 3 10], 'XTickLabel', {'0.1', '0.3', '1', '3', '10'});
xlim([0.05 10.6]); ylim([1e-4 10]);
xlabel('Time in freeze (s)'); ylabel('Density (1/s), censoring-corrected');
legend([{'baseline (all lines)'}, arrayfun(@(v) sprintf('DGRP %d', v), lines, 'uni', 0)], ...
    'Location', 'eastoutside', 'Box', 'off', 'FontSize', 11);
title('DGRP loom-evoked freeze durations, all lines', 'FontWeight', 'normal');
exportgraphics(fh, fullfile(out_dir, 'fd_km_density_loglog_overlay.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'fd_km_density_loglog_overlay.pdf'), 'ContentType', 'vector');

function dd = dens(G, E, cap, Wd)
d = min(round(G.durations), cap); ev = ~logical(G.is_censored) & round(G.durations) < cap;
n_end = accumarray(d + 1, 1, [cap + 1, 1]); n_ev = accumarray(d(ev) + 1, 1, [cap + 1, 1]);
nr = flipud(cumsum(flipud(n_end))); h = zeros(cap + 1, 1); ok = nr > 0; h(ok) = n_ev(ok) ./ nr(ok);
S = cumprod(1 - h)';
dd = (S(E(1:end-1)) - S(E(2:end))) ./ Wd; dd(dd <= 0) = NaN;
end
