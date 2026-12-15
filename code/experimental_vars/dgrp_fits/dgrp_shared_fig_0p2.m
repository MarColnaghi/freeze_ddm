out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
R = load(fullfile(out_dir, 'dgrp_loom_fits_expIG_from0p2s.mat')); H = load(fullfile(out_dir, 'dgrp_shared_long_test_from0p2s.mat'));
fps = 60; cap = 630; mind = 12; t0 = (mind - 0.5) / fps;
F = F(round(F.durations) >= mind, :); lg = @(x) 1 ./ (1 + exp(-x));
fe = unique(round(logspace(log10(mind), log10(cap + 1), 28))); Te = (fe - 0.5) / fps; C = sqrt(Te(1:end-1) .* Te(2:end));
fh = figure('Color', 'w', 'Position', [50 50 1800 950]);
tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
c1 = [0.85 0.37 0.01]; c2 = [0.12 0.47 0.71];
for l = 1:numel(R.lines)
    G = F(F.dgrp == R.lines(l), :);
    d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap);
    n_end = accumarray(d + 1, 1, [cap + 1, 1]); n_ev = accumarray(d(ev) + 1, 1, [cap + 1, 1]);
    nr = flipud(cumsum(flipud(n_end))); h = zeros(cap + 1, 1); ok = nr > 0; h(ok) = n_ev(ok) ./ nr(ok);
    Skm = cumprod(1 - h)'; dens = (Skm(fe(1:end-1)) - Skm(fe(2:end))) ./ diff(Te); dens(dens <= 0) = NaN;
    qs = R.Q{l}; ws = lg(qs(1)); Ss = ws * exp(-exp(qs(4)) * (Te - t0)) + (1 - ws) * ig_surv(Te, exp(qs(2)), exp(qs(3))); Ss0 = ws + (1 - ws) * ig_surv(t0, exp(qs(2)), exp(qs(3)));
    w = H.W14(l, 1); k = 1 / H.W14(l, 2); m_ = exp(H.g14(1)); la = exp(H.g14(2));
    S1 = w * exp(-k * (Te - t0)); S2 = (1 - w) * ig_surv(Te, m_, la); S0 = w + (1 - w) * ig_surv(t0, m_, la);
    ax = nexttile(tl); hold(ax, 'on');
    plot(ax, C, dens, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerSize', 4);
    plot(ax, C, -diff(S1 + S2) ./ diff(Te) / S0, '-', 'Color', 'k', 'LineWidth', 1.8);
    plot(ax, C, -diff(Ss) ./ diff(Te) / Ss0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
    p1 = -diff(S1) ./ diff(Te) / S0; p1(p1 < 1e-6) = NaN;
    plot(ax, C, p1, '--', 'Color', c1, 'LineWidth', 1.5);
    plot(ax, C, -diff(S2) ./ diff(Te) / S0, '--', 'Color', c2, 'LineWidth', 1.5);
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', 11, 'Box', 'off', 'TickDir', 'out', 'XTick', [0.1 1 10], 'XTickLabel', {'0.1', '1', '10'});
    xlim(ax, [0.05 11]); ylim(ax, [1e-4 10]);
    title(ax, sprintf('DGRP %d  (n = %d)', R.lines(l), R.nb(l)), 'FontWeight', 'normal');
    text(ax, 0.06, 1.5e-4, sprintf('short: %.0f%%, mean %.2f s\nLR vs own long: %.1f', 100 * w, 1 / k, H.LR(l)), ...
        'FontSize', 9, 'VerticalAlignment', 'bottom');
end
ax = nexttile(tl); axis(ax, 'off'); hold(ax, 'on');
hh = [plot(ax, nan, nan, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7]), plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', 2), ...
      plot(ax, nan, nan, '--', 'Color', c1, 'LineWidth', 2), plot(ax, nan, nan, '--', 'Color', c2, 'LineWidth', 2), ...
      plot(ax, nan, nan, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 2)];
legend(ax, hh, {'loom-evoked (KM density)', 'shared-long fit (total)', '  short: exponential (per line)', sprintf('  long: shared IG, mean %.1f s, shape %.2f', exp(H.g14(1)), exp(H.g14(2))), 'separate fit per line'}, ...
    'Location', 'west', 'Box', 'off', 'FontSize', 12);
xlabel(tl, 'Freeze duration (s)', 'FontSize', 14); ylabel(tl, 'Density (1/s)', 'FontSize', 14);
title(tl, 'DGRP loom-evoked freezes, freezes >= 0.2 s: one inverse-Gaussian long mode shared by all 14 lines; per line only the short fraction and short mean', 'FontSize', 15);
exportgraphics(fh, fullfile(out_dir, 'dgrp_loom_fits_sharedIG_from0p2s.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'dgrp_loom_fits_sharedIG_from0p2s.pdf'), 'ContentType', 'vector');
function S = ig_surv(t, m, lam)
t = max(t, 1e-9); r = sqrt(lam ./ t);
A = 0.5 * erfc(-(r .* (t / m - 1)) / sqrt(2));
B = 0.5 * erfcx(r .* (t / m + 1) / sqrt(2)) .* exp(-lam * (t / m - 1).^2 ./ (2 * t));
S = max(1 - A - B, 0);
end
