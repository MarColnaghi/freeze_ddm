out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
R = load(fullfile(out_dir, 'dgrp_loom_fits_expIG_from0p2s.mat'));
H = load(fullfile(out_dir, 'dgrp_shared_long_test_from0p2s.mat'));
fps = 60; cap = 630; mind = 12; t0 = (mind - 0.5) / fps;
F = F(round(F.durations) >= mind, :); lg = @(x) 1 ./ (1 + exp(-x));
E = unique([mind:8:60, 60:15:120, 120:30:240, 240:60:600, cap]);   % bin edges (frames)
Te = (E - 0.5) / fps; C = (Te(1:end-1) + Te(2:end)) / 2;
tt = linspace(t0, cap / fps, 2000); tm = (tt(1:end-1) + tt(2:end)) / 2;
c1 = [0.85 0.37 0.01]; c2 = [0.12 0.47 0.71];
nL = numel(H.lines); D = cell(nL, 1);
for l = 1:nL
    G = F(F.dgrp == H.lines(l), :);
    d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap);
    n_end = accumarray(d + 1, 1, [cap + 1, 1]); n_ev = accumarray(d(ev) + 1, 1, [cap + 1, 1]);
    nr = flipud(cumsum(flipud(n_end))); h = zeros(cap + 1, 1); ok = nr > 0; h(ok) = n_ev(ok) ./ nr(ok);
    Skm = cumprod(1 - h)';
    dens = (Skm(E(1:end-1)) - Skm(E(2:end))) ./ diff(Te);
    nev = arrayfun(@(j) sum(n_ev(E(j) + 1:E(j + 1))), 1:numel(E) - 1);
    tar = arrayfun(@(j) sum(nr(E(j) + 1:E(j + 1))), 1:numel(E) - 1) / fps;
    % shared model
    w = H.W14(l, 1); k = 1 / H.W14(l, 2); m_ = exp(H.g14(1)); la = exp(H.g14(2));
    S1 = w * exp(-k * (tt - t0)); S2 = (1 - w) * ig_surv(tt, m_, la); S0 = S1(1) + S2(1);
    % separate model
    q = R.Q{R.lines == H.lines(l)}; ws = lg(q(1));
    Ss = ws * exp(-exp(q(4)) * (tt - t0)) + (1 - ws) * ig_surv(tt, exp(q(2)), exp(q(3))); Ss = Ss / Ss(1);
    D{l} = struct('dens', dens, 'haz', nev ./ tar, 'hse', sqrt(nev) ./ tar, ...
        'f', -diff(S1 + S2) ./ diff(tt) / S0, 'f1', -diff(S1) ./ diff(tt) / S0, 'f2', -diff(S2) ./ diff(tt) / S0, ...
        'hz', -diff(S1 + S2) ./ diff(tt) ./ ((S1(1:end-1) + S2(1:end-1) + S1(2:end) + S2(2:end)) / 2), ...
        'fs', -diff(Ss) ./ diff(tt), 'hs', -diff(Ss) ./ diff(tt) ./ ((Ss(1:end-1) + Ss(2:end)) / 2), 'w', w, 'ms', 1 / k);
end
for kind = ["density" "hazard"]
    fh = figure('Color', 'w', 'Position', [50 50 1800 950]);
    tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
    for l = 1:nL
        Z = D{l}; ax = nexttile(tl); hold(ax, 'on');
        if kind == "density"
            plot(ax, C, Z.dens, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerSize', 4);
            plot(ax, tm, Z.f1, '--', 'Color', c1, 'LineWidth', 1.3);
            plot(ax, tm, Z.f2, '--', 'Color', c2, 'LineWidth', 1.3);
            plot(ax, tm, Z.fs, ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.5);
            plot(ax, tm, Z.f, '-', 'Color', 'k', 'LineWidth', 1.6);
            ylim(ax, [0 3]); yt = 'Density (1/s)';
        else
            errorbar(ax, C, Z.haz, Z.hse, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerSize', 4, 'CapSize', 0);
            plot(ax, tm, Z.hs, ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.5);
            plot(ax, tm, Z.hz, '-', 'Color', 'k', 'LineWidth', 1.6);
            ylim(ax, [0 3.5]); yt = 'Break rate (1/s)';
        end
        set(ax, 'FontSize', 11, 'Box', 'off', 'TickDir', 'out'); xlim(ax, [0 10.5]);
        title(ax, sprintf('DGRP %d  (n = %d)', H.lines(l), H.nb(l)), 'FontWeight', 'normal');
        yl = ylim(ax); text(ax, 10.3, 0.95 * yl(2), sprintf('short %.0f%%, mean %.2f s', 100 * Z.w, Z.ms), ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 10);
    end
    ax = nexttile(tl); axis(ax, 'off'); hold(ax, 'on');
    if kind == "density"
        hh = [plot(ax, nan, nan, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7]), plot(ax, nan, nan, '-k', 'LineWidth', 2), ...
              plot(ax, nan, nan, '--', 'Color', c1, 'LineWidth', 2), plot(ax, nan, nan, '--', 'Color', c2, 'LineWidth', 2), ...
              plot(ax, nan, nan, ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 2)];
        lab = {'loom-evoked (KM density)', 'shared-long fit (total)', '  short: exponential (per line)', ...
               sprintf('  long: shared IG, mean %.1f s, shape %.2f', exp(H.g14(1)), exp(H.g14(2))), 'separate fit per line'};
    else
        hh = [plot(ax, nan, nan, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7]), plot(ax, nan, nan, '-k', 'LineWidth', 2), ...
              plot(ax, nan, nan, ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 2)];
        lab = {'breaks / time at risk (± Poisson SE)', 'shared-long fit', 'separate fit per line'};
    end
    legend(ax, hh, lab, 'Location', 'west', 'Box', 'off', 'FontSize', 12);
    xlabel(tl, 'Freeze duration (s)', 'FontSize', 14); ylabel(tl, yt, 'FontSize', 14);
    title(tl, sprintf('DGRP loom-evoked freezes >= 0.2 s, %s: one inverse-Gaussian long mode shared by all 14 lines', kind), 'FontSize', 15);
    nm = fullfile(out_dir, sprintf('dgrp_loom_fits_sharedIG_%s_linear_from0p2s', kind));
    exportgraphics(fh, [nm '.png'], 'Resolution', 150); exportgraphics(fh, [nm '.pdf'], 'ContentType', 'vector');
end
function S = ig_surv(t, m, lam)
t = max(t, 1e-9); r = sqrt(lam ./ t);
A = 0.5 * erfc(-(r .* (t / m - 1)) / sqrt(2));
B = 0.5 * erfcx(r .* (t / m + 1) / sqrt(2)) .* exp(-lam * (t / m - 1).^2 ./ (2 * t));
S = max(1 - A - B, 0);
end
