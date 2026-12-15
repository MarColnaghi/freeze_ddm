out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_bsl_bouts_mindur4.mat'), 'B');
fps = 60; cap = 630; mind = 12; t0 = (mind - 0.5) / fps;
B = B(round(B.durations) >= mind, :);
lines = unique(B.dgrp)'; nL = numel(lines);
% survival functions, t in s, valid for t >= t0
Sf = {@(t, p) exp(-p(1) * (t - t0)), ...                         % exponential, rate p1
      @(t, p) (t / t0) .^ (-p(1)), ...                           % power law, exponent p1 (density ~ t^-(p1+1))
      @(t, p) (1 + (t - t0) / p(2)) .^ (-p(1)), ...              % Lomax, exponent p1, scale p2
      @(t, p) exp(-((t - t0) / p(2)) .^ p(1)), ...               % Weibull, shape p1 (<1 = stretched), scale p2
      @(t, p) (p(1) / (1 + p(1))) * exp(-p(2) * (t - t0)) + (1 / (1 + p(1))) * exp(-p(3) * (t - t0))};  % 2-exp mixture
mname = {'exponential', 'power law', 'Lomax', 'Weibull', '2-exp mixture'}; np = [1 1 2 2 3]; nM = 5;
p0 = {log(5), log(1.5), [log(1.5) log(0.1)], [log(0.6) log(0.1)], [log(3) log(10) log(1)]};
P = cell(nL, nM); NLL = nan(nL, nM); nb = nan(nL, 1);
fe = unique(round(logspace(log10(mind), log10(cap + 1), 28)));   % display bins, frames
Te = (fe - 0.5) / fps;
Dd = nan(nL, numel(fe) - 1); Dm = nan(nL, numel(fe) - 1, nM);
opts = optimset('MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-8, 'TolFun', 1e-8);
for l = 1:nL
    G = B(B.dgrp == lines(l), :);
    d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap);
    nb(l) = numel(d);
    [ud, ~, ic] = unique([d ev], 'rows'); cnt = accumarray(ic, 1);
    dd = ud(:, 1); ee = logical(ud(:, 2));
    for m = 1:nM
        f = @(q) nll(Sf{m}, exp(q), dd, ee, cnt, fps, t0);
        [q, v] = fminsearch(f, p0{m}, opts);
        [q, v] = fminsearch(f, q, opts);
        P{l, m} = exp(q); NLL(l, m) = v;
        S = Sf{m}(Te, P{l, m});
        Dm(l, :, m) = -diff(S) ./ diff(Te);
    end
    % KM density on the display bins
    n_end = accumarray(d + 1, 1, [cap + 1, 1]); n_ev = accumarray(d(ev) + 1, 1, [cap + 1, 1]);
    nr = flipud(cumsum(flipud(n_end))); h = zeros(cap + 1, 1); ok = nr > 0; h(ok) = n_ev(ok) ./ nr(ok);
    Skm = cumprod(1 - h)';                      % Skm(j+1) = P(D > j)
    Dd(l, :) = (Skm(fe(1:end-1)) - Skm(fe(2:end))) ./ diff(Te);
end
AIC = 2 * NLL + 2 * np; BIC = 2 * NLL + np .* log(nb);
fprintf('%-8s %7s | %8s | %6s | %15s | %15s | %s\n', 'line', 'n', 'exp /s', 'PL a', 'Lomax a, th(s)', 'Weib k, s(s)', 'mixture w, l1, l2 (/s)');
for l = 1:nL
    q = P{l,5}; w = q(1) / (1 + q(1));
    fprintf('DGRP%-4d %7d | %8.2f | %6.2f | %6.2f, %6.3f | %6.2f, %6.3f | %.2f, %.1f, %.2f\n', lines(l), nb(l), P{l,1}, P{l,2}, ...
        P{l,3}(1), P{l,3}(2), P{l,4}(1), P{l,4}(2), w, q(2), q(3));
end
fprintf('\ndelta BIC relative to the best model of each line (0 = best):\n%-8s', 'line'); fprintf('%14s', mname{:}); fprintf('\n');
for l = 1:nL
    fprintf('DGRP%-4d', lines(l)); fprintf('%14.0f', BIC(l,:) - min(BIC(l,:))); fprintf('\n');
end
fprintf('\ndelta AIC relative to best:\n');
for l = 1:nL
    fprintf('DGRP%-4d', lines(l)); fprintf('%14.0f', AIC(l,:) - min(AIC(l,:))); fprintf('\n');
end
% figure: 14 panels
fh = figure('Color', 'w', 'Position', [50 50 1800 950]);
tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
C = sqrt(Te(1:end-1) .* Te(2:end));
mc = [0.85 0.37 0.01; 0.12 0.47 0.71; 0.17 0.63 0.17; 0.58 0.40 0.74; 0.84 0.15 0.16];
ls_ = {'-', '-', '-', '--', ':'};
for l = 1:nL
    ax = nexttile(tl); hold(ax, 'on');
    plot(ax, C, Dd(l, :), 'o', 'Color', 'k', 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerSize', 4);
    for m = 1:nM, plot(ax, C, squeeze(Dm(l, :, m)), ls_{m}, 'Color', mc(m, :), 'LineWidth', 1.6); end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', 11, 'Box', 'off', 'TickDir', 'out', ...
        'XTick', [0.1 1 10], 'XTickLabel', {'0.1', '1', '10'});
    xlim(ax, [0.05 11]); ylim(ax, [1e-6 30]);
    title(ax, sprintf('DGRP %d  (n = %d)', lines(l), nb(l)), 'FontWeight', 'normal');
    [~, best] = min(BIC(l, :));
    text(ax, 0.06, 3e-6, sprintf('best (BIC): %s', mname{best}), 'FontSize', 10, 'VerticalAlignment', 'bottom');
end
ax = nexttile(tl); axis(ax, 'off'); hold(ax, 'on');
h0 = plot(ax, nan, nan, 'o', 'Color', 'k', 'MarkerFaceColor', [0.6 0.6 0.6]);
hm = gobjects(1, nM); for m = 1:nM, hm(m) = plot(ax, nan, nan, ls_{m}, 'Color', mc(m, :), 'LineWidth', 2); end
legend(ax, [h0 hm], [{'baseline (KM density)'}, mname], 'Location', 'west', 'Box', 'off', 'FontSize', 12);
xlabel(tl, 'Bout duration (s)', 'FontSize', 14); ylabel(tl, 'Density (1/s)', 'FontSize', 14);
title(tl, 'DGRP baseline immobility: ML fits per line (bouts >= 4 frames; params: exp 1, PL 1, Lomax 2, Weibull 2, mixture 3)', 'FontSize', 15);
exportgraphics(fh, fullfile(out_dir, 'dgrp_bsl_fits_exp_powerlaw_from0p2s.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'dgrp_bsl_fits_exp_powerlaw_from0p2s.pdf'), 'ContentType', 'vector');
save(fullfile(out_dir, 'dgrp_bsl_fits_exp_powerlaw_from0p2s.mat'), 'P', 'NLL', 'AIC', 'BIC', 'lines', 'nb', 'mname');

function v = nll(Sfun, p, d, ev, cnt, fps, t0)
% whole-frame interval likelihood, conditioned on D >= min_dur
S0 = Sfun(t0, p);
Sa = Sfun((d - 0.5) / fps, p); Sb = Sfun((d + 0.5) / fps, p);
L = zeros(size(d));
L(ev) = (Sa(ev) - Sb(ev)) / S0; L(~ev) = Sa(~ev) / S0;
v = -sum(cnt .* log(max(L, realmin)));
end
