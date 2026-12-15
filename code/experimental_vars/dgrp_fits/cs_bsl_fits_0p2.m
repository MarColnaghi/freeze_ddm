out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/CS';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
bf = fullfile(out_dir, 'cs_bsl_bouts_mindur4_ct70.mat');
if isfile(bf), load(bf, 'B'); else
    bouts = loom_evoked_data('dataset', 'CS');
    B = loom_evoked_bouts(bouts, 'period', 'bsl', 'min_dur', 4, 'contact_threshold', 70);
    save(bf, 'B');
end
fps = 60; cap = 630; mind = 12; t0 = (mind - 0.5) / fps;
B = B(round(B.durations) >= mind, :);
fprintf('CS baseline bouts %d, flies %d; contact-censored %d (%.1f%%), other censored %d, >= cap %d\n', height(B), numel(unique(B.fly)), ...
    sum(B.censored_contacts), 100 * mean(B.censored_contacts), sum(B.is_censored & ~B.censored_contacts), sum(B.durations >= cap));
Sf = {@(t, p) exp(-p(1) * (t - t0)), @(t, p) (t / t0) .^ (-p(1)), @(t, p) (1 + (t - t0) / p(2)) .^ (-p(1)), ...
      @(t, p) exp(-((t - t0) / p(2)) .^ p(1)), ...
      @(t, p) (p(1) / (1 + p(1))) * exp(-p(2) * (t - t0)) + (1 / (1 + p(1))) * exp(-p(3) * (t - t0))};
mname = {'exponential', 'power law', 'Lomax', 'Weibull', '2-exp mixture'}; np = [1 1 2 2 3]; nM = 5;
p0 = {log(5), log(1.5), [log(1.5) log(0.1)], [log(0.6) log(0.1)], [log(3) log(10) log(1)]};
opts = optimset('MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-8, 'TolFun', 1e-8, 'Display', 'off');
grp = {'all CS', 'slow-loom recordings', 'fast-loom recordings'};
sel = {true(height(B), 1), B.ls == 0, B.ls == 1};
fe = unique(round(logspace(log10(mind), log10(cap + 1), 28))); Te = (fe - 0.5) / fps; C = sqrt(Te(1:end-1) .* Te(2:end));
P = cell(3, nM); NLL = nan(3, nM); nb = nan(3, 1); Dd = nan(3, numel(fe) - 1); Dm = nan(3, numel(fe) - 1, nM); Dg = cell(3, 1);
for g = 1:3
    G = B(sel{g}, :);
    d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap); nb(g) = numel(d);
    [ud, ~, ic] = unique([d ev], 'rows'); [~, ~, fi] = unique(G.fly);
    Dg{g} = struct('d', ud(:,1), 'ev', logical(ud(:,2)), 'c', accumarray(ic, 1), 'ic', ic, 'fi', fi, 'nF', max(fi));
    for m = 1:nM
        f = @(q) nll(Sf{m}, exp(q), Dg{g}, fps, t0);
        [q, v] = fminsearch(f, p0{m}, opts); [q, v] = fminsearch(f, q, opts);
        P{g, m} = exp(q); NLL(g, m) = v;
        S = Sf{m}(Te, P{g, m}) / Sf{m}(t0, P{g, m}); Dm(g, :, m) = -diff(S) ./ diff(Te);
    end
    n_end = accumarray(d + 1, 1, [cap + 1, 1]); n_ev = accumarray(d(ev) + 1, 1, [cap + 1, 1]);
    nr = flipud(cumsum(flipud(n_end))); h = zeros(cap + 1, 1); ok = nr > 0; h(ok) = n_ev(ok) ./ nr(ok);
    Skm = cumprod(1 - h)'; Dd(g, :) = (Skm(fe(1:end-1)) - Skm(fe(2:end))) ./ diff(Te);
end
Dd(Dd <= 0) = NaN;
BIC = 2 * NLL + np .* log(nb);
fprintf('\n%-22s %7s | %7s | %5s | %14s | %14s | %s\n', 'group', 'n', 'exp /s', 'PL a', 'Lomax a, th', 'Weib k, s', 'mix w, l1, l2');
for g = 1:3
    q = P{g,5};
    fprintf('%-22s %7d | %7.2f | %5.2f | %5.2f, %6.3f | %5.2f, %6.3f | %.2f, %.1f, %.2f\n', grp{g}, nb(g), P{g,1}, P{g,2}, P{g,3}, P{g,4}, q(1)/(1+q(1)), q(2), q(3));
end
fprintf('\ndelta BIC to best:\n%-22s', ''); fprintf('%14s', mname{:}); fprintf('\n');
for g = 1:3, fprintf('%-22s', grp{g}); fprintf('%14.0f', BIC(g,:) - min(BIC(g,:))); fprintf('\n'); end
% fly bootstrap, all CS, Lomax and Weibull
nboot = 200; BL = nan(nboot, 2); BW = nan(nboot, 2); D1 = Dg{1};
parfor b = 1:nboot
    s = RandStream('mt19937ar', 'Seed', b);
    w = accumarray(randi(s, D1.nF, D1.nF, 1), 1, [D1.nF 1]);
    Db = D1; Db.c = accumarray(D1.ic, w(D1.fi), size(D1.c));
    BL(b, :) = exp(fminsearch(@(q) nll(Sf{3}, exp(q), Db, fps, t0), log(P{1,3}), opts));
    BW(b, :) = exp(fminsearch(@(q) nll(Sf{4}, exp(q), Db, fps, t0), log(P{1,4}), opts));
end
fprintf('\nFly bootstrap (all CS): Lomax alpha %.2f [%.2f %.2f], theta %.3f [%.3f %.3f]\n', P{1,3}(1), prctile(BL(:,1), [2.5 97.5]), P{1,3}(2), prctile(BL(:,2), [2.5 97.5]));
dg = load('/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP/dgrp_bsl_fits_exp_powerlaw_from0p2s.mat');
aD = cellfun(@(p) p(1), dg.P(:, 3)); tD = cellfun(@(p) p(2), dg.P(:, 3));
fprintf('DGRP lines for comparison: Lomax alpha %.2f-%.2f, theta %.3f-%.3f\n', min(aD), max(aD), min(tD), max(tD));
save(fullfile(out_dir, 'cs_bsl_fits_from0p2s.mat'), 'P', 'NLL', 'BIC', 'nb', 'grp', 'mname', 'BL', 'BW');
% figure
fh = figure('Color', 'w', 'Position', [50 50 1700 520]);
tl = tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
mc = [0.85 0.37 0.01; 0.12 0.47 0.71; 0.17 0.63 0.17; 0.58 0.40 0.74; 0.84 0.15 0.16]; ls_ = {'-', '-', '-', '--', ':'};
for g = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    plot(ax, C, Dd(g, :), 'o', 'Color', 'k', 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerSize', 4);
    for m = 1:nM, plot(ax, C, squeeze(Dm(g, :, m)), ls_{m}, 'Color', mc(m, :), 'LineWidth', 1.6); end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', 12, 'Box', 'off', 'TickDir', 'out', 'XTick', [0.1 1 10], 'XTickLabel', {'0.1', '1', '10'});
    xlim(ax, [0.05 11]); ylim(ax, [1e-6 30]);
    [~, bm] = min(BIC(g, :));
    if g == 1, legend(ax, [{'data (KM density)'}, mname], 'Location', 'northeast', 'Box', 'off', 'FontSize', 10); end
    title(ax, sprintf('%s (n = %d)', grp{g}, nb(g)), 'FontWeight', 'normal');
    text(ax, 0.06, 3e-6, sprintf('best (BIC): %s\nLomax \\alpha = %.2f, \\theta = %.3f s', mname{bm}, P{g,3}), 'FontSize', 10, 'VerticalAlignment', 'bottom');
end
ax = nexttile(tl); hold(ax, 'on');
plot(ax, aD, tD, 'o', 'Color', [0.5 0.5 0.5], 'MarkerFaceColor', [0.8 0.8 0.8]);
text(ax, aD, tD, arrayfun(@(v) sprintf('  %d', v), dg.lines, 'uni', 0), 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
plot(ax, BL(:,1), BL(:,2), '.', 'Color', [0.12 0.47 0.71 0.3]);
plot(ax, P{1,3}(1), P{1,3}(2), 's', 'MarkerFaceColor', [0.12 0.47 0.71], 'Color', 'k', 'MarkerSize', 9);
for g = 2:3, plot(ax, P{g,3}(1), P{g,3}(2), '^', 'MarkerFaceColor', mc(g+2, :), 'Color', 'k', 'MarkerSize', 7); end
legend(ax, {'DGRP lines', 'CS bootstrap', 'CS all', 'CS slow-loom rec.', 'CS fast-loom rec.'}, 'Location', 'best', 'Box', 'off');
xlabel(ax, 'Lomax \alpha'); ylabel(ax, 'Lomax \theta (s)'); set(ax, 'FontSize', 12, 'Box', 'off', 'TickDir', 'out');
title(ax, 'Baseline Lomax: CS vs DGRP', 'FontWeight', 'normal');
xlabel(tl, 'Bout duration (s)  [first three panels]', 'FontSize', 13);
title(tl, 'CS baseline immobility: ML fits (bouts >= 0.2 s, contacts censored; params: exp 1, PL 1, Lomax 2, Weibull 2, mixture 3)', 'FontSize', 14);
exportgraphics(fh, fullfile(out_dir, 'cs_bsl_fits_from0p2s.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'cs_bsl_fits_from0p2s.pdf'), 'ContentType', 'vector');

function v = nll(Sfun, p, D, fps, t0)
S0 = Sfun(t0, p); Sa = Sfun((D.d - 0.5) / fps, p); Sb = Sfun((D.d + 0.5) / fps, p);
L = Sa / S0; L(D.ev) = (Sa(D.ev) - Sb(D.ev)) / S0;
v = -sum(D.c .* log(max(L, realmin))); if ~isfinite(v), v = 1e12; end
end
