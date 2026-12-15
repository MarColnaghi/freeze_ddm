% Shared inverse-Gaussian long component across DGRP lines (exponential short per line)
out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
R = load(fullfile(out_dir, 'dgrp_loom_fits_expIG.mat'));
fps = 60; cap = 630; t0 = 3.5 / fps;
lines = unique(F.dgrp)'; nL = numel(lines);
opts = optimset('MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-6, 'TolFun', 1e-6, 'Display', 'off');
D = cell(nL, 1); nb = nan(nL, 1);
for l = 1:nL
    G = F(F.dgrp == lines(l), :);
    d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap); nb(l) = numel(d);
    [ud, ~, ic] = unique([d ev], 'rows'); [~, ~, fi] = unique(G.fly);
    D{l} = struct('d', ud(:,1), 'ev', logical(ud(:,2)), 'c', accumarray(ic, 1), 'ic', ic, 'fi', fi, 'nF', max(fi));
end
sepNLL = R.NLL(:)'; sepQ = R.Q;
excl = ismember(lines, [57 399]); inS = find(~excl);

% 1) per-line test inside the all-14 shared fit: 2*(NLL_shared_l - NLL_sep_l), ~chi2(2)
[g14, v14, ~, nll14] = fit_joint(1:nL, D, median(cell2mat(cellfun(@(q) q(2:3), sepQ(:), 'uni', 0)), 1), fps, t0, opts);
fprintf('Shared IG on all 14: mean %.2f s, shape %.2f\n', exp(g14(1)), exp(g14(2)));
fprintf('Per-line cost of forcing the shared long component (LR = 2 dNLL, 2 df):\n');
LR = 2 * (nll14 - sepNLL);
for l = 1:nL, fprintf('  DGRP%-4d LR %7.1f  p %.2g\n', lines(l), LR(l), 1 - chi2cdf(max(LR(l), 0), 2)); end

% 2) shared on 12 lines, 57 and 399 separate
[g12, v12, W12] = fit_joint(inS, D, g14, fps, t0, opts);
k_sep = 4 * nL; k_12 = 2 * numel(inS) + 2 + 4 * sum(excl); k_14 = 2 * nL + 2;
N = sum(nb);
NLL_sep = sum(sepNLL); NLL_12 = v12 + sum(sepNLL(excl)); NLL_14 = v14;
B = @(v, k) 2 * v + k * log(N);
fprintf('\nModel                          params   NLL        BIC      dBIC vs separate   LR test vs separate\n');
fprintf('all separate                  %4d  %9.1f  %9.0f\n', k_sep, NLL_sep, B(NLL_sep, k_sep));
fprintf('shared IG, all 14             %4d  %9.1f  %9.0f   %+6.0f        LR %.1f, df %d, p %.2g\n', k_14, NLL_14, B(NLL_14, k_14), ...
    B(NLL_14, k_14) - B(NLL_sep, k_sep), 2*(NLL_14 - NLL_sep), k_sep - k_14, 1 - chi2cdf(2*(NLL_14 - NLL_sep), k_sep - k_14));
fprintf('shared IG, 12 (57,399 own)    %4d  %9.1f  %9.0f   %+6.0f        LR %.1f, df %d, p %.2g\n', k_12, NLL_12, B(NLL_12, k_12), ...
    B(NLL_12, k_12) - B(NLL_sep, k_sep), 2*(NLL_12 - NLL_sep), k_sep - k_12, 1 - chi2cdf(2*(NLL_12 - NLL_sep), k_sep - k_12));
fprintf('Shared IG (12 lines): mean %.2f s, shape %.2f -> drift %.3f, bound %.2f\n', exp(g12(1)), exp(g12(2)), sqrt(exp(g12(2)))/exp(g12(1)), sqrt(exp(g12(2))));

% 3) fly bootstrap: refit the 12-line joint model and the 57/399 separate fits
nboot = 200;
Bg = nan(nboot, 2); BW = nan(nboot, numel(inS), 2); Bx = nan(nboot, 2, 4);
xid = find(excl);
parfor b = 1:nboot
    s = RandStream('mt19937ar', 'Seed', b);
    Db = D;
    for l = 1:nL
        w = accumarray(randi(s, D{l}.nF, D{l}.nF, 1), 1, [D{l}.nF 1]);
        Db{l}.c = accumarray(D{l}.ic, w(D{l}.fi), size(D{l}.c));
    end
    [gb, ~, Wb] = fit_joint(inS, Db, g12, fps, t0, opts);
    Bg(b, :) = exp(gb); BW(b, :, :) = Wb;
    xx = nan(2, 4);
    for j = 1:2
        q = fminsearch(@(q) nll(@(t, q) mixS(t, q, t0), q, Db{xid(j)}, fps, t0), sepQ{xid(j)}, opts);
        xx(j, :) = [lgt(q(1)) 1/exp(q(4)) exp(q(2)) exp(q(3))];
    end
    Bx(b, :, :) = xx;
end
ci = @(x) prctile(x, [2.5 97.5]);
fprintf('\nFly bootstrap (%d), 95%% CI\n', nboot);
c = ci(Bg(:,1)); fprintf('  shared IG mean  %.2f s [%.2f %.2f]\n', exp(g12(1)), c);
c = ci(Bg(:,2)); fprintf('  shared IG shape %.2f [%.2f %.2f]\n', exp(g12(2)), c);
fprintf('  per line: fraction short (exponential) [CI], short mean s [CI]\n');
for j = 1:numel(inS)
    c1 = ci(BW(:, j, 1)); c2 = ci(BW(:, j, 2));
    fprintf('  DGRP%-4d %.2f [%.2f %.2f]   %.3f [%.3f %.3f]\n', lines(inS(j)), W12(j, 1), c1, W12(j, 2), c2);
end
for j = 1:2
    q = sepQ{xid(j)}; est = [lgt(q(1)) 1/exp(q(4)) exp(q(2)) exp(q(3))]; cc = squeeze(Bx(:, j, :));
    fprintf('  DGRP%-4d own fit: short %.2f [%.2f %.2f], short mean %.3f [%.3f %.3f], IG mean %.2f [%.2f %.2f], shape %.2f [%.2f %.2f]\n', ...
        lines(xid(j)), est(1), ci(cc(:,1)), est(2), ci(cc(:,2)), est(3), ci(cc(:,3)), est(4), ci(cc(:,4)));
end
save(fullfile(out_dir, 'dgrp_shared_long_test.mat'), 'g14', 'g12', 'W12', 'LR', 'Bg', 'BW', 'Bx', 'lines', 'inS', 'xid', 'nb', 'sepQ');

% figure: per-line short fraction with CI (shared model) + 57/399 own fits; shared IG CI cloud
fh = figure('Color', 'w', 'Position', [100 100 1400 520]);
subplot(1, 2, 1); hold on
w = W12(:, 1); lo = prctile(BW(:,:,1), 2.5); hi = prctile(BW(:,:,1), 97.5);
[~, o] = sort(w); xs = 1:numel(o);
errorbar(xs, w(o), w(o) - lo(o)', hi(o)' - w(o), 'o', 'Color', [0.12 0.47 0.71], 'MarkerFaceColor', [0.12 0.47 0.71], 'CapSize', 0, 'LineWidth', 1.3);
labs = arrayfun(@(v) sprintf('%d', v), lines(inS(o)), 'uni', 0);
for j = 1:2
    q = sepQ{xid(j)}; e = lgt(q(1)); cc = ci(Bx(:, j, 1)); xs(end+1) = numel(inS) + j; %#ok<SAGROW>
    errorbar(xs(end), e, e - cc(1), cc(2) - e, 's', 'Color', [0.85 0.37 0.01], 'MarkerFaceColor', [0.85 0.37 0.01], 'CapSize', 0, 'LineWidth', 1.3);
    labs{end+1} = sprintf('%d*', lines(xid(j))); %#ok<SAGROW>
end
set(gca, 'XTick', xs, 'XTickLabel', labs, 'FontSize', 12, 'Box', 'off', 'TickDir', 'out'); xtickangle(45);
ylabel('Fraction of freezes in short (exponential) mode'); xlabel('DGRP line');
title({'Short-mode fraction, 95% fly-bootstrap CI', 'blue: shared long component; orange*: own long component'}, 'FontWeight', 'normal');
subplot(1, 2, 2); hold on
plot(Bg(:,1), Bg(:,2), '.', 'Color', [0.6 0.6 0.6]);
plot(exp(g12(1)), exp(g12(2)), 'o', 'MarkerFaceColor', [0.12 0.47 0.71], 'Color', 'k', 'MarkerSize', 8);
for j = 1:2
    plot(Bx(:, j, 3), Bx(:, j, 4), '.', 'Color', [0.85 0.37 0.01] * (0.6 + 0.4 * (j == 1)));
    q = sepQ{xid(j)}; plot(exp(q(2)), exp(q(3)), 's', 'MarkerFaceColor', [0.85 0.37 0.01], 'Color', 'k', 'MarkerSize', 8);
    text(exp(q(2)), exp(q(3)), sprintf('  DGRP %d', lines(xid(j))), 'FontSize', 11);
end
text(exp(g12(1)), exp(g12(2)), '  shared (12 lines)', 'FontSize', 11);
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 12, 'Box', 'off', 'TickDir', 'out');
xlabel('Long component: IG mean (s)'); ylabel('Long component: IG shape');
title('Long-component parameters, fly bootstrap', 'FontWeight', 'normal');
exportgraphics(fh, fullfile(out_dir, 'dgrp_shared_long_test.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'dgrp_shared_long_test.pdf'), 'ContentType', 'vector');

% ===================== helpers =====================
function y = lgt(x), y = 1 ./ (1 + exp(-x)); end
function S = ig_surv(t, m, lam)
t = max(t, 1e-9); r = sqrt(lam ./ t);
A = 0.5 * erfc(-(r .* (t / m - 1)) / sqrt(2));
B = 0.5 * erfcx(r .* (t / m + 1) / sqrt(2)) .* exp(-lam * (t / m - 1).^2 ./ (2 * t));
S = max(1 - A - B, 0);
end
function S = mixS(t, q, t0)
S = lgt(q(1)) * exp(-exp(q(4)) * (t - t0)) + (1 - lgt(q(1))) * ig_surv(t, exp(q(2)), exp(q(3)));
end
function v = nll(Sfun, q, D, fps, t0)
S0 = Sfun(t0, q); Sa = Sfun((D.d - 0.5) / fps, q); Sb = Sfun((D.d + 0.5) / fps, q);
L = Sa / S0; L(D.ev) = (Sa(D.ev) - Sb(D.ev)) / S0;
v = -sum(D.c .* log(max(L, realmin))); if ~isfinite(v), v = 1e12; end
end
function [v, W, per, X] = inner(g, idx, D, fps, t0, opts, X0)
v = 0; W = nan(numel(idx), 2); per = nan(1, numel(idx)); X = nan(numel(idx), 2);
for j = 1:numel(idx)
    S = @(t, x) mixS(t, [x(1) g(1) g(2) x(2)], t0);
    [x, vl] = fminsearch(@(x) nll(S, x, D{idx(j)}, fps, t0), X0(j, :), opts);
    v = v + vl; per(j) = vl; W(j, :) = [lgt(x(1)) 1/exp(x(2))]; X(j, :) = x;
end
end
function [g, v, W, per] = fit_joint(idx, D, g0, fps, t0, opts)
X0 = repmat([0 log(5)], numel(idx), 1);
f = @(g) inner(g, idx, D, fps, t0, opts, X0);
o = optimset(opts, 'MaxFunEvals', 400, 'TolX', 1e-4, 'TolFun', 1e-3);
g = fminsearch(f, g0, o);
[~, ~, ~, X0] = inner(g, idx, D, fps, t0, opts, X0);
f = @(g) inner(g, idx, D, fps, t0, opts, X0);
g = fminsearch(f, g, o);
[v, W, per] = inner(g, idx, D, fps, t0, opts, X0);
end
