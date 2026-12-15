% Loom-evoked freeze durations per DGRP line as a mixture:
%   short: the line's baseline Lomax (alpha, theta fixed from dgrp_bsl_fits)
%   long : exponential | inverse Gaussian (DDM first passage) | Lomax
% plus references (single Lomax, free short + IG long) and a joint fit with
% the long component shared across lines and only the weight per line.
out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
bf = load(fullfile(out_dir, 'dgrp_bsl_fits_exp_powerlaw.mat'));
fps = 60; cap = 630; t0 = 3.5 / fps;
lines = unique(F.dgrp)'; nL = numel(lines);
lg = @(x) 1 ./ (1 + exp(-x));
SL  = @(t, a, th) (1 + (t - t0) / th) .^ (-a);
SE  = @(t, mu) exp(-mu * (t - t0));
SIG = @(t, m, lam) ig_surv(t, m, lam);
% models: q are unconstrained; each returns S(t) (not yet conditioned)
M = struct('name', {}, 'np', {}, 'S', {}, 'q0', {});
M(1).name = 'Lomax only (free)';            M(1).np = 2; M(1).q0 = {[log(1) log(0.3)]};
M(2).name = 'bsl + exponential';            M(2).np = 2; M(2).q0 = {[0 log(0.15)], [1 log(0.3)], [-1 log(0.1)]};
M(3).name = 'bsl + inverse Gaussian';       M(3).np = 3; M(3).q0 = {[0 log(3) log(2)], [0 log(6) log(1)], [1 log(2) log(5)], [-1 log(10) log(0.5)]};
M(4).name = 'bsl + Lomax';                  M(4).np = 3; M(4).q0 = {[0 log(0.5) log(1)], [0 log(1) log(3)], [1 log(0.3) log(0.5)]};
M(5).name = 'free Lomax + inverse Gaussian';M(5).np = 5; M(5).q0 = {};   % started from model 3
nM = numel(M);
opts = optimset('MaxFunEvals', 20000, 'MaxIter', 20000, 'TolX', 1e-7, 'TolFun', 1e-7);
Q = cell(nL, nM); NLL = nan(nL, nM); nb = nan(nL, 1); D = cell(nL, 1);
for l = 1:nL
    G = F(F.dgrp == lines(l), :);
    d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap);
    nb(l) = numel(d);
    [ud, ~, ic] = unique([d ev], 'rows'); D{l} = struct('d', ud(:,1), 'ev', logical(ud(:,2)), 'c', accumarray(ic, 1));
    a = bf.P{l, 3}(1); th = bf.P{l, 3}(2);
    Sm = {@(t, q) SL(t, exp(q(1)), exp(q(2))), ...
          @(t, q) lg(q(1)) * SL(t, a, th) + (1 - lg(q(1))) * SE(t, exp(q(2))), ...
          @(t, q) lg(q(1)) * SL(t, a, th) + (1 - lg(q(1))) * SIG(t, exp(q(2)), exp(q(3))), ...
          @(t, q) lg(q(1)) * SL(t, a, th) + (1 - lg(q(1))) * SL(t, exp(q(2)), exp(q(3))), ...
          @(t, q) lg(q(1)) * SL(t, exp(q(4)), exp(q(5))) + (1 - lg(q(1))) * SIG(t, exp(q(2)), exp(q(3)))};
    for m = 1:nM
        if m == 5, starts = {[Q{l,3} log(a) log(th)]}; else, starts = M(m).q0; end
        best = Inf;
        for s = 1:numel(starts)
            f = @(q) nll(Sm{m}, q, D{l}, fps, t0);
            [q, v] = fminsearch(f, starts{s}, opts); [q, v] = fminsearch(f, q, opts);
            if v < best, best = v; Q{l, m} = q; end
        end
        NLL(l, m) = best;
    end
    Sfun{l} = Sm; %#ok<SAGROW>
    fprintf('DGRP%d done\n', lines(l));
end
BIC = 2 * NLL + [M.np] .* log(nb); AIC = 2 * NLL + 2 * [M.np];

% ---- joint fit: long IG (m, lam) shared, weight per line (profiled) ----
jf = @(g) joint_nll(g, D, bf.P, lines, fps, t0, lg, SL, SIG);
g0 = median(cell2mat(cellfun(@(q) q(2:3), Q(:, 3), 'uni', 0)), 1);
[gIG, vIG] = fminsearch(jf, g0, opts); [gIG, vIG] = fminsearch(jf, gIG, opts);
[~, wIG] = jf(gIG);
np_joint = nL + 2;
BIC_joint = 2 * vIG + np_joint * log(sum(nb));
BIC_sep = sum(BIC(:, 3));
% shared long + weight per line, but long Lomax variant too
jfL = @(g) joint_nll_L(g, D, bf.P, fps, t0, lg, SL);
g0L = median(cell2mat(cellfun(@(q) q(2:3), Q(:, 4), 'uni', 0)), 1);
[gL, vL] = fminsearch(jfL, g0L, opts); [gL, vL] = fminsearch(jfL, gL, opts);
BIC_jointL = 2 * vL + np_joint * log(sum(nb));

% ---- report ----
fprintf('\nPer line, delta BIC to best model (0 = best). n params: '); fprintf('%d ', M.np); fprintf('\n%-8s %6s', 'line', 'n');
for m = 1:nM, fprintf(' %18s', M(m).name(1:min(18, end))); end; fprintf('\n');
for l = 1:nL
    fprintf('DGRP%-4d %6d', lines(l), nb(l)); fprintf(' %18.1f', BIC(l, :) - min(BIC(l, :))); fprintf('\n');
end
fprintf('Summed BIC per model: '); fprintf('%.0f  ', sum(BIC, 1)); fprintf('\n');
fprintf('\nbsl + IG per line: weight on baseline-like pauses, IG mean (s), IG shape (s), DDM drift v = sqrt(lam)/m, bound a = sqrt(lam) (unit noise)\n');
for l = 1:nL
    q = Q{l, 3}; w = lg(q(1)); m_ = exp(q(2)); la = exp(q(3));
    fprintf('DGRP%-4d  w_short %.2f   IG mean %6.2f s  shape %6.2f   v %.2f  a %.2f\n', lines(l), w, m_, la, sqrt(la)/m_, sqrt(la));
end
fprintf('\nbsl + exponential per line: w_short, long rate (/s)\n');
for l = 1:nL, q = Q{l, 2}; fprintf('DGRP%-4d  w_short %.2f   rate %.3f /s (mean %.1f s)\n', lines(l), lg(q(1)), exp(q(2)), 1/exp(q(2))); end
fprintf('\nbsl + Lomax per line: w_short, long alpha, theta\n');
for l = 1:nL, q = Q{l, 4}; fprintf('DGRP%-4d  w_short %.2f   alpha %.2f  theta %.2f s\n', lines(l), lg(q(1)), exp(q(2)), exp(q(3))); end
fprintf('\nShared long component (weight per line):\n');
fprintf('  IG shared: mean %.2f s, shape %.2f -> v %.2f a %.2f;  BIC joint %.0f vs separate %.0f  (delta %.0f)\n', ...
    exp(gIG(1)), exp(gIG(2)), sqrt(exp(gIG(2)))/exp(gIG(1)), sqrt(exp(gIG(2))), BIC_joint, BIC_sep, BIC_joint - BIC_sep);
fprintf('  Lomax shared: alpha %.2f theta %.2f; BIC joint %.0f vs separate %.0f (delta %.0f)\n', exp(gL(1)), exp(gL(2)), BIC_jointL, sum(BIC(:,4)), BIC_jointL - sum(BIC(:,4)));
fprintf('  shared-IG weights on short: '); fprintf('%.2f ', wIG); fprintf('\n');
save(fullfile(out_dir, 'dgrp_loom_fits.mat'), 'Q', 'NLL', 'BIC', 'AIC', 'M', 'lines', 'nb', 'gIG', 'wIG', 'gL', 'BIC_joint', 'BIC_sep', 'BIC_jointL');

% ---- figure ----
fe = unique(round(logspace(log10(4), log10(cap + 1), 28))); Te = (fe - 0.5) / fps; C = sqrt(Te(1:end-1) .* Te(2:end));
fh = figure('Color', 'w', 'Position', [50 50 1800 950]);
tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
mc = [0.12 0.47 0.71; 0.85 0.37 0.01; 0.17 0.63 0.17; 0.58 0.40 0.74; 0.5 0.5 0.5];
show = [1 2 3 4];
for l = 1:nL
    ax = nexttile(tl); hold(ax, 'on');
    dd = D{l}; d = repelem(dd.d, dd.c); ev = repelem(dd.ev, dd.c);
    n_end = accumarray(d + 1, 1, [cap + 1, 1]); n_ev = accumarray(d(ev) + 1, 1, [cap + 1, 1]);
    nr = flipud(cumsum(flipud(n_end))); h = zeros(cap + 1, 1); ok = nr > 0; h(ok) = n_ev(ok) ./ nr(ok);
    Skm = cumprod(1 - h)'; dens = (Skm(fe(1:end-1)) - Skm(fe(2:end))) ./ diff(Te); dens(dens <= 0) = NaN;
    plot(ax, C, dens, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerSize', 4);
    for m = show
        S = Sfun{l}{m}(Te, Q{l, m}); S = S / Sfun{l}{m}(t0, Q{l, m});
        plot(ax, C, -diff(S) ./ diff(Te), '-', 'Color', mc(m, :), 'LineWidth', 1.5);
    end
    % components of bsl + IG
    q = Q{l, 3}; w = lg(q(1)); S0 = Sfun{l}{3}(t0, q);
    a = bf.P{l, 3}(1); th = bf.P{l, 3}(2);
    S1 = w * SL(Te, a, th) / S0; S2 = (1 - w) * SIG(Te, exp(q(2)), exp(q(3))) / S0;
    plot(ax, C, -diff(S1) ./ diff(Te), ':', 'Color', mc(3, :), 'LineWidth', 1.2);
    plot(ax, C, -diff(S2) ./ diff(Te), '--', 'Color', mc(3, :), 'LineWidth', 1.2);
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', 11, 'Box', 'off', 'TickDir', 'out', 'XTick', [0.1 1 10], 'XTickLabel', {'0.1', '1', '10'});
    xlim(ax, [0.05 11]); ylim(ax, [1e-4 10]);
    [~, bm] = min(BIC(l, 1:4));
    title(ax, sprintf('DGRP %d  (n = %d)', lines(l), nb(l)), 'FontWeight', 'normal');
    text(ax, 0.06, 1.5e-4, sprintf('w_{short} = %.2f\nbest: %s', w, M(bm).name), 'FontSize', 9, 'VerticalAlignment', 'bottom');
end
ax = nexttile(tl); axis(ax, 'off'); hold(ax, 'on');
hh = plot(ax, nan, nan, 'o', 'Color', 'k', 'MarkerFaceColor', [0.7 0.7 0.7]);
for m = show, hh(end+1) = plot(ax, nan, nan, '-', 'Color', mc(m, :), 'LineWidth', 2); end %#ok<AGROW>
hh(end+1) = plot(ax, nan, nan, ':', 'Color', mc(3, :), 'LineWidth', 1.5);
hh(end+1) = plot(ax, nan, nan, '--', 'Color', mc(3, :), 'LineWidth', 1.5);
legend(ax, hh, [{'loom-evoked (KM density)'}, {M(show).name}, {'  short (baseline Lomax) part', '  long (IG) part'}], 'Location', 'west', 'Box', 'off', 'FontSize', 11);
xlabel(tl, 'Freeze duration (s)', 'FontSize', 14); ylabel(tl, 'Density (1/s)', 'FontSize', 14);
title(tl, 'DGRP loom-evoked freezes: baseline-pause component + long component (ML, best by BIC among the 4 shown)', 'FontSize', 15);
exportgraphics(fh, fullfile(out_dir, 'dgrp_loom_fits.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'dgrp_loom_fits.pdf'), 'ContentType', 'vector');

% ===================== helpers =====================
function S = ig_surv(t, m, lam)
% survival of the inverse Gaussian (mean m, shape lam), stable
t = max(t, 1e-9);
r = sqrt(lam ./ t);
A = 0.5 * erfc(-(r .* (t / m - 1)) / sqrt(2));                  % Phi(r (t/m - 1))
x = r .* (t / m + 1);
B = 0.5 * erfcx(x / sqrt(2)) .* exp(-lam * (t / m - 1).^2 ./ (2 * t));   % exp(2 lam/m) Phi(-x)
S = max(1 - A - B, 0);
end
function v = nll(Sfun, q, D, fps, t0)
S0 = Sfun(t0, q);
Sa = Sfun((D.d - 0.5) / fps, q); Sb = Sfun((D.d + 0.5) / fps, q);
L = Sa / S0; L(D.ev) = (Sa(D.ev) - Sb(D.ev)) / S0;
v = -sum(D.c .* log(max(L, realmin)));
if ~isfinite(v), v = 1e12; end
end
function [v, w] = joint_nll(g, D, Pb, lines, fps, t0, lg, SL, SIG)
v = 0; w = nan(1, numel(D));
for l = 1:numel(D)
    a = Pb{l, 3}(1); th = Pb{l, 3}(2);
    f = @(x) nll(@(t, q) lg(x) * SL(t, a, th) + (1 - lg(x)) * SIG(t, exp(g(1)), exp(g(2))), [], D{l}, fps, t0);
    [x, vl] = fminbnd(f, -8, 8); v = v + vl; w(l) = lg(x);
end
end
function [v, w] = joint_nll_L(g, D, Pb, fps, t0, lg, SL)
v = 0; w = nan(1, numel(D));
for l = 1:numel(D)
    a = Pb{l, 3}(1); th = Pb{l, 3}(2);
    f = @(x) nll(@(t, q) lg(x) * SL(t, a, th) + (1 - lg(x)) * SL(t, exp(g(1)), exp(g(2))), [], D{l}, fps, t0);
    [x, vl] = fminbnd(f, -8, 8); v = v + vl; w(l) = lg(x);
end
end
