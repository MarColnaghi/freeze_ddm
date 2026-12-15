% Short = exponential (free rate), long = inverse Gaussian; per line, then IG shared across lines
out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
fps = 60; cap = 630; mind = 12; t0 = (mind - 0.5) / fps;
F = F(round(F.durations) >= mind, :); lg = @(x) 1 ./ (1 + exp(-x));
lines = unique(F.dgrp)'; nL = numel(lines);
opts = optimset('MaxFunEvals', 20000, 'MaxIter', 20000, 'TolX', 1e-7, 'TolFun', 1e-7);
Sm = @(t, q) lg(q(1)) * exp(-exp(q(4)) * (t - t0)) + (1 - lg(q(1))) * ig_surv(t, exp(q(2)), exp(q(3)));
D = cell(nL, 1); nb = nan(nL, 1); Q = cell(nL, 1); NLL = nan(nL, 1); QL = cell(nL, 1); NLL_L = nan(nL, 1);
for l = 1:nL
    G = F(F.dgrp == lines(l), :);
    d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap); nb(l) = numel(d);
    [ud, ~, ic] = unique([d ev], 'rows'); D{l} = struct('d', ud(:,1), 'ev', logical(ud(:,2)), 'c', accumarray(ic, 1));
    best = Inf;
    for s0 = {[0 log(7) log(1.5) log(5)], [-0.5 log(5) log(0.7) log(8)], [0.5 log(10) log(3) log(4)], [0 log(4) log(0.5) log(3)]}
        f = @(q) nll(Sm, q, D{l}, fps, t0);
        [q, v] = fminsearch(f, s0{1}, opts); [q, v] = fminsearch(f, q, opts);
        if v < best, best = v; Q{l} = q; end
    end
    NLL(l) = best;
    fL = @(q) nll(@(t, q) (1 + (t - t0) / exp(q(2))) .^ (-exp(q(1))), q, D{l}, fps, t0);
    bL = Inf;
    for s0 = {[0 log(0.3)], [log(0.6) log(1)], [log(1.5) log(0.2)]}
        [q, v] = fminsearch(fL, s0{1}, opts); [q, v] = fminsearch(fL, q, opts);
        if v < bL, bL = v; QL{l} = exp(q); end
    end
    NLL_L(l) = bL;
end
BIC4 = 2 * NLL + 4 * log(nb); BICL = 2 * NLL_L + 2 * log(nb);
fprintf('%-8s %6s | %7s %9s | %8s %7s | %6s %6s | dBIC exp+IG - Lomax | Lomax a, th\n', 'line', 'n', 'w_short', 'short(s)', 'IG mean', 'shape', 'v', 'a');
for l = 1:nL
    q = Q{l}; m_ = exp(q(2)); la = exp(q(3));
    fprintf('DGRP%-4d %6d | %7.2f %9.3f | %8.2f %7.2f | %6.3f %6.2f | %10.1f', lines(l), nb(l), lg(q(1)), 1/exp(q(4)), m_, la, ...
        sqrt(la)/m_, sqrt(la), BIC4(l) - BICL(l)); fprintf('            %.2f, %.3f\n', QL{l});
end
fprintf('summed BIC: exp+IG %.0f | Lomax only %.0f\n', sum(BIC4), sum(BICL));
% shared IG, per-line w and short rate
jf = @(g) joint(g, D, fps, t0, lg, opts);
g0 = median(cell2mat(cellfun(@(q) q(2:3), Q, 'uni', 0)), 1);
[g, v] = fminsearch(jf, g0, opts); [g, v] = fminsearch(jf, g, opts);
[~, W] = jf(g);
BICj = 2 * v + (2 * nL + 2) * log(sum(nb));
fprintf('shared IG: mean %.2f s, shape %.2f (v %.3f, a %.2f). BIC joint %.0f vs separate %.0f, delta %.0f\n', exp(g(1)), exp(g(2)), ...
    sqrt(exp(g(2)))/exp(g(1)), sqrt(exp(g(2))), BICj, sum(BIC4), BICj - sum(BIC4));
fprintf('  per-line (w_short, short mean s) under shared IG:\n'); for l = 1:nL, fprintf('  DGRP%-4d %.2f %.3f\n', lines(l), W(l,1), W(l,2)); end
save(fullfile(out_dir, 'dgrp_loom_fits_expIG_from0p2s.mat'), 'Q', 'NLL', 'BIC4', 'QL', 'NLL_L', 'BICL', 'lines', 'nb', 'g', 'W', 'BICj');

function S = ig_surv(t, m, lam)
t = max(t, 1e-9); r = sqrt(lam ./ t);
A = 0.5 * erfc(-(r .* (t / m - 1)) / sqrt(2));
B = 0.5 * erfcx(r .* (t / m + 1) / sqrt(2)) .* exp(-lam * (t / m - 1).^2 ./ (2 * t));
S = max(1 - A - B, 0);
end
function v = nll(Sfun, q, D, fps, t0)
S0 = Sfun(t0, q); Sa = Sfun((D.d - 0.5) / fps, q); Sb = Sfun((D.d + 0.5) / fps, q);
L = Sa / S0; L(D.ev) = (Sa(D.ev) - Sb(D.ev)) / S0;
v = -sum(D.c .* log(max(L, realmin))); if ~isfinite(v), v = 1e12; end
end
function [v, W] = joint(g, D, fps, t0, lg, opts)
v = 0; W = nan(numel(D), 2);
o = optimset(opts, 'Display', 'off', 'MaxFunEvals', 2000);
for l = 1:numel(D)
    S = @(t, x) lg(x(1)) * exp(-exp(x(2)) * (t - t0)) + (1 - lg(x(1))) * ig_surv(t, exp(g(1)), exp(g(2)));
    [x, vl] = fminsearch(@(x) nll(S, x, D{l}, fps, t0), [0 log(5)], o);
    v = v + vl; W(l, :) = [lg(x(1)) 1/exp(x(2))];
end
end
