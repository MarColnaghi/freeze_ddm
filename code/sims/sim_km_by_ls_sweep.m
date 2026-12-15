% Leak sweep for sim_km_by_ls: does the time at which the slow/fast exit rates meet
% scale with the leak timescale 1/lambda?
%
% Same model and observation as sim_km_by_ls.m (start x0 set by loom speed, freeze
% ends at x >= theta, min_dur left truncation, exponential contact + T_max censoring).
% To compare like with like, mu is calibrated per lambda so that the SLOW-loom exit
% rate over the last bins (late_win) equals target_late_rate: every model then ends
% the window with the same exit rate and differs only in how it gets there.
%
% Fade time: the first bin from which the fast/slow rate ratio stays >= fade_level.
%
% Panels
%   A  exit rate per bin, slow (solid) and fast (dashed), one colour per lambda
%   B  fast / slow rate ratio per bin
%   C  fade time against 1/lambda; the no-leak value as a horizontal line
%
% overlay_data: also load the real loom-evoked freezes exactly as km_by_ls.m does, set
% target_late_rate to their slow-loom late exit rate, and draw their exit rates (A) and
% rate ratio (B) in red on km_by_ls's bins, with exact Poisson / log-scale 95% intervals.

clearvars; close all; clc;

fps = 60; dt = 1 / fps;
T_max = 10.5; n = round(T_max * fps);
N = 20000;                     % freezes per speed
N_cal = 4000;                  % freezes per calibration step
min_dur = 4;
contact_rate = 0.1;
sigma = 1; theta = 2.2;
x0 = [0.8 -0.4];               % {slow, fast}

lambdas = [0 0.25 0.5 1 2 4];
target_late_rate = 0.2;        % 1/s, slow-loom exit rate in late_win (replaced by the data's if overlay_data)
late_win = [4.75 10.5];        % s
fade_level = 0.8;
overlay_data = true;
contact_threshold = 70;        % px, data only, as in km_by_ls

edges_s = exp(linspace(log(4/60), log(10.5), 21));
ticks_s = [4/60 0.2 0.5 1 2 5 10];
mid = sqrt(edges_s(1:end-1) .* edges_s(2:end));
nb = numel(mid); nl = numel(lambdas);

%% ── Data (as km_by_ls.m) ──
if overlay_data
    paths_d = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', 'imm3_mob3_pc4', 'imfirst', false);
    bouts = importdata(fullfile(paths_d.dataset, 'bouts.mat'));
    bouts = bouts_formatting(bouts, define_thresholds('min_dur', min_dur));
    F = loom_evoked_freezes(bouts, 'already_frozen', false, 'min_dur', min_dur, 'contact_threshold', contact_threshold);
    data_edges = [4/60 0.2 0.3 0.45 0.7 1 1.5 2.25 3.25 4.75 7 10.5];
    data_mid = sqrt(data_edges(1:end-1) .* data_edges(2:end));
    nbd = numel(data_mid);
    dr = nan(2, nbd); dd = dr; dlo = dr; dhi = dr;
    for k = 1:2
        idx = F.ls == k - 1;
        out = [F.durations(idx) / fps, ~logical(F.is_censored(idx))];
        [dr(k, :), dd(k, :)] = piecewise_rate(out, data_edges);
        for b = 1:nbd
            pt = sum(max(0, min(out(:, 1), data_edges(b + 1)) - data_edges(b)));
            dlo(k, b) = (dd(k, b) > 0) * gaminv(0.025, max(dd(k, b), 1)) / pt;
            dhi(k, b) = gaminv(0.975, dd(k, b) + 1) / pt;
        end
        if k == 1
            target_late_rate = piecewise_rate(out, late_win);
        end
    end
    drr = dr(2, :) ./ dr(1, :);
    dse = sqrt(1 ./ dd(1, :) + 1 ./ dd(2, :));
    dok = all(dd > 0, 1);
    fprintf('data: %d slow, %d fast freezes; slow late exit rate (%.2f-%.2f s) %.3f /s -> target\n', ...
        sum(F.ls == 0), sum(F.ls == 1), late_win(1), late_win(2), target_late_rate);
    fprintf('%-12s %6s %6s %8s %8s %7s %16s\n', 'bin (s)', 'd slow', 'd fast', 'h slow', 'h fast', 'ratio', '95% CI');
    for b = 1:nbd
        fprintf('%5.2f-%-6.2f %6d %6d %8.3f %8.3f %7.2f   [%5.2f, %5.2f]\n', data_edges(b), data_edges(b + 1), ...
            dd(1, b), dd(2, b), dr(1, b), dr(2, b), drr(b), drr(b) * exp(-1.96 * dse(b)), drr(b) * exp(1.96 * dse(b)));
    end
end
col_data = [0.85 0.2 0.15];

sim = @(x0k, mu, lam, NN, seed) sim_freezes(x0k, mu, lam, NN, seed, sigma, theta, dt, n, fps, min_dur, contact_rate);

mus = nan(1, nl); rate = nan(2, nb, nl); d_bin = rate; rr = nan(nl, nb); t_fade = nan(1, nl);
for l = 1:nl
    lam = lambdas(l);
    % ── calibrate mu: late slow-loom exit rate = target (common random numbers, so monotone) ──
    late_rate = @(mu) piecewise_rate(sim(x0(1), mu, lam, N_cal, 7), late_win);
    lo = 0; hi = 1 + 3 * lam;
    while late_rate(hi) < target_late_rate, hi = 2 * hi; end
    for it = 1:25
        mm = (lo + hi) / 2;
        if late_rate(mm) < target_late_rate, lo = mm; else, hi = mm; end
    end
    mus(l) = (lo + hi) / 2;

    % ── simulate both speeds ──
    for k = 1:2
        out = sim(x0(k), mus(l), lam, N, 100 + k);
        [rate(k, :, l), d_bin(k, :, l)] = piecewise_rate(out, edges_s);
    end
    rr(l, :) = rate(2, :, l) ./ rate(1, :, l);
    ok = all(d_bin(:, :, l) >= 20, 1);             % bins with enough ends at both speeds
    below = find(ok & rr(l, :) < fade_level, 1, 'last');
    if isempty(below), t_fade(l) = edges_s(1); elseif below < nb, t_fade(l) = mid(below + 1); end
    fprintf('lambda = %4.2f: mu = %.3f (x_ss = %s), late slow rate %.3f /s, fade time (ratio >= %.1f) %.2f s\n', ...
        lam, mus(l), num2str(mus(l) / lam, '%.2f'), piecewise_rate(sim(x0(1), mus(l), lam, N_cal, 7), late_win), ...
        fade_level, t_fade(l));
end

%% ── Figure ──
pur = cbrewer2('Purples', nl + 3);
cmap = [0 0 0; pur(end - nl + 2:end, :)];          % black for lambda = 0, purples for the rest
fh = figure('Color', 'w', 'Position', [50 50 1600 480]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile; hold(ax1, 'on');
ax2 = nexttile; hold(ax2, 'on');
for l = 1:nl
    ok1 = d_bin(1, :, l) >= 20; ok2 = d_bin(2, :, l) >= 20;
    plot(ax1, mid(ok1), rate(1, ok1, l), '-', 'Color', cmap(l, :), 'LineWidth', 2, ...
        'DisplayName', sprintf('\\lambda = %g', lambdas(l)));
    plot(ax1, mid(ok2), rate(2, ok2, l), '--', 'Color', cmap(l, :), 'LineWidth', 2, 'HandleVisibility', 'off');
    ok = ok1 & ok2;
    plot(ax2, mid(ok), rr(l, ok), 'o-', 'Color', cmap(l, :), 'MarkerFaceColor', cmap(l, :), ...
        'LineWidth', 1.5, 'MarkerSize', 5);
end
yline(ax1, target_late_rate, 'k:', 'HandleVisibility', 'off');
if overlay_data
    mk = {'o', 's'}; nm = {'data slow', 'data fast'};
    for k = 1:2
        dx = data_mid * (1 + 0.03 * (2 * k - 3));
        errorbar(ax1, dx, dr(k, :), dr(k, :) - dlo(k, :), dhi(k, :) - dr(k, :), mk{k}, 'Color', col_data, ...
            'MarkerFaceColor', (k == 1) * col_data + (k == 2) * [1 1 1], 'LineWidth', 1.5, 'CapSize', 0, ...
            'MarkerSize', 7, 'DisplayName', nm{k});
    end
    errorbar(ax2, data_mid(dok), drr(dok), drr(dok) - drr(dok) .* exp(-1.96 * dse(dok)), ...
        drr(dok) .* exp(1.96 * dse(dok)) - drr(dok), 'o', 'Color', col_data, 'MarkerFaceColor', col_data, ...
        'LineWidth', 1.5, 'CapSize', 0, 'MarkerSize', 7);
end
set(ax1, 'XScale', 'log', 'XLim', [4/60 10.5], 'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
xlabel(ax1, 'time since freeze onset (s)'); ylabel(ax1, 'exit rate (1/s)');
legend(ax1, 'Location', 'northwest', 'Box', 'off');
title(ax1, 'A  exit rate (solid slow, dashed fast)', 'FontWeight', 'normal');

yline(ax2, 1, 'k:'); yline(ax2, fade_level, 'k--');
set(ax2, 'XScale', 'log', 'YScale', 'log', 'XLim', [4/60 10.5], 'YLim', [0.02 3], 'XTick', ticks_s, ...
    'FontSize', 13, 'TickDir', 'out');
xlabel(ax2, 'time since freeze onset (s)'); ylabel(ax2, 'exit rate, fast / slow');
title(ax2, 'B  rate ratio', 'FontWeight', 'normal');

ax3 = nexttile; hold(ax3, 'on');
lk = lambdas > 0;
plot(ax3, 1 ./ lambdas(lk), t_fade(lk), 'k-', 'LineWidth', 1);
scatter(ax3, 1 ./ lambdas(lk), t_fade(lk), 80, cmap(lk, :), 'filled', 'MarkerEdgeColor', 'k');
if any(~lk), yline(ax3, t_fade(~lk), 'k--', 'no leak', 'LabelHorizontalAlignment', 'left', 'FontSize', 12); end
set(ax3, 'FontSize', 13, 'TickDir', 'out', 'XLim', [0 1.1 / min(lambdas(lk))]);
xlabel(ax3, '1/\lambda (s)'); ylabel(ax3, sprintf('fade time: ratio \\geq %.1f (s)', fade_level));
title(ax3, 'C  when the speeds meet', 'FontWeight', 'normal');

paths = path_generator('folder', 'sims/km_by_ls');
if ~exist(paths.fig, 'dir'), mkdir(paths.fig); end
name = sprintf('sim_km_by_ls_sweep_x0_%g_%g_late%.2f_data%d', x0(1), x0(2), target_late_rate, overlay_data);
exportgraphics(fh, fullfile(paths.fig, [name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(paths.fig, [name '.pdf']), 'ContentType', 'vector');
fprintf('\nsaved %s\n', fullfile(paths.fig, name));

%% ════════════════════════════════════════════════════════════════════════
function out = sim_freezes(x0, mu, lam, N, seed, sigma, theta, dt, n, fps, min_dur, contact_rate)
% [observed duration (s), ended (1) or censored (0)] of N freezes, as in sim_km_by_ls.
    rng(seed);
    x = x0 * ones(N, 1); hit = inf(N, 1); alive = true(N, 1); decay = 1 - lam * dt;
    noise = sigma * sqrt(dt);
    for f = 1:n
        x(alive) = x(alive) * decay + mu * dt + noise * randn(sum(alive), 1);
        new = alive & x >= theta;
        hit(new) = f; alive(new) = false;
        if ~any(alive), break; end
    end
    contact = ceil(exprnd(1 / contact_rate, N, 1) * fps);
    dur_f = min([hit, contact, n * ones(N, 1)], [], 2);
    ev = isfinite(hit) & hit <= contact & hit <= n;
    keep = dur_f >= min_dur;
    out = [dur_f(keep) * dt, ev(keep)];
end

function [r, d] = piecewise_rate(out, edges)
% Exit rate per bin: ends in the bin / time at risk in the bin. out = [t ev].
    t = out(:, 1); ev = logical(out(:, 2));
    nb = numel(edges) - 1; r = nan(1, nb); d = nan(1, nb);
    for b = 1:nb
        pt = sum(max(0, min(t, edges(b + 1)) - edges(b)));
        d(b) = sum(ev & t > edges(b) & t <= edges(b + 1));
        r(b) = d(b) / pt;
    end
end
