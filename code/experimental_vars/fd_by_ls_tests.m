% How does loom speed change freeze duration? A set of empirical tests on the
% loom-evoked freezes (same selection as km_by_ls.m).
%
% The unit is the freeze: every freeze counts on its own, and every interval comes
% from a freeze bootstrap (resample freezes with replacement within each speed).
% Loom speed is a between-fly factor (each fly saw one speed), and flies give ~8.5
% freezes each, so these intervals ignore within-fly correlation.
% Durations are observed until contact, the end of the loom cycle or the end of
% the recording (censored); every summary is computed from the Kaplan-Meier curve,
% which handles that, never from the raw durations. All freezes last >= min_dur
% frames, so everything is conditional on that.
%
% Summaries
%   RMST       restricted mean survival time: the mean freeze duration counted up to
%              the 10.5 s window (area under the KM curve). One number, no
%              assumption about the shape of the effect.
%   quantiles  duration that 10%, 20%, ... 80% of freezes have ended by.
%   P(+1 s)    P(still frozen 1 s later | frozen at t0) = S(t0 + 1) / S(t0): once a
%              freeze has lasted t0, how likely it is to last one more second.
%
% Figure
%   A  KM by speed, fly-bootstrap 95% bands
%   B  S_fast(t) - S_slow(t): the extra fraction of freezes still going after a fast loom
%   C  quantile-quantile: duration at each quantile, slow (x) against fast (y)
%   D  P(still frozen 1 s later | frozen at t0)
%   E  RMST under three treatments of contact censoring
%   F  RMST by speed in early / middle / late looms of the session
% Console: the numbers behind every panel, covariate balance between the two groups
% of freezes, Cox models (unadjusted and adjusted, Wald intervals).

clearvars; close all; clc;
rng(1);

min_dur = 4; fps = 60; contact_threshold = 80;
K = 630;                       % frames in the observation window (10.5 s)
B = 1000;                      % freeze bootstrap resamples
qs = 0.1:0.1:0.8;
t0_f = [4 8 12 18 24 30 45 60 90 120 180 240 300 360 450 570];   % frames, for P(+1 s)
nloom_groups = {2:7, 8:14, 15:20};

paths_out = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', 'imm3_mob3_pc4', 'imfirst', false);
col = cmapper();
bouts = importdata(fullfile(paths_out.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, define_thresholds('min_dur', min_dur));
F = loom_evoked_freezes(bouts, 'already_frozen', false, 'min_dur', min_dur, 'contact_threshold', contact_threshold);

dur = F.durations; ev = ~logical(F.is_censored);
speed_names = {'slow', 'fast'};
cmap = col.vars.ls; cols = [cmap(round(0.5 * end), :); cmap(end, :)];
tf = (1:K)' / fps;             % S(k) = P(T > k frames)

idx = {find(F.ls == 0), find(F.ls == 1)};        % freezes of each speed

%% ── Point estimates and fly bootstrap ──
S = nan(K, 2); Sb = nan(K, 2, B);
summ = @(S) [rmst(S, fps), km_quant(S, qs, fps), S(t0_f + fps)' ./ S(t0_f)'];
ns = 1 + numel(qs) + numel(t0_f);
est = nan(2, ns); boot = nan(2, ns, B);
for k = 1:2
    i = idx{k};
    S(:, k) = km(dur(i), ev(i), K);
    est(k, :) = summ(S(:, k));
    nf = numel(i);
    for b = 1:B
        ib = i(randi(nf, nf, 1));
        Sb(:, k, b) = km(dur(ib), ev(ib), K);
        boot(k, :, b) = summ(Sb(:, k, b));
    end
end
ci = @(x) prctile(x, [2.5 97.5], 3);
est_ci = ci(boot);
diff_b = squeeze(boot(2, :, :) - boot(1, :, :));          % fast - slow
ratio_b = squeeze(boot(2, :, :) ./ boot(1, :, :));

i_rmst = 1; i_q = 1 + (1:numel(qs)); i_p1 = 1 + numel(qs) + (1:numel(t0_f));

fprintf('\n=== Design ===\n');
for k = 1:2
    fprintf('%s: %d freezes (from %d flies), censored %.1f%% (contact %.1f%%, loom end %.1f%%)\n', ...
        speed_names{k}, numel(idx{k}), numel(unique(F.fly(idx{k}))), ...
        100 * mean(~ev(F.ls == k - 1)), 100 * mean(F.censored_contacts(F.ls == k - 1)), 100 * mean(F.censored_loom(F.ls == k - 1)));
end

fprintf('\n=== Mean duration within the 10.5 s window (RMST) ===\n');
for k = 1:2
    fprintf('%s: %.2f s [%.2f, %.2f]\n', speed_names{k}, est(k, i_rmst), est_ci(k, i_rmst, 1), est_ci(k, i_rmst, 2));
end
d = diff_b(i_rmst, :);
fprintf('fast - slow: %+.2f s [%+.2f, %+.2f], ratio %.2f [%.2f, %.2f], bootstrap p = %.3g\n', ...
    est(2, i_rmst) - est(1, i_rmst), prctile(d, 2.5), prctile(d, 97.5), ...
    est(2, i_rmst) / est(1, i_rmst), prctile(ratio_b(i_rmst, :), 2.5), prctile(ratio_b(i_rmst, :), 97.5), ...
    min(1, 2 * min(mean(d <= 0), mean(d >= 0))));

fprintf('\n=== Quantiles: duration by which q of freezes have ended (s) ===\n');
fprintf('%5s %22s %22s %22s\n', 'q', 'slow', 'fast', 'fast / slow');
for j = 1:numel(qs)
    c = i_q(j); r = ratio_b(c, :);
    fprintf('%5.1f %7.2f [%5.2f, %5.2f] %7.2f [%5.2f, %5.2f] %7.2f [%5.2f, %5.2f]\n', qs(j), ...
        est(1, c), est_ci(1, c, 1), est_ci(1, c, 2), est(2, c), est_ci(2, c, 1), est_ci(2, c, 2), ...
        est(2, c) / est(1, c), prctile(r, 2.5), prctile(r, 97.5));
end

fprintf('\n=== P(still frozen 1 s later | frozen at t0) ===\n');
fprintf('%7s %22s %22s %22s\n', 't0 (s)', 'slow', 'fast', 'fast - slow');
for j = 1:numel(t0_f)
    c = i_p1(j); dd = diff_b(c, :);
    fprintf('%7.2f %7.2f [%5.2f, %5.2f] %7.2f [%5.2f, %5.2f] %+7.2f [%+5.2f, %+5.2f]\n', t0_f(j) / fps, ...
        est(1, c), est_ci(1, c, 1), est_ci(1, c, 2), est(2, c), est_ci(2, c, 1), est_ci(2, c, 2), ...
        est(2, c) - est(1, c), prctile(dd, 2.5), prctile(dd, 97.5));
end

%% ── By loom number ──
fprintf('\n=== By loom number in the session (RMST, s) ===\n');
rm_ln = nan(2, numel(nloom_groups)); rm_ln_ci = nan(2, numel(nloom_groups), 2); d_ln_ci = nan(numel(nloom_groups), 2);
for g = 1:numel(nloom_groups)
    rb = nan(2, B);
    for k = 1:2
        i = idx{k}(ismember(F.nloom(idx{k}), nloom_groups{g}));
        rm_ln(k, g) = rmst(km(dur(i), ev(i), K), fps);
        nf = numel(i);
        for b = 1:B
            ib = i(randi(nf, nf, 1));
            rb(k, b) = rmst(km(dur(ib), ev(ib), K), fps);
        end
        rm_ln_ci(k, g, :) = prctile(rb(k, :), [2.5 97.5]);
    end
    d_ln_ci(g, :) = prctile(rb(2, :) - rb(1, :), [2.5 97.5]);
    fprintf('looms %2d-%2d: slow %.2f [%.2f, %.2f], fast %.2f [%.2f, %.2f], fast - slow %+.2f [%+.2f, %+.2f]\n', ...
        nloom_groups{g}(1), nloom_groups{g}(end), rm_ln(1, g), rm_ln_ci(1, g, 1), rm_ln_ci(1, g, 2), ...
        rm_ln(2, g), rm_ln_ci(2, g, 1), rm_ln_ci(2, g, 2), rm_ln(2, g) - rm_ln(1, g), d_ln_ci(g, 1), d_ln_ci(g, 2));
end

%% ── Censoring sensitivity ──
fprintf('\n=== Contact censoring: does the answer depend on how it is treated? ===\n');
cc = logical(F.censored_contacts);
variants = {'contact = censored (main)', dur, ev; ...
            'contact = freeze ended there', dur, ev | cc; ...
            'contact = freeze lasted to 10.5 s', dur .* ~cc + K * cc, ev};
nv = size(variants, 1); rm_v = nan(2, nv); rm_v_ci = nan(2, nv, 2);
for v = 1:nv
    m = nan(1, 2);
    for k = 1:2
        i = idx{k}; dv = variants{v, 2}; evv = variants{v, 3};
        Sv = km(dv(i), evv(i), K);
        rm_v(k, v) = rmst(Sv, fps); m(k) = km_quant(Sv, 0.5, fps);
        rb = nan(1, B); nf = numel(i);
        for b = 1:B
            ib = i(randi(nf, nf, 1));
            rb(b) = rmst(km(dv(ib), evv(ib), K), fps);
        end
        rm_v_ci(k, v, :) = prctile(rb, [2.5 97.5]);
    end
    fprintf('%-36s RMST slow %.2f, fast %.2f (x%.2f) | median slow %.2f, fast %.2f s\n', variants{v, 1}, ...
        rm_v(:, v), rm_v(2, v) / rm_v(1, v), m);
end

%% ── Covariate balance between the two groups ──
fprintf('\n=== Are the two groups of freezes otherwise alike? (standardised mean difference, fast - slow) ===\n');
covs = {'latency', 'onset after loom start (s)'; 'nloom', 'loom number'; 'moving_flies', 'other flies moving'; ...
        'fs', 'fly speed before freeze'; 'fs_loom', 'fly speed during loom'; 'sm', 'social motion during freeze'};
for c = 1:size(covs, 1)
    x = F.(covs{c, 1}); a = x(F.ls == 0); b = x(F.ls == 1);
    fprintf('%-30s slow %7.3f  fast %7.3f  SMD %+5.2f\n', covs{c, 2}, mean(a, 'omitnan'), mean(b, 'omitnan'), ...
        (mean(b, 'omitnan') - mean(a, 'omitnan')) / sqrt((var(a, 'omitnan') + var(b, 'omitnan')) / 2));
end
fprintf('(|SMD| > 0.1 is the usual flag for imbalance. social motion during the freeze is shown for\n');
fprintf(' reference only: it happens after onset, so it is a possible consequence, not a confounder.)\n');

% Onset latency differs by construction (each speed has its own loom-evoked window).
% Does it matter? Within each speed, and between speeds where the windows overlap.
t_s = dur / fps; cens = ~ev;
fprintf('\nonset latency (frames after loom start): slow %d-%d, fast %d-%d\n', ...
    round(60 * min(F.latency(idx{1}))), round(60 * max(F.latency(idx{1}))), ...
    round(60 * min(F.latency(idx{2}))), round(60 * max(F.latency(idx{2}))));
for k = 1:2
    i = idx{k};
    [bl, ~, ~, stl] = coxphfit(10 * F.latency(i), t_s(i), 'Censoring', cens(i));
    fprintf('  %s, within speed: HR per 100 ms later onset %.2f [%.2f, %.2f]\n', speed_names{k}, exp(bl), exp(bl + [-1.96 1.96] * stl.se));
end
lat_f = round(60 * F.latency);
ov = lat_f >= max(min(lat_f(idx{1})), min(lat_f(idx{2}))) & lat_f <= min(max(lat_f(idx{1})), max(lat_f(idx{2})));
[bo, ~, ~, sto] = coxphfit(double(F.ls(ov)), t_s(ov), 'Censoring', cens(ov));
Sov = [km(dur(ov & F.ls == 0), ev(ov & F.ls == 0), K), km(dur(ov & F.ls == 1), ev(ov & F.ls == 1), K)];
fprintf('  same onset latency (%d-%d frames; %d slow, %d fast freezes): HR fast vs slow %.2f [%.2f, %.2f], RMST slow %.2f, fast %.2f s\n', ...
    min(lat_f(ov)), max(lat_f(ov)), sum(ov & F.ls == 0), sum(ov & F.ls == 1), exp(bo), exp(bo + [-1.96 1.96] * sto.se), ...
    rmst(Sov(:, 1), fps), rmst(Sov(:, 2), fps));

%% ── Cox models (freeze as unit, Wald intervals) ──
Xc = {'nloom', 'moving_flies', 'fs', 'fs_loom'};
Z = zscore(F{:, Xc});
[b0, ~, ~, st0] = coxphfit(double(F.ls), t_s, 'Censoring', cens);
[b1, ~, ~, st1] = coxphfit([double(F.ls) Z], t_s, 'Censoring', cens);
fprintf('\n=== Cox hazard ratio fast vs slow (< 1: fast-loom freezes end at a lower rate) ===\n');
fprintf('unadjusted: HR %.2f [%.2f, %.2f], p = %.2g\n', exp(b0), exp(b0 + [-1.96 1.96] * st0.se), st0.p);
fprintf('adjusted for %s: HR %.2f [%.2f, %.2f], p = %.2g\n', strjoin(Xc, ', '), exp(b1(1)), ...
    exp(b1(1) + [-1.96 1.96] * st1.se(1)), st1.p(1));
for c = 1:numel(Xc)
    fprintf('   %-13s HR per SD %.2f [%.2f, %.2f]\n', Xc{c}, exp(b1(c + 1)), exp(b1(c + 1) + [-1.96 1.96] * st1.se(c + 1)));
end
fprintf('(one average number: the rate ratio changes over time, see km_by_ls panel C)\n');

%% ── Figure ──
fh = figure('Color', 'w', 'Position', [50 50 1650 950]);
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
xl = [min_dur / fps 10.5]; ticks_s = [4/60 0.2 0.5 1 2 5 10];
band = @(ax, x, lo, hi, c) fill(ax, [x; flipud(x)], [lo; flipud(hi)], c, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');

ax = nexttile; hold(ax, 'on');
for k = 1:2
    lohi = prctile(squeeze(Sb(:, k, :)), [2.5 97.5], 2);
    band(ax, tf, lohi(:, 1), lohi(:, 2), cols(k, :));
    stairs(ax, tf, S(:, k), 'Color', cols(k, :), 'LineWidth', 2, 'DisplayName', ...
        sprintf('%s (%d freezes)', speed_names{k}, numel(idx{k})));
end
set(ax, 'XScale', 'log', 'XLim', xl, 'YLim', [0 1], 'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
xlabel(ax, 'time since freeze onset (s)'); ylabel(ax, 'P(still frozen)');
legend(ax, 'Location', 'southwest', 'Box', 'off'); title(ax, 'A  Kaplan-Meier', 'FontWeight', 'normal');

ax = nexttile; hold(ax, 'on');
dS = squeeze(Sb(:, 2, :) - Sb(:, 1, :)); lohi = prctile(dS, [2.5 97.5], 2);
band(ax, tf, lohi(:, 1), lohi(:, 2), [0.3 0.3 0.3]);
plot(ax, tf, S(:, 2) - S(:, 1), 'k-', 'LineWidth', 2); yline(ax, 0, 'k:');
set(ax, 'XScale', 'log', 'XLim', xl, 'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
xlabel(ax, 'time since freeze onset (s)'); ylabel(ax, 'S_{fast} - S_{slow}');
title(ax, 'B  extra fraction still frozen after a fast loom', 'FontWeight', 'normal');

ax = nexttile; hold(ax, 'on');
qx = est(1, i_q); qy = est(2, i_q);
lims = [0.05 12];
plot(ax, lims, lims, 'k:'); plot(ax, lims, 2 * lims, ':', 'Color', [0.6 0.6 0.6]);
text(ax, 0.075, 0.2, '\times2', 'Color', [0.5 0.5 0.5], 'FontSize', 12);
errorbar(ax, qx, qy, qy - squeeze(est_ci(2, i_q, 1)), squeeze(est_ci(2, i_q, 2)) - qy, ...
    qx - squeeze(est_ci(1, i_q, 1)), squeeze(est_ci(1, i_q, 2)) - qx, 'ko', 'MarkerFaceColor', 'k', 'CapSize', 0, 'LineWidth', 1.2);
for j = 1:numel(qs), text(ax, qx(j) * 1.12, qy(j) / 1.12, sprintf('%d%%', round(100 * qs(j))), 'FontSize', 10); end
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', lims, 'YLim', lims, 'FontSize', 13, 'TickDir', 'out', ...
    'XTick', [0.1 0.2 0.5 1 2 5 10], 'YTick', [0.1 0.2 0.5 1 2 5 10]);
axis(ax, 'square');
xlabel(ax, 'slow loom: duration at quantile (s)'); ylabel(ax, 'fast loom: duration at quantile (s)');
title(ax, 'C  quantile-quantile', 'FontWeight', 'normal');

ax = nexttile; hold(ax, 'on');
for k = 1:2
    c = i_p1;
    errorbar(ax, t0_f / fps .* (1 + 0.03 * (2 * k - 3)), est(k, c), est(k, c) - reshape(est_ci(k, c, 1), 1, []), ...
        reshape(est_ci(k, c, 2), 1, []) - est(k, c), 'o-', 'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), ...
        'LineWidth', 1.5, 'CapSize', 0, 'DisplayName', speed_names{k});
end
set(ax, 'XScale', 'log', 'XLim', [0.05 10.5], 'YLim', [0 1], 'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
xlabel(ax, 'already frozen for t_0 (s)'); ylabel(ax, 'P(still frozen 1 s later)');
legend(ax, 'Location', 'southeast', 'Box', 'off');
title(ax, 'D  once frozen for t_0, chance of 1 more second', 'FontWeight', 'normal');

ax = nexttile; hold(ax, 'on');
for k = 1:2
    xv = (1:nv) + 0.1 * (2 * k - 3);
    errorbar(ax, xv, rm_v(k, :), rm_v(k, :) - rm_v_ci(k, :, 1), rm_v_ci(k, :, 2) - rm_v(k, :), 'o', ...
        'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5, 'CapSize', 0, 'MarkerSize', 8, ...
        'DisplayName', speed_names{k});
end
set(ax, 'XTick', 1:nv, 'XTickLabel', {'censored', 'ends at contact', 'lasts to 10.5 s'}, 'XLim', [0.5 nv + 0.5], ...
    'FontSize', 13, 'TickDir', 'out');
xlabel(ax, 'contact treated as'); ylabel(ax, 'mean freeze within 10.5 s (s)');
legend(ax, 'Location', 'northwest', 'Box', 'off');
title(ax, 'E  contact censoring, three ways', 'FontWeight', 'normal');

ax = nexttile; hold(ax, 'on');
xg = 1:numel(nloom_groups);
for k = 1:2
    errorbar(ax, xg + 0.08 * (2 * k - 3), rm_ln(k, :), rm_ln(k, :) - rm_ln_ci(k, :, 1), rm_ln_ci(k, :, 2) - rm_ln(k, :), ...
        'o-', 'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5, 'CapSize', 0, 'DisplayName', speed_names{k});
end
set(ax, 'XTick', xg, 'XTickLabel', cellfun(@(g) sprintf('%d-%d', g(1), g(end)), nloom_groups, 'UniformOutput', false), ...
    'XLim', [0.6 numel(xg) + 0.4], 'FontSize', 13, 'TickDir', 'out');
xlabel(ax, 'loom number in session'); ylabel(ax, 'mean freeze within 10.5 s (s)');
legend(ax, 'Location', 'best', 'Box', 'off');
title(ax, 'F  across the session', 'FontWeight', 'normal');

out_dir = fullfile(paths_out.fig, 'fd_by_ls_tests');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
name = sprintf('fd_by_ls_tests_mindur%d_ct%d', min_dur, contact_threshold);
exportgraphics(fh, fullfile(out_dir, [name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
fprintf('\nsaved %s\n', fullfile(out_dir, name));

%% ════════════════════════════════════════════════════════════════════════
function S = km(d, ev, K)
% Kaplan-Meier on whole frames: S(k) = P(T > k frames), k = 1..K.
    d = d(:); ev = logical(ev(:));
    n_at = flipud(cumsum(flipud(accumarray(d, 1, [K 1]))));        % #(d >= k)
    d_k = zeros(K, 1);
    if any(ev), d_k = accumarray(d(ev), 1, [K 1]); end
    q = d_k ./ n_at; q(n_at == 0) = 0;
    S = cumprod(1 - q);
end

function r = rmst(S, fps)
% Mean duration restricted to the window: area under S from 0 to K frames.
    r = (1 + sum(S(1:end-1))) / fps;
end

function t = km_quant(S, qs, fps)
% Duration by which a fraction q of freezes has ended; NaN if not reached in the window.
    t = nan(1, numel(qs));
    for j = 1:numel(qs)
        k = find(S <= 1 - qs(j), 1);
        if ~isempty(k), t(j) = k / fps; end
    end
end
