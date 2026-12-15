% Loom-evoked freeze duration, slow against fast loom: Kaplan-Meier curves and the
% exit rate over the time since freeze onset, to see where the two speeds part.
%
% Every freeze counts on its own (no clustering by fly). Freezes are those of
% loom_evoked_freezes with min_dur frames, so the curves are conditional on the
% freeze having lasted min_dur (left truncation at min_dur / 60 s). Contact, the end
% of the loom cycle (obs_cap) and the end of the recording are right-censored.
%
% Panels
%   A  survival S(t) = P(still frozen at t | frozen at min_dur), Greenwood 95% bands
%      (log-log), number at risk under the axis
%   B  exit rate (hazard, 1/s) in time bins: events / time at risk in the bin,
%      exact Poisson 95% intervals
%   C  fast / slow rate ratio per bin, 95% interval on the log scale

min_dur = 4;              % frames, 0.067 s at 60 fps
contact_threshold = 70;    % px, as in fd_distr_withparam
fps = 60;
n_bins = 30;              % log-spaced exit-rate bins (the old hand-set grid had 11)
% edges snapped to whole frames (durations are whole frames), duplicates dropped, so the
% earliest bins are one or two frames wide instead of fractions of a frame
edges_s = unique(round(exp(linspace(log(min_dur), log(10.5 * fps), n_bins + 1)))) / fps;
ticks_s = [4/60 0.2 0.5 1 2 5 10];

id_code = 'imm3_mob3_pc4';
paths_out = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', id_code, 'imfirst', false);
col = cmapper();
thresholds = define_thresholds('min_dur', min_dur);

bouts = importdata(fullfile(paths_out.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, thresholds);
F = loom_evoked_freezes(bouts, 'already_frozen', false, 'min_dur', min_dur, 'contact_threshold', contact_threshold);

t_all = F.durations / fps;             % s, time observed
ev_all = ~logical(F.is_censored);
speed_names = {'slow', 'fast'};
cmap = col.vars.ls;
cols = [cmap(round(0.5 * end), :); cmap(end, :)];

fprintf('%d freezes >= %d frames (%.2f s), contact threshold %d px\n', height(F), min_dur, min_dur / fps, contact_threshold);

fh = figure('Color', 'w', 'Position', [100 100 1500 480]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

nb = numel(edges_s) - 1;
rate = nan(2, nb); rate_lo = rate; rate_hi = rate; d_bin = rate; pt_bin = rate;
at_risk = nan(2, numel(ticks_s));

ax1 = nexttile(1); hold(ax1, 'on');
for s = 0:1
    k = s + 1;
    idx = F.ls == s;
    t = t_all(idx); ev = ev_all(idx);

    % Kaplan-Meier with Greenwood log-log bands
    tu = unique(t(ev));
    n_r = arrayfun(@(x) sum(t >= x), tu);
    d = arrayfun(@(x) sum(t == x & ev), tu);
    S = cumprod(1 - d ./ n_r);
    V = cumsum(d ./ (n_r .* (n_r - d)));
    se = sqrt(V) ./ abs(log(S));
    lo = S .^ exp(1.96 * se); hi = S .^ exp(-1.96 * se);
    lo(S == 0 | ~isfinite(lo)) = NaN; hi(S == 0 | ~isfinite(hi)) = NaN;

    x = [min_dur / fps; tu]; y = [1; S]; ylo = [1; lo]; yhi = [1; hi];
    [xs, ys] = stairs(x, y); [~, ylos] = stairs(x, ylo); [~, yhis] = stairs(x, yhi);
    ok = ~isnan(ylos) & ~isnan(yhis);
    fill(ax1, [xs(ok); flipud(xs(ok))], [ylos(ok); flipud(yhis(ok))], cols(k, :), ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax1, xs, ys, 'Color', cols(k, :), 'LineWidth', 2, 'DisplayName', ...
        sprintf('%s (n = %d)', speed_names{k}, sum(idx)));

    at_risk(k, :) = arrayfun(@(x) sum(t >= x), ticks_s);
    med = x(find(y <= 0.5, 1));
    if isempty(med), med = NaN; end    % median not reached (heavy censoring); keep fprintf args aligned
    fprintf('%s: n = %d, events %d, censored %.1f%% (contact %.1f%%), KM median %.2f s, S(1 s) %.2f, S(3 s) %.2f, S(6 s) %.2f\n', ...
        speed_names{k}, sum(idx), sum(ev), 100 * mean(~ev), 100 * mean(F.censored_contacts(idx)), med, ...
        y(find(x <= 1, 1, 'last')), y(find(x <= 3, 1, 'last')), y(find(x <= 6, 1, 'last')));

    % Piecewise-constant hazard
    for b = 1:nb
        a0 = edges_s(b); a1 = edges_s(b + 1);
        pt_bin(k, b) = sum(max(0, min(t, a1) - a0));
        d_bin(k, b) = sum(ev & t > a0 & t <= a1);
        rate(k, b) = d_bin(k, b) / pt_bin(k, b);
        if d_bin(k, b) > 0, rate_lo(k, b) = gaminv(0.025, d_bin(k, b)) / pt_bin(k, b); else, rate_lo(k, b) = 0; end
        rate_hi(k, b) = gaminv(0.975, d_bin(k, b) + 1) / pt_bin(k, b);
    end
end
set(ax1, 'XScale', 'log', 'XLim', [min_dur / fps 10.5], 'YLim', [0 1], 'XTick', ticks_s, 'FontSize', 14, 'TickDir', 'out');
xlabel(ax1, 'time since freeze onset (s)'); ylabel(ax1, 'P(still frozen)');
legend(ax1, 'Location', 'southwest', 'Box', 'off');
title(ax1, 'A  Kaplan-Meier', 'FontWeight', 'normal');
% Number at risk, written inside the axes along the top
for k = 1:2
    for j = 1:numel(ticks_s)
        text(ax1, ticks_s(j), 1.04 - 0.05 * k + 0.0, sprintf('%d', at_risk(k, j)), 'Color', cols(k, :), ...
            'HorizontalAlignment', 'center', 'FontSize', 10, 'Clipping', 'off');
    end
end
text(ax1, min_dur / fps, 1.06, 'at risk', 'FontSize', 10, 'Color', [0.4 0.4 0.4], 'Clipping', 'off');

mid = sqrt(edges_s(1:end-1) .* edges_s(2:end));
ax2 = nexttile(2); hold(ax2, 'on');
for k = 1:2
    dx = mid * (1 + 0.03 * (2 * k - 3));
    errorbar(ax2, dx, rate(k, :), rate(k, :) - rate_lo(k, :), rate_hi(k, :) - rate(k, :), 'o-', ...
        'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5, 'CapSize', 0);
end
set(ax2, 'XScale', 'log', 'XLim', [min_dur / fps 10.5], 'XTick', ticks_s, 'FontSize', 14, 'TickDir', 'out');
xlabel(ax2, 'time since freeze onset (s)'); ylabel(ax2, 'exit rate (1/s)');
title(ax2, 'B  hazard of ending the freeze', 'FontWeight', 'normal');

ax3 = nexttile(3); hold(ax3, 'on');
rr = rate(2, :) ./ rate(1, :);
se_rr = sqrt(1 ./ d_bin(1, :) + 1 ./ d_bin(2, :));
yline(ax3, 1, 'k:');
okb = all(d_bin > 0, 1);    % a bin with no ends at one speed has no finite ratio
errorbar(ax3, mid(okb), rr(okb), rr(okb) - rr(okb) .* exp(-1.96 * se_rr(okb)), rr(okb) .* exp(1.96 * se_rr(okb)) - rr(okb), 'ko-', ...
    'MarkerFaceColor', 'k', 'LineWidth', 1.5, 'CapSize', 0);
set(ax3, 'XScale', 'log', 'YScale', 'log', 'XLim', [min_dur / fps 10.5], 'XTick', ticks_s, 'FontSize', 14, 'TickDir', 'out');
xlabel(ax3, 'time since freeze onset (s)'); ylabel(ax3, 'exit rate, fast / slow');
title(ax3, 'C  rate ratio', 'FontWeight', 'normal');

fprintf('\n%-12s %8s %8s %10s %10s %8s %16s\n', 'bin (s)', 'd slow', 'd fast', 'h slow', 'h fast', 'ratio', '95% CI');
for b = 1:nb
    fprintf('%5.2f-%-6.2f %8d %8d %10.3f %10.3f %8.2f   [%5.2f, %5.2f]\n', edges_s(b), edges_s(b + 1), d_bin(1, b), d_bin(2, b), ...
        rate(1, b), rate(2, b), rr(b), rr(b) * exp(-1.96 * se_rr(b)), rr(b) * exp(1.96 * se_rr(b)));
end

% Cox HR fast vs slow over the whole range (one number, assumes proportional hazards)
[b, ~, ~, st] = coxphfit(double(F.ls), t_all, 'Censoring', double(~ev_all));
fprintf('\nCox HR fast vs slow (all freezes independent): %.2f [%.2f, %.2f], p = %.2g\n', exp(b), ...
    exp(b - 1.96 * st.se), exp(b + 1.96 * st.se), st.p);

out_dir = fullfile(paths_out.fig, 'km_by_ls');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
name = sprintf('km_by_ls_mindur%d_ct%d_nb%d', min_dur, contact_threshold, numel(edges_s) - 1);
exportgraphics(fh, fullfile(out_dir, [name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
fprintf('saved %s\n', fullfile(out_dir, name));
