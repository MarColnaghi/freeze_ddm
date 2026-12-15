% Simulated loom-evoked freezes: loom speed sets where the decision variable starts,
% and the accumulator leaks. Run through the same KM / hazard / rate-ratio analysis as
% experimental_vars/km_by_ls.m to see what this model predicts for the data.
%
% Model (same update rule as sim_leaky_accumulator)
%   x(k+1) = x(k)*(1 - lambda*dt) + mu*dt + sigma*sqrt(dt)*randn,   x(0) = x0(speed)
%   the freeze ends at the first frame with x >= theta.
% With leak, x relaxes to mu/lambda whatever x0 was, so the head start is forgotten
% on a timescale 1/lambda: the exit rates of the two speeds should differ early and
% meet later. The no-leak row is the control: same x0 shift, no forgetting term.
%
% Observation, as in the data
%   freezes shorter than min_dur frames are dropped (left truncation);
%   contact arrives at an exponential time (rate contact_rate) and the window ends
%   at T_max, both right-censoring.
%
% Rows: models. Columns
%   1  mean DV: noise-free path (dashed) and mean over freezes still going (solid)
%   2  Kaplan-Meier, Greenwood log-log 95% bands
%   3  exit rate per bin, exact Poisson 95% intervals
%   4  fast / slow rate ratio per bin, 95% interval on the log scale

clearvars; close all; clc;
rng(1);

fps = 60; dt = 1 / fps;
T_max = 10.5;                  % s, observation window (end of loom cycle)
n = round(T_max * fps);
N = 5000;                      % simulated freezes per speed
min_dur = 4;                   % frames, as in km_by_ls
contact_rate = 0.1;            % 1/s, contact censoring

sigma = 1;
theta = 2.2;
x0 = [0.8 -0.4];               % start of the DV, {slow, fast}: fast loom = deeper freeze
models = struct('name', {'leak (\lambda = 1)', 'no leak (\lambda = 0)'}, ...
                'lambda', {1, 0}, ...
                'mu', {1.2, 0.5});

speed_names = {'slow', 'fast'};
cols = [0.40 0.60 0.85; 0.10 0.20 0.55];
edges_s = [4/60 0.2 0.3 0.45 0.7 1 1.5 2.25 3.25 4.75 7 10.5];
ticks_s = [4/60 0.2 0.5 1 2 5 10];
nb = numel(edges_s) - 1;
mid = sqrt(edges_s(1:end-1) .* edges_s(2:end));
tt = (1:n)' * dt;

nm = numel(models);
fh = figure('Color', 'w', 'Position', [50 50 1800 460 * nm]);
tl = tiledlayout(nm, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

for m = 1:nm
    lam = models(m).lambda; mu = models(m).mu;
    rate = nan(2, nb); rate_lo = rate; rate_hi = rate; d_bin = rate;

    ax0 = nexttile(tl); hold(ax0, 'on');
    ax1 = nexttile(tl); hold(ax1, 'on');
    ax2 = nexttile(tl); hold(ax2, 'on');
    ax3 = nexttile(tl); hold(ax3, 'on');

    fprintf('\n=== %s, mu = %.2f, theta = %.2f, x0 slow/fast = %.2f / %.2f ===\n', ...
        models(m).name, mu, theta, x0(1), x0(2));

    for k = 1:2
        % ── simulate ──
        x = x0(k) * ones(N, 1);
        hit = nan(N, 1);
        alive = true(N, 1);
        mean_alive = nan(n, 1);
        decay = 1 - lam * dt;
        for f = 1:n
            x(alive) = x(alive) * decay + mu * dt + sigma * sqrt(dt) * randn(sum(alive), 1);
            new = alive & x >= theta;
            hit(new) = f;
            alive(new) = false;
            if sum(alive) >= 50, mean_alive(f) = mean(x(alive)); end
        end
        contact = ceil(exprnd(1 / contact_rate, N, 1) * fps);   % frames
        crossed = ~isnan(hit);
        hit(~crossed) = Inf;
        dur_f = min([hit, contact, n * ones(N, 1)], [], 2);
        ev = crossed & hit <= contact;
        keep = dur_f >= min_dur;
        t = dur_f(keep) * dt; ev = ev(keep);

        % ── column 1: mean DV ──
        if lam > 0
            m_free = mu / lam + (x0(k) - mu / lam) * exp(-lam * tt);
        else
            m_free = x0(k) + mu * tt;
        end
        plot(ax0, tt, m_free, '--', 'Color', cols(k, :), 'LineWidth', 1.2, 'HandleVisibility', 'off');
        plot(ax0, tt, mean_alive, '-', 'Color', cols(k, :), 'LineWidth', 2, 'DisplayName', speed_names{k});

        % ── column 2: Kaplan-Meier ──
        tu = unique(t(ev));
        n_r = arrayfun(@(a) sum(t >= a), tu);
        d = arrayfun(@(a) sum(t == a & ev), tu);
        S = cumprod(1 - d ./ n_r);
        V = cumsum(d ./ (n_r .* (n_r - d)));
        se = sqrt(V) ./ abs(log(S));
        lo = S .^ exp(1.96 * se); hi = S .^ exp(-1.96 * se);
        lo(S == 0 | ~isfinite(lo)) = NaN; hi(S == 0 | ~isfinite(hi)) = NaN;
        xs0 = [min_dur / fps; tu]; ys0 = [1; S];
        [xs, ys] = stairs(xs0, ys0); [~, ylos] = stairs(xs0, [1; lo]); [~, yhis] = stairs(xs0, [1; hi]);
        ok = ~isnan(ylos) & ~isnan(yhis);
        fill(ax1, [xs(ok); flipud(xs(ok))], [ylos(ok); flipud(yhis(ok))], cols(k, :), ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax1, xs, ys, 'Color', cols(k, :), 'LineWidth', 2, 'DisplayName', ...
            sprintf('%s (n = %d)', speed_names{k}, numel(t)));
        med = xs0(find(ys0 <= 0.5, 1)); if isempty(med), med = NaN; end
        fprintf('%s: n = %d, events %d, censored %.1f%%, KM median %.2f s, S(1 s) %.2f, S(3 s) %.2f, S(6 s) %.2f\n', ...
            speed_names{k}, numel(t), sum(ev), 100 * mean(~ev), med, ...
            ys0(find(xs0 <= 1, 1, 'last')), ys0(find(xs0 <= 3, 1, 'last')), ys0(find(xs0 <= 6, 1, 'last')));

        % ── column 3: piecewise-constant hazard ──
        for b = 1:nb
            a0 = edges_s(b); a1 = edges_s(b + 1);
            pt = sum(max(0, min(t, a1) - a0));
            d_bin(k, b) = sum(ev & t > a0 & t <= a1);
            rate(k, b) = d_bin(k, b) / pt;
            if d_bin(k, b) > 0, rate_lo(k, b) = gaminv(0.025, d_bin(k, b)) / pt; else, rate_lo(k, b) = 0; end
            rate_hi(k, b) = gaminv(0.975, d_bin(k, b) + 1) / pt;
        end
        dx = mid * (1 + 0.03 * (2 * k - 3));
        errorbar(ax2, dx, rate(k, :), rate(k, :) - rate_lo(k, :), rate_hi(k, :) - rate(k, :), 'o-', ...
            'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5, 'CapSize', 0);
    end

    % ── column 4: rate ratio ──
    rr = rate(2, :) ./ rate(1, :);
    se_rr = sqrt(1 ./ d_bin(1, :) + 1 ./ d_bin(2, :));
    okb = all(d_bin > 0, 1);
    yline(ax3, 1, 'k:');
    errorbar(ax3, mid(okb), rr(okb), rr(okb) - rr(okb) .* exp(-1.96 * se_rr(okb)), ...
        rr(okb) .* exp(1.96 * se_rr(okb)) - rr(okb), 'ko-', 'MarkerFaceColor', 'k', 'LineWidth', 1.5, 'CapSize', 0);

    fprintf('%-12s %8s %8s %10s %10s %8s %16s\n', 'bin (s)', 'd slow', 'd fast', 'h slow', 'h fast', 'ratio', '95% CI');
    for b = 1:nb
        fprintf('%5.2f-%-6.2f %8d %8d %10.3f %10.3f %8.2f   [%5.2f, %5.2f]\n', edges_s(b), edges_s(b + 1), ...
            d_bin(1, b), d_bin(2, b), rate(1, b), rate(2, b), rr(b), ...
            rr(b) * exp(-1.96 * se_rr(b)), rr(b) * exp(1.96 * se_rr(b)));
    end

    % ── axes ──
    yline(ax0, theta, 'k-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    if lam > 0, yline(ax0, mu / lam, 'k:', 'HandleVisibility', 'off'); end
    set(ax0, 'XScale', 'log', 'XLim', [min_dur / fps 10.5], 'YLim', [min(x0) - 0.3, theta + 0.2], ...
        'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
    ylabel(ax0, 'decision variable'); legend(ax0, 'Location', 'northwest', 'Box', 'off');
    title(ax0, models(m).name, 'FontWeight', 'normal', 'Interpreter', 'tex');

    set(ax1, 'XScale', 'log', 'XLim', [min_dur / fps 10.5], 'YLim', [0 1], 'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
    ylabel(ax1, 'P(still frozen)'); legend(ax1, 'Location', 'southwest', 'Box', 'off');
    title(ax1, 'Kaplan-Meier', 'FontWeight', 'normal');

    set(ax2, 'XScale', 'log', 'XLim', [min_dur / fps 10.5], 'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
    ylabel(ax2, 'exit rate (1/s)'); title(ax2, 'hazard of ending the freeze', 'FontWeight', 'normal');

    set(ax3, 'XScale', 'log', 'YScale', 'log', 'XLim', [min_dur / fps 10.5], 'XTick', ticks_s, 'FontSize', 13, 'TickDir', 'out');
    ylabel(ax3, 'exit rate, fast / slow'); title(ax3, 'rate ratio', 'FontWeight', 'normal');

    if m == nm
        for a = [ax0 ax1 ax2 ax3], xlabel(a, 'time since freeze onset (s)'); end
    end
end

paths = path_generator('folder', 'sims/km_by_ls');
if ~exist(paths.fig, 'dir'), mkdir(paths.fig); end
name = sprintf('sim_km_by_ls_x0_%g_%g', x0(1), x0(2));
exportgraphics(fh, fullfile(paths.fig, [name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(paths.fig, [name '.pdf']), 'ContentType', 'vector');
fprintf('\nsaved %s\n', fullfile(paths.fig, name));
