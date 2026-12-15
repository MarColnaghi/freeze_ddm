%% ════════════════════════════════════════════════════════════════════════
%  VISUAL AID: what the drift gain does to a few DDM trajectories.
%  ------------------------------------------------------------------------
%  Three accumulator paths (three fixed seeds) drawn against the bound, then
%  redrawn at a lower beta -- the figure is built once and the line/marker data
%  are swapped in place, so the change in slope is the only thing that moves.
%
%  Only the paths that are actually drawn get simulated (3 per beta, not 2000),
%  they are integrated as one matrix instead of frame by frame, and the social-
%  motion pipeline -- ~11 s of loading and parsing -- is skipped unless the
%  drift really is driven by it. Same seeds, same figure, ~40x less work.
% ════════════════════════════════════════════════════════════════════════
clearvars; close all; clc;
paths = path_generator('folder', 'sims/visual_aid/leak');

dt    = 1/60;                 % s / frame (native social-motion rate)
sigma = 1.0;                  % diffusion SD
theta = 1.7;                  % bound -- keep SMALL: at the extrema end (checks
                              % 4/5) a crossing must happen within ONE frame,
                              % where the noise SD is only sigma*sqrt(dt) ~ 0.13,
                              % so a large theta would make the extrema detector
                              % ~never fire (endpoint -> 100% censored).
leak  = 2;                    % 0 = perfect accumulator
x0    = 0;                    % initial position, ABSOLUTE units (same scale as
                              % theta, matching sim_leaky_accumulator) -- pass
                              % e.g. 0.3*theta for a bayes_fpe-style head start
betas = [0];            % drift gains, shown one after the other
idx_traj = [42 44 450 ];       % seeds of the paths on show
n = 631;                      % frames = width of the [0 630] social-motion window

%% ── Drive ───────────────────────────────────────────────────────────────
%  A constant drive is what the figure has always drawn (the old script loaded
%  the real signal and then overwrote it), so it is the default and costs
%  nothing. Set use_real_drift = true to drive the accumulator with a REAL
%  per-frame social-motion bout instead, loaded with the same pipeline as the
%  validation section at the bottom of this file.
use_real_drift = false;
sm = 1.2*ones(n, 1);

if use_real_drift
    paths      = path_generator('folder', 'sims/visual_aid');
    idx_trial  = 950; % 2021; 5222; 11; 3394; 2020; 1918; 1001; 100 is great;
                      % 4548; 878; 917; 6666; 3945; 412; 7327; 3331 is fantastic
    bouts      = importdata(fullfile(paths.dataset, 'bouts.mat'));
    bouts_proc = data_parser_new(bouts, 'type','immobility', 'period','loom', ...
                                 'window','le', 'nloom', 2:20);
    sm_signal  = extract_sm_from_bouts(bouts_proc, 'type','onsets', ...
                                 'output_type','mat', 'window', [0 630], 'norm_factor', 10);
    sm = fillmissing(sm_signal(idx_trial, :).', 'previous');
    n  = numel(sm);
end

%% ── Figure ──────────────────────────────────────────────────────────────
fh = figure('Color','w','Position',[10 10 600 310]);
tl = tiledlayout(1, 1, 'TileSpacing', 'tight', 'Padding', 'tight');
hold on
dot_size = 260;
frames   = (0:n-1)';
for b = 1:numel(betas)

    [traj, last_frame] = accumulate(betas(b)*sm, theta, sigma, leak, dt, idx_traj, x0);

    if b == 1
        trj_hndl = plot(frames, traj, 'LineWidth', 1.5, 'Color', [0.75 0.75 0.75]);
        plot([-50 n + 50], [theta theta], 'LineWidth', 3.5, 'Color', 'k');
        plot([0 0], [theta 0], 'k--', 'LineWidth', 3.5);
        plot([0 0], [0 -3], 'k-', 'LineWidth', 3.5);

        scatter(0, x0, dot_size, 'filled', 'k')

        sc_hndl = gobjects(1, numel(idx_traj));
        for i = 1:numel(idx_traj)
            sc_hndl(i) = scatter(last_frame(i), theta, dot_size, 'filled', ...
                                 'MarkerFaceColor', [1 0.33 0.33]);
        end

        apply_generic(gca, 'xlim', [-25 n + 25], 'ylim', [-.75 theta], 'no_y', true, 'no_x', true)
    else
        pause(1)
        for i = 1:numel(idx_traj)
            trj_hndl(i).YData = traj(:,i);
            sc_hndl(i).XData  = last_frame(i);
        end
    end
  %  exporter(fh, paths, sprintf('ddm_schematic_leak%g_x0%g_mu_%d.pdf', leak, x0, b))
end

%% ── The leak loop: three stages per leak value ──────────────────────────
%  One figure per lambda, exported three times as it is built up:
%    1  ..._leak<l>.pdf          trajectories only
%    2  ..._leak<l>_arrows.pdf   one path singled out; at three points along it
%                                (pos_frac of its life)
%                                two arrows leave the current DV: UP = constant
%                                push mu, DOWN = leak lambda*x. Both are drawn
%                                on the SAME scale (arrow_scale), so the down
%                                arrow grows with x and matches the up arrow
%                                exactly at the steady state mu/lambda.
%    3  ..._leak<l>_with_ss.pdf  all paths again + mean path + steady state
%  The mean path is the noise-free one (same update rule, sigma = 0), i.e. the
%  expected path of the UNBOUNDED process, cut where it reaches the bound. The
%  survivor average (mean(traj,2,'omitnan')) is biased low once the fast paths
%  have been absorbed, so it is not used.
rng(999)

leak        = [0 0.4 1];
theta       = 2.2;
rng(5)
idx_traj    = randi(1000, 1, 50);
dot_size    = 80;
green_color = cbrewer2('Greens', 3);
sm          = 1.2 * ones(n, 1);
mu          = sm(1);

% stage 2
focus       = [];                  % column of idx_traj to single out, [] = auto
pos_frac    = [0.15 0.3 0.95];     % arrow positions, as fractions of the focus
                                   % path's life (crossing frame, or n if censored)
arrow_scale = 1.5;                 % DV units drawn per unit rate (1/s), both arrows
arrow_lw    = 4.5;
arrow_labels = true;               % mu / lambda*x at the tips of the last pair
col_push    = hex2rgb('#DF3365');
col_leak    = hex2rgb('#13D17F');
col_bg      = [0.85 0.85 0.85];
col_faded   = [0.94 0.94 0.94];

for c = 1:numel(leak)
    fh2 = figure('Color','w','Position',[640 10 600 345]); hold on

    [traj, last_frame] = accumulate(sm, theta, sigma, leak(c), dt, idx_traj, x0);

    % ── Stage 1: trajectories only ─────────────────────────────────────
    trj_hndl = plot(frames, traj, 'LineWidth', 1, 'Color', col_bg);
    plot([-50 n + 50], [theta theta], 'LineWidth', 2.5, 'Color', 'k');
    plot([0 0], [theta 0], 'k-', 'LineWidth', 2.5);
    plot([0 0], [0 -3], 'k-', 'LineWidth', 2.5);
    text(n, theta + 0.1, sprintf('\\lambda = %.1f', leak(c)), 'Interpreter', 'tex', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 20)
    scatter(0, x0, dot_size, 'filled', 'k')

    sc_hndl = gobjects(1, numel(idx_traj));
    for i = 1:numel(idx_traj)
        sc_hndl(i) = scatter(last_frame(i), theta, dot_size, 'filled', ...
            'MarkerFaceColor', green_color(c,:), 'MarkerFaceAlpha', 0.85, ...
            'MarkerEdgeColor', 'k');
        
    end

    apply_generic(gca, 'xlim', [-25 n + 25], 'ylim', [-2.5 theta + 3.5], 'no_y', true, 'no_x', true)
    text(-10, 0, 'x_{0}', 'HorizontalAlignment', 'right', 'FontSize', 20, 'Interpreter', 'tex')
    apply_generic(gca, 'xlims', [-0.2 n + 0.2], 'ylim', [])

    exporter(fh2, paths, sprintf('ddm_rtdist_leak%g.pdf', leak(c)))

    % ── Stage 2: one path, push vs leak arrows ─────────────────────────
    % every path's life T and its DV at pos_frac*T
    T     = last_frame + 1;  T(isnan(T)) = n;       % 1-based crossing frame / n
    pos   = max(1, round(pos_frac(:) * T));         % numel(pos_frac) x paths
    xpos  = traj(sub2ind(size(traj), pos, repmat(1:numel(T), numel(pos_frac), 1)));
    if isempty(focus)
        % a path whose DV RISES across the three points (so the down arrow
        % grows), starting clearly above x0 and staying below mu/lambda (so
        % the down arrow never outgrows the up one); among those, long-lived
        % and with well-separated DV values
        x_ref = min(theta, mu/leak(c));             % mu/0 = Inf -> theta
        incr  = diff([x0*ones(1, numel(T)); xpos], 1, 1);
        score = T/n + 3*min(incr, [], 1)/x_ref;
        score(any(incr <= 0, 1) | xpos(1,:) < 0.15*x_ref | xpos(end,:) > x_ref) = -Inf;
        [best, f] = max(score);
        if ~isfinite(best), [~, f] = max(T); end    % nobody qualifies: longest
    else
        f = focus;
    end

    set(trj_hndl, 'Color', col_faded);
    set(sc_hndl,  'MarkerFaceAlpha', 0, 'MarkerEdgeAlpha', 0);
    set(sc_hndl(f), 'MarkerFaceAlpha', 0.85, 'MarkerEdgeAlpha', 1);

    ax2 = gca;  drawnow                             % data_arrow needs final layout
    st2 = plot(frames, traj(:,f), 'k-', 'LineWidth', 2);
    for j = 1:numel(pos_frac)
        fr = pos(j,f);
        xv = traj(fr,f);
        L_push =  arrow_scale*mu;
        L_leak = -arrow_scale*leak(c)*xv;
        st2 = [st2, ...
            data_arrow(ax2, frames(fr)*[1 1], xv + [0 L_push], col_push, arrow_lw), ...
            data_arrow(ax2, frames(fr)*[1 1], xv + [0 L_leak], col_leak, arrow_lw), ...
            scatter(frames(fr), xv, 90, 'w', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 2)]; %#ok<AGROW>
        if arrow_labels && j == 1
            st2(end+1) = text(frames(fr), xv + L_push + 0.05, 'b_{0}', 'Color', col_push, ...
                'FontSize', 22, 'Interpreter', 'tex', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom'); %#ok<AGROW>
            if leak(c) > 0
                st2(end+1) = text(frames(fr), xv + L_leak - 0.05, '\lambdax', 'Color', col_leak, ...
                    'FontSize', 22, 'Interpreter', 'tex', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top'); %#ok<AGROW>
            end
        end
    end
    uistack(sc_hndl(f), 'top');

    exporter(fh2, paths, sprintf('ddm_rtdist_leak%g_arrows.pdf', leak(c)))

    % ── Stage 3: all paths + mean path + steady state ──────────────────
    delete(st2);
    set(trj_hndl, 'Color', col_bg);
    set(sc_hndl,  'MarkerFaceAlpha', 0.85, 'MarkerEdgeAlpha', 1);

    decay = 1 - leak(c)*dt;                             % same rule as accumulate,
    m_path = filter(1, [1 -decay], sm*dt) + x0*decay.^((1:n)');   % sigma = 0
    k_cut  = find(m_path >= theta, 1);
    if ~isempty(k_cut), m_path(k_cut) = theta; m_path(k_cut+1:end) = NaN; end

    if leak(c) > 0
        plot([0 n + 50], [mu/leak(c) mu/leak(c)], ':', 'LineWidth', 2.5, ...
            'Color', green_color(c,:));
    end
    plot(frames, m_path, 'k-', 'LineWidth', 2.5);
    uistack(sc_hndl(f),  'up');

    exporter(fh2, paths, sprintf('ddm_rtdist_leak%g_with_ss.pdf', leak(c)))
end


%% ════════════════════════════════════════════════════════════════════════
function [traj, last_frame] = accumulate(drift, theta, sigma, leak, dt, seeds, x0)
%ACCUMULATE  The paths of a handful of seeds, integrated as one matrix.
%   Same step, same noise stream and same crossing rule as sim_leaky_accumulator
%   -- one randn per frame, in frame order, under rng(seed) -- so column k is
%   exactly the path sim_leaky_accumulator(..., seeds(k)) returns. The loop runs
%   over the 3 seeds, not over the 631 frames.
%
%   x0 : initial position (optional, default 0), absolute units like theta.
%
%   traj       : n x numel(seeds), NaN after each path's crossing, with the
%                crossing sample snapped onto theta so the marker sits on it.
%   last_frame : crossing frame on the 0-based x axis, NaN for a path that never
%                crossed -- scatter() draws nothing at NaN, so an undecided path
%                simply gets no marker instead of a faked one at the last frame.

    n = numel(drift);
    m = numel(seeds);

    z = zeros(n, m);
    for k = 1:m
        rng(seeds(k));
        z(:,k) = randn(n, 1);
    end

    if nargin < 7 || isempty(x0), x0 = 0; end

    decay = 1 - leak*dt;
    inc   = drift(:)*dt + sigma*sqrt(dt)*z;
    if decay == 1
        traj = cumsum(inc, 1);                      % leak = 0: perfect integrator
    else
        traj = filter(1, [1 -decay], inc, [], 1);   % leaky: exp(-leak*t) memory
    end
    if x0 ~= 0                                      % a head start that leaks away
        traj = traj + x0 * decay.^((1:n)');         % too: x0 decays like the rest
    end

    % An absorbing bound leaves the path BEFORE the crossing untouched, which is
    % why the whole bundle can be integrated first and cut afterwards.
    [crossed, k_hit]    = max(traj >= theta, [], 1);
    crossed             = logical(crossed);
    last_frame          = nan(1, m);                % never crossed -> no decision,
    last_frame(crossed) = k_hit(crossed);           % so no crossing frame and no dot

    traj((1:n)' > last_frame) = NaN;                % NaN compares false: nothing cut
    traj(sub2ind(size(traj), k_hit(crossed), find(crossed))) = theta;

    last_frame = last_frame - 1;                    % 1-based frame -> 0-based axis
end

function rt = rt_only(drift, theta, sigma, leak, dt, x0, N)
%RT_ONLY  First-passage times only, for N trials.
%   Identical step and crossing rule to accumulate(), but the paths are thrown
%   away chunk by chunk instead of kept, so N can be large without the n x N
%   matrix. The seed is fixed here, so the two beta stages see the SAME noise
%   and differ only in drift. NaN = never crossed inside the window.

    n = numel(drift);  decay = 1 - leak*dt;  chunk = 5000;
    rt = nan(1, N);
    rng(0);
    for a = 1:chunk:N
        m = min(chunk, N - a + 1);
        x = filter(1, [1 -decay], drift(:)*dt + sigma*sqrt(dt)*randn(n, m), [], 1) ...
            + x0 * decay.^((1:n)');
        [cr, k] = max(x >= theta, [], 1);  cr = logical(cr);
        r = nan(1, m);  r(cr) = k(cr)*dt;
        rt(a:a+m-1) = r;
    end
end
