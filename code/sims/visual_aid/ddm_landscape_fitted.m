%% ════════════════════════════════════════════════════════════════════════
%  VISUAL AID: DDM paths and landscape U(x) for the FITTED leaky model.
%  ------------------------------------------------------------------------
%  Same figure as ddm_landscape.m, but with the posterior means of the fit
%       dx = (bias + gain*s - leak*x) dt + sigma dW,   sigma = 1,
%  conventions of the TV fits in bayes_fpe_fork (model_helpers/tv_core.py,
%  configs/run_configs/resolved_20261009_contact70.yaml):
%    - time in seconds, x starts at 0 (bias form, x0 pinned),
%    - upper bound absorbing, lower edge x_min = -5 REFLECTING,
%    - s(t) = social motion / 10.
%  The landscape needs one fixed input, so s is held at s_bar (the average
%  social motion). The drift is then a straight line in x and U(x), computed
%  numerically as U = -int f dx, is a parabola centred on
%       x* = (bias + gain*s_bar)/leak.
%  With these numbers x* sits BELOW the start, so the bowl pulls x away from
%  the bound and the freeze ends when noise kicks x back over it.
%
%  Panels: left = 20 noisy paths (grey) + one example (black), absorbed at the
%  bound, three samples on the black path with their net push f(x) drawn as
%  HORIZONTAL arrows of length f*T_arrow (one scale per figure, shrunk only if a
%  tip would run too far); right = U(x) with the same samples as marbles sitting
%  on the curve and the tangent (slope U') as arrows. Arrows on both panels
%  come from the shared data_arrow (helper_functions/graphical_helpers).
%  Layout, grid, titles and marbles match ddm_landscape.m.
% ════════════════════════════════════════════════════════════════════════
clearvars; close all; clc;

do_export = true;
if do_export, paths = path_generator('folder', 'sims/visual_aid/leak'); end

%% ── Fitted parameters (posterior mean, sd, 95% CI) ──────────────────────
fit.bias  = -0.954;   % sd 0.048  [-1.034, -0.876]
fit.bound =  0.226;   % sd 0.042  [ 0.164,  0.301]
fit.gain  =  0.972;   % sd 0.043  [ 0.902,  1.045]
fit.leak  =  0.590;   % sd 0.035  [ 0.533,  0.649]

sigma = 1.0;                   % fixed in the fits (sets the scale)
x0    = 0;                     % start, pinned in the bias form
x_min = -5;                    % reflecting lower edge of the fit's solver

%% ── Input held fixed for the landscape ──────────────────────────────────
%  s = social motion / 10. One figure per entry of s_list: 0 = no social
%  motion (the bowl set by the bias alone), 0.24 = typical mean of s(t).
%  s_from_data = true replaces the second entry with the mean over the
%  loom-evoked freezes (same pipeline as prova_leak.m, ~10 s to load).
s_list      = [0 0.24];
s_from_data = false;
if s_from_data
    p_data     = path_generator('folder', 'sims/visual_aid');
    bouts      = importdata(fullfile(p_data.dataset, 'bouts.mat'));
    bouts_proc = data_parser_new(bouts, 'type','immobility', 'period','loom', ...
                                 'window','le', 'nloom', 2:20);
    sm_signal  = extract_sm_from_bouts(bouts_proc, 'type','onsets', ...
                                 'output_type','mat', 'window', [0 630], 'norm_factor', 10);
    s_list(2)  = mean(sm_signal(:), 'omitnan');
end

drift = @(x, s) fit.bias + fit.gain*s - fit.leak*x;   % f(x) at a fixed input s

%% ── Shared axes: same x range and same U scale in every figure ──────────
%  so the figures can sit side by side and the bowl visibly moves with s.
%  Every landscape panel gets the SAME y height, so a given slope (= push)
%  looks equally steep in all of them, and every curve is placed with U(bound)
%  at the same height (U's additive constant is arbitrary): the bowl then
%  rises or sinks with s, and its depth below the bound is the barrier.
xstar_all = (fit.bias + fit.gain*s_list)/fit.leak;
xl_shared = [max(x_min, min(xstar_all) - 3.2*sigma/sqrt(2*fit.leak)), fit.bound + 0.4];
xg_sh     = linspace(x_min, fit.bound + 2, 4001);
in_xl     = xg_sh >= xl_shared(1) & xg_sh <= xl_shared(2);
rel       = zeros(numel(s_list), 2);
for c = 1:numel(s_list)
    Ush = -cumtrapz(xg_sh, drift(xg_sh, s_list(c)));
    Ush = Ush - interp1(xg_sh, Ush, fit.bound);         % relative to the bound
    rel(c,:) = [min(Ush(in_xl)) max(Ush(in_xl))];
end
pad_U  = 0.15*(max(rel(:,2)) - min(rel(:,1)));
yl_rel = [min(rel(:,1)) - 1.4*pad_U, max(rel(:,2)) + pad_U];

for c = 1:numel(s_list)
    s_bar = s_list(c);
    u     = fit.bias + fit.gain*s_bar;          % net constant push
    leak  = fit.leak;
    theta = fit.bound;
    f     = @(x) drift(x, s_bar);               % drift as a function of x
    fprintf('s_bar = %.3f  ->  u = %.3f, x* = %.3f, bound = %.3f\n', ...
            s_bar, u, u/leak, theta);

    %% ── Simulation ──────────────────────────────────────────────────────────
    dt      = 1/240;               % s, the solver step of the fits
    T       = 10.5;                % s, t_max of the fits
    n       = round(T/dt) + 1;
    n_paths = 20;                  % grey paths (seeds 1:n_paths)
    t_skip  = 0.25;                % s: no samples this close to the start
    t_black = 3;                   % s: example path = the seed (of 1:500) whose
                                   % crossing is closest to this time

    %% ── Samples on the black path ───────────────────────────────────────────
    % target x of the samples: left of x* (in sd_ss units), then two points
    % between x* and the start (fractions of x0 - x*), kept away from x0 so
    % they do not hide under the start marble
    sample_left = 0.6;
    sample_frac = [0.35 0.75];
    sample_col = cbrewer2('Set2', 4);
    sample_sz  = 160;
    arrow_col  = [0.80 0.25 0.40];
    arrow_lw   = 2.5;                          % shaft width, both panels
    T_arrow    = 1.8;                          % s: left arrows have length f(x)*T_arrow,
                                               % shrunk per figure if a tip would go too far
    arrow_over = 0.35;                         % DV: how far a left arrow may run past the
                                               % panel's right edge (into the tile gap)
    tan_half   = 0.42;                         % x half-width of the tangents on U (wider x
                                               % range than ddm_landscape: same length on screen)

    %% ── Landscape: integrate the drift, differentiate it back ───────────────
    xg  = linspace(x_min, theta + 2, 4001);
    Ug  = -cumtrapz(xg, f(xg));                % U(x) = -int f dx
    Ug  = Ug - min(Ug);                        % constant is arbitrary
    dUg = gradient(Ug, xg);                    % U'(x)
    err = dUg(2:end-1) + f(xg(2:end-1));
    assert(max(abs(err)) < 1e-6, 'U''(x) should equal -f(x)')
    U     = @(x) interp1(xg, Ug,  x);
    dU    = @(x) interp1(xg, dUg, x);
    xstar = fzero(f, theta);                   % resting point = zero of the drift
    sd_ss = sigma/sqrt(2*leak);                % stationary spread around x*
    fprintf('barrier dU/kT = leak (B - x*)^2 / sigma^2 = %.2f\n', ...
            (U(theta) - U(xstar))/(sigma^2/2));

    %% ── Paths ───────────────────────────────────────────────────────────────
    t = (0:n-1)'*dt;
    drive = u*ones(n, 1);
    [grey_traj, ~] = simulate(drive, theta, sigma, leak, dt, 1:n_paths, x0, x_min);
    % example path: of seeds 1:500, the ones that reach the left target (so
    % every sample sits on the path), then the one crossing closest to t_black
    targ = [xstar - sample_left*sd_ss, xstar + sample_frac*(x0 - xstar)];
    [all_traj, t_hit_all] = simulate(drive, theta, sigma, leak, dt, 1:500, x0, x_min);
    reach = min(all_traj(t >= t_skip, :), [], 1) <= targ(1);
    score = abs(t_hit_all - t_black);  score(~reach) = NaN;
    [~, black_seed] = min(score);                          % NaN never wins
    blk = all_traj(:, black_seed);
    fprintf('black path: seed %d, crosses at %.2f s; median crossing of 500 = %.2f s\n', ...
            black_seed, t_hit_all(black_seed), median(t_hit_all, 'omitnan'));

    ok   = find(~isnan(blk) & t >= t_skip);  ok = ok(ok < max(ok));   % skip start/crossing
    k_s  = zeros(1, numel(targ));
    for i = 1:numel(targ)
        [~, j] = min(abs(blk(ok) - targ(i)));  k_s(i) = ok(j);
    end
    xs_s = blk(k_s).';  ts_s = t(k_s).';

    %% ── Figure ──────────────────────────────────────────────────────────────
    xl      = xl_shared;                   % same in every figure
    tl      = [-0.4, T];
    grey    = [0.92 0.92 0.92];
    greens  = cbrewer2('Greens', 3);
    lw_axis = 1.8;

    fh  = figure('Color','w','Position',[10 10 550 350]);
    tlo = tiledlayout(fh, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Left: paths, x horizontal, time down
    axL = nexttile(tlo);  hold(axL,'on')
    set(axL, 'XLim', xl, 'YLim', tl, 'YDir', 'reverse');
    plot(axL, grey_traj, t, 'Color', grey, 'LineWidth', 0.7);
    plot(axL, blk, t, 'k', 'LineWidth', 1.4);
    plot(axL, [xl(1) theta], [0 0], 'k', 'LineWidth', lw_axis);          % t = 0
    plot(axL, [theta theta], [0 tl(2)], 'k', 'LineWidth', lw_axis);      % bound
    plot(axL, [xstar xstar], [0 tl(2)], '-.', 'Color', greens(3,:), 'LineWidth', 1.6);
    scatter(axL, x0, 0, sample_sz, 'k', 'filled');
    apply_generic(axL, 'no_y', true, 'font_size', 20, 'line_width', 2)
    xlabel(axL, 'Decision Variable')
    title(axL, 'Latent Trajectories', 'FontSize', 24, 'FontWeight', 'normal')

    % Right: the landscape
    axR = nexttile(tlo);  hold(axR,'on')
    grid(axR, 'on')
    xc  = linspace(xl(1), xl(2), 400);
    yl  = U(theta) + yl_rel;                   % shared scale, bound aligned
    pad = pad_U;
    set(axR, 'XLim', xl, 'YLim', yl);
    plot(axR, xc, U(xc), 'Color', [0.1 0.17 0.25], 'LineWidth', 2.5);
    plot(axR, [theta theta], U(theta) + [-300 300]*0.45*pad, 'k', 'LineWidth', lw_axis);   % bound tick
    text(axR, theta - 0.1, U(theta) + 0.55*pad, 'bound', 'FontSize', 20, ...
         'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
    scatter(axR, xstar, U(xstar), 80, greens(3,:), 'filled');
    apply_generic(axR, 'no_y', true, 'font_size', 20, 'line_width', 2)
    xlabel(axR, 'Decision Variable')
    % same grid in every figure: horizontal lines one unit of U apart, counted
    % from U(theta) (the y axis is hidden, its ticks only place the grid)
    % labels blanked: hidden labels still take layout space, and theirs differ
    % between figures (U(theta) differs), which would change the panel widths
    set(axR.YAxis, 'TickValues', U(theta) + (ceil(yl_rel(1)):1:floor(yl_rel(2))), ...
                   'TickLabels', {});
    title(axR, 'Landscape View', 'FontSize', 24, 'FontWeight', 'normal')

    % Arrows last: their heads use each tile's final pixel size
    drawnow

    % one scale for the whole panel (arrows stay comparable), capped so that
    % no tip runs more than arrow_over past the right edge (or past the left edge)
    f_s   = -dU(xs_s);
    edge  = xl(1) + 0.05;  edge = edge + (f_s > 0)*(xl(2) + arrow_over - edge);
    T_eff = min([T_arrow, (edge(f_s ~= 0) - xs_s(f_s ~= 0)) ./ f_s(f_s ~= 0)]);
    if T_eff < T_arrow, fprintf('s %g: left arrows scaled to %.2f s to fit\n', s_bar, T_eff); end

    % marbles: each one sits ON TOP of U with its centre straight above x (so
    % it reads at the right x). To just touch a curve of on-screen slope m,
    % the lift is r*sqrt(1 + m^2), not r. Slope and radius are taken on screen
    % (points), since x and y have different scales.
    u0 = axR.Units;  axR.Units = 'points';  pos = axR.Position;  axR.Units = u0;
    sx = pos(3)/diff(axR.XLim);   sy = pos(4)/diff(axR.YLim);   % points per data unit
    r  = sqrt(sample_sz)/2;                    % marker radius: edge overlaps the curve a touch
    marble = @(x) [x, U(x) + r*hypot(dU(x)*sy/sx, 1)/sy];        % lifted straight up

    for i = 1:numel(xs_s)
        xi = xs_s(i);  ti = ts_s(i);  fi = -dU(xi);            % push = -slope

        % DDM panel: the sample on the black path and its net push
        set(data_arrow(axL, [xi, xi + fi*T_eff], [ti, ti], arrow_col, arrow_lw), ...
            'Clipping', 'off');                                % net push, horizontal
        scatter(axL, xi, ti, sample_sz, sample_col(i,:), 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1, 'Clipping', 'off');

        % landscape: tangent to U at the sample (slope U'(xi) = -fi), fixed x
        % half-width, arrowhead on the downhill end = the direction the push moves x
        s  = sign(fi);  if s == 0, s = 1; end
        xa = xi + s*[-1 1]*tan_half;                           % uphill -> downhill
        data_arrow(axR, xa, U(xi) + dU(xi)*(xa - xi), arrow_col, arrow_lw);

        % ... and the marble, drawn last so it sits over the arrow
        pm = marble(xi);
        scatter(axR, pm(1), pm(2), sample_sz, sample_col(i,:), 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1, 'Clipping', 'off');
    end
    % the start x0 as a marble on the landscape, like the start dot on the left
    pm = marble(x0);
    scatter(axR, pm(1), pm(2), sample_sz, 'k', 'filled', 'Clipping', 'off');

    if do_export
        exporter(fh, paths, sprintf('ddm_landscape_fitted_s%g.pdf', s_bar))
        exporter(fh, paths, sprintf('ddm_landscape_fitted_s%g.svg', s_bar))

    end

    axR.XTick = [axR.XTick + xstar 0];
    axR.XTickLabel = {-4 -2 0 'x_0'};
    axL.XTick = [axL.XTick + xstar 0];
    axL.XTickLabel = {-4 -2 0 'x_0'};

    if do_export
        exporter(fh, paths, sprintf('ddm_landscape_fitted_s%g_reframed.pdf', s_bar))
        exporter(fh, paths, sprintf('ddm_landscape_fitted_s%g_reframed.svg', s_bar))

    end

end

%% ════════════════════════════════════════════════════════════════════════
function [traj, t_hit] = simulate(drift, theta, sigma, leak, dt, seeds, x0, x_min)
%SIMULATE  Euler paths of dx = (drift - leak x) dt + sigma dW, one per seed,
%   absorbed at theta and reflected at x_min (as in the fits' solver).
%   NaN after the crossing (crossing sample snapped onto theta); t_hit =
%   crossing time in s, NaN if the path never reaches theta.
    n = numel(drift);  m = numel(seeds);
    z = zeros(n, m);
    for k = 1:m, rng(seeds(k)); z(:,k) = randn(n, 1); end

    traj  = nan(n, m);
    x     = x0*ones(1, m);
    alive = true(1, m);
    t_hit = nan(1, m);
    traj(1,:) = x;
    for i = 2:n
        x = x + (drift(i-1) - leak*x)*dt + sigma*sqrt(dt)*z(i,:);
        x = max(x, 2*x_min - x);                     % reflect at x_min
        hit = alive & x >= theta;
        x(hit) = theta;
        t_hit(hit) = (i-1)*dt;
        traj(i, alive) = x(alive);
        alive = alive & ~hit;
        if ~any(alive), break, end
    end
end
