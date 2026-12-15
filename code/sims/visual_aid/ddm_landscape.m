%% ════════════════════════════════════════════════════════════════════════
%  VISUAL AID: the drift of the accumulator is the slope of a landscape U(x).
%  ------------------------------------------------------------------------
%  One figure per leak. Left: x on the horizontal axis, time running DOWN.
%  20 noisy paths (light grey), one example noisy path (black), the noiseless
%  path (sigma = 0, dark grey), all absorbed at the bound (vertical line);
%  green dots = first crossings; green dash-dot = resting point x* (leak > 0).
%  Three samples (coloured dots) sit ON the black path; the arrow at each is
%  the net deterministic push f(x) = u - leak*x, drawn HORIZONTALLY (along x,
%  at the sample's time) with length f*T_arrow: right of x* it points back.
%  If a tip would leave the panel, that figure's scale shrinks to fit.
%
%  Right: the landscape U(x), obtained NUMERICALLY by integrating the drift,
%       U(x) = -int f(x) dx            (cumtrapz on a fine grid)
%  and its slope U'(x) by numerical differentiation (gradient) -- checked to
%  equal -f(x). For f = u - leak*x this gives the parabola leak/2 (x - x*)^2
%  (leak > 0) or the ramp -u x (leak = 0), but nothing below assumes that:
%  swap f for any 1-D drift and the landscape follows. The same three samples
%  sit on U at the same x; each arrow runs ALONG the curve, downhill, over an
%  x-extent proportional to the slope |U'(x)|.
%
%  Arrows on both panels come from the shared data_arrow (helper_functions/
%  graphical_helpers): plot + patch in data units with a pixel-corrected head,
%  the same generator prova_leak.m uses.
% ════════════════════════════════════════════════════════════════════════
clearvars; close all; clc;

do_export = true;
if do_export, paths = path_generator('folder', 'sims/visual_aid/leak'); end

%% ── Model ───────────────────────────────────────────────────────────────
dt    = 1/60;                  % s / frame
n     = 631;                   % frames (10.5 s window)
sigma = 1.0;                   % diffusion SD
theta = 2.2;                   % bound
u     = 1.2;                   % constant push (b + g s)
x0    = 0;                     % start
leaks = [0 0.5 1];                 % one figure each

n_paths    = 20;               % grey noisy paths (seeds 1:n_paths)
black_seed = 1012;              % seed of the black example path

%% ── Samples on the black path ───────────────────────────────────────────
%  Placed where the black path sits at these quantiles of its own x values
%  (before it crosses): left of x*, around x*, close to the bound.
sample_q   = [0.10 0.50 0.92];
sample_col = cbrewer2('Set2', 4);        % purple
sample_sz  = 160;
arrow_col  = [0.80 0.25 0.40];
arrow_lw   = 2.5;                      % shaft width, both panels
T_arrow    = 1.8;                        % s: left arrows have length f(x)*T_arrow,
                                       % shrunk per figure if a tip would go too far
arrow_over = 0.35;                     % DV: how far a left arrow may run past the
                                       % panel's right edge (into the tile gap)
tan_half   = 0.3;                      % x half-width of the tangent arrows on U

%% ── Look ────────────────────────────────────────────────────────────────
greens   = cbrewer2('Greens', 3);
grey     = [0.95 0.95 0.95];
nonoise  = [0.45 0.45 0.45];
xl       = [-3.4, theta + 0.2];        % shared x range of both panels
tl       = [-0.4, (n-1)*dt];           % time range (reversed axis)
lw_axis  = 1.8;
zoom_in  = [-1 theta + 0.5];           % x window shown on the landscape panel

drift = @(x, leak) u - leak*x;         % f(x) for a given leak: swap for any 1-D drift

%% ── Shared y-scale of the landscape panels ──────────────────────────────
%  Every figure gets the SAME y height, so a given slope (= push) looks equally
%  steep in all of them, and every curve is placed with U(theta) at the same
%  height (U's additive constant is arbitrary). The range is what is visible
%  in zoom_in, over all leaks.
xv  = linspace(zoom_in(1), zoom_in(2), 400);
rel = zeros(numel(leaks), 2);
for c = 1:numel(leaks)
    Uv = -cumtrapz(xv, drift(xv, leaks(c)));
    Uv = Uv - interp1(xv, Uv, theta);                  % relative to the bound
    rel(c,:) = [min(Uv) max(Uv)];
end
pad_U  = 0.15*(max(rel(:,2)) - min(rel(:,1)));
yl_rel = [min(rel(:,1)) - 1.4*pad_U, max(rel(:,2)) + pad_U];

for c = 1:numel(leaks)
    leak = leaks(c);
    f    = @(x) drift(x, leak);                        % drift as a function of x
    gcol = greens(1 + 2*(leak > 0), :);

    %% Landscape: integrate the drift, differentiate it back
    xg = linspace(xl(1) - 1, xl(2) + 1, 4001);
    Ug = -cumtrapz(xg, f(xg));                         % U(x) = -int f dx
    if leak > 0, Ug = Ug - min(Ug); end                % constant is arbitrary
    dUg = gradient(Ug, xg);                            % U'(x)
    err = dUg(2:end-1) + f(xg(2:end-1));               % ends are one-sided
    assert(max(abs(err)) < 1e-6, 'U''(x) should equal -f(x)')
    fprintf('leak %g: max |U''(x) + f(x)| = %.1e\n', leak, max(abs(err)));
    U  = @(x) interp1(xg, Ug,  x);
    dU = @(x) interp1(xg, dUg, x);
    % resting point = zero of the drift itself, not bracketed by the plot range:
    % for small leaks x* = u/leak lies beyond the bound (leak 0.4 -> x* = 3)
    if leak > 0, xstar = fzero(f, theta); else, xstar = NaN; end

    %% Paths
    t = (0:n-1)'*dt;
    [grey_traj, t_hit] = simulate(u*ones(n,1), theta, sigma, leak, dt, 1:n_paths,  x0);
    [blk,  t_hit_b]    = simulate(u*ones(n,1), theta, sigma, leak, dt, black_seed, x0);
    [det,  t_hit_d]    = simulate(u*ones(n,1), theta, 0,     leak, dt, 1,          x0);

    % samples on the black path
    ok   = find(~isnan(blk));  ok = ok(ok > 1 & ok < max(ok));   % skip start/crossing
    targ = quantile(blk(ok), sample_q);
    k_s  = zeros(1, numel(targ));
    for i = 1:numel(targ)
        [~, j] = min(abs(blk(ok) - targ(i)));  k_s(i) = ok(j);
    end
    xs_s = blk(k_s).';  ts_s = t(k_s).';

    fh = figure('Color','w','Position',[10 10 550 350]);
    tlo = tiledlayout(fh, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    %% Left: paths, x horizontal, time down
    axL = nexttile(tlo);  hold(axL,'on')
    set(axL, 'XLim', xl, 'YLim', tl, 'YDir', 'reverse');
    plot(axL, grey_traj, t, 'Color', grey, 'LineWidth', 0.7);
   % plot(axL, det, t, 'Color', nonoise, 'LineWidth', 2.2);
    plot(axL, blk, t, 'k', 'LineWidth', 1.4);

    plot(axL, [xl(1) theta], [0 0], 'k', 'LineWidth', lw_axis);          % t = 0
    plot(axL, [theta theta], [0 tl(2)], 'k', 'LineWidth', lw_axis);      % bound
    zh = plot(axL, zoom_in, [t(end) t(end)], 'Color', sample_col(4,:), 'LineWidth', 8, 'Clipping', 'off');          % t = 0
    uistack(zh,'top')  
    if leak > 0
        plot(axL, [xstar xstar], [0 tl(2)], '-.', 'Color', greens(3,:), 'LineWidth', 2.6);
    end
    th  = [t_hit t_hit_b t_hit_d];  th = th(~isnan(th));
 %   scatter(axL, theta*ones(size(th)), th, 45, gcol, 'filled', 'MarkerEdgeColor', 'k');
    scatter(axL, x0, 0, sample_sz, 'k', 'filled');
    apply_generic(axL, 'no_y', true, 'font_size', 20, 'line_width', 2)
    xlabel('Decision Variable')
    title(axL, 'Latent Trajectories', 'FontSize', 24, 'FontWeight', 'normal')

    %% Right: the landscape
    axR = nexttile(tlo);  hold(axR,'on')
    grid on
    if leak > 0      % bowl from the panel's left edge (shared y-scale, so no
                     % squashing) to the bound
        w  = max(abs(xs_s - xstar)) + 0.7;
        xc = linspace(zoom_in(1), min(xl(2) - 0.2, xstar + w), 400);
    else
        xc = linspace(xl(1) + 0.2, xl(2) - 0.2, 400);
    end
    yl  = U(theta) + yl_rel;                           % shared scale, bound aligned
    pad = pad_U;
    set(axR, 'XLim', xl, 'YLim', yl, 'Visible', 'on');
    plot(axR, xc, U(xc), 'Color', [0.1 0.17 0.25], 'LineWidth', 2.5);

    plot(axR, [theta theta], U(theta) + [-20 300]*0.45*pad, 'k', 'LineWidth', lw_axis);   % bound tick
    text(axR, theta - 0.1, yl(2) - (yl(2) - yl(1)) * 0.1 , 'bound', 'FontSize', 20, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
    if leak > 0
        scatter(axR, xstar, U(xstar), 200, greens(3,:), 'filled');
    end

    zh = plot(axR, zoom_in, [yl(1) yl(1)], 'Color', sample_col(4,:), 'LineWidth', 8, 'Clipping', 'off');          % t = 0
    uistack(zh,'top')  

    apply_generic(axR, 'xlim', zoom_in, 'no_y', true, 'font_size', 20, 'line_width', 2)
    xlabel('Decision Variable')
    % same grid in every figure: horizontal lines one unit of U apart, counted
    % from U(theta) (the y axis is hidden, its ticks only place the grid)
    % labels blanked: hidden labels still take layout space, and theirs differ
    % between leaks (U(theta) differs), which would change the panel widths
    set(axR.YAxis, 'TickValues', U(theta) + (ceil(yl_rel(1)):1:floor(yl_rel(2))), ...
                   'TickLabels', {});
    title(axR, 'Landscape View', 'FontSize', 24, 'FontWeight', 'normal')

%     %% Arrows last: their heads are built from each tile's final pixel size,
%     %  so let the layout settle first.
     drawnow
   %c  data_arrow(axR, [xl(1) + 0.2, xl(2) - 0.2], [yl(1) yl(1)], 'k', 1.5);   % x axis

    %% Samples and their pushes, on both panels
    % one scale for the whole panel (arrows stay comparable), capped so that
    % no tip runs more than arrow_over past the right edge (or past the left
    % edge) -- with leak = 0 the push never fades, even next to the bound
    f_s   = -dU(xs_s);
    edge  = xl(1) + 0.05;  edge = edge + (f_s > 0)*(xl(2) + arrow_over - edge);
    T_eff = min([T_arrow, (edge(f_s ~= 0) - xs_s(f_s ~= 0)) ./ f_s(f_s ~= 0)]);
    if T_eff < T_arrow, fprintf('leak %g: left arrows scaled to %.2f s to fit\n', leak, T_eff); end

    % marbles: each sample sits ON TOP of U with its centre straight above x
    % (so it reads at the right x). To just touch a curve of on-screen slope m,
    % the lift is r*sqrt(1 + m^2), not r. Slope and radius are taken on screen
    % (points), since x and y have different scales.
    u0 = axR.Units;  axR.Units = 'points';  pos = axR.Position;  axR.Units = u0;
    sx = pos(3)/diff(axR.XLim);   sy = pos(4)/diff(axR.YLim);   % points per data unit
    r  = sqrt(sample_sz)/2;                    % marker radius: edge overlaps the curve a touch

    for i = 1:numel(xs_s)
        xi = xs_s(i);  ti = ts_s(i);  fi = -dU(xi);    % push = -slope

        % DDM panel: the sample on the black path and its net push
        set(data_arrow(axL, [xi, xi + fi*T_eff], [ti, ti], arrow_col, arrow_lw), ...
            'Clipping', 'off');                                                 % net push, horizontal
        scatter(axL, xi, ti, sample_sz, sample_col(i,:), 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1, 'Clipping', 'off');

        % landscape: tangent to U at the sample (slope U'(xi) = -fi), fixed x
        % half-width, arrowhead on the downhill end = the direction the push moves x
        s  = sign(fi);  if s == 0, s = 1; end
        xa = xi + s*[-1 1]*tan_half;                   % ordered uphill -> downhill
        data_arrow(axR, xa, U(xi) + dU(xi)*(xa - xi), arrow_col, arrow_lw);

        % ... and the marble, drawn last so it sits over the arrow
        m  = dU(xi) * sy/sx;                            % slope as it appears on screen
        ym = U(xi) + r*hypot(m, 1)/sy;                  % lifted straight up
        scatter(axR, xi, ym, sample_sz, sample_col(i,:), 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1, 'Clipping', 'off');
    end

    if do_export
        exporter(fh, paths, sprintf('ddm_landscape_leak%g.pdf', leak))
        exporter(fh, paths, sprintf('ddm_landscape_leak%g.svg', leak))

    end
end

%% ════════════════════════════════════════════════════════════════════════
function [traj, t_hit] = simulate(drift, theta, sigma, leak, dt, seeds, x0)
%SIMULATE  Euler paths of dx = (drift - leak x) dt + sigma dW, one per seed,
%   absorbed at theta. Same step and noise stream as accumulate() in
%   prova_leak.m. NaN after the crossing (crossing sample snapped onto theta);
%   t_hit = crossing time in s, NaN if the path never reaches theta.
    n = numel(drift);  m = numel(seeds);
    z = zeros(n, m);
    for k = 1:m, rng(seeds(k)); z(:,k) = randn(n, 1); end

    decay = 1 - leak*dt;
    inc   = drift(:)*dt + sigma*sqrt(dt)*z;
    if decay == 1
        traj = cumsum(inc, 1);
    else
        traj = filter(1, [1 -decay], inc, [], 1);
    end
    traj = traj + x0*decay.^((1:n)');

    [crossed, k_hit] = max(traj >= theta, [], 1);
    crossed = logical(crossed);
    t_hit   = nan(1, m);
    t_hit(crossed) = (k_hit(crossed) - 1)*dt;

    last = inf(1, m);  last(crossed) = k_hit(crossed);
    traj((1:n)' > last) = NaN;
    traj(sub2ind(size(traj), k_hit(crossed), find(crossed))) = theta;
end
