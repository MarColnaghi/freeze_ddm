%% ════════════════════════════════════════════════════════════════════════
%  VISUAL AID: the fitted leaky model driven by a REAL social-motion trace.
%  ------------------------------------------------------------------------
%  Time-varying version of ddm_landscape_fitted.m. The drift is
%       f(x, t) = bias + gain*s(t) - leak*x,
%  so at every instant it is the slope of a parabola
%       U(x, t) = leak/2 (x - x*(t))^2,     x*(t) = (bias + gain*s(t))/leak.
%  The bowl keeps its shape (curvature = leak) and only SLIDES with s(t).
%
%  Left : 20 noisy paths (grey) + one example (black), all driven by the same
%         trial's s(t) and absorbed at the bound; the thin green trace is the
%         moving bottom x*(t). Three samples on the black path, each with its
%         net push f(x, t) at that moment as a HORIZONTAL arrow of length
%         f*T_arrow (one scale, shrunk only if a tip would run too far).
%  Right: the bowl at each sample's moment, in the sample's colour, with the
%         marble sitting on it and the tangent (slope dU/dx at that time) as
%         arrow. Arrows come from the shared data_arrow; layout, grid, titles
%         and marbles match ddm_landscape.m.
%
%  Conventions as in the fits (bayes_fpe_fork): seconds, x0 = 0, sigma = 1,
%  absorbing bound, reflecting x_min = -5, s = social motion / 10 sampled at
%  60 Hz and held over the 1/240 s solver steps.
% ════════════════════════════════════════════════════════════════════════
clearvars; close all; clc;

do_export = true;

%  Where U = 0 (the constant in U never affects the dynamics, only the picture):
%   'start'  : U(x0) = 0. U = leak/2 x^2 - (b + g s(t)) x: a FIXED bowl (leak)
%              plus a linear TILT (bias + social motion); all bowls pivot
%              through the start marble.
%   'bottom' : each bowl's bottom at 0: same shape, only SLID sideways.
U_ref = 'start';
paths = path_generator('folder', 'sims/visual_aid/leak');

%% ── Fitted parameters (posterior mean) ──────────────────────────────────
fit.bias  = -0.954;   % sd 0.048  [-1.034, -0.876]
fit.bound =  0.226;   % sd 0.042  [ 0.164,  0.301]
fit.gain  =  0.972;   % sd 0.043  [ 0.902,  1.045]
fit.leak  =  0.590;   % sd 0.035  [ 0.533,  0.649]
sigma = 1.0;  x0 = 0;  x_min = -5;
theta = fit.bound;  leak = fit.leak;

%% ── Social motion of one trial ──────────────────────────────────────────
%  idx_trial = [] picks one automatically: a clear burst (smoothed peak) 1-5 s
%  into the freeze, standing out from the motion before it.
idx_trial = 2305%2226;
smooth_s  = 0.25;              % s, smoothing used only to FIND bursts/samples

bouts      = importdata(fullfile(paths.dataset, 'bouts.mat'));
bouts_proc = data_parser_new(bouts, 'type','immobility', 'period','loom', ...
                             'window','le', 'nloom', 2:20);
sm_signal  = extract_sm_from_bouts(bouts_proc, 'type','onsets', ...
                             'output_type','mat', 'window', [0 630], 'norm_factor', 10);
dt_data = 1/60;
S  = fillmissing(sm_signal, 'previous', 2);
S  = fillmissing(S, 'next', 2);                       % leading NaNs, if any
Ss = movmean(S, round(smooth_s/dt_data), 2);
td = (0:size(S,2)-1)*dt_data;

if isempty(idx_trial)
    win  = td >= 1 & td <= 5;
    [pk, kpk] = max(Ss(:, win), [], 2);
    kpk  = kpk + find(win, 1) - 1;
    base = arrayfun(@(r) mean(Ss(r, 1:max(1, kpk(r) - round(0.5/dt_data)))), (1:size(S,1))');
    good = all(isfinite(S), 2) & pk >= quantile(pk, 0.80) & pk <= quantile(pk, 0.97);
    score = pk - base;  score(~good) = -Inf;
    [~, idx_trial] = max(score);
end
s60 = S(idx_trial, :).';
fprintf('trial %d: mean s = %.3f, max s = %.3f\n', idx_trial, mean(s60), max(s60));

%% ── Simulation grid ─────────────────────────────────────────────────────
dt   = 1/240;                              % solver step of the fits
up   = round(dt_data/dt);
s_t  = repelem(s60, up);                   % zero-order hold on the 60 Hz signal
ss_t = repelem(Ss(idx_trial, :).', up);
n    = numel(s_t);
t    = (0:n-1)'*dt;
drive  = fit.bias + fit.gain*s_t;          % b + g s(t)
xstar_t = drive/leak;                      % moving bottom of the bowl
sd_ss  = sigma/sqrt(2*leak);
fprintf('x*(t) from %.2f to %.2f (bound %.3f)\n', min(xstar_t), max(xstar_t), theta);

%% ── Paths ───────────────────────────────────────────────────────────────
n_paths = 20;
t_skip  = 0.25;                            % s: no samples this close to the start
min_gap = 0.6;                             % s: middle sample this far from the others
[grey_traj, ~]         = simulate(drive, theta, sigma, leak, dt, 1:n_paths, x0, x_min);
[all_traj, t_hit_all]  = simulate(drive, theta, sigma, leak, dt, 1:1000,    x0, x_min);

% burst of this trial (smoothed peak in 1-5 s)
win_t = t >= 1 & t <= 5;
[~, kp] = max(ss_t .* win_t);  t_peak = t(kp);

% example path: survives past the burst and ends soon after it -- the burst
% lifts the bowl and the path goes over. Fallback: crossing closest to 3 s.
after = t_hit_all > t_peak & t_hit_all < t_peak + 1.5;
if any(after)
    score = abs(t_hit_all - (t_peak + 0.4));  score(~after) = NaN;
else
    score = abs(t_hit_all - 3);
end
[~, black_seed] = min(score);
blk = all_traj(:, black_seed);
t_end = t_hit_all(black_seed);
fprintf('burst peak at %.2f s; black path seed %d crosses at %.2f s\n', ...
        t_peak, black_seed, t_end);

%% ── Samples: low, middle and peak social motion along the black path ────
ok = find(t >= t_skip & t <= t_end - 0.1);
[~, a] = min(ss_t(ok));                    % bowl furthest from the bound
[~, b] = max(ss_t(ok));                    % bowl closest to the bound
mid    = mean(s60);                          % typical (mean) social motion of the trial
gap    = round(min_gap/dt);                  % keep the middle sample apart in time
cand   = ok(min(ok(a), ok(b)) + gap <= ok & ok <= max(ok(a), ok(b)) - gap);
if isempty(cand), cand = ok(min(ok(a), ok(b)) <= ok & ok <= max(ok(a), ok(b))); end
[~, m] = min(abs(s_t(cand) - mid));         % raw s: the bowl drawn is s_t at that frame
k_s  = [ok(a), cand(m), ok(b)];            % green = low, orange = typical, purple = peak
xs_s = blk(k_s).';  ts_s = t(k_s).';  sv_s = s_t(k_s).';

%% ── Look ────────────────────────────────────────────────────────────────
sample_col = cbrewer2('Set2', 4);
sample_sz  = 160;
arrow_col  = [0.80 0.25 0.40];
arrow_lw   = 2.5;                          % shaft width, both panels
T_arrow    = 1.8;                          % s: left arrows have length f(x)*T_arrow,
                                           % shrunk if a tip would go too far
arrow_over = 0.35;                         % DV: how far a left arrow may run past the
                                           % panel's right edge (into the tile gap)
tan_half   = 0.42;                         % x half-width of the tangents (wider x range
                                           % than ddm_landscape: same length on screen)
grey       = [0.92 0.92 0.92];
greens     = cbrewer2('Greens', 3);
lw_axis    = 1.8;

xl = [max(x_min, min(xstar_t(k_s)) - 3.2*sd_ss), theta + 0.4];
tl = [-0.4, t(end)];

%% ── Bowls at the sample times: integrate the drift, differentiate back ──
xg = linspace(x_min, theta + 2, 4001);
Ub = cell(1, 3);  dUb = cell(1, 3);  xst = zeros(1, 3);
U_top = -Inf;  U_lo = Inf;
for i = 1:3
    fi_x = drive(k_s(i)) - leak*xg;                 % f(x, t_i)
    Ug   = -cumtrapz(xg, fi_x);
    switch U_ref
        case 'start',  Ug = Ug - interp1(xg, Ug, x0);   % pivot at the start
        case 'bottom', Ug = Ug - min(Ug);               % bottoms at 0
    end
    dUg  = gradient(Ug, xg);
    assert(max(abs(dUg(2:end-1) + fi_x(2:end-1))) < 1e-6, 'U'' should equal -f')
    Ub{i}  = @(x) interp1(xg, Ug,  x);
    dUb{i} = @(x) interp1(xg, dUg, x);
    xst(i) = xstar_t(k_s(i));
    in_xl  = xg >= xl(1) & xg <= xl(2);
    U_top  = max(U_top, max(Ug(in_xl)));
    U_lo   = min(U_lo,  min(Ug(in_xl)));
end

%% ── Figure ──────────────────────────────────────────────────────────────
fh  = figure('Color','w','Position',[10 10 640 350]);
tlo = tiledlayout(fh, 1, 9, 'TileSpacing', 'compact', 'Padding', 'compact');

% Strip: the social-motion input s(t), on the same time axis as the paths
axS = nexttile(tlo, 1, [1 1]);  hold(axS,'on')
imagesc(axS, 1, t, s_t);
colormap(axS, cbrewer2('Reds', 256));
clim_s = [0, quantile(s_t, 0.95)];                    % a single spike won't flatten it
if clim_s(2) <= 0, clim_s(2) = 1; end
set(axS, 'CLim', clim_s, 'YDir', 'reverse', 'YLim', tl, 'XLim', [0.5 1.5], ...
    'XTick', [], 'YTick', 0:2:floor(tl(2)), 'FontSize', 20, 'LineWidth', 2, ...
    'TickDir', 'out', 'Box', 'off', 'XColor', 'none');
apply_generic(axS)
ylabel(axS, 'Time (s)')

% Left: paths
axL = nexttile(tlo, 2, [1 4]);  hold(axL,'on')
set(axL, 'XLim', xl, 'YLim', tl, 'YDir', 'reverse');
plot(axL, grey_traj, t, 'Color', grey, 'LineWidth', 0.7);
xs_plot = min(xstar_t, theta);     % bottom past the rim -> drawn on the bound
plot(axL, xs_plot, t, '-', 'Color', [greens(3,:) 0.6], 'LineWidth', 1, 'Clipping', 'off');
plot(axL, blk, t, 'k', 'LineWidth', 1.4);
plot(axL, [xl(1) theta], [0 0], 'k', 'LineWidth', lw_axis);           % t = 0
plot(axL, [theta theta], [0 tl(2)], 'k', 'LineWidth', lw_axis);       % bound
scatter(axL, x0, 0, sample_sz, 'k', 'filled');
apply_generic(axL, 'no_y', true, 'font_size', 20, 'line_width', 2)
xlabel(axL, 'Decision Variable')
title(axL, 'Latent Trajectories', 'FontSize', 24, 'FontWeight', 'normal')

% Right: one bowl per sample time
axR = nexttile(tlo, 6, [1 4]);  hold(axR,'on')
grid(axR, 'on')
xc  = linspace(xl(1), xl(2), 400);
pad = 0.15*(U_top - U_lo);
yl  = [U_lo - 1.4*pad, U_top + pad];
set(axR, 'XLim', xl, 'YLim', yl);
for i = 1:3
    plot(axR, xc, Ub{i}(xc), 'Color', sample_col(i,:), 'LineWidth', 2.5);
end
% sampling time over each bowl, at its left end; labels of bowls that nearly
% coincide are pushed apart vertically so they do not overlap
xt  = xl(1) + 0.15;
y_t = cellfun(@(Uf) Uf(xt), Ub);
[y_sorted, ord] = sort(y_t);
gap_lab = 0.09*diff(yl);
for j = 2:3
    y_sorted(j) = max(y_sorted(j), y_sorted(j-1) + gap_lab);
end
y_t(ord) = y_sorted;
for i = 1:3
    text(axR, xt, y_t(i), sprintf('%.2f s', ts_s(i)), 'Color', sample_col(i,:)*0.8, ...
         'FontSize', 16, 'FontWeight', 'normal', ...
         'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
end
plot(axR, [theta theta], yl, 'k', 'LineWidth', lw_axis);              % bound
text(axR, theta - 0.1, yl(2), 'bound', 'FontSize', 20, ...
     'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
apply_generic(axR, 'no_y', true, 'font_size', 20, 'line_width', 2)
xlabel(axR, 'Decision Variable')
% grid: horizontal lines grid_dU apart, counted from U = 0 (the reference set
% by U_ref); the y axis is hidden, its ticks only place the grid, and their
% labels are blanked because hidden labels still take space. The bowls of a
% trial span a taller U range than ddm_landscape's panels, so the lines are
% spaced wider to keep a similar density.
grid_dU = 2;
set(axR.YAxis, 'TickValues', grid_dU*(ceil(yl(1)/grid_dU):floor(yl(2)/grid_dU)), ...
               'TickLabels', {});
title(axR, 'Landscape View', 'FontSize', 24, 'FontWeight', 'normal')

% Sampling times: a line across the s(t) strip and the paths
for i = 1:3
    yline(axS, ts_s(i), '--', 'Color', sample_col(i,:)*0.8, 'LineWidth', 1.8);
    plot(axL, [xl(1) theta], ts_s(i)*[1 1], '--', 'Color', sample_col(i,:)*0.8, 'LineWidth', 1.8);
end

% Arrows last: their heads use each tile's final pixel size
drawnow

% one scale for the whole panel (arrows stay comparable), capped so that no
% tip runs more than arrow_over past the right edge (or past the left edge)
f_s   = arrayfun(@(i) -dUb{i}(xs_s(i)), 1:3);
edge  = xl(1) + 0.05;  edge = edge + (f_s > 0)*(xl(2) + arrow_over - edge);
T_eff = min([T_arrow, (edge(f_s ~= 0) - xs_s(f_s ~= 0)) ./ f_s(f_s ~= 0)]);
if T_eff < T_arrow, fprintf('left arrows scaled to %.2f s to fit\n', T_eff); end

% marbles: each one sits ON TOP of its own bowl with its centre straight above
% x (so it reads at the right x). To just touch a curve of on-screen slope m,
% the lift is r*sqrt(1 + m^2), not r. Slope and radius are taken on screen
% (points), since x and y have different scales.
u0 = axR.Units;  axR.Units = 'points';  pos = axR.Position;  axR.Units = u0;
sx = pos(3)/diff(axR.XLim);   sy = pos(4)/diff(axR.YLim);   % points per data unit
r  = sqrt(sample_sz)/2;                    % marker radius: edge overlaps the curve a touch

for i = 1:3
    xi = xs_s(i);  ti = ts_s(i);  fi = -dUb{i}(xi);       % push = -slope at t_i

    % DDM panel: the sample on the black path and its net push
    set(data_arrow(axL, [xi, xi + fi*T_eff], [ti, ti], arrow_col, arrow_lw), ...
        'Clipping', 'off');                               % net push, horizontal
    scatter(axL, xi, ti, sample_sz, sample_col(i,:), 'filled', ...
            'MarkerEdgeColor', 'k', 'LineWidth', 1, 'Clipping', 'off');

    % landscape: tangent to the bowl at the sample, arrowhead downhill
    sg = sign(fi);  if sg == 0, sg = 1; end
    xa = xi + sg*[-1 1]*tan_half;                         % uphill -> downhill
    data_arrow(axR, xa, Ub{i}(xi) + dUb{i}(xi)*(xa - xi), arrow_col, arrow_lw);
    if xst(i) >= xl(1) && xst(i) <= xl(2)
        scatter(axR, xst(i), Ub{i}(xst(i)), 60, sample_col(i,:)*0.7, 'filled');   % bowl bottom
    end

    % ... and the marble, drawn last so it sits over the arrow
    m  = dUb{i}(xi) * sy/sx;                              % slope as it appears on screen
    scatter(axR, xi, Ub{i}(xi) + r*hypot(m, 1)/sy, sample_sz, sample_col(i,:), ...   % lifted straight up
            'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1, 'Clipping', 'off');
    fprintf('sample %d: t = %.2f s, s = %.2f, x* = %.2f, x = %.2f, push = %+.2f\n', ...
            i, ti, sv_s(i), xst(i), xi, fi);
end

% the start marble stays CENTRED: with U_ref = 'start' it marks the point
% where all three bowls cross, and they cross it at different slopes
if strcmp(U_ref, 'start')        % every bowl passes through the start marble
    scatter(axR, x0, 0, sample_sz, 'k', 'filled');
end

if do_export
    exporter(fh, paths, sprintf('ddm_landscape_fitted_tv_trial%d_%s.pdf', idx_trial, U_ref))
end

%% ════════════════════════════════════════════════════════════════════════
function [traj, t_hit] = simulate(drift, theta, sigma, leak, dt, seeds, x0, x_min)
%SIMULATE  Euler paths of dx = (drift(t) - leak x) dt + sigma dW, one per
%   seed, absorbed at theta and reflected at x_min (as in the fits' solver).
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
