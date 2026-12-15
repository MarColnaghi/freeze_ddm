%% ════════════════════════════════════════════════════════════════════════
%  VISUAL AID: gap-form landscape, steady state FIXED at the origin.
%  ------------------------------------------------------------------------
%  Clean version of ddm_landscape_gap_form.m: shapes only, no text.
%  Bias 0, intrinsic landscape U(x) = leak/2 x^2 with its bottom (the steady
%  state) at (0, 0) in every curve. Bound at x = D (vertical line from the
%  bowl up), start marble at x0 = D - G. One panel per parameter, the other
%  two at the fitted values (D = B - bias/leak = 1.84, G = B = 0.226).
%  Gain panel: same bowl, bound and start; the gain only scales the external
%  push g*s on the marble, drawn as arrows of x-length k_push*g*s (stacked).
%  Each landscape stops at its bound. Marbles, curve width and grid follow
%  ddm_landscape.m: marbles sit ON the curve with their centre straight above
%  x, grid lines one unit of U apart from U = 0 (the anchor), hidden labels blank.
% ════════════════════════════════════════════════════════════════════════
clearvars; close all; clc;

do_export = true;
if do_export, paths = path_generator('folder', 'sims/visual_aid/leak'); end

%% ── Reference values (from the fitted bias model) ───────────────────────
fit.bias = -0.954;  fit.bound = 0.25;  fit.leak = 0.590;  fit.gain = 0.972;
leak0 = fit.leak;
D0    = fit.bound - fit.bias/fit.leak;      % 1.84
G0    = fit.bound;                          % 0.226

%% ── Values each panel sweeps ────────────────────────────────────────────
leak_v = [0.3 leak0 1.0];
D_v    = [1.2 D0 2.4];
G_v    = [G0 0.5*D0 D0];                    % near the rim, halfway, at the bottom
g_v    = [0.5 fit.gain 1.5];
s_ext  = 1;                                 % input level for the push arrows
k_push = 0.6;                               % arrow x-length = k_push * g * s

param_list = {'Leak', 'Bound', 'Initial Distance', 'Gain'};

%% ── Look ────────────────────────────────────────────────────────────────
cols   = cbrewer2('Set2', 3);              % small, fitted/middle, large value
ss_col = cbrewer2('Greens', 3);  ss_col = ss_col(3,:);
xl     = [-2.6, 3.0];
xc     = @(Db) linspace(xl(1), Db, 400);       % a landscape stops at its bound Db
%  Where U = 0 (the constant never changes the dynamics, only the picture).
%  One figure per anchor:
%   'bottom' : steady state fixed at (0, 0)      U = leak/2 x^2
%   'bound'  : every rim at (D, 0)                U = leak/2 (x^2 - D^2)
%              -> the depth of each bowl below the rim is its barrier
anchors = {'bottom', 'bound'};
ylims   = struct('bottom', [-0.3, 3.1], 'bound', [-2.0, 1.4]);  % same height range
mk     = 160;                               % marble size (as sample_sz elsewhere)
lw     = 2.5;                               % landscape curves

for c = 1:numel(anchors)
anchor = anchors{c};
switch anchor
    case 'bottom', U = @(x, lk, D) lk/2*x.^2;
    case 'bound',  U = @(x, lk, D) lk/2*(x.^2 - D^2);
end
yl = ylims.(anchor);

% marbles are drawn after the layout settles (their lift needs the final
% points-per-unit); here they are only collected
marbles = struct('p', {}, 'x', {}, 'lk', {}, 'D', {}, 'col', {});

fh  = figure('Color','w','Position',[10 10 1300 350]);
tlo = tiledlayout(fh, 1, 4, 'TileSpacing', 'loose', 'Padding', 'compact');
ax  = gobjects(1, 4);
for p = 1:4
    ax(p) = nexttile(tlo);  hold(ax(p), 'on');
        grid off
        if c==3
            title(param_list{p}, 'FontWeight','normal', 'FontSize', 24, 'BackgroundColor', 'b', '')
        end
    set(ax(p), 'XLim', xl, 'YLim', yl);
end

% (A) leak: curvature
a = ax(1);
for i = 1:3
    plot(a, xc(D0), U(xc(D0), leak_v(i), D0), 'Color', cols(i,:), 'LineWidth', lw);
    plot(a, [D0 D0], [U(D0, leak_v(i), D0) yl(2)], 'Color', cols(i,:), 'LineWidth', 1.8);
end
for i = 1:3
    marbles(end+1) = struct('p', 1, 'x', D0 - G0, 'lk', leak_v(i), 'D', D0, 'col', cols(i,:)); %#ok<SAGROW>
end

% (B) D: where the bound cuts the bowl
a = ax(2);
if strcmp(anchor, 'bottom')                 % one bowl, cut at three places:
    plot(a, xc(max(D_v)), U(xc(max(D_v)), leak0, D0), 'k', 'LineWidth', lw);   % up to the last
else                                        % one bowl per rim: hung from it
    for i = 1:3
        plot(a, xc(D_v(i)), U(xc(D_v(i)), leak0, D_v(i)), 'Color', cols(i,:), 'LineWidth', lw);
    end
end
for i = 1:3
    D = D_v(i);
    plot(a, [D D], [U(D, leak0, D) yl(2)], 'Color', cols(i,:), 'LineWidth', 1.8);
    marbles(end+1) = struct('p', 2, 'x', D - G0, 'lk', leak0, 'D', D, 'col', cols(i,:)); %#ok<SAGROW>
end

% (C) G: where the marble starts
a = ax(3);
plot(a, xc(D0), U(xc(D0), leak0, D0), 'k', 'LineWidth', lw);
plot(a, [D0 D0], [U(D0, leak0, D0) yl(2)], 'k', 'LineWidth', 1.8);
for i = 1:3
    x0 = D0 - G_v(i);
    marbles(end+1) = struct('p', 3, 'x', x0, 'lk', leak0, 'D', D0, 'col', cols(i,:)); %#ok<SAGROW>
end

% (D) gain: external push on the marble, the bowl does not change
a = ax(4);
x0 = D0 - G0;
plot(a, xc(D0), U(xc(D0), leak0, D0), 'k', 'LineWidth', lw);
plot(a, [D0 D0], [U(D0, leak0, D0) yl(2)], 'k', 'LineWidth', 1.8);

for p = 1:4
    apply_generic(ax(p), 'no_y', true, 'font_size', 22, 'line_width', 2, 'tick_length', 0.025)
    % grid: lines one unit of U apart from U = 0 (the anchor); the y axis is
    % hidden, its ticks only place the grid, and their labels are blanked
    % because hidden labels still take layout space (and differ by anchor)
    set(ax(p).YAxis, 'TickValues', ceil(yl(1)):1:floor(yl(2)), 'TickLabels', {});
end
    xlabel(ax(p), 'Decision Variable')

% horizontal line at the height of every rim (where each bound meets its
% bowl); anchored at the bound they all coincide at U = 0
rim_y = {U(D0, leak_v, D0), arrayfun(@(D) U(D, leak0, D), D_v), U(D0, leak0, D0), U(D0, leak0, D0)};
for p = 1:4
    for yr = unique(round(rim_y{p}, 10))
        h = yline(ax(p), yr, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
        uistack(h, 'bottom');
    end
end

% steady states: the bottom of every bowl drawn (one per curve in A, and in
% B when anchored at the bound)
ss_y = {U(0, leak_v, D0), U(0, leak0, D0), U(0, leak0, D0), U(0, leak0, D0)};
if strcmp(anchor, 'bound'), ss_y{2} = arrayfun(@(D) U(0, leak0, D), D_v); end
for p = 1:4
    h = scatter(ax(p), zeros(size(ss_y{p})), ss_y{p}, 250, ss_col, 'filled');
    uistack(h, 'bottom');
end

% marbles and push arrows last: both need the final layout (arrowheads are
% built in pixels, the marbles' lift in points)
drawnow

% marbles sit ON the curve with their centre straight above x: to just touch a
% curve of on-screen slope m, the lift is r*sqrt(1 + m^2), not r. U'(x) =
% lk*x for both anchors (the anchor only shifts U by a constant).
r = sqrt(mk)/2;                                       % marker radius, points
for k = 1:numel(marbles)
    q = marbles(k);  a = ax(q.p);
    [sx, sy] = pts_per_unit(a);
    m = q.lk*q.x * sy/sx;                             % slope as it appears on screen
    scatter(a, q.x, U(q.x, q.lk, q.D) + r*hypot(m, 1)/sy, mk, q.col, 'filled', ...
            'MarkerEdgeColor', 'k', 'Clipping', 'off');
end

%  The arrows push the ball from behind: horizontal, heads touching its left
%  edge, the three gains at slightly different heights across the ball.
a   = ax(4);
mk_push = mk;                                     % bigger ball: room for 3 arrows
r_b     = sqrt(mk_push)/2;                            % ball radius, points
[sx, sy] = pts_per_unit(a);
m      = leak0*x0 * sy/sx;
y_ball = U(x0, leak0, D0) + r_b*hypot(m, 1)/sy;       % lifted like the marbles
dy_pt  = [0.45 0 -0.45]*r_b;                          % offsets inside the ball
for i = 3:-1:1
    yo  = y_ball + dy_pt(i)/sy;
    x_e = x0 - sqrt(r_b^2 - dy_pt(i)^2)/sx;           % ball edge at that height
    data_arrow(a, [x_e - k_push*g_v(i)*s_ext, x_e], [yo yo], cols(i,:), 2.5, [9 7]);
end
scatter(a, x0, y_ball, mk_push, [0.6 0.6 0.6], 'filled', 'MarkerEdgeColor', 'k', ...
        'Clipping', 'off');

if do_export
    if strcmp(anchor, 'bottom')
        exporter(fh, paths, 'ddm_landscape_gap_form_clean.pdf')
        exporter(fh, paths, 'ddm_landscape_gap_form_clean.svg')

    else
        exporter(fh, paths, sprintf('ddm_landscape_gap_form_clean_%s.pdf', anchor))
                exporter(fh, paths, sprintf('ddm_landscape_gap_form_clean_%s.svg', anchor))

    end
end
end

%% ════════════════════════════════════════════════════════════════════════
function [sx, sy] = pts_per_unit(ax)
%PTS_PER_UNIT  Points per data unit along x and y, from the axes' final size.
    u0 = ax.Units;  ax.Units = 'points';  pos = ax.Position;  ax.Units = u0;
    sx = pos(3)/diff(ax.XLim);  sy = pos(4)/diff(ax.YLim);
end
