%% ════════════════════════════════════════════════════════════════════════
%  VISUAL AID: the landscape in the "gap" parametrisation.
%  ------------------------------------------------------------------------
%  Bias 0, so the intrinsic landscape is a fixed bowl with its bottom at x = 0:
%       U(x) = leak/2 x^2
%  and social motion is NOT part of the landscape, it is an external push:
%       dx = (-U'(x) + g s(t)) dt + sigma dW.
%  Parameters
%       leak : curvature of the bowl, U'' = leak (the only thing shaping U)
%       D    : distance resting point -> bound  (bound at x = D, a cliff)
%       G    : distance start -> bound           (marble at x0 = D - G)
%       g    : gain, strength of the external push g*s on the marble
%  Each panel varies ONE of them around the fitted values, the others fixed.
%
%  The fitted bias model maps onto this one exactly (shift x by -bias/leak):
%       D = B - bias/leak,  G = B - x0 = B,  leak and g unchanged.
%  With bias -0.954, B 0.226, leak 0.590: D = 1.84, G = 0.226.
%
%  Quantities written on the panels (kT = sigma^2/2):
%       rim above bottom      dU_rim  = leak D^2 / 2          -> leak D^2/sigma^2 kT
%       climb from the start  dU_G    = leak/2 G (2D - G)
%       with constant input s the marble settles at g s/leak, and the climb
%       left to the rim is    dU_eff  = leak/2 (D - g s/leak)^2
% ════════════════════════════════════════════════════════════════════════
clearvars; close all; clc;

do_export = false;
if do_export, paths = path_generator('folder', 'sims/visual_aid/leak'); end

%% ── Reference values (from the fitted bias model) ───────────────────────
fit.bias = -0.954;  fit.bound = 0.226;  fit.gain = 0.972;  fit.leak = 0.590;
sigma = 1;  kT = sigma^2/2;
leak0 = fit.leak;
D0    = fit.bound - fit.bias/fit.leak;      % 1.84
G0    = fit.bound;                          % 0.226 (start pinned at 0 in the fit)
g0    = fit.gain;
s_ext = 1;                                  % input level used in the gain panel
fprintf('D = %.3f, G = %.3f, leak = %.3f, g = %.3f -> rim %.2f kT\n', ...
        D0, G0, leak0, g0, leak0*D0^2/sigma^2);

%% ── Values each panel sweeps ────────────────────────────────────────────
leak_v = [0.3 leak0 1.0];
D_v    = [1.2 D0 2.4];
G_v    = [G0 0.5*D0 D0];                    % near the rim, halfway, at the bottom
g_v    = [0.5 g0 1.5];

%% ── Look ────────────────────────────────────────────────────────────────
%  U is referenced to the BOUND: U(D) = 0 in every curve, so all rims sit at
%  the same height and the depth of each bowl below the rim is the barrier
%  (leak D^2/2). The constant never changes the dynamics, only the picture.
cmap   = cbrewer2('Purples', 5);  cols = cmap(3:5, :);   % light -> dark = small -> large
xl     = [-2.6, 3.0];
xc     = linspace(xl(1), xl(2), 400);
U      = @(x, lk, D) lk/2*(x.^2 - D^2);    % bowl of curvature lk, rim (x = D) at 0
yl     = [-2.15, 1.6];
mk     = 130;                               % marble size
lw     = 2.2;
fs     = 16;
k_push = 0.6;                               % x length of a push arrow = k * g*s
rim_col = [0.55 0.55 0.55];

fh  = figure('Color','w','Position',[10 10 900 700]);
tlo = tiledlayout(fh, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax  = gobjects(1, 4);
for p = 1:4
    ax(p) = nexttile(tlo);  hold(ax(p), 'on');
    set(ax(p), 'XLim', xl, 'YLim', yl);
    plot(ax(p), xl, [0 0], ':', 'Color', rim_col, 'LineWidth', 1.5);   % common rim level
end

%% (A) leak: the curvature, i.e. how deep the bowl hangs below the rim ----
a = ax(1);
plot(a, [D0 D0], [0 yl(2)], 'k', 'LineWidth', 1.8);
for i = 1:3
    lk = leak_v(i);
    plot(a, xc, U(xc, lk, D0), 'Color', cols(i,:), 'LineWidth', lw);
    text(a, 0.1, U(0, lk, D0), sprintf('%.2f kT', -U(0, lk, D0)/kT), ...
         'Color', cols(i,:)*0.85, 'FontSize', fs - 2, 'VerticalAlignment', 'top');
    scatter(a, D0 - G0, U(D0 - G0, lk, D0), mk, cols(i,:), 'filled', 'MarkerEdgeColor', 'k');
end
scatter(a, D0, 0, 60, 'k', 'filled');                                  % the common rim
title(a, sprintf('leak  \\lambda = %s', strjoin(compose('%.2g', leak_v), ', ')), ...
      'FontWeight', 'normal');

%% (B) D: same bowl shape, hung from rims further away -> deeper ---------
a = ax(2);
for i = 1:3
    D = D_v(i);
    plot(a, xc, U(xc, leak0, D), 'Color', cols(i,:), 'LineWidth', lw);
    plot(a, [D D], [0 yl(2)], 'Color', cols(i,:), 'LineWidth', 1.8);
    scatter(a, D, 0, 60, cols(i,:), 'filled');
    text(a, 0.1, U(0, leak0, D), sprintf('%.2f kT', -U(0, leak0, D)/kT), ...
         'Color', cols(i,:)*0.85, 'FontSize', fs - 2, 'VerticalAlignment', 'top');
    scatter(a, D - G0, U(D - G0, leak0, D), mk, cols(i,:), 'filled', 'MarkerEdgeColor', 'k');
end
title(a, sprintf('rest \\rightarrow bound  D = %s', strjoin(compose('%.2g', D_v), ', ')), ...
      'FontWeight', 'normal');

%% (C) G: where the marble starts, i.e. how far below the rim -------------
a = ax(3);
plot(a, xc, U(xc, leak0, D0), 'k', 'LineWidth', lw);
plot(a, [D0 D0], [0 yl(2)], 'k', 'LineWidth', 1.8);
for i = 1:3
    G = G_v(i);  x0 = D0 - G;
    climb = -U(x0, leak0, D0);                                            % = leak/2 G(2D-G)
    scatter(a, x0, U(x0, leak0, D0), mk, cols(i,:), 'filled', 'MarkerEdgeColor', 'k');
    text(a, x0, U(x0, leak0, D0) + 0.22, sprintf('%.2f kT', climb/kT), ...
         'Color', cols(i,:)*0.85, 'FontSize', fs - 2, 'HorizontalAlignment', 'center');
end
title(a, sprintf('start \\rightarrow bound  G = %s', strjoin(compose('%.2g', G_v), ', ')), ...
      'FontWeight', 'normal');

%% (D) gain: an external push on the marble, the bowl does not change -----
a = ax(4);
plot(a, xc, U(xc, leak0, D0), 'k', 'LineWidth', lw);
plot(a, [D0 D0], [0 yl(2)], 'k', 'LineWidth', 1.8);
x0 = D0 - G0;
scatter(a, x0, U(x0, leak0, D0), mk, [0.6 0.6 0.6], 'filled', 'MarkerEdgeColor', 'k');
for i = 1:3
    xs  = g_v(i)*s_ext/leak0;                 % where the push would park the marble
    xsd = min(xs, D0);                        % past the bound: drawn on the bound
    % barrier left with the push on: leak/2 (D - g s/leak)^2. This is NOT the
    % height of the diamond below the rim -- the push also tilts the effective
    % landscape -- and, being a difference, it does not depend on the reference.
    dUe = leak0/2*max(D0 - xs, 0)^2;
    scatter(a, xsd, U(xsd, leak0, D0), 90, cols(i,:), 'd', 'filled', 'MarkerEdgeColor', 'k');
    text(a, xl(1) + 0.1, yl(2) - 0.3*i, sprintf('g = %.2g:  rest at %.2f,  %.2f kT left', ...
         g_v(i), xs, dUe/kT), 'Color', cols(i,:)*0.85, 'FontSize', fs - 3);
end
title(a, sprintf('gain  g = %s  (input s = %g)', strjoin(compose('%.2g', g_v), ', '), s_ext), ...
      'FontWeight', 'normal');

for p = 1:4
    apply_generic(ax(p), 'no_y', true, 'font_size', fs, 'line_width', 2)
    xlabel(ax(p), 'Decision Variable')
    ax(p).Title.FontSize = fs;                % apply_generic shrinks titles
end

%% push arrows (after the layout has settled: heads use pixel sizes) -------
drawnow
for i = 1:3
    yo = U(x0, leak0, D0) + 0.25 + 0.3*(i - 1);                           % stacked above
    data_arrow(ax(4), [x0, x0 + k_push*g_v(i)*s_ext], [yo yo], cols(i,:), 2.5);
end

if do_export
    exporter(fh, paths, 'ddm_landscape_gap_form.pdf')
end
