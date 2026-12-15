%% ════════════════════════════════════════════════════════════════════════
%  VISUAL AID: animation of one trajectory of the FITTED leaky model, with
%  the marble rolling in a landscape that STAYS STILL.
%  ------------------------------------------------------------------------
%  The model of ddm_landscape_fitted_tv.m,
%       dx = (bias - leak*x) dt  +  gain*s(t) dt  +  sigma dW,
%  is split into three pushes on the marble:
%    - landscape     : bias - leak*x = -U'(x), with the FIXED bowl
%                        U(x) = leak/2 x^2 - bias x     (U(x0) = 0),
%                      i.e. the s = 0 landscape, bottom at x* = bias/leak;
%    - social motion : gain*s(t), an external force (wind) toward the bound;
%    - noise         : sigma dW. White noise has no finite size at an instant,
%                      so its arrow shows the noise force averaged over
%                      noise_win s (centred): sigma*mean(z)/sqrt(dt).
%  This is the same dynamics as the 'start' view of ddm_landscape_fitted_tv.m
%  (fixed bowl + tilt), with the tilt pulled out of the landscape as a force.
%
%  Left : s(t) strip + the paths drawing themselves (black = the marble's
%         path, grey = other seeds with the same s(t)), time cursor.
%  Right: the fixed U(x), the marble on it, and its three pushes. All three
%         arrows share one scale: length (DV) = force * T_arrow.
%
%  Output: MP4 (and optionally GIF) in figures/sims/visual_aid/leak.
%  Conventions as in the fits (bayes_fpe_fork): seconds, x0 = 0, sigma = 1,
%  absorbing bound, reflecting x_min = -5, s = social motion / 10 at 60 Hz,
%  held over the 1/240 s solver steps.
% ════════════════════════════════════════════════════════════════════════
clearvars; close all; clc;

do_export = true;
make_gif  = true;
fps       = 30;              % playback frame rate
speed     = 0.5;             % model seconds per real second (0.5 = half speed)
t_hold    = 1.5;             % s of video held on the last frame

noise_win = 0.25;                   %   s: window over which the noise force is averaged
T_arrow   = 0.5;             % s: arrow length (DV) = force * T_arrow, all arrows
n_paths   = 20;              % grey paths

paths = path_generator('folder', 'sims/visual_aid/leak');

%% ── Fitted parameters (posterior mean) ──────────────────────────────────
fit.bias  = -0.954;   % sd 0.048  [-1.034, -0.876]
fit.bound =  0.226;   % sd 0.042  [ 0.164,  0.301]
fit.gain  =  0.972;   % sd 0.043  [ 0.902,  1.045]
fit.leak  =  0.590;   % sd 0.035  [ 0.533,  0.649]
sigma = 1.0;  x0 = 0;  x_min = -5;
theta = fit.bound;  leak = fit.leak;  bias = fit.bias;  gain = fit.gain;

%% ── Social motion of one trial (as in ddm_landscape_fitted_tv.m) ────────
idx_trial = 2305;
smooth_s  = 0.25;            % s, smoothing used only to FIND the burst

bouts      = importdata(fullfile(paths.dataset, 'bouts.mat'));
bouts_proc = data_parser_new(bouts, 'type','immobility', 'period','loom', ...
                             'window','le', 'nloom', 2:20);
sm_signal  = extract_sm_from_bouts(bouts_proc, 'type','onsets', ...
                             'output_type','mat', 'window', [0 630], 'norm_factor', 10);
dt_data = 1/60;
S  = fillmissing(sm_signal, 'previous', 2);
S  = fillmissing(S, 'next', 2);
Ss = movmean(S, round(smooth_s/dt_data), 2);
s60 = S(idx_trial, :).';
fprintf('trial %d: mean s = %.3f, max s = %.3f\n', idx_trial, mean(s60), max(s60));

%% ── Simulation ──────────────────────────────────────────────────────────
dt   = 1/240;
up   = round(dt_data/dt);
s_t  = repelem(s60, up);
ss_t = repelem(Ss(idx_trial, :).', up);
n    = numel(s_t);
t    = (0:n-1)'*dt;
drive = bias + gain*s_t;

[grey_traj, ~]        = simulate(drive, theta, sigma, leak, dt, 1:n_paths, x0, x_min);
[all_traj, t_hit_all] = simulate(drive, theta, sigma, leak, dt, 1:1000,    x0, x_min);

% example path: survives past the burst and crosses soon after it
win_t = t >= 1 & t <= 5;
[~, kp] = max(ss_t .* win_t);  t_peak = t(kp);
after = t_hit_all > t_peak & t_hit_all < t_peak + 1.5;
if any(after)
    score = abs(t_hit_all - (t_peak + 0.4));  score(~after) = NaN;
else
    score = abs(t_hit_all - 3);
end
[~, seed] = min(score);
blk   = all_traj(:, seed);
t_end = t_hit_all(seed);
k_end = round(t_end/dt) + 1;
fprintf('burst peak at %.2f s; seed %d crosses at %.2f s\n', t_peak, seed, t_end);

%% ── The three pushes along the marble's path ────────────────────────────
rng(seed);  z = randn(n, 1);               % the same draws simulate() used
zn = [z(2:end); 0];                        % zn(i): kick from step i to i+1
F_land  = bias - leak*blk;                 % -U'(x)
F_sm    = gain*s_t;
F_noise = sigma*movmean(zn, round(noise_win/dt))/sqrt(dt);
% check: the parts add up to the path (reflection at x_min aside)
k_chk = 1:k_end-2;
res   = diff(blk(1:k_end-1)) - (F_land(k_chk) + F_sm(k_chk))*dt - sigma*sqrt(dt)*zn(k_chk);
ok_chk = blk(k_chk) > x_min + 1 & blk(k_chk+1) > x_min + 1;
assert(max(abs(res(ok_chk))) < 1e-9, 'pushes do not add up to the path')
fprintf('noise force sd (%.2f s window) = %.2f; landscape push at x0 = %.2f; SM push max = %.2f\n', ...
        noise_win, sigma/sqrt(noise_win), bias - leak*x0, max(F_sm(1:k_end)));

%% ── Fixed landscape ─────────────────────────────────────────────────────
U  = @(x) leak/2*x.^2 - bias*x;            % U(x0 = 0) = 0
dU = @(x) leak*x - bias;
xs0 = bias/leak;                           % bottom of the bowl
sd_ss = sigma/sqrt(2*leak);

%% ── Look ────────────────────────────────────────────────────────────────
col_land  = [0.80 0.25 0.40];
col_sm    = [0.95 0.55 0.10];
col_noise = [0.45 0.45 0.45];
curve_col = [0.10 0.17 0.25];
marble_col = cbrewer2('Set2', 4);  marble_col = marble_col(3,:);
greens    = cbrewer2('Greens', 3);
grey      = [0.88 0.88 0.88];
arrow_lw  = 2.5;
marble_sz = 220;
lw_axis   = 1.8;

xl = [max(x_min, min([xs0 - 2.5*sd_ss, min(blk(1:k_end)) - 0.3])), theta + 0.6];
tl = [-0.3, t_end + 0.4];
xc = linspace(xl(1), xl(2), 400);
yl = [min(U(xc)), max(U(xc))];  pad = 0.12*diff(yl);
yl = [yl(1) - 1.6*pad, yl(2) + 2.5*pad];   % room above for the arrows

%% ── Figure (static parts) ───────────────────────────────────────────────
fh  = figure('Color','w','Position',[10 10 1200 620]);
tlo = tiledlayout(fh, 1, 9, 'TileSpacing', 'compact', 'Padding', 'compact');

% s(t) strip
axS = nexttile(tlo, 1, [1 1]);  hold(axS,'on')
imagesc(axS, 1, t, s_t);
colormap(axS, cbrewer2('Reds', 256));
clim_s = [0, quantile(s_t(1:k_end), 0.95)];  if clim_s(2) <= 0, clim_s(2) = 1; end
set(axS, 'CLim', clim_s, 'YDir', 'reverse', 'YLim', tl, 'XLim', [0.5 1.5], ...
    'XTick', [], 'YTick', 0:1:floor(tl(2)), 'FontSize', 20, 'LineWidth', 2, ...
    'TickDir', 'out', 'Box', 'off', 'XColor', 'none');
apply_generic(axS)
ylabel(axS, 'Time (s)')
title(axS, 'SM', 'FontSize', 20, 'FontWeight', 'normal')

% paths
axL = nexttile(tlo, 2, [1 4]);  hold(axL,'on')
set(axL, 'XLim', xl, 'YLim', tl, 'YDir', 'reverse');
plot(axL, [xl(1) theta], [0 0], 'k', 'LineWidth', lw_axis);
plot(axL, [theta theta], [0 tl(2)], 'k', 'LineWidth', lw_axis);
plot(axL, [xs0 xs0], [0 tl(2)], '-.', 'Color', greens(3,:), 'LineWidth', 1.6);
scatter(axL, x0, 0, 120, 'k', 'filled');
apply_generic(axL, 'no_y', true, 'font_size', 20, 'line_width', 2)
xlabel(axL, 'Decision Variable')
title(axL, 'Latent Trajectories', 'FontSize', 24, 'FontWeight', 'normal')

% landscape
axR = nexttile(tlo, 6, [1 4]);  hold(axR,'on')
grid(axR, 'on')
set(axR, 'XLim', xl, 'YLim', yl);
plot(axR, xc, U(xc), 'Color', curve_col, 'LineWidth', 2.5);
plot(axR, [theta theta], U(theta) + [-1 1]*0.6*pad, 'k', 'LineWidth', lw_axis);
text(axR, theta + 0.06, U(theta) - 0.6*pad, 'bound', 'FontSize', 18, ...
     'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
scatter(axR, xs0, U(xs0), 80, greens(3,:), 'filled');
apply_generic(axR, 'no_y', true, 'font_size', 20, 'line_width', 2)
xlabel(axR, 'Decision Variable')
grid_dU = 0.5;
set(axR.YAxis, 'TickValues', grid_dU*(ceil(yl(1)/grid_dU):floor(yl(2)/grid_dU)), ...
               'TickLabels', {});
title(axR, 'Landscape View', 'FontSize', 24, 'FontWeight', 'normal')
% legend of the pushes (dummy lines)
hl = [plot(axR, NaN, NaN, 'Color', col_land,  'LineWidth', arrow_lw), ...
      plot(axR, NaN, NaN, 'Color', col_sm,    'LineWidth', arrow_lw), ...
      plot(axR, NaN, NaN, 'Color', col_noise, 'LineWidth', arrow_lw)];
legend(axR, hl, {'landscape', 'social motion', 'noise'}, 'Location', 'northwest', ...
       'Box', 'off', 'FontSize', 16, 'AutoUpdate', 'off');

apply_font(fh, 'Helvetica-Light');

%% ── Figure (moving parts) ───────────────────────────────────────────────
h_grey = plot(axL, NaN(2, n_paths), NaN(2, n_paths), 'Color', grey, 'LineWidth', 0.7);
h_blk  = plot(axL, NaN, NaN, 'k', 'LineWidth', 1.6);
h_dotL = scatter(axL, NaN, NaN, 120, marble_col, 'filled', 'MarkerEdgeColor', 'k', ...
                 'LineWidth', 1, 'Clipping', 'off');
h_curS = plot(axS, [0.5 1.5], [NaN NaN], 'k-', 'LineWidth', 2);
h_curL = plot(axL, xl, [NaN NaN], '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);
h_marb = scatter(axR, NaN, NaN, marble_sz, marble_col, 'filled', 'MarkerEdgeColor', 'k', ...
                 'LineWidth', 1, 'Clipping', 'off');
h_time = text(axR, xl(2) - 0.05, yl(2), '', 'FontSize', 20, ...
              'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
h_arr  = gobjects(0);

drawnow
% marble lift: centre straight above x, touching a curve of on-screen slope m
u0 = axR.Units;  axR.Units = 'points';  pos = axR.Position;  axR.Units = u0;
sx = pos(3)/diff(axR.XLim);   sy = pos(4)/diff(axR.YLim);
r  = sqrt(marble_sz)/2;
lift = @(x) r*hypot(dU(x)*sy/sx, 1)/sy;
y_sm    = 3.2*r/sy;                        % heights of the horizontal arrows
y_noise = 5.4*r/sy;                        % above the marble centre

%% ── Frames ──────────────────────────────────────────────────────────────
t_frames = [0:speed/fps:t_end, t_end];
n_hold   = round(t_hold*fps);
if do_export
    vname = fullfile(paths.fig, sprintf('ddm_landscape_animation_trial%d_seed%d.mp4', idx_trial, seed));
    gname = strrep(vname, '.mp4', '.gif');
    vw = VideoWriter(vname, 'MPEG-4');  vw.FrameRate = fps;  vw.Quality = 95;
    open(vw);
end
for f = 1:numel(t_frames) + n_hold
    k  = min(round(t_frames(min(f, end))/dt) + 1, k_end);
    tk = t(k);  xk = blk(k);

    set(h_grey, {'XData'}, num2cell(grey_traj(1:k, :), 1).', {'YData'}, repmat({t(1:k)}, n_paths, 1));
    set(h_blk, 'XData', blk(1:k), 'YData', t(1:k));
    set(h_dotL, 'XData', xk, 'YData', tk);
    set(h_curS, 'YData', [tk tk]);
    set(h_curL, 'YData', [tk tk]);

    ym = U(xk) + lift(xk);
    set(h_marb, 'XData', xk, 'YData', ym);
    set(h_time, 'String', sprintf('t = %.2f s', tk));

    delete(h_arr);  h_arr = gobjects(0);
    if k < k_end
        % landscape push along the curve (tangent), from the marble downhill
        fL = F_land(k);
        xa = linspace(xk, xk + fL*T_arrow, 20);
        h_arr = [h_arr, data_arrow(axR, xa, U(xa) + lift(xa), col_land, arrow_lw)];
        % social motion and noise: horizontal, stacked above the marble
        h_arr = [h_arr, data_arrow(axR, xk + [0 F_sm(k)*T_arrow], ym + y_sm*[1 1], col_sm, arrow_lw)];
        h_arr = [h_arr, data_arrow(axR, xk + [0 F_noise(k)*T_arrow], ym + y_noise*[1 1], col_noise, arrow_lw)];
        set(h_arr, 'Clipping', 'off');
    else
        set(h_time, 'String', sprintf('t = %.2f s  —  freeze ends', t_end));
    end
    uistack(h_marb, 'top');

    if do_export
        img = print(fh, '-RGBImage', '-r0');
        img = img(1:2*floor(end/2), 1:2*floor(end/2), :);   % even size for H.264
        writeVideo(vw, img);
        if make_gif && mod(f, 2) == 1                       % GIF at fps/2
            [ind, cmap] = rgb2ind(img, 128, 'nodither');
            if f == 1
                imwrite(ind, cmap, gname, 'gif', 'LoopCount', Inf, 'DelayTime', 2/fps);
            else
                imwrite(ind, cmap, gname, 'gif', 'WriteMode', 'append', 'DelayTime', 2/fps);
            end
        end
    else
        drawnow limitrate
    end
end
if do_export
    close(vw);
    fprintf('wrote %s\n', vname);
    if make_gif, fprintf('wrote %s\n', gname); end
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
