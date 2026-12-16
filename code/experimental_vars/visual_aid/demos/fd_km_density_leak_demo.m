% What fd_km_density shows for a leaky accumulator that starts close to the bound, the
% 1P-TV-L-Bc model of the fits:
%
%       dx = (bias + gain * s - leak * x) dt + sigma dW,   x(0) = start, breaks at the bound
%
% Here the evidence s (social motion) is constant, to see what the dynamics alone do. In
% the fits it is s(t), different for each freeze.
%
%   1  near start, no leak   start 0, just under the bound
%   2  leak, start at rest   far from the bound, where the leak holds x on average
%   3  near start and leak   the model
%
% With leak, x is pulled to the rest point (bias + gain * s) / leak, here below the bound.
%
%   near start   many freezes break at once: the hazard peaks within the first frames,
%                then falls as the paths still frozen are those that moved away
%   leak         those paths cannot drift off, they hover around the rest point and cross
%                when the noise takes them to the bound: a constant late hazard, the same
%                in 2 and 3 as it does not depend on the start
%   no leak      the net drift is away from the bound here, so the late hazard keeps
%                falling and some freezes never break
%
% So the model gives a burst of short freezes and then an exponential tail, without a
% mixture of two kinds of freeze (compare with fd_km_density_mixture_demo).
%
% With log_x the hazard is on log-log axes, where a power law is a straight line. Without
% drift or leak the late hazard is 1 / (2t), slope -1: the paths have no time scale of
% their own. The leak sets one, and the curve bends to flat after about 1 / leak.
%
% The freezes come from sims/fitted_models (simple_model, sim_tv_dataset). As for the real
% ones: 60 fps, at least 4 frames, followed to 10.5 s. No contacts.
% Dashed: the exact hazard, from the transition matrix of x on a fine grid, not from the
% simulator.

fps = 60; min_dur = 4; cap = 630;
n = 5000;                  % freezes per column
log_x = true;              % log time axis
n_fly = 500;               % labels only, no fly effect

% Posterior means of 1P-TV-L-Bc, and a typical social motion (sm_1s: median 0.35, mean 0.41)
bias = -0.86; gain = 0.98; leak = 0.7; bound = 0.43; sigma = 1;
s = 0.4;

rest   = (bias + gain * s) / leak;
leaks  = [0, leak, leak];
starts = [0, rest, 0];
names  = {'near start, no leak', 'leak, start at rest', 'near start and leak'};
n_col  = numel(names);

%% Simulate, one trial per column
% 16 steps per frame. Freezes under min_dur frames are redrawn, as in the fits
S = simple_model('bias', bias, 'gain', gain, 'signal', s, 'leak', leaks, 'sigma', sigma, ...
    'bound', bound, 'start', starts, 't_max', cap / fps, 't_trunc', min_dur / fps);
[rts, info] = sim_tv_dataset(S, 'n_rep', n, 'seed', 6, 'dt_sim', 1 / (16 * fps));
fprintf('first draws under %d frames, all columns: %.1f %%\n', min_dur, 100 * info.frac_below_trunc);

% In whole frames. A break is dated at the end of its step, hence ceil - 1 and not floor
rts = reshape(rts', [], 1);
scenario = repelem((1:n_col)', n);
at_cap = rts < 0;
d = ceil(rts * fps - 1e-6) - 1;
d(at_cap) = cap;
m = numel(d);

B = table(d, at_cap, false(m, 1), at_cap, randi(n_fly, m, 1), scenario, ones(m, 1), ...
    'VariableNames', {'durations', 'is_censored', 'censored_contacts', 'censored_loom', 'fly', 'scenario', 'period'});

fh = fd_km_density('bouts', B, 'param', 'scenario', 'split_by', '', 'col_names', names, ...
    'titles', true, 'log_x', log_x, 'export', false);

%% Exact hazard on the hazard row, the log-scale axes, left to right
ax_h = findobj(fh, 'Type', 'axes', 'YScale', 'log');
[~, order] = sort(arrayfun(@(x) x.Position(1), ax_h));
ax_h = ax_h(order);

t = ((min_dur:cap - 1) + 0.5) / fps;     % middle of each frame
for k = 1:n_col
    surv = exact_survival(bias + gain * s, leaks(k), sigma, bound, starts(k), fps, cap);
    h = -diff(log(surv)) * fps;          % surv(j + 1): still frozen after j frames
    plot(ax_h(k), t, h(min_dur + 1:cap), 'k--', 'LineWidth', 1.5);

    cond = surv / surv(min_dur + 1);     % given at least min_dur frames
    in = scenario == k;
    fprintf('%-20s  still frozen at 0.5 / 2 / 10.5 s: simulated %.3f %.3f %.3f, exact %.3f %.3f %.3f; late hazard %.3f /s\n', ...
        names{k}, mean(d(in) >= 30), mean(d(in) >= 120), mean(at_cap(in)), cond([30 120 cap] + 1), h(end));
end

paths_out = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', 'imm3_mob3_pc4', 'imfirst', false);
out_dir = fullfile(paths_out.fig, 'fd_km_density');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
name = 'demo_leak_near_bound';
if log_x, name = [name '_logx']; end
exportgraphics(fh, fullfile(out_dir, [name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
fprintf('saved %s\n', fullfile(out_dir, name));

%% Helpers

function surv = exact_survival(drift, leak, sigma, bound, start, fps, n_frames)
% P(still frozen) after 0..n_frames frames. x jumps between the points of a grid, at rates
% that give the drift and the noise, and leaves for good when it reaches the bound.

dx = 0.01;
x = (bound - dx:-dx:-10)';               % far enough down to never matter
n_x = numel(x);
mu = drift - leak * x;
up   = sigma^2 / (2 * dx^2) + mu / (2 * dx);
down = sigma^2 / (2 * dx^2) - mu / (2 * dx);
down(end) = 0;

% x decreases with the index, so up is index - 1. From the first point, up is the bound
Q = diag(-(up + down)) + diag(up(2:end), -1) + diag(down(1:end-1), 1);
P = expm(Q / fps);

[~, i0] = min(abs(x - start));
p = zeros(1, n_x);
p(i0) = 1;
surv = ones(1, n_frames + 1);
for j = 1:n_frames
    p = p * P;
    surv(j + 1) = sum(p);
end
end
