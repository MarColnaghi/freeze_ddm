% What fd_km_density shows for a mixture of two kinds of freeze: an exponential one
% (constant hazard, no accumulation) and a drift-diffusion one (constant evidence, first
% passage to a bound, inverse Gaussian). Each freeze is one or the other, picked at
% onset with probability p_exp.
%
%   1  exponential alone   rate lambda
%   2  DDM alone           drift nu, noise sigma, bound a, start 0
%   3  mixture             p_exp of the freezes from 1, the rest from 2
%
% The hazard of the mixture is not the average of the two hazards. It is
%
%       h(t) = (p f_exp(t) + (1-p) f_ddm(t)) / (p S_exp(t) + (1-p) S_ddm(t))
%
% Early, every freeze is still frozen and the DDM ones cannot break yet, so the hazard
% is p lambda. The exponential freezes end and leave the risk set and the hazard falls;
% late, only DDM freezes are left and it is the DDM's. With these values the DDM starts
% breaking while the exponential freezes are still ending, the two overlap and the
% hazard falls smoothly onto the DDM's: no dip. A dip between the two needs them apart
% in time: a faster exponential, or a DDM with a sharper, later onset (higher bound and
% drift).
%
% Bouts are in frames as the real ones (60 fps, at least 4 frames, followed to 10.5 s).
% Dashed: the exact hazard.

rng(5)
log_x = true;              % log time axis, saved with _logx
fps = 60; min_dur = 4; cap = 630;
n = 5000;                  % bouts per column
n_fly = 500;               % for the fly bootstrap of the density bars
lambda = 2.5;              % 1/s, exponential
a = 2; sigma = 1; nu = 0.5;   % DDM: bound, noise, drift
p_exp = 0.5;               % share of exponential freezes in the mixture

pd = makedist('InverseGaussian', 'mu', a / nu, 'lambda', a^2 / sigma^2);
T_exp = @(m) -log(rand(m, 1)) / lambda;
T_ddm = @(m) random(pd, m, 1);
is_exp = rand(n, 1) < p_exp;
T_mix = zeros(n, 1);
T_mix(is_exp) = T_exp(sum(is_exp));
T_mix(~is_exp) = T_ddm(sum(~is_exp));
T = [T_exp(n); T_ddm(n); T_mix];
scenario = repelem((1:3)', n);

% In frames; bouts under min_dur frames do not exist, as for the real ones. For the
% exponential, add min_dur instead (no memory, so the same as conditioning on it)
d = floor(T * fps);
d(scenario == 1) = d(scenario == 1) + min_dur;
d(scenario == 3 & [false(2 * n, 1); is_exp]) = d(scenario == 3 & [false(2 * n, 1); is_exp]) + min_dur;
keep = d >= min_dur;
d = d(keep); scenario = scenario(keep);
at_cap = d >= cap;
d = min(d, cap);
m = numel(d);

B = table(d, at_cap, false(m, 1), at_cap, randi(n_fly, m, 1), scenario, ones(m, 1), ...
    'VariableNames', {'durations', 'is_censored', 'censored_contacts', 'censored_loom', 'fly', 'scenario', 'period'});

names = {sprintf('exponential, %.1f/s', lambda), ...
         sprintf('DDM, drift %.2g, bound %g', nu, a), ...
         sprintf('mixture, %.0f%% exponential', 100 * p_exp)};
fh = fd_km_density('bouts', B, 'param', 'scenario', 'split_by', '', 'col_names', names, 'log_x', log_x, 'export', false);

% Exact hazards on the hazard row, the log-scale axes, left to right
ax_h = findobj(fh, 'Type', 'axes', 'YScale', 'log');
[~, order] = sort(arrayfun(@(x) x.Position(1), ax_h));
ax_h = ax_h(order);
t = logspace(log10(min_dur / fps), log10(cap / fps), 600);
s = t - min_dur / fps;                           % the exponential starts at min_dur
f_e = lambda * exp(-lambda * s);  S_e = exp(-lambda * s);
f_d = a ./ (sigma * sqrt(2 * pi * t.^3)) .* exp(-(a - nu * t).^2 ./ (2 * sigma^2 * t));
S_d = normcdf((a - nu * t) ./ (sigma * sqrt(t))) - exp(2 * nu * a / sigma^2) * normcdf(-(a + nu * t) ./ (sigma * sqrt(t)));
plot(ax_h(1), t, f_e ./ S_e, 'k--', 'LineWidth', 1.5);
plot(ax_h(2), t, f_d ./ S_d, 'k--', 'LineWidth', 1.5);
plot(ax_h(3), t, (p_exp * f_e + (1 - p_exp) * f_d) ./ (p_exp * S_e + (1 - p_exp) * S_d), 'k--', 'LineWidth', 1.5);
% The DDM hazard starts near 0; keep the axis on the range of the points
ylim(ax_h(1), [0.02 2 * lambda]);

paths_out = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', 'imm3_mob3_pc4', 'imfirst', false);
out_dir = fullfile(paths_out.fig, 'fd_km_density');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
fig_name = 'demo_mixture_ddm_exponential';
if log_x, fig_name = [fig_name '_logx']; end
exportgraphics(fh, fullfile(out_dir, [fig_name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, [fig_name '.pdf']), 'ContentType', 'vector');
fprintf('saved %s\n', fullfile(out_dir, fig_name));
