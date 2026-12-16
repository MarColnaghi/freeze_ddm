% What fd_km_density shows for a drift-diffusion model with constant evidence: the
% freeze breaks when an accumulator, starting at 0 with constant drift nu and noise
% sigma, first reaches the bound a. Its break time is inverse Gaussian, mean a / nu,
% shape a^2 / sigma^2.
%
% The hazard of a first passage is not flat. It starts at 0 (no path can reach the
% bound at once), rises to a peak, then falls to the constant
%
%       h(inf) = nu^2 / (2 sigma^2)
%
% It falls because the bouts still frozen late are the ones whose accumulator wandered
% away from the bound; once that population has settled, its exit rate is constant.
% So a falling hazard after an early peak is what one accumulator with constant
% evidence already does, without any mixture of bouts.
%
% Three columns, same bound and noise, drift weak / medium / strong. Bouts are in frames
% as the real ones (60 fps, followed to 10.5 s) and only those of at least 4 frames are
% kept, as the bout definition does. That conditions on D >= 4 frames, which the hazard
% already is (it is conditional on having lasted to t), so the true curve is unchanged.
%
% Dashed: the exact hazard f(t) / S(t), with
%       f(t) = a / (sigma sqrt(2 pi t^3)) exp(-(a - nu t)^2 / (2 sigma^2 t))
%       S(t) = Phi((a - nu t) / (sigma sqrt t)) - exp(2 nu a / sigma^2) Phi(-(a + nu t) / (sigma sqrt t))
% Dotted: the long-time limit nu^2 / (2 sigma^2).

rng(4)
log_x = true;              % log time axis, saved with _logx
fps = 60; min_dur = 4; cap = 630;
n = 5000;                  % bouts per column
n_fly = 500;               % for the fly bootstrap of the density bars
a = 2; sigma = 1;          % bound and noise
nus = [0.25 0.5 1];        % drift, 1/s in units of the bound

T = []; scenario = [];
for k = 1:numel(nus)
    pd = makedist('InverseGaussian', 'mu', a / nus(k), 'lambda', a^2 / sigma^2);
    T = [T; random(pd, n, 1)]; %#ok<AGROW>
    scenario = [scenario; k * ones(n, 1)]; %#ok<AGROW>
end

% In frames; bouts under min_dur frames do not exist, as for the real ones
d = floor(T * fps);
keep = d >= min_dur;
fprintf('bouts under %d frames dropped: %s %%\n', min_dur, mat2str(round(100 * accumarray(scenario, ~keep) ./ n, 1)'));
d = d(keep); scenario = scenario(keep);
at_cap = d >= cap;
d = min(d, cap);
m = numel(d);

B = table(d, at_cap, false(m, 1), at_cap, randi(n_fly, m, 1), scenario, ones(m, 1), ...
    'VariableNames', {'durations', 'is_censored', 'censored_contacts', 'censored_loom', 'fly', 'scenario', 'period'});

names = arrayfun(@(v) sprintf('drift %.2g, mean %.1f s', v, a / v), nus, 'uni', 0);
fh = fd_km_density('bouts', B, 'param', 'scenario', 'split_by', '', 'col_names', names, 'log_x', log_x, 'export', false);

% Exact hazard on the hazard row, the log-scale axes, left to right
ax_h = findobj(fh, 'Type', 'axes', 'YScale', 'log');
[~, order] = sort(arrayfun(@(x) x.Position(1), ax_h));
ax_h = ax_h(order);
t = logspace(log10(min_dur / fps), log10(cap / fps), 600);
for k = 1:numel(nus)
    nu = nus(k);
    f = a ./ (sigma * sqrt(2 * pi * t.^3)) .* exp(-(a - nu * t).^2 ./ (2 * sigma^2 * t));
    S = normcdf((a - nu * t) ./ (sigma * sqrt(t))) - exp(2 * nu * a / sigma^2) * normcdf(-(a + nu * t) ./ (sigma * sqrt(t)));
    plot(ax_h(k), t, f ./ S, 'k--', 'LineWidth', 1.5);
    plot(ax_h(k), t, nu^2 / (2 * sigma^2) * ones(size(t)), 'k:', 'LineWidth', 1.2);
end
% The limits were set from the data; make room for the curves
yl = ylim(ax_h(1));
ylim(ax_h(1), [min(yl(1), 0.5 * nus(1)^2 / (2 * sigma^2)), yl(2)]);

paths_out = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', 'imm3_mob3_pc4', 'imfirst', false);
out_dir = fullfile(paths_out.fig, 'fd_km_density');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
fig_name = 'demo_ddm_constant_drift';
if log_x, fig_name = [fig_name '_logx']; end
exportgraphics(fh, fullfile(out_dir, [fig_name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, [fig_name '.pdf']), 'ContentType', 'vector');
fprintf('saved %s\n', fullfile(out_dir, fig_name));
