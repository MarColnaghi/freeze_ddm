% What fd_km_density shows for bouts whose distribution is known: an exponential has a
% flat hazard, and only mixing exponentials makes the pooled hazard fall.
%
% Simulated bouts, in frames as the real ones (60 fps, every bout at least 4 frames,
% followed up to 630 frames = 10.5 s), passed to fd_km_density unchanged:
%
%   1  exponential          rate lambda, no contacts
%   2  exponential + contacts  the same, cut by a contact at a random time (exponential,
%                              rate lambda_c, independent of the bout) and censored there
%   3  mixture              half the bouts exponential with a fast rate, half with a
%                           slow one. Each bout has a flat hazard; the pooled one falls,
%                           because the fast bouts end first and leave the slow ones
%
% Dashed on the hazard row: the true hazard. For 1 and 2 it is lambda; for 3
%
%       h(t) = (p f1 e^(-f1 t) + (1-p) f2 e^(-f2 t)) / (p e^(-f1 t) + (1-p) e^(-f2 t))
%
% which starts at the mean rate and falls to the slow one. Every bout starts at 4
% frames, so the times are those of a bout that has lasted 4 frames; for an exponential
% that changes nothing (no memory), for the mixture it shifts h by 4/60 s.

rng(3)
log_x = true;              % log time axis, saved with _logx
fps = 60; min_dur = 4; cap = 630;
n = 5000;                  % bouts per column
n_fly = 500;               % for the fly bootstrap of the density bars
lambda = 0.5;              % 1/s, columns 1 and 2
lambda_c = 0.3;            % 1/s, contact rate in column 2
p_fast = 0.5; f_fast = 4; f_slow = 0.2;   % 1/s, column 3

T = [-log(rand(n, 1)) / lambda; ...
     -log(rand(n, 1)) / lambda; ...
     mix_draw(n, p_fast, f_fast, f_slow)];
C = [inf(n, 1); -log(rand(n, 1)) / lambda_c; inf(n, 1)];
scenario = repelem((1:3)', n);

% In frames, from min_dur on; cut at the first contact, then at the cap
d_break = min_dur + floor(T * fps);
d_contact = min_dur + floor(C * fps);
contact = d_contact < d_break & d_contact < cap;
d = min(d_break, d_contact);
at_cap = ~contact & d >= cap;
d = min(d, cap);

B = table(d, contact | at_cap, contact, at_cap, randi(n_fly, 3 * n, 1), scenario, ones(3 * n, 1), ...
    'VariableNames', {'durations', 'is_censored', 'censored_contacts', 'censored_loom', 'fly', 'scenario', 'period'});

names = {sprintf('exponential, %.1f/s', lambda), ...
         sprintf('same + contacts at %.1f/s', lambda_c), ...
         sprintf('mixture %.0f%% %g/s + %g/s', 100 * p_fast, f_fast, f_slow)};
fh = fd_km_density('bouts', B, 'param', 'scenario', 'split_by', '', 'col_names', names, 'log_x', log_x, 'export', false);

% True hazard on the hazard row, the log-scale axes, left to right
ax_h = findobj(fh, 'Type', 'axes', 'YScale', 'log');
[~, order] = sort(arrayfun(@(a) a.Position(1), ax_h));
ax_h = ax_h(order);
t = logspace(log10(min_dur / fps), log10(cap / fps), 400);
s = t - min_dur / fps;
h_mix = (p_fast * f_fast * exp(-f_fast * s) + (1 - p_fast) * f_slow * exp(-f_slow * s)) ./ ...
        (p_fast * exp(-f_fast * s) + (1 - p_fast) * exp(-f_slow * s));
plot(ax_h(1), t, lambda * ones(size(t)), 'k--', 'LineWidth', 1.5);
plot(ax_h(2), t, lambda * ones(size(t)), 'k--', 'LineWidth', 1.5);
plot(ax_h(3), t, h_mix, 'k--', 'LineWidth', 1.5);

paths_out = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', 'imm3_mob3_pc4', 'imfirst', false);
out_dir = fullfile(paths_out.fig, 'fd_km_density');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
fig_name = 'demo_exponential_hazard';
if log_x, fig_name = [fig_name '_logx']; end
exportgraphics(fh, fullfile(out_dir, [fig_name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, [fig_name '.pdf']), 'ContentType', 'vector');
fprintf('saved %s\n', fullfile(out_dir, fig_name));

function T = mix_draw(n, p, f1, f2)
% n draws of a mixture of two exponentials, rates f1 (weight p) and f2
fast = rand(n, 1) < p;
T = -log(rand(n, 1)) ./ (fast * f1 + ~fast * f2);
end
