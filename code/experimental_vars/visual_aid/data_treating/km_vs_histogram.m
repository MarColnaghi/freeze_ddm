% When Kaplan-Meier is just a histogram, on simulated exponential freezes, with the
% rows of fd_km_density: density, break hazard, fraction at risk.
%
%   left    no contacts   freezes are only cut at the cap, 10.5 s
%   right   contacts      the same freezes, each cut at a random time if a contact comes
%                         before the break
%
% The same bouts go to fd_km_density twice:
%   colour  contacts censored (Kaplan-Meier)
%   grey    contacts taken as breaks, i.e. the plain histogram of the recorded durations
% In red, dashed: the truth.
%
% With t the times at which a freeze was seen to break, n the freezes still followed
% just before t, and d those that break at t,
%
%       S(t) = prod (1 - d / n) = prod (n - d) / n
%
% If freezes leave only by breaking, n - d is the n of the next break, and the product
% telescopes. For 8 freezes:
%
%       S = 7/8 * 6/7 * 5/6 * ...  = (freezes longer than t) / N
%
% so every break lowers S by 1/N, and the mass of a bin is the count in it / N: the
% histogram. A cut takes a freeze out without a break, so n - d is no longer the next n,
% the product does not cancel, and every later break weighs more than 1/N. Cuts at the
% cap come after every bin, so they change none of them: they are the end bar.
%
% What to expect on the right, with break rate 1/mu and contact rate 1/mu_c:
%   density   grey has too many short freezes and too few long ones
%   hazard    flat for both. Colour at 1/mu, grey at 1/mu + 1/mu_c, as it counts both
%   at risk   the same curve for both, it is the recorded durations. It lies under the
%             true survival (red) because contacts take freezes out too
%
% For other ways of treating the cuts see censoring_treatments.m.

rng(1)
log_x = true;              % log time axis, saved with _logx
fps     = 60;
min_dur = 4;         % frames, the shortest freeze
cap     = 630;       % frames, 10.5 s
N       = 2500;     % freezes
mu      = 1.1;         % s, mean of the true duration (exponential)
mu_c    = 2.5;         % s, mean of the contact time (exponential)
font_size = 20;

%% Simulate, in frames as the real ones
d_break   = min_dur + floor(-mu * log(rand(N, 1)) * fps);
d_contact = min_dur + floor(-mu_c * log(rand(N, 1)) * fps);

% The same freezes without (1) and with (2) contacts
scenario  = repelem([1; 2], N);
d_break   = [d_break; d_break];
d_contact = [inf(N, 1); d_contact];

contact = d_contact < d_break & d_contact < cap;
d       = min(d_break, d_contact);
at_cap  = ~contact & d >= cap;
d       = min(d, cap);

KM = table(d, contact | at_cap, contact, at_cap, (1:2 * N)', scenario, ones(2 * N, 1), ...
    'VariableNames', {'durations', 'is_censored', 'censored_contacts', 'censored_loom', 'fly', 'scenario', 'period'});

% The histogram: a contact is a break
HIST = KM;
HIST.is_censored = at_cap;
HIST.censored_contacts = false(2 * N, 1);

%% Figure
fh = fd_km_density('bouts', KM, 'overlay', HIST, 'param', 'scenario', 'split_by', '', ...
    'col_names', {'no contacts', 'contacts'}, 'min_dur', min_dur, 'vline', [], 'font_size', font_size, 'log_x', log_x, 'export', false);
fh.Position(3:4) = [1000 750];

% Grey thicker and behind, so that it shows where the two agree
grey  = [0.45 0.45 0.45];
light = [0.75 0.75 0.75];
h_grey = [findobj(fh, 'Type', 'line', 'Color', grey); findobj(fh, 'Type', 'errorbar', 'Color', grey)];
for h = h_grey'
    set(h, 'Color', light, 'LineWidth', 2.5);
    if strcmp(h.Type, 'errorbar')
        set(h, 'LineWidth', 2.5, 'MarkerSize', 4, 'MarkerFaceColor', light);
    end
    uistack(h, 'bottom');
end

% Panels by row, left to right
tiles  = findobj(fh, 'Type', 'axes');
row    = arrayfun(@(a) ceil(a.Layout.Tile / 2), tiles);    % 1, 6 and 11 of the 12 rows
column = arrayfun(@(a) 2 - mod(a.Layout.Tile, 2), tiles);
panel  = @(r, c) tiles(row == r & column == c);

% The truth, from the lower edge of the first bin
true_col = [0.8 0.1 0.1];
t0 = (min_dur - 0.5) / fps;
t  = logspace(log10(t0), log10(cap / fps), 400);
S_true = exp(-(t - t0) / mu);
n_cut = [0, sum(contact)];
name = {'no contacts', 'contacts'};

for c = 1:2
    plot(panel(1, c), t, S_true / mu, '--', 'Color', true_col, 'LineWidth', 2);
    plot(panel(6, c), t([1 end]), [1 1] / mu, '--', 'Color', true_col, 'LineWidth', 2);
    plot(panel(11, c), t, S_true, '--', 'Color', true_col, 'LineWidth', 2);
    title(panel(1, c), sprintf('%s, %d of %d cut', name{c}, n_cut(c), N), 'FontWeight', 'normal', 'FontSize', font_size - 2);
end

% Legend
ax = panel(1, 2);
c_km = get(findobj(panel(11, 2), 'Type', 'line', 'LineWidth', 2, 'LineStyle', '-'), 'Color');
h_lgd(1) = plot(ax, NaN, NaN, 'Color', light, 'LineWidth', 6);
h_lgd(2) = plot(ax, NaN, NaN, 'Color', c_km, 'LineWidth', 2);
h_lgd(3) = plot(ax, NaN, NaN, '--', 'Color', true_col, 'LineWidth', 2);
legend(ax, h_lgd, {'histogram (contact = break)', 'Kaplan-Meier (contact = cut)', 'truth'}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', font_size - 5);

%% In numbers
fprintf('\nhazard, breaks / time at risk, up to the cap (1/s)\n');
fprintf('  %-12s %10s %10s %10s\n', '', 'histogram', 'KM', 'truth');
for c = 1:2
    in = scenario == c;
    time_at_risk = sum(d(in) - min_dur + 1) / fps;
    fprintf('  %-12s %10.3f %10.3f %10.3f\n', name{c}, sum(~HIST.is_censored(in)) / time_at_risk, ...
        sum(~KM.is_censored(in)) / time_at_risk, 1 / mu);
end
fprintf('  with contacts the histogram should be at 1/mu + 1/mu_c = %.3f\n', 1 / mu + 1 / mu_c);

%% Export
paths = path_generator('folder', 'experimental_vars/freeze_durations');
out_dir = fullfile(paths.fig, 'fd_km_density');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
fig_name = 'demo_km_vs_histogram';
if log_x, fig_name = [fig_name '_logx']; end
exportgraphics(fh, fullfile(out_dir, [fig_name '.png']), 'Resolution', 200);
exportgraphics(fh, fullfile(out_dir, [fig_name '.pdf']), 'ContentType', 'vector');
fprintf('\nsaved %s\n', fullfile(out_dir, fig_name));
