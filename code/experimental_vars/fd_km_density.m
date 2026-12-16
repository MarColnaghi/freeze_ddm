function [fh, freezes, overlay] = fd_km_density(varargin)
% Freeze duration distribution by levels of a control variable, with freezes
% cut by a contact censored (Kaplan-Meier, frame by frame). One column per
% level: density on top, break hazard in the middle, fraction at risk at the
% bottom. Same layout as plot_hazard_by_sm_quantile.py (bayes_fpe).
%
% Examples:
%   fd_km_density                                   % slow vs fast loom
%   fd_km_density('param', 'sm_1s')                 % SM quartiles, one figure per loom speed
%   [fh, F] = fd_km_density('param', 'sm_1s');      % keep the freezes...
%   fd_km_density('bouts', F, 
% 'param', 'nloom')     % ...and pass them back in
%   fd_km_density('period', 'bsl')                  % baseline immobility bouts
%   [fh, F, B] = fd_km_density('overlay', true);    % baseline in grey on top
%   fd_km_density('bouts', F, 'overlay', B, 'param', 'sm_1s')
%   fd_km_density('param', 'sm_1s', 'same_axes', true)  % all the levels in a single column
%
% Notes:
% - A freeze is followed until it breaks, or until it is cut by a contact, by
%   the end of the loom cycle (10.5 s) or by the end of the recording. A cut
%   freeze stays at risk up to the cut and then leaves: S(j) = prod (1 - d_i / n_i).
% - No bout is shorter than min_dur, so there is no truncation to correct.
% - The control variable has to be fixed before the outcome: sm_1s, sm_2s,
%   avg_fs_1s, nloom and ls are fine, sm (over the whole freeze) is not.
% - The "end" bar is the fraction still frozen at 10.5 s, drawn so that its
%   area is that fraction. Bins + end bar sum to 1.
% - Density bands are 5-95% of a freeze bootstrap, hazard bars are Poisson.
% - The bins only pool the per-frame estimate for display: 8 frames up to 1 s,
%   then 0.25 s up to 2 s, 0.5 s up to 4 s and 1 s up to 10.5 s.

%% Parse inputs
opt = inputParser;
addParameter(opt, 'bouts', []);                 % Freezes as loom_evoked_freezes returns them, loaded if empty
addParameter(opt, 'period', 'loom', @(x) any(strcmp(x, {'loom', 'bsl'})));  % What to load if bouts is empty
addParameter(opt, 'param', 'nloom');               % Control variable, one column per level
addParameter(opt, 'nq', 5);                     % Quantiles for a continuous param
addParameter(opt, 'max_levels', 6);             % A param with this many values or fewer gets a column each
addParameter(opt, 'col_names', {});             % Replaces the automatic column names
addParameter(opt, 'colors', []);               % One RGB row per level, the palette of cmapper if empty
addParameter(opt, 'split_by', '');            % One figure per value, '' for a single figure
addParameter(opt, 'min_dur', 4);                % Frames
addParameter(opt, 'contact_threshold', 70);     % Pixels
addParameter(opt, 'n_boot', 500);               % Freeze bootstrap resamples
addParameter(opt, 'overlay', []);               % Bouts drawn in grey on top, true loads the baseline
addParameter(opt, 'same_axes', false);          % All levels on the same axes, a single column with a legend
addParameter(opt, 'log_x', false);              % Log time axis (the end bar then keeps its height, not its area)
addParameter(opt, 'vline', 0.5);                % Dashed vertical lines (s), [] for none
addParameter(opt, 'export', true);
addParameter(opt, 'font_size', 20);
addParameter(opt, 'titles', false);             % Figure and column titles (printed anyway)

parse(opt, varargin{:});

freezes = opt.Results.bouts;
period = opt.Results.period;
param = opt.Results.param;
nq = opt.Results.nq;
max_levels = opt.Results.max_levels;
col_names = opt.Results.col_names;
colors = opt.Results.colors;
split_by = opt.Results.split_by;
min_dur = opt.Results.min_dur;
contact_threshold = opt.Results.contact_threshold;
n_boot = opt.Results.n_boot;
overlay = opt.Results.overlay;
same_axes = opt.Results.same_axes;
log_x = opt.Results.log_x;
vline = opt.Results.vline;
export = opt.Results.export;
font_size = opt.Results.font_size;
show_titles = opt.Results.titles;

% Constants
fps = 60;
cap = 630;              % 10.5 s, obs_cap of define_thresholds
tail_gap = 1;           % s, between the last bin and the end bar
tail_width = 1;         % s
grey = [0.45 0.45 0.45];

% Specify Paths
id_code = 'imm3_mob3_pc4';
paths = path_generator('folder', 'experimental_vars/freeze_durations', 'bouts_id', id_code, 'imfirst', false);

%% Load the bouts
if isempty(freezes)
    freezes = load_bouts(paths, period, min_dur, contact_threshold);
end
period = period_of(freezes);

if isequal(overlay, true)
    overlay = load_bouts(paths, 'bsl', min_dur, contact_threshold);
elseif isequal(overlay, false)
    overlay = [];
end
has_overlay = ~isempty(overlay);

% Bins start at min_dur, not at the shortest bout, unless a bout is shorter
min_dur = min(min_dur, min(round(freezes.durations)));

% Contact threshold the table was built with (for the file name)
user_data = freezes.Properties.UserData;
if isstruct(user_data) && isfield(user_data, 'contact_threshold')
    contact_threshold = user_data.contact_threshold;
end

%% Bins
% Whole frames [a, b), the time edges sit half a frame before a
edges = unique([min_dur:8:60, 60:15:120, 120:30:240, 240:60:600, cap + 1]);
edges = edges(edges >= min_dur);
t_edges = (edges - 0.5) / fps;

bin_centres = (t_edges(1:end-1) + t_edges(2:end)) / 2;
x_steps = reshape([t_edges(1:end-1); t_edges(2:end)], 1, []);
tail_x = t_edges(end) + tail_gap + [0 tail_width];
x_lim = [-0.2, tail_x(2) + 0.1 + 0.2];
x_ticks = [0 5 10 mean(tail_x)];
x_names = {'0', '5', '10', 'end'};
if log_x
    tail_x = t_edges(end) * [1.6 2.2];      % Further out, or its label touches the 10
    x_lim = [0.8 * t_edges(1), 1.1 * tail_x(2)];
    x_ticks = [0.1 1 10 mean(tail_x)];
    x_names = {'0.1', '1', '10', 'end'};
end

%% Columns
% A level each for a discrete param, quantiles of all the freezes otherwise
x = freezes.(param);
levels = unique(x(~isnan(x)));
is_discrete = numel(levels) <= max_levels;

if is_discrete
    edges_q = [];
    auto_names = arrayfun(@(v) level_name(param, v), levels, 'uni', 0);
else
    edges_q = quantile(x, linspace(0, 1, nq + 1));
    auto_names = arrayfun(@(q) sprintf('Q%d  %.2g-%.2g', q, edges_q(q), edges_q(q + 1)), 1:nq, 'uni', 0);
end

col_id = assign_columns(x, is_discrete, levels, edges_q);
if has_overlay
    col_id_overlay = assign_columns(overlay.(param), is_discrete, levels, edges_q);
end

if isempty(col_names)
    col_names = auto_names;
end
n_col = numel(col_names);

% Select Color Map
col = cmapper([], n_col);
if isfield(col.vars, param)
    cmap = col.vars.(param);
else
    cmap = col.vars.default;
end
cols = cmap(2:n_col + 1, :);
if ~isempty(colors)
    cols = colors;
end

%% One figure per value of split_by
if isempty(split_by) || strcmp(split_by, param)
    split_vals = NaN;
    split_names = {''};
else
    split_vals = unique(freezes.(split_by))';
    split_names = arrayfun(@(v) level_name(split_by, v), split_vals, 'uni', 0);
end

fh = gobjects(1, numel(split_vals));

for idx_fig = 1:numel(split_vals)

    split_val = split_vals(idx_fig);

    if isnan(split_val)
        in_fig = true(height(freezes), 1);
    else
        in_fig = freezes.(split_by) == split_val;
    end

    if has_overlay
        if isnan(split_val)
            in_fig_overlay = true(height(overlay), 1);
        else
            in_fig_overlay = overlay.(split_by) == split_val;
        end
    end

    % Stats for each column
    rng(1);
    R = cell(1, n_col);
    R_overlay = cell(1, n_col);

    for idx_col = 1:n_col

        R{idx_col} = column_stats(freezes(in_fig & col_id == idx_col, :), edges, cap, fps, n_boot);
        r = R{idx_col};
        fprintf('%s %s %s: n = %d, flies %d, broke %d, contact %d, cap %d; still frozen at %.1f s %.3f [%.3f, %.3f]\n', ...
            split_names{idx_fig}, param, col_names{idx_col}, r.n, r.n_flies, r.n_broke, r.n_contact, r.n_cap, ...
            cap / fps, r.tail, r.t_lo, r.t_hi);

        if has_overlay
            R_overlay{idx_col} = column_stats(overlay(in_fig_overlay & col_id_overlay == idx_col, :), edges, cap, fps, 0);
            rb = R_overlay{idx_col};
            fprintf('    overlay (%s): n = %d, broke %d, contact %d, cap %d; still frozen at %.1f s %.3f\n', ...
                period_of(overlay), rb.n, rb.n_broke, rb.n_contact, rb.n_cap, cap / fps, rb.tail);
        end
    end

    %% Figure
    if same_axes
        n_ax = 1;
        fig_size = [640 700];
    else
        n_ax = n_col;
        fig_size = [120 + 400 * n_col, 510];
    end

    fh(idx_fig) = figure('Color', 'w', 'Position', [100 100 fig_size]);
    tl = tiledlayout(12, n_ax, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax_dens = gobjects(1, n_ax);
    ax_haz = gobjects(1, n_ax);
    ax_risk = gobjects(1, n_ax);

    for idx_ax = 1:n_ax
        ax_dens(idx_ax) = nexttile(tl, idx_ax, [5 1]);
        ax_haz(idx_ax) = nexttile(tl, 5 * n_ax + idx_ax, [5 1]);
        ax_risk(idx_ax) = nexttile(tl, 10 * n_ax + idx_ax, [2 1]);
    end
    hold([ax_dens, ax_haz, ax_risk], 'on');

    h_level = gobjects(1, n_col);   % For the legend
    y_top = 0;
    haz_lim = [Inf 0];

    for idx_col = 1:n_col

        r = R{idx_col};
        c = cols(idx_col, :);

        % The overlay is grey, or dotted in the colour of its level on shared axes
        if same_axes
            idx_ax = 1;
            c_overlay = c;
            style_overlay = ':';
        else
            idx_ax = idx_col;
            c_overlay = grey;
            style_overlay = '-';
        end

        % Density, with the end bar
        ax = ax_dens(idx_ax);
        h_level(idx_col) = plot(ax, NaN, NaN, 'Color', c, 'LineWidth', 3);

        stairs_band(ax, t_edges, r.dens, r.d_lo, r.d_hi, c);
        stairs_band(ax, tail_x, r.tail / tail_width, r.t_lo / tail_width, r.t_hi / tail_width, c);
        y_top = max([y_top, r.d_hi, r.t_hi / tail_width]);

        % As a title, text inside the axes is hidden by the transparent fill
        ttl = {sprintf('%s, n = %d', col_names{idx_col}, r.n), ...
               sprintf('%.0f%% cut by contact, %.0f%% reach 10.5 s', 100 * r.n_contact / r.n, 100 * r.n_cap / r.n)};

        if has_overlay
            rb = R_overlay{idx_col};

            % Outline only, over the filled bars
            plot(ax, [x_steps(1), x_steps, x_steps(end)], [0, reshape([rb.dens; rb.dens], 1, []), 0], 'Color', c_overlay, 'LineStyle', style_overlay, 'LineWidth', 1.6);
            plot(ax, tail_x([1 1 2 2]), [0 1 1 0] * rb.tail / tail_width, 'Color', c_overlay, 'LineStyle', style_overlay, 'LineWidth', 1.6);
            y_top = max([y_top, rb.dens, rb.tail / tail_width]);
            ttl{end + 1} = sprintf('grey: baseline, n = %d', rb.n); %#ok<AGROW>
        end

        if show_titles && ~same_axes
            title(ax, ttl, 'FontWeight', 'normal', 'FontSize', font_size - 3, 'Color', [0.35 0.35 0.35]);
        end

        % Hazard, only the bins with at least one break
        ax = ax_haz(idx_ax);

        has = r.brk > 0;
        if same_axes
            plot(ax, bin_centres(has), r.haz(has), 'Color', c, 'LineWidth', 1.2);   % Helps following a level
        end
        errorbar(ax, bin_centres(has), r.haz(has), min(r.haz_err(has), 0.999 * r.haz(has)), r.haz_err(has), 'o', ...
            'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 5, 'LineWidth', 1.4, 'CapSize', 0);
        set(ax, 'YScale', 'log');

        % Limits from the rates, not the bars: with one break the bar goes down to ~0
        haz_lim = [min([haz_lim(1), r.haz(has)]), max([haz_lim(2), r.haz(has) + r.haz_err(has)])];

        if has_overlay
            has = rb.brk > 0;
            errorbar(ax, bin_centres(has), rb.haz(has), min(rb.haz_err(has), 0.999 * rb.haz(has)), rb.haz_err(has), 'o', ...
                'Color', c_overlay, 'MarkerFaceColor', 'w', 'MarkerSize', 5, 'LineWidth', 1.2, 'CapSize', 0);
            haz_lim = [min([haz_lim(1), rb.haz(has)]), max([haz_lim(2), rb.haz(has) + rb.haz_err(has)])];
        end

        % Fraction at risk
        ax = ax_risk(idx_ax);

        plot(ax, (0:cap) / fps, r.at_risk, 'Color', c, 'LineWidth', 2);
        if has_overlay
            plot(ax, (0:cap) / fps, rb.at_risk, 'Color', c_overlay, 'LineStyle', style_overlay, 'LineWidth', 1.6);
        end
        ylim(ax, [0 1.02]);
    end

    % Axes
    for idx_ax = 1:n_ax

        for ax = [ax_dens(idx_ax), ax_haz(idx_ax), ax_risk(idx_ax)]
            if log_x
                set(ax, 'XScale', 'log');
            end
            xlim(ax, x_lim);
            apply_generic(ax, 'font_size', font_size, 'tick_length', 0.02, 'line_width', 2, ...
                'xticks', x_ticks);
            xticklabels(ax, x_names);
        end

        xticklabels(ax_dens(idx_ax), {});
        xticklabels(ax_haz(idx_ax), {});

        if idx_ax > 1
            yticklabels(ax_dens(idx_ax), {});
            yticklabels(ax_haz(idx_ax), {});
            yticklabels(ax_risk(idx_ax), {});
        end
    end

    % Same y axis across the columns (link first, linkaxes resets the limits)
    linkaxes(ax_dens, 'y');
    linkaxes(ax_haz, 'y');
    linkaxes(ax_risk, 'y');

    ylim(ax_dens(1), [-0.05, 1.05 * y_top]);
    ylim(ax_haz(1), [haz_lim(1) / 2, haz_lim(2) * 1.3]);

    % Hiding the labels froze each column's ticks, give them the first column's
    for row = {ax_dens, ax_haz, ax_risk}
        ax_row = row{1};
        set(ax_row(2:end), 'YTick', get(ax_row(1), 'YTick'));
    end


    for ax = [ax_dens, ax_haz, ax_risk]
        for v = vline(:)'
            xline(ax, v, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
    end

    ylabel(ax_dens(1), {'Density (1/s)'});
    ylabel(ax_haz(1), 'Hazard (1/s)');
    ylabel(ax_risk(1), 'At Risk');
    xlabel(ax_risk(1), 'Freeze Duration (s)');

    if same_axes
        lgd_names = arrayfun(@(i) sprintf('%s, n = %d', col_names{i}, R{i}.n), 1:n_col, 'uni', 0);
        lgd = legend(ax_dens(1), h_level, lgd_names, 'Location', 'northeast', ...
            'Box', 'off', 'FontSize', font_size - 5, 'AutoUpdate', 'off');
        title(lgd, control_label(param), 'FontWeight', 'normal');
    end

    fig_title = strtrim(sprintf('%s%s   %s', period_label(period), split_names{idx_fig}, control_label(param)));
    if show_titles && ~isempty(fig_title)
        title(tl, fig_title, 'FontSize', font_size);
    end

    %% Export
    if export

        out_dir = fullfile(paths.fig, 'fd_km_density');
        if ~exist(out_dir, 'dir')
            mkdir(out_dir);
        end

        % The loom figures keep their old names, the others say their period
        if strcmp(period, 'loom')
            name = sprintf('fd_km_density_%s', param);
        else
            name = sprintf('fd_km_density_%s_%s', period, param);
        end
        if ~isnan(split_val)
            name = sprintf('%s_%s%g', name, split_by, split_val);
        end
        if has_overlay
            name = sprintf('%s_vs_%s', name, period_of(overlay));
        end
        if same_axes
            name = [name '_same_axes'];
        end
        if log_x
            name = [name '_logx'];
        end
        name = sprintf('%s_mindur%d_ct%d', name, min_dur, contact_threshold);

        exportgraphics(fh(idx_fig), fullfile(out_dir, [name '.png']), 'Resolution', 200);
        exportgraphics(fh(idx_fig), fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
        fprintf('saved %s\n', fullfile(out_dir, name));
    end
end
end

%% Helpers

function R = column_stats(bouts, edges, cap, fps, n_boot)
% Density (with freeze bootstrap), hazard and fraction at risk of one column

durations = round(bouts.durations);
broke = ~logical(bouts.is_censored);
n_freezes = numel(durations);
n_flies = numel(unique(bouts.fly));
bin_widths = diff((edges - 0.5) / fps);
n_bins = numel(bin_widths);

% Kaplan-Meier, S(j + 1) = P(D > j)
S = km_frames(durations, broke, cap, []);
R.dens = (S(edges(1:end-1)) - S(edges(2:end))) ./ bin_widths;
R.tail = S(end);

% Freeze bootstrap: each freeze weighted by how often it was drawn
dens_boot = nan(n_boot, n_bins);
tail_boot = nan(n_boot, 1);

for idx_boot = 1:n_boot
    n_draws = accumarray(randi(n_freezes, n_freezes, 1), 1, [n_freezes 1]);
    S_boot = km_frames(durations, broke, cap, n_draws);
    dens_boot(idx_boot, :) = (S_boot(edges(1:end-1)) - S_boot(edges(2:end))) ./ bin_widths;
    tail_boot(idx_boot) = S_boot(end);
end

if n_boot > 0
    R.d_lo = prctile(dens_boot, 5);
    R.d_hi = prctile(dens_boot, 95);
    R.t_lo = prctile(tail_boot, 5);
    R.t_hi = prctile(tail_boot, 95);
else
    R.d_lo = R.dens;
    R.d_hi = R.dens;
    R.t_lo = R.tail;
    R.t_hi = R.tail;
end

% Hazard: breaks / frozen time at risk in each bin
time_at_risk = zeros(1, n_bins);
n_breaks = zeros(1, n_bins);

for idx_bin = 1:n_bins
    first_frame = edges(idx_bin);
    last_frame = edges(idx_bin + 1) - 1;
    time_at_risk(idx_bin) = sum(max(0, min(durations, last_frame) - first_frame + 1)) / fps;
    n_breaks(idx_bin) = sum(broke & durations >= first_frame & durations <= last_frame);
end

R.haz = n_breaks ./ time_at_risk;
R.haz_err = sqrt(n_breaks) ./ time_at_risk;
R.brk = n_breaks;

R.at_risk = mean(durations >= (0:cap), 1);
R.n = n_freezes;
R.n_flies = n_flies;
R.n_broke = sum(broke);
R.n_contact = sum(bouts.censored_contacts);
R.n_cap = sum(bouts.censored_loom);
end

% ---------------------------------------------------------------------

function S = km_frames(durations, broke, cap, weights)
% Kaplan-Meier on whole frames, S(j + 1) = P(D > j) for j = 0..cap.
% A freeze censored at c is at risk at every frame up to c, c included.
% weights: one per freeze, empty for all 1

durations = min(durations(:), cap);
broke = broke(:);
if isempty(weights)
    weights = ones(size(durations));
end
weights = weights(:);

n_end = accumarray(durations + 1, weights, [cap + 1, 1]);                % Observed times by frame
n_broke = accumarray(durations(broke) + 1, weights(broke), [cap + 1, 1]); % Breaks by frame
n_risk = flipud(cumsum(flipud(n_end)));                                    % Observed time >= j

hazard = zeros(cap + 1, 1);
ok = n_risk > 0;
hazard(ok) = n_broke(ok) ./ n_risk(ok);
S = cumprod(1 - hazard)';
end

% ---------------------------------------------------------------------

function col_id = assign_columns(x, is_discrete, levels, edges_q)
% Column of each bout: its level, or its quantile (lowest and highest open-ended)

if is_discrete
    col_id = nan(size(x));
    for idx_level = 1:numel(levels)
        col_id(x == levels(idx_level)) = idx_level;
    end
else
    col_id = discretize(x, [-Inf, edges_q(2:end-1), Inf]);
end
end

% ---------------------------------------------------------------------

function stairs_band(ax, t_edges, h, lo, hi, col)
% Step line of height h, with the band lo-hi shaded behind it (if there is one)

x = reshape([t_edges(1:end-1); t_edges(2:end)], 1, []);
step = @(v) reshape([v(:)'; v(:)'], 1, []);

if ~isempty(lo) && all(isfinite([lo(:); hi(:)]))
    set(ancestor(ax, 'figure'), 'CurrentAxes', ax);   % fill_between draws on gca
    fill_between(x, step(lo), step(hi), [], 'FaceColor', col, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
end
plot(ax, [x(1), x, x(end)], [0, step(h), 0], 'Color', col, 'LineWidth', 1.8);
end

% ---------------------------------------------------------------------

function s = level_name(param, v)
switch param
    case 'ls'
        names = {'slow loom', 'fast loom'};
        s = names{v + 1};
    case 'late_onset'
        names = {'early onset', 'late onset'};
        s = names{v + 1};
    otherwise
        s = sprintf('%s = %g', strrep(param, '_', ' '), v);
end
end

% ---------------------------------------------------------------------

function bouts = load_bouts(paths, period, min_dur, contact_threshold)
% Loom-evoked freezes or baseline immobility bouts, contact-censored

thresholds = define_thresholds('min_dur', min_dur);
bouts = importdata(fullfile(paths.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, thresholds);

switch period
    case 'loom'
        bouts = loom_evoked_freezes(bouts, 'already_frozen', false, 'min_dur', min_dur, 'contact_threshold', contact_threshold);
    case 'bsl'
        bouts = loom_evoked_bouts(bouts, 'period', 'bsl', 'min_dur', min_dur, 'contact_threshold', contact_threshold);
end
end

% ---------------------------------------------------------------------

function period = period_of(bouts)
u = unique(bouts.period);
if isequal(u, 1)
    period = 'loom';
elseif isequal(u, 0)
    period = 'bsl';
else
    period = 'mixed';
end
end

% ---------------------------------------------------------------------

function s = period_label(period)
% In front of the figure title, nothing for the loom-evoked freezes
switch period
    case 'bsl'
        s = 'baseline   ';
    case 'mixed'
        s = 'baseline and loom   ';
    otherwise
        s = '';
end
end

% ---------------------------------------------------------------------

function s = control_label(param)
switch param
    case 'ls'
        s = '';
    case 'sm_1s'
        s = 'Social motion (1st second)';
    case 'sm_2s'
        s = 'Social motion (1st 2 s)';
    case 'sm'
        s = 'Social motion (freeze)';
    case 'avg_fs_1s'
        s = 'Focal speed (1 s before freeze)';
    case {'nloom', 'ln'}
        s = 'Loom number';
    case 'moving_flies'
        s = 'Moving flies';
    otherwise
        s = strrep(param, '_', ' ');
end
end
