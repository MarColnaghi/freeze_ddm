function fh = freeze_break_sm_by_param(varargin)
% Social motion the focal fly experiences, aligned to the moment it breaks its
% freeze (t = 0, the first frame after the freeze), split by the levels of a
% control variable: one mean curve with a SEM band for each level, as
% fd_distr_withparam_new does for the freeze duration.
%
%   fh = freeze_break_sm_by_param('bouts', bouts_proc, 'params', {'all', 'ls', 'moving_flies'})
%   fh = freeze_break_sm_by_param('bouts', bouts_proc, 'event', 'contact')
%
% bouts is the table of loom_evoked_freezes, whose contact censoring
% (impose_contact_threshold) is already applied. By default only the freezes that
% ended by themselves (not is_censored) have a break to align to, so those are the
% ones averaged. 'event' picks the censored freezes instead and aligns them to the
% moment they were cut. Levels are those of fd_distr_withparam_new: the quantile edges are taken on
% the whole table, censored freezes included, so Q1-Q4 are the same freezes as in
% the duration figures.
%
% The signal is read once, after the censoring and only for the freezes that are
% kept, which keeps the matrix at the width of the longest kept freeze.
%
% Options
%   event              'break'  what t = 0 is, and which freezes are averaged
%                               'break'    freezes that ended by themselves, at the break
%                               'contact'  freezes cut by a contact (censored_contacts),
%                                          at the first frame the nearest fly is closer
%                                          than contact_threshold
%                               'nextloom'  freezes still going at the end of the loom
%                                          cycle (censored_loom), at the cap. Freezes
%                                          cut by the end of the recording are in none
%                               The signal is the same as for the break, only the
%                               freezes and the moment change
%   params             {'all'}  columns of bouts to split by, one figure each. 'all'
%                               is a single curve with no split
%   sloom_to_plot      'all'    'all', 'slow', 'fast' or the ls value, one tile per
%                               loom speed unless the parameter is ls itself
%   split_sloom        true     false pools the loom speeds in one tile (the speeds
%                               left by sloom_to_plot)
%   error              'freeze' 'freeze' treats every freeze as independent (the band is
%                               then too narrow: a fly contributes several freezes),
%                               'fly' takes the median of the freezes of a fly first and
%                               the SEM over flies
%   delay_after        90       frames of signal kept after the break
%   xlims_s            [-6 1.5] seconds around the break
%   min_n              0        a lag is drawn when at least this many flies (freezes
%                               for error 'freeze') contribute to it
%   ylims              []       y limits of every tile, [0 1.5] when empty
%   norm_factor        10       social motion is divided by it, as in the other figures
%   mask_post_contact  false    true: the signal after the break is dropped from the first
%                               frame the nearest fly is closer than
%                               contact_threshold. The contact censoring only looks
%                               at the freeze, and a contact spikes the signal
%   contact_threshold  []       taken from the table (impose_contact_threshold
%                               writes it) and 70 if it is not there
%   show_all           false    true adds, in every tile, a dashed grey curve pooling
%                               all the freezes of the tile across the levels (same
%                               error and min_n). Ignored for params 'all'
%   cache              'motion_cache'  the signal, e.g. 'sumspeed_cache', 'sumangle_cache'
%   export, paths               as in fd_distr_withparam_new

opt = inputParser;
addParameter(opt, 'bouts', []);
addParameter(opt, 'event', 'break', @(x) ismember(x, {'break', 'contact', 'nextloom'}));
addParameter(opt, 'params', {'all'});
addParameter(opt, 'export', false);
addParameter(opt, 'paths', 'social_motion/event_locked');
addParameter(opt, 'sloom_to_plot', 'all');
addParameter(opt, 'split_sloom', true);
addParameter(opt, 'error', 'freeze', @(x) ismember(x, {'fly', 'freeze'}));
addParameter(opt, 'delay_after', 90);
addParameter(opt, 'xlims_s', [-6 1.5]);
addParameter(opt, 'min_n', 0);
addParameter(opt, 'ylims', []);
addParameter(opt, 'norm_factor', 10);
addParameter(opt, 'mask_post_contact', false);
addParameter(opt, 'contact_threshold', []);
addParameter(opt, 'show_all', false);
addParameter(opt, 'cache', 'motion_cache');
parse(opt, varargin{:});

all_bouts         = opt.Results.bouts;
event             = opt.Results.event;
params            = opt.Results.params;
export            = opt.Results.export;
paths             = opt.Results.paths;
sloom_to_plot     = opt.Results.sloom_to_plot;
split_sloom       = opt.Results.split_sloom;
by_fly            = strcmp(opt.Results.error, 'fly');
delay_after       = opt.Results.delay_after;
xlims_s           = opt.Results.xlims_s;
min_n             = opt.Results.min_n;
ylims             = opt.Results.ylims;
norm_factor       = opt.Results.norm_factor;
mask_post_contact = opt.Results.mask_post_contact;
contact_threshold = opt.Results.contact_threshold;
show_all          = opt.Results.show_all;
cache             = opt.Results.cache;

camera_fps = 60;

if ~ismember('is_censored', all_bouts.Properties.VariableNames)
    error('bouts has no is_censored: pass the table of loom_evoked_freezes');
end
if isempty(contact_threshold)
    contact_threshold = 70;
    ud = all_bouts.Properties.UserData;
    if isstruct(ud) && isfield(ud, 'contact_threshold')
        contact_threshold = ud.contact_threshold;
    end
end

%% ===================== Event-aligned signal =====================
% Right-aligned: each row is a freeze, the last columns sit at its end (the break,
% the contact or the cap) plus delay_after, NaNs pad the front of the shorter ones
switch event
    case 'break',   keep = ~all_bouts.is_censored;
    case 'contact', keep = logical(all_bouts.censored_contacts);
    case 'nextloom', keep = logical(all_bouts.censored_loom);
    case 'all', keep = ones(1, height(all_bouts));
end
freezes = all_bouts(keep, :);
event_label = struct('break', 't_{break}', 'contact', 't_{c}', 'nextloom', 't_{c}').(event);

% A contact is the event itself, so the signal after it is left alone
if strcmp(event, 'contact')
    mask_post_contact = false;
end

sm = extract_sm_from_bouts(freezes, 'type', 'onlyfreeze', 'output_type', 'mat', ...
    'align', 'offset', 'delay_after', delay_after, 'norm_factor', norm_factor, ...
    'cache', cache);

% The last column is frame ends - 1 + delay_after, and ends is the first frame after
% the freeze, which is t = 0
t_frames = (-size(sm, 2) + 1 : 0) + delay_after - 1;
t_s = t_frames / camera_fps;

if mask_post_contact
    dist = extract_sm_from_bouts(freezes, 'type', 'onlyfreeze', 'output_type', 'mat', ...
        'align', 'offset', 'delay_after', delay_after, 'cache', 'mindist_cache');
    contact_after = (dist < contact_threshold) & (t_frames >= 0);
    sm(cumsum(contact_after, 2) > 0) = NaN;
    fprintf('%d of %d freezes touched within %.1f s of the end, their signal is dropped from then on\n', ...
        sum(any(contact_after, 2)), height(freezes), delay_after / camera_fps);
end

%% ===================== Loom speeds =====================
all_sloom = unique(all_bouts.ls)';
switch sloom_to_plot
    case 'all',  sloom_vals = all_sloom;
    case 'slow', sloom_vals = min(all_sloom);
    case 'fast', sloom_vals = max(all_sloom);
    otherwise,   sloom_vals = sloom_to_plot;
end

%% ===================== One figure per parameter =====================
for idx_param = params
    param = idx_param{1};
    is_ls_param = strcmp(param, 'ls');

    if strcmp(param, 'all')
        num_levels = 1;
        level = ones(height(freezes), 1);
        col = cmapper();
        cmap = repmat(col.var.sm, 2, 1);
        labels = {'All freezes'};
    else
        [num_levels, edges] = param_settings(param, all_bouts);
        level = discretize(freezes.(param), edges);
        col = cmapper([], num_levels);
        cmap = get_var_cmap(col, param);
        labels = level_labels(param, num_levels, all_bouts);
    end

    % ls itself is the split, so its two levels share one tile, and 'all' pools the speeds
    if is_ls_param || strcmp(param, 'all') || ~split_sloom
        panels = {sloom_vals};
    else
        panels = num2cell(sloom_vals);
    end
    n_panels = numel(panels);


    fh = figure('Color', 'w', 'Position', [100 100 150 + 420 * n_panels 350]);
    tl = tiledlayout(1, n_panels, 'TileSpacing', 'compact', 'Padding', 'compact');
    axes_drawn = gobjects(1, n_panels);

    for idx_panel = 1:n_panels
        ax = nexttile; hold(ax, 'on');
        axes_drawn(idx_panel) = ax;
        in_panel = ismember(freezes.ls, panels{idx_panel});

        h = gobjects(1, num_levels);
        entries = cell(1, num_levels);

        % Grand average of the tile: every freeze that falls in one of the levels,
        % pooled. Its band sits under the level curves, its dashed line over them
        h_all = gobjects(0);
        if show_all && ~strcmp(param, 'all')
            rows = in_panel & ~isnan(level);
            [avg, sem, n] = event_curve(sm(rows, :), freezes.fly(rows), by_fly);
            valid = n >= min_n & t_s >= xlims_s(1) & t_s <= xlims_s(2);
            if any(valid)
                c = [0.15 0.15 0.15];
                fill(ax, [t_s(valid), fliplr(t_s(valid))], [avg(valid) + sem(valid), fliplr(avg(valid) - sem(valid))], c, ...
                    'EdgeColor', 'none', 'FaceAlpha', 0.15, 'HandleVisibility', 'off');
                h_all = plot(ax, t_s(valid), avg(valid), '-', 'LineWidth', 3, 'Color', c);
                entry_all = sprintf('pooled (n = %d)', sum(rows));
            end
        end

        for q = 1:num_levels
            rows = in_panel & level == q;
            if ~any(rows), continue, end

            [avg, sem, n] = event_curve(sm(rows, :), freezes.fly(rows), by_fly);

            % Only the lags that enough flies reach, which cuts the noisy deep past
            valid = n >= min_n & t_s >= xlims_s(1) & t_s <= xlims_s(2);
            if ~any(valid), continue, end

            c = cmap(1 + q, :);
            fill(ax, [t_s(valid), fliplr(t_s(valid))], [avg(valid) + sem(valid), fliplr(avg(valid) - sem(valid))], c, ...
                'EdgeColor', 'none', 'FaceAlpha', 0.2, 'HandleVisibility', 'off');
            h(q) = plot(ax, t_s(valid), avg(valid), 'LineWidth', 3, 'Color', [c 0.9]);
            entries{q} = sprintf('%s (n = %d)', labels{q}, sum(rows));
        end
        if isgraphics(h_all), uistack(h_all, 'top'); end

        xline(ax, 0, '--k', 'LineWidth', 1.5, 'HandleVisibility', 'off');

        drawn = isgraphics(h);
        leg_h = h(drawn); leg_txt = entries(drawn);
        if isgraphics(h_all)
            leg_h = [leg_h, h_all]; leg_txt = [leg_txt, {entry_all}];
        end
        if ~isempty(leg_h)
            legend(ax, leg_h, leg_txt, 'Location', 'northwest', 'Box', 'off', 'FontSize', 18);
        end

        if n_panels > 1
            if panels{idx_panel} == 0, txt = 'Slow Loom'; else, txt = 'Fast Loom'; end
            title(ax, txt, 'FontWeight', 'normal', 'FontSize', 18)
        end
        if idx_panel == 1
            ylabel(ax, 'Social motion')
        end
    end

    % Same limits, ticks and styling on every tile. The labels go on after the tick
    % positions, so that "Break" (or Contact, Horizon) sits at 0
    ylims_use = ylims;
    if isempty(ylims_use), ylims_use = [0 1.5]; end
    ticks = ceil(xlims_s(1)) : 2 : floor(xlims_s(2));
    tick_labels = arrayfun(@num2str, ticks, 'UniformOutput', false);
    tick_labels(ticks == 0) = {event_label};
    for ax_i = axes_drawn
        apply_generic(ax_i, 'font_size', 24, 'tick_length', 0.02, 'line_width', 2.5, ...
            'xlims', xlims_s, 'xticks', ticks, 'ylims', ylims_use);
        xticklabels(ax_i, tick_labels)
    end
    xlabel(tl, 'Time (s)', 'FontSize', 24)
    if n_panels > 1
        linkaxes(axes_drawn, 'xy')
    end

    xtickangle(0)
    if export
        suffix = '';
        if ~strcmp(event, 'break'), suffix = ['_' event]; end
        export_all(fh, paths, sprintf('freeze_break_sm_%s%s', param, suffix))
    end
end
end


%% =====================================================================
%% ============================ HELPERS ================================
%% =====================================================================
% The levels of a parameter, as in fd_distr_withparam_new, so that the same
% quantiles and colours come out

% Mean and SEM at every lag. With by_fly the freezes of a fly are collapsed to their
% median first, and n counts flies; otherwise n counts freezes
function [avg, sem, n] = event_curve(M, fly, by_fly)
if by_fly
    [~, ~, g] = unique(fly);
    M = splitapply(@(x) median(x, 1, 'omitnan'), M, g);
end
n = sum(~isnan(M), 1);
avg = mean(M, 1, 'omitnan');
sem = std(M, 0, 1, 'omitnan') ./ sqrt(n);
end

function [nq, thresholds] = param_settings(param, T)
switch param
    case {'nloom', 'ln'}
        nq = 4; thresholds = 0.5:5:20.5;
        if strcmp(param, 'ln'), thresholds = thresholds / 10; end
    case {'ls', 'jump_start', 'late_onset'}
        nq = 2; thresholds = -0.5:1:1.5;
    case 'moving_flies'
        nq = 5; thresholds = -0.5:1:5.5;
    otherwise
        nq = 4;
        thresholds = quantile(T.(param), linspace(0, 1, nq + 1));
end
end

function cmap = get_var_cmap(col, varname)
if isfield(col.vars, varname)
    cmap = col.vars.(varname);
else
    cmap = col.vars.default;
end
end

function labels = level_labels(param, nq, T)
switch param
    case {'nloom', 'ln'}
        labels = {sprintf('%d–5', max(1, min(T.nloom))), '6–10', '11–15', '16–20'};
    case 'ls'
        labels = {'Slow', 'Fast'};
    case 'late_onset'
        labels = {'Early', 'Late'};
    case 'moving_flies'
        labels = arrayfun(@(x) sprintf('%d moving', x), 0:nq-1, 'UniformOutput', false);
    otherwise
        labels = arrayfun(@(x) ['Q' num2str(x)], 1:nq, 'UniformOutput', false);
end
end
