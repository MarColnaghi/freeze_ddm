% Histogram of immobility onsets around the loom, one figure per range of freeze
% duration, one tile per loom speed, and one figure with all the ranges side by
% side, a column per range. A real response shows up as a peak that
% sticks out of the flat background of spontaneous onsets, so the figures are
% for judging where the loom-evoked window should sit and how wide it can be
% before it fills with background. The lines are the window under test, set in
% loom_evoked_data. The black outline is the same histogram for the baseline mock
% looms, so what sticks out of it is what the loom added.
%
% frozen_start restricts both periods to the bouts of looms that found the fly
% already frozen (true), to the others (false), or keeps all of them ([]). The
% file names get a _frozen / _notfrozen tag.

dataset = 'DGRP';   % 'CS' or 'LC11', picks the table and the figure folder

[bouts, thresholds, paths_data] = loom_evoked_data('dataset', dataset);

% Freeze duration ranges in frames, both ends included. They sort the bouts by
% how long the freeze really was (duration_raw), not by the time it was observed
% for before a contact. Together they cover every bout loom_evoked_bouts keeps,
% which is at least thresholds.min_dur frames
duration_ranges = [0 11; 12 29; 30 149; 150 479; 480 Inf];

frozen_start = [];

% The default y limits are for all the bouts, a subset needs its own
ylims = [-5 155];
if ~isempty(frozen_start)
    ylims = [];
end

export = false;
separate_figures = true;
combined_figure = true;

% The combined figure's y limits, sized for the full CS table
ylims_all = [-10 710];

% DGRP is plotted one line at a time, each line on its own figures
groups = {[]};
if strcmp(dataset, 'DGRP')
    groups = num2cell(unique(bouts.dgrp))';
end

paths = path_generator('folder', fullfile('loom_evoked','onset_hist', dataset), 'dataset', dataset);

tag = '';
if ~isempty(frozen_start)
    tag = {'_notfrozen', '_frozen'};
end

% The same bouts as the other plots in this folder, contact-censored, for the
% real looms and for the baseline mock looms. All groups are prepared first,
% so their figures can share one y axis.
%
% Preparing them is the slow part (loom_evoked_bouts reloads the caches on every
% call, about 2.5 min per DGRP line), so the result is saved next to bouts.mat
% and reused while bouts.mat, min_dur and the groups are unchanged. Set
% rebuild_prepared = true to force a rebuild, e.g. after changing the contact
% censoring or define_thresholds
min_dur_plot = 3;
rebuild_prepared = false;

group_tags = repmat({''}, numel(groups), 1);
for idx_group = 1:numel(groups)
    if ~isempty(groups{idx_group})
        group_tags{idx_group} = sprintf('_DGRP%d', groups{idx_group});
    end
end

bouts_info = dir(fullfile(paths_data.dataset, 'bouts.mat'));
prepared_file = fullfile(paths_data.dataset, sprintf('onset_hist_prepared_mindur%d.mat', min_dur_plot));
prepared_key = struct('bouts_datenum', bouts_info.datenum, 'min_dur', min_dur_plot, 'groups', {groups});

use_prepared = false;
if ~rebuild_prepared && isfile(prepared_file)
    saved = load(prepared_file, 'prepared_key');
    use_prepared = isequal(saved.prepared_key, prepared_key);
end

if use_prepared
    fprintf('Using the prepared bouts in %s\n', prepared_file)
    load(prepared_file, 'procs', 'baselines')
else
    procs = cell(numel(groups), 1);
    baselines = cell(numel(groups), 1);
    for idx_group = 1:numel(groups)
        bouts_group = bouts;
        if ~isempty(groups{idx_group})
            bouts_group = bouts(bouts.dgrp == groups{idx_group}, :);
            fprintf('DGRP%d: %d flies\n', groups{idx_group}, numel(unique(bouts_group.fly)))
        end
        procs{idx_group} = loom_evoked_bouts(bouts_group, 'min_dur', min_dur_plot);
        baselines{idx_group} = loom_evoked_bouts(bouts_group, 'period', 'bsl', 'min_dur', min_dur_plot);
    end
    save(prepared_file, 'procs', 'baselines', 'prepared_key', '-v7.3')
    fprintf('Saved the prepared bouts to %s\n', prepared_file)
end

% The limits above are sized for the whole CS table. A DGRP line has fewer
% flies, so DGRP gets one limit of its own, the highest bin of any line, any
% duration range, loom or baseline, within the plotted onsets (le_threshold_plot
% shows -10 to 70 frames, in 1-frame bins). The separate and the combined
% figures use it alike
if strcmp(dataset, 'DGRP')
    edges = -100.5:1:500.5;
    shown = edges(1:end-1) + 0.5 >= -10 & edges(1:end-1) + 0.5 <= 70;
    max_count = 0;
    for idx_group = 1:numel(groups)
        for tbl = {procs{idx_group}, baselines{idx_group}}
            b = tbl{1};
            for idx_range = 1:size(duration_ranges, 1)
                sel = b.durations >= duration_ranges(idx_range, 1) & b.durations < duration_ranges(idx_range, 2);
                if ~isempty(frozen_start)
                    sel = sel & logical(b.frozen_start) == logical(frozen_start);
                end
                for s = unique(b.sloom)'
                    counts = histcounts(b.onsets_loomwin(sel & b.sloom == s), edges);
                    max_count = max(max_count, max(counts(shown)));
                end
            end
        end
    end
    y_top = ceil(max_count * 1.05 / 10) * 10;
    ylims = [-0.02 * y_top, y_top];
    ylims_all = ylims;
    fprintf('Shared y limits for every DGRP line and tile: [%g %g]\n', ylims)
end

for idx_group = 1:numel(groups)

    group_tag = group_tags{idx_group};
    bouts_proc = procs{idx_group};
    bouts_baseline = baselines{idx_group};

    if separate_figures
        for idx_range = 1:size(duration_ranges, 1)
            le_threshold_plot(bouts_proc, thresholds, duration_ranges(idx_range, :), bouts_baseline, 'durations', 'frozen_start', frozen_start, 'ylim', ylims);
            set(gcf, 'Name', sprintf('onset_hist_duration%s%s_%d_%g', group_tag, tag, duration_ranges(idx_range, 1), duration_ranges(idx_range, 2)))

            if export
                exporter(gcf, paths, sprintf('onset_hist_duration%s%s_%d_%g.png', group_tag, tag, duration_ranges(idx_range, 1), duration_ranges(idx_range, 2)))
            end
        end
    end

    if combined_figure
        % A column per range, each holding the two loom speeds. The legend and the
        % y tick labels are only drawn on the first column, the y axis is shared
        fh = figure('color','w','Position',[100, 100, 1800, 500], 'Name', ['onset_hist_duration', group_tag, tag, '_all']);
        tl_all = tiledlayout(fh, 1, size(duration_ranges, 1), 'TileSpacing', 'compact', 'Padding', 'compact');

        for idx_range = 1:size(duration_ranges, 1)
            tl = le_threshold_plot(bouts_proc, thresholds, duration_ranges(idx_range, :), bouts_baseline, 'durations', ...
                'frozen_start', frozen_start, 'ylim', ylims_all, 'parent', tl_all, 'font_size', 20, 'legend', idx_range == 1, 'yaxis', idx_range == 1 );
            tl.Layout.Tile = idx_range;

            if idx_range == 1
               ylabel('Count')
            end
        end
        xlabel(tl_all, 'Immobility Onsets (frames)', 'FontSize', 18, 'FontName', 'Helvetica-Light')
        % With automatic limits each range would get its own, so the columns
        % are linked to keep the shared y axis true
        if isempty(ylims_all)
            linkaxes(findobj(fh, 'Type', 'axes'), 'y')
        end
        if ~isempty(group_tag)
            title(tl_all, group_tag(2:end), 'FontSize', 20, 'FontName', 'Helvetica-Light')
        end

        if export
            exporter(fh, paths, ['onset_hist_duration', group_tag, tag, '_all.pdf'])
            exporter(fh, paths, ['onset_hist_duration', group_tag, tag, '_all.svg'])

        end
    end
end
