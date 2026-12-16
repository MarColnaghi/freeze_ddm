% Signals around the end of the loom-evoked freezes, for several contact thresholds:
% how much of the rise before the break is neighbours coming close. Each curve
% leaves out the freezes in which the nearest fly came closer than d px, d = 0 keeps
% them all.

clearvars

dataset = 'CS';      % needs sumspeed, sumangle and pixel caches, which only CS has

% No contact censoring here (threshold 0): the thresholds are compared below, on the
% whole freeze. Freezes cut by the end of the loom cycle have no break and are out
[bouts_proc, paths] = load_sm_freezes('folder', 'event_locked', 'dataset', dataset, 'contact_threshold', 0);
bouts_proc = bouts_proc(~bouts_proc.is_censored, :);

delay_after = 90;
at_break = {'type', 'onlyfreeze', 'output_type', 'mat', 'align', 'offset', 'delay_after', delay_after};
signals.pc       = extract_sm_from_bouts(bouts_proc, at_break{:}, 'cache', 'pixel_cache');
signals.sm       = extract_sm_from_bouts(bouts_proc, at_break{:}, 'cache', 'motion_cache');
signals.ss       = extract_sm_from_bouts(bouts_proc, at_break{:}, 'cache', 'sumspeed_cache');
signals.sa       = extract_sm_from_bouts(bouts_proc, at_break{:}, 'cache', 'sumangle_cache');
signals.distance = extract_sm_from_bouts(bouts_proc, at_break{:}, 'cache', 'mindist_cache');

% Closest the nearest fly came during the freeze, the frames after the break left out
closest = min(signals.distance(:, 1:end - delay_after), [], 2);

%% 1. Setup Parameters
% Updated thresholds with 70 included, sorted descending for logical fading
threshold_d = [80, 70, 60, 50, 40, 0]; 
num_thresh = numel(threshold_d);

datasets_str = {'pc', 'sm', 'ss', 'sa', 'distance'};
y_labels = {'Pixel Change', 'Social Motion', 'Social Speed', 'Angular Size', 'Min Dist'};
col = cmapper; 
xlims = [-420 60];

% 2. Initialize Figure
fh = figure('color','w','Position',[100 100 1200 700]); 
tlo = tiledlayout(2, 3 , 'TileSpacing', 'compact', 'Padding', 'compact');

% 3. The Loop
for i = 1:numel(datasets_str)
    ax(i) = nexttile;
    hold on
    leg_h = [];
    
    raw_data = signals.(datasets_str{i});
    
    % Base color for this specific tile
    base_color = col.var.(datasets_str{i});
    
    for j = 1:num_thresh
        curr_d = threshold_d(j);
        
        % 1. Masks
        contact_mask = closest < curr_d;
        total_mask = ~contact_mask;
        current_data = raw_data(total_mask, :);
        
        % 2. Stats
        t = (-size(current_data, 2) + 1 : 1 : 0) + delay_after;
        avg = mean(current_data, 1, 'omitnan');
        sem = std(current_data, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(current_data), 1));
        
        % 3. Calculate Dynamic Color
        % As j increases (d decreases/changes), we move from base_color toward white
        % logic: color = base_color + (1 - base_color) * factor
        % factor 0 = full color, factor 1 = white
        if curr_d == 0
            line_col = [0 0 0]; % Keep d=0 black for contrast
            fade_factor = 0.2;
        else
            % Creates a gradient from dark/saturated to light/faded
            fade_factor = (num_thresh - j) / (num_thresh);
            line_col = base_color + (1 - base_color) * (fade_factor * 0.7);
        end
        
        % 4. Plot Shaded SEM
        fill_x = [t, fliplr(t)];
        fill_y = [avg + sem, fliplr(avg - sem)];
        fill(fill_x, fill_y, line_col, 'EdgeColor', 'none', 'FaceAlpha', 0.15, 'HandleVisibility', 'off');
        
        % 5. Plot Mean Line
        % All lines are now solid ('-'), but distinguished by color intensity
        leg_h(end + 1) = plot(t, avg, 'LineWidth', 2, 'Color', line_col, ...
            'DisplayName', sprintf('d=%d px (%d%%)', curr_d, round(100 * sum(~contact_mask)/numel(contact_mask))));
                
    end
    
    % Formatting
    apply_generic(ax(i), 'font_size', 18, 'tick_length', 0.015, 'line_width', 2, ...
        'xticks', xlims(1):60:xlims(2), 'xlim', xlims);
    
    % "Offset" x-label
    current_ticks = ax(i).XAxis.TickValues;
    labels = arrayfun(@num2str, current_ticks, 'UniformOutput', false);
    labels(current_ticks == 0) = {'Offset'};
    xticklabels(ax(i), labels)
    
    ylabel(y_labels{i})
    xline(0, '--k', 'HandleVisibility', 'off');
    xline(-30, '-.k', 'HandleVisibility', 'off');
    xline(+30, '-.k', 'HandleVisibility', 'off');

    if i == 1
        legend(leg_h, 'Location', 'northwest', 'FontSize', 14, 'Interpreter', 'none');
    end
end

linkaxes(ax, 'x')

export_all(fh, paths, 'signals_multi_threshold')


