% Latency of the loom-evoked freezes against the social motion between the loom and
% the freeze onset. Durations against social motion: experimental_vars/km_by_sm (the
% figure of the paper) and experimental_vars/fd_distr_withparam.
%
% sm_accum runs from the loom to the freeze, so its window is longer for later
% freezes. Read the correlation with that in mind.
%
% The minimum duration matters here. With every immobility bout in the loom-evoked
% window, however short, the median latency is the same whatever the number of moving
% flies (0.47-0.48 s). With freezes of at least 30 frames it goes from 0.50 s with none
% moving to 0.43 s with four.

clearvars; close all; clc;

dataset = 'CS';      % 'CS' or 'LC11', see load_sm_freezes
min_dur = 30;        % frames
[bl, paths] = load_sm_freezes('folder', 'sm_vs_freeze', 'dataset', dataset, 'min_dur', min_dur);
sm_cache = importdata(fullfile(paths.cache_path, 'motion_cache.mat'));

latency_s  = bl.onsets_loomaligned / 60;   % latency from loom onset to freeze onset (s)
conditions = unique(bl.moving_flies)';      % e.g. [0 1 2 3 4]

% Social motion during the accumulation window: loom onset → freeze onset
% This is the evidence the fly accumulates before deciding to freeze.
% Not precomputed in the table, so we extract it from sm_cache here.
sm_accum = NaN(height(bl), 1);
for i = 1:height(bl)
    t_loom   = bl.loom_ts(i);
    t_freeze = bl.onsets(i);
    if t_loom > 0 && t_freeze > t_loom
        sm_fly       = sm_cache(bl.fly(i));
        sm_accum(i)  = mean(sm_fly(t_loom : t_freeze - 1));
    end
end

% ── Figure 1: CDF of latency by condition ────────────────────────────────
col  = cmapper([], 4);
cmap = col.n_mov_flies(conditions + 1, :);
fh_cdf = figure('Color', 'w', 'Position', [100 100 600 450]); hold on
for c = 1:length(conditions)
    lat_c = sort(latency_s(bl.moving_flies == conditions(c)));
    lat_c = lat_c(~isnan(lat_c));
    plot(lat_c, (1:length(lat_c)) / length(lat_c), 'Color', cmap(c,:), 'LineWidth', 1.5)
end
xlabel('Latency to freeze (s)')
ylabel('Cumulative probability')
legend(arrayfun(@(c) sprintf('%d moving', c), conditions, 'UniformOutput', false), 'Location', 'southeast')
title('Freeze latency by condition')
apply_generic(gca, 'font_size', 18)
export_all(fh_cdf, paths, 'latency_cdf_by_moving_flies')

% ── Figure 2: Median latency ± SEM by condition ──────────────────────────
med_lat = NaN(1, length(conditions));
sem_lat = NaN(1, length(conditions));
fh_med = figure('Color', 'w', 'Position', [100 100 600 450]); hold on
for c = 1:length(conditions)
    idx   = bl.moving_flies == conditions(c);
    lat_c = latency_s(idx);
    lat_c = lat_c(~isnan(lat_c));
    med_lat(c) = median(lat_c);
    sem_lat(c) = std(lat_c) / sqrt(length(lat_c));
    scatter(conditions(c) * ones(sum(idx), 1) + 0.08*randn(sum(idx), 1), ...
            latency_s(idx), 8, [0.8 0.8 0.8], 'filled')
end
errorbar(conditions, med_lat, sem_lat, 'ko-', 'LineWidth', 1.5, 'MarkerFaceColor', 'k')
xticks(conditions)
xlabel('Number of moving conspecifics')
ylabel('Median latency to freeze (s)')
apply_generic(gca, 'font_size', 18)
export_all(fh_med, paths, 'latency_median_by_moving_flies')

% ── Figure 3: Social motion (loom→freeze) vs latency ────────────────────
% Core DDM prediction: more accumulation signal → shorter latency
valid = ~isnan(sm_accum) & ~isnan(latency_s);
fh_sm = figure('Color', 'w', 'Position', [100 100 600 450]); hold on
scatter(sm_accum(valid), latency_s(valid), 10, [0.7 0.7 0.7], 'filled')

% Overlay per-condition means to see the group-level trend
for c = 1:length(conditions)
    idx_c = bl.moving_flies == conditions(c) & valid;
    plot(mean(sm_accum(idx_c)), mean(latency_s(idx_c)), 'o', ...
        'MarkerFaceColor', cmap(c,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 10)
end
xlabel('Mean social motion (loom onset \rightarrow freeze onset)')
ylabel('Latency to freeze (s)')
legend(['Individual bouts', arrayfun(@(c) sprintf('%d moving', c), conditions, 'UniformOutput', false)], ...
    'Location', 'northeast')

[r, p] = corr(sm_accum(valid), latency_s(valid), 'Type', 'Spearman');
title(sprintf('Spearman r = %.2f,  p = %.3f  (n = %d bouts)', r, p, sum(valid)))
apply_generic(gca, 'font_size', 18)
export_all(fh_sm, paths, 'latency_vs_sm')

fprintf('\nMedian latency by condition:\n')
for c = 1:length(conditions)
    idx = bl.moving_flies == conditions(c);
    fprintf('  %d moving: %.2f s  (n = %d bouts)\n', conditions(c), median(latency_s(idx), 'omitnan'), sum(idx))
end
fprintf('\nCorrelation sm_accum vs latency: Spearman r = %.3f, p = %.4f\n', r, p)
