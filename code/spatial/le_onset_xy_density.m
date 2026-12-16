id_code = 'imm3_mob3_pc4';
paths_out = path_generator('folder', 'spatial', 'bouts_id', id_code, 'imfirst', false);
if ~isfolder(paths_out.fig), mkdir(paths_out.fig); end

col = cmapper();
thresholds = define_thresholds;

bouts = importdata(fullfile(paths_out.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, thresholds);

%% Map every fly onto the unit disk of its own arena
% The arena sits at a different place in the camera frame from one recording
% to the next (centres spread over ~10 mm), and its radius in mm differs too
% (~22-26 mm, tracking the position, so likely two rigs or calibrations).
% Pooling mm coordinates smears the wall, so each fly is re-centred on its
% arena and scaled by its radius, both fitted once by build_arena_cache from
% every position of all five flies in the raw files.

arena_file = fullfile(paths_out.cache_path, 'arena_cache.mat');
if ~isfile(arena_file)
    build_arena_cache();
end
arenas = importdata(arena_file);

[G, fly_ids] = findgroups(bouts.fly);
[~, idx_arena] = ismember(fly_ids, arenas.fly);
assert(all(idx_arena > 0), 'Some flies in bouts have no fitted arena.');
centre = [arenas.centre_x(idx_arena), arenas.centre_y(idx_arena)];
radius = arenas.radius(idx_arena);

% The fitted circle runs through the middle of the outermost positions, so
% flies hugging the wall land just past r = 1. Those are pulled back onto the
% wall, so everything lies in [-1, 1]
to_unit = @(xy) xy ./ max(1, hypot(xy(:, 1), xy(:, 2)));

arena_r = 1;

%% Loom-evoked freezes
min_dur = 12; % frames, 0 keeps every le immobility bout
bouts_le = data_parser_new(bouts, 'type', 'immobility', 'period', 'loom', 'window', 'le', 'min_dur', min_dur);

%% Every loom: where the fly was at loom onset, and whether it froze
% Positions are taken on the loom onset frame, not where the freeze starts,
% which can be somewhere else if the fly runs first. A loom is at risk unless
% the fly was already in a freeze of at least 30 frames when it started, the
% same rule as frozen_start, which data_parser_new drops. Looms whose freeze
% data_parser_new dropped as an outlier (social motion, speed) are left out too,
% so freezes and looms are counted over the same set
xy_cache = importdata(fullfile(paths_out.cache_path, 'flyxy_cache.mat'));
loom_cache = importdata(fullfile(paths_out.cache_path, 'loom_cache.mat'));

is_le = bouts.type == 1 & bouts.period == 1 & bouts.le & bouts.durations >= min_dur;
looms = cell(numel(fly_ids), 1);
for k = 1:numel(fly_ids)
    bf = sortrows(bouts(G == k, :), 'onsets');
    looming = loom_cache(fly_ids(k));
    ts = find(diff([0; looming(:)]) == 1);

    % Bouts tile every frame, so repeating over durations gives a per-frame mask
    frozen = repelem(bf.type == 1 & bf.durations >= 30, bf.durations);

    xy = xy_cache(fly_ids(k));
    xy_n = (xy(ts, :) - centre(k, :)) / radius(k);
    froze = ismember(ts, bouts_le.loom_ts(bouts_le.fly == fly_ids(k)));
    dropped = ismember(ts, bouts.loom_ts(G == k & is_le)) & ~froze;

    n = numel(ts);
    looms{k} = table(repmat(k, n, 1), repmat(bf.sloom(1), n, 1), xy_n(:, 1), xy_n(:, 2), ...
        froze, frozen(ts), dropped, 'VariableNames', {'fly_idx', 'sloom', 'x', 'y', 'froze', 'frozen', 'dropped'});
end
clear xy_cache
looms = vertcat(looms{:});

no_xy = isnan(looms.x) | isnan(looms.y);
fprintf('%d looms: %d already frozen, %d with an outlier freeze, %d without a position\n', ...
    height(looms), sum(looms.frozen), sum(looms.dropped & ~looms.frozen), sum(no_xy & ~looms.frozen & ~looms.dropped));
looms = looms(~looms.frozen & ~looms.dropped & ~no_xy, :);
fprintf('%d looms at risk, %d of the %d le freezes\n', height(looms), sum(looms.froze), height(bouts_le));

r_n = hypot(looms.x, looms.y);
fprintf('%.1f%% of loom onsets past the fitted wall, 99.9th percentile at r/R = %.3f\n', ...
    100 * mean(r_n > 1), prctile(r_n, 99.9));
xy_n = to_unit([looms.x, looms.y]);
looms.x = xy_n(:, 1);
looms.y = xy_n(:, 2);
looms.r = min(hypot(looms.x, looms.y), 1); % rounding can leave pulled back points just past 1

%% 2D density of loom onset positions of the looms that evoked a freeze, per loom speed
% Densities are in units of a uniform spread over the arena, so 1 means as
% many per unit area as if the fly could be anywhere with equal probability
bw = 0.04;                               % kernel bandwidth (r/R, ~1 mm)
grid_xy = linspace(-arena_r, arena_r, 151);
dx = grid_xy(2) - grid_xy(1);
[xq, yq] = meshgrid(grid_xy);
outside = hypot(xq, yq) > arena_r;
arena_area = pi * arena_r^2;

% Radial profile: looms per annulus, divided by the annulus area
r_edges = linspace(0, arena_r, 26);
r_centres = (r_edges(1:end-1) + r_edges(2:end)) / 2;

speeds = [25 50];
speed_names = {'Slow loom', 'Fast loom'};
speed_cols = col.vars.sloom([3 5], :);
dens = cell(1, numel(speeds));
dens_r = zeros(numel(speeds), numel(r_centres));
n_bouts = zeros(1, numel(speeds));
n_flies = zeros(1, numel(speeds));

for k = 1:numel(speeds)
    b = looms(looms.sloom == speeds(k) & looms.froze, :);
    n_bouts(k) = height(b);
    n_flies(k) = numel(unique(b.fly_idx));

    f = ksdensity([b.x, b.y], [xq(:), yq(:)], 'Bandwidth', [bw bw]);
    f = reshape(f, size(xq));
    f(outside) = NaN;
    % Renormalise inside the arena, the kernel leaks mass past the wall
    dens{k} = f / (sum(f(:), 'omitnan') * dx^2) * arena_area;

    r = b.r;
    dens_r(k, :) = histcounts(r, r_edges) / n_bouts(k) ./ (pi * diff(r_edges.^2)) * arena_area;

    fprintf('%s (%d): n=%d freezes, %d flies, median r/R=%.2f, within 0.2 R of wall=%.0f%%\n', ...
        speed_names{k}, speeds(k), n_bouts(k), n_flies(k), median(r), 100*mean(r > arena_r - 0.2));
end

dens_max = max(cellfun(@(f) max(f(:)), dens));

%% Freeze probability given the position at loom onset
% Flies sit at the wall most of the time, so the density above mostly tracks
% where they are. Here freezes are divided by all at-risk looms at the same
% place: both are binned on the same grid and smoothed with the same Gaussian.
% Each speed is scaled by its own overall freeze probability, so 1 means no
% spatial preference and the two speeds compare on spatial modulation alone
bw_rate = 0.08;                           % smoothing sigma (r/R, ~2 mm)
min_occ = 0.1;                            % mask bins below this x the mean smoothed loom count
n_boot = 1000;
edges_map = [grid_xy - dx/2, grid_xy(end) + dx/2];
% Equal-area annuli, so the sparse centre gets as much arena as the wall
r_edges_rate = arena_r * sqrt((0:10) / 10);
r_centres_rate = (r_edges_rate(1:end-1) + r_edges_rate(2:end)) / 2;

% Per-fly counts per annulus, for the fly bootstrap
n_r = numel(r_centres_rate);
fly_sloom = splitapply(@(x) x(1), bouts.sloom, G);
bin_r = discretize(looms.r, r_edges_rate);
occ_r = accumarray([looms.fly_idx, bin_r], 1, [numel(fly_ids), n_r]);
onsets_r = accumarray([looms.fly_idx, bin_r], looms.froze, [numel(fly_ids), n_r]);

rate_map = cell(1, numel(speeds));
rate_r = zeros(numel(speeds), n_r);
rate_ci = zeros(2, n_r, numel(speeds));
rng(1)

for k = 1:numel(speeds)
    occ = looms(looms.sloom == speeds(k), :);
    b = occ(occ.froze, :);
    mean_rate = height(b) / height(occ);

    on_s = imgaussfilt(histcounts2(b.y, b.x, edges_map, edges_map), bw_rate / dx);
    occ_s = imgaussfilt(histcounts2(occ.y, occ.x, edges_map, edges_map), bw_rate / dx);
    f = on_s ./ occ_s / mean_rate;
    f(outside | occ_s < min_occ * mean(occ_s(~outside))) = NaN;
    rate_map{k} = f;

    O = onsets_r(fly_sloom == speeds(k), :);
    C = occ_r(fly_sloom == speeds(k), :);
    rate_r(k, :) = sum(O) ./ sum(C) / (sum(O(:)) / sum(C(:)));

    boot = zeros(n_boot, n_r);
    for i = 1:n_boot
        s = randi(size(O, 1), size(O, 1), 1);
        o = sum(O(s, :));
        c = sum(C(s, :));
        boot(i, :) = o ./ c / (sum(o) / sum(c));
    end
    rate_ci(:, :, k) = prctile(boot, [2.5 97.5]);

    fprintf('%s (%d): %.1f%% of %d at-risk looms evoke a freeze\n', ...
        speed_names{k}, speeds(k), 100 * mean_rate, height(occ));
    fprintf('   P(freeze) per annulus, centre to wall:%s\n', sprintf(' %.2f', sum(O) ./ sum(C)));
end

% Diverging scale on log2(rate), symmetric about 1x, saturating the top 1%
rate_lim = ceil(max(cellfun(@(f) prctile(abs(log2(f(:))), 99), rate_map)) * 2) / 2;

%% Plot
fh = figure('color', 'w', 'Position', [100, 100, 1500, 1040]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

theta = linspace(0, 2*pi, 400);
cmap_dens = cbrewer2('Blues', 256);
map_lim = [-1 1] * 1.05 * arena_r;

for k = 1:numel(speeds)
    ax = nexttile;
    hold on

    f = dens{k};
    imagesc(grid_xy, grid_xy, f, 'AlphaData', ~isnan(f))
    colormap(ax, cmap_dens)
    clim(ax, [0 dens_max])
    plot(arena_r * cos(theta), arena_r * sin(theta), 'Color', [.3 .3 .3], 'LineWidth', 1.5)

    axis(ax, 'equal')
    xlim(ax, map_lim)
    ylim(ax, map_lim)
    apply_generic(ax, 'font_size', 20, 'line_width', 2, 'xticks', [-1 0 1], 'yticks', [-1 0 1])
    title(sprintf('%s (%d)\nn = %d freezes, %d flies', speed_names{k}, speeds(k), n_bouts(k), n_flies(k)), ...
        'FontWeight', 'normal', 'FontSize', 20)

    if k == numel(speeds)
        % Shared colour scale for both maps
        cb = colorbar(ax, 'eastoutside');
        cb.FontSize = 16;
        cb.LineWidth = 1.5;
        cb.Label.String = 'Density (\times uniform)';
    end
end

ax = nexttile;
hold on
yline(1, ':', 'Color', [.5 .5 .5], 'LineWidth', 1.5)
lh = gobjects(1, numel(speeds));
for k = 1:numel(speeds)
    lh(k) = plot(r_centres, dens_r(k, :), 'Color', speed_cols(k, :), 'LineWidth', 2.5, ...
        'DisplayName', sprintf('%s (%d)', speed_names{k}, speeds(k)));
end
axis(ax, 'square')
xlim(ax, [0 arena_r])
ylim(ax, [0 1.1 * max(dens_r(:))])
apply_generic(ax, 'font_size', 20, 'line_width', 2)
xlabel('Distance from centre at loom onset (r / R)')
ylabel('Density (\times uniform)')
legend(ax, lh, 'Location', 'northwest', 'Box', 'off', 'FontSize', 16)
title('Radial profile', 'FontWeight', 'normal', 'FontSize', 20)

% Second row: freeze probability given the position at loom onset
cmap_rate = flipud(cbrewer2('RdBu', 256));
rate_ticks = 2 .^ (-floor(rate_lim):floor(rate_lim));

for k = 1:numel(speeds)
    ax = nexttile;
    hold on

    % Grey underlay shows through the masked bins with few looms
    fill(arena_r * cos(theta), arena_r * sin(theta), [.85 .85 .85], 'EdgeColor', 'none')
    f = log2(rate_map{k});
    imagesc(grid_xy, grid_xy, f, 'AlphaData', ~isnan(f))
    colormap(ax, cmap_rate)
    clim(ax, [-1 1] * rate_lim)
    plot(arena_r * cos(theta), arena_r * sin(theta), 'Color', [.3 .3 .3], 'LineWidth', 1.5)

    axis(ax, 'equal')
    xlim(ax, map_lim)
    ylim(ax, map_lim)
    apply_generic(ax, 'font_size', 20, 'line_width', 2, 'xticks', [-1 0 1], 'yticks', [-1 0 1])
    title(sprintf('%s (%d)\nP(freeze | position at loom)', speed_names{k}, speeds(k)), ...
        'FontWeight', 'normal', 'FontSize', 20)

    if k == numel(speeds)
        cb = colorbar(ax, 'eastoutside');
        cb.FontSize = 16;
        cb.LineWidth = 1.5;
        cb.Ticks = log2(rate_ticks);
        cb.TickLabels = compose('%g', rate_ticks);
        cb.Label.String = 'P(freeze) (\times mean)';
    end
end

ax = nexttile;
hold on
yline(1, ':', 'Color', [.5 .5 .5], 'LineWidth', 1.5)
lh = gobjects(1, numel(speeds));
for k = 1:numel(speeds)
    fill([r_centres_rate, fliplr(r_centres_rate)], [rate_ci(1, :, k), fliplr(rate_ci(2, :, k))], ...
        speed_cols(k, :), 'EdgeColor', 'none', 'FaceAlpha', 0.25)
    lh(k) = plot(r_centres_rate, rate_r(k, :), 'Color', speed_cols(k, :), 'LineWidth', 2.5, ...
        'DisplayName', sprintf('%s (%d)', speed_names{k}, speeds(k)));
end
axis(ax, 'square')
xlim(ax, [0 arena_r])
ylim(ax, [0 1.1 * max(rate_ci(:))])
apply_generic(ax, 'font_size', 20, 'line_width', 2)
xlabel('Distance from centre at loom onset (r / R)')
ylabel('P(freeze) (\times mean)')
legend(ax, lh, 'Location', 'northwest', 'Box', 'off', 'FontSize', 16)
title(sprintf('Radial, 95%% CI over flies'), 'FontWeight', 'normal', 'FontSize', 20)

exporter(fh, paths_out, sprintf('le_loom_onset_xy_density_min%d.pdf', min_dur))
