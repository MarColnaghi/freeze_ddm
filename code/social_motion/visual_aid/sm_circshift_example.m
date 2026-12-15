%% Social motion circshift control: example rasters
% Same bouts and rows as example_traces.m. Four panels, all onset-aligned:
%   base              SM over the whole window after freeze onset
%   base_focus        window faded, SM during the freeze highlighted
%   base_focus_shift  as base_focus, but the SM inside each freeze is
%                     circularly shifted by a uniform random amount (per row)
%   base_recomposed   the full matrix with the shifted freeze SM put back
clearvars

%% Data (same selection as example_traces.m)
threshold_imm = 3; threshold_mob = 3; threshold_pc = 4; id_code = sprintf('imm%d_mob%d_pc%d', threshold_imm, threshold_mob, threshold_pc);
paths = path_generator('folder', 'social_motion/visual_aid', 'bouts_id', id_code, 'imfirst', false);
bouts = importdata(fullfile(paths.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, define_thresholds);

bouts_proc = data_parser_new(bouts, 'type', 'immobility', 'period', 'loom', 'window', 'le', 'nloom', 2:20, 'min_dur', 30);
bouts_proc = sortrows(bouts_proc, 'sm');
[bouts_proc, ~] = impose_contact_threshold(bouts_proc, 'threshold', 70);
bouts_proc = bouts_proc(~bouts_proc.is_censored, :);

inizio = 0;
fine = 630;
sm_args = {'output_type', 'mat', 'norm_factor', 10, 'cache', 'motion_cache'};
sm_freeze = extract_sm_from_bouts(bouts_proc, 'type', 'onlyfreeze', sm_args{:});
sm_ili = extract_sm_from_bouts(bouts_proc, 'type', 'onsets', 'window', [inizio fine], sm_args{:});

rng(55);
n_trials = 20;
trials = sort(randperm(height(bouts_proc), n_trials));

%% Shuffle and recompose
% Both matrices start at freeze onset, so column j is the same time point in
% each. Shift on the full freeze (so long freezes are shuffled over their
% whole length), then cut/pad to the window width.
t = inizio:fine;
rng(412);
[frz_shuf, shifts] = circshift_nonnan(sm_freeze(trials, :));

ili = sm_ili(trials, :);
frz = fit_width(sm_freeze(trials, :), numel(t));
frz_shuf = fit_width(frz_shuf, numel(t));
recomp = overlay(ili, frz_shuf);

% The window matrix should already hold the freeze SM; if not, the
% recomposed panel is not "same data, freeze shifted".
mismatch = max(abs(overlay(ili, frz) - ili), [], 'all');
if mismatch > 1e-9
    warning('sm_ili and sm_freeze differ inside freezes (max %.3g).', mismatch);
end

%% Figures
clims = [0 1.5];
reds = cbrewer2('Reds', []);
greys = cbrewer2('Greys', []);
fg = @(M) struct('M', M, 'cmap', reds, 'alpha', 1);     % highlighted layer
bg = @(M) struct('M', M, 'cmap', greys, 'alpha', 0.1);  % faded context

panels = {
    'base',             fg(ili)
    'base_focus',       [bg(ili), fg(frz)]
    'base_focus_shift', [bg(ili), fg(frz_shuf)]
    'base_recomposed',  fg(recomp)
    };

for p = 1:size(panels, 1)
    fh = sm_raster(t, panels{p, 2}, clims);
    exporter(fh, paths, [panels{p, 1} '.png'])
    exporter(fh, paths, [panels{p, 1} '.svg'])
end

%% Local functions
function fh = sm_raster(t, layers, clims)
% Draw each layer as a true-colour image on one axes, so every layer keeps
% its own colormap without stacking transparent axes. NaNs are transparent.
fh = figure('color', 'w', 'Position', [100, 100, 500, 300]);
ax = axes(fh, 'Position', [0.1, 0.2, 0.8, 0.7]);
hold(ax, 'on');
n_rows = size(layers(1).M, 1);
for L = layers
    image(ax, t, 1:n_rows, to_rgb(L.M, L.cmap, clims), 'AlphaData', L.alpha * ~isnan(L.M));
end
apply_generic(ax, 'font_size', 24, 'tick_length', 0.015, 'line_width', 2, 'no_y', true, ...
    'xlim', [t(1) t(end)], 'xticks', 0:120:600, 'ylim', [-1 n_rows + 1]);
xticklabels(ax, ax.XTick / 60);
xtickangle(ax, 0);
xlabel(ax, 'Time (s)');
ylabel(ax, 'Freezes');
end

function rgb = to_rgb(M, cmap, clims)
% Map values to colormap rows, saturating outside clims.
idx = round(rescale(M, 1, size(cmap, 1), 'InputMin', clims(1), 'InputMax', clims(2)));
idx(isnan(idx)) = 1;
rgb = reshape(cmap(idx, :), [size(M), 3]);
end

function [M, shifts] = circshift_nonnan(M)
% Circularly shift the non-NaN values of each row by a uniform random amount
% in 0..n-1 (n = non-NaN count of that row). The NaN pattern is unchanged.
shifts = zeros(size(M, 1), 1);
for r = 1:size(M, 1)
    idx = find(~isnan(M(r, :)));
    if numel(idx) < 2, continue; end
    shifts(r) = randi(numel(idx)) - 1;
    M(r, idx) = circshift(M(r, idx), shifts(r));
end
end

function M = fit_width(M, n)
% Truncate or NaN-pad columns to width n.
k = min(size(M, 2), n);
M = [M(:, 1:k), nan(size(M, 1), n - k)];
end

function M = overlay(base, top)
% Replace base with top wherever top is not NaN.
m = ~isnan(top);
M = base;
M(m) = top(m);
end
