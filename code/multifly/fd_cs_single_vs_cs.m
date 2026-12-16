% Loom-evoked freeze durations of lone flies (CS_single) against CS, with one curve
% per number of moving flies around the focal fly, and the lone females of MF (groups
% of 1, fast loom only). One panel per loom speed.
%
% Kaplan-Meier of the freezes of load_sm_freezes: at least min_dur frames, looms
% 2-20, fly not already frozen, cut at the first contact (a lone fly has none) and
% at the end of the loom cycle. CS with 0 moving flies still has 4 immobile flies.
% The band is the pointwise 95% CI of the lone flies, from resampling flies.

min_dur = 30;
fps = 60;
cap_s = 10.5;
n_boot = 1000;
rng(1)

f_one = load_sm_freezes('dataset', 'CS_single', 'min_dur', min_dur);
f_cs = load_sm_freezes('dataset', 'CS', 'min_dur', min_dur);
f_mf = load_sm_freezes('dataset', 'MF', 'min_dur', min_dur);
f_mf = f_mf(f_mf.moving_flies == 0 & f_mf.sex == 1, :);
paths = path_generator('folder', fullfile('multifly', 'cs_single_vs_cs'));

moving_cmap = cmapper([], 5).vars.moving_flies(2:end, :);
speeds = [25 50];
speed_names = {'Slow loom', 'Fast loom'};
grid_s = linspace(min_dur / fps, cap_s, 300);

fh = figure('Color', 'w', 'Position', [100 100 1150 520]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
rows = {};
for idx_s = 1:2
    nexttile; hold on
    one = f_one(f_one.sloom == speeds(idx_s), :);

    % Fly bootstrap of the lone flies
    flies = unique(one.fly);
    rows_of = arrayfun(@(q) find(one.fly == q), flies, 'UniformOutput', false);
    boot = nan(n_boot, numel(grid_s));
    for k = 1:n_boot
        r = vertcat(rows_of{randi(numel(flies), numel(flies), 1)});
        boot(k, :) = km_on_grid(one.durations(r) / fps, one.is_censored(r), grid_s);
    end
    ci = prctile(boot, [2.5 97.5]);
    fill([grid_s fliplr(grid_s)], [ci(1, :) fliplr(ci(2, :))], 'k', 'FaceAlpha', 0.12, 'EdgeColor', 'none');

    has_mf = any(f_mf.sloom == speeds(idx_s));
    h = gobjects(1, 6 + has_mf); names = cell(1, 6 + has_mf);
    for g = 0:5 + has_mf   % 0-4 moving flies in CS, then the lone flies on top
        if g < 5
            f = f_cs(f_cs.sloom == speeds(idx_s) & f_cs.moving_flies == g, :);
            col = moving_cmap(g + 1, :); lw = 2; ls = '-'; label = sprintf('CS, %d moving', g);
        elseif g == 5
            f = one; col = [0 0 0]; lw = 3; ls = '-'; label = 'CS single (alone)';
        else
            f = f_mf(f_mf.sloom == speeds(idx_s), :);
            col = [0.75 0.10 0.35]; lw = 3; ls = '-.'; label = 'MF single female (alone)';
        end
        t = f.durations / fps;
        [F, x] = ecdf(t, 'Censoring', f.is_censored);
        F_end = F(end);
        h(g + 1) = stairs([x; cap_s], [F; F_end], ls, 'Color', col, 'LineWidth', lw);
        names{g + 1} = sprintf('%s (n = %d)', label, height(f));
        med = x(find(F >= 0.5, 1)); if isempty(med), med = NaN; end
        rows(end + 1, :) = {speeds(idx_s), label, height(f), numel(unique(f.fly)), med, ...
            F(find(x <= 2, 1, 'last')), F(find(x <= 6, 1, 'last')), mean(f.is_censored), mean(f.censored_contacts)}; %#ok<SAGROW>
    end
    xlabel('Freeze duration (s)'); ylabel('Fraction of freezes ended')
    apply_generic(gca, 'xlim', [0 cap_s], 'ylim', [0 1])
    title(speed_names{idx_s}, 'FontWeight', 'normal')
    order = [6:numel(h) 1:5];
    legend(h(order), names(order), 'Location', 'northwest', 'Box', 'off', 'FontSize', 11)
end

summary = cell2table(rows, 'VariableNames', {'sloom', 'group', 'freezes', 'flies', 'median_s', ...
    'ended_by_2s', 'ended_by_6s', 'frac_censored', 'frac_contact'});
disp(summary)

% CS_single against every CS group and the MF lone females: Cox HR of ending the
% freeze (>1, the group ends its freezes sooner), with fly-bootstrap CI
fprintf('HR of freeze end, group vs CS single\n')
for s = speeds
    one = f_one(f_one.sloom == s, :);
    for g = 0:5
        if g < 5
            f = f_cs(f_cs.sloom == s & f_cs.moving_flies == g, :); label = sprintf('CS, %d moving', g);
        else
            f = f_mf(f_mf.sloom == s, :); label = 'MF single female';
        end
        if isempty(f), continue, end
        t = [one.durations; f.durations] / fps;
        c = [one.is_censored; f.is_censored];
        grp = [zeros(height(one), 1); ones(height(f), 1)];
        fly = findgroups([one.fly; f.fly + 1e5]);
        rows_of = accumarray(fly, (1:numel(fly))', [], @(v) {v});
        is_group = accumarray(fly, grp, [], @max) == 1;
        a = rows_of(~is_group); b = rows_of(is_group);
        hr = nan(n_boot, 1);
        for k = 1:n_boot
            r = [vertcat(a{randi(numel(a), numel(a), 1)}); vertcat(b{randi(numel(b), numel(b), 1)})];
            hr(k) = exp(coxphfit(grp(r), t(r), 'Censoring', c(r)));
        end
        fprintf('  %d cm, %s: %.2f [%.2f %.2f]\n', s, label, exp(coxphfit(grp, t, 'Censoring', c)), prctile(hr, [2.5 97.5]));
    end
end

export_all(fh, paths, sprintf('fd_cs_single_vs_cs_md%d', min_dur), {'pdf', 'png'})
writetable(summary, fullfile(paths.fig, sprintf('summary_md%d.csv', min_dur)))

function v = km_on_grid(t, c, grid_s)
% Kaplan-Meier cumulative distribution read at the times of grid_s
[F, x] = ecdf(t, 'Censoring', c);
[x, keep] = unique(x, 'last');
v = interp1([0; x; 1e3], [0; F(keep); F(end)], grid_s, 'previous');
end
