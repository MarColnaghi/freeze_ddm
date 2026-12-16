% Loom-evoked freeze durations of a fly with no moving flies around it, in three
% experiments: MF lone females (group of 1, sex F), CS with 0 moving flies (4 immobile
% ones) and CS_single (alone, both loom speeds).
%
% MF only has the fast loom (sloom 50), so the matched comparison is against CS
% fast loom; CS slow loom is drawn for reference. Same pipeline for both:
% loom_evoked_freezes with already_frozen true and looms 2-20, contact-censored at
% contact_threshold px (a lone MF fly has no neighbour, dist_min NaN, so it is never
% cut; in CS the immobile flies can be touched). Run at the whole distribution
% (min_dur 4) and at the DDM fitting set (min_dur 30).
%
% Flies are the unit of resampling: the HR, the differences in median and RMST, and
% those in freezing probability get fly-bootstrap CIs, for every pair in `pairs`.
%
% p(frz) is the freezes per loom over looms 2-20. p(frz|free) counts only the looms
% that did not find the fly already in an immobility bout of 30 frames or more, and
% frozen% is the share of looms that did.

id_code = 'imm3_mob3_pc4';
contact_threshold = 70;
min_durs = [4 30];
fps = 60;
cap_s = 10.5;     % obs_cap 630 frames
n_boot = 500;
rng(1)

p_cs = path_generator('folder', fullfile('multifly', 'mf_vs_cs_alone'), 'bouts_id', id_code, ...
    'imfirst', false, 'dataset', 'CS');
p_mf = path_generator('bouts_id', id_code, 'imfirst', false, 'dataset', 'MF');
p_si = path_generator('bouts_id', id_code, 'imfirst', false, 'dataset', 'CS_single');

for md = min_durs
    thresholds = define_thresholds('min_dur', md);

    b_cs = bouts_formatting(importdata(fullfile(p_cs.dataset, 'bouts.mat')), thresholds);
    b_mf = bouts_formatting(importdata(fullfile(p_mf.dataset, 'bouts.mat')), thresholds);
    b_si = bouts_formatting(importdata(fullfile(p_si.dataset, 'bouts.mat')), thresholds);
    b_cs = b_cs(b_cs.moving_flies == 0, :);
    b_mf = b_mf(b_mf.moving_flies == 0 & b_mf.sex == 1, :);

    f_cs = loom_evoked_freezes(b_cs, 'already_frozen', true, 'min_dur', md, 'contact_threshold', contact_threshold);
    f_mf = loom_evoked_freezes(b_mf, 'already_frozen', true, 'min_dur', md, 'contact_threshold', contact_threshold);
    f_si = loom_evoked_freezes(b_si, 'already_frozen', true, 'min_dur', md, 'contact_threshold', contact_threshold);
    % Flies that are in the analysis (after the baseline-freezing exclusion), for
    % the per-loom freezing probability
    a_cs = loom_evoked_bouts(b_cs, 'min_dur', md, 'contact_threshold', contact_threshold);
    a_mf = loom_evoked_bouts(b_mf, 'min_dur', md, 'contact_threshold', contact_threshold);
    a_si = loom_evoked_bouts(b_si, 'min_dur', md, 'contact_threshold', contact_threshold);

    G = struct();
    G(1).name = 'MF lone female (fast)'; G(1).f = f_mf;                  G(1).a = a_mf;                  G(1).col = [0.80 0.25 0.20];
    G(2).name = 'CS 0 moving (fast)';    G(2).f = f_cs(f_cs.sloom == 50, :); G(2).a = a_cs(a_cs.sloom == 50, :); G(2).col = [0.15 0.35 0.70];
    G(3).name = 'CS 0 moving (slow)';    G(3).f = f_cs(f_cs.sloom == 25, :); G(3).a = a_cs(a_cs.sloom == 25, :); G(3).col = [0.55 0.55 0.55];
    G(4).name = 'CS single (fast)';      G(4).f = f_si(f_si.sloom == 50, :); G(4).a = a_si(a_si.sloom == 50, :); G(4).col = [0 0 0];
    G(5).name = 'CS single (slow)';      G(5).f = f_si(f_si.sloom == 25, :); G(5).a = a_si(a_si.sloom == 25, :); G(5).col = [0 0 0];
    G(1).b = b_mf; G(2).b = b_cs; G(3).b = b_cs; G(4).b = b_si; G(5).b = b_si;
    styles = {'-', '-', '--', '-', '--'};
    draw_order = [3 5 2 1 4];
    pairs = [1 2; 4 2; 1 4; 5 3];

    fprintf('\n===== min_dur %d frames, contact %d px =====\n', md, contact_threshold);
    fprintf('%-24s %6s %6s %8s %11s %8s %8s %8s %8s %8s %9s %9s\n', 'group', 'flies', 'frz', 'p(frz)', 'p(frz|free)', 'frozen%', 'cens%', 'contact%', 'median', 'RMST', 'P(>2s)', 'P(>6s)');
    for g = 1:numel(G)
        f = G(g).f;
        t = f.durations / fps; c = f.is_censored;
        [S, x] = ecdf(t, 'Censoring', c, 'Function', 'survivor');
        G(g).S = S; G(g).x = x;
        nfl = numel(unique(G(g).a.fly));
        pfrz = numel(unique(f.fly * 100 + f.nloom)) / (nfl * 19);
        fl = unique(G(g).a.fly);
        G(g).n_frz = arrayfun(@(q) numel(unique(f.nloom(f.fly == q))), fl);
        G(g).n_free = arrayfun(@(q) numel(unique(f.nloom(f.fly == q & ~f.frozen_start))), fl);
        G(g).free_looms = 19 - looms_found_frozen(G(g).b, fl);
        med = interp_surv(x, S, 0.5);
        rmst = trapz_step(x, S, cap_s);
        fprintf('%-24s %6d %6d %8.2f %11.2f %8.1f %8.1f %8.1f %8.2f %8.2f %9.2f %9.2f\n', G(g).name, nfl, height(f), pfrz, ...
            sum(G(g).n_free) / sum(G(g).free_looms), 100 * (1 - mean(G(g).free_looms) / 19), ...
            100 * mean(c), 100 * mean(f.censored_contacts), med, rmst, surv_at(x, S, 2), surv_at(x, S, 6));
        G(g).nfl = nfl; G(g).pfrz = pfrz;
    end

    for idx_pair = 1:size(pairs, 1)
    A = pairs(idx_pair, 1); B = pairs(idx_pair, 2);
    % Every pair, A vs B: Cox HR of freeze exit (A = 1), fly bootstrap; median and RMST differences
    t = [G(A).f.durations; G(B).f.durations] / fps;
    c = [G(A).f.is_censored; G(B).f.is_censored];
    grp = [ones(height(G(A).f), 1); zeros(height(G(B).f), 1)];
    fly = [G(A).f.fly + 1e5; G(B).f.fly];
    [bb, ~, ~, st] = coxphfit(grp, t, 'Censoring', c);
    flies = unique(fly);
    rows_of = accumarray(findgroups(fly), (1:numel(fly))', [], @(v) {v});
    is_a = accumarray(findgroups(fly), grp, [], @max);
    hb = nan(n_boot, 1); dmed = nan(n_boot, 1); drm = nan(n_boot, 1);
    i_a = find(is_a); i_b = find(~is_a);
    picks = cell(n_boot, 1);   % drawn first, so parfor does not change them
    for k = 1:n_boot
        picks{k} = [i_a(randi(numel(i_a), numel(i_a), 1)); i_b(randi(numel(i_b), numel(i_b), 1))];
    end
    parfor k = 1:n_boot
        r = vertcat(rows_of{picks{k}});
        hb(k) = exp(coxphfit(grp(r), t(r), 'Censoring', c(r)));
        [S1, x1] = ecdf(t(r(grp(r) == 1)), 'Censoring', c(r(grp(r) == 1)), 'Function', 'survivor');
        [S0, x0] = ecdf(t(r(grp(r) == 0)), 'Censoring', c(r(grp(r) == 0)), 'Function', 'survivor');
        dmed(k) = interp_surv(x1, S1, 0.5) - interp_surv(x0, S0, 0.5);
        drm(k) = trapz_step(x1, S1, cap_s) - trapz_step(x0, S0, cap_s);
    end
    fprintf('%s vs %s: HR of exit %.2f (Wald [%.2f %.2f], fly bootstrap [%.2f %.2f], p = %.3g)\n', ...
        G(A).name, G(B).name, exp(bb), exp(bb + [-1.96 1.96] * st.se), prctile(hb, [2.5 97.5]), 2 * normcdf(-abs(bb / st.se)));
    fprintf('  median difference A - B %.2f s [%.2f %.2f]; RMST(10.5 s) difference %.2f s [%.2f %.2f]\n', ...
        interp_surv(G(A).x, G(A).S, 0.5) - interp_surv(G(B).x, G(B).S, 0.5), prctile(dmed, [2.5 97.5]), ...
        trapz_step(G(A).x, G(A).S, cap_s) - trapz_step(G(B).x, G(B).S, cap_s), prctile(drm, [2.5 97.5]));
    % Per-fly freezing probability, A vs B (Wilcoxon on fly values)
    pf = cell(1, 2);
    for side = 1:2
        g = pairs(idx_pair, side);
        fl = unique(G(g).a.fly);
        n = arrayfun(@(q) numel(unique(G(g).f.nloom(G(g).f.fly == q))), fl);
        pf{side} = n / 19;
    end
    fprintf('  per-fly P(freeze per loom): A %.2f, B %.2f (median), ranksum p = %.3g\n', ...
        median(pf{1}), median(pf{2}), ranksum(pf{1}, pf{2}));
    % Onset latency
    fprintf('  onset latency (frames after loom) median: A %.0f, B %.0f, ranksum p = %.3g\n', ...
        median(G(A).f.onsets_loomaligned), median(G(B).f.onsets_loomaligned), ...
        ranksum(G(A).f.onsets_loomaligned, G(B).f.onsets_loomaligned));
    % Freezes per loom, all looms and only the looms that found the fly free
    pa = boot_ratio(G(A).n_frz, 19 * ones(size(G(A).n_frz)), n_boot); pb = boot_ratio(G(B).n_frz, 19 * ones(size(G(B).n_frz)), n_boot);
    qa = boot_ratio(G(A).n_free, G(A).free_looms, n_boot); qb = boot_ratio(G(B).n_free, G(B).free_looms, n_boot);
    fprintf('  p(frz) A - B %.2f [%.2f %.2f]; p(frz|free) A - B %.2f [%.2f %.2f]\n', ...
        sum(G(A).n_frz) / (19 * G(A).nfl) - sum(G(B).n_frz) / (19 * G(B).nfl), prctile(pa - pb, [2.5 97.5]), ...
        sum(G(A).n_free) / sum(G(A).free_looms) - sum(G(B).n_free) / sum(G(B).free_looms), prctile(qa - qb, [2.5 97.5]));
    end

    %% Figure
    fh = figure('Color', 'w', 'Position', [100 100 1100 530]);
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile; hold on
    for g = draw_order
        ls = styles{g};
        stairs(G(g).x, 1 - G(g).S, ls, 'Color', G(g).col, 'LineWidth', 1.5);
    end
    set(gca, 'XScale', 'linear', 'TickDir', 'out', 'Box', 'off'); xlim([md / fps cap_s]); ylim([0 1])
    xlabel('freeze duration (s)'); ylabel('ecdf')
   % title('Kaplan-Meier, contact-censored', 'FontWeight', 'normal')
    legend(arrayfun(@(g) sprintf('%s', G(g).name), draw_order, 'uni', 0), ...
        'Location', 'northoutside', 'Box', 'off', 'FontSize', 18)

    apply_generic(gca, 'xlim', [0 10], 'ylim', [-0.05 1.05])
%     nexttile; hold on
%     edges = linspace(log10(md / fps), log10(cap_s), 25);
%     for g = [3 2 1]
%         h = histcounts(log10(G(g).f.durations / fps), edges, 'Normalization', 'pdf');
%         ls = '-'; if g == 3, ls = '--'; end
%         stairs(edges, [h h(end)], ls, 'Color', G(g).col, 'LineWidth', 1.5);
%     end
%     xt = [0.1 0.3 1 3 10]; xt = xt(xt >= md / fps);
%     set(gca, 'XTick', log10(xt), 'XTickLabel', xt, 'TickDir', 'out', 'Box', 'off'); xlim(edges([1 end]))
%     xlabel('observed duration (s, log)'); ylabel('density')
%     title('observed durations (censored included)', 'FontWeight', 'normal')

    nexttile; hold on
    edges = 0:2:60;
    for g = draw_order
        h = histcounts(G(g).f.onsets_loomaligned, edges, 'Normalization', 'pdf');
        ls = styles{g};
        stairs(edges, [h h(end)], ls, 'Color', G(g).col, 'LineWidth', 1.5);
    end
    set(gca, 'TickDir', 'out', 'Box', 'off')
    xlabel('Onset Latency (frames after loom)'); ylabel('Density')
    apply_generic(gca)

    if ~exist(p_cs.fig, 'dir'), mkdir(p_cs.fig); end
    exportgraphics(fh, fullfile(p_cs.fig, sprintf('mf_vs_cs_vs_single_alone_md%d.pdf', md)), 'ContentType', 'vector')
    exportgraphics(fh, fullfile(p_cs.fig, sprintf('mf_vs_cs_vs_single_alone_md%d.png', md)), 'Resolution', 200)
end

function n = looms_found_frozen(b, flies)
% Looms 2-20 of each fly that came inside an immobility bout of at least 30 frames.
% A bout holds bout_with_loom looms, the first one being the next after its onset. The
% baseline mock looms are events 1-20 and the real ones 21-40
b = b(b.type == 1 & b.durations >= 30 & b.bout_with_loom > 0, :);
first = b.nloom + 20 * b.period + 1;
last = first + b.bout_with_loom - 1;
inside = max(0, min(last, 40) - max(first, 22) + 1);
n = arrayfun(@(q) sum(inside(b.fly == q)), flies);
end

function v = boot_ratio(num, den, n_boot)
% sum(num) / sum(den) over flies drawn with replacement
idx = randi(numel(num), numel(num), n_boot);
v = sum(num(idx), 1) ./ sum(den(idx), 1);
end

function m = interp_surv(x, S, q)
% first time the KM curve reaches q, NaN if it never does
i = find(S <= q, 1);
if isempty(i), m = NaN; else, m = x(i); end
end

function v = surv_at(x, S, t)
i = find(x <= t, 1, 'last');
v = S(i);
end

function r = trapz_step(x, S, cap)
% restricted mean of a KM step curve up to cap
x = [x(:); cap]; S = S(:);
keep = x(1:end-1) < cap;
xs = [x(keep); cap]; Ss = S(keep);
r = x(1) + sum(diff(xs) .* Ss);  % S = 1 before the first time
end
