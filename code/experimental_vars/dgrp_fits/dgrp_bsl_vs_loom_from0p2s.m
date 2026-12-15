out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
bf = fullfile(out_dir, 'dgrp_bsl_bouts_mindur4.mat');
if isfile(bf) && ismember('flies_kept', who('-file', bf)), load(bf, 'B'); else
    bouts = loom_evoked_data('dataset', 'DGRP');
    B = loom_evoked_bouts(bouts, 'period', 'bsl', 'min_dur', 4, 'contact_threshold', 70);
    save(bf, 'B');
    % loom-period immobility bouts per fly (for bout rate) need the processed table too
    L = loom_evoked_bouts(bouts, 'period', 'loom', 'min_dur', 4, 'contact_threshold', 70);
    A = [L(:, {'fly', 'dgrp'}); B(:, {'fly', 'dgrp'})];
    [flies_kept, ia] = unique(A.fly); fly_line = A.dgrp(ia);
    save(bf, 'B', 'flies_kept', 'fly_line');
end
load(bf, 'flies_kept', 'fly_line');
mf = 12;   % landmark: only bouts lasting >= 0.2 s, in both periods
F = F(round(F.durations) >= mf, :); B = B(round(B.durations) >= mf, :);
fps = 60; cap = 630;
fprintf('baseline bouts %d, flies %d; raw dur > cap: %d\n', height(B), numel(unique(B.fly)), sum(B.durations >= cap));
lines = unique(F.dgrp)'; nL = numel(lines);
W = [mf 30; 30 180; 180 631]; wn = {'0.2-0.5 s', '0.5-3 s', '3-10.5 s'};
M = struct();
for p = 1:2
    if p == 1, T = F; else, T = B; end
    for l = 1:nL
        G = T(T.dgrp == lines(l), :);
        [d, ev] = prep(G, cap);
        [~, ~, fi] = unique(G.fly); nF = max(fi);
        est = metrics(d, ev, W, fps, ones(size(d)));
        rng(l); bs = nan(500, numel(est));
        for b = 1:500
            w = accumarray(randi(nF, nF, 1), 1, [nF 1]);
            bs(b, :) = metrics(d, ev, W, fps, w(fi));
        end
        M(p).est(l, :) = est; M(p).lo(l, :) = prctile(bs, 2.5); M(p).hi(l, :) = prctile(bs, 97.5);
    end
end
% baseline bouts (>= 0.2 s) per fly, by line
bpf = nan(nL, 1);
for l = 1:nL
    fl = flies_kept(fly_line == lines(l));
    bpf(l) = sum(ismember(B.fly, fl)) / numel(fl);
end
mn = {'h 0.2-0.5 s', 'h 0.5-3 s', 'h 3-10.5 s', 'P(D>0.5|>0.2 s)', 'P(D>3|>0.2 s)', 'P(D>10.5|>0.2 s)'};
fprintf('\n%-8s', 'line'); fprintf('%26s', mn{:}); fprintf('%10s\n', 'bsl/fly');
for l = 1:nL
    fprintf('DGRP%-4d', lines(l));
    for k = 1:6, fprintf('   loom %5.2f  bsl %5.2f  ', M(1).est(l,k), M(2).est(l,k)); end
    fprintf('%8.1f\n', bpf(l));
end
fprintf('\nAcross lines (n = %d): loom metric vs same baseline metric\n', nL);
for k = 1:6
    [rs, ps] = corr(M(1).est(:,k), M(2).est(:,k), 'type', 'Spearman');
    [rp, pp] = corr(log(M(1).est(:,k)), log(M(2).est(:,k)));
    fprintf('  %-12s Spearman %5.2f (p %.3f)   Pearson(log) %5.2f (p %.3f)\n', mn{k}, rs, ps, rp, pp);
end
fprintf('Loom metric vs baseline bouts per fly:\n');
for k = 1:6
    [rs, ps] = corr(M(1).est(:,k), bpf, 'type', 'Spearman');
    fprintf('  %-12s Spearman %5.2f (p %.3f)\n', mn{k}, rs, ps);
end
% fly level, within line: fraction of bouts surviving 0.5 s and 3 s
fprintf('\nFly level, line-centred (flies with >= 5 bouts in both periods):\n');
for thr = [30 180]
    X = []; Y = []; Gl = [];
    for l = 1:nL
        fl = unique(F.fly(F.dgrp == lines(l)));
        for i = 1:numel(fl)
            a = F.durations(F.fly == fl(i)); b = B.durations(B.fly == fl(i));
            if numel(a) >= 5 && numel(b) >= 5
                X(end+1) = mean(b >= thr); Y(end+1) = mean(a >= thr); Gl(end+1) = l; %#ok<AGROW>
            end
        end
    end
    Xc = X; Yc = Y;
    for l = 1:nL, s = Gl == l; Xc(s) = X(s) - mean(X(s)); Yc(s) = Y(s) - mean(Y(s)); end
    [r1, p1] = corr(X', Y', 'type', 'Spearman'); [r2, p2] = corr(Xc', Yc', 'type', 'Spearman');
    fprintf('  P(D > %.1f s): n flies %d, raw rho %.2f (p %.2g), within-line rho %.2f (p %.2g)\n', thr/fps, numel(X), r1, p1, r2, p2);
end
save(fullfile(out_dir, 'dgrp_bsl_vs_loom_metrics_from0p2s.mat'), 'M', 'lines', 'bpf', 'mn');
% figure
fh = figure('Color', 'w', 'Position', [100 100 1500 900]);
for k = 1:6
    subplot(2, 3, k); hold on
    x = M(2).est(:,k); y = M(1).est(:,k);
    errorbar(x, y, y - M(1).lo(:,k), M(1).hi(:,k) - y, x - M(2).lo(:,k), M(2).hi(:,k) - x, 'o', ...
        'Color', [0.3 0.3 0.3], 'MarkerFaceColor', [0.12 0.47 0.71], 'CapSize', 0, 'LineWidth', 1);
    text(x, y, arrayfun(@(v) sprintf('  %d', v), lines, 'uni', 0), 'FontSize', 9, 'Color', [0.4 0.4 0.4]);
    [rs, ps] = corr(x, y, 'type', 'Spearman');
    title(sprintf('%s   \\rho = %.2f, p = %.2g', mn{k}, rs, ps), 'FontWeight', 'normal');
    xlabel('baseline'); ylabel('loom-evoked');
    if k <= 3, set(gca, 'XScale', 'log', 'YScale', 'log'); end
    set(gca, 'FontSize', 12, 'Box', 'off', 'TickDir', 'out');
end
sgtitle('DGRP lines, bouts >= 0.2 s: loom-evoked freezes vs baseline immobility (95% fly-bootstrap CIs)');
exportgraphics(fh, fullfile(out_dir, 'dgrp_bsl_vs_loom_from0p2s.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'dgrp_bsl_vs_loom_from0p2s.pdf'), 'ContentType', 'vector');

function [d, ev] = prep(G, cap)
d = round(G.durations); ev = ~logical(G.is_censored) & d < cap; d = min(d, cap);
end
function m = metrics(d, ev, W, fps, w)
m = nan(1, 6);
for k = 1:3
    a = W(k,1); b = W(k,2) - 1;
    m(k) = sum(w .* (ev & d >= a & d <= b)) / (sum(w .* max(0, min(d, b) - a + 1)) / fps);
end
% KM survival at 30, 180, 630 frames (Sv(j) = P(D >= j), frames 0..cap)
n_end = accumarray(d + 1, w, [631 1]); n_ev = accumarray(d(ev) + 1, w(ev), [631 1]);
nr = flipud(cumsum(flipud(n_end)));
h = zeros(631, 1); ok = nr > 0; h(ok) = n_ev(ok) ./ nr(ok);
Sv = cumprod(1 - h);   % Sv(j+1) = P(D > j)
m(4) = Sv(30); m(5) = Sv(180); m(6) = Sv(630);
end
