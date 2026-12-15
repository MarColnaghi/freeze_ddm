out_dir = '/Users/marcocolnaghi/PhD/freeze_ddm/figures/experimental_vars/freeze_durations/fd_km_density/DGRP';
load(fullfile(out_dir, 'dgrp_freezes_mindur4.mat'), 'F');
fps = 60; cap = 630;
lines = unique(F.dgrp)'; nL = numel(lines);
E = unique([4:8:60, 60:15:120, 120:30:240, 240:60:600, cap + 1]);
C = ((E(1:end-1) + E(2:end)) / 2 - 0.5) / fps;
W = [4 30; 30 180; 180 631];   % windows: <0.5 s, 0.5-3 s, 3-10.5 s
wn = {'0-0.5 s', '0.5-3 s', '3-10.5 s'};
haz = nan(nL, numel(E) - 1); hw = nan(nL, 3); lo = hw; hi = hw;
rng(1); nb = 500;
for l = 1:nL
    G = F(F.dgrp == lines(l), :);
    d = min(round(G.durations), cap); ev = ~logical(G.is_censored);
    haz(l, :) = rates(d, ev, E, fps);
    hw(l, :) = rates(d, ev, [W(:,1)' W(end,2)], fps, W);
    [~, ~, fi] = unique(G.fly); nF = max(fi); B = nan(nb, 3);
    for b = 1:nb
        w = accumarray(randi(nF, nF, 1), 1, [nF 1]); w = w(fi);
        B(b, :) = rates(d, ev, [], fps, W, w);
    end
    lo(l, :) = prctile(B, 2.5); hi(l, :) = prctile(B, 97.5);
end
fprintf('%-8s %22s %22s %22s\n', 'line', wn{:});
for l = 1:nL
    fprintf('DGRP%-4d', lines(l));
    for k = 1:3, fprintf('   %5.2f [%5.2f %5.2f]  ', hw(l,k), lo(l,k), hi(l,k)); end
    fprintf('\n');
end
fprintf('max/min ratio across lines: %s\n', mat2str(round(max(hw) ./ min(hw), 2)));
% overlay
fh = figure('Color', 'w', 'Position', [100 100 1300 520]);
cm = turbo(nL + 2); cm = cm(2:end-1, :);
subplot(1, 2, 1); hold on
for l = 1:nL, plot(C, haz(l, :), '-o', 'Color', cm(l, :), 'MarkerFaceColor', cm(l, :), 'MarkerSize', 3, 'LineWidth', 1.2); end
set(gca, 'YScale', 'log', 'FontSize', 13, 'Box', 'off', 'TickDir', 'out'); xlim([0 10.6]);
xlabel('Time in freeze (s)'); ylabel('Break hazard (1/s)'); title('All 14 lines overlaid', 'FontWeight', 'normal');
legend(arrayfun(@(v) sprintf('%d', v), lines, 'uni', 0), 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 9);
subplot(1, 2, 2); hold on
[~, ord] = sort(hw(:, 3));
for k = 1:3
    x = (1:nL) + (k - 2) * 0.22;
    errorbar(x, hw(ord, k), hw(ord, k) - lo(ord, k), hi(ord, k) - hw(ord, k), 'o', 'MarkerSize', 5, 'LineWidth', 1.2, 'CapSize', 0);
end
set(gca, 'YScale', 'log', 'XTick', 1:nL, 'XTickLabel', arrayfun(@(v) sprintf('%d', v), lines(ord), 'uni', 0), ...
    'FontSize', 12, 'Box', 'off', 'TickDir', 'out'); xtickangle(45); xlim([0.5 nL + 0.5]);
ylabel('Break hazard (1/s)'); xlabel('DGRP line (sorted by late hazard)');
legend(wn, 'Location', 'northwest', 'Box', 'off'); title('Hazard by window, 95% fly-bootstrap CI', 'FontWeight', 'normal');
exportgraphics(fh, fullfile(out_dir, 'dgrp_hazard_overlay.png'), 'Resolution', 150);
exportgraphics(fh, fullfile(out_dir, 'dgrp_hazard_overlay.pdf'), 'ContentType', 'vector');

function r = rates(d, ev, E, fps, W, w)
if nargin < 6, w = ones(size(d)); end
if nargin < 5 || isempty(W), W = [E(1:end-1)' E(2:end)']; end
r = nan(1, size(W, 1));
for m = 1:size(W, 1)
    a = W(m, 1); b = W(m, 2) - 1;
    ex = sum(w .* max(0, min(d, b) - a + 1)) / fps;
    r(m) = sum(w .* (ev & d >= a & d <= b)) / ex;
end
end
