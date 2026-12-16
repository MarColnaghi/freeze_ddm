clearvars

% Mean social motion around the start of a loom-evoked freezing bout.
% Offset-aligned counterpart: sm_aligned_to_freeze_offset.
%
% t = 0 is the bout onset. Each panel carries two traces, and the gap between
% them is the point:
%
%   sm_freeze  only the frames the fly was actually immobile, so at lag k the
%              mean is taken over the bouts still running at k. The sample
%              shrinks as the lag grows
%   sm_ili     a fixed window from the onset, ignoring where the bout ended.
%              Every bout contributes at every lag, so the sample is constant
%              and the later part mixes frozen and post-freeze frames
%
% Reading them together separates a real change in social motion during a
% freeze from one that only reflects which bouts are still running.
%
% CENSORING. The onset anchor is always genuine, so unlike the offset script
% censoring does not corrupt t = 0. What it does is cap how far forward each
% bout's data can be trusted, which is what ending_time records. So every bout
% is kept and its during-freeze trace is truncated at its own ending_time,
% rather than whole bouts being dropped.
%
% Window-censored bouts are deliberately kept here even though the offset
% script drops them. Dropping them would remove exactly the longest freezes,
% which is the survivorship artefact this script exists to expose; and their
% frames up to the window edge are perfectly good observations. They are split
% into their own panel so the truncation stays visible rather than being
% averaged in silently.

dataset = 'CS';      % 'CS' or 'LC11', see load_sm_freezes
[bouts_proc, paths] = load_sm_freezes('folder', 'event_locked', 'dataset', dataset);

inizio = 0;
fine = 630;

uncensored = ~bouts_proc.is_censored;
collision  = bouts_proc.censored_contacts;
window_cut = bouts_proc.censored_loom;

fprintf('%d bouts: %d uncensored, %d collision-censored, %d window-censored\n', ...
    height(bouts_proc), sum(uncensored), sum(collision), sum(window_cut));

panel_mask = {uncensored, collision, window_cut};
panel_name = {'Uncensored', 'Collision-censored', 'Window-censored'};

t_ili = inizio : fine;

fh = figure('color', 'w', 'Position', [100 100 1500 450]);
tlo = tiledlayout(1, numel(panel_mask), 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(1, numel(panel_mask));

for p = 1:numel(panel_mask)

    sel = panel_mask{p};
    ax(p) = nexttile;
    hold on

    % extract_sm_from_bouts builds nan(0, []) on an empty table and errors, so
    % an empty selection has to be caught before it gets there
    if ~any(sel)
        title(sprintf('%s (n = 0)', panel_name{p}));
        continue
    end

    b = bouts_proc(sel, :);

    % ends is the end of the freeze as observed (contact, window edge), so this trace
    % never runs past the point the bout was still cleanly observed
    sm_freeze = extract_sm_from_bouts(b, 'type', 'onlyfreeze', 'output_type', 'mat', 'align', 'onset');
    sm_freeze = sm_freeze(:, 1:min(end, fine));

    % Left untruncated on purpose: this is the boundary-ignoring control, and
    % capping it at ending_time would make it a copy of the trace above
    sm_ili = extract_sm_from_bouts(b, 'type', 'onsets', 'output_type', 'mat', 'window', [inizio fine]);

    t_freeze = 0 : size(sm_freeze, 2) - 1;

    plot(t_freeze, mean(sm_freeze, 1, 'omitnan'), 'k-', 'LineWidth', 2)
    plot(t_ili, mean(sm_ili, 1, 'omitnan'), 'r-', 'LineWidth', 2)

    xline(0, '--k', 'HandleVisibility', 'off');
    xlabel('Frames from freeze onset')
    ylabel('Social motion')
    title(sprintf('%s (n = %d)', panel_name{p}, sum(sel)));

    if p == 1
        legend({'during freeze only', 'fixed window'}, 'Location', 'northeast')
    end
end

linkaxes(ax, 'xy')

export_all(fh, paths, 'sm_aligned_to_freeze_onset')
