% Is the effect of social motion on freeze exit in MF a shared response to the loom?
%
% In MF the surrounding flies are wild type and see the same loom as the focal fly.
% Whatever makes a loom more or less frightening on a given presentation
% (habituation, arousal, where the flies are) can make the others move sooner (high
% sm_early) and the focal fly unfreeze sooner, with no effect of the one on the
% other. This script asks how much of the hazard ratio of sm_early is left once the
% loom presentation is held fixed:
%
%   M0  sm_early, adjusted for group size and sex (the pooled model)
%   M1  + loom number (dummies), habituation along the series
%   M2  + the fraction of the other flies that froze to that same loom, a proxy
%         for how frightening that presentation was
%   M3  + how long the others froze (log median, flies that froze). Their
%         freezes run on into the focal fly's risk period and can be shortened by
%         the focal fly itself, so this one conditions on part of the outcome:
%         a sensitivity check, not the main answer
%   M4  stratified Cox by loom event (recording x loom). Every focal fly is only
%         compared with the other flies of the same arena at the same loom, so
%         anything shared by that presentation drops out, measured or not
%
% Flies of one recording are not independent: the CIs of M2 and M4 are also
% bootstrapped over recordings. Groups only (N >= 2): a lone fly has no social
% motion.

dataset = 'MF';
id_code = 'imm3_mob3_pc4';
contact_threshold = 80;   % px, as in km_by_sm
landmark = 60;             % frames, sm_early is the mean over frames 0-29 after onset
n_boot = 100;
rng(1)
% A loom event in which no freeze ended adds nothing to M4, and coxphfit warns for each
warning('off', 'stats:coxphfit:StratumAllCensored')

paths = path_generator('folder', fullfile('multifly', 'sm_loom_confound'), 'bouts_id', id_code, ...
    'imfirst', false, 'dataset', dataset);
thresholds = define_thresholds('min_dur', 60);

bouts = importdata(fullfile(paths.dataset, 'bouts.mat'));
bouts = bouts_formatting(bouts, thresholds);

bp = loom_evoked_freezes(bouts, 'already_frozen', true, 'min_dur', thresholds.min_dur, ...
    'contact_threshold', contact_threshold);
S = build_freeze_survival(bp, 'contact_threshold', contact_threshold, 'trunc_point', thresholds.min_dur, ...
    'landmark', landmark, 'sm_max', 1.5);
S = S(S.moving_flies >= 1, :);
N = S.moving_flies + 1;

%% Every fly's response to every loom
% From the whole table: no flies excluded for baseline freezing and no contact
% cut, since this describes the surrounding flies and not the focal freeze. A fly
% responded to loom k if it had an immobility bout of at least min_dur frames in
% the loom-evoked window of loom k, or was already frozen when it arrived
R = bouts(bouts.type == 1 & bouts.period == 1 & bouts.durations >= thresholds.min_dur & ...
    (bouts.le | bouts.frozen_start), :);
n_fly = max(bouts.fly);
froze = false(n_fly, 20);
dur = nan(n_fly, 20);
for k = 1:height(R)
    froze(R.fly(k), R.nloom(k)) = true;
    dur(R.fly(k), R.nloom(k)) = max(dur(R.fly(k), R.nloom(k)), R.durations(k), 'omitnan');
end

% The flies of each recording
fly_rec = accumarray(bouts.fly, bouts.recording, [n_fly 1], @max);
flies_of = accumarray(fly_rec(fly_rec > 0), find(fly_rec > 0), [], @(v) {v});

S.others_froze = nan(height(S), 1);
S.others_logdur = nan(height(S), 1);
for i = 1:height(S)
    o = setdiff(flies_of{S.recording(i)}, S.fly(i));
    S.others_froze(i) = mean(froze(o, S.nloom(i)));
    d = dur(o, S.nloom(i));
    if any(~isnan(d)), S.others_logdur(i) = log(median(d, 'omitnan') / 60); end
end
assert(~any(isnan(S.others_froze)), 'sm_loom_confound:others');

%% Covariates
sd_within = std(S.sm_early - groupmeans(S.sm_early, N));
sm = S.sm_early ./ sd_within;                  % HR is per within-group-size SD
Nd = [N == 3, N == 4, N == 5];
male = S.sex == 2;
Ld = dummyvar(categorical(S.nloom));
Ld = Ld(:, 2:end);                             % loom 2 (or the first present) is the reference
none = isnan(S.others_logdur);
odur = S.others_logdur;
odur(none) = 0;
event_id = findgroups(S.recording, S.nloom);
cens = double(~S.event);

fprintf('\n%d freezes of flies in groups: %d events, %.1f%% contact-censored, %d loom events\n', ...
    height(S), sum(S.event), 100 * mean(S.censored_contacts), max(event_id));
fprintf('sm_early vs fraction of others that froze: r = %.2f; vs their log duration: r = %.2f\n', ...
    corr(S.sm_early, S.others_froze), corr(S.sm_early(~none), S.others_logdur(~none)));
% Among loom events with at least two freezes: how much of sm_early is left to
% compare within an event
multi = ismember(event_id, find(accumarray(event_id, 1) >= 2));
fprintf('share of sm_early variance between loom events (events with 2+ freezes): %.2f\n', ...
    var(groupmeans(S.sm_early(multi), event_id(multi))) / var(S.sm_early(multi)));
fprintf('fraction of others that froze, by N: %s\n', ...
    mat2str(splitapply(@mean, S.others_froze, findgroups(N))', 2));

%% Models
X = {[sm, Nd, male], ...
    [sm, Nd, male, Ld], ...
    [sm, Nd, male, Ld, S.others_froze], ...
    [sm, Nd, male, Ld, S.others_froze, odur, none]};
names = {'M0  sm, adj. N and sex', 'M1  + loom number', 'M2  + others that froze', ...
    'M3  + how long they froze', 'M4  within loom event', 'M5  M4 + own onset latency'};
hr = nan(numel(names), 3);
for m = 1:4
    [b, ~, ~, st] = coxphfit(X{m}, S.t_obs, 'Censoring', cens);
    hr(m, :) = exp(b(1) + [0 -1.96 1.96] * st.se(1));
    if m == 3
        fprintf('M2: HR per 10%% more others frozen %.3f\n', exp(b(end) / 10));
    end
end
[b, ~, ~, st] = coxphfit(sm, S.t_obs, 'Censoring', cens, 'Strata', event_id);
hr(5, :) = exp(b + [0 -1.96 1.96] * st.se);

% Within an event, a fly that froze later has its window later, when the others
% have had more time to unfreeze, and a late freeze may be a weak one: its own
% onset latency (s from the loom) and whether the loom found it already frozen
lat = S.onsets_loomaligned / 60;
[b, ~, ~, st] = coxphfit([sm, lat, S.frozen_start], S.t_obs, 'Censoring', cens, 'Strata', event_id);
hr(6, :) = exp(b(1) + [0 -1.96 1.96] * st.se(1));
fprintf('M5: HR per s of onset latency %.3f, already frozen %.3f; sm_early vs latency r = %.2f\n', ...
    exp(b(2)), exp(b(3)), corr(S.sm_early, lat));

for m = 1:numel(names), fprintf('%-28s %.3f [%.3f %.3f]\n', names{m}, hr(m, :)); end
n_ev = accumarray(event_id, 1);
n_info = sum(n_ev >= 2 & accumarray(event_id, S.event) >= 1);
fprintf('M4 uses %d loom events with at least two freezes and an exit (%d freezes in them)\n', ...
    n_info, sum(ismember(event_id, find(n_ev >= 2 & accumarray(event_id, S.event) >= 1))));

%% Recording bootstrap of M2 and M4
recs = unique(S.recording);
rows_of = accumarray(findgroups(S.recording), (1:height(S))', [], @(v) {v});
hb = nan(n_boot, 2);
for k = 1:n_boot
    pick = randi(numel(recs), numel(recs), 1);
    rows = vertcat(rows_of{pick});
    % a recording drawn twice gives loom events of its own, not a doubled one
    copy = repelem((1:numel(pick))', cellfun(@numel, rows_of(pick)));
    st_b = findgroups(copy, event_id(rows));
    Xb = X{3}(rows, :);
    Xb = Xb(:, [true, any(Xb(:, 2:end), 1)]);  % a loom dummy can be empty in a draw
    bb = coxphfit(Xb, S.t_obs(rows), 'Censoring', cens(rows));
    hb(k, 1) = exp(bb(1));
    hb(k, 2) = exp(coxphfit(sm(rows), S.t_obs(rows), 'Censoring', cens(rows), 'Strata', st_b));
end

fprintf('\nHR of freeze exit per within-N SD of sm_early (contact %d px, landmark %d f)\n', contact_threshold, landmark);
for m = 1:numel(names)
    fprintf('%-28s %.3f [%.3f %.3f]', names{m}, hr(m, :));
    if m == 3, fprintf('   recording bootstrap [%.3f %.3f]', prctile(hb(:, 1), [2.5 97.5])); end
    if m == 5, fprintf('   recording bootstrap [%.3f %.3f]', prctile(hb(:, 2), [2.5 97.5])); end
    fprintf('\n');
end

%% M4 by group size and by sex
fprintf('\nM4 (within loom event) by subset\n');
sub_names = {'N = 2', 'N = 3', 'N = 4', 'N = 5', 'females', 'males'};
sub_masks = {N == 2, N == 3, N == 4, N == 5, S.sex == 1, S.sex == 2};
hr_sub = nan(numel(sub_masks), 3);
for s = 1:numel(sub_masks)
    q = sub_masks{s};
    [b, ~, ~, st] = coxphfit(sm(q), S.t_obs(q), 'Censoring', cens(q), 'Strata', event_id(q));
    hr_sub(s, :) = exp(b + [0 -1.96 1.96] * st.se);
    fprintf('%-8s %.3f [%.3f %.3f], %d freezes\n', sub_names{s}, hr_sub(s, :), sum(q));
end

%% Figure: hazard ratios
all_names = [names, strcat({'M4, '}, sub_names)];
all_hr = [hr; hr_sub];
fh = figure('Color', 'w', 'Position', [100 100 520 420]);
hold on
y = numel(all_names):-1:1;
plot([1 1], [0.3 numel(all_names) + 0.7], 'k:')
errorbar(all_hr(:, 1), y, all_hr(:, 1) - all_hr(:, 2), all_hr(:, 3) - all_hr(:, 1), 'horizontal', ...
    'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'CapSize', 0, 'LineWidth', 1)
set(gca, 'YTick', fliplr(y), 'YTickLabel', fliplr(all_names), 'TickDir', 'out', 'Box', 'off')
xlabel('hazard ratio of freeze exit per SD of sm\_early')
title(sprintf('MF, contact %d px, landmark %d frames', contact_threshold, landmark), 'FontWeight', 'normal')
ylim([0.3 numel(all_names) + 0.7])
if ~exist(paths.fig, 'dir'), mkdir(paths.fig); end
exportgraphics(fh, fullfile(paths.fig, sprintf('sm_loom_confound_c%d.pdf', contact_threshold)), 'ContentType', 'vector')

function g = groupmeans(v, key)
G = findgroups(key);
mu = splitapply(@mean, v, G);
g = mu(G);
end
