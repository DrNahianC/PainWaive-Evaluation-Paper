%% experimental_data_analysis_final.m
% Experimental PainWaive / LiveAmp EEG reliability and cross-device analysis

clearvars
addpath('C:\Users\nchowdhury\eeglab2023.0') %Replace with EEGLAB Path
eeglab
close all
addpath('C:\Users\nchowdhury\fieldtrip-20250106');%Replace with FieldTrip Path

%% ---------------- CONFIG ----------------
P.baseDir    = 'C:\Users\nchowdhury\Data'; %Replace with Data directory 
P.chanlocMat = 'C:\Users\nchowdhury\chanlocs.mat';%Replace with chanlocsfile
P.lookupFile = 'C:\Users\nchowdhury\eeglab2023.0\plugins\dipfit\standard_BESA\standard-10-5-cap385.elp';
P.subjects   = 1:80;
P.sessions   = 1:2;
P.tasks      = {'EC','EO'};
P.devices    = {'la','pw'};

P.liveampSrate  = 250;
P.painwaiveSrate = 200;
P.targetSrate   = 200;

P.foi       = 2:0.2:45;
P.epochLen  = 5;
P.epochOverlap = 0;
P.ampThresh = 150;
P.lineFreqs = [50 100];
P.bandpass  = [2 45];
P.keepTrials = 'yes';

% Bands
P.bands.theta     = [4 7];
P.bands.alpha     = [8 12];
P.bands.beta      = [13 30];
P.bands.lowbeta   = [13 20];
P.bands.highbeta  = [20 30];
P.bands.target1015 = [10 15];
P.pafFixedRange   = [8 12];

% switches
P.doCSD           = true;   % LiveAmp only
P.doTP7ref        = true;   % LiveAmp only; actually left-ear proxy: TP7
P.doFlaggedExclLA = true;   % C1/C2 variance-flagged exclusion for LiveAmp
P.doFlaggedExclPW = false;  % not recommended with only 2 channels; leave FALSE unless you pre-specify another rule
P.nBootICC        = 5000;
P.resumeFromSavedLongResults = true;   % set true to skip reprocessing if long-results MAT already exists

%% ---------------- MAIN LOOP ----------------
longMatFile = fullfile(P.baseDir, 'painwaive_master_long_results.mat');
if P.resumeFromSavedLongResults && exist(longMatFile, 'file')
    Sload = load(longMatFile, 'R', 'P');
    R = Sload.R;
    if isfield(Sload, 'P')
        P_saved = Sload.P; %#ok<NASGU>
    end
    fprintf('Loaded existing long-results MAT. Skipping subject-level processing.\n');
else
rows = struct([]);

for subject = P.subjects
    sub_str = sprintf('sub-%02d', subject);

    for iTask = 1:numel(P.tasks)
        task = P.tasks{iTask};
        for session = P.sessions

            % ---------- LIVEAMP ----------
            recLA = process_recording(sub_str, subject, session, task, 'la', P);
            rows = append_record(rows, recLA.current);
            if isfield(recLA, 'tpref'), rows = append_record(rows, recLA.tpref); end
            if isfield(recLA, 'csd'),   rows = append_record(rows, recLA.csd);   end

            % ---------- PAINWAIVE ----------
            recPW = process_recording(sub_str, subject, session, task, 'pw', P);
            rows = append_record(rows, recPW.current);
        end
    end
end

rows = ensure_cell_fields_for_table(rows, {'freqs','spectral_raw','spectral_z'});
R = struct2table(rows);
save(fullfile(P.baseDir, 'painwaive_master_long_results.mat'), 'R', 'P');
writetable(R, fullfile(P.baseDir, 'painwaive_master_long_results.csv'));
end


%% ---------------- GROUP-LEVEL STATS ----------------
% Primary current-pipeline statistics.
statsCurrent = run_group_stats_current_pipeline(R, P);
save(fullfile(P.baseDir, 'painwaive_master_stats_current.mat'), 'statsCurrent');

% LiveAmp-only sensitivity statistics for saved variants. These reproduce the
% CSD and left-ear-proxy reference checks from the same long-results table.
statsCSD = run_liveamp_variant_testretest_stats(R, P, 'csd');
statsLeftEarRef = run_liveamp_variant_testretest_stats(R, P, 'reref_');
save(fullfile(P.baseDir, 'painwaive_master_stats_sensitivity.mat'), ...
    'statsCSD', 'statsLeftEarRef');


function rows = append_record(rows, rec)
if isempty(rows)
    rows = rec;
    return
end

oldf = fieldnames(rows);
newf = fieldnames(rec);
allf = unique([oldf; newf]);

for i = 1:numel(allf)
    f = allf{i};
    if ~isfield(rows, f)
        [rows.(f)] = deal([]);
    end
    if ~isfield(rec, f)
        rec.(f) = [];
    end
end

rows(end+1,1) = orderfields(rec, rows);
end

function S = ensure_cell_fields_for_table(S, fields)
for i = 1:numel(fields)
    f = fields{i};
    if ~isfield(S, f), continue; end
    for k = 1:numel(S)
        if ~iscell(S(k).(f))
            S(k).(f) = {S(k).(f)};
        end
    end
end
end


%% ===============================================================
function recOut = process_recording(sub_str, subject, session, task, device, P)
recOut = struct();

if strcmp(device, 'la')
    EEG0 = load_liveamp(sub_str, session, task, P);
    EEG0 = preprocess_continuous(EEG0, P);

    % detect bad channels from current pipeline rule
    [badIdx, badLabels, c12Flag] = detect_bad_channels_liveamp(EEG0);

    % ----- CURRENT PIPELINE -----
    EEGcur = remove_bad_channels_liveamp(EEG0, badLabels, {'C1','C2'});
    recOut.current = extract_metrics_record(EEGcur, subject, sub_str, session, task, device, 'current', P, c12Flag, badLabels);

    % ----- LEFT-EAR PROXY REFERENCE VARIANT -----
    if P.doTP7ref
        refLabel = find_left_ear_proxy_label(EEG0, badLabels);
        if ~isempty(refLabel)
            fprintf('Using LiveAmp rereference channel: %s\n', refLabel);
            EEGref = remove_bad_channels_liveamp(EEG0, badLabels, {'C1','C2',refLabel});
            refIdx = find(strcmp({EEGref.chanlocs.labels}, refLabel), 1);
            EEGref = pop_reref(EEGref, refIdx);
            recOut.tpref = extract_metrics_record(EEGref, subject, sub_str, session, task, device, ['reref_' lower(refLabel)], P, c12Flag, badLabels);
        else
            warning('No clean left-ear proxy reference available for %s ses-%02d %s', sub_str, session, task);
        end
    end

    % ----- CSD VARIANT -----
    if P.doCSD
        EEGcsd = remove_bad_channels_liveamp(EEG0, badLabels, {'C1','C2'});
        recOut.csd = extract_metrics_record(EEGcsd, subject, sub_str, session, task, device, 'csd', P, c12Flag, badLabels);
    end

else
    EEG0 = load_painwaive(sub_str, session, task, P);
    EEG0 = preprocess_continuous(EEG0, P);

    % The LiveAmp bad-channel rule is not directly analogous for PainWaive
    % because PainWaive has only two channels. Keep this false by default.
    c12Flag = false;
    badLabels = {};
    recOut.current = extract_metrics_record(EEG0, subject, sub_str, session, task, device, 'current', P, c12Flag, badLabels);
end
end

%% ===============================================================
function EEG = load_liveamp(sub_str, session, task, P)
eeg_dir = fullfile(P.baseDir, sub_str, 'eeg');
EEG = pop_loadbv(eeg_dir, sprintf('%s-ses-%02d_task-%s_run-la.vhdr', sub_str, session, task));
EEG = pop_chanedit(EEG, 'lookup', P.lookupFile);
if EEG.srate ~= P.targetSrate
    EEG = pop_resample(EEG, P.targetSrate);
end
end

function EEG = load_painwaive(sub_str, session, task, P)
eeg_dir = fullfile(P.baseDir, sub_str, 'eeg');
filePath = fullfile(eeg_dir, sprintf('%s-ses-%02d_task-%s_run-pw.txt', sub_str, session, task));
allLines = readlines(filePath);
headerIdx = find(contains(allLines, 'Sample Index'), 1);
dataLines = allLines(headerIdx:end);
tempFile = [tempname, '.txt'];
writelines(dataLines, tempFile);
opts = detectImportOptions(tempFile, 'Delimiter', ',');
tbl = readtable(tempFile, opts);
delete(tempFile);

EXG0 = tbl.('EXGChannel0');
EXG1 = tbl.('EXGChannel1');
EEG = pop_importdata('dataformat','array','data',[EXG0 EXG1]','srate',P.painwaiveSrate,...
    'nbchan',2,'pnts',size(EXG0,1),'xmin',0);
load(P.chanlocMat, 'chlocs');
EEG.chanlocs = chlocs;
EEG.urchanlocs = [];
EEG.chaninfo = [];
end

function EEG = preprocess_continuous(EEG, P)
EEG = pop_cleanline(EEG, 'linefreqs', P.lineFreqs, 'scanforlines', 1);
EEG = pop_eegfiltnew(EEG, P.bandpass(1), P.bandpass(2), [], 0, [], 1);
end

function [badIdx, badLabels, c12Flag] = detect_bad_channels_liveamp(EEG)
channel_stds = std(EEG.data, 0, 2);
z_stds = zscore(channel_stds);
badIdx = find(abs(z_stds) > 3);
badLabels = {EEG.chanlocs(badIdx).labels};
c12Flag = any(ismember({'C1','C2'}, badLabels));
end

function EEG = remove_bad_channels_liveamp(EEG, badLabels, keepLabels)
filtered_bad_labels = setdiff(badLabels, keepLabels);
if ~isempty(filtered_bad_labels)
    rmIdx = find(ismember({EEG.chanlocs.labels}, filtered_bad_labels));
    EEG = pop_select(EEG, 'nochannel', rmIdx);
end
end

function refLabel = find_left_ear_proxy_label(EEG, badLabels)
% BEST MATCH FOR LEFT EARLOBE: TP7 
cands = {'TP9','TP7','T7'};
refLabel = '';
allLabels = {EEG.chanlocs.labels};
for i = 1:numel(cands)
    if any(strcmp(allLabels, cands{i})) && ~ismember(cands{i}, badLabels)
        refLabel = cands{i};
        return
    end
end
end

function rec = extract_metrics_record(EEG, subject, sub_str, session, task, device, variant, P, c12Flag, badLabels)
% epoch and reject artefacts

data_ft = eeglab2fieldtrip(EEG, 'preprocessing');
data_ft.label = {EEG.chanlocs.labels};

cfg = [];
cfg.length = P.epochLen;
cfg.overlap = P.epochOverlap;
data_ft = ft_redefinetrial(cfg, data_ft);

cfg = [];
% For the rereferenced LiveAmp sensitivity branch, reject based on C1/C2 only
if strcmp(device, 'la') && startsWith(lower(variant), 'reref_')
    cfg.artfctdef.threshold.channel = {'C1','C2'};
else
    cfg.artfctdef.threshold.channel = 'all';
end
cfg.artfctdef.threshold.min = -P.ampThresh;
cfg.artfctdef.threshold.max = P.ampThresh;
cfg.continuous = 'no';
[cfg, artifact] = ft_artifact_threshold(cfg, data_ft);
cfg.artfctdef.reject = 'complete';
cfg.artfctdef.threshold.artifact = artifact;
try
    data_clean = ft_rejectartifact(cfg, data_ft);
catch ME
    warning('Artifact rejection failed for %s %s %s %s %s: %s', sub_str, device, task, variant, num2str(session), ME.message);
    data_clean = data_ft;
    data_clean.trial = {};
    if isfield(data_clean,'time'), data_clean.time = {}; end
    if isfield(data_clean,'sampleinfo'), data_clean.sampleinfo = zeros(0,2); end
end

rec = base_record(subject, sub_str, session, task, device, variant, c12Flag, badLabels);
rec.nEpochsKept = numel(data_clean.trial);
rec.nEpochsRejected = numel(data_ft.trial) - numel(data_clean.trial);

if isempty(data_clean.trial)
    rec.valid = false;
    rec = fill_metric_nans(rec);
    return
end

if strcmp(device, 'la') && strcmpi(variant, 'csd')
    data_clean = try_apply_csd(data_clean);
end

cfg = [];
cfg.method = 'mtmfft';
cfg.taper = 'hanning';
cfg.tapsmofrq = 1;
cfg.foi = P.foi;
cfg.keeptrials = P.keepTrials;
freq_data = ft_freqanalysis(cfg, data_clean);

c1_idx = find(strcmp(freq_data.label, 'C1'), 1);
c2_idx = find(strcmp(freq_data.label, 'C2'), 1);
if isempty(c1_idx) || isempty(c2_idx)
    rec.valid = false;
    rec = fill_metric_nans(rec);
    return
end

selected_pow = freq_data.powspctrm(:, [c1_idx, c2_idx], :);
mean_power_c12 = squeeze(mean(selected_pow, 2));   % trials x freq
mean_power = mean(mean_power_c12, 1);              % 1 x freq, raw power
mean_power_z = zscore(mean_power);                 % current pipeline spectral shape
freqs = cfg.foi;

M = compute_all_metrics(mean_power, mean_power_z, freqs, P);
rec.valid = true;
rec.freqs = freqs;
rec.spectral_raw = mean_power;
rec.spectral_z = mean_power_z;
rec.alpha = M.alpha;
rec.theta = M.theta;
rec.beta = M.beta;
rec.lowbeta = M.lowbeta;
rec.highbeta = M.highbeta;
rec.band1015 = M.band1015;
rec.paf_fixed = M.paf_fixed;
end

function data_csd = try_apply_csd(data_in)
% FieldTrip scalp current density.
% If electrode positions are unavailable, FieldTrip will return an error and the
% non-CSD data will be retained with a warning.
data_csd = data_in;
try
    cfg = [];
    cfg.method = 'spline';
    cfg.lambda = 1e-5;
    cfg.order = 4;
    data_csd = ft_scalpcurrentdensity(cfg, data_in);
catch ME
    warning('CSD failed, returning non-CSD data: %s', ME.message);
end
end

function M = compute_all_metrics(mean_power, mean_power_z, freqs, P)
M.alpha    = band_sum(mean_power_z, freqs, P.bands.alpha);
M.theta    = band_sum(mean_power_z, freqs, P.bands.theta);
M.beta     = band_sum(mean_power_z, freqs, P.bands.beta);
M.lowbeta  = band_sum(mean_power_z, freqs, P.bands.lowbeta);
M.highbeta = band_sum(mean_power_z, freqs, P.bands.highbeta);
M.band1015 = band_sum(mean_power_z, freqs, P.bands.target1015);

% fixed-window centre-of-gravity PAF
[M.paf_fixed, ~, ~] = compute_paf_cog(mean_power, freqs, P.pafFixedRange);
end

function val = band_sum(spec, freqs, band)
idx = freqs >= band(1) & freqs <= band(2);
val = sum(spec(idx));
end

function [paf, lb, ub] = compute_paf_cog(powerVec, freqs, band)
idx = freqs >= band(1) & freqs <= band(2);
f = freqs(idx);
p = powerVec(idx);
lb = band(1); ub = band(2);
if isempty(p) || all(p <= 0) || sum(p) == 0
    paf = NaN;
else
    paf = sum(f .* p) ./ sum(p);
end
end

function rec = base_record(subject, sub_str, session, task, device, variant, c12Flag, badLabels)
rec.subject = subject;
rec.sub_str = sub_str;
rec.session = session;
rec.task = task;
rec.device = device;
rec.variant = variant;
rec.valid = false;
rec.c12VarianceFlag = c12Flag;
rec.badLabels = strjoin(badLabels, ';');
end

function rec = fill_metric_nans(rec)
rec.freqs = [];
rec.spectral_raw = [];
rec.spectral_z = [];
rec.alpha = NaN; rec.theta = NaN; rec.beta = NaN;
rec.lowbeta = NaN; rec.highbeta = NaN; rec.band1015 = NaN;
rec.paf_fixed = NaN;
rec.nEpochsKept = 0; rec.nEpochsRejected = NaN;
end

%% ===============================================================
function stats = run_liveamp_variant_testretest_stats(R, P, variant_prefix)
% Test-retest ICCs for LiveAmp-only sensitivity variants, such as CSD or
% left-ear-proxy rereferencing. This does not compute cross-device ICCs because
% these variants exist only for LiveAmp.
stats = struct();

validMask = table_logical_col(R.valid);
laMask = table_str_eq(R.device, 'la');
variantStr = string(R.variant);
variantMask = startsWith(variantStr, string(variant_prefix));

Rv = R(validMask & laMask & variantMask, :);
metrics = {'alpha','theta','beta','lowbeta','highbeta','band1015','paf_fixed'};

for iM = 1:numel(metrics)
    metric = metrics{iM};
    for t = {'EC','EO'}
        task = t{1};
        X = build_testretest_matrix(Rv, 'la', task, metric);
        if size(X,1) < 3
            stats.(metric).(task).icc = NaN;
            stats.(metric).(task).ci = [NaN NaN];
        else
            stats.(metric).(task).icc = icc_c1(X);
            stats.(metric).(task).ci = bootstrap_icc_ci(X, @icc_c1, P.nBootICC);
        end
        stats.(metric).(task).n = size(X,1);
    end
end
end

function stats = run_group_stats_current_pipeline(R, P)
% Current pipeline (no CSD / no reref) 
stats = struct();
variantMask = table_str_eq(R.variant, 'current');
validMask   = table_logical_col(R.valid);
R = R(variantMask & validMask, :);

% --- test-retest ICCs within device ---
metrics = {'alpha','theta','beta','lowbeta','highbeta','band1015','paf_fixed'};
for iM = 1:numel(metrics)
    metric = metrics{iM};
    stats.testretest.(metric) = compute_testretest_icc(R, metric, P);
end

% --- cross-device metrics current pipeline ---
for iM = 1:numel(metrics)
    metric = metrics{iM};
    stats.crossdevice.(metric) = compute_crossdevice_icc(R, metric, P);
end

% --- spectral-shape correlations ---
stats.spectralShape = compute_spectral_shape_agreement(R);

% --- Bland-Altman summaries ---
stats.blandAltman = make_bland_altman_all(R, metrics);

% --- C1/C2 variance-flag exclusion sensitivity for LiveAmp ---
R_excl = R;
rm = table_str_eq(R_excl.device,'la') & table_logical_col(R_excl.c12VarianceFlag);
R_excl(rm,:) = [];
stats.nLiveAmpFlaggedExcluded = sum(rm);
for iM = 1:numel(metrics)
    metric = metrics{iM};
    stats.crossdevice_exclFlaggedLA.(metric) = compute_crossdevice_icc(R_excl, metric, P);
end
end

function S = compute_testretest_icc(R, metric, P)
S = struct();
for d = {'la','pw'}
    dev = d{1};
    for t = {'EC','EO'}
        task = t{1};
        T = build_testretest_matrix(R, dev, task, metric);
        if size(T,1) < 3
            S.(dev).(task).icc = NaN;
            S.(dev).(task).ci = [NaN NaN];
        else
            S.(dev).(task).icc = icc_c1(T);
            S.(dev).(task).ci = bootstrap_icc_ci(T, @icc_c1, P.nBootICC);
        end
    end
end
end

function S = compute_crossdevice_icc(R, metric, P)
S = struct();
for t = {'EC','EO'}
    task = t{1};
    X = build_crossdevice_matrix(R, task, metric);
    if size(X,1) < 3
        S.(task).icc = NaN;
        S.(task).ci = [NaN NaN];
    else
        S.(task).icc = icc_a1(X);
        S.(task).ci = bootstrap_icc_ci(X, @icc_a1, P.nBootICC);
    end
end
end

function T = build_testretest_matrix(R, device, task, metric)
A = R(strcmp(R.device,device) & strcmp(R.task,task), {'subject','session',metric});
subs = unique(A.subject);
T = nan(numel(subs), 2);
for i = 1:numel(subs)
    subMask = A.subject == subs(i);
    a1 = A{subMask & A.session == 1, metric};
    a2 = A{subMask & A.session == 2, metric};
    if ~isempty(a1), T(i,1) = a1(1); end
    if ~isempty(a2), T(i,2) = a2(1); end
end
T = T(all(isfinite(T),2),:);
end

function X = build_crossdevice_matrix(R, task, metric)
A = R(strcmp(R.task,task), {'subject','session','device',metric});
subs = unique(A.subject);
X = nan(numel(subs), 2);
for i = 1:numel(subs)
    subMask = A.subject == subs(i);
    laVals = A{subMask & strcmp(A.device,'la'), metric};
    pwVals = A{subMask & strcmp(A.device,'pw'), metric};
    if ~isempty(laVals), X(i,1) = mean(laVals, 'omitnan'); end
    if ~isempty(pwVals), X(i,2) = mean(pwVals, 'omitnan'); end
end
X = X(all(isfinite(X),2),:);
end

function out = compute_spectral_shape_agreement(R)
out = struct();
for t = {'EC','EO'}
    task = t{1};
    [rhoP, rhoS] = spectral_shape_corr_task(R, task);
    out.(task).pearson = rhoP;
    out.(task).spearman = rhoS;
end
end

function [rhoP, rhoS] = spectral_shape_corr_task(R, task)
A = R(strcmp(R.task,task), :);
subs = unique(A.subject);
pear = nan(numel(subs),1);
spea = nan(numel(subs),1);
for i = 1:numel(subs)
    s = subs(i);
    la = A(table_str_eq(A.device,'la') & A.subject==s, :);
    pw = A(table_str_eq(A.device,'pw') & A.subject==s, :);
    if isempty(la) || isempty(pw), continue, end
    x = mean(cat(1, la.spectral_z{:}), 1);
    y = mean(cat(1, pw.spectral_z{:}), 1);
    pear(i) = corr(x(:), y(:), 'type', 'Pearson', 'rows', 'complete');
    spea(i) = corr(x(:), y(:), 'type', 'Spearman', 'rows', 'complete');
end
rhoP = pear;
rhoS = spea;
end

function BA = make_bland_altman_all(R, metrics)
BA = struct();
for iM = 1:numel(metrics)
    metric = metrics{iM};
    X = build_crossdevice_matrix(R, 'EC', metric);
    BA.EC.(metric) = bland_altman_summary(X(:,1), X(:,2), ['EC ' metric]);
    X = build_crossdevice_matrix(R, 'EO', metric);
    BA.EO.(metric) = bland_altman_summary(X(:,1), X(:,2), ['EO ' metric]);
end
end

function out = bland_altman_summary(x, y, ttl)
figure('Name', ['BA_' ttl]);
m = mean([x y],2);
d = x - y;
bias = mean(d,'omitnan');
sdD = std(d,'omitnan');
loa = bias + 1.96*[-sdD sdD];
scatter(m,d,'filled'); hold on
plot(xlim,[bias bias],'k-','LineWidth',1.5)
plot(xlim,[loa(1) loa(1)],'r--','LineWidth',1.2)
plot(xlim,[loa(2) loa(2)],'r--','LineWidth',1.2)
xlabel('Mean of devices'); ylabel('Difference (LiveAmp - PainWaive)'); title(ttl); grid on
out.bias = bias;
out.loa = loa;
out.n = sum(isfinite(m) & isfinite(d));
end

%% ---------------- ICC HELPERS ----------------
function val = icc_c1(X)
% two-way mixed, single measure, consistency: ICC(C,1)
[n,k] = size(X);
meanRows = mean(X,2);
meanCols = mean(X,1);
gm = mean(X(:));
SSR = k * sum((meanRows - gm).^2);
SSC = n * sum((meanCols - gm).^2);
SSE = sum(sum((X - meanRows - meanCols + gm).^2));
MSR = SSR / (n-1);
MSE = SSE / ((n-1)*(k-1));
val = (MSR - MSE) / (MSR + (k-1)*MSE);
end

function val = icc_a1(X)
% two-way random, single measure, absolute agreement: ICC(A,1)
[n,k] = size(X);
meanRows = mean(X,2);
meanCols = mean(X,1);
gm = mean(X(:));
SSR = k * sum((meanRows - gm).^2);
SSC = n * sum((meanCols - gm).^2);
SSE = sum(sum((X - meanRows - meanCols + gm).^2));
MSR = SSR / (n-1);
MSC = SSC / (k-1);
MSE = SSE / ((n-1)*(k-1));
val = (MSR - MSE) / (MSR + (k-1)*MSE + k*(MSC - MSE)/n);
end

function ci = bootstrap_icc_ci(X, iccFun, nBoot)
N = size(X,1);
bootVals = nan(nBoot,1);
for b = 1:nBoot
    idx = randsample(N, N, true);
    xb = X(idx,:);
    bootVals(b) = iccFun(xb);
end
ci = prctile(bootVals, [2.5 97.5]);
end


function mask = table_logical_col(x)
if islogical(x)
    mask = x(:);
elseif isnumeric(x)
    mask = logical(x(:));
elseif iscell(x)
    mask = cellfun(@(v) logical(v), x(:));
elseif isstring(x)
    mask = strcmpi(strtrim(x(:)), "true") | (x(:)=="1");
elseif iscategorical(x)
    xs = string(x(:));
    mask = strcmpi(strtrim(xs), "true") | (xs=="1");
else
    try
        mask = logical(x(:));
    catch
        error('Could not convert table column to logical mask.');
    end
end
end

function mask = table_str_eq(x, target)
if iscellstr(x) || iscell(x)
    mask = strcmp(x(:), target);
elseif isstring(x)
    mask = strcmp(x(:), string(target));
elseif iscategorical(x)
    mask = strcmp(string(x(:)), string(target));
elseif ischar(x)
    if size(x,1)==1
        mask = strcmp({x}, target).';
    else
        mask = strcmp(cellstr(x), target);
    end
else
    error('Unsupported text column type for table_str_eq.');
end
mask = mask(:);
end
