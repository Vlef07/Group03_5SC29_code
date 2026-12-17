%% Compare stochastic properties of Panasonic 18650PF drive records at 25 degC
% MATLAB R2020b or later. Uses base MATLAB functions.
% Put the original drive MAT-files beside this script or in its data25 subfolder.
% Run the complete script. The folder containing the MAT-files is detected below.
% Each file must contain meas.Time, meas.Current and meas.Voltage.
% Current is negative during discharge in these records.
% All reported moments describe the recorded signals and sampling procedure.

%% Settings shared by every record
scriptFolder = fileparts(mfilename('fullpath'));
drivePattern = '*25degC_*Pan18650PF.mat';
cfg.dataFolder = scriptFolder;
if isempty(dir(fullfile(cfg.dataFolder, drivePattern))) && ...
        isfolder(fullfile(scriptFolder, 'data25'))
    cfg.dataFolder = fullfile(scriptFolder, 'data25');
end
cfg.outputFolder = fullfile(scriptFolder, 'statistics_25C_output');
cfg.cycles = {'UDDS','US06','HWFTa','HWFTb','LA92','NN', ...
              'Cycle_1','Cycle_2','Cycle_3','Cycle_4'};
cfg.plotCycles = {'UDDS','US06','HWFTa','HWFTb'};
cfg.dt_s = 0.1;                     % Common grid, matching nominal drive logging
cfg.maxInterpolationGap_s = 0.5;    % Longer gaps become missing grid samples
cfg.zeroCurrent_A = 0.1;            % Used for the final-rest trim and load fractions
cfg.heavyDischarge_A = 5;           % Descriptive load threshold
cfg.matchedCharge_Ah = [0.5 1.0];   % Common charge-removed band for comparison
cfg.chargeEdges_Ah = 0:0.25:3;
cfg.rollingWindow_s = 60;
cfg.localWindow_s = [60 120 180];
cfg.subblocks = 3;                 % Equal subblocks inside each local window
cfg.covarianceLags_s = [1 3 5];
cfg.maxMeanSpan_SD = 0.5;           % Transparent exploratory screening tolerances
cfg.maxVarianceRatio = 2;
cfg.maxCovarianceChange = 0.5;
cfg.currentScaleFloor_A = 0.05;     % Numerical stability for nearly constant signals
cfg.voltageScaleFloor_V = 0.002;
cfg.minimumExcitation_A = 0.2;      % Additional preference for dynamic modelling
cfg.maxPlotLag_s = 20;
cfg.saveFigures = true;

assert(~isempty(dir(fullfile(cfg.dataFolder, drivePattern))), ...
    'No 25degC drive MAT-files found in %s. Set cfg.dataFolder to your drive folder.', ...
    cfg.dataFolder);
assert(cfg.maxInterpolationGap_s >= cfg.dt_s);
assert(cfg.matchedCharge_Ah(1) < cfg.matchedCharge_Ah(2));
if ~isfolder(cfg.outputFolder), mkdir(cfg.outputFolder); end

%% Load, audit, trim final rest, and resample each record
records = struct([]);
overviewRows = {};
statisticsRows = {};
chargeRows = {};
segmentRows = {};
windowTables = {};
selectedTables = {};
localStatisticsRows = {};

for cycleIndex = 1:numel(cfg.cycles)
    cycleName = cfg.cycles{cycleIndex};
    files = dir(fullfile(cfg.dataFolder, ...
        ['*25degC_' cycleName '_Pan18650PF.mat']));
    if isempty(files)
        warning('BatteryAnalysis:MissingFile', 'No file found for %s.', cycleName);
        continue
    end
    assert(numel(files) == 1, ...
        'Several files match %s. Use one test per cycle in cfg.dataFolder.', cycleName);
    filePath = fullfile(files(1).folder, files(1).name);
    [record, audit] = prepareRecord(filePath, cycleName, cfg);
    record.rolling = rollingMoments(record, cfg);
    record.cumulative = expandingMoments(record);
    record.windows = screenWindows(record, cfg);
    record.selected = selectInterval(record.windows, cfg);
    if isempty(records)
        records = record;
    else
        records(end+1) = record;
    end

    valid = isfinite(record.I) & isfinite(record.V);
    matched = valid & record.Q >= cfg.matchedCharge_Ah(1) & ...
        record.Q < cfg.matchedCharge_Ah(2);
    audit.MeanCurrent_A = mean(record.I(valid));
    audit.SDCurrent_A = std(record.I(valid), 1);
    audit.RMSCurrent_A = sqrt(mean(record.I(valid).^2));
    audit.MeanVoltage_V = mean(record.V(valid));
    audit.SDVoltage_V = std(record.V(valid), 1);
    audit.NearZero_pct = 100*mean(abs(record.I(valid)) <= cfg.zeroCurrent_A);
    audit.Regen_pct = 100*mean(record.I(valid) > cfg.zeroCurrent_A);
    audit.Discharge_pct = 100*mean(record.I(valid) < -cfg.zeroCurrent_A);
    audit.HeavyDischarge_pct = 100*mean(record.I(valid) <= -cfg.heavyDischarge_A);
    audit.CovIV_AV = covarianceAtLags(record.V(valid), record.I(valid), 0);
    audit.CorrIV = correlationValue(record.I(valid), record.V(valid));
    audit.MeanBatteryTemp_C = mean(record.Temp(valid), 'omitnan');
    audit.MaxBatteryTemp_C = max(record.Temp(valid));
    audit.MatchedBandSamples = sum(matched);
    audit.CorrIV_MatchedBand = correlationValue(record.I(matched), record.V(matched));
    audit.CandidateWindowsRaw = sum(record.windows.RawJointCandidate);
    audit.CandidateWindowsDetrended = sum(record.windows.ResidualJointCandidate);
    overviewRows{end+1} = audit; %#ok<SAGROW>

    masks = {valid, matched};
    scopes = {'Full_drive', 'Matched_charge_band'};
    for scopeIndex = 1:2
        mask = masks{scopeIndex};
        if sum(mask) < 2, continue; end
        statisticsRows{end+1} = signalSummary(cycleName, scopes{scopeIndex}, ...
            'Current_A', record.I(mask), cfg.dt_s); %#ok<SAGROW>
        statisticsRows{end+1} = signalSummary(cycleName, scopes{scopeIndex}, ...
            'Voltage_V', record.V(mask), cfg.dt_s); %#ok<SAGROW>
    end
    for bandIndex = 1:numel(cfg.chargeEdges_Ah)-1
        lo = cfg.chargeEdges_Ah(bandIndex);
        hi = cfg.chargeEdges_Ah(bandIndex+1);
        mask = valid & record.Q >= lo & record.Q < hi;
        if sum(mask) < 2, continue; end
        row.Cycle = string(cycleName);
        row.Qlow_Ah = lo; row.Qhigh_Ah = hi;
        row.Observed_s = sum(mask)*cfg.dt_s;
        row.MeanCurrent_A = mean(record.I(mask));
        row.SDCurrent_A = std(record.I(mask), 1);
        row.MeanVoltage_V = mean(record.V(mask));
        row.SDVoltage_V = std(record.V(mask), 1);
        row.MeanBatteryTemp_C = mean(record.Temp(mask), 'omitnan');
        chargeRows{end+1} = row; %#ok<SAGROW>
    end
    [first, last] = contiguousRuns(valid);
    for segmentIndex = 1:numel(first)
        index = first(segmentIndex):last(segmentIndex);
        seg.Cycle = string(cycleName); seg.Segment = segmentIndex;
        seg.Start_s = record.t(index(1)); seg.End_s = record.t(index(end));
        seg.MeanCurrent_A = mean(record.I(index));
        seg.SDCurrent_A = std(record.I(index), 1);
        seg.MeanVoltage_V = mean(record.V(index));
        seg.Qstart_Ah = record.Q(index(1)); seg.Qend_Ah = record.Q(index(end));
        segmentRows{end+1} = seg; %#ok<SAGROW>
    end
    windowTables{end+1} = record.windows; %#ok<SAGROW>
    if ~isempty(record.selected)
        selectedTables{end+1} = record.selected; %#ok<SAGROW>
        mask = record.t >= record.selected.Start_s & ...
               record.t <= record.selected.End_s;
        voltageResidual = detrend(record.V(mask), 1);
        localStatisticsRows{end+1} = signalSummary(cycleName, 'Selected_interval', ...
            'Current_A', record.I(mask), cfg.dt_s); %#ok<SAGROW>
        localStatisticsRows{end+1} = signalSummary(cycleName, 'Selected_interval', ...
            'Voltage_V', record.V(mask), cfg.dt_s); %#ok<SAGROW>
        localStatisticsRows{end+1} = signalSummary(cycleName, 'Selected_interval', ...
            'Voltage_linear_detrended_V', voltageResidual, cfg.dt_s); %#ok<SAGROW>
    end
end
assert(~isempty(records), 'No matching drive records were loaded.');

%% Tables retained in the MATLAB workspace and exported as CSV
overview = struct2table(vertcat(overviewRows{:}));
signalStatistics = struct2table(vertcat(statisticsRows{:}));
chargeBandStatistics = struct2table(vertcat(chargeRows{:}));
segmentStatistics = struct2table(vertcat(segmentRows{:}));
windowDiagnostics = vertcat(windowTables{:});
recommendedIntervals = vertcat(selectedTables{:});
selectedIntervalStatistics = struct2table(vertcat(localStatisticsRows{:}));

writetable(overview, fullfile(cfg.outputFolder, 'cycle_overview.csv'));
writetable(signalStatistics, fullfile(cfg.outputFolder, 'signal_statistics.csv'));
writetable(chargeBandStatistics, fullfile(cfg.outputFolder, 'charge_band_statistics.csv'));
writetable(segmentStatistics, fullfile(cfg.outputFolder, 'continuous_segment_statistics.csv'));
writetable(windowDiagnostics, fullfile(cfg.outputFolder, 'window_diagnostics.csv'));
writetable(recommendedIntervals, fullfile(cfg.outputFolder, 'recommended_intervals.csv'));
writetable(selectedIntervalStatistics, fullfile(cfg.outputFolder, 'selected_interval_statistics.csv'));

disp(overview(:, {'Cycle','DriveElapsed_s','MeanCurrent_A','SDCurrent_A', ...
    'RMSCurrent_A','NearZero_pct','Regen_pct','MeanBatteryTemp_C'}));
disp(recommendedIntervals(:, {'Cycle','Window_s','Start_s','End_s', ...
    'Qmean_Ah','RawJointCandidate','ResidualJointCandidate','Decision'}));
fprintf('\nCandidate flags are exploratory screens under the settings in cfg.\n');
fprintf('Check the plots and repeat the analysis with other windows and tolerances.\n');
fprintf('Moments use denominator N. Correlated samples require dependent-data uncertainty methods.\n');

%% Common plots for the cycles specified in cfg.plotCycles
show = find(ismember({records.name}, cfg.plotCycles));
if isempty(show), show = 1:min(4, numel(records)); end
drawComparison(records(show), chargeBandStatistics, cfg);
for plotIndex = show
    drawLocalDiagnostics(records(plotIndex), cfg);
end

% This MAT-file preserves all grids, masks, rolling moments and settings.
save(fullfile(cfg.outputFolder, 'battery_statistics_results.mat'), ...
    'cfg','records','overview','signalStatistics','chargeBandStatistics', ...
    'segmentStatistics','windowDiagnostics','recommendedIntervals', ...
    'selectedIntervalStatistics', '-v7');
fprintf('Results saved in %s\n', cfg.outputFolder);

%% Local functions
function [r, audit] = prepareRecord(filePath, name, cfg)
    loaded = load(filePath, 'meas');
    assert(isfield(loaded, 'meas'), 'Missing meas in %s.', filePath);
    m = loaded.meas;
    assert(all(isfield(m, {'Time','Current','Voltage'})), 'Missing required meas fields.');
    t = double(m.Time(:)); I = double(m.Current(:)); V = double(m.Voltage(:));
    assert(numel(t) == numel(I) && numel(t) == numel(V));
    N = numel(t);
    Ah = optionalField(m, 'Ah', N);
    temp = optionalField(m, 'Battery_Temp_degC', N);
    chamber = optionalField(m, 'Chamber_Temp_degC', N);
    finite = isfinite(t) & isfinite(I) & isfinite(V);
    removed = sum(~finite);
    t=t(finite); I=I(finite); V=V(finite); Ah=Ah(finite);
    temp=temp(finite); chamber=chamber(finite);
    assert(numel(t) >= 2 && all(diff(t) >= 0), ...
        'Timestamps must be nondecreasing in %s.', filePath);
    [~, keep] = unique(t, 'last');
    duplicates = numel(t)-numel(keep);
    t=t(keep); I=I(keep); V=V(keep); Ah=Ah(keep);
    temp=temp(keep); chamber=chamber(keep);
    Q = -cumtrapz(t, I)/3600;
    Qlogged = Ah(1)-Ah;
    lastDrive = find(abs(I) > cfg.zeroCurrent_A, 1, 'last');
    assert(~isempty(lastDrive) && any(I < -cfg.zeroCurrent_A), ...
        'No discharge activity in %s.', filePath);
    originalEnd = t(end);
    index = 1:lastDrive;            % Preserve initial and internal driving stops
    t=t(index); I=I(index); V=V(index); Q=Q(index);
    Qlogged=Qlogged(index); temp=temp(index); chamber=chamber(index);
    grid = (t(1):cfg.dt_s:t(end))';
    values = interp1(t, [I V Q Qlogged temp chamber], grid, 'linear');
    gapRows = find(diff(t) > cfg.maxInterpolationGap_s);
    for gapIndex = gapRows(:)'
        inside = grid > t(gapIndex) & grid < t(gapIndex+1);
        values(inside,:) = NaN;
    end
    r.name = name; r.sourceFile = filePath;
    r.t=grid; r.I=values(:,1); r.V=values(:,2); r.Q=values(:,3);
    r.Qlogged=values(:,4); r.Temp=values(:,5); r.Chamber=values(:,6);
    audit.Cycle = string(name); audit.SourceFile = string(filePath);
    audit.OriginalRows = N; audit.RemovedNonfiniteRows = removed;
    audit.RemovedDuplicateTimes = duplicates;
    audit.DriveElapsed_s = t(end)-t(1);
    audit.TrimmedFinalRest_s = originalEnd-t(end);
    audit.MedianRawInterval_s = median(diff(t));
    audit.GapsExcluded = numel(gapRows);
    audit.GridCoverage_pct = 100*mean(isfinite(r.I));
    audit.NetChargeRemoved_Ah = Q(end);
    audit.LoggedChargeRemoved_Ah = Qlogged(end);
    audit.MaxCounterDifference_Ah = max(abs(Q-Qlogged));
end

function value = optionalField(m, field, N)
    value = nan(N,1);
    if isfield(m, field) && numel(m.(field)) == N
        rawValue = m.(field);
        value = double(rawValue(:));
    end
end

function [first, last] = contiguousRuns(valid)
    changes = diff([false; valid(:); false]);
    first = find(changes == 1);
    last = find(changes == -1)-1;
end

function rolling = rollingMoments(r, cfg)
    rolling = nan(numel(r.t), 4);
    window = round(cfg.rollingWindow_s/cfg.dt_s);
    [first, last] = contiguousRuns(isfinite(r.I) & isfinite(r.V));
    for part = 1:numel(first)
        index = first(part):last(part);
        if numel(index) < window, continue; end
        current = r.I(index); voltage = r.V(index);
        values = [movmean(current,[window-1 0]), movvar(current,[window-1 0],1), ...
                  movmean(voltage,[window-1 0]), movvar(voltage,[window-1 0],1)];
        values(1:window-1,:) = NaN;  % Display only complete trailing windows
        rolling(index,:) = values;
    end
end

function expanding = expandingMoments(r)
    % Means and variances over all observed grid samples up to each time.
    valid=isfinite(r.I) & isfinite(r.V);
    observed=[r.I(valid),r.V(valid)]; N=(1:sum(valid))';
    mu=cumsum(observed,1)./N;
    variance=max(cumsum(observed.^2,1)./N-mu.^2,0);
    expanding=nan(numel(r.t),4);
    expanding(valid,:)=[mu(:,1),variance(:,1),mu(:,2),variance(:,2)];
end

function row = signalSummary(cycle, scope, signal, x, dt)
    x=x(:); mu=mean(x); variance=var(x,1); sd=sqrt(variance);
    percentiles = empiricalQuantile(x, [0.01 0.05 0.5 0.95 0.99]);
    row.Cycle=string(cycle); row.Scope=string(scope); row.Signal=string(signal);
    row.N=numel(x); row.Observed_s=numel(x)*dt;
    row.Mean=mu; row.Variance=variance; row.SD=sd;
    row.RMS=sqrt(mean(x.^2)); row.Min=min(x); row.P01=percentiles(1);
    row.P05=percentiles(2); row.Median=percentiles(3);
    row.P95=percentiles(4); row.P99=percentiles(5); row.Max=max(x);
    row.Skewness=NaN; row.Kurtosis=NaN; row.ExcessKurtosis=NaN;
    row.Beyond3SD_pct=NaN;
    if sd > eps(max(abs(x)))
        z=(x-mu)/sd;
        row.Skewness=mean(z.^3); row.Kurtosis=mean(z.^4);
        row.ExcessKurtosis=row.Kurtosis-3;
        row.Beyond3SD_pct=100*mean(abs(z)>3);
    end
end

function q = empiricalQuantile(x, probabilities)
    x=sort(x(:)); position=1+(numel(x)-1)*probabilities;
    lower=floor(position); upper=ceil(position); fraction=position-lower;
    q=reshape(x(lower),size(position)).*(1-fraction) + ...
      reshape(x(upper),size(position)).*fraction;
end

function value = covarianceAtLags(y, x, lags)
    % Cyx(k) = (1/N) sum (y(j+k)-mean(y))*(x(j)-mean(x)).
    % Each pair is from one contiguous block. Denominator N gives the biased estimate.
    y=y(:)-mean(y); x=x(:)-mean(x); N=numel(x);
    value=zeros(size(lags));
    for j=1:numel(lags)
        k=lags(j);
        if k >= 0
            value(j)=sum(y(1+k:end).*x(1:end-k))/N;
        else
            value(j)=sum(y(1:end+k).*x(1-k:end))/N;
        end
    end
end

function rho = correlationValue(x, y)
    rho=NaN;
    if numel(x) < 2, return; end
    denominator=std(x,1)*std(y,1);
    if denominator > 0
        rho=covarianceAtLags(y,x,0)/denominator;
    end
end

function d = screenSignal(x, floorScale, blockSize, cfg)
    blocks=reshape(x, blockSize, cfg.subblocks);
    means=mean(blocks,1); variances=var(blocks,1,1);
    scale=max(std(x,1),floorScale);
    d.meanSpan=(max(means)-min(means))/scale;
    d.varianceRatio=(max(variances)+floorScale^2)/(min(variances)+floorScale^2);
    lags=round(cfg.covarianceLags_s/cfg.dt_s);
    covariances=zeros(cfg.subblocks,numel(lags));
    for block=1:cfg.subblocks
        covariances(block,:)=covarianceAtLags(blocks(:,block),blocks(:,block),lags);
    end
    spread=max(covariances,[],1)-min(covariances,[],1);
    d.covarianceChange=max(spread)/scale^2;
    d.score=max([d.meanSpan/cfg.maxMeanSpan_SD, ...
        log(d.varianceRatio)/log(cfg.maxVarianceRatio), ...
        d.covarianceChange/cfg.maxCovarianceChange]);
    d.pass=d.score <= 1;
end

function change = crossCovarianceChange(I, V, blockSize, cfg)
    Ib=reshape(I,blockSize,cfg.subblocks);
    Vb=reshape(V,blockSize,cfg.subblocks);
    positive=round(cfg.covarianceLags_s/cfg.dt_s);
    lags=[-fliplr(positive),0,positive];
    values=zeros(cfg.subblocks,numel(lags));
    for block=1:cfg.subblocks
        values(block,:)=covarianceAtLags(Vb(:,block),Ib(:,block),lags);
    end
    scale=max(std(I,1),cfg.currentScaleFloor_A)* ...
          max(std(V,1),cfg.voltageScaleFloor_V);
    change=max(max(values,[],1)-min(values,[],1))/scale;
end

function windows = screenWindows(r, cfg)
    rows={};
    for duration=cfg.localWindow_s
        blockSize=round(duration/(cfg.subblocks*cfg.dt_s));
        window=cfg.subblocks*blockSize; hop=blockSize;
        assert(blockSize > max(round(cfg.covarianceLags_s/cfg.dt_s)));
        for start=1:hop:numel(r.t)-window+1
            index=start:start+window-1;
            I=r.I(index); V=r.V(index);
            if any(~isfinite(I) | ~isfinite(V)), continue; end
            residual=detrend(V,1);
            a=screenSignal(I,cfg.currentScaleFloor_A,blockSize,cfg);
            b=screenSignal(V,cfg.voltageScaleFloor_V,blockSize,cfg);
            c=screenSignal(residual,cfg.voltageScaleFloor_V,blockSize,cfg);
            crossRaw=crossCovarianceChange(I,V,blockSize,cfg);
            crossResidual=crossCovarianceChange(I,residual,blockSize,cfg);
            row.Cycle=string(r.name); row.Window_s=window*cfg.dt_s;
            row.Start_s=r.t(index(1)); row.End_s=r.t(index(end));
            row.Qmin_Ah=min(r.Q(index)); row.Qmax_Ah=max(r.Q(index));
            row.Qmean_Ah=mean(r.Q(index));
            row.MeanBatteryTemp_C=mean(r.Temp(index),'omitnan');
            row.BatteryTempSpan_C=max(r.Temp(index))-min(r.Temp(index));
            row.SDCurrent_A=std(I,1);
            row.I_MeanSpan_SD=a.meanSpan; row.I_VarianceRatio=a.varianceRatio;
            row.I_CovarianceChange=a.covarianceChange;
            row.V_MeanSpan_SD=b.meanSpan; row.V_VarianceRatio=b.varianceRatio;
            row.V_CovarianceChange=b.covarianceChange;
            row.Vd_MeanSpan_SD=c.meanSpan; row.Vd_VarianceRatio=c.varianceRatio;
            row.Vd_CovarianceChange=c.covarianceChange;
            row.RawCrossCovarianceChange=crossRaw;
            row.ResidualCrossCovarianceChange=crossResidual;
            row.RawScore=max([a.score,b.score,crossRaw/cfg.maxCovarianceChange]);
            row.ResidualScore=max([a.score,c.score,crossResidual/cfg.maxCovarianceChange]);
            row.BestScore=min(row.RawScore,row.ResidualScore);
            row.CurrentCandidate=a.pass; row.VoltageCandidate=b.pass;
            row.DetrendedVoltageCandidate=c.pass;
            row.RawJointCandidate=row.RawScore<=1;
            row.ResidualJointCandidate=row.ResidualScore<=1;
            row.ExcitedForModelling=row.SDCurrent_A>=cfg.minimumExcitation_A;
            rows{end+1}=row; %#ok<AGROW>
        end
    end
    assert(~isempty(rows), 'No gap-free local windows for %s. Reduce cfg.localWindow_s.',r.name);
    windows=struct2table(vertcat(rows{:}));
end

function selected = selectInterval(windows, cfg)
    % Prefer an excited passing interval, then a matched charge band, then length.
    eligible=(windows.RawJointCandidate | windows.ResidualJointCandidate) & ...
        windows.ExcitedForModelling;
    pool=windows(eligible,:);
    if isempty(pool)
        pool=windows;                   % Preserve a diagnostic example for review
    end
    matched=pool.Qmin_Ah>=cfg.matchedCharge_Ah(1) & ...
            pool.Qmax_Ah<=cfg.matchedCharge_Ah(2);
    if any(matched), pool=pool(matched,:); end
    if any(eligible)
        pool=sortrows(pool,{'Window_s','BestScore'},{'descend','ascend'});
    else
        pool=sortrows(pool,'BestScore');
    end
    selected=pool(1,:);
    selected.InMatchedChargeBand=selected.Qmin_Ah>=cfg.matchedCharge_Ah(1) && ...
        selected.Qmax_Ah<=cfg.matchedCharge_Ah(2);
    selected.Decision="Review required";
    if selected.ResidualJointCandidate && selected.ExcitedForModelling
        selected.Decision="Candidate after voltage detrending";
    end
    if selected.RawJointCandidate && selected.ExcitedForModelling
        selected.Decision="Candidate for raw current and voltage";
    end
end

function drawComparison(records, chargeTable, cfg)
    colors=lines(numel(records)); labels={records.name};
    f=figure('Name','Drive time histories','Color','w');
    tiledlayout(numel(records),2,'TileSpacing','compact');
    for j=1:numel(records)
        r=records(j);
        nexttile; plot(r.t/60,r.I,'Color',colors(j,:)); grid on
        ylabel([r.name '  I (A)'],'Interpreter','none'); xlabel('Time (min)');
        nexttile; plot(r.t/60,r.V,'Color',colors(j,:)); grid on
        ylabel('Voltage (V)'); xlabel('Time (min)');
    end
    saveFigure(f,'01_time_histories',cfg);

    f=figure('Name','Rolling moments','Color','w');
    tiledlayout(numel(records),2,'TileSpacing','compact');
    for j=1:numel(records)
        r=records(j);
        nexttile; yyaxis left; plot(r.t/60,r.rolling(:,1)); ylabel('Mean I (A)');
        yyaxis right; plot(r.t/60,r.rolling(:,2)); ylabel('Variance I (A^2)');
        title(r.name,'Interpreter','none'); xlabel('Time (min)'); grid on
        nexttile; yyaxis left; plot(r.t/60,r.rolling(:,3)); ylabel('Mean V (V)');
        yyaxis right; plot(r.t/60,r.rolling(:,4)); ylabel('Variance V (V^2)');
        xlabel('Time (min)'); grid on
    end
    sgtitle(sprintf('Complete trailing windows of %.0f s',cfg.rollingWindow_s));
    saveFigure(f,'02_rolling_moments',cfg);

    f=figure('Name','Distributions and Gaussian quantiles','Color','w');
    tiledlayout(2,2,'TileSpacing','compact');
    for signal=1:2
        if signal==1, field='I'; unit='Current (A)'; else, field='V'; unit='Voltage (V)'; end
        allValues=[];
        for j=1:numel(records)
            x=records(j).(field); allValues=[allValues;x(isfinite(x))]; %#ok<AGROW>
        end
        edges=linspace(min(allValues),max(allValues),81);
        if edges(1)==edges(end), edges=linspace(edges(1)-0.5,edges(1)+0.5,81); end
        nexttile(signal); hold on
        for j=1:numel(records)
            x=records(j).(field); x=x(isfinite(x));
            histogram(x,edges,'Normalization','pdf','DisplayStyle','stairs', ...
                'EdgeColor',colors(j,:),'LineWidth',1.2);
        end
        xlabel(unit); ylabel('Density'); grid on; legend(labels,'Interpreter','none');
        nexttile(signal+2); hold on
        for j=1:numel(records)
            x=records(j).(field); x=x(isfinite(x));
            normalQuantilePlot(x,colors(j,:));
        end
        plot([-3.2 3.2],[-3.2 3.2],'k--','HandleVisibility','off');
        xlabel('Standard Gaussian quantile'); ylabel(['Standardized ' unit]); grid on
    end
    saveFigure(f,'03_distributions_and_qq',cfg);

    f=figure('Name','Statistics at comparable charge removed','Color','w');
    tiledlayout(2,1,'TileSpacing','compact');
    for signal=1:2
        nexttile; hold on
        for j=1:numel(records)
            rows=chargeTable.Cycle==string(records(j).name);
            q=(chargeTable.Qlow_Ah(rows)+chargeTable.Qhigh_Ah(rows))/2;
            if signal==1, y=chargeTable.MeanCurrent_A(rows); else, y=chargeTable.MeanVoltage_V(rows); end
            plot(q,y,'-o','Color',colors(j,:),'LineWidth',1.2);
        end
        xlabel('Net charge removed (Ah)'); grid on
        if signal==1, ylabel('Mean current (A)'); else, ylabel('Mean voltage (V)'); end
        legend(labels,'Interpreter','none');
    end
    saveFigure(f,'04_charge_band_comparison',cfg);

    f=figure('Name','Expanding time averages','Color','w');
    tiledlayout(2,2,'TileSpacing','compact');
    names={'Cumulative mean I (A)','Cumulative variance I (A^2)', ...
           'Cumulative mean V (V)','Cumulative variance V (V^2)'};
    for column=1:4
        nexttile; hold on
        for j=1:numel(records)
            plot(records(j).t/60,records(j).cumulative(:,column),'Color',colors(j,:));
        end
        xlabel('Time (min)'); ylabel(names{column}); grid on
        legend(labels,'Interpreter','none');
    end
    saveFigure(f,'06_expanding_time_averages',cfg);
end

function normalQuantilePlot(x, color)
    scale=std(x,1);
    if scale <= eps(max(abs(x))), return; end
    probabilities=linspace(0.001,0.999,399);
    gaussian=sqrt(2)*erfinv(2*probabilities-1);
    measured=(empiricalQuantile(x,probabilities)-mean(x))/scale;
    plot(gaussian,measured,'Color',color,'LineWidth',1.2);
end

function drawLocalDiagnostics(r, cfg)
    selected=r.selected;
    if isempty(selected), return; end
    index=r.t>=selected.Start_s & r.t<=selected.End_s;
    t=r.t(index); I=r.I(index); V=r.V(index); residual=detrend(V,1);
    lag=0:min(round(cfg.maxPlotLag_s/cfg.dt_s),floor(numel(t)/3));
    covarianceI=covarianceAtLags(I,I,lag);
    covarianceV=covarianceAtLags(residual,residual,lag);
    scaleI=var(I,1); scaleV=var(residual,1);
    f=figure('Name',[r.name ' selected local interval'],'Color','w');
    tiledlayout(3,2,'TileSpacing','compact');
    nexttile; plot(t,I); ylabel('Current (A)'); xlabel('Time from file start (s)'); grid on
    nexttile; plot(t,V,t,V-residual,'--'); ylabel('Voltage (V)'); grid on
    xlabel('Time from file start (s)'); legend('Measured','Local fitted line');
    nexttile; hold on
    if scaleI>0, plot(lag*cfg.dt_s,covarianceI/scaleI); end
    if scaleV>0, plot(lag*cfg.dt_s,covarianceV/scaleV); end
    xlabel('Lag (s)'); ylabel('Normalized autocovariance'); grid on
    legend('Current','Detrended voltage');
    nexttile;
    crossLags=[-fliplr(lag(2:end)),lag];
    cross=covarianceAtLags(residual,I,crossLags);
    denominator=std(I,1)*std(residual,1);
    if denominator>0, plot(crossLags*cfg.dt_s,cross/denominator); end
    xlabel('Lag (s), positive means voltage follows current');
    ylabel('Normalized cross-covariance'); grid on
    nexttile; normalQuantilePlot(I,[0 0.45 0.74]); hold on
    plot([-3.2 3.2],[-3.2 3.2],'k--'); grid on
    xlabel('Standard Gaussian quantile'); ylabel('Standardized current');
    nexttile; normalQuantilePlot(residual,[0.85 0.33 0.10]); hold on
    plot([-3.2 3.2],[-3.2 3.2],'k--'); grid on
    xlabel('Standard Gaussian quantile'); ylabel('Standardized detrended voltage');
    sgtitle(sprintf('%s  %.1f to %.1f s  %s',r.name,t(1),t(end),char(selected.Decision)), ...
        'Interpreter','none');
    saveFigure(f,['05_local_' r.name],cfg);
end

function saveFigure(f, name, cfg)
    set(f,'Position',[80 80 1100 850]);
    if cfg.saveFigures
        exportgraphics(f,fullfile(cfg.outputFolder,[name '.png']),'Resolution',150);
    end
end
