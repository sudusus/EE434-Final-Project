% MEASURE_EYE Plot an eye diagram and estimate PAM4 metrics from rxStream.
%
% metrics = measure_eye(rxStream, symbolRate)
% metrics = measure_eye(rxStream, symbolRate, Plot=false)

function metrics = measure_eye(rxStream, symbolRate, opts)

arguments
    rxStream (1,1) timeseries
    symbolRate (1,1) double {mustBePositive}
    opts.TraceLengthUI (1,1) double {mustBePositive} = 2
    opts.Plot (1,1) logical = true
end

t = rxStream.Time(:);
x = real(rxStream.Data(:));

if numel(t) < 2
    error("rxStream must contain at least two samples.");
end

% Force a uniform grid if needed
dt = median(diff(t));
if any(abs(diff(t) - dt) > 1e-9 * dt)
    tUniform = (t(1):dt:t(end)).';
    x = interp1(t, x, tUniform, "linear", "extrap");
    t = tUniform;
end

ui = 1 / symbolRate;
samplesPerUI = max(1, round(ui / dt));
samplesPerTrace = max(2, round(opts.TraceLengthUI * samplesPerUI));

if opts.Plot
    figure;
    eyediagram(x, samplesPerTrace, 2 * ui);
    title("PAM4 Eye Diagram");
    xlabel("Time");
    ylabel("Amplitude");
end

% Estimate PAM4 levels from samples near the center of each UI
centerIdx = round(samplesPerUI / 2) : samplesPerUI : numel(x);
centerIdx = centerIdx(centerIdx >= 1 & centerIdx <= numel(x));
centerSamples = x(centerIdx);

if numel(centerSamples) < 4
    error("Not enough symbols to estimate PAM4 levels.");
end

sortedCenters = sort(centerSamples);
splits = round(linspace(1, numel(sortedCenters) + 1, 5));

levelEst = zeros(4, 1);
for k = 1:4
    idx = splits(k):(splits(k + 1) - 1);
    levelEst(k) = mean(sortedCenters(idx));
end

eyeHeight = diff(levelEst);                         % 3 eye openings
thresholds = (levelEst(1:end-1) + levelEst(2:end)) / 2;

jitterRMS = nan(3, 1);
jitterPP = nan(3, 1);
eyeWidth = nan(3, 1);
jitter = cell(3, 1);

for k = 1:3
    tc = localCrossings(t, x, thresholds(k));
    if isempty(tc)
        continue
    end

    ideal = round((tc - t(1)) / ui) * ui + t(1);
    tie = tc - ideal;

    jitter{k} = tie;
    jitterRMS(k) = sqrt(mean(tie.^2));
    jitterPP(k) = max(tie) - min(tie);

    % Simple eye-width estimate from crossing spread
    eyeWidth(k) = max(ui - jitterPP(k), 0);
end

metrics = struct;
metrics.UI = ui;
metrics.samplesPerUI = samplesPerUI;
metrics.levels = levelEst;
metrics.thresholds = thresholds;
metrics.eyeHeight = eyeHeight;
metrics.eyeWidth = eyeWidth;
metrics.eyeWidthUI = eyeWidth / ui;
metrics.jitterRMS = jitterRMS;
metrics.jitterPP = jitterPP;
metrics.jitter = jitter;
metrics.time = t;
metrics.signal = x;

end

function tc = localCrossings(t, x, thr)
    s = x - thr;
    idx = find(s(1:end-1) .* s(2:end) <= 0 & x(1:end-1) ~= x(2:end));
    
    if isempty(idx)
        tc = [];
        return
    end
    
    den = x(idx + 1) - x(idx);
    valid = den ~= 0;
    idx = idx(valid);
    den = den(valid);
    
    tc = t(idx) + (thr - x(idx)) .* (t(idx + 1) - t(idx)) ./ den;
end