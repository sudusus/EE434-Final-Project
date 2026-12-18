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
    opts.UpsampleFactor (1,1) double {mustBeInteger, mustBePositive} = 8
end

t = rxStream.Time(:);
x = real(rxStream.Data(:));

if numel(t) < 2
    error("rxStream must contain at least two samples.");
end

dt = median(diff(t));
ui = 1 / symbolRate;
samplesPerUI = max(1, round(ui / dt));
dtExact = ui / samplesPerUI;

% Resample onto an exact integer-samples-per-UI grid to prevent clock slip
if abs(dt - dtExact) > 1e-12 * dtExact || any(abs(diff(t) - dt) > 1e-9 * dt)
    tUniform = (t(1) : dtExact : t(end)).';
    x = interp1(t, x, tUniform, "pchip");
    t = tUniform;
    dt = dtExact;
end

% Rough level and threshold estimate to detect transitions for alignment
sortedAll = sort(x);
splitsAll = round(linspace(1, numel(sortedAll) + 1, 5));
roughLevels = zeros(4, 1);
for k = 1:4
    idx = splitsAll(k):(splitsAll(k + 1) - 1);
    roughLevels(k) = mean(sortedAll(idx));
end
roughThr = (roughLevels(1:end-1) + roughLevels(2:end)) / 2;

% Find mean crossing offset modulo 1 UI to center the eye across channels
allCrossings = [];
for k = 1:3
    allCrossings = [allCrossings; localCrossings(t, x, roughThr(k))]; %#ok<AGROW>
end

if ~isempty(allCrossings)
    phase = 2 * pi * mod(allCrossings - t(1), ui) / ui;
    meanDelay = mod(atan2(mean(sin(phase)), mean(cos(phase))) * ui / (2 * pi), ui);
    offsetSamples = round(meanDelay / dt);
else
    offsetSamples = 0;
end

% Trim the front instead of circshift to align transitions without wrap-around
xAligned = x(offsetSamples + 1 : end);
tAligned = t(offsetSamples + 1 : end);

samplesPerTrace = max(2, round(opts.TraceLengthUI * samplesPerUI));

if opts.Plot
    % Shift by an extra 0.5 UI (via trimming) so a full eye is centered at t = 0
    shiftTotal = mod(offsetSamples - round(samplesPerUI / 2), samplesPerUI);
    xPlot = x(shiftTotal + 1 : end);

    % Drop any partial trailing trace so eyediagram gets whole traces only
    nComplete = floor(numel(xPlot) / samplesPerTrace) * samplesPerTrace;
    xPlot = xPlot(1 : nComplete);

    % Bandlimited sinc interpolation for a smooth eye diagram
    if opts.UpsampleFactor > 1
        xPlot = sincUpsample(xPlot, opts.UpsampleFactor);
        samplesPerTracePlot = samplesPerTrace * opts.UpsampleFactor;
    else
        samplesPerTracePlot = samplesPerTrace;
    end

    figure;
    eyediagram(xPlot, samplesPerTracePlot, 2 * ui);
    title("PAM4 Eye Diagram");
    xlabel("Time");
    ylabel("Amplitude");
end

% Estimate PAM4 levels from samples near the center of each UI
centerIdx = round(samplesPerUI / 2) : samplesPerUI : numel(xAligned);
centerIdx = centerIdx(centerIdx >= 1 & centerIdx <= numel(xAligned));
centerSamples = xAligned(centerIdx);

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
    tc = localCrossings(tAligned, xAligned, thresholds(k));
    if isempty(tc)
        continue
    end

    ideal = round((tc - tAligned(1)) / ui) * ui + tAligned(1);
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
metrics.time = tAligned;
metrics.signal = xAligned;

end

function y = sincUpsample(x, L)
    % Exact bandlimited sinc interpolation via FFT zero-padding.
    N = numel(x);
    X = fft(x);
    M = N * L;
    Y = zeros(M, 1);

    half = floor(N / 2);
    Y(1 : half + 1) = X(1 : half + 1);
    Y(M - (N - half - 2) : M) = X(half + 2 : N);

    % Split the Nyquist bin for even N to preserve Hermitian symmetry
    if mod(N, 2) == 0
        Y(half + 1) = Y(half + 1) / 2;
        Y(M - half + 1) = X(half + 1) / 2;
    end

    y = real(ifft(Y)) * L;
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