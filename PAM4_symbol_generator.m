%% PAM4_SYMBOL_GENERATOR generates a uniformly sampled discrete PAM4 waveform
% with a defined transition time (fraction of UI), symbol rate, and number
% of symbols. prbsOrder is sized to produce a non-repeating bit sequence.

function symbolStream = PAM4_symbol_generator(transitionTime, ...
    symbolRate, symbols, samplesPerSymbol)

arguments (Input)
    transitionTime (1,1) double {mustBeGreaterThan(transitionTime, 0), ...
                                 mustBeLessThan(transitionTime, 0.5)}
    symbolRate (1,1) double {mustBePositive}
    symbols (1,1) double {mustBeInteger, mustBePositive}
    samplesPerSymbol (1,1) double {mustBeInteger, mustBePositive} = 50
end

arguments (Output)
    symbolStream timeseries
end

% Parameters
PAMOrder = 4;

% Uniform sampling
symbolPeriod = 1 / symbolRate;
sampleRate   = symbolRate * samplesPerSymbol;
samplePeriod = 1 / sampleRate;
totalSamples = symbols * samplesPerSymbol;
time         = (0:totalSamples-1).' * samplePeriod;

% Generate non-repeating PRBS bit sequence
numBits   = symbols * sqrt(PAMOrder);
prbsOrder = ceil(log2(numBits + 1));
bitSeq    = prbs(prbsOrder, numBits);

% Map bit pairs to Gray-coded PAM4 levels (-3, -1, 1, 3)
bitPairs = reshape(bitSeq, 2, []);
symInts  = bitPairs(1, :) * 2 + bitPairs(2, :);
levels   = pammod(symInts, PAMOrder, 0, "gray");

% Define piecewise-linear plateau corners for each symbol
halfTr   = (transitionTime * symbolPeriod) / 2;
symStart = (0:symbols-1) * symbolPeriod;

tCorners = [symStart + halfTr; symStart + symbolPeriod - halfTr];
tCorners = tCorners(:);
yCorners = repelem(levels(:), 2);

% Sample onto the uniform time grid
signal = interp1(tCorners, yCorners, time, "linear", "extrap");

% Clamp the leading/trailing half-transitions to the first/last symbol
signal(time < tCorners(1))   = levels(1);
signal(time > tCorners(end)) = levels(end);

% Return timeseries
symbolStream = timeseries(signal./3, time, "Name", "PAM4_Waveform");
end