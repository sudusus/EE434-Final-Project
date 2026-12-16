%% PAM4_SYMBOL_GENERATOR generates a uniformly sampled discrete PAM4 waveform
% with a defined transition time (fraction of UI), symbol rate, and number
% of symbols. prbsOrder is sized to produce a non-repeating bit sequence.

function symbolStream = PAM4_symbol_generator(transitionTime, ...
    symbolRate, symbols, samplePeriod)

arguments (Input)
    transitionTime (1,1) double {mustBeGreaterThan(transitionTime, 0), ...
                                 mustBeLessThan(transitionTime, 0.5)}
    symbolRate     (1,1) double {mustBePositive}
    symbols        (1,1) double {mustBeInteger, mustBePositive}
    samplePeriod   (1,1) double {mustBePositive}
end

arguments (Output)
    symbolStream timeseries
end

PAMOrder     = 4;
symbolPeriod = 1 / symbolRate;
totalTime    = symbols * symbolPeriod;

% Exact uniform grid matching channelImpulse.Time step
time = (0 : samplePeriod : totalTime - samplePeriod).';

% Non-repeating PRBS bit sequence
numBits   = symbols * 2;
prbsOrder = ceil(log2(numBits + 1));
bitSeq    = prbs(prbsOrder, numBits);

bitPairs = reshape(bitSeq, 2, []);
symInts  = bitPairs(1, :) * 2 + bitPairs(2, :);
levels   = pammod(symInts, PAMOrder, 0, "gray");

% Evaluate piecewise-linear corners directly on the exact dtImp grid
halfTr   = (transitionTime * symbolPeriod) / 2;
symStart = (0:symbols-1) * symbolPeriod;

tCorners = [symStart + halfTr; symStart + symbolPeriod - halfTr];
tCorners = tCorners(:);
yCorners = repelem(levels(:), 2);

signal = interp1(tCorners, yCorners, time, "linear", "extrap");
signal(time < tCorners(1))   = levels(1);
signal(time > tCorners(end)) = levels(end);

symbolStream = timeseries(signal, time, "Name", "PAM4_Waveform");
end