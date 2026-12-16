%% APPLY_CHANNEL Applies the channel described by the impulse response to the
% symbol stream via FFT-based linear convolution.

function rxSymbols = apply_channel(channelImpulse, symbolStream)

arguments (Input)
    channelImpulse (1,1) timeseries
    symbolStream   (1,1) timeseries
end

arguments (Output)
    rxSymbols (1,1) timeseries
end

% Extract uniform sample periods
dtSym = symbolStream.Time(2) - symbolStream.Time(1);
dtImp = channelImpulse.Time(2) - channelImpulse.Time(1);

% Resample symbolStream onto channelImpulse's time grid if needed
if abs(dtSym - dtImp) > 1e-15 * dtImp
    tSymGrid = (symbolStream.Time(1) : dtImp : symbolStream.Time(end)).';
    symbolStream = resample(symbolStream, tSymGrid);
end

x = symbolStream.Data(:);
h = channelImpulse.Data(:);

% Zero-pad to next power of 2 >= (Nx + Nh - 1) to prevent circular wrap-around
nConv = numel(x) + numel(h) - 1;
nFFT  = 2^nextpow2(nConv);

% Frequency-domain multiplication and inverse FFT
yFull = ifft(fft(x, nFFT) .* fft(h, nFFT), "symmetric") * dtImp;

% Trim zero-padding and trailing tail to match input symbolStream length
y = yFull(1:numel(x));

% Reconstruct time vector accounting for initial impulse delay t0
t0   = symbolStream.Time(1) + channelImpulse.Time(1);
time = t0 + (0:numel(y)-1).' * dtImp;

rxSymbols = timeseries(y, time, "Name", "Received_Waveform");
end