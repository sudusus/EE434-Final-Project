function channelImpulse = hfss_channel_impulse(fileName)
% EE434 - Mode 1 impulse response from HFSS S-parameters
% Channels 1 and 4 correspond to HFSS 1:1 and 2:1.
% Other channels are matched to their reference impedances.
% Requires RF Toolbox.

%% Read mode 1 forward transmission
network = sparameters(fileName);
[f, order] = sort(network.Frequencies(:));
S21 = reshape(network.Parameters(4,1,order),[],1);

%% Estimate DC
% The HFSS sweep starts above zero, so DC is estimated.
Hdc = real(S21(1));
positiveRows = f > 0;
fWithDC = [0; f(positiveRows)];
HwithDC = [Hdc; S21(positiveRows)];

%% Interpolate onto a uniform frequency grid
numberOfIntervals = ceil(f(end)/median(diff(f)));
fUniform = linspace(0,f(end),numberOfIntervals+1).';
df = fUniform(2)-fUniform(1);

Hpositive = interp1(fWithDC,real(HwithDC),fUniform,'linear') + ...
    1i*interp1(fWithDC,imag(HwithDC),fUniform,'linear');

%% Calculate the impulse response
HtwoSided = [Hpositive; conj(Hpositive(end:-1:2))];
N = numel(HtwoSided);
dt = 1/(N*df);
time = (0:N-1).'*dt;

hDiscrete = real(ifft(HtwoSided));

% apply_channel multiplies the convolution by dtImp.
hContinuous = hDiscrete./dt;

% Preserve the original periodic IFFT record with time starting at zero.
channelImpulse = timeseries(hContinuous,time,'Name','HFSS_Mode1_Impulse');
channelImpulse.TimeInfo.Units = 'seconds';
channelImpulse.DataInfo.Units = '1/s';
end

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
