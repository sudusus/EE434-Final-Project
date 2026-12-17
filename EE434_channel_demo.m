% EE434 - Mode 1 HFSS channel test with a non-dispersive reference
% Select the two HFSS files when prompted. Both are treated as test cases.
% Uses the same bits, sample rate, transmitter and bandwidth for both files.
% A unit-gain pure-delay reference reveals numerical bandwidth effects.
% Requires RF Toolbox. No separate function files are needed.
% This code does not remove or de-embed physical HFSS port artifacts.

clear; close all; clc;

%% Transmitter settings (example values, replace with the actual transmitter)
bitRate = 10e9;
numberOfBits = 1000;
samplesPerBit = 64;
riseTime = 20e-12;     % Approximate 10-90% linear rise/fall time
signalAmplitude = 1;
rng(434);

%% Select both test files
[file1,folder1] = uigetfile({'*.s6p;*.s2p','HFSS Touchstone files'}, ...
    'Select the first HFSS test file');
[file2,folder2] = uigetfile({'*.s6p;*.s2p','HFSS Touchstone files'}, ...
    'Select the second HFSS test file');
fileNames = {fullfile(folder1,file1),fullfile(folder2,file2)};
fileLabels = {file1,file2};

for k = 1:2
    networks{k} = sparameters(fileNames{k});
    [freq{k},order] = sort(networks{k}.Frequencies(:));
    % Six-channel file: S(4,1). Two-channel fundamental export: S(2,1).
    outputChannel = networks{k}.NumPorts/2+1;
    forward{k} = reshape(networks{k}.Parameters(outputChannel,1,order),[],1);
    frequencySteps(k) = median(diff(freq{k}));
    maximumFrequency(k) = freq{k}(end);
end

%% Common time and frequency grid
% Oversampling improves time resolution without adding measured bandwidth.
dt = 1/(samplesPerBit*bitRate);
Fs = 1/dt;
commonBandwidth = min([maximumFrequency,Fs/2]);
% Do not create a time window longer than the coarser measured sweep supports.
N = 2*floor(Fs/(2*max(frequencySteps)));
df = Fs/N;
fPositive = (0:N/2).'*df;
bandIndices = fPositive <= commonBandwidth;
timeWindow = N*dt;

%% Generate one finite-rise NRZ waveform for all channel comparisons
bitPeriod = 1/bitRate;
bits = randi([0 1],numberOfBits,1);
payload = signalAmplitude*repelem(2*bits-1,samplesPerBit);
% Guards let apply_channel keep its original input-length output trimming.
% They retain the complete payload despite a negative impulse start time.
guardSamples = N;
x = [zeros(guardSamples,1); payload; zeros(guardSamples,1)];
riseSamples = max(1,round(1.25*riseTime/dt));
x = filter(ones(riseSamples,1)/riseSamples,1,x);
transmitterDelay = (riseSamples-1)*dt/2;
txTime = (0:numel(x)-1).'*dt;
symbolStream = timeseries(x,txTime,'Name','Transmitted_Waveform');
symbolStream.TimeInfo.Units = 'seconds';
payloadStart = guardSamples*dt;

%% Build measured channels and pure-delay controls
for k = 1:2
    f = freq{k};
    H = forward{k};
    % DC is estimated from the lowest-frequency point (10 MHz in these files).
    positiveRows = f > 0;
    fWithDC = [0; f(positiveRows)];
    HwithDC = [real(H(1)); H(positiveRows)];

    Hpositive = zeros(size(fPositive));
    Hpositive(bandIndices) = interp1(fWithDC,HwithDC, ...
        fPositive(bandIndices),'linear');
    % An even FFT has a unique real Nyquist bin; it is outside the data band.
    Hpositive(end) = real(Hpositive(end));

    % Fit only a constant delay, for control alignment. The measured channel
    % itself retains its original magnitude and nonlinear phase.
    fitIndices = f <= min(10e9,commonBandwidth);
    phaseFit = polyfit(f(fitIndices),unwrap(angle(H(fitIndices))),1);
    referenceDelay(k) = -phaseFit(1)/(2*pi);

    Hreference = zeros(size(fPositive));
    Hreference(bandIndices) = exp(-1i*2*pi* ...
        fPositive(bandIndices)*referenceDelay(k));
    Hreference(end) = real(Hreference(end));

    channelImpulse{k} = make_impulse(Hpositive,dt, ...
        sprintf('HFSS_Mode1_Test_%d',k));
    referenceImpulse{k} = make_impulse(Hreference,dt, ...
        sprintf('Pure_Delay_Control_%d',k));

    rxSymbols{k} = apply_channel(channelImpulse{k},symbolStream);
    rxReference{k} = apply_channel(referenceImpulse{k},symbolStream);

    % Collect steady-state two-bit traces after a full impulse window.
    firstBit = ceil((timeWindow+2*bitPeriod)/bitPeriod);
    eyeStarts = payloadStart + (firstBit:numberOfBits-2).'*bitPeriod + ...
        transmitterDelay + referenceDelay(k);
    eyeOffsets = linspace(0,2*bitPeriod,129).';
    eyeTimes = bsxfun(@plus,eyeOffsets,eyeStarts.');
    eyeMeasured{k} = interp1(rxSymbols{k}.Time,rxSymbols{k}.Data,eyeTimes,'linear');
    eyeReference{k} = interp1(rxReference{k}.Time,rxReference{k}.Data,eyeTimes,'linear');

    groupDelay{k} = -gradient(unwrap(angle(H)),2*pi*f);
end

%% Frequency diagnostics: do not infer modal propagation from the eye alone
figure('Name','Mode 1 frequency diagnostics','Color','w');
for k = 1:2
    subplot(2,2,k);
    plot(freq{k}/1e9,20*log10(max(abs(forward{k}),1e-15)));
    grid on; xlim([0 commonBandwidth/1e9]);
    xlabel('Frequency (GHz)'); ylabel('S21 (dB)');
    title(fileLabels{k},'Interpreter','none');

    subplot(2,2,k+2);
    plot(freq{k}/1e9,groupDelay{k}*1e12);
    hold on;
    plot([0 commonBandwidth]/1e9,[1 1]*referenceDelay(k)*1e12,'--');
    grid on; xlim([0 commonBandwidth/1e9]);
    xlabel('Frequency (GHz)'); ylabel('Group delay (ps)');
    legend('HFSS S21','Constant-delay control');
end

%% Impulses with physical time coordinates
figure('Name','Measured impulses versus pure-delay controls','Color','w');
for k = 1:2
    subplot(2,1,k);
    plot(channelImpulse{k}.Time*1e12,channelImpulse{k}.Data*dt);
    hold on;
    plot(referenceImpulse{k}.Time*1e12,referenceImpulse{k}.Data*dt,'--');
    grid on;
    xlim([-100 200]);
    xlabel('Time (ps)'); ylabel('Discrete impulse response');
    title(fileLabels{k},'Interpreter','none');
    legend('HFSS mode 1','Band-limited pure-delay control');
end

%% Eye diagrams with identical transmitter and bandwidth
figure('Name','HFSS and non-dispersive control eyes','Color','w');
for k = 1:2
    subplot(2,2,2*k-1);
    plot(eyeOffsets/bitPeriod-1,eyeMeasured{k},'b');
    grid on; xlim([-1 1]);
    xlabel('Time (UI)'); ylabel('Received wave amplitude');
    title(['HFSS: ',fileLabels{k}],'Interpreter','none');
    ylim([-1.5 1.5]*signalAmplitude);

    subplot(2,2,2*k);
    plot(eyeOffsets/bitPeriod-1,eyeReference{k},'b');
    grid on; xlim([-1 1]);
    xlabel('Time (UI)'); ylabel('Received wave amplitude');
    title('Synthetic unit-gain pure-delay control');
    ylim([-1.5 1.5]*signalAmplitude);
end

%% Local functions
function channelImpulse = make_impulse(Hpositive,dt,name)
% Center the physical impulse so pre-ringing is not a false late echo.
% The negative time origin is honored by apply_channel's existing t0 logic.
HtwoSided = [Hpositive; conj(Hpositive(end-1:-1:2))];
N = numel(HtwoSided);
h = fftshift(real(ifft(HtwoSided)))./dt;
time = (-N/2:N/2-1).'*dt;
channelImpulse = timeseries(h,time,'Name',name);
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
