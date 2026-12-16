
clear; close all; clc;

%% Settings
bitRate = 10e9;         % Example data rate: 10 Gb/s
numberOfBits = 1000;
signalAmplitude = 1;    % NRZ levels: -1 and +1
rng(434);              % Repeat the same random sequence each run

%% Select the HFSS file and calculate the mode 1 impulse
[file, folder] = uigetfile('*.s6p','Select the HFSS six-channel file');
fileName = fullfile(folder,file);
channelImpulse = hfss_channel_impulse(fileName);

%% Generate the transmitted waveform
% This is an ideal NRZ waveform sampled on the impulse response's time grid.
% The bit rate may be changed without forcing an integer samples-per-bit.
dt = channelImpulse.Time(2)-channelImpulse.Time(1);
bitPeriod = 1/bitRate;
bits = randi([0 1],numberOfBits,1);
numberOfSamples = floor(numberOfBits*bitPeriod/dt);
txTime = (0:numberOfSamples-1).'*dt;
bitIndex = min(floor(txTime/bitPeriod)+1,numberOfBits);
txData = signalAmplitude*(2*bits(bitIndex)-1);
symbolStream = timeseries(txData,txTime,'Name','Transmitted_Waveform');
symbolStream.TimeInfo.Units = 'seconds';

%% Pass the waveform through the channel
rxSymbols = apply_channel(channelImpulse,symbolStream);

%% Plot the impulse response
% Centering is for display only. The convolution uses the original IFFT order.
N = numel(channelImpulse.Data);
tCentered = (-floor(N/2):floor(N/2)).'*dt;
hCentered = fftshift(channelImpulse.Data);

figure('Name','Mode 1 impulse response','Color','w');
plot(tCentered*1e9,hCentered);
grid on;
xlabel('Time (ns)'); ylabel('Impulse response (1/s)');
title('Mode 1: HFSS 1:1 to 2:1');
xlim([-0.1 0.3]);

%% Plot transmitted and received waveforms after startup
[~, peakIndex] = max(abs(channelImpulse.Data));
mainDelay = channelImpulse.Time(peakIndex);
% Allow at least one complete impulse record before collecting eye traces.
startTime = ceil(channelImpulse.Time(end)/bitPeriod)*bitPeriod;

figure('Name','Channel input and output','Color','w');
plot(symbolStream.Time*1e9,symbolStream.Data,'Color',[0.65 0.65 0.65]);
hold on;
plot(rxSymbols.Time*1e9,rxSymbols.Data,'b');
grid on;
xlabel('Time (ns)'); ylabel('Wave amplitude');
legend('Transmitted','Received');
title('NRZ waveform before and after the mode 1 channel');
xlim([startTime startTime+10*bitPeriod]*1e9);

%% Plot the received eye over two bit periods
% Align traces using the main impulse peak and omit the startup region.
% Each column is one two-bit trace. Interpolation is used only for plotting.
eyeOffsets = linspace(0,2*bitPeriod,129).';
eyeStarts = (startTime+mainDelay:bitPeriod: ...
    rxSymbols.Time(end)-2*bitPeriod).';
eyeTimes = bsxfun(@plus,eyeOffsets,eyeStarts.');
eyeData = interp1(rxSymbols.Time,rxSymbols.Data,eyeTimes,'linear');

figure('Name','Received eye diagram','Color','w');
plot(eyeOffsets/bitPeriod-1,eyeData,'b');
grid on;
xlabel('Time (UI)'); ylabel('Received wave amplitude');
title(sprintf('Mode 1 received eye at %.3g Gb/s',bitRate/1e9));
xlim([-1 1]);

%% Local functions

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
