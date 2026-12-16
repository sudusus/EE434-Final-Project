% EE434 - Mode 1 impulse response from the HFSS six-channel file
% Requires RF Toolbox.
% HFSS channel order: 1:1, 1:2, 1:3, 2:1, 2:2, 2:3.
% Mode 1 uses original channels 1 and 4; other channels are matched to 50 ohms.

clear; close all; clc;

%% Settings
% 0 keeps the original band; 1 tapers the last 20% of the frequency band.
% Tapering reduces edge ringing but broadens the impulse response.
taperAmount = 1;
selectedPorts = [1 4];

%% Read the HFSS file and extract mode 1
[name, folder] = uigetfile('*.s6p','Select the HFSS six-channel file');
fileName = fullfile(folder,name);
network = sparameters(fileName);

[fMeasured, order] = sort(network.Frequencies(:));
SMode1 = network.Parameters(selectedPorts,selectedPorts,order);
referenceImpedance = network.Impedance;

% Local S21 is original S(4,1): HFSS 1:1 to 2:1.
% Columns are local S11, S21, S12, S22.
Hmeasured = reshape(SMode1,4,[]).';
labels = {'S11','S21','S12','S22'};

%% Estimate DC and interpolate to a uniform frequency grid
% This file starts at 1 GHz; the values below it are estimated.
% Replace Sdc with known real 2-by-2 DC values when available.
Sdc = real(SMode1(:,:,1));
positiveRows = fMeasured > 0;
fWithDC = [0; fMeasured(positiveRows)];
HwithDC = [reshape(Sdc,1,4); Hmeasured(positiveRows,:)];

numberOfIntervals = ceil(fMeasured(end)/median(diff(fMeasured)));
fUniform = linspace(0,fMeasured(end),numberOfIntervals+1).';
df = fUniform(2)-fUniform(1);
Hpositive = interp1(fWithDC,real(HwithDC),fUniform,'linear') + ...
    1i*interp1(fWithDC,imag(HwithDC),fUniform,'linear');

%% Optional high-frequency taper
q = min(max((fUniform/fUniform(end)-0.8)/0.2,0),1);
frequencyWindow = 1-taperAmount*0.5*(1-cos(pi*q));
Hused = bsxfun(@times,Hpositive,frequencyWindow);

%% Calculate the four mode 1 impulse responses
HtwoSided = [Hused; conj(Hused(end:-1:2,:))];
N = size(HtwoSided,1);
dt = 1/(N*df);
t = (0:N-1).'*dt;
timeWindow = 1/df;

% Retain the untapered response for comparison.
HrawTwoSided = [Hpositive; conj(Hpositive(end:-1:2,:))];
hRawDiscrete = real(ifft(HrawTwoSided,[],1));
hRawCentered = fftshift(hRawDiscrete,1);

hDiscrete = real(ifft(HtwoSided,[],1));
hContinuous = hDiscrete./dt;
tCentered = (-floor(N/2):floor(N/2)).'*dt;
hCenteredDiscrete = fftshift(hDiscrete,1);
hCenteredContinuous = fftshift(hContinuous,1);

% Forward-transmission responses for mode 1.
h21Discrete = hDiscrete(:,2);
h21Continuous = hContinuous(:,2);
h21Centered = hCenteredDiscrete(:,2);

%% Plot mode 1 transmission and the discrete impulse response
figure('Name','HFSS mode 1 forward response','Color','w');

subplot(3,1,1);
plot(fMeasured/1e9,20*log10(max(abs(Hmeasured(:,2)),1e-15)));
grid on;
xlabel('Frequency (GHz)'); ylabel('S21 (dB)');
title('Mode 1 transmission: HFSS 1:1 to 2:1');

subplot(3,1,2);
plot(tCentered*1e9,hRawCentered(:,2),'Color',[0.65 0.65 0.65]);
hold on;
plot(tCentered*1e9,h21Centered,'b','LineWidth',1.1);
grid on;
xlabel('Time (ns)'); ylabel('Discrete impulse response');
title('Mode 1 forward impulse: complete time window');
legend('Original','Frequency taper');

% Zoom changes the display only; all time samples remain in the results.
subplot(3,1,3);
plot(tCentered*1e9,hRawCentered(:,2),'Color',[0.65 0.65 0.65]);
hold on;
plot(tCentered*1e9,h21Centered,'b','LineWidth',1.1);
grid on;
xlim([-0.1 0.3]);
xlabel('Time (ns)'); ylabel('Discrete impulse response');
title('Mode 1 forward impulse: main pulse');
legend('Original','Frequency taper');

%% Save the two-port file and numerical results
[folder, base] = fileparts(fileName);
outputBase = fullfile(folder,[base,'_mode1']);
s2pFileName = [outputBase,'.s2p'];
mode1Network = sparameters(SMode1,fMeasured,referenceImpedance);
% This .s2p contains the original selected data, without the taper.
rfwrite(mode1Network,s2pFileName);

% The IFFT record is periodic. Inspect centered time before constructing
% a causal convolution filter for an eye diagram.
save([outputBase,'_impulse.mat'],'fileName','selectedPorts','SMode1', ...
    'fMeasured','referenceImpedance','Sdc','fUniform','df','dt','timeWindow', ...
    't','tCentered','taperAmount','frequencyWindow','labels', ...
    'hDiscrete','hContinuous','hCenteredDiscrete','hCenteredContinuous', ...
    'h21Discrete','h21Continuous','h21Centered','s2pFileName', ...
    'hRawDiscrete','hRawCentered');

results = array2table([tCentered,hCenteredDiscrete,hRawCentered(:,2)],'VariableNames', ...
    {'Time_s','h11_discrete','h21_discrete','h12_discrete','h22_discrete','h21_original_discrete'});
writetable(results,[outputBase,'_impulse.csv']);
