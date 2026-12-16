% ------------------------------------------------------------------------
% Authors: A. Beverlin, P. Al-Atrash
% Date: 12/17/26
% Course: EE 434 - Signal Integrity
% Assignment: Study of Multimode Propagation in Microstrip
% Description: This code generates plots and eye diagrams needed to
% understand the effects of multi-mode propagation in Microstrip
% transmission lines. To that effect, a lossless channel with only one mode
% is simulated, followed by another lossless channel that allows for 
% multi-mode propagation. Then the lossless assumption is dropped and the
% effect of lossy channel is shown before and after equalization.
% ------------------------------------------------------------------------

clear all

% S-parameters for channel and signal parameters
channelPath = "./Sweep_DV3819.s6p";
transitionTime = 0.10;   % fraction of UI
symbolRate     = 10e9;   % symbols/sec
symbols        = 1000;
samplePeriod   = 1e-12;  % seconds

% Generate transmit waveform
txStream = PAM4_symbol_generator(transitionTime, symbolRate, symbols, samplePeriod);

% Build a channel impulse response from the S-parameter file
channelImpulse = hfss_channel_impulse(channelPath);

% Apply channel
rxStream = apply_channel(channelImpulse, txStream);

% Measure and plot eye
metrics = measure_eye(rxStream, symbolRate);

disp(metrics)

% Optional comparison plot
figure
plot(txStream.Time, txStream.Data, 'b')
hold on
plot(rxStream.Time, rxStream.Data, 'r')
grid on
xlabel("Time (s)")
ylabel("Amplitude")
legend("Tx", "Rx")
title("Transmit and Receive Waveforms")
