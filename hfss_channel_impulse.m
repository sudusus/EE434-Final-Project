function channelImpulse = hfss_channel_impulse(fileName, numCascade)
% EE434 - Mode 1 impulse response from HFSS S-parameters
% Channels 1 and 4 correspond to HFSS 1:1 and 2:1.
% Other channels are matched to their reference impedances.
% Requires RF Toolbox.

arguments (Input)
    fileName   (1,1) string
    numCascade (1,1) double {mustBeInteger, mustBePositive} = 1
end

%% Read S-parameters and optionally cascade N identical sections
network = sparameters(fileName);
if numCascade > 1
    cascaded = network;
    for k = 2:numCascade
        cascaded = cascadesparams(cascaded, network);
    end
    network = cascaded;
end

%% Extract mode 1 forward transmission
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