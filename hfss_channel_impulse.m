function channelImpulse = hfss_channel_impulse(fileName, taperAmount)


arguments (Input)
    fileName (1,1) string
    taperAmount (1,1) double = 1
end

arguments (Output)
    channelImpulse (1,1) timeseries
end

%% Read the mode 1 forward transmission
network = sparameters(fileName);
[f, order] = sort(network.Frequencies(:));
Hmeasured = reshape(network.Parameters(4,1,order), [], 1);

%% Add the DC estimate
% The supplied HFSS file starts at 1 GHz; DC is not measured.
Hdc = real(Hmeasured(1));
positiveRows = f > 0;
fWithDC = [0; f(positiveRows)];
HwithDC = [Hdc; Hmeasured(positiveRows)];

%% Interpolate to a uniform frequency grid
numberOfIntervals = ceil(f(end)/median(diff(f)));
fUniform = linspace(0,f(end),numberOfIntervals+1).';
df = fUniform(2)-fUniform(1);

Hpositive = interp1(fWithDC,real(HwithDC),fUniform,'linear') + ...
    1i*interp1(fWithDC,imag(HwithDC),fUniform,'linear');

%% Apply the optional high-frequency taper
q = min(max((fUniform/fUniform(end)-0.8)/0.2,0),1);
frequencyWindow = 1-taperAmount*0.5*(1-cos(pi*q));
Hused = Hpositive.*frequencyWindow;

%% Convert to time-domain samples
HtwoSided = [Hused; conj(Hused(end:-1:2))];
N = numel(HtwoSided);
dt = 1/(N*df);

hDiscrete = real(ifft(HtwoSided));
hSampled = fftshift(hDiscrete)./dt;
time = (-floor(N/2):floor(N/2)).'*dt;

%% Return the response expected by apply_channel
channelImpulse = timeseries(hSampled,time,'Name','HFSS_Mode1_Impulse');
channelImpulse.TimeInfo.Units = 'seconds';
channelImpulse.DataInfo.Units = '1/s';
channelImpulse.UserData = struct('InputChannel',1,'OutputChannel',4, ...
    'DCValue',Hdc,'TaperAmount',taperAmount,'FrequencyStep_Hz',df);
end
