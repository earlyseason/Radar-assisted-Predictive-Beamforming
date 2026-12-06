% STAGE12_SINGLE_FILE  Liu et al. (2020), reproduction stages 1 and 2.
% Copy this entire file into one MATLAB .m script and run that script.
% All required functions are local functions at the end of this file.
clear; clc;
cfg = s12_config();
rng(cfg.seed,'twister');
truth = s12_trajectory(cfg,true);
nominal = s12_trajectory(cfg,false);

N = numel(truth.t);
beamGain = zeros(1,N);
delayError = zeros(1,N);
dopplerError = zeros(1,N);
meas = cell(1,N);
for j = 1:N
    x = struct('theta',truth.theta(j),'d',truth.d(j), ...
        'v',truth.v(j),'beta',truth.beta(j));
    % Open-loop pointing from the initial state; EKF is added in stage 3.
    meas{j} = s12_measurement(x,nominal.theta(j),cfg.txPower,cfg,true);
    beamGain(j) = meas{j}.beamGain;
    delayError(j) = meas{j}.delay-meas{j}.delayMean;
    dopplerError(j) = meas{j}.doppler-meas{j}.dopplerMean;
end

j = round(N/2);
x = struct('theta',truth.theta(j),'d',truth.d(j), ...
    'v',truth.v(j),'beta',truth.beta(j));
aligned = s12_measurement(x,x.theta,cfg.txPower,cfg,false);
offset = s12_measurement(x,x.theta+5*pi/180,cfg.txPower,cfg,false);
fprintf('Epoch %d: 5 degree error, beam gain %.4f -> %.4f\n', ...
    truth.n(j),aligned.beamGain,offset.beamGain);
fprintf('Delay variance %.3e -> %.3e s^2\n', ...
    aligned.delayVariance,offset.delayVariance);
fprintf('Doppler variance %.3e -> %.3e Hz^2\n', ...
    aligned.dopplerVariance,offset.dopplerVariance);

figure('Name','Stage 1: true vehicle state');
subplot(2,2,1); plot(truth.t,truth.theta*180/pi); ylabel('Angle (deg)'); grid on;
subplot(2,2,2); plot(truth.t,truth.d); ylabel('Distance (m)'); grid on;
subplot(2,2,3); plot(truth.t,truth.v); ylabel('Speed (m/s)'); grid on;
subplot(2,2,4); plot(truth.t,abs(truth.beta)); ylabel('|beta|');
xlabel('Time (s)'); grid on;

figure('Name','Stage 2: beam mismatch and radar measurements');
subplot(3,1,1); plot(truth.t,beamGain); ylabel('|delta|^2'); grid on;
subplot(3,1,2); plot(truth.t,delayError*1e9); ylabel('Delay error (ns)'); grid on;
subplot(3,1,3); plot(truth.t,dopplerError); ylabel('Doppler error (Hz)');
xlabel('Time (s)'); grid on;

function cfg = s12_config()
cfg.fc = 30e9;
cfg.c = 299792458;
cfg.dt = 0.02;
cfg.duration = 2.5;
cfg.Nt = 32;
cfg.Nr = 32;
cfg.G = 10;
cfg.radarNoisePower = 1;
cfg.txPower = 10;  % 10 dB transmit SNR with unit radar noise power
cfg.sigmaTheta = 0.02*pi/180;
cfg.sigmaDistance = 0.2;
cfg.sigmaVelocity = 0.5;
cfg.sigmaBeta = 0.1;
cfg.a1 = 1;
cfg.a2 = 6.7e-7;
cfg.a3 = 2e4;
cfg.x0 = struct('theta',9.2*pi/180,'d',25, ...
    'v',20,'beta',0.5+0.5i);
cfg.seed = 2020;
end

function truth = s12_trajectory(cfg,addNoise)
N = round(cfg.duration/cfg.dt);
truth.n = 0:N;
truth.t = truth.n*cfg.dt;
truth.theta = zeros(1,N+1);
truth.d = zeros(1,N+1);
truth.v = zeros(1,N+1);
truth.beta = complex(zeros(1,N+1));
x = cfg.x0;
for j = 1:N+1
    truth.theta(j) = x.theta;
    truth.d(j) = x.d;
    truth.v(j) = x.v;
    truth.beta(j) = x.beta;
    if j <= N
        x = s12_state_step(x,cfg,addNoise);
    end
end
end

function xNext = s12_state_step(x,cfg,addNoise)
if x.d <= 0
    error('Vehicle distance must stay positive.');
end
step = x.v*cfg.dt/x.d;
xNext.theta = x.theta + step*sin(x.theta);
xNext.d = x.d - x.v*cfg.dt*cos(x.theta);
xNext.v = x.v;
xNext.beta = x.beta*(1+step*cos(x.theta));
if addNoise
    xNext.theta = xNext.theta + cfg.sigmaTheta*randn;
    xNext.d = xNext.d + cfg.sigmaDistance*randn;
    xNext.v = xNext.v + cfg.sigmaVelocity*randn;
    xNext.beta = xNext.beta + cfg.sigmaBeta/sqrt(2)* ...
        (randn+1i*randn);
end
if xNext.d <= 0
    error('Simulated vehicle distance became nonpositive.');
end
end

function a = s12_steering(theta,N)
m = (0:N-1).';
a = exp(-1i*pi*m*cos(theta))/sqrt(N);
end

function z = s12_measurement(x,thetaCommand,p,cfg,addNoise)
% Equations (8)-(12): processed array, delay and Doppler measurements.
aTrue = s12_steering(x.theta,cfg.Nt);
f = s12_steering(thetaCommand,cfg.Nt);
bTrue = s12_steering(x.theta,cfg.Nr);
delta = aTrue'*f;
kappa = sqrt(cfg.Nt*cfg.Nr);
z.delta = delta;
z.beamGain = abs(delta)^2;
z.arrayMean = kappa*x.beta*bTrue*delta;
z.arrayVariance = cfg.a1^2*cfg.radarNoisePower/(cfg.G*p);
z.delayMean = 2*x.d/cfg.c;
z.dopplerMean = 2*x.v*cos(x.theta)*cfg.fc/cfg.c;
denom = cfg.G*kappa^2*abs(x.beta*delta)^2*p;
if denom <= eps
    z.delayVariance = Inf;
    z.dopplerVariance = Inf;
    z.delay = NaN;
    z.doppler = NaN;
else
    z.delayVariance = cfg.a2^2*cfg.radarNoisePower/denom;
    z.dopplerVariance = cfg.a3^2*cfg.radarNoisePower/denom;
    if addNoise
        z.delay = z.delayMean + sqrt(z.delayVariance)*randn;
        z.doppler = z.dopplerMean + sqrt(z.dopplerVariance)*randn;
    else
        z.delay = z.delayMean;
        z.doppler = z.dopplerMean;
    end
end
if addNoise
    z.array = z.arrayMean + sqrt(z.arrayVariance/2)* ...
        (randn(cfg.Nr,1)+1i*randn(cfg.Nr,1));
else
    z.array = z.arrayMean;
end
end
