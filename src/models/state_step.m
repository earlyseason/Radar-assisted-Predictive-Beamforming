function next = state_step(prev, cfg, addNoise)
%STATE_STEP 将单车状态从时隙 n 推进到 n+1，对应论文式 (30)。
% prev/next 包含 theta(弧度)、d(米)、v(米/秒)、beta(复反射系数)。
% beta 的复过程噪声满足 E|omega_beta|^2 = sigmaBeta^2。
if nargin < 3
    addNoise = true; % 默认生成带过程噪声的真实状态。
end
theta = prev.theta; % 当前角度，单位弧度。
d = prev.d;         % 当前 RSU 到车辆的距离，单位米。
v = prev.v;         % 当前车速，单位米/秒。
beta = prev.beta;   % 当前复反射系数。
if d <= 0
    error('state_step:InvalidDistance', 'Distance must be positive.');
end

% 运动学近似：角度和距离按当前状态及一个时隙长度 dt 演化。
next.theta = theta + v*cfg.dt*sin(theta)/d;
next.d = d - v*cfg.dt*cos(theta);
next.v = v; % 名义模型为匀速；随机速度变化由下面的过程噪声表示。
% 假定目标 RCS 基本不变，beta 主要随距离变化；这里是式 (29) 的一阶近似。
next.beta = beta * (1 + v*cfg.dt*cos(theta)/d);
if addNoise
    % 四个状态分量分别加零均值高斯过程噪声；sigma 值是标准差。
    next.theta = next.theta + cfg.sigmaTheta*randn;
    next.d = next.d + cfg.sigmaDistance*randn;
    next.v = next.v + cfg.sigmaVelocity*randn;
    % 实部、虚部各乘 sigmaBeta/sqrt(2)，使复噪声总方差为 sigmaBeta^2。
    next.beta = next.beta + cfg.sigmaBeta/sqrt(2) * ...
        (randn + 1i*randn);
end
% 随机扰动极端情况下可能产生非物理距离，因此进行保护。
if next.d <= 0
    error('state_step:InvalidDistance', 'Simulated distance became nonpositive.');
end
end
