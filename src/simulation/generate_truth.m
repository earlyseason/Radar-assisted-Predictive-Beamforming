function truth = generate_truth(cfg, addNoise)
%GENERATE_TRUTH 由初始状态生成 n=0,...,N 的车辆状态序列。
% addNoise=true 生成含过程噪声的真实轨迹；false 生成无噪开环轨迹。
if nargin < 2
    addNoise = true; % 不传第二个参数时，默认加入过程噪声。
end
N = round(cfg.duration/cfg.dt); % 状态推进的次数；2.5/0.02=125。
truth.n = 0:N;                 % 论文时隙编号从 0 到 N，共 N+1 个状态。
truth.t = truth.n*cfg.dt;      % 每个状态对应的实际时间，单位秒。
% 预分配数组，避免循环中逐步扩展；theta 内部使用弧度。
truth.theta = zeros(1,N+1);
truth.d = zeros(1,N+1);
truth.v = zeros(1,N+1);
truth.beta = complex(zeros(1,N+1)); % beta 是复数反射系数。
x = cfg.x0;                   % 循环开始时，x 为 n=0 的初始状态。
for j = 1:N+1
    % MATLAB 下标 j=1 对应论文的 n=0；先保存当前状态。
    truth.theta(j) = x.theta;
    truth.d(j) = x.d;
    truth.v(j) = x.v;
    truth.beta(j) = x.beta;
    if j <= N
        % 尚未到最后一个样本：将当前状态推进一个时隙。
        % 下一轮循环保存的就是新的状态 x_{n+1}。
        x = state_step(x,cfg,addNoise);
    end
end
end
