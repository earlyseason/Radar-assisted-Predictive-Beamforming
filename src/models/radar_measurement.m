function meas = radar_measurement(x,thetaCommand,p,cfg,addNoise)
%RADAR_MEASUREMENT 生成雷达处理后的观测，对应论文式 (8)-(12)。
% 本函数直接模拟匹配滤波、时延和多普勒估计之后的观测，
% 不生成原始时域发射波形，也不实际执行匹配滤波算法。
%
% 输入：
%   x            ：当前真实状态，包含 theta、d、v、beta。
%   thetaCommand ：实际发射波束角度，单位为弧度。
%   p            ：当前波束的发射功率。
%   cfg          ：天线数、载波频率、噪声功率等配置。
%   addNoise     ：true 加入测量噪声；false 只输出无噪观测均值。
% 输出：
%   meas ：包含阵列观测、时延、多普勒及其均值和噪声方差的结构体。

% 未指定 addNoise 时，默认生成带噪观测。
if nargin < 5
    addNoise = true;
end

% 检查发射角必须是有限实数标量，发射功率必须是有限正实数标量。
validateattributes(thetaCommand, {'numeric'}, {'scalar','real','finite'});
validateattributes(p, {'numeric'}, {'scalar','real','finite','positive'});

% 真实距离必须大于零。
if x.d <= 0
    error('radar_measurement:InvalidDistance','Distance must be positive.');
end

% RSU 发射阵列在真实车辆方向上的导向向量，大小 Nt×1。
aTrue = steering_vector(x.theta,cfg.Nt);

% RSU 实际采用的发射波束向量，大小 Nt×1。
f = steering_vector(thetaCommand,cfg.Nt);

% RSU 接收阵列在真实车辆方向上的导向向量，大小 Nr×1。
bTrue = steering_vector(x.theta,cfg.Nr);

% 发射波束匹配因子 delta；' 表示共轭转置。
% 完全对准时 delta=1；其模平方表示发射匹配增益。
delta = aTrue' * f;

% 雷达阵列幅度增益因子；对应的功率增益为 kappa^2=Nt*Nr。
kappa = sqrt(cfg.Nt*cfg.Nr);

% 论文式 (8)：处理后的复阵列观测均值，大小 Nr×1。
% 包含阵列增益、反射系数、接收导向向量和发射波束失配。
meanArray = kappa*x.beta*bTrue*delta;

% 论文式 (12)：每个复阵列观测分量的噪声方差。
% 发射功率 p 或匹配滤波增益 G 增大时，归一化观测噪声方差减小。
% 该模型已将发射功率归一化，因此 meanArray 中不再显式乘 sqrt(p)。
varArray = cfg.a1^2*cfg.radarNoisePower/(cfg.G*p);

% 反射强度与发射波束匹配增益的乘积：
% |beta*delta|^2 = |beta|^2 * |delta|^2。
gainSq = abs(x.beta*delta)^2;

% 时延、多普勒测量方差的公共分母，对应论文式 (12)。
% 回波越强、阵列增益越大、功率越高，测量方差越小。
denom = cfg.G*kappa^2*gainSq*p;

% 当回波过弱或发射方向接近波束零点时，避免除以接近零的数。
% 用 Inf 表示该模型下无法得到有限方差的时延、多普勒观测。
if denom <= eps
    varDelay = Inf;
    varDoppler = Inf;
else
    varDelay = cfg.a2^2*cfg.radarNoisePower/denom;   % 时延噪声方差，单位 s^2。
    varDoppler = cfg.a3^2*cfg.radarNoisePower/denom; % 多普勒噪声方差，单位 Hz^2。
end

% 论文式 (9)：雷达回波的往返时延，传播距离为 2*d。
meanDelay = 2*x.d/cfg.c;

% 论文式 (10)：多普勒频移；v*cos(theta) 是径向速度。
% 系数 2 来自雷达信号的往返传播。
meanDoppler = 2*x.v*cos(x.theta)*cfg.fc/cfg.c;

% 保存无噪观测均值，供模型计算和仿真诊断使用。
meas.arrayMean = meanArray;
meas.delayMean = meanDelay; % 雷达回波的往返时延
meas.dopplerMean = meanDoppler; % 多普勒频移

% 保存各类观测的噪声方差。
meas.arrayVariance = varArray; % 每根接收天线的复阵列观测噪声方差
meas.delayVariance = varDelay; % 时延测量误差的方差
meas.dopplerVariance = varDoppler; % 多普勒频移测量误差的方差

% 保存波束匹配情况和已使用的发射参数。
meas.delta = delta; % 波束匹配情况
meas.beamGain = abs(delta)^2; % 发射波束的功率匹配增益
meas.thetaCommand = thetaCommand; % 实际采用的发射角度
meas.txPower = p; % 本时隙使用的发射功率

% 时延、多普勒噪声方差都有限时，认为这两类观测有效。
meas.validDelayDoppler = isfinite(varDelay) && isfinite(varDoppler);

if addNoise
    % 生成 Nr×1 的圆对称复高斯阵列噪声。
    % 实部、虚部各使用 varArray/2 的方差，
    % 从而每个复噪声分量的总方差为 varArray。
    meas.array = meanArray + sqrt(varArray/2)* ...
        (randn(cfg.Nr,1) + 1i*randn(cfg.Nr,1));

    if meas.validDelayDoppler
        % 方差开平方得到标准差，再乘标准高斯随机数。
        meas.delay = meanDelay + sqrt(varDelay)*randn;
        meas.doppler = meanDoppler + sqrt(varDoppler)*randn;
    else
        % 无法生成有限方差观测时，用 NaN 标记缺失。
        % 后续 EKF 更新会筛除这些无效测量。
        meas.delay = NaN;
        meas.doppler = NaN;
    end
else
    % 无噪模式直接返回观测均值。
    % 即使返回均值，前面仍会计算方差及有效性标记。
    meas.array = meanArray;
    meas.delay = meanDelay;
    meas.doppler = meanDoppler;
end
end