function cfg = paper_config()
%PAPER_CONFIG 论文模型与单车仿真的参数配置。
% 所有函数内部都使用弧度表示角度；功率采用归一化单位。

cfg.fc = 30e9;               % 载波频率 30 GHz；论文第 V 节。
cfg.c = 299792458;           % 光速，单位 m/s；用于时延和多普勒公式。
cfg.dt = 0.02;               % 相邻状态的时间间隔 Delta T = 20 ms。
cfg.duration = 2.5;          % 演示总时长 2.5 s；对应图 4-6 的时间范围。
cfg.Nt = 32;                 % RSU 发射天线数；图 4-6 比较的配置之一。
cfg.Nr = 32;                 % RSU 接收天线数；当前演示取 Nt = Nr。
cfg.M = 32;                  % 车辆天线数；留给后续通信速率模型使用。

cfg.G = 10;                  % 匹配滤波带来的信噪比增益；不是天线数。
cfg.radarNoisePower = 1;     % 雷达原始回波噪声功率 sigma^2，归一化为 1。
cfg.commNoisePower = 1;      % 通信接收噪声功率 sigma_C^2，归一化为 1。
cfg.txSNRdB = 10;            % 单车实验设定的发射 SNR：10 dB。
cfg.txPower = cfg.radarNoisePower * 10^(cfg.txSNRdB/10);
% 发射 SNR = p/sigma^2；因此 sigma^2=1、SNR=10 dB 时，p=10。

% 过程噪声的标准差；状态推进函数会用 sigma*randn 生成扰动。
cfg.sigmaTheta = deg2rad(0.02); % 角度扰动标准差 0.02 度，转为弧度。
cfg.sigmaDistance = 0.2;        % 距离扰动标准差 0.2 m。
cfg.sigmaVelocity = 0.5;        % 速度扰动标准差 0.5 m/s。
cfg.sigmaBeta = 0.1;            % 复反射系数扰动的均方根幅度。

% 式 (12) 的测量噪声比例系数；实际方差由雷达测量函数计算。
cfg.a1 = 1;                 % 复数阵列观测的噪声系数。
cfg.a2 = 6.7e-7;            % 时延测量的噪声系数。
cfg.a3 = 2e4;               % 多普勒测量的噪声系数。

% 图 4-6 的单车初始状态：角度、距离、速度、复反射系数。
cfg.x0 = struct('theta', deg2rad(9.2), 'd', 25, ...
    'v', 20, 'beta', 0.5 + 0.5i);
cfg.seed = 2020;            % 演示脚本选用的随机种子，方便重复实验；非论文参数。
end
