%RUN_STAGE12 阶段 1-2：生成单车真实轨迹及雷达处理后的测量，不含 EKF。
clear; clc;  % 清除当前工作区变量和命令窗口输出。
% 将本脚本所在文件夹加入搜索路径，以便找到其他 .m 函数文件。
projectDir = fileparts(fileparts(mfilename('fullpath')));
addpath(projectDir);
setup_project();
cfg = paper_config();                 % 读取论文和演示参数。
rng(cfg.seed,'twister');             % 固定随机种子，便于复现实验结果。
truth = generate_truth(cfg,true);    % 带过程噪声的真实车辆轨迹。
nominal = generate_truth(cfg,false); % 从初值无噪外推的开环轨迹，不是 EKF 估计。

N = numel(truth.n);       % 状态样本总数；这里 n=0,...,125，共 126 个。
beamGain = zeros(1,N);   % 每个时隙的发射波束匹配增益 |delta|^2。
delayError = zeros(1,N); % 时延的测量噪声：带噪测量值减去无噪均值。
dopplerError = zeros(1,N); % 多普勒的测量噪声。
meas = cell(1,N);        % 每个单元保存一个时隙的完整雷达测量结构体。
for j = 1:N
    % MATLAB 下标从 1 开始，所以 j=1 对应论文中的 n=0。
    % 从真实轨迹取出当前时隙的状态，用于在仿真器中生成观测。
    x = struct('theta',truth.theta(j),'d',truth.d(j), ...
        'v',truth.v(j),'beta',truth.beta(j));
    % 当前尚无 EKF，发射角暂由无噪开环轨迹给出，不读取真实角度。
    % 阶段 3 将这里替换为 EKF 的一步角度预测 theta_hat(n|n-1)。
    thetaCommand = nominal.theta(j);
    % 用真实状态 x 和实际采用的发射角生成带噪阵列、时延、多普勒观测。
    meas{j} = radar_measurement(x,thetaCommand,cfg.txPower,cfg,true);
    beamGain(j) = meas{j}.beamGain;
    delayError(j) = meas{j}.delay-meas{j}.delayMean;
    dopplerError(j) = meas{j}.doppler-meas{j}.dopplerMean;
end

% 受控对照：在轨迹中间选一个时隙，比较完全对准与偏离 5 度。
% 此处用真实角度只为验证失配模型，并未交给跟踪算法。
j = round(N/2);
x = struct('theta',truth.theta(j),'d',truth.d(j), ...
    'v',truth.v(j),'beta',truth.beta(j));
aligned = radar_measurement(x,x.theta,cfg.txPower,cfg,false); % 对准，无随机测量噪声。
offset = radar_measurement(x,x.theta+deg2rad(5),cfg.txPower,cfg,false); % 偏离 5 度。
% 打印波束增益及两种标量测量的噪声方差变化。
fprintf('Epoch %d, 5 deg pointing error: beam gain %.4f -> %.4f\n', ...
    truth.n(j),aligned.beamGain,offset.beamGain);
fprintf('Delay variance: %.3e -> %.3e s^2\n', ...
    aligned.delayVariance,offset.delayVariance);
fprintf('Doppler variance: %.3e -> %.3e Hz^2\n', ...
    aligned.dopplerVariance,offset.dopplerVariance);

% 第一幅图：仿真器中的真实状态，角度在绘图时转回度。
figure('Name','Stage 1: true vehicle state');
tiledlayout(2,2);
nexttile; plot(truth.t,rad2deg(truth.theta)); ylabel('Angle (deg)'); grid on;
nexttile; plot(truth.t,truth.d); ylabel('Distance (m)'); grid on;
nexttile; plot(truth.t,truth.v); ylabel('Speed (m/s)'); grid on;
nexttile; plot(truth.t,abs(truth.beta)); ylabel('|beta|'); grid on;
xlabel('Time (s)');

% 第二幅图：开环发射下的失配，以及抽样得到的测量噪声。
% 注意 delayError 和 dopplerError 不是 EKF 状态估计误差。
figure('Name','Stage 2: beam mismatch and radar measurements');
tiledlayout(3,1);
nexttile; plot(truth.t,beamGain); ylabel('|delta|^2'); grid on;
nexttile; plot(truth.t,delayError*1e9); ylabel('Delay error (ns)'); grid on;
nexttile; plot(truth.t,dopplerError); ylabel('Doppler error (Hz)');
xlabel('Time (s)'); grid on;

% 将主要结果显式放到 MATLAB 基础工作区，供运行后查看。
% 此文件本身是脚本，这几项通常也会留在工作区；assignin 是显式保留。
assignin('base','cfg',cfg);
assignin('base','truth',truth);
assignin('base','nominal',nominal);
assignin('base','meas',meas);
