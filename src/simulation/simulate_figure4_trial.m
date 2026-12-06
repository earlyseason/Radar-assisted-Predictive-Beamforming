function trial = simulate_figure4_trial(cfg,truth)
%SIMULATE_FIGURE4_TRIAL 一种天线配置下的一次完整闭环仿真。
% 输入：
%   cfg   ：系统参数、天线数、初始估计误差标准差等配置。
%   truth ：预先生成的车辆真实轨迹。
% 输出：
%   trial ：本次试验各时刻的速率、波束增益、状态估计和协方差。
%
% 时间对应关系：MATLAB 下标 j 对应论文时隙 n=j-1。
% 每个时隙依次完成：预测、选择波束、评价速率、生成雷达观测、EKF 更新。

% 轨迹采样点数，包含初始时刻 n=0。
N = numel(truth.n);

% 预分配各时刻的结果存储空间。
trial.rate = zeros(1,N);       % 实际波束方向下的可达速率。
trial.idealRate = zeros(1,N);  % 完全对准波束时的参考速率。
trial.txGain = zeros(1,N);     % 发射波束匹配增益。
trial.rxGain = zeros(1,N);     % 接收波束匹配增益。
trial.thetaTx = zeros(1,N);    % 实际使用的发射角。
trial.thetaRx = zeros(1,N);    % 实际使用的接收角。
trial.estimate = zeros(5,N);   % 各时刻的五维实数状态估计。
trial.covariance = zeros(5,5,N); % 各时刻的 5×5 估计误差协方差。

% 仿真初始化：在已知真实初值上叠加随机误差，
% 模拟给定精度的初始估计；这里未实际处理初始雷达观测。
% e0 是一次随机误差向量，既不是协方差，也不是过程噪声 Qs。
e0 = cfg.initialStd.*randn(5,1);

% 构造 EKF 的初始状态估计。
post = cfg.x0;
post.theta = post.theta+e0(1);
post.d = post.d+e0(2);
post.v = post.v+e0(3);
post.beta = post.beta+e0(4)+1i*e0(5);

% 根据初始误差分布设置 P0。
% 五个分量依次为 theta、d、v、beta 实部、beta 虚部；
% 标准差平方后得到方差，初始误差分量假设互不相关。
Ppost = diag(cfg.initialStd.^2);

% 取出 n=0 的真实状态，用于模拟信道和评价通信性能。
x = truth_at(truth,1);

% 初始时刻，收发双方均使用初始估计角度形成波束。
trial.thetaTx(1) = post.theta;
trial.thetaRx(1) = post.theta;

% 在真实信道中评价这对波束的通信性能。
% 四个输出依次为：实际速率、发射增益、接收增益、理想参考速率。
[trial.rate(1),trial.txGain(1),trial.rxGain(1),trial.idealRate(1)] = ...
    communication_rate(x,post.theta,post.theta,cfg);

% 保存初始状态估计和初始协方差。
trial.estimate(:,1) = pack_state(post);
trial.covariance(:,:,1) = Ppost;

% 启动阶段：由 n=0 的估计预测 n=1 的状态，不抽取随机过程噪声。
firstPrediction = state_step(post,cfg,false);

% 保存 theta_hat(1|0)，作为车辆在 n=1 的接收波束方向。
% 从 n=2 起，接收方向采用提前两步预测并通知的角度。
rxFromPrevious = firstPrediction.theta;

for j = 2:N
    % 当前时隙 n=j-1。
    % 进入本轮时，post 和 Ppost 是 n-1 时隙更新后的估计及协方差。

    % 一步预测：得到 x_hat(n|n-1) 和对应预测协方差。
    [pred,Ppred] = ekf_predict(post,Ppost,cfg);

    % 从当前预测状态再向前推进一步，得到 x_hat(n+1|n-1)。
    % 这里只需要未来的波束方向，因此不另外计算两步预测协方差。
    twoStepPrediction = state_step(pred,cfg,false);

    % RSU 使用一步预测角 theta_hat(n|n-1) 发射。
    thetaTx = pred.theta;

    % 车辆使用之前已准备的接收角。
    % n=1 时为启动设置 theta_hat(1|0)；
    % n>=2 时为 theta_hat(n|n-2)。
    thetaRx = rxFromPrevious;

    % 取出本时隙真实状态，仅供模拟信道、生成观测和评价性能。
    x = truth_at(truth,j);

    % 根据已确定的收发波束计算本时隙通信性能。
    % 本时隙的波束不使用随后才获得的当前雷达观测修正。
    [trial.rate(j),trial.txGain(j),trial.rxGain(j),trial.idealRate(j)] = ...
        communication_rate(x,thetaTx,thetaRx,cfg);

    % 仿真器根据真实状态和实际发射角生成带噪雷达观测。
    meas = radar_measurement(x,thetaTx,cfg.txPower,cfg,true);

    % 利用当前雷达观测修正预测，得到 x_hat(n|n) 及其协方差。
    % EKF 更新函数接收预测、测量和已知发射角，不直接接收真实状态 x。
    [post,Ppost] = ekf_update(pred,Ppred,meas,thetaTx,cfg);

    % 保存当前时隙提前预测并通知的角度，
    % 供下一时隙车辆形成接收波束。
    % 此角度来自测量更新前的 twoStepPrediction，保持通知时间线。
    rxFromPrevious = twoStepPrediction.theta;

    % 保存本时隙实际使用的收发波束角。
    trial.thetaTx(j) = thetaTx;
    trial.thetaRx(j) = thetaRx;

    % 保存本时隙测量更新后的状态估计和协方差。
    trial.estimate(:,j) = pack_state(post);
    trial.covariance(:,:,j) = Ppost;
end
end

function x = truth_at(truth,j)
%TRUTH_AT 从整条真实轨迹中取出第 j 个采样点的状态。
x = struct('theta',truth.theta(j),'d',truth.d(j), ...
    'v',truth.v(j),'beta',truth.beta(j));
end

function z = pack_state(x)
%PACK_STATE 将状态结构体整理成 5×1 实数列向量。
% 将复数 beta 拆为实部和虚部，便于存储及使用实数协方差。
z = [x.theta;x.d;x.v;real(x.beta);imag(x.beta)];
end