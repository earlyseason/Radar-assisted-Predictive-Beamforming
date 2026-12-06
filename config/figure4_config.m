function cfg = figure4_config()
%FIGURE4_CONFIG 图 4 参数；未明确报告的复现设置单独列出。

cfg = paper_config();
cfg.antennaCounts = [16 32 64 128]; % 每组 Nt=Nr，车辆 M=32。
cfg.alphaReference = 1;           % 式 (18) 的 alpha_tilde。信道系数

% 以下是本实现的补充设置，并非论文明确给出的复现参数。
cfg.monteCarloRuns = 100;
cfg.figure4Seed = 4012020;
% geometry：严格直线匀速几何轨迹、恒定 RCS；EKF 仍用式 (30) 近似。
% paper_nominal：式 (30) 无过程噪声轨迹。
% paper_process：式 (30) 含过程噪声轨迹；同一次试验各天线共用轨迹。
cfg.truthMode = 'paper_nominal';
% 状态协方差顺序：[theta,d,v,real(beta),imag(beta)]。
% 初始误差模拟初始训练的不确定度，未直接把真状态交给 EKF。
cfg.initialStd = [deg2rad(0.1); 0.5; 1; 0.1/sqrt(2); 0.1/sqrt(2)];
end
