function [rate,txGain,rxGain,idealRate] = communication_rate(x,thetaTx,thetaRx,cfg)
%COMMUNICATION_RATE 计算单车下行可达速率，对应论文式 (13)-(18)。
% 输入：
%   x       ：当前真实状态；使用 x.theta（真实角度）和 x.d（真实距离）。
%   thetaTx ：RSU 实际采用的发射波束角度，单位为弧度。
%   thetaRx ：车辆实际采用的接收波束角度，单位为弧度。
%   cfg     ：天线数、发射功率、通信噪声等配置。
% 输出：
%   rate      ：实际波束指向下的可达速率，单位 bit/s/Hz。
%   txGain    ：发射波束匹配增益。
%   rxGain    ：接收波束匹配增益。
%   idealRate ：收发波束完全对准时的参考速率，单位 bit/s/Hz。

% RSU 发射阵列：分别生成真实方向和实际发射方向的导向向量。
% 两个向量均为 Nt×1，且已归一化为单位范数。
aTrue = steering_vector(x.theta,cfg.Nt);
aTx = steering_vector(thetaTx,cfg.Nt);

% 车辆接收阵列：分别生成真实方向和实际接收方向的导向向量。
% 两个向量均为 M×1。
uTrue = steering_vector(x.theta,cfg.M);
uRx = steering_vector(thetaRx,cfg.M);

% 通过导向向量内积的模平方衡量波束匹配程度。
% ' 表示共轭转置；完全对准时增益为 1，失配会造成增益损失。
txGain = abs(aTrue'*aTx)^2;
rxGain = abs(uRx'*uTrue)^2;

% 论文式 (18)：alpha = alphaReference/d * exp(1i*2*pi*fc*d/c)。
% 相位因子的模为 1，因此 |alpha|^2 = alphaReference^2/d^2。
% 此处 alphaReference 按配置取实数参考幅度。
alphaPower = (cfg.alphaReference/x.d)^2;

% 完全对准时的通信接收 SNR：
% 发射功率 × 阵列功率增益 Nt*M × 信道功率增益 / 通信噪声功率。
idealSNR = cfg.txPower*cfg.Nt*cfg.M*alphaPower/cfg.commNoisePower;

% 实际 SNR 还需乘上收发波束的匹配增益。
% 按 log2(1+SNR) 计算单位带宽的可达速率。
rate = log2(1+idealSNR*txGain*rxGain);

% 完全对准时的参考速率；不作为 Figure 4 的实际速率曲线。
idealRate = log2(1+idealSNR);
end