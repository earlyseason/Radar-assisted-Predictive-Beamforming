function [h,Hn,QmDiag] = radar_measurement_model(x,thetaTx,cfg)
%RADAR_MEASUREMENT_MODEL 计算EKF所需的观测模型及其局部线性化。
% 输入：
%   x       ：模型计算所在的状态，通常是EKF预测状态。
%   thetaTx ：已经确定的实际发射角，求状态偏导时将它视为常量。
%   cfg     ：天线数、发射功率、噪声等参数。
% 输出：
%   h     ：观测均值列向量，大小(2*Nr+2)×1。
%   Hn     ：论文式(41)的观测雅可比，大小(2*Nr+2)×5。
%   QmDiag ：论文式(33)的Qm在实数表示下的对角元素，大小(2*Nr+2)×1。
%            Qm=diag(QmDiag)；若cfg.txPower=1，则得到式(65)的QmTildeDiag。
%
% 状态顺序：
% [theta; d; v; real(beta); imag(beta)]。
% 观测顺序：
% [real(array); imag(array); delay; Doppler]。

% 使用无噪模式计算输入状态x对应的观测均值和噪声方差。
% false表示不抽取随机噪声，但仍会计算模型中的噪声方差。
model = radar_measurement(x,thetaTx,cfg.txPower,cfg,false);

% 将复阵列观测拆为实部和虚部，再拼接时延、多普勒。
% 形成EKF使用的实数观测均值h(x)。
h = [real(model.arrayMean);imag(model.arrayMean); ...
    model.delayMean;model.dopplerMean];

% 构造测量噪声方差列向量。
% 每个复阵列噪声的实部、虚部各占总方差的一半。
% repmat(value,2*Nr,1)生成2*Nr行、每行相同的列向量。
% 完整测量协方差为Qm=diag(QmDiag)，这里仅返回对角元素以节省存储。
QmDiag = [repmat(model.arrayVariance/2,2*cfg.Nr,1); ...
    model.delayVariance;model.dopplerVariance];

% 计算状态角度对应的发射、接收阵列导向向量。
a = steering_vector(x.theta,cfg.Nt); % Nt×1。
b = steering_vector(x.theta,cfg.Nr); % Nr×1。

% 实际发射波束向量；thetaTx固定，因此对状态求导时f不变。
f = steering_vector(thetaTx,cfg.Nt);

% 导向向量对角度的偏导。
% 对第m个分量：
% a_m(theta)=exp(-1i*pi*m*cos(theta))/sqrt(Nt)，
% da_m/dtheta=1i*pi*m*sin(theta)*a_m(theta)。
% .'表示普通转置，将天线编号排列成列向量；
% .*表示逐元素相乘。
da = 1i*pi*(0:cfg.Nt-1).'*sin(x.theta).*a; % 求偏导
db = 1i*pi*(0:cfg.Nr-1).'*sin(x.theta).*b; % 求偏导

% 发射波束匹配因子：delta=a(theta)^H*f。
% '表示共轭转置。
delta = a'*f;

% thetaTx固定，所以delta对状态角度的导数为da^H*f。
dDelta = da'*f;

% 雷达收发阵列幅度增益。
kappa = sqrt(cfg.Nt*cfg.Nr);

% 复阵列观测均值为eta=kappa*beta*b(theta)*delta(theta)。
% 对角度求偏导，用乘积求导法则：
% d eta/d theta=kappa*beta*(db*delta+b*dDelta)。
dTheta = kappa*x.beta*(db*delta+b*dDelta);

% 对beta实部的偏导。
% 因为beta=br+1i*bi，所以d eta/d br=kappa*b*delta。
dBeta = kappa*b*delta;

% 组装复阵列观测的雅可比，大小Nr×5。
% 五列依次对theta、d、v、br、bi求偏导。
% 在此状态表示中，beta被视为独立状态分量，
% 因此固定beta时，阵列均值对d、v的直接偏导为0。
% 对beta虚部bi的偏导为1i*dBeta。
Jarray = [dTheta,zeros(cfg.Nr,2),dBeta,1i*dBeta];

% 将复阵列雅可比拆成实部、虚部，再拼接时延、多普勒的雅可比。
%
% 时延tau=2*d/c：
% 对d的偏导为2/c，其余为0。
%
% 多普勒mu=2*v*cos(theta)*fc/c：
% 对theta的偏导为-2*v*sin(theta)*fc/c；
% 对v的偏导为2*cos(theta)*fc/c，其余为0。
Hn = [real(Jarray);imag(Jarray); ...
    0,2/cfg.c,0,0,0; ...
    -2*x.v*sin(x.theta)*cfg.fc/cfg.c,0, ...
    2*cos(x.theta)*cfg.fc/cfg.c,0,0];
end
