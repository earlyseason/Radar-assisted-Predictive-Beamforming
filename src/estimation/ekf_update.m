function [post,Ppost] = ekf_update(pred,Ppred,meas,thetaTx,cfg)
%EKF_UPDATE 实数表示的 EKF 更新；不读取仿真真实状态。
[h,Hn,QmDiag] = radar_measurement_model(pred,thetaTx,cfg);
y = [real(meas.array);imag(meas.array);meas.delay;meas.doppler];
valid = isfinite(y) & isfinite(h) & isfinite(QmDiag) & QmDiag>0;
Hn = Hn(valid,:);
innovation = y(valid)-h(valid);
sd = sqrt(QmDiag(valid));
Hwhite = bsxfun(@rdivide,Hn,sd);
ew = innovation./sd;

% 与标准 K*(y-h) 更新等价；在白化后的五维状态空间求解，
% 避免反复对 (2*Nr+2) 阶的创新协方差进行求逆。
L = chol((Ppred+Ppred')/2,'lower');
T = Hwhite*L; % 数值求解的辅助矩阵，不是论文式(66)的A。
S = eye(5)+T'*T;
S = (S+S')/2;
increment = L*(S\(T'*ew));
Ppost = L*(S\L');
Ppost = (Ppost+Ppost')/2;
post.theta = pred.theta+increment(1);
post.d = pred.d+increment(2);
post.v = pred.v+increment(3);
post.beta = pred.beta+increment(4)+1i*increment(5);
if post.d<=0 || any(~isfinite(increment))
    error('ekf_update:InvalidState','EKF produced an invalid state.');
end
end
