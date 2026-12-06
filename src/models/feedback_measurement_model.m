function [h,Hn,QmDiag] = feedback_measurement_model(x,thetaTx,thetaRx,alpha,cfg)
%FEEDBACK_MEASUREMENT_MODEL 图7-8通信接收合并后的单导频观测。
% 第V-B节：G=1，alpha假定完美已知，不对alpha求导。
% beta不参与通信观测；保留五维状态接口，其对应列为0。
% 时延、多普勒沿用式(12)的SNR反比形式，以通信合并后SNR替换回波SNR。
% 论文未给出此基准的全部噪声实现细节，此处是明确的实现选择。
a=steering_vector(x.theta,cfg.Nt); f=steering_vector(thetaTx,cfg.Nt);
u=steering_vector(x.theta,cfg.M); w=steering_vector(thetaRx,cfg.M);
da=1i*pi*(0:cfg.Nt-1).'*sin(x.theta).*a;
du=1i*pi*(0:cfg.M-1).'*sin(x.theta).*u;
dt=a'*f; dr=w'*u; k=sqrt(cfg.Nt*cfg.M);
z=k*alpha*dr*dt;
dz=k*alpha*((w'*du)*dt+dr*(da'*f));
h=[real(z);imag(z);2*x.d/cfg.c;2*x.v*cos(x.theta)*cfg.fc/cfg.c];
Hn=[real(dz),0,0,0,0;imag(dz),0,0,0,0; ...
    0,2/cfg.c,0,0,0; ...
    -2*x.v*sin(x.theta)*cfg.fc/cfg.c,0,2*cos(x.theta)*cfg.fc/cfg.c,0,0];
va=cfg.a1^2*cfg.commNoisePower/cfg.txPower; % 单导频G=1。
den=k^2*abs(alpha*dr*dt)^2*cfg.txPower;
if den<=eps, vd=Inf; vf=Inf;
else, vd=cfg.a2^2*cfg.commNoisePower/den; vf=cfg.a3^2*cfg.commNoisePower/den; end
QmDiag=[va/2;va/2;vd;vf]; % 反馈观测噪声协方差的对角元素。
end
