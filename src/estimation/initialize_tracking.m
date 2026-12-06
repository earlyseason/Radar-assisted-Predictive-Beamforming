function [post,P] = initialize_tracking(cfg)
%INITIALIZE_TRACKING 给定精度的合成初始估计，未模拟初始训练。
e=cfg.initialStd.*randn(5,1);
post=cfg.x0;
post.theta=post.theta+e(1); post.d=post.d+e(2);
post.v=post.v+e(3); post.beta=post.beta+e(4)+1i*e(5);
P=diag(cfg.initialStd.^2);
end
