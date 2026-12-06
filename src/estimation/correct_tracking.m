function [post,Ppost] = correct_tracking(pred,Ppred,y,h,Hn,QmDiag)
%CORRECT_TRACKING 与标准EKF等价的白化更新；测量维数可变。
valid=isfinite(y)&isfinite(h)&isfinite(QmDiag)&QmDiag>0;
sd=sqrt(QmDiag(valid));
Hwhite=bsxfun(@rdivide,Hn(valid,:),sd);
e=(y(valid)-h(valid))./sd;
L=chol((Ppred+Ppred')/2,'lower'); T=Hwhite*L;
S=eye(5)+T'*T;
increment=L*(S\(T'*e));
Ppost=L*(S\L'); Ppost=(Ppost+Ppost')/2;
post=pred;
post.theta=post.theta+increment(1); post.d=post.d+increment(2);
post.v=post.v+increment(3); post.beta=post.beta+increment(4)+1i*increment(5);
if post.d<=0 || any(~isfinite(increment))
    error('correct_tracking:InvalidState','Invalid EKF state; inspect initialization/noise.');
end
end
