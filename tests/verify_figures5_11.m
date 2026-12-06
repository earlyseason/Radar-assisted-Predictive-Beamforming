function verify_figures5_11()
%VERIFY_FIGURES5_11 检查新增观测雅可比、更新等价性、功率预算及速率约束。
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_project();
cfg=figures5_11_config('quick'); rng(77,'twister'); x=cfg.x0;
tx=x.theta+.01; rx=x.theta-.02; alpha=.7+.2i;
[~,H,~]=feedback_measurement_model(x,tx,rx,alpha,cfg);
steps=[1e-6 1e-3 1e-4 1e-5 1e-5];
for q=1:5
    xp=x; xm=x; fields={'theta','d','v','beta','beta'};
    dz=steps(q); if q==5, dz=1i*dz; end
    xp.(fields{q})=xp.(fields{q})+dz; xm.(fields{q})=xm.(fields{q})-dz;
    hp=feedback_measurement_model(xp,tx,rx,alpha,cfg);
    hm=feedback_measurement_model(xm,tx,rx,alpha,cfg);
    numeric=(hp-hm)/(2*steps(q));
    assert(norm(numeric-H(:,q))<=1e-5*max(norm(H(:,q)),1e-8),'Feedback Jacobian mismatch.');
end
[~,P]=initialize_tracking(cfg); [pred,Ppred]=ekf_predict(x,P,cfg);
[h,Hn,QmDiag]=radar_measurement_model(pred,pred.theta,cfg);
y=h+sqrt(QmDiag).*randn(size(h));
[post,C]=correct_tracking(pred,Ppred,y,h,Hn,QmDiag);
Hw=bsxfun(@rdivide,Hn,sqrt(QmDiag)); ew=(y-h)./sqrt(QmDiag);
K=(Ppred*Hw')/(eye(numel(QmDiag))+Hw*Ppred*Hw');
z=[pred.theta;pred.d;pred.v;real(pred.beta);imag(pred.beta)]+K*ew;
actual=[post.theta;post.d;post.v;real(post.beta);imag(post.beta)];
assert(norm(z-actual)<1e-8,'State update differs from standard EKF.');
Cref=Ppred-K*Hw*Ppred;
assert(norm(C-Cref,'fro')<1e-8,'Covariance differs from standard EKF.');
% 论文式(66)-(73)的符号、Cholesky因子与谱分解一致性。
Hwhite=bsxfun(@rdivide,Hn,sqrt(QmDiag));
A=Hwhite'*Hwhite; L=chol(Ppred,'lower'); B=L'\(L\eye(5));
BInvHalf=L'; Abar=(Hwhite*BInvHalf')'*(Hwhite*BInvHalf');
[U,Lambda]=eig((Abar+Abar')/2); Btilde=BInvHalf'*U;
for p=[.25 2 10]
    Cfactor=L*((eye(5)+p*Abar)\L');
    Cspectral=Btilde*diag(1./(1+p*max(real(diag(Lambda)),0)))*Btilde';
    assert(norm(Cfactor-Cspectral,'fro')<1e-8*max(norm(Cfactor,'fro'),eps));
    assert(norm((B+p*A)*Cfactor-eye(5),'fro')<1e-6,'Equation66 information/covariance mismatch.');
end
fprintf('PASS: paper equations66-73 matrix identities.\n');
rho=[12;7;3;.8;.1]; PT=.5; lam=abs(randn(5,5))*30; weights=abs(randn(5,5));
[pw,iw]=allocate_tracking_power(rho,PT,lam,weights,'waterfilling',cfg);
[pp,ip]=allocate_tracking_power(rho,PT,lam,weights,'pcrb',cfg);
obj=@(p) sum(sum(weights./(1+bsxfun(@times,lam,p.'))));
assert(abs(sum(pw)-PT)<1e-9 && all(pw>=0));
assert(abs(sum(pp)-PT)<1e-6 && all(pp>=0));
assert(sum(log2(1+rho.*pp))>=cfg.rateFraction*iw.Rmax-1e-6);
assert(obj(pp)<=obj(pw)+1e-6,'PCRB objective worse than feasible water filling.');
fprintf('PASS: feedback Jacobian, EKF equivalence, power budget, rate constraint, PCRB objective. Exit=%d\n',ip.exitflag);
end
