function trial = simulate_tracking_trial(cfg,truth,mode)
%SIMULATE_TRACKING_TRIAL 单车DFRC或反馈基准，均保持一步发射/两步接收时序。
if strcmp(mode,'radar')
    trial=simulate_figure4_trial(cfg,truth); return;
end
assert(strcmp(mode,'feedback'),'Unknown tracking mode.');
N=numel(truth.t); [post,P]=initialize_tracking(cfg);
trial.rate=zeros(1,N); trial.thetaTx=zeros(1,N); trial.thetaRx=zeros(1,N);
trial.estimate=zeros(5,N); trial.covariance=zeros(5,5,N);
trial.lostAt=NaN; % 非物理状态触发显式失锁；不使用真值重置。
rx=post.theta;
for j=1:N
    try
        if j==1, pred=post; Ppred=P; future=state_step(post,cfg,false);
        else, [pred,Ppred]=ekf_predict(post,P,cfg); future=state_step(pred,cfg,false); end
    catch err
        if ~strcmp(err.identifier,'state_step:InvalidDistance'), rethrow(err); end
        trial.lostAt=truth.t(j);
        trial.thetaTx(j:end)=NaN; trial.thetaRx(j:end)=NaN;
        trial.estimate(:,j:end)=NaN; trial.covariance(:,:,j:end)=NaN;
        break;
    end
    tx=pred.theta;
    x=struct('theta',truth.theta(j),'d',truth.d(j),'v',truth.v(j),'beta',truth.beta(j));
    trial.rate(j)=communication_rate(x,tx,rx,cfg);
    if j>1
        % 完美已知alpha是论文反馈基准的额外假设；不作为距离估计直接输入。
        alpha=cfg.alphaReference/x.d*exp(1i*2*pi*cfg.fc*x.d/cfg.c);
        [mu,~,QmTrueDiag]=feedback_measurement_model(x,tx,rx,alpha,cfg);
        y=mu; valid=isfinite(QmTrueDiag); y(valid)=mu(valid)+sqrt(QmTrueDiag(valid)).*randn(sum(valid),1);
        y(~valid)=NaN;
        [h,Hn,QmDiag]=feedback_measurement_model(pred,tx,rx,alpha,cfg);
        try
            [post,P]=correct_tracking(pred,Ppred,y,h,Hn,QmDiag);
        catch err
            if ~strcmp(err.identifier,'correct_tracking:InvalidState'), rethrow(err); end
            trial.lostAt=truth.t(j);
            trial.thetaTx(j)=tx; trial.thetaRx(j)=rx;
            trial.thetaTx(j+1:end)=NaN; trial.thetaRx(j+1:end)=NaN;
            trial.estimate(:,j:end)=NaN; trial.covariance(:,:,j:end)=NaN;
            % rate预分配为0；失锁后声明中断，不伪造恢复轨迹。
            break;
        end
    end
    trial.thetaTx(j)=tx; trial.thetaRx(j)=rx;
    trial.estimate(:,j)=[post.theta;post.d;post.v;real(post.beta);imag(post.beta)];
    trial.covariance(:,:,j)=P;
    rx=future.theta;
end
end
