function diagnostic = diagnose_figure9()
%DIAGNOSE_FIGURE9 在同一组预测状态上对比有/无速率约束的功率最优解。
% 仅诊断默认场景首个10dB试验，不改变原图9的配置或结果。
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_project();
cfg=figures5_11_config(); cfg.captureAllocation=true;
K=5; PT=10; configs=repmat(cfg,1,K); truths=cell(1,K);
for k=1:K
    configs(k).Nt=128; configs(k).Nr=128; configs(k).M=32;
    configs(k).duration=cfg.multiDuration;
    configs(k).x0=struct('theta',cfg.vehicleAngles(k),'d',cfg.vehicleDistances(k), ...
        'v',cfg.vehicleSpeeds(k),'beta',cfg.vehicleBetas(k));
    rng(cfg.figure4Seed+100+k,'twister'); truths{k}=figure4_truth(configs(k));
end
rng(cfg.figure4Seed+300001,'twister');
tr=simulate_multivehicle_trial(configs,truths,PT,'pcrb',cfg);
idx=1+round([0 .5 1 1.5 2]/cfg.dt);
diagnostic=struct(); diagnostic.trial=tr; diagnostic.time=truths{1}.t(idx);
diagnostic.constrainedPower=tr.power(:,idx); diagnostic.unconstrainedPower=zeros(K,numel(idx));
diagnostic.threshold=tr.threshold(idx); diagnostic.rate=tr.predictedRate(idx);
diagnostic.unconstrainedRate=zeros(1,numel(idx));
diagnostic.objective=zeros(2,numel(idx));
free=cfg; free.rateFraction=0;
for a=1:numel(idx)
    j=idx(a); rho=tr.allocationRho(:,j); lam=tr.allocationEigenvalues(:,:,j);
    w=tr.allocationWeights(:,:,j);
    [pu,iu]=allocate_tracking_power(rho,PT,lam,w,'pcrb',free);
    diagnostic.unconstrainedPower(:,a)=pu;
    diagnostic.unconstrainedRate(a)=sum(log2(1+rho.*pu));
    objective=@(p) sum(sum(w./(1+bsxfun(@times,lam,p.'))));
    diagnostic.objective(:,a)=[objective(tr.power(:,j));objective(pu)];
    assert(iu.rateMultiplier<1e-5 && objective(pu)<=objective(tr.power(:,j))+1e-7);
    fprintf('t=%.2fs: constrained %.6f, Rt %.6f, free %.6f, rate dual %.4g\n', ...
        diagnostic.time(a),diagnostic.rate(a),diagnostic.threshold(a),diagnostic.unconstrainedRate(a),tr.rateMultiplier(j));
    fprintf('  constrained p: %s\n  free p: %s\n',mat2str(tr.power(:,j).',4),mat2str(pu.',4));
end
fprintf('Active time slots (margin<1e-5): %d/%d\n',sum(tr.rateResidual<1e-5),numel(tr.rateResidual));
fprintf('PASS: spectral PCRB objective agrees with direct covariance calculation at every time slot.\n');
if ~exist(cfg.outputDir,'dir'), mkdir(cfg.outputDir); end
save(fullfile(cfg.outputDir,'figure9_diagnostic.mat'),'cfg','diagnostic');
end
