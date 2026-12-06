function cfg = figures5_11_config(profile)
%FIGURES5_11_CONFIG 图5-11配置；公共物理参数继承图4。
% default：单车100次、多车20次；quick：单车2次、多车1次。
if nargin<1, profile='default'; end
cfg=figure4_config(); cfg.profile=profile;
cfg.multiRuns=20; % 论文未报告平均次数，此处为实现选择。
% 本文件位于config，向上两级定位项目根目录。
root=fileparts(fileparts(mfilename('fullpath')));
cfg.outputDir=fullfile(root,'results','figures5_11',profile);
cfg.comparisonArrays=[64 128]; % 图7-8：Nt=Nr=M。
cfg.multiSNRdB=[-3 10];        % 图9-11：总发射SNR，dB。
cfg.rateFraction=0.9;         % 预测和速率门限Rt=0.9Rmax。
cfg.multiDuration=2;          % 多车时长，秒。
% Table I：第k个元素对应第k辆车的初始状态。
cfg.vehicleAngles=deg2rad([7.66 6.56 5.74 5.10 4.59]);
cfg.vehicleDistances=[30 35 40 45 50];
cfg.vehicleSpeeds=[20 18 16 12 10];
cfg.vehicleBetas=[2+2i 1+1i .5+.5i .3+.3i .2+.2i];
cfg.optimizerMaxIterations=150; % 每次fmincon求解的迭代上限。
if strcmp(profile,'quick')
    cfg.monteCarloRuns=2; cfg.multiRuns=1;
elseif ~strcmp(profile,'default')
    error('Unknown profile: %s',profile);
end
end
