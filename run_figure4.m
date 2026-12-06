%RUN_FIGURE4 复现论文图 4：单车 EKF 波束跟踪与下行可达速率。
% 运行本脚本即可依次完成：生成真实轨迹、逐天线规模重复仿真、
% 统计平均速率、绘图，并将图片和原始数据保存到 results 文件夹。

clear; clc; % 清除工作区变量和命令窗口内容。
% 从脚本自身的位置查找辅助函数，避免依赖 MATLAB 当前工作文件夹。
projectDir = fileparts(mfilename('fullpath'));
addpath(projectDir);
setup_project(); % 加载config和src中的共用函数。

% 读取论文参数及图 4 复现所需的补充设置。
cfg = figure4_config();
numArrays = numel(cfg.antennaCounts);      % 待比较的 RSU 天线配置数。
numTrials = cfg.monteCarloRuns;            % 每种配置的 Monte Carlo 次数。
numEpochs = round(cfg.duration/cfg.dt)+1; % 包含 n=0，因此比状态推进次数多 1。

% 三维数组的下标依次为：天线配置、试验编号、时间采样点。
rates = zeros(numArrays,numTrials,numEpochs); % 实际波束指向下的速率。
idealRates = zeros(size(rates)); % idealRates 保存完全对准波束时的参照速率，不参与实际曲线绘制。
txGains = zeros(size(rates)); % txGains/rxGains 保存收、发波束与真实方向的匹配增益。
rxGains = zeros(size(rates));

truths = cell(1,numTrials);                % 各次试验的真实车辆轨迹。
representativeTrials = cell(1,numArrays); % 每种天线配置保留第 1 次试验的详细记录。

% 先生成真实轨迹，让不同天线配置使用同一组轨迹，便于公平比较。
% 默认 truthMode='paper_nominal' 时，轨迹不含过程噪声；
% 因而不同 mc 的真实轨迹相同，但后面的初始估计和雷达测量仍会随机变化。
for mc = 1:numTrials
    rng(cfg.figure4Seed+mc,'twister');
    truths{mc} = figure4_truth(cfg);
end

% 外层循环改变 RSU 的发射/接收天线数，内层循环重复随机试验。
for ia = 1:numArrays
    current = cfg; % 每次复制配置，避免修改原始 cfg。
    current.Nt = cfg.antennaCounts(ia);
    current.Nr = current.Nt;
    for mc = 1:numTrials
        % 同一 mc 在不同天线配置下从相同随机种子开始。
        % 后续抽样次数可能随阵列维度变化，因此测量噪声并非逐项相同。
        rng(cfg.figure4Seed+100000+mc,'twister');
        % 单次试验完成预测、发射与接收波束选择、雷达测量、EKF 更新。
        trial = simulate_figure4_trial(current,truths{mc});
        % trial 中的时间序列是行向量；重排成 1×1×numEpochs 后
        % 写入当前天线配置 ia、当前试验 mc 对应的三维切片。
        rates(ia,mc,:) = reshape(trial.rate,1,1,[]);
        idealRates(ia,mc,:) = reshape(trial.idealRate,1,1,[]);
        txGains(ia,mc,:) = reshape(trial.txGain,1,1,[]);
        rxGains(ia,mc,:) = reshape(trial.rxGain,1,1,[]);
        if mc==1
            % 保留估计状态、协方差和波束方向，方便运行后检查单次轨迹。
            representativeTrials{ia} = trial;
        end
    end
    fprintf('Completed Nt=Nr=%d, %d Monte Carlo runs.\n',current.Nt,numTrials);
end

% 沿第 2 维（Monte Carlo 试验编号）求平均；先逐次算速率，再平均速率。
% mean(...,2) 的结果仍有长度为 1 的第 2 维，reshape 去掉这一维。
meanRate = reshape(mean(rates,2),numArrays,numEpochs);
meanIdealRate = reshape(mean(idealRates,2),numArrays,numEpochs);
meanTxGain = reshape(mean(txGains,2),numArrays,numEpochs);
meanRxGain = reshape(mean(rxGains,2),numArrays,numEpochs);
t = truths{1}.t; % 所有配置共用的时间轴，单位为秒。
style = {'-','--','-.',':'}; % 四种天线配置采用不同线型。
labels = cell(1,numArrays);

% 绘制图 4：横轴从秒换算为毫秒，纵轴是平均下行可达速率。
fig = figure('Name','Figure 4: achievable rate');
hold on;
for ia = 1:numArrays
    plot(t*1e3,meanRate(ia,:),style{ia},'LineWidth',1.5);
    labels{ia} = sprintf('N_t = N_r = %d',cfg.antennaCounts(ia));
    % 报告当前天线配置的平均速率峰值及峰值所在时间。
    [peak,idx] = max(meanRate(ia,:));
    fprintf('Nt=Nr=%d: peak %.3f bit/s/Hz at %.0f ms.\n', ...
        cfg.antennaCounts(ia),peak,t(idx)*1e3);
end
xlabel('Time (ms)'); ylabel('Achievable rate (bit/s/Hz)');
legend(labels,'Location','best'); grid on; box on;
xlim([0 cfg.duration*1e3]);
title(sprintf('Single vehicle, SNR = %.0f dB, M = %d',cfg.txSNRdB,cfg.M));

% 诊断图：用一条真实距离轨迹和各配置的平均收发增益，
% 辅助判断速率变化来自距离变化还是波束失配。
diagFig = figure('Name','Figure 4 diagnostics');
subplot(3,1,1); plot(t*1e3,truths{1}.d,'LineWidth',1.3);
ylabel('Distance (m)'); grid on;
subplot(3,1,2); plot(t*1e3,meanTxGain.'); ylabel('TX gain'); grid on;
legend(labels,'Location','best');
subplot(3,1,3); plot(t*1e3,meanRxGain.'); ylabel('RX gain');
xlabel('Time (ms)'); grid on;

% 输出目录不存在时创建；保存可直接查看的图片、MATLAB 图形和数据。
outputDir = fullfile(projectDir,'results');
if ~exist(outputDir,'dir'), mkdir(outputDir); end
exportgraphics(fig,fullfile(outputDir,'figure4_rate.png'),'Resolution',160);
savefig(fig,fullfile(outputDir,'figure4_rate.fig'));
exportgraphics(diagFig,fullfile(outputDir,'figure4_diagnostics.png'),'Resolution',160);
% MAT 文件包含逐次速率、平均曲线、真实轨迹及代表性单次试验，
% 可用于重新画图或检查 EKF 估计过程。
save(fullfile(outputDir,'figure4_data.mat'),'cfg','t','rates','meanRate', ...
    'meanIdealRate','meanTxGain','meanRxGain','truths','representativeTrials');
fprintf('Saved figures and data to %s\n',outputDir);
