function result = run_figures7_8(cfg)
%RUN_FIGURES7_8 对比雷达辅助方案与通信反馈方案，生成图7、图8。
% 输入：
%   cfg ：实验配置；未传入时读取默认配置。
% 输出：
%   result.meanRate       ：各天线配置、各方案的Monte Carlo平均速率。
%   result.representative ：各组合的第1次试验，用于绘制图7角度曲线。
%   result.truth          ：每种天线配置最后一次试验的真实轨迹。
%   result.feedbackLostAt ：各次反馈试验的数值失锁时刻；NaN表示未失锁。
%
% 注意：反馈模型和失锁处理包含补充实现选择，未精确复现论文全部现象。

% 没有传入cfg时，读取图5–11的默认实验配置。
setup_project();
if nargin<1
    cfg = figures5_11_config();
end

% 复制配置，设置论文第V-B节的单车对比场景。
current = cfg;
current.x0.v = 18;                  % 初始速度为18 m/s。
current.x0.beta = (1+1i)/sqrt(2);    % 初始反射系数，模为1。

% 通信参考系数设为25，使初始距离25 m时|alpha0|=1。
% 采用正文的参考系数定义；图7图注的alpha0=25存在符号混用。
current.alphaReference = 25;

% 两种跟踪方案及待比较的天线数，默认counts=[64 128]。
modes = {'radar','feedback'};
counts = cfg.comparisonArrays;

% 时间采样点数，包含初始时刻。
N = round(cfg.duration/cfg.dt)+1;

% 平均速率的三个维度：天线配置、方案编号、时间点。
% 方案编号1为雷达辅助，2为通信反馈。
result.meanRate = zeros(numel(counts),2,N);

% 每种天线配置、每种方案保留第1次试验的完整结果。
result.representative = cell(numel(counts),2);

% 保存用于画图的真实轨迹。
result.truth = cell(1,numel(counts));

% 记录每次反馈试验的数值失锁时刻，单位为秒。
% 初始化为NaN；未失锁时保持NaN。
result.feedbackLostAt = NaN(numel(counts),cfg.monteCarloRuns);

for ia = 1:numel(counts)
    % 按论文比较设置，让RSU收发天线数和车辆天线数相同。
    current.Nt = counts(ia);
    current.Nr = counts(ia);
    current.M = counts(ia);

    for mc = 1:cfg.monteCarloRuns
        % 为本次试验生成真实车辆轨迹。
        % 同一次试验中的两种方案共用这条轨迹。
        rng(cfg.figure4Seed+mc,'twister');
        truth = figure4_truth(current);

        for im = 1:2
            % 两种方案从同一个随机种子开始。
            % 由于观测维数、抽样次数不同，噪声并不逐项完全相同。
            rng(cfg.figure4Seed+200000+mc,'twister');

            % 运行当前方案的完整闭环：
            % 预测波束、计算速率、生成观测、执行EKF更新。
            tr = simulate_tracking_trial(current,truth,modes{im});

            % 反馈方案额外记录失锁时刻。
            % 新增实现将失锁后的通信计为中断，速率为0。
            if im==2
                result.feedbackLostAt(ia,mc) = tr.lostAt;
            end

            % 累加“本次速率/总试验次数”，循环结束后即为平均速率。
            % 将1×N速率向量重排成1×1×N，以匹配三维数组切片。
            result.meanRate(ia,im,:) = result.meanRate(ia,im,:) + ...
                reshape(tr.rate,1,1,N)/cfg.monteCarloRuns;

            % 图7展示单次轨迹，因此保留第1次试验。
            if mc==1
                result.representative{ia,im} = tr;
            end
        end
    end

    % 保存当前天线配置最后一次试验的真实轨迹。
    % 默认paper_nominal模式下，各次试验真实轨迹相同。
    % 若使用随机轨迹模式，画第1次试验时应同时保留第1次的truth。
    result.truth{ia} = truth;

    % 每种天线配置创建一张图7，分上下两个子图。
    fig = figure('Name',sprintf('Figure 7 N=%d',counts(ia)));

    for im = 1:2
        % 上图为雷达方案，下图为反馈方案。
        subplot(2,1,im);

        % 黑实线：真实角度；红虚线：第1次试验的一步预测发射角。
        % 时间由秒转为毫秒，角度由弧度转为度。
        plot(truth.t*1e3,rad2deg(truth.theta),'k-', ...
            truth.t*1e3, ...
            rad2deg(result.representative{ia,im}.thetaTx),'r--');

        xlabel('Time (ms)');
        ylabel('Angle (deg)');
        grid on;
        title(sprintf('%s, Nt=Nr=M=%d',modes{im},counts(ia)));
        legend('Truth','One-step prediction');

        % 如果代表性反馈试验发生数值失锁，画竖线标出时刻。
        % HandleVisibility=off避免竖线自动加入图例。
        if im==2 && isfinite(result.representative{ia,im}.lostAt)
            xline(result.representative{ia,im}.lostAt*1e3, ...
                ':','Tracking lost','HandleVisibility','off');
        end
    end

    % 保存当前天线配置的角度对比图，如figure7_64、figure7_128。
    save_paper_figure(fig,cfg,sprintf('figure7_%d',counts(ia)));

    % 输出运行进度和反馈方案的数值失锁次数。
    fprintf('Figures 7-8: N=%d complete.\n',counts(ia));
    fprintf('Feedback numerical tracking losses: %d/%d.\n', ...
        sum(isfinite(result.feedbackLostAt(ia,:))),cfg.monteCarloRuns);
end

% 图8：在同一坐标轴上比较两种方案、两种天线规模的平均速率。
fig = figure('Name','Figure 8');
hold on;

% 不同天线规模用不同颜色，同一天线规模的两种方案用不同线型。
colors = lines(numel(counts));

for ia = 1:numel(counts)
    for im = 1:2
        st = '-';              % 雷达方案用实线。
        if im==2
            st = '--';         % 反馈方案用虚线。
        end

        % 取出当前组合的平均速率，整理成1×N时间序列。
        plot(truth.t*1e3,reshape(result.meanRate(ia,im,:),1,N), ...
            st,'Color',colors(ia,:), ...
            'DisplayName',sprintf('%s N=%d',modes{im},counts(ia)));
    end
end

xlabel('Time (ms)');
ylabel('Achievable rate (bit/s/Hz)');
grid on;
legend('Location','best');

% 保存平均速率图的PNG和可编辑FIG。
save_paper_figure(fig,cfg,'figure8_rate');

% 保存配置、最后使用的场景参数、平均速率和代表性试验结果。
save(fullfile(cfg.outputDir,'figures7_8_data.mat'),'cfg','current','result');
end
