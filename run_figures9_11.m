function result = run_figures9_11(cfg)
%RUN_FIGURES9_11 运行五车功率分配实验，绘制图9、图10、图11。
% 图9 ：两种分配方法的实际和速率，以及预测速率门限。
% 图10：汇集车辆、时间点和试验后的每车速率经验CDF。
% 图11：由EKF后验协方差计算的联合预测RMSE。
% 
% 输入：
%   cfg ：实验配置；不传入时使用默认配置。
% 输出：
%   result ：各次试验的速率、后验方差、预测门限及代表性试验。
%
% 注意：当前模型尚未重现论文图9中高SNR约束基本不激活的现象。

% 未传入配置时，读取默认实验配置。
setup_project();
if nargin<1
    cfg = figures5_11_config();
end

% PCRB功率分配使用fmincon，需要Optimization Toolbox。
% 找不到该函数时立即报错，避免继续运行。
assert(exist('fmincon','file')==2, ...
    'Figures9-11 require Optimization Toolbox.');

methods = {'waterfilling','pcrb'}; % 注水分配、PCRB最小化分配。
S = numel(cfg.multiSNRdB);        % SNR配置数，默认比较-3 dB和10 dB。
K = 5;                          % 车辆数量。
N = round(cfg.multiDuration/cfg.dt)+1; % 时间点数，包含初始时刻。

% 速率数组的维度：
% [SNR编号，分配方法，试验编号，车辆编号，时间点]。
result.rates = zeros(S,2,cfg.multiRuns,K,N);

% 方差数组的维度：
% [SNR编号，分配方法，试验编号，状态分量，车辆编号，时间点]。
% 状态分量1为角度，2为距离；保存的是方差，尚未开平方。
result.variances = zeros(S,2,cfg.multiRuns,2,K,N);

% 保存每种方法根据自身预测状态计算的速率门限。
% 两种方法拥有独立EKF闭环，因此预测状态和门限可能有所不同。
result.threshold = zeros(S,2,cfg.multiRuns,N);

% 每种SNR、每种方法保留第1次试验的完整记录，便于检查。
result.representative = cell(S,2);

for is = 1:S
    % 将当前SNR从dB转换为线性值，得到总发射功率PT。
    % 多车场景中SNR=PT/sigma^2，PT由五辆车共同分享。
    PT = cfg.radarNoisePower*10^(cfg.multiSNRdB(is)/10);

    for mc = 1:cfg.multiRuns
        % 给每辆车复制一份配置，并准备存放五条真实轨迹。
        configs = repmat(cfg,1,K);
        truths = cell(1,K);

        for k = 1:K
            % 论文多车实验的天线配置。
            configs(k).Nt = 128;
            configs(k).Nr = 128;
            configs(k).M = 32;
            configs(k).duration = cfg.multiDuration;

            % 根据Table I设置第k辆车的初始状态。
            configs(k).x0 = struct( ...
                'theta',cfg.vehicleAngles(k), ...
                'd',cfg.vehicleDistances(k), ...
                'v',cfg.vehicleSpeeds(k), ...
                'beta',cfg.vehicleBetas(k));

            % 为当前试验、当前车辆设置轨迹随机种子。
            % 默认无过程噪声模式下，种子不会改变真实轨迹。
            rng(cfg.figure4Seed+mc*100+k,'twister');
            truths{k} = figure4_truth(configs(k));
        end

        for im = 1:2
            % 两种方法从相同随机种子开始，并共用真实轨迹。
            % 不同功率和零功率测量跳过会改变后续抽样次数，
            % 因此两种方法的噪声不保证逐项相同。
            rng(cfg.figure4Seed+300000+mc,'twister');

            % 运行五车闭环：
            % 各车预测状态 → 联合分配总功率 → 计算速率 →
            % 各车生成雷达观测并执行EKF更新。
            tr = simulate_multivehicle_trial( ...
                configs,truths,PT,methods{im},cfg);

            % tr.rate为K×N；重排后写入对应SNR、方法和试验的位置。
            result.rates(is,im,mc,:,:) = ...
                reshape(tr.rate,1,1,1,K,N);

            % tr.variance为2×K×N，保存角度、距离后验方差。
            result.variances(is,im,mc,:,:,:) = ...
                reshape(tr.variance,1,1,1,2,K,N);

            % 保存本次试验各时间点的预测速率门限。
            result.threshold(is,im,mc,:) = ...
                reshape(tr.threshold,1,1,1,N);

            % 保留第1次试验的功率、约束余量等详细记录。
            if mc==1
                result.representative{is,im} = tr;
            end
        end

        % 报告当前SNR下的试验进度。
        fprintf('Figures9-11: SNR=%g, trial %d/%d complete.\n', ...
            cfg.multiSNRdB(is),mc,cfg.multiRuns);
    end
end

% 所有车辆、方法和试验共用相同时间网格。
result.t = truths{1}.t;
t = result.t*1e3; % 秒转换成毫秒。

colors = lines(S); % 不同SNR使用不同颜色。
styles = {'--','-'}; % 注水用虚线，PCRB分配用实线。

% 绘制图9：实际和速率随时间变化。
fig = figure('Name','Figure9 sum rate');
hold on;

for is = 1:S
    for im = 1:2
        % 第4维是车辆：先把五辆车的实际速率相加。
        % 第3维是试验：再对Monte Carlo试验求平均。
        % 最后整理成1×N的时间序列。
        y = reshape( ...
            mean(sum(result.rates(is,im,:,:,:),4),3),1,N);

        plot(t,y,styles{im},'Color',colors(is,:), ...
            'DisplayName',sprintf('%s %g dB', ...
            methods{im},cfg.multiSNRdB(is)));
    end

    % 画出PCRB方法根据自身预测状态计算的平均门限0.9Rmax。
    % 这是预测模型中的门限，实际速率可能因波束失配等低于它。
    plot(t,reshape(mean(result.threshold(is,2,:,:),3),1,N), ...
        ':','Color',colors(is,:), ...
        'DisplayName',sprintf('0.9 predicted Rmax, %g dB', ...
        cfg.multiSNRdB(is)));
end

xlabel('Time (ms)');
ylabel('Achievable sum-rate (bit/s/Hz)');
grid on;
legend('Location','best');
save_paper_figure(fig,cfg,'figure9_sum_rate');

% 绘制图10：每车速率的经验CDF。
fig = figure('Name','Figure10 rate CDF');
hold on;

for is = 1:S
    for im = 1:2
        % 提取当前SNR和方法下所有试验、车辆、时间点的速率。
        values = result.rates(is,im,:,:,:);

        % 将全部速率展开成一个列向量，并按从小到大排序。
        values = sort(values(:));

        % 排序后的第i个样本对应累计比例i/样本总数。
        % stairs绘制阶梯曲线，表示不超过横轴速率的样本比例。
        % 重复速率值会形成同一横坐标上的累计跳变。
        stairs(values,(1:numel(values))/numel(values), ...
            styles{im},'Color',colors(is,:), ...
            'DisplayName',sprintf('%s %g dB', ...
            methods{im},cfg.multiSNRdB(is)));
    end
end

xlabel('Per-vehicle rate (bit/s/Hz)');
ylabel('Empirical CDF');
grid on;
legend('Location','best');
save_paper_figure(fig,cfg,'figure10_rate_cdf');

% 绘制图11：角度、距离的联合预测RMSE。
% 这里使用EKF协方差，没有根据真实状态计算实际估计误差。
fig = figure('Name','Figure11 joint predicted RMSE');

for q = 1:2
    % 上图画角度，下图画距离。
    subplot(2,1,q);
    hold on;

    % 方差先按原单位汇总并开方，角度标准差最后由弧度转为度。
    factor = 1;
    unit = 'm';
    if q==1
        factor = 180/pi;
        unit = 'deg';
    end

    for is = 1:S
        for im = 1:2
            % 第5维是车辆：先对五辆车的方差求和。
            % 第3维是试验：再对各次Monte Carlo结果求平均。
            % 开平方得到联合预测RMSE：
            % sqrt(sum_k(mean_MC(P_k(q,q))))。
            % 该定义不是各车RMSE直接相加。
            y = factor*sqrt(reshape( ...
                mean(sum(result.variances(is,im,:,q,:,:),5),3),1,N));

            plot(t,y,styles{im},'Color',colors(is,:), ...
                'DisplayName',sprintf('%s %g dB', ...
                methods{im},cfg.multiSNRdB(is)));
        end
    end

    % 使用对数纵轴，便于比较不同数量级的预测误差。
    set(gca,'YScale','log');
    xlabel('Time (ms)');
    ylabel(['Joint predicted RMSE (' unit ')']);
    grid on;
    legend('Location','best');
end

save_paper_figure(fig,cfg,'figure11_predicted_rmse');

% 保存配置和全部统计数据，便于重新绘图、检查功率分配和约束。
save(fullfile(cfg.outputDir,'figures9_11_data.mat'),'cfg','result');
end
