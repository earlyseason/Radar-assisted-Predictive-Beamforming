function result = run_figures5_6(cfg)
%RUN_FIGURES5_6 绘制单车角度、距离的实际RMSE与预测RMSE。
% 图5：角度误差；图6：距离误差。
%
% 实际RMSE：根据多次试验的“估计值－真实值”计算。
% 预测RMSE：根据EKF更新后的误差协方差计算，
% 对应论文式(60)中线性化预测PCRB与后验误差协方差的关系。
%
% 输入：
%   cfg ：实验配置；不传入时使用默认配置。
% 输出：
%   result.actual    ：实际RMSE，大小为 A×2×N。
%   result.predicted ：协方差预测RMSE，大小为 A×2×N。
%   result.t         ：时间轴，单位为秒。
% 第2维的两个分量依次表示角度、距离；角度内部使用弧度。

% 未传入配置时，读取图5–11的默认实验配置。
setup_project();
if nargin<1
    cfg = figures5_11_config();
end

A = numel(cfg.antennaCounts);       % 待比较的天线配置数量。
N = round(cfg.duration/cfg.dt)+1;   % 时间采样点数，包含初始时刻。

% 累加数组的三个维度：天线配置、状态分量、时间点。
squared = zeros(A,2,N);   % 累加各次试验的角度、距离估计误差平方。
variances = zeros(A,2,N); % 累加EKF后验协方差中的角度、距离方差。

for ia = 1:A
    % 复制公共配置，设置当前比较的RSU收发天线数。
    current = cfg;
    current.Nt = cfg.antennaCounts(ia);
    current.Nr = current.Nt;

    for mc = 1:cfg.monteCarloRuns
        % 为本次试验生成真实轨迹。
        % 同一mc在不同天线配置下采用相同轨迹种子。
        % 默认paper_nominal模式不加过程噪声，因此各次真实轨迹相同。
        rng(cfg.figure4Seed+mc,'twister');
        truth = figure4_truth(cfg);

        % 设置初始估计误差和雷达测量噪声的随机种子，
        % 运行一次完整的单车EKF闭环仿真。
        rng(cfg.figure4Seed+100000+mc,'twister');
        trial = simulate_figure4_trial(current,truth);

        % 提取更新后估计的前两个分量，与真实角度、距离作差。
        % errors为2×N：第1行是角度误差，第2行是距离误差。
        errors = trial.estimate(1:2,:)-[truth.theta;truth.d];

        % 将误差逐元素平方，重排为1×2×N，
        % 累加到当前天线配置对应的位置。
        squared(ia,:,:) = squared(ia,:,:) + reshape(errors.^2,1,2,N);

        % 保存每个时刻EKF对自身估计误差的方差预测。
        % P(1,1)为角度方差，P(2,2)为距离方差。
        % 初始时刻对应P0；之后对应各时隙测量更新后的Ppost。
        for j = 1:N
            variances(ia,:,j) = variances(ia,:,j) + ...
                [trial.covariance(1,1,j),trial.covariance(2,2,j)];
        end
    end

    % 报告当前天线配置的全部试验已经完成。
    fprintf('Figures 5-6: Nt=Nr=%d complete.\n',current.Nt);
end

% 实际RMSE：先对误差平方求Monte Carlo平均，再开平方。
% 不能直接平均带正负号的误差，否则正负误差可能相互抵消。
result.actual = sqrt(squared/cfg.monteCarloRuns);

% 预测RMSE：先对后验方差求Monte Carlo平均，再开平方。
% 此处没有与真实状态作差，使用的是EKF自身计算的协方差。
result.predicted = sqrt(variances/cfg.monteCarloRuns);

% 各次试验使用相同的采样时间轴。
result.t = truth.t;

% 两张图的输出名称和纵轴单位。
names = {'figure5_angle_rmse','figure6_distance_rmse'};
units = {'deg','m'};

for q = 1:2
    % q=1绘制角度RMSE；q=2绘制距离RMSE。
    fig = figure('Name',names{q});
    hold on;

    % 为每种天线配置分配不同颜色。
    colors = lines(A);

    % 角度RMSE从弧度转换为度；距离RMSE保持米。
    factor = 1;
    if q==1
        factor = 180/pi;
    end

    for ia = 1:A
        % 实线：由后验协方差得到的预测RMSE。
        % 将1×1×N的数据整理成1×N时间序列。
        % 时间乘1e3，从秒换算为毫秒。
        semilogy(truth.t*1e3, ...
            factor*reshape(result.predicted(ia,q,:),1,N), ...
            '-','Color',colors(ia,:), ...
            'DisplayName',sprintf('N=%d predicted',cfg.antennaCounts(ia)));

        % 虚线：根据多次试验的实际估计误差计算的RMSE。
        % 同一种天线配置的预测曲线和实际曲线采用相同颜色。
        semilogy(truth.t*1e3, ...
            factor*reshape(result.actual(ia,q,:),1,N), ...
            '--','Color',colors(ia,:), ...
            'DisplayName',sprintf('N=%d empirical',cfg.antennaCounts(ia)));
    end

    % 设置对数纵轴，便于同时观察不同数量级的误差。
    set(gca,'YScale','log');
    xlabel('Time (ms)');
    ylabel(['RMSE (' units{q} ')']);
    grid on;

    % 图例文字来自各曲线的DisplayName。
    legend('Location','best');

    % 保存当前图的PNG图片和可编辑FIG文件，并按需创建输出目录。
    save_paper_figure(fig,cfg,names{q});
end

% 保存配置、实际RMSE、预测RMSE和时间轴，方便后续分析或重新绘图。
save(fullfile(cfg.outputDir,'figures5_6_data.mat'),'cfg','result');
end
