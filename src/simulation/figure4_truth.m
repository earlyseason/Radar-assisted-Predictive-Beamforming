function truth = figure4_truth(cfg)
%FIGURE4_TRUTH 图 4 的仿真真实轨迹，与 EKF 状态估计分开保存。
% 输入 cfg 包含初始状态、时隙长度、总时长和 truthMode。
% 输出 truth 中的 n/t/theta/d/v/beta 均为按时隙排列的真实状态序列；
% EKF 只通过模拟的雷达观测跟踪它，而不会直接读取这些真实状态。
switch cfg.truthMode
    case 'geometry'
        % 几何模式：车辆沿直线以恒定速度行驶，RSU 设在坐标原点。
        % MATLAB 下标从 1 开始，但论文的时隙编号从 n=0 开始。
        truth.n = 0:round(cfg.duration/cfg.dt);
        truth.t = truth.n*cfg.dt;
        % 初始距离 d0 和角度 theta0 分解成沿道路方向、垂直道路方向的距离。
        % 行驶过程中只改变纵向坐标；车辆通过 RSU 正前方后，该值可为负。
        longitudinal = cfg.x0.d*cos(cfg.x0.theta) - cfg.x0.v*truth.t;
        perpendicular = cfg.x0.d*sin(cfg.x0.theta);
        % 用直角坐标还原 RSU 到车辆的距离和方位角。
        % hypot(x,y) = sqrt(x^2+y^2)；atan2(y,x) 保留正确的象限。
        truth.d = hypot(longitudinal,perpendicular);
        truth.theta = atan2(perpendicular,longitudinal);
        % 严格直线匀速：速度不随时间变化。
        truth.v = cfg.x0.v*ones(size(truth.t));
        % 论文式 (3) 在雷达散射截面 RCS 恒定时给出 beta ∝ 1/d。
        % 由初始 beta0 和 d0 推得每个时刻 beta(t)=beta0*d0/d(t)。
        truth.beta = cfg.x0.beta*cfg.x0.d./truth.d;
    case 'paper_nominal'
        % 论文式 (30) 的离散状态方程，不加入随机过程噪声。
        % 这是 Figure 4 配置的默认真实轨迹模式。
        truth = generate_truth(cfg,false);
    case 'paper_process'
        % 同一状态方程，但每次推进都加入角度、距离、速度、beta 的过程噪声。
        truth = generate_truth(cfg,true);
    otherwise
        % 配置中的模式名不合法时立即报错，避免静默生成错误轨迹。
        error('figure4_truth:UnknownMode','Unknown truthMode: %s',cfg.truthMode);
end
end
