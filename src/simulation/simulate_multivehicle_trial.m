function out = simulate_multivehicle_trial(configs,truths,PT,method,cfg)
%SIMULATE_MULTIVEHICLE_TRIAL 一次完整的多车功率分配与EKF跟踪试验。
% 各车使用独立波束、独立EKF，但共享总发射功率PT。
% 忽略波束间干扰，不模拟车辆ID关联。
%
% 输入：
%   configs ：各车配置组成的结构体数组。
%   truths  ：各车真实轨迹组成的元胞数组。
%   PT      ：所有车辆共享的总发射功率。
%   method  ：'waterfilling'或'pcrb'。
%   cfg     ：公共实验参数和诊断选项。
% 输出：
%   out     ：各时刻的速率、功率、后验方差和优化诊断信息。

K = numel(configs);       % 车辆数量。
N = numel(truths{1}.t);   % 时间点数量，假设各车共用相同时间网格。

% 各车当前更新后的状态估计和误差协方差。
% 每个post{k}是状态结构体，每个P{k}是5×5矩阵。
post = cell(1,K);
P = cell(1,K);

% 各车当前时隙将使用的接收波束角。
rx = zeros(1,K);

% 保存每辆车、每个时间点的实际速率和分配功率。
out.rate = zeros(K,N);
out.power = zeros(K,N);

% 保存后验方差，维度为：
% [状态分量，车辆编号，时间点]。
% 状态分量1为角度，2为距离。
out.variance = zeros(2,K,N);

% 保存优化时使用的预测和速率门限、预测和速率、注水最大预测和速率。
out.threshold = zeros(1,N);
out.predictedRate = zeros(1,N);
out.Rmax = zeros(1,N);

% 保存优化退出标记及约束余量。
out.exitflag = ones(1,N);
out.rateResidual = zeros(1,N);   % 预测和速率减门限，应不小于0（容差内）。
out.budgetResidual = zeros(1,N); % 已分配总功率减PT，应接近0。

% 检查是否开启额外诊断记录。
% isfield先检查字段存在，&&短路运算避免访问不存在的字段。
capture = isfield(cfg,'captureAllocation') && cfg.captureAllocation;

if capture
    % 保存每个时隙功率优化器的输入。
    out.allocationRho = zeros(K,N);           % 通信单位功率SNR系数。
    out.allocationEigenvalues = zeros(5,K,N); % 各车信息矩阵特征值。
    out.allocationWeights = zeros(5,K,N);     % 角度、距离PCRB的权重。
    out.rateMultiplier = zeros(1,N);          % 速率约束的拉格朗日乘子。

    % 用直接矩阵求解计算PCRB目标，检查谱分解实现是否一致。
    out.directPCRBObjective = zeros(1,N);
    AbarByVehicle = cell(1,K); % 式(69)待分解的矩阵，不是式(66)的A。
    out.paperA = zeros(5,5,K,N); % 式(66)：A=Hn'*QmTilde^(-1)*Hn。
    out.paperB = zeros(5,5,K,N); % 式(66)：B=Mpred^(-1)。
end

% 分别初始化各车EKF。
% initialize_tracking通过真实初值加随机误差模拟初始估计。
for k = 1:K
    [post{k},P{k}] = initialize_tracking(configs(k));

    % 初始时刻接收波束采用初始估计角度。
    rx(k) = post{k}.theta;
end

for j = 1:N
    % 当前MATLAB下标j对应论文时隙n=j-1。

    % 存放各车当前时隙的预测状态、预测协方差、
    % 以及再向前预测一个时隙的状态。
    pred = cell(1,K);
    Ppred = cell(1,K);
    future = cell(1,K);

    % 五维实数状态对应五个特征值及其目标权重。
    lambda = zeros(5,K);      % 式(69)的lambda_i：Lambda的对角元素。
    pcrbWeights = zeros(5,K); % 式(73)：|Btilde(1,i)|^2+|Btilde(2,i)|^2。

    % 各车通信SNR写成p_k*rho_k。
    rho = zeros(K,1);

    for k = 1:K
        c = configs(k); % 取出当前车辆配置。

        if j==1
            % 初始时刻不推进状态，直接使用初始估计及P0。
            pred{k} = post{k};
            Ppred{k} = P{k};
        else
            % 根据上一时隙的后验结果，预测当前状态及协方差。
            [pred{k},Ppred{k}] = ekf_predict(post{k},P{k},c);
        end

        % 再向前预测一步，提前准备下一时隙车辆的接收波束方向。
        % 初始时刻得到theta_hat(1|0)；
        % 后续时刻得到theta_hat(n+1|n-1)。
        future{k} = state_step(pred{k},c,false);

        % 计算功率分配所用的通信系数rho。
        % 只使用预测距离，假设收发波束完全对准：
        % SNR_pred = p_k * Nt*M*|alpha_pred|^2/sigmaC^2。
        rho(k) = c.Nt*c.M*(c.alphaReference/pred{k}.d)^2 ...
            /c.commNoisePower;

        % 式(65)：Qm=QmTilde/p。设p=1，取得QmTilde的对角元素。
        % Qm是测量噪声协方差；论文Rn是和速率，避免用R混指两者。
        unit = c;
        unit.txPower = 1;

        % 在预测状态处建立观测模型。
        % 发射角也采用预测角，因此此工作点的delta=1。
        % Hn始终保留为原始观测雅可比，对应式(41)中的Hn。
        % QmTildeDiag为单位功率测量协方差的对角向量，非完整矩阵。
        [~,Hn,QmTildeDiag] = radar_measurement_model( ...
            pred{k},pred{k}.theta,unit);

        % 排除无效方差对应的观测行。
        valid = isfinite(QmTildeDiag) & QmTildeDiag>0;
        Hn = Hn(valid,:);
        QmTildeDiag = QmTildeDiag(valid);

        % 辅助变量Hwhite=QmTilde^(-1/2)*Hn，用于避免显式求逆。
        % 不覆盖Hn，使观测雅可比与白化后的矩阵名称明确区分。
        Hwhite = bsxfun(@rdivide,Hn,sqrt(QmTildeDiag));

        % 式(66)：A=Hn'*QmTilde^(-1)*Hn，B=Mpred^(-1)。
        % 代码保留Ppred作为EKF接口，Mpred是论文Mn|n-1的局部别名。
        A = Hwhite'*Hwhite;
        Mpred = Ppred{k};
        L = chol(Mpred,'lower'); % Mpred=L*L'。
        B = L'\(L\eye(5));      % 解线性方程得到B，避免inv(Mpred)。

        % 式(67)-(69)采用B=Bhalf*Bhalf'的因子约定。
        % 取Bhalf=L'^(-1)，则BInvHalf=Bhalf^(-1)=L'。
        % BInvHalf不是对B逐元素开方，也不是固定采用对称平方根。
        BInvHalf = L';
        % 式(69)分解的是Abar=B^(-1/2)*A*B^(-H/2)，不再把它命名为A。
        % 下式与原(Hwhite*L)'*(Hwhite*L)相同，保留乘法顺序以便回归核对。
        Abar = (Hwhite*BInvHalf')'*(Hwhite*BInvHalf');

        if capture
            AbarByVehicle{k} = Abar;
            out.paperA(:,:,k,j) = A;
            out.paperB(:,:,k,j) = B;
        end

        % 式(69)：Abar=U*Lambda*U'，Lambda为特征值对角矩阵。
        % 该信息矩阵理论上半正定，将数值产生的负特征值截为0。
        [U,Lambda] = eig((Abar+Abar')/2);
        lambda(:,k) = max(real(diag(Lambda)),0);

        % 式(70)：Btilde=B^(-H/2)*U，C=Btilde*(I+p*Lambda)^(-1)*Btilde'。
        % 式(71)：中间对角矩阵的元素为1/(1+p*lambda_i)。
        Btilde = BInvHalf'*U;

        % 提取角度、距离两个对角元素之和的权重。
        % 因而：
        % C_k(1,1)+C_k(2,2)
        %   = sum_i pcrbWeights(i,k)/(1+p_k*lambda(i,k))，对应式(72)-(73)。
        % 角度使用弧度，不在优化目标中转换成度。
        pcrbWeights(:,k) = ...
            (abs(Btilde(1,:)).^2+abs(Btilde(2,:)).^2).';
    end

    % 根据各车预测通信系数和PCRB功率函数，联合分配总功率PT。
    % 注水方法最大化预测和速率；
    % PCRB方法最小化角度、距离预测方差和，并满足速率门限。
    [powers,info] = allocate_tracking_power( ...
        rho,PT,lambda,pcrbWeights,method,cfg);

    if capture
        % 保存当前时隙优化问题的输入，便于离线重新求解。
        out.allocationRho(:,j) = rho;
        out.allocationEigenvalues(:,:,j) = lambda;
        out.allocationWeights(:,:,j) = pcrbWeights;

        % 仅在优化器返回对应字段时记录速率约束乘子。
        if isfield(info,'rateMultiplier')
            out.rateMultiplier(j) = info.rateMultiplier;
        end

        % 不通过特征值公式，直接求出候选功率下的后验协方差。
        % C = L*(I+p*Abar)^(-1)*L'，其中Abar是式(69)的变换矩阵。
        % MATLAB的左除\用于解线性方程，避免显式求逆。
        for kk = 1:K
            L = chol(Ppred{kk},'lower');
            C = L*((eye(5)+powers(kk)*AbarByVehicle{kk})\L');

            out.directPCRBObjective(j) = ...
                out.directPCRBObjective(j)+C(1,1)+C(2,2);
        end

        % 用谱分解公式计算同一个目标，再与直接求解结果比较。
        spectral = sum(sum(pcrbWeights./ ...
            (1+bsxfun(@times,lambda,powers.'))));

        % 两者差异超出容差时停止，提示实现存在不一致。
        assert(abs(spectral-out.directPCRBObjective(j)) ...
            <1e-7*max(1,abs(spectral)), ...
            'Direct covariance and spectral PCRB objectives disagree.');
    end

    % 保存本时隙功率、预测门限和注水最大预测和速率。
    out.power(:,j) = powers;
    out.threshold(j) = info.threshold;
    out.Rmax(j) = info.Rmax;

    % 根据预测距离和理想对准假设计算优化器中的和速率。
    % 该值与后面按真实信道计算的实际和速率可能不同。
    out.predictedRate(j) = sum(log2(1+rho.*powers));
    out.exitflag(j) = info.exitflag;

    % 记录速率约束和总功率约束的余量。
    out.rateResidual(j) = out.predictedRate(j)-info.threshold;
    out.budgetResidual(j) = sum(powers)-PT;

    for k = 1:K
        % 将联合优化得到的第k辆车功率写入其本时隙配置。
        c = configs(k);
        c.txPower = powers(k);

        % RSU使用当前一步预测角作为发射方向。
        tx = pred{k}.theta;

        % 取出当前车辆、当前时刻的真实状态。
        % 真实状态只用于仿真信道、生成观测及评价性能。
        tr = truths{k};
        x = struct( ...
            'theta',tr.theta(j), ...
            'd',tr.d(j), ...
            'v',tr.v(j), ...
            'beta',tr.beta(j));

        % 按真实信道和实际收发波束计算当前车辆的速率。
        % rx(k)为之前提前准备的接收波束方向。
        out.rate(k,j) = communication_rate(x,tx,rx(k),c);

        if j>1 && powers(k)>0
            % 非初始时刻且功率大于0，才生成雷达观测。
            meas = radar_measurement(x,tx,powers(k),c,true);

            % 用当前观测修正预测，得到当前时隙的后验估计及协方差。
            [post{k},P{k}] = ekf_update( ...
                pred{k},Ppred{k},meas,tx,c);
        else
            % 初始时刻仅保留初始化结果。
            % 后续零功率车辆没有观测，后验结果直接采用预测结果。
            post{k} = pred{k};
            P{k} = Ppred{k};
        end

        % 保存当前角度和距离的后验方差。
        % 注意：j=1保存的是P0，而非使用当前功率更新后的协方差。
        out.variance(:,k,j) = [P{k}(1,1);P{k}(2,2)];

        % 为下一时隙保存提前预测的接收角。
        % 该角度来自本时隙测量更新前的future，保持波束通知时序。
        rx(k) = future{k}.theta;
    end
end
end
