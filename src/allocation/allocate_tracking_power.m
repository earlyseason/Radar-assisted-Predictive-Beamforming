function [p,info] = allocate_tracking_power( ...
    rho,PT,lambda,pcrbWeights,method,cfg)
%ALLOCATE_TRACKING_POWER 在当前时隙，为所有车辆分配总功率PT。
% 两种方法：
%   waterfilling：最大化预测通信和速率，对应论文式(48)-(49)。
%   pcrb        ：最小化角度、距离预测PCRB之和，
%                 并满足和速率门限，对应式(64)、(74)-(75)。
%
% 输入：
%   rho         ：K×1通信系数，预测SNR_k=p_k*rho_k。
%   PT          ：所有车辆共享的总功率。
%   lambda      ：5×K矩阵，各车式(69)分解得到的特征值。
%   pcrbWeights ：5×K矩阵，式(73)分子中的权重。
%   method      ：'waterfilling'或'pcrb'。
%   cfg         ：门限比例、优化器迭代次数等配置。
%
% 输出：
%   p    ：K×1功率分配向量。
%   info ：最大预测速率、门限、求解状态及约束余量等。
%
% PCRB目标：
%   sum_k sum_i pcrbWeights(i,k)/(1+p_k*lambda(i,k))。
% 当前时隙优化期间，rho、lambda、pcrbWeights均保持固定。

% 将rho统一整理成列向量，防止行列方向不一致。
rho = rho(:);
K = numel(rho);

% 计算注水公式中的1/rho_k。
% realmin是最小的正规格化正浮点数，用来防止直接除以0。
invrho = 1./max(rho,realmin);

% 先计算注水解，既用于得到Rmax，也用于PCRB优化的可行初值。
% 论文式(49)：p_k=max(level-1/rho_k,0)。
% 通过二分法寻找水位level，使所有车辆功率之和等于PT。
low = min(invrho);        % 此水位下分配功率之和为0。
high = max(invrho)+PT;    % 提供一个足够高的水位上界。

for it = 1:70
    level = (low+high)/2;

    % max(...,0)逐元素执行，将负功率截为0。
    if sum(max(level-invrho,0))>PT
        high = level; % 功率超过预算，降低水位。
    else
        low = level;  % 功率尚未用完，提高水位。
    end
end

% 根据最终水位计算注水功率。
wf = max((low+high)/2-invrho,0);

% 消除二分求解的微小数值残差，使总功率等于PT。
wf = PT*wf/sum(wf);

% 计算相同预测信道条件下，注水能够达到的最大和速率。
info.Rmax = sum(log2(1+rho.*wf));

% 设置PCRB分配所需的最低预测和速率，默认Rt=0.9Rmax。
info.threshold = cfg.rateFraction*info.Rmax;

% 注水方法由上面的二分法直接求解，没有调用fmincon。
% 此处用1作为正常完成的标记。
info.exitflag = 1;

% 如果选择注水方法，直接返回；后面的PCRB优化不执行。
if strcmp(method,'waterfilling')
    p = wf;
    return;
end

% PCRB优化需要Optimization Toolbox中的fmincon。
if exist('fmincon','file')~=2
    error('allocate_tracking_power:MissingToolbox', ...
        'PCRB allocation requires Optimization Toolbox (fmincon).');
end

% 将实际功率p改写为功率比例z：
%   p_k=PT*z_k，sum(z)=1，0<=z_k<=1。
% 这样不同总功率下的优化变量都保持在相同范围。
%
% 通信速率变为log2(1+rhoScaled_k*z_k)。
% PCRB分母变为1+eigScaled(i,k)*z_k。
rhoScaled = PT*rho;
eigScaled = PT*lambda;

% 计算注水解对应的PCRB目标值，作为目标函数的归一化常数。
% wf/PT是注水功率比例，转置后为1×K，与5×K特征值矩阵按列相乘。
% baseline不随待优化变量z变化，因此除以它不改变最优解。
baseline = sum(sum(pcrbWeights./ ...
    (1+bsxfun(@times,eigScaled,(wf/PT).'))));

% 设置fmincon求解选项。
opts = optimoptions('fmincon', ...
    'Display','off', ...                 % 不显示每次迭代过程。
    'Algorithm','sqp', ...               % 使用序列二次规划算法。
    'SpecifyObjectiveGradient',true, ... % objective同时提供目标梯度。
    'SpecifyConstraintGradient',true, ...% constraint同时提供约束梯度。
    'MaxIterations',cfg.optimizerMaxIterations, ...
    'ConstraintTolerance',1e-8, ...      % 约束可行性的判断容差。
    'OptimalityTolerance',1e-7, ...      % 一阶最优性判断容差。
    'StepTolerance',1e-10);              % 优化步长判断容差。

% 求解PCRB功率分配。
%
% fmincon的参数依次是：
%   @objective ：目标函数及梯度。
%   wf/PT      ：初始功率比例；注水解满足预测速率门限。
%   [],[]      ：没有线性不等式约束。
%   ones(1,K),1：线性等式sum(z)=1。
%   zeros(K,1) ：下界z>=0。
%   ones(K,1)  ：上界z<=1。
%   @constraint：非线性和速率约束及梯度。
%   opts       ：求解选项。
[z,value,flag,output,multipliers] = fmincon( ...
    @objective,wf/PT,[],[],ones(1,K),1, ...
    zeros(K,1),ones(K,1),@constraint,opts);

% 保存优化器返回的信息。
info.exitflag = flag;                       % 求解退出状态。
info.scaledObjective = value;               % 除以baseline后的目标值。
info.rateMultiplier = multipliers.ineqnonlin;% 速率约束的拉格朗日乘子。
info.firstOrderOptimality = output.firstorderopt;

% 注意：rateMultiplier对应归一化后的优化问题，
% 不应直接当作未归一化PCRB目标的乘子。
% 正乘子通常表示速率约束正在限制最优解。

% 未正常收敛时停止，避免把失败结果当成PCRB最优分配。
if flag<=0
    error('allocate_tracking_power:SolverFailure', ...
        'PCRB optimizer failed (exitflag=%d).',flag);
end

% 将功率比例转换回实际功率。
% max(z,0)消除容差范围内可能出现的微小负值。
p = max(z,0)*PT;

% 计算预测速率约束余量：应不小于0，允许微小数值误差。
info.rateResidual = sum(log2(1+rho.*p))-info.threshold;

% 计算功率预算残差：应接近0。
info.budgetResidual = sum(p)-PT;

% 再次检查返回的实际功率是否满足约束。
assert(info.rateResidual>=-1e-6 && ...
    abs(info.budgetResidual)<=1e-6, ...
    'Infeasible power allocation.');

    function [f,g] = objective(z)
        % 嵌套目标函数，可直接读取外层的eigScaled、
        % pcrbWeights和baseline。

        % z.'是1×K行向量，将第k列特征值乘以z_k。
        % den(i,k)=1+PT*lambda(i,k)*z_k=1+p_k*lambda(i,k)。
        den = 1+bsxfun(@times,eigScaled,z.');

        % 对特征方向、车辆两个维度求和，再做数值归一化。
        f = sum(sum(pcrbWeights./den))/baseline;

        % 计算目标对各功率比例z_k的偏导，返回K×1梯度。
        %
        % d/dz_k [w/(1+PT*lambda*z_k)]
        %   = -w*PT*lambda/(1+PT*lambda*z_k)^2。
        %
        % sum(...,1)沿特征方向求和，再转为列向量。
        g = -sum(pcrbWeights.*eigScaled./den.^2,1).' ...
            /baseline;
    end

    function [c,ceq,gc,gceq] = constraint(z)
        % fmincon要求非线性不等式写成c(z)<=0。
        %
        % 原约束：
        %   sum_k log2(1+rhoScaled_k*z_k)>=Rt。
        % 因此写成：
        %   c(z)=Rt-sum_k log2(1+rhoScaled_k*z_k)<=0。
        c = info.threshold-sum(log2(1+rhoScaled.*z));

        % 没有非线性等式约束。
        % sum(z)=1已经通过fmincon的线性等式参数给出。
        ceq = [];

        % 非线性不等式对z的梯度，大小K×1。
        % MATLAB的log是自然对数，因此log(2)是ln(2)。
        % d/dz_k log2(1+a*z_k)=a/((1+a*z_k)*ln(2))。
        gc = -rhoScaled./((1+rhoScaled.*z)*log(2));

        % 没有非线性等式，因此也没有对应梯度。
        gceq = [];
    end
end