function [pred,Ppred,F] = ekf_predict(post,P,cfg)
%EKF_PREDICT EKF 的预测步骤，对应论文式 (30)、(34)、(42)。
% 输入：
%   post ：上一时隙测量更新后的状态估计。
%   P    ：与 post 对应的 5×5 估计误差协方差矩阵。
%   cfg  ：时隙长度、过程噪声标准差等参数。
% 输出：
%   pred  ：当前时隙的预测状态，尚未利用当前测量修正。
%   Ppred ：当前时隙的预测误差协方差。
%   F     ：状态转移函数在 post 处的 5×5 雅可比矩阵。
%
% 五维实数状态顺序：
% [theta; d; v; real(beta); imag(beta)]。

% 按运动模型预测下一状态。
% false 表示不随机加入过程噪声；噪声的不确定性由后面的 Q 表示。
pred = state_step(post,cfg,false);

% 提取上一时隙的状态估计，用于计算雅可比矩阵。
t = post.theta; % 此处 t 表示角度，不是时间。
d = post.d;     % 距离估计。
v = post.v;     % 速度估计。
dt = cfg.dt;    % 一个时隙的时间长度。
br = real(post.beta); % 反射系数的实部。
bi = imag(post.beta); % 反射系数的虚部。

% beta 状态方程中的缩放因子：
% beta_next = beta * scale。
scale = 1+v*dt*cos(t)/d;

% 状态转移雅可比矩阵 F，用于局部线性化非线性运动模型。
% F(i,j) 表示第 i 个下一状态分量对第 j 个当前状态分量的偏导。
% 各行依次对应：角度、距离、速度、beta 实部、beta 虚部。
% 各列按相同顺序排列；所有偏导都在当前 post 处计算。
F = [1+v*dt*cos(t)/d, -v*dt*sin(t)/d^2, dt*sin(t)/d, 0, 0; ...
     v*dt*sin(t), 1, -dt*cos(t), 0, 0; ...
     0, 0, 1, 0, 0; ...
     -br*v*dt*sin(t)/d, -br*v*dt*cos(t)/d^2, br*dt*cos(t)/d, scale, 0; ...
     -bi*v*dt*sin(t)/d, -bi*v*dt*cos(t)/d^2, bi*dt*cos(t)/d, 0, scale];

% 构造过程噪声协方差 Q，对应论文 Qs 的五维实数表示。
% 标准差平方后得到方差；对角形式表示假设各分量的过程噪声互不相关。
% beta 的复噪声总方差为 sigmaBeta^2，实部、虚部各分配一半。
Q = diag([cfg.sigmaTheta^2,cfg.sigmaDistance^2,cfg.sigmaVelocity^2, ...
    cfg.sigmaBeta^2/2,cfg.sigmaBeta^2/2]);

% 预测误差协方差：
% F*P*F'：上一时隙的估计误差经运动模型传播后的不确定性。
% Q：当前这一步新增加的过程不确定性。
% F 是实数矩阵，因此这里的 ' 等价于普通转置。
Ppred = F*P*F' + Q;

% 消除浮点计算造成的微小不对称，使协方差矩阵保持对称。
Ppred = (Ppred+Ppred')/2;
end