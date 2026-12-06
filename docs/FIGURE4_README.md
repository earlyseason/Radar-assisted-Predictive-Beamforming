# 图 4：单车下行速率的 MATLAB 仿真

在 MATLAB 中将当前文件夹设为本目录，运行 `run_figure4`。
本实现只使用基础 MATLAB 运算，不需要通信、相控阵或优化工具箱。

## 计算公式

使用式 (13)-(18) 的瞬时可达速率，而非实际编码误码率/吞吐量：

R_n = log2(1 + p * Nt * M * |alpha_n|^2 * gTx_n * gRx_n / sigmaC^2)

其中 |alpha_n|^2 = alphaReference^2 / d_n^2，
gTx_n = |a(theta_true)' * a(theta_tx)|^2，
gRx_n = |u(theta_rx)' * u(theta_true)|^2。
导向矢量归一化，故增益不超过 1；Nt*M 必须保留在 SNR 中。

一辆车，p=10（发射 SNR=10 dB、雷达噪声功率=1），M=32；
分别计算 Nt=Nr=16、32、64、128。每次试验先算 log2(1+SNR)，
最后对速率做 Monte Carlo 平均，并非对 SNR 平均后再取对数。

## 时间线

- n-1 更新后，用状态预测得到 theta_hat(n|n-1) 和 theta_hat(n+1|n-1)。
- n 时隙，RSU 使用 theta_hat(n|n-1) 发射。
- n 时隙，车辆使用上个数据块收到的 theta_hat(n|n-2) 接收。
- n 时隙信号中携带 theta_hat(n+1|n-1)，供 n+1 时隙接收使用。
- 当前回波生成测量，再用 EKF 得到 n 的更新状态。
- 首次训练初始化 n=0 的波束以及 n=1 的接收方向；n>=2 严格按两步历史。

`simulate_figure4_trial` 中只有模拟器读取 truth；`ekf_update` 只读取
测量、预测状态、预测协方差和已知发射角。EKF 的测量噪声协方差按
预测状态计算，未读取真实 beta 或真实波束失配来计算卡尔曼更新。

## 复现设置与边界

论文参数在 `paper_config`；`figure4_config` 的补充设置包括：

- 100 次 Monte Carlo 试验，以及固定随机种子；
- 初始训练误差标准差为 0.1 度、0.5 m、1 m/s，复 beta 误差 RMS=0.1；
- 默认真实轨迹 `paper_nominal`：按式 (30) 无噪外推，测量加随机噪声；
  EKF 的预测协方差仍加入论文给定的 Qs。真实轨迹与滤波状态分别保存。

原文没有给出初始协方差、随机种子、平均次数，也没有完全说明用于
图 4 的真实轨迹生成方式。上述是明确记录的实现选择，因此这是模型与
主要趋势的复现，不保证与原图每一点重合。

可在 `figure4_config` 切换 `truthMode`：

- `paper_nominal`：默认的式 (30) 无噪轨迹。
- `geometry`：严格直线匀速几何轨迹，beta 按恒定 RCS 的 1/d 更新。
- `paper_process`：式 (30) 的随机过程轨迹，过程噪声参数同论文。

后两种轨迹会改变最小距离、过站时间和曲线形状；不用于人为对齐原图。
随机近似轨迹若产生非正距离，程序会明确报错而非强行修改真实状态。

为统一处理实数角度/距离/速度与复 beta，EKF 状态采用
[theta,d,v,real(beta),imag(beta)]，测量采用
[real(array);imag(array);delay;Doppler]。
圆对称复噪声的实部、虚部各使用一半方差。解析雅可比与论文四维复数
紧凑记法对应，但实际采用五维实数协方差。

## 文件

- `run_figure4.m`：主入口，进行天线配置循环、统计、画图和保存。
- `figure4_config.m`：图 4 参数和明确记录的实现选择。
- `figure4_truth.m`：独立的仿真真实轨迹。
- `simulate_figure4_trial.m`：一次完整的预测、发射、观测、更新闭环。
- `ekf_predict.m`：式 (30)、(34)、(42) 的五维实数表示。
- `radar_measurement_model.m`：测量均值、解析雅可比和预测噪声方差。
- `ekf_update.m`：EKF 更新，使用等价的五维白化求解以减少计算量。
- `communication_rate.m`：真实信道中的波束增益及下行可达速率。
- 原有 `state_step.m`、`radar_measurement.m`、`steering_vector.m` 等为共用函数。

## 输出

结果保存在 `results/`：

- `figure4_rate.png`、`figure4_rate.fig`：四种天线规模的速率曲线。
- `figure4_diagnostics.png`：真实距离与平均收发波束增益。
- `figure4_data.mat`：配置、逐次速率、平均曲线及首个试验的估计/协方差。

默认参数下的一次可重复运行得到峰值约 8.589、9.599、10.618、11.620
bit/s/Hz，时间约在 1240-1260 ms。输出速率经过检查不超过完全对准参照。
