# 雷达辅助预测波束成形 MATLAB 仿真

根目录保留常用入口。修改参数进入 config，研究算法进入 src。

## 运行

MATLAB当前文件夹切到本目录，直接运行（入口自动设置函数路径）：

```matlab
run_figure4             % 图4：单车平均下行速率
run_figures5_6          % 图5-6：角度、距离RMSE
run_figures7_8          % 图7-8：雷达与反馈方案对比
run_figures9_11         % 图9-11：五车联合功率分配
run_figures5_11('quick') % 少量试验检查图5-11全流程
run_figures5_11          % 默认试验次数运行图5-11
```

图9-11需要Optimization Toolbox（fmincon），图4-8使用基础MATLAB。

## 目录

| 位置 | 内容 |
|---|---|
| 根目录 run_*.m | 常用仿真入口 |
| setup_project.m | 设置项目函数搜索路径 |
| config/ | 参数配置：paper_config、figure4_config、figures5_11_config |
| src/models/ | 运动、阵列、雷达和通信模型 |
| src/estimation/ | EKF预测、更新、初始化 |
| src/simulation/ | 真实轨迹及单车、多车闭环 |
| src/allocation/ | 注水及PCRB功率分配 |
| src/io/ | 图像保存 |
| examples/ | 阶段1-2教学演示、独立单文件版 |
| diagnostics/ | 图9速率约束诊断 |
| tests/ | 数值一致性检查 |
| docs/ | 公式、实验假设和诊断说明 |
| results/ | 已有和后续仿真结果 |
| archive/ | 整理时发现的错位文件原稿 |

## 自定义配置与辅助命令

直接调用配置或底层函数前，先运行一次setup_project：

```matlab
setup_project
cfg = figures5_11_config();
cfg.multiRuns = 100;
run_figures9_11(cfg);
```

设置路径后，教学演示和检查仍按原名称调用：

```matlab
setup_project
run_stage12
verify_figures5_11
diagnose_figure9
```

## 输出与复现边界

图4输出到results；图5-11输出到results/figures5_11/default或quick。
PNG用于查看，FIG可在MATLAB编辑，MAT保存统计数据。整理时保留了原有结果。

图7-8的反馈方案仍有较多失锁；图9的10dB速率约束仍可能激活，尚未与论文完整一致。
此次目录整理不改变这些模型选择。

- [图4说明](docs/FIGURE4_README.md)
- [图5-11模型和运行说明](docs/FIGURES5_11_README.md)
- [图9约束诊断](docs/FIGURE9_DIAGNOSIS.md)
- [代码与论文符号对照](docs/PAPER_SYMBOLS.md)
- [整理前总说明](docs/README_legacy.md)

整理发现原figures5_11_config.m的内容是run_figures9_11函数，已保留为
archive/figures5_11_config_misplaced.m.txt，并恢复参数配置函数。
