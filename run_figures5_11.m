function run_figures5_11(profile)
%RUN_FIGURES5_11 独立生成论文图5-11；原run_figure4无需修改。
% run_figures5_11('quick')：2次单车/1次多车，检查全流程。
% run_figures5_11：100次单车/20次多车，用于统计结果。
setup_project();
if nargin<1, profile='default'; end
cfg=figures5_11_config(profile);
assert(exist('fmincon','file')==2,'Install Optimization Toolbox for Figures9-11.');
run_figures5_6(cfg);
run_figures7_8(cfg);
run_figures9_11(cfg);
fprintf('Figures5-11 saved to %s\n',cfg.outputDir);
end
