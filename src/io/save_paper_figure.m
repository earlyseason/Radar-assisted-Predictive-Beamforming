function save_paper_figure(fig,cfg,name)
%SAVE_PAPER_FIGURE 每张图同时保存PNG和可编辑FIG。
if ~exist(cfg.outputDir,'dir'), mkdir(cfg.outputDir); end
exportgraphics(fig,fullfile(cfg.outputDir,[name '.png']),'Resolution',180);
savefig(fig,fullfile(cfg.outputDir,[name '.fig']));
end
