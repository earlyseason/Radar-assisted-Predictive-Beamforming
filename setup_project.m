function root = setup_project()
%SETUP_PROJECT 添加代码路径；结果、文档及归档不加入MATLAB搜索路径。
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'config'),fullfile(root,'diagnostics'), ...
    fullfile(root,'tests'),fullfile(root,'examples'));
addpath(genpath(fullfile(root,'src')));
end
