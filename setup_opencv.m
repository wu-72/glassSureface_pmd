% setup_opencv.m - 配置OpenCV环境变量的脚本
clc; clear;  % 清屏、清空工作区变量（可选）
% 设置OpenCV的安装路径（替换为你的实际路径！）
opencvPath = 'E:\01work\04libraries\opencv460\opencv\build';
% 拼接OpenCV的bin目录（vc15/vc16根据你的OpenCV版本调整）
opencvBinPath = fullfile(opencvPath, 'x64', 'vc15', 'bin');
% 添加到系统环境变量PATH（避免路径拼接错误，推荐用fullfile）
currentPath = getenv('PATH');
setenv('PATH', [opencvBinPath ';' currentPath]);
% 验证是否配置成功（可选）
disp(['已添加OpenCV路径：', opencvBinPath]);