%% SCOTS+STEREO
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 本代码使用双目+偏折术实现镜面物体面型测量。为了提高计算速度，推荐使用并行。
%
% Author: PeideYang, TingChen, xiangchaoZhang, yunuoChen, weiLang
% 202406 / Version 1.0
%
% Institution: Shanghai Engineering Research Center 
%              of Ultra-Precision Optical Manufacturing, 
%              School of Information Science and Technology, 
%              Fudan University
%
% Ref. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% function DLLmain_r20240621_0822(fullPath,pics_path_C1,pics_path_C2)

clear; clf;close all;clc;

addpath("Matching_0902\")
addpath('.\Utils\');
addpath('.\SCOTS_Toolbox\');
addpath('.\Refrat_Reflect_ToolBox_1103\');
addpath('.\parfor_progressbar\');
addpath('.\Reconstruction\');
addpath('.\2022_WavefrontCompensator');
addpath('.\pointCloudRegister\')
addpath('.\The Whale Optimization Algorithm\')


%% ini配置文件读取
config = readINIwithArray('TemplateConfig.ini');

% load模板名：
template_name = config.compare.template_name;
%重复性测试
RSD_det= config.compare.rsd_det;
%是否显示过程图
show_pics = config.compare.show_pics;

% load三坐标数据:
folderPath_CMM = config.compare.cmm_path;%三坐标数据文件路径
fileName_CMM_mode = config.compare.cmm_mode_name;%标定文件名
folderPath_CMM_mode= strcat(folderPath_CMM, '\');
fullPath_CMM_mode=strcat(folderPath_CMM_mode, fileName_CMM_mode);
load(fullPath_CMM_mode,'data_cmm','markPoints_cmm','centralPoints_cmm');
%---------------------26.1.27临时加一下------------------
 data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
%--------------------------------------------------------------------------------------------------------------
data_cmm_mode=data_cmm;
markPoints_cmm_mode=markPoints_cmm;


fileName_CMM_det = config.compare.cmm_det_name;%标定文件名
folderPath_CMM_det= strcat(folderPath_CMM, '\');
fullPath_CMM_det=strcat(folderPath_CMM_det, fileName_CMM_det);
load(fullPath_CMM_det,'data_cmm','markPoints_cmm','centralPoints_cmm');
%---------------------26.1.27临时加一下------------------
 data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
%--------------------------------------------------------------------------------------------------------------
data_cmm_det=data_cmm;
markPoints_cmm_det=markPoints_cmm;


% load PMD数据:

% PMD数据路径:
folderPath_PMD = config.compare.pmd_path;%pmd数据文件路径
folderPath_PMD= strcat(folderPath_PMD, '\');
folderPath_PMD = fullfile(folderPath_PMD, template_name); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD, 'dir')
    mkdir(folderPath_PMD);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD);
end
% load以及save模板数据
folderPath_PMD_template = fullfile(folderPath_PMD, 'template_data'); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD_template, 'dir')
    mkdir(folderPath_PMD_template);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD_template);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD_template);
end
folderPath_PMD_template= strcat(folderPath_PMD_template, '\');
%三个mark点（2d）
load([folderPath_PMD_template,'markpoints_pmd.mat'],'markPoints_pmd');
%三个mark点（3d，pmd坐标系下）
load([folderPath_PMD_template,'markpoints_pmd_match.mat'], "markpoints_pmd_match");
%四个角点和中心点（3d）
load([folderPath_PMD_template,'corner_points1_match.mat'], "corner_points1_match");
%玻璃面型点云
load([folderPath_PMD_template,'W_mode.mat'], "Measured_Centroid_W_mode");
%玻璃面型zernike系数
load([folderPath_PMD_template,'coefficients_Z_mode.mat'], "coefficients_Z_mode");
%玻璃面型z向补偿值
load([folderPath_PMD_template,'Delta_Z_mode.mat'], "Delta_Z_mode");
%三坐标变换到pmd坐标系的RT矩阵
load([folderPath_PMD_template,'tform_RT.mat'],'R','T');
%三坐标变换到pmd坐标系的ICP变换矩阵
load([folderPath_PMD_template,'tform_icp.mat'],'tform_icp');
%变换后的三坐标数据
load([folderPath_PMD_template,'cmm_tform_points.mat'],'cmm_tform_points');

%-重复性测试或模板按输入名的-
if RSD_det
    fileName_PMD_mode = config.compare.pmd_mode_name;%标定文件名
    folderPath_PMD_det_mode= fullfile(folderPath_PMD, 'measure_data', fileName_PMD_mode,'\'); 
 
    % loadPMD数据（模板数据存储路径）:
    %三个mark点（3d，pmd坐标系下）
    load([folderPath_PMD_det_mode,'markpoints_pmd_match_det.mat'], "markpoints_pmd_match_det");
    markpoints_pmd_match=markpoints_pmd_match_det;
    %四个角点和中心点（3d，pmd坐标系下）
    load([folderPath_PMD_det_mode,'corner_points1_match_det.mat'], "corner_points1_match_det");
    corner_points1_match=corner_points1_match_det;
    %玻璃面型点云
    load([folderPath_PMD_det_mode,'W_det.mat'], "Measured_Centroid_W_det");
    Measured_Centroid_W_mode=Measured_Centroid_W_det;
    %玻璃面型zernike系数
    load([folderPath_PMD_det_mode,'coefficients_Z_det.mat'], "coefficients_Z_det");
    coefficients_Z_mode=coefficients_Z_det;
    %玻璃面型z向补偿值
    load([folderPath_PMD_det_mode,'Delta_Z_det.mat'], "Delta_Z_det");
    Delta_Z_mode=Delta_Z_det;
end


fileName_PMD_det = config.compare.pmd_det_name;%标定文件名
folderPath_PMD_det= fullfile(folderPath_PMD, 'measure_data', fileName_PMD_det,'\'); 
%三个mark点（3d，pmd坐标系下）
load([folderPath_PMD_det,'markpoints_pmd_match_det.mat'], "markpoints_pmd_match_det");
%四个角点和中心点（3d，pmd坐标系下）
load([folderPath_PMD_det,'corner_points1_match_det.mat'], "corner_points1_match_det");
%玻璃面型点云
load([folderPath_PMD_det,'W_det.mat'], "Measured_Centroid_W_det");
%玻璃面型zernike系数
load([folderPath_PMD_det,'coefficients_Z_det.mat'], "coefficients_Z_det");
%玻璃面型z向补偿值
load([folderPath_PMD_det,'Delta_Z_det.mat'], "Delta_Z_det");


%% 参数设置

% %% 数据加载/存放文件夹设置
% 
% %模板三坐标数据
% folderPath_CMM_mode = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2026\0127\cmm';
% folderPath_CMM_mode= strcat(folderPath_CMM_mode, '\');
% %模板pmd数据
% folderPath_PMD_mode = 'E:\01work\01project\250905_glass_surface\05data\01XingMing\glass04\template_data';
% folderPath_PMD_mode= strcat(folderPath_PMD_mode, '\');
% %检测三坐标数据
% folderPath_CMM_det = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2026\0127\cmm';
% folderPath_CMM_det= strcat(folderPath_CMM_det, '\');
% %检测pmd数据
% folderPath_PMD_det = 'E:\01work\01project\250905_glass_surface\05data\01XingMing\glass04\measure_data\glass04_20260127_164135_s1_2';
% folderPath_PMD_det= strcat(folderPath_PMD_det, '\');
% %检测pmd数据(对比数据1)
% folderPath_PMD_det_mode = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\02template_data\2025\1226\s1_1';
% folderPath_PMD_det_mode= strcat(folderPath_PMD_det_mode, '\');
% 
% %% load检测数据
% % load三坐标数据:
% %玻璃三坐标数据
% load([folderPath_CMM_det,'data_cmm_s1.mat'],'data_cmm','markPoints_cmm','centralPoints_cmm');
% if exist('centralPoints_cmm', 'var') && ~isempty(centralPoints_cmm)
%     if size(centralPoints_cmm, 2) == size(data_cmm, 2)
%         data_cmm = [data_cmm; centralPoints_cmm];  % 直接拼接覆盖原数组
%         fprintf('centralPoints_cmm（%d行）已拼接到data_cmm，总行数：%d\n', size(centralPoints_cmm,1), size(data_cmm,1));
%     end
% end
% %---------------------26.1.27临时加一下------------------
%  data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
% %--------------------------------------------------------------------------------------------------------------
% data_cmm_det=data_cmm;
% % %三个mark点的三坐标数据
% % load([folderPath_CMM_det,'markPoints_cmm_s9.mat'],'markPoints_cmm');
% markPoints_cmm_det=markPoints_cmm;
% 
% % loadPMD数据（检测数据存储路径）:
% %三个mark点（2d）
% % load([folderPath_PMD_det,'markpoints_pmd.mat'],'markPoints_pmd');
% %三个mark点（3d，pmd坐标系下）
% load([folderPath_PMD_det,'markpoints_pmd_match_det.mat'], "markpoints_pmd_match_det");
% %四个角点和中心点（3d，pmd坐标系下）
% load([folderPath_PMD_det,'corner_points1_match_det.mat'], "corner_points1_match_det");
% %玻璃面型点云
% load([folderPath_PMD_det,'W_det.mat'], "Measured_Centroid_W_det");
% %玻璃面型zernike系数
% load([folderPath_PMD_det,'coefficients_Z_det.mat'], "coefficients_Z_det");
% %玻璃面型z向补偿值
% load([folderPath_PMD_det,'Delta_Z_det.mat'], "Delta_Z_det");
% 
% 
% %% load模板数据：
% 
% % load三坐标数据:
% %玻璃三坐标数据
% load([folderPath_CMM_mode,'data_cmm_s2.mat'],'data_cmm','markPoints_cmm','centralPoints_cmm');
% if exist('centralPoints_cmm', 'var') && ~isempty(centralPoints_cmm)
%     if size(centralPoints_cmm, 2) == size(data_cmm, 2)
%         data_cmm = [data_cmm; centralPoints_cmm];  % 直接拼接覆盖原数组
%         fprintf('centralPoints_cmm（%d行）已拼接到data_cmm，总行数：%d\n', size(centralPoints_cmm,1), size(data_cmm,1));
%     end
% end
% %---------------------26.1.27临时加一下------------------
%  data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
% %--------------------------------------------------------------------------------------------------------------
% data_cmm_mode=data_cmm;
% % %三个mark点的三坐标数据
% % load([folderPath_CMM_mode,'markPoints_cmm_s10.mat'],'markPoints_cmm');
% markPoints_cmm_mode=markPoints_cmm;
% 
% 
% % loadPMD数据（模板数据存储路径）:
% %三个mark点（2d）
% load([folderPath_PMD_mode,'markpoints_pmd.mat'],'markPoints_pmd');
% %三个mark点（3d，pmd坐标系下）
% load([folderPath_PMD_mode,'markpoints_pmd_match.mat'], "markpoints_pmd_match");
% %四个角点和中心点（3d）
% load([folderPath_PMD_mode,'corner_points1_match.mat'], "corner_points1_match");
% %玻璃面型点云
% load([folderPath_PMD_mode,'W_mode.mat'], "Measured_Centroid_W_mode");
% %玻璃面型zernike系数
% load([folderPath_PMD_mode,'coefficients_Z_mode.mat'], "coefficients_Z_mode");
% %玻璃面型z向补偿值
% load([folderPath_PMD_mode,'Delta_Z_mode.mat'], "Delta_Z_mode");
% %三坐标变换到pmd坐标系的RT矩阵
% load([folderPath_PMD_mode,'tform_RT.mat'],'R','T');
% %三坐标变换到pmd坐标系的ICP变换矩阵
% load([folderPath_PMD_mode,'tform_icp.mat'],'tform_icp');
% %变换后的三坐标数据
% load([folderPath_PMD_mode,'cmm_tform_points.mat'],'cmm_tform_points');
% 
% RSD_det=0;%重复性测试
% if RSD_det
% %玻璃三坐标数据
% load([folderPath_CMM_mode,'data_cmm_s1.mat'],'data_cmm');
% data_cmm_mode=data_cmm;
% %三个mark点的三坐标数据
% load([folderPath_CMM_mode,'markPoints_cmm_s1.mat'],'markPoints_cmm');
% markPoints_cmm_mode=markPoints_cmm;
% % loadPMD数据（模板数据存储路径）:
% %三个mark点（3d，pmd坐标系下）
% load([folderPath_PMD_det_mode,'markpoints_pmd_match_det.mat'], "markpoints_pmd_match_det");
% markpoints_pmd_match=markpoints_pmd_match_det;
% %四个角点和中心点（3d，pmd坐标系下）
% load([folderPath_PMD_det_mode,'corner_points1_match_det.mat'], "corner_points1_match_det");
% corner_points1_match=corner_points1_match_det;
% %玻璃面型点云
% load([folderPath_PMD_det_mode,'W_det.mat'], "Measured_Centroid_W_det");
% Measured_Centroid_W_mode=Measured_Centroid_W_det;
% %玻璃面型zernike系数
% load([folderPath_PMD_det_mode,'coefficients_Z_det.mat'], "coefficients_Z_det");
% coefficients_Z_mode=coefficients_Z_det;
% %玻璃面型z向补偿值
% load([folderPath_PMD_det_mode,'Delta_Z_det.mat'], "Delta_Z_det");
% Delta_Z_mode=Delta_Z_det;
% end
% 




% 过程图显示参数
showpic_m=show_pics;


%% 数据处理参数
radio_erase=0.1;

%% BEGIN!

%% 点云滤波
[Measured_Centroid_W_mode_filter] = pointcloud_filter(Measured_Centroid_W_mode,showpic_m);
[Measured_Centroid_W_det_filter] = pointcloud_filter(Measured_Centroid_W_det,showpic_m);

Measured_Centroid_W_mode=Measured_Centroid_W_mode_filter;
Measured_Centroid_W_det=Measured_Centroid_W_det_filter;
coefficients_Z_mode = ZernikeFit(Measured_Centroid_W_mode(:,1),Measured_Centroid_W_mode(:,2),Measured_Centroid_W_mode(:,3)-Delta_Z_mode,1:36, 'NollOrder');
coefficients_Z_det = ZernikeFit(Measured_Centroid_W_det(:,1),Measured_Centroid_W_det(:,2),Measured_Centroid_W_det(:,3)-Delta_Z_det,1:36, 'NollOrder');


%% 三坐标数据转换（转到pmd坐标系下）
% [data_cmm_mode,cmm_tform_points_mode_nan] = mfl_remove_corner(data_cmm_mode,0.2,true,1e-6);
% [data_cmm_det,cmm_tform_points_det_nan] = mfl_remove_corner(data_cmm_det,0.2,true,1e-6);

[cmm_tform_points_det,pmd_tform_points_det] = get_match_cmm(data_cmm_det,markPoints_cmm_det,Measured_Centroid_W_det, ...
    coefficients_Z_det,Delta_Z_det,markpoints_pmd_match_det, R,T,tform_icp,showpic_m);
[cmm_tform_points_mode,pmd_tform_points_mode] = get_match_cmm(data_cmm_mode,markPoints_cmm_mode,Measured_Centroid_W_mode, ...
    coefficients_Z_mode,Delta_Z_mode,markpoints_pmd_match, R,T,tform_icp,showpic_m);
% load([folderPath_PMD_det,'cmm_tform_points_det.mat'], "cmm_tform_points_det");
% d_dddddddd=cmm_tform_points_det-cmm_tform_points_det1;


%% 计算两玻璃的残差
fprintf('====================== pmd-2玻璃 ======================\n');

% [residuals_pmd_hull, stats] = calculate_surface_residuals(Measured_Centroid_W_mode, Measured_Centroid_W_det, coefficients_Z_det, Delta_Z_det, false);
[residuals_pmd_hull, stats] = calculate_surface_residuals_average(Measured_Centroid_W_mode, Measured_Centroid_W_det, ...
    coefficients_Z_det, Delta_Z_det, false, 'single',[0.5, 1]);
if showpic_m
figure;
scatter3(Measured_Centroid_W_mode(:,1), Measured_Centroid_W_mode(:,2), Measured_Centroid_W_mode(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');
legend('模板玻璃','检测玻璃');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('pmd玻璃测量数据');
figure;
scatter3(Measured_Centroid_W_mode(:,1), Measured_Centroid_W_mode(:,2), residuals_pmd_hull.z_residual_smooth(:),...
        'r', 'filled', 'DisplayName', '玻璃2残差');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('pmd玻璃测量数据残差');
end

fprintf('====================== pmd-2玻璃-pmd坐标系下三坐标xy点 ======================\n');

% [pmd_tform_points_det,pmd_tform_points_det_nan] = mfl_remove_corner(pmd_tform_points_det,0.2,true,1e-6);

mark_z5= ZernikeSurface(pmd_tform_points_det(:,1),pmd_tform_points_det(:,2),coefficients_Z_mode(1:36))+Delta_Z_mode;%+Delta_Z，
pmd_tform_points_mode=[pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), mark_z5];

pmd_tform_points_mode = get_match_glass(pmd_tform_points_det,pmd_tform_points_mode, 0);

% mark_z5= ZernikeSurface(pmd_tform_points_mode(:,1),pmd_tform_points_mode(:,2),coefficients_Z_det(1:36))+Delta_Z_det;%+Delta_Z，
% pmd_tform_points_det=[pmd_tform_points_mode(:,1), pmd_tform_points_mode(:,2), mark_z5];
% 
% pmd_tform_points_mode = get_match_glass(pmd_tform_points_det,pmd_tform_points_mode, 0);

save([folderPath_PMD_det,'pmd_tform_points_det.mat'], "pmd_tform_points_det");
save([folderPath_PMD_det,'pmd_tform_points_mode.mat'], "pmd_tform_points_mode");

sample_Z_fit = ZernikeSurface(pmd_tform_points_mode(:,1),pmd_tform_points_mode(:,2), coefficients_Z_det(1:36)) + Delta_Z_det;
% [residuals_pmd_specify, stats2] = calculate_surface_residuals(pmd_tform_points_mode, pmd_tform_points_det, coefficients_Z_det, Delta_Z_det, false);
[residuals_pmd_specify, stats2] = calculate_surface_residuals_average(pmd_tform_points_mode, pmd_tform_points_det, ...
    coefficients_Z_det, Delta_Z_det, false, 'single', [1, 3]);%'single'/'square'/'circle'

figure;
scatter3(pmd_tform_points_mode(:,1), pmd_tform_points_mode(:,2), pmd_tform_points_mode(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');
legend('模板玻璃','检测玻璃');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('pmd玻璃指定测量数据');
figure;
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), residuals_pmd_specify.z_residual_smooth(:),...
        'r', 'filled', 'DisplayName', '玻璃2残差');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('pmd玻璃指定测量数据残差');

pmd_specify_z_residuals=residuals_pmd_specify.z_residual_smooth;
save([folderPath_PMD_det,'pmd_specify_z_residuals.mat'],'pmd_specify_z_residuals');

% pmd指定数据z向残差绝对值的最大值
dcz_22_sorted = sort(residuals_pmd_specify.z_residual_smooth);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  pmd两块玻璃z向残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);

% pmd指定数据欧式距离残差绝对值的最大值
dcz_22_sorted = sort(residuals_pmd_specify.euclidean_residual_smooth);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  pmd两块玻璃欧式距离去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);


fprintf('====================== cmm-2玻璃-pmd坐标系下======================\n');


data_cmm_tform_mode=cmm_tform_points_mode;     
data_cmm_tform_det=cmm_tform_points_det;
% data_cmm_tform_det = get_match_glass(data_cmm_tform_mode,data_cmm_tform_det, 0);

save([folderPath_PMD_det,'data_cmm_tform_mode.mat'], "data_cmm_tform_mode");
save([folderPath_PMD_det,'data_cmm_tform_det.mat'], "data_cmm_tform_det");

[residuals_cmm_tform, stats4] = calculate_surface_residuals(data_cmm_tform_mode,data_cmm_tform_det, coefficients_Z_det, Delta_Z_det, false);

figure;
scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), data_cmm_tform_mode(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
scatter3(data_cmm_tform_det(:,1), data_cmm_tform_det(:,2), data_cmm_tform_det(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');
legend('模板玻璃','检测玻璃');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('cmm玻璃指定测量数据-pmd坐标系下');

figure;
scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), residuals_cmm_tform.z_residual(:),...
        'r', 'filled', 'DisplayName', '玻璃pmd残差');
hold on;
scatter3(data_cmm_tform_det(:,1), data_cmm_tform_det(:,2), residuals_pmd_specify.z_residual_smooth(:),...
        'g', 'filled', 'DisplayName', '玻璃cmm残差');
legend('pmd残差','cmm残差');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('pmd与cmm玻璃指定测量数据残差');

cmm_tform_z_residuals=residuals_cmm_tform.z_residual;
save([folderPath_PMD_det,'cmm_tform_z_residuals.mat'],'cmm_tform_z_residuals');

%变换到pmd坐标系下的cmm数据z向残差绝对值的最大值
dcz_22_sorted = sort(residuals_cmm_tform.z_residual);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  cmm两块玻璃z向残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);

%变换到pmd坐标系下的cmm数据欧式距离残差绝对值的最大值
dcz_22_sorted = sort(residuals_cmm_tform.euclidean_residual);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  cmm两块玻璃欧式距离残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);


fprintf('====================== cmm-2玻璃-cmm坐标系下======================\n');
% data_cmm_det = get_match_glass(data_cmm_mode,data_cmm_det, 0);

[residuals_cmm, stats3] = calculate_surface_residuals(data_cmm_mode,data_cmm_det, coefficients_Z_det, Delta_Z_det, false);

cmm_z_residuals=residuals_cmm.z_residual;
save([folderPath_PMD_det,'cmm_z_residuals.mat'],'cmm_z_residuals');

figure;
scatter3(data_cmm_det(:,1), data_cmm_det(:,2), data_cmm_det(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
scatter3(data_cmm_mode(:,1), data_cmm_mode(:,2), data_cmm_mode(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');
legend('模板玻璃','检测玻璃');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('cmm玻璃指定测量数据');
figure;
scatter3(data_cmm_det(:,1), data_cmm_det(:,2), residuals_cmm.z_residual(:),...
        'r', 'filled', 'DisplayName', '玻璃2残差');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('cmm玻璃指定测量数据残差');

%cmm数据z向残差绝对值的最大值
dcz_22_sorted = sort(residuals_cmm.z_residual);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  cmm两块玻璃z向残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);

%cmm数据欧式距离残差绝对值的最大值
dcz_22_sorted = sort(residuals_cmm.euclidean_residual);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  cmm两块玻璃欧式距离残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
fprintf('============================================\n');

%% 数据比对：pmd残差与cmm残差
fprintf('=======================数据比对：pmd残差与cmm残差=====================\n');
%pmd指定数据z向残差与变换到pmd坐标系下的cmm数据z向残差
dcz_22=residuals_cmm_tform.z_residual-residuals_pmd_specify.z_residual_smooth;
if showpic_m
figure;
scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_22(:),...
        'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
end

dcz_22_sorted = sort(dcz_22);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end

dcz_22Max = max(dcz_22_filtered); % 最大值
dcz_22Min = min(dcz_22_filtered); % 最小值
dcz_22PV = dcz_22Max - dcz_22Min; % 峰谷值（PV：Peak to Valley）
dcz_22maxo = max(abs(dcz_22));
fprintf('  pmd与变换后的三坐标的z向残差的绝对值的最大值：%.6f\n', dcz_22maxo);
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  pmd与变换后的三坐标的z向残差去掉前后0.1的绝对值的最大值：%.6f\n', dcz_22Maxabs);


%pmd指定数据欧式距离残差与变换到pmd坐标系下的cmm数据欧氏距离残差
dcz_33=residuals_cmm_tform.euclidean_residual-residuals_pmd_specify.euclidean_residual_smooth;
if showpic_m
figure;
scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_33(:),...
        'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
end

dcz_33_sorted = sort(dcz_33);
num_erase=round((length(dcz_33_sorted))*radio_erase);
if length(dcz_33_sorted) > num_erase*2
    dcz_33_filtered = dcz_33_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_33_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_33Max = max(dcz_33_filtered); % 最大值
dcz_33Min = min(dcz_33_filtered); % 最小值
dcz_33PV = dcz_33Max - dcz_33Min; % 峰谷值（PV：Peak to Valley）
dcz_33maxo = max(abs(dcz_33));
fprintf('  pmd与变换后的三坐标的欧式距离残差的绝对值的最大值：%.6f\n', dcz_33maxo);
dcz_33Maxabs = max(abs(dcz_33_filtered)); % 绝对值的最大值
fprintf('  pmd与变换后的三坐标的欧式距离残差去掉前后0.1的绝对值的最大值：%.6f\n', dcz_33Maxabs);


%pmd指定数据z向残差与变换到cmm数据z向残差
dcz_22=residuals_cmm.z_residual-residuals_pmd_specify.z_residual_smooth;
% if showpic_m
figure;
scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_22(:),...
        'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('pmd与cmm玻璃指定测量数据残差的残差');
% end
dcz_22_sorted = sort(dcz_33);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Max = max(dcz_22_filtered); % 最大值
dcz_22Min = min(dcz_22_filtered); % 最小值
dcz_22PV = dcz_22Max - dcz_22Min; % 峰谷值（PV：Peak to Valley）
dcz_22maxo = max(abs(dcz_22));
fprintf('  pmd与三坐标的z向残差的绝对值的最大值：%.6f\n', dcz_22maxo);
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  pmd与三坐标的z向残差去掉前后0.1数据的绝对值的最大值：%.6f\n', dcz_22Maxabs);


%pmd指定数据欧式距离残差与变换到cmm数据欧氏距离残差
dcz_33=residuals_cmm.euclidean_residual-residuals_pmd_specify.euclidean_residual_smooth;
if showpic_m
figure;
scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_33(:),...
        'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
end
dcz_33_sorted = sort(dcz_33);
num_erase=round((length(dcz_33_sorted))*radio_erase);
if length(dcz_33_sorted) > num_erase*2
    dcz_33_filtered = dcz_33_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_33_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_33Max = max(dcz_33_filtered); % 最大值
dcz_33Min = min(dcz_33_filtered); % 最小值
dcz_33PV = dcz_33Max - dcz_33Min; % 峰谷值（PV：Peak to Valley）
dcz_33maxo = max(abs(dcz_33));
fprintf('  pmd与三坐标的欧式距离残差的绝对值的最大值：%.6f\n', dcz_33maxo);
dcz_33Maxabs = max(abs(dcz_33_filtered)); % 绝对值的最大值
fprintf('  pmd与三坐标的欧式距离残差去掉前后0.1数据的绝对值的最大值：%.6f\n', dcz_33Maxabs);





%% pmd指定数据欧式残差与变换到pmd坐标系下的cmm数据欧式残差的数据相关性测试
d1_clean=residuals_pmd_specify.euclidean_residual_smooth;
d2_clean=residuals_cmm_tform.euclidean_residual;
% 1. 皮尔逊相关系数（含显著性检验）
[R_pearson, p_pearson] = corrcoef(d1_clean, d2_clean);
r_pearson = R_pearson(1,2); % 提取d1和d2的相关系数

% 2. 斯皮尔曼等级相关系数
[R_spearman, p_spearman] = corr(d1_clean, d2_clean, 'Type', 'Spearman');
% 判断R_spearman的维度
if size(R_spearman, 1) == 1 && size(R_spearman, 2) == 1
    % 1×1矩阵，直接取元素
    r_spearman = R_spearman(1);
elseif size(R_spearman, 2) >= 2
    % 正常2×2矩阵，取(1,2)元素
    r_spearman = R_spearman(1,2);
else
    % 其他异常情况，设为0
    r_spearman = 0;
    warning('斯皮尔曼相关系数计算结果维度异常');
end

% 3. 距离相关系数（需安装Statistics and Machine Learning Toolbox）
% 或使用自定义函数计算距离相关系数
% dcor = distance_corr(d1_clean, d2_clean);

% 4. 非线性回归（多项式拟合，如二次函数）
p = polyfit(d1_clean, d2_clean, 2); % 二次多项式拟合
d2_fit = polyval(p, d1_clean);
r2 = 1 - sum((d2_clean - d2_fit).^2) / sum((d2_clean - mean(d2_clean)).^2); % 拟合优度

% 输出结果
fprintf('皮尔逊相关系数：%.4f，p值：%.4f\n', r_pearson, p_pearson);
fprintf('斯皮尔曼相关系数：%.4f，p值：%.4f\n', r_spearman, p_spearman);
% fprintf('距离相关系数：%.4f\n', dcor);
fprintf('二次拟合R^2：%.4f\n', r2);


if showpic_m
figure('Position', [100, 100, 1200, 600]);

% 子图1：散点图+线性拟合
subplot(1,2,1);
scatter(d1_clean, d2_clean, 30, 'b', 'filled');
hold on;
% 线性拟合
p_linear = polyfit(d1_clean, d2_clean, 1);
d2_linear = polyval(p_linear, d1_clean);
plot(d1_clean, d2_linear, 'r-', 'LineWidth', 2);
xlabel('PMD残差d1 (mm)');
ylabel('三坐标残差d2 (mm)');
title(sprintf('散点图与线性拟合（r=%.4f）', r_pearson));
grid on;

% 子图2：散点图+二次拟合
subplot(1,2,2);
scatter(d1_clean, d2_clean, 30, 'b', 'filled');
hold on;
plot(d1_clean, d2_fit, 'g-', 'LineWidth', 2);
xlabel('PMD残差d1 (mm)');
ylabel('三坐标残差d2 (mm)');
title(sprintf('散点图与二次拟合（R^2=%.4f）', r2));
grid on;
end
%==========================================================