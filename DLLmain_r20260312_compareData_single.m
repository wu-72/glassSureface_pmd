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
clear; clf;close all;clc; %环境清理组合命令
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
%是否获取RT矩阵开关
is_tform_RT=config.singleCompare.tform_RT;
% load模板名：
template_name = config.singleCompare.template_name;
%是否显示过程图
show_pics = config.singleCompare.show_pics;

% load三坐标数据:
folderPath_CMM = config.singleCompare.cmm_path;%三坐标数据文件路径
fileName_CMM_mode = config.singleCompare.cmm_mode_name;%标定文件名
folderPath_CMM_mode= strcat(folderPath_CMM, '\');
fullPath_CMM_mode=strcat(folderPath_CMM_mode, fileName_CMM_mode);
load(fullPath_CMM_mode,'data_cmm','markPoints_cmm','centralPoints_cmm');
% %---------------------26.1.27临时加一下------------------
%  data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
% %--------------------------------------------------------------------------------------------------------------
data_cmm_mode=data_cmm;
markPoints_cmm_mode=markPoints_cmm;


fileName_CMM_det = config.singleCompare.cmm_det_name;%标定文件名
folderPath_CMM_det= strcat(folderPath_CMM, '\');
fullPath_CMM_det=strcat(folderPath_CMM_det, fileName_CMM_det);
load(fullPath_CMM_det,'data_cmm','markPoints_cmm','centralPoints_cmm');
% %---------------------26.1.27临时加一下------------------
%  data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
% %--------------------------------------------------------------------------------------------------------------
data_cmm_det=data_cmm;
markPoints_cmm_det=markPoints_cmm;


% load PMD数据:

% PMD数据路径:
folderPath_PMD = config.singleCompare.pmd_path;%pmd数据文件路径
folderPath_PMD= strcat(folderPath_PMD, '\');
folderPath_PMD = fullfile(folderPath_PMD, template_name); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD, 'dir')
    mkdir(folderPath_PMD);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD);
end
% load以及save模板数据
folderPath_PMD_template = fullfile(folderPath_PMD, 'single_template_data'); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD_template, 'dir')
    mkdir(folderPath_PMD_template);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD_template);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD_template);
end
folderPath_PMD_template= strcat(folderPath_PMD_template, '\');

%load转换后的mark点
load([folderPath_PMD_template,'markpoints_pmd_match.mat'], "markpoints_pmd_match");
markpoints_pmd_match_det=markpoints_pmd_match;

% load检测数据
fileName_PMD_mode = config.singleCompare.pmd_mode_name;%标定文件名
fullPath_PMD_mode= fullfile(folderPath_PMD, 'single_measure_data', fileName_PMD_mode,'\'); 

fileName_PMDname_mode = config.singleCompare.pmd_mode_matname;%标定文件名
load([fullPath_PMD_mode,fileName_PMDname_mode],'Measured_Centroid_W');
% load([fullPath_PMD_mode,'Measured_Centroid_W_Single.mat'],'Measured_Centroid_W');

Measured_Centroid_W_mode=Measured_Centroid_W;
Delta_Z_mode=0;
coefficients_Z_mode = ZernikeFit(Measured_Centroid_W_mode(:,1),Measured_Centroid_W_mode(:,2),Measured_Centroid_W_mode(:,3)-Delta_Z_mode,1:36, 'NollOrder');

fileName_PMD_det = config.singleCompare.pmd_det_name;%标定文件名
fullPath_PMD_det= fullfile(folderPath_PMD, 'single_measure_data', fileName_PMD_det,'\'); 

fileName_PMDname_det = config.singleCompare.pmd_det_matname;%标定文件名
load([fullPath_PMD_det,fileName_PMDname_det],'Measured_Centroid_W');
% load([fullPath_PMD_det,'Measured_Centroid_W_Single.mat'],'Measured_Centroid_W');

Measured_Centroid_W_det=Measured_Centroid_W;
Delta_Z_det=0;
coefficients_Z_det = ZernikeFit(Measured_Centroid_W_det(:,1),Measured_Centroid_W_det(:,2),Measured_Centroid_W_det(:,3)-Delta_Z_det,1:36, 'NollOrder');
save([fullPath_PMD_det,'coefficients_Z_det.mat'], "coefficients_Z_det");


%% 参数设置

%% 数据加载/存放文件夹设置

% %模板三坐标数据
% folderPath_CMM_mode = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2026\0127\cmm';
% folderPath_CMM_mode= strcat(folderPath_CMM_mode, '\');
% %模板pmd数据
% folderPath_PMD_mode = 'E:\01work\01project\250905_glass_surface\05data\01XingMing\glass04\单目';
% folderPath_PMD_mode= strcat(folderPath_PMD_mode, '\');
% %检测三坐标数据
% folderPath_CMM_det = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2026\0127\cmm';
% folderPath_CMM_det= strcat(folderPath_CMM_det, '\');
% %检测pmd数据
% folderPath_PMD_det = 'E:\01work\01project\250905_glass_surface\05data\01XingMing\glass04\单目';
% folderPath_PMD_det= strcat(folderPath_PMD_det, '\');
% %检测pmd数据(对比数据1)
% folderPath_PMD_det_mode = 'E:\01work\01project\250905_glass_surface\05data\01XingMing\glass04\单目';
% folderPath_PMD_det_mode= strcat(folderPath_PMD_det_mode, '\');

%% load模板数据：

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
% 
% data_cmm_mode=data_cmm;
% %三个mark点的三坐标数据
% % load([folderPath_CMM_mode,'markPoints_cmm_s1.mat'],'markPoints_cmm');
% markPoints_cmm_mode=markPoints_cmm;
% % markPoints_cmm_mode=data_cmm_mode([1,3,4],:);
% 

% loadPMD数据（模板数据存储路径）:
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
%玻璃面型点云
% load([folderPath_PMD_det,'2-3dianyun.mat'], "Measured_Centroid_W");
% Measured_Centroid_W_mode=Measured_Centroid_W;
% Delta_Z_mode=0;
% coefficients_Z_mode = ZernikeFit(Measured_Centroid_W_mode(:,1),Measured_Centroid_W_mode(:,2),Measured_Centroid_W_mode(:,3)-Delta_Z_mode,1:36, 'NollOrder');
% 
% %三个mark点（3d，pmd坐标系下）
% load([folderPath_PMD_mode,'markpoints_pmd_match.mat'], "markpoints_pmd_match");

% RSD_det=0;%重复性测试
% if RSD_det
% %玻璃三坐标数据
% load([folderPath_CMM_mode,'data_cmm_s9.mat'],'data_cmm','markPoints_cmm','centralPoints_cmm');
% if exist('centralPoints_cmm', 'var') && ~isempty(centralPoints_cmm)
%     if size(centralPoints_cmm, 2) == size(data_cmm, 2)
%         data_cmm = [data_cmm; centralPoints_cmm];  % 直接拼接覆盖原数组
%         fprintf('centralPoints_cmm（%d行）已拼接到data_cmm，总行数：%d\n', size(centralPoints_cmm,1), size(data_cmm,1));
%     end
% end
% data_cmm_mode=data_cmm;
% %三个mark点的三坐标数据
% % load([folderPath_CMM_mode,'markPoints_cmm_m4.mat'],'markPoints_cmm');
% markPoints_cmm_mode=markPoints_cmm;
% markPoints_cmm_mode=data_cmm_mode([1,3,4],:);
% % loadPMD数据（模板数据存储路径）:
% % %三个mark点（3d，pmd坐标系下）
% % load([folderPath_PMD_det_mode,'markpoints_pmd_match_det.mat'], "markpoints_pmd_match_det");
% % markpoints_pmd_match=markpoints_pmd_match_det;
% % %四个角点和中心点（3d，pmd坐标系下）
% % load([folderPath_PMD_det_mode,'corner_points1_match_det.mat'], "corner_points1_match_det");
% % corner_points1_match=corner_points1_match_det;
% % %玻璃面型点云
% % load([folderPath_PMD_det_mode,'W_det.mat'], "Measured_Centroid_W_det");
% % Measured_Centroid_W_mode=Measured_Centroid_W_det;
% % %玻璃面型zernike系数
% % load([folderPath_PMD_det_mode,'coefficients_Z_det.mat'], "coefficients_Z_det");
% % coefficients_Z_mode=coefficients_Z_det;
% % %玻璃面型z向补偿值
% % load([folderPath_PMD_det_mode,'Delta_Z_det.mat'], "Delta_Z_det");
% % Delta_Z_mode=Delta_Z_det;
% %玻璃面型点云
% load([folderPath_PMD_det,'9danmu_dianyun.mat'], "Measured_Centroid_W");
% Measured_Centroid_W_mode=Measured_Centroid_W;
% end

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
% 
% 
% data_cmm_det=data_cmm;
% markPoints_cmm_det=markPoints_cmm;
% 
% %玻璃面型点云
% load([folderPath_PMD_det,'white_big7_2dianyun.mat'], "Measured_Centroid_W");
% Measured_Centroid_W_det=Measured_Centroid_W;
% Delta_Z_det=0;
% coefficients_Z_det = ZernikeFit(Measured_Centroid_W_det(:,1),Measured_Centroid_W_det(:,2),Measured_Centroid_W_det(:,3)-Delta_Z_det,1:36, 'NollOrder');
% 
% %三个mark点（3d，pmd坐标系下）
% % load([folderPath_PMD_det,'markpoints_pmd_match_det.mat'], "markpoints_pmd_match_det");
% markpoints_pmd_match_det=markpoints_pmd_match;
% 
% % 储存实验结果：
% save_folderPath =''; % 默认存在当前文件路径

%% 数据处理参数
radio_erase=0.1;
%卡控参数
adjacent_fluctuation=config.measure.adjacent_fluctuation;
central_residual_min=config.measure.central_residual_min;
central_residual_max=config.measure.central_residual_max;
edge_residual_min=config.measure.edge_residual_min;
edge_residual_max=config.measure.edge_residual_max;

%% BEGIN!

%% 点云滤波
% [Measured_Centroid_W_mode_filter] = pointcloud_filter(Measured_Centroid_W_mode);
% [Measured_Centroid_W_det_filter] = pointcloud_filter(Measured_Centroid_W_det);
% 
% Measured_Centroid_W_mode=Measured_Centroid_W_mode_filter;
% Measured_Centroid_W_det=Measured_Centroid_W_det_filter;
% coefficients_Z_mode = ZernikeFit(Measured_Centroid_W_mode(:,1),Measured_Centroid_W_mode(:,2),Measured_Centroid_W_mode(:,3)-Delta_Z_mode,1:36, 'NollOrder');
% coefficients_Z_det = ZernikeFit(Measured_Centroid_W_det(:,1),Measured_Centroid_W_det(:,2),Measured_Centroid_W_det(:,3)-Delta_Z_det,1:36, 'NollOrder');
% 




%% 三坐标数据转换（转到pmd坐标系下）
% [data_cmm_mode,cmm_tform_points_mode_nan] = mfl_remove_corner(data_cmm_mode,0.2,true,1e-6);
% [data_cmm_det,cmm_tform_points_det_nan] = mfl_remove_corner(data_cmm_det,0.2,true,1e-6);

% %-------------获取转换矩阵（每换一款玻璃就要重新跑一遍得到 新变换矩阵）---------------------------——————————————————————————————————————
if is_tform_RT

    w1=Measured_Centroid_W_mode;%pmd测量值
    w2=data_cmm_mode;
    % board不需要三坐标的配准，直接用将z值改为0的数据就好
    % coefficients = ZernikeFit(w1(:,1),w1(:,2),w1(:,3),1:36, 'NollOrder');
    maskpoint_pmd2=markpoints_pmd_match(1:2,:);%PMD中的标志点
    maskpoint_cmm2=markPoints_cmm_mode(1:2,:);%三坐标中的标志点
    
    [w2_R, R,T] = get_cloud_RT2(w1,w2,maskpoint_pmd2,maskpoint_cmm2,1);%得到配准后的点云，和配准后的标志点，粗配准
    save([folderPath_PMD_template,'tform_RT.mat'],'R','T');%把变换矩阵存下来
    if show_pics
        figure;
             scatter3(w1(:,1), w1(:,2), w1(:,3), 20, 'r', 'filled');
             hold on;
             scatter3(markpoints_pmd_match(:,1), markpoints_pmd_match(:,2),markpoints_pmd_match(:,3), 100, 'g', 'filled'); hold on;
             hold on;
        
             scatter3(w2_R(:,1), w2_R(:,2),w2_R(:,3), 20, "b", 'filled');
             
        hold on;
    end 

    %（接原代码最后部分）添加ICP精配准
    %将点云转换为pointCloud格式（ICP需要此格式）
    ptCloud_source = pointCloud(w1);          % 原始点云
    ptCloud_target = pointCloud(w2_R); % 优化旋转后的点云w2_R
    %设置ICP参数（关键调整！）
    [tform_icp, ~, rmse] = pcregistericp(ptCloud_target, ptCloud_source, ...
        'MaxIterations', 100, ...
        'Tolerance', [1e-6, 1e-6], ...
        'Metric', 'pointToPoint', ...  % 若无法向量数据，用pointToPoint
        'Verbose', false);
    
    % 应用ICP变换
    w2_icp = pctransform(ptCloud_target, tform_icp);%精配准
    w2dianyun=w2_icp.Location;
    cmm_tform_points_mode=w2dianyun;
    save([folderPath_PMD_template,'tform_icp.mat'],'tform_icp');%把变换矩阵存下来
    if show_pics
    figure;
        pcshowpair(ptCloud_source, w2_icp, 'VerticalAxis', 'Y');
        title('ICP优化后的配准结果', 'FontSize', 14);
        xlabel('X'); ylabel('Y'); zlabel('Z');
        legend('原始点云', 'ICP配准点云');
        grid on; axis equal; view(3);
    end
end
% %----------------------------------------------------


load([folderPath_PMD_template,'tform_RT.mat'],'R','T');%把变换矩阵存下来
load([folderPath_PMD_template,'tform_icp.mat'],'tform_icp');%把变换矩阵存下来

[cmm_tform_points_det,pmd_tform_points_det] = get_match_cmm(data_cmm_det,markPoints_cmm_det,Measured_Centroid_W_det, ...
    coefficients_Z_det,Delta_Z_det,markpoints_pmd_match_det, R,T,tform_icp,show_pics);
[cmm_tform_points_mode,pmd_tform_points_mode] = get_match_cmm(data_cmm_mode,markPoints_cmm_mode,Measured_Centroid_W_mode, ...
    coefficients_Z_mode,Delta_Z_mode,markpoints_pmd_match, R,T,tform_icp,show_pics);

% 1. 提取模板玻璃配准用的基准点：PMD坐标（x_pmd,y_pmd）、CMM坐标（x_cmm,y_cmm）
% 2. 用转换矩阵将CMM基准点映射到PMD坐标系：(x_cmm_map, y_cmm_map) = transform(x_cmm,y_cmm, T)
% 3. 计算基准点映射偏差：dx = x_pmd - x_cmm_map; dy = y_pmd - y_cmm_map
% 4. 绘制偏差的空间分布（核心！看是否和测试玻璃的偏差区域一致）
x_pmd=markpoints_pmd_match(:,1);
y_pmd=markpoints_pmd_match(:,2);
x_cmm=markPoints_cmm_mode(:,1);
y_cmm=markPoints_cmm_mode(:,2);
% x_pmd=pmd_tform_points_mode(1:3,1);
% y_pmd=pmd_tform_points_mode(1:3,2);
x_cmm_map = cmm_tform_points_mode(1:3, 1);
x_cmm_map(3) = cmm_tform_points_mode(4, 1);
y_cmm_map = cmm_tform_points_mode(1:3, 2);
y_cmm_map(3) = cmm_tform_points_mode(4, 2);
dx = x_pmd - x_cmm_map; dy = y_pmd - y_cmm_map;
figure;
scatter(x_pmd, y_pmd, 50, dx, 'filled'); colorbar;
xlabel('PMD X坐标'); ylabel('PMD Y坐标'); title('配准基准点X方向映射偏差');
% 若此图已呈现「左上dx正、左下dx负」，直接确认是转换矩阵问题

%% 计算两玻璃的残差
fprintf('====================== pmd-2玻璃 ======================\n');

% [residuals_pmd_hull, stats] = calculate_surface_residuals(Measured_Centroid_W_mode, Measured_Centroid_W_det, coefficients_Z_det, Delta_Z_det, false);
[residuals_pmd_hull, stats] = calculate_surface_residuals_average(Measured_Centroid_W_mode, Measured_Centroid_W_det, ...
    coefficients_Z_det, Delta_Z_det, false, 'single',[0.5, 1]);
if show_pics
figure;
scatter3(Measured_Centroid_W_mode(:,1), Measured_Centroid_W_mode(:,2), Measured_Centroid_W_mode(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
%绘制旋转后的点云
scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');

figure;
scatter3(Measured_Centroid_W_mode(:,1), Measured_Centroid_W_mode(:,2), residuals_pmd_hull.z_residual_smooth(:),...
        'r', 'filled', 'DisplayName', '玻璃2残差');
end

% pmd数据z向残差绝对值的最大值
dcz_22_sorted = sort(residuals_pmd_hull.z_residual_smooth);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  pmd两块玻璃z向残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
% pmd数据欧式距离残差绝对值的最大值
dcz_22_sorted = sort(residuals_pmd_hull.euclidean_residual_smooth);
num_erase=round((length(dcz_22_sorted))*radio_erase);
if length(dcz_22_sorted) > num_erase*2
    dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
else
    warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
    dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
end
dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
fprintf('  pmd两块玻璃欧式距离去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);



fprintf('====================== pmd-2玻璃-pmd坐标系下三坐标xy点 ======================\n');

% [pmd_tform_points_det,pmd_tform_points_det_nan] = mfl_remove_corner(pmd_tform_points_det,0.2,true,1e-6);

mark_z5= ZernikeSurface(pmd_tform_points_det(:,1),pmd_tform_points_det(:,2),coefficients_Z_mode(1:36))+Delta_Z_mode;%+Delta_Z，
pmd_tform_points_mode_original=[pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), mark_z5];

% pmd_tform_points_det=[pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3)];
pmd_tform_points_mode = get_match_glass(pmd_tform_points_det,pmd_tform_points_mode_original, 0);

save([fullPath_PMD_det,'pmd_tform_points_det_singel.mat'], "pmd_tform_points_det");
save([fullPath_PMD_det,'pmd_tform_points_mode_singel.mat'], "pmd_tform_points_mode");

sample_Z_fit = ZernikeSurface(pmd_tform_points_mode(:,1),pmd_tform_points_mode(:,2), coefficients_Z_det(1:36)) + Delta_Z_det;
% [residuals_pmd_specify, stats2] = calculate_surface_residuals(pmd_tform_points_mode, pmd_tform_points_det, coefficients_Z_det, Delta_Z_det, false);
[residuals_pmd_specify, stats2] = calculate_surface_residuals_average(pmd_tform_points_mode, pmd_tform_points_det, ...
    coefficients_Z_det, Delta_Z_det, false, 'single', [1, 3]);%'single'/'square'/'circle'

if show_pics
figure;
scatter3(pmd_tform_points_mode(:,1), pmd_tform_points_mode(:,2), pmd_tform_points_mode(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
%绘制旋转后的点云
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');
figure;
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), residuals_pmd_specify.z_residual_smooth(:),...
        'r', 'filled', 'DisplayName', '玻璃2残差');
end

pmd_specify_z_residuals=residuals_pmd_specify.z_residual_smooth;
save([fullPath_PMD_det,'pmd_specify_z_residuals.mat'],'pmd_specify_z_residuals');

fileName_CMM_mode_d = 'data_cmm_sd2';%标定文件名
fullPath_CMM_mode_d=strcat(folderPath_CMM_mode, fileName_CMM_mode_d);
load(fullPath_CMM_mode_d,'data_cmm');

% load(['E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2026\0311\A26后\', ...
%     'data_cmm_sd2.mat'],'data_cmm','markPoints_cmm','centralPoints_cmm');
data_cmm_sd=data_cmm;
pmd_specify_z_residuals_mean=mean(data_cmm_sd(:,3));

pmd_specify_z_residuals_DM=pmd_tform_points_det;
pmd_specify_z_residuals_DM(:,3)=data_cmm_sd(:,3)-pmd_specify_z_residuals;
save([fullPath_PMD_det,'pmd_specify_z_residuals_DM.mat'],'pmd_specify_z_residuals_DM');

pmd_specify_z_residuals_d=pmd_specify_z_residuals_DM;
pmd_specify_z_residuals_d(:,3)=pmd_specify_z_residuals_DM(:,3)-pmd_specify_z_residuals_mean;
pmd_specify_z_residuals_mean=pmd_specify_z_residuals_d;
save([fullPath_PMD_det,'pmd_specify_z_residuals_mean.mat'],'pmd_specify_z_residuals_mean');

%保存csv格式数据
writematrix(pmd_specify_z_residuals_DM, [fullPath_PMD_det,'pmd_specify_z_residuals_DM.csv']);
writematrix(Measured_Centroid_W_det, [fullPath_PMD_det,'Measured_Centroid_W_det.csv']);
writematrix(pmd_tform_points_det, [fullPath_PMD_det,'pmd_tform_points_det.csv']);

% % 定向补偿：自适应扇形分区+向角点方向内缩（匹配绿圈选点）
% % 四角对应：pmd_tform_points_det前4行 → 1=左下、2=左上、3=右下、4=右上
% %% ---------------------- 第一步：输入准备与防错 ----------------------
% corner_left_bottom = pmd_tform_points_det(1, 1:2);  % 左下
% corner_left_top    = pmd_tform_points_det(2, 1:2);  % 左上
% corner_right_bottom= pmd_tform_points_det(3, 1:2);  % 右下
% corner_right_top   = pmd_tform_points_det(4, 1:2);  % 右上
% corners = [corner_left_bottom; corner_left_top; corner_right_bottom; corner_right_top];
% center_cloud_xy = mean(pmd_tform_points_det(:, 1:2), 1);
% fprintf('点云中心坐标（X,Y）：%.4f, %.4f\n', center_cloud_xy(1), center_cloud_xy(2));
% 
% %% ---------------------- 第二步：参数配置 ----------------------
% shrink_ratio = 0.5;  % 向角点方向内缩比例（0.5=保留后50%）
% vec_center2corner = corners - repmat(center_cloud_xy, 4, 1);
% theta_corner = atan2(vec_center2corner(:, 2), vec_center2corner(:, 1));
% 
% %% ---------------------- 第三步：自适应扇形分区（和之前一致，保证分区正确） ----------------------
% vec_p = pmd_tform_points_det(:, 1:2) - center_cloud_xy;
% theta_p = atan2(vec_p(:, 2), vec_p(:, 1));
% 
% [theta_sorted, idx_sorted] = sort(theta_corner);
% theta_sep = zeros(4, 1);
% for i = 1:4
%     if i < 4
%         theta_sep(i) = (theta_sorted(i) + theta_sorted(i+1)) / 2;
%     else
%         theta_sep(i) = (theta_sorted(i) + theta_sorted(1) + 2*pi) / 2;
%     end
% end
% theta_sep(theta_sep > pi)  = theta_sep(theta_sep > pi) - 2*pi;
% theta_sep(theta_sep < -pi) = theta_sep(theta_sep < -pi) + 2*pi;
% 
% is_in_sector = false(size(pmd_tform_points_det, 1), 4);
% for i = 1:size(pmd_tform_points_det, 1)
%     theta = theta_p(i);
%     if (theta >= theta_sep(4) || theta < theta_sep(1))
%         sector = 1;
%     elseif theta >= theta_sep(1) && theta < theta_sep(2)
%         sector = 2;
%     elseif theta >= theta_sep(2) && theta < theta_sep(3)
%         sector = 3;
%     else
%         sector = 4;
%     end
%     original_idx = idx_sorted(sector);
%     is_in_sector(i, original_idx) = true;
% end
% 
% %% ---------------------- 第四步：核心修正：向角点方向内缩（匹配绿圈逻辑） ----------------------
% is_left_bottom = false(size(pmd_tform_points_det,1),1);
% is_left_top    = false(size(pmd_tform_points_det,1),1);
% is_right_bottom= false(size(pmd_tform_points_det,1),1);
% is_right_top   = false(size(pmd_tform_points_det,1),1);
% 
% for i = 1:size(pmd_tform_points_det,1)
%     p = pmd_tform_points_det(i, 1:2);
%     vec_p = p - center_cloud_xy;       % 点相对中心的向量
%     sector_idx = find(is_in_sector(i, :), 1);
%     if isempty(sector_idx)
%         continue;
%     end
%     corner = corners(sector_idx, :);
%     vec_corner = corner - center_cloud_xy;  % 角点相对中心的向量
%     dist_corner = norm(vec_corner);
%     
%     % 1. 计算点在「中心→角点」方向上的投影长度
%     proj = dot(vec_p, vec_corner) / dist_corner;
%     
%     % 2. 保留：投影长度 ≥ dist_corner * shrink_ratio（靠近角点的后50%）
%     if proj >= dist_corner * shrink_ratio
%         switch sector_idx
%             case 1
%                 is_left_bottom(i) = true;
%             case 2
%                 is_left_top(i) = true;
%             case 3
%                 is_right_bottom(i) = true;
%             case 4
%                 is_right_top(i) = true;
%         end
%     end
% end
% 
% %% ---------------------- 第五步：补偿值计算（完全保留原逻辑） ----------------------
% comp_left_bottom = 0; comp_left_top = 0; comp_right_bottom = 0; comp_right_top = 0;
% if exist('pmd_specify_z_residuals_d', 'var') && ~isempty(pmd_specify_z_residuals_d)
%     if sum(is_left_top) > 0
%         comp_left_top = mean(pmd_specify_z_residuals_d(is_left_top));
%     else
%         warning('左上区域无符合条件的点');
%     end
%     if sum(is_left_bottom) > 0
%         comp_left_bottom = mean(pmd_specify_z_residuals_d(is_left_bottom));
%     else
%         warning('左下区域无符合条件的点');
%     end
%     if sum(is_right_bottom) > 0
%         comp_right_bottom = mean(pmd_specify_z_residuals_d(is_right_bottom));
%     else
%         warning('右下区域无符合条件的点');
%     end
%     if sum(is_right_top) > 0
%         comp_right_top = mean(pmd_specify_z_residuals_d(is_right_top));
%     else
%         warning('右上区域无符合条件的点');
%     end
%     
%     fprintf('\n各区域未取最值的补偿值：\n');
%     fprintf('左下区域：%.4f\n', comp_left_bottom);
%     fprintf('左上区域：%.4f\n', comp_left_top);
%     fprintf('右下区域：%.4f\n', comp_right_bottom);
%     fprintf('右上区域：%.4f\n', comp_right_top);
% 
%     comp_left_top = max(abs(comp_left_bottom), abs(comp_left_top));
%     comp_left_bottom = -max(abs(comp_left_bottom), abs(comp_left_top));
% 
%     fprintf('\n各区域补偿值：\n');
%     fprintf('左下区域：%.4f\n', comp_left_bottom);
%     fprintf('左上区域：%.4f\n', comp_left_top);
%     fprintf('右下区域：%.4f\n', comp_right_bottom);
%     fprintf('右上区域：%.4f\n', comp_right_top);
% else
%     warning('未定义pmd_specify_z_residuals_d变量，跳过补偿值计算');
% end
% 
% %% ---------------------- 第六步：可视化绘图 ----------------------
% figure('Name','点云区域划分（自适应扇形+向角点方向内缩）','Position',[100,100,1000,800]);
% hold on; grid on; box on;
% 
% plot(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), '.', ...
%     'Color', [0.8,0.8,0.8], 'MarkerSize', 4, 'DisplayName', '全区域');
% 
% plot(pmd_tform_points_det(is_left_bottom,1), pmd_tform_points_det(is_left_bottom,2), '.', ...
%     'Color', [0,0.447,0.741], 'MarkerSize', 6, 'DisplayName', '左下区域');
% plot(pmd_tform_points_det(is_left_top,1), pmd_tform_points_det(is_left_top,2), '.', ...
%     'Color', [0.85,0.325,0.098], 'MarkerSize', 6, 'DisplayName', '左上区域');
% plot(pmd_tform_points_det(is_right_bottom,1), pmd_tform_points_det(is_right_bottom,2), '.', ...
%     'Color', [0.929,0.694,0.125], 'MarkerSize', 6, 'DisplayName', '右下区域');
% plot(pmd_tform_points_det(is_right_top,1), pmd_tform_points_det(is_right_top,2), '.', ...
%     'Color', [0.494,0.184,0.556], 'MarkerSize', 6, 'DisplayName', '右上区域');
% 
% plot(corner_left_bottom(1), corner_left_bottom(2), 'p', ...
%     'Color', [0,0,0], 'MarkerSize', 10, 'MarkerFaceColor', [0,0.447,0.741], 'DisplayName', '左下角落点');
% plot(corner_left_top(1), corner_left_top(2), 'p', ...
%     'Color', [0,0,0], 'MarkerSize', 10, 'MarkerFaceColor', [0.85,0.325,0.098], 'DisplayName', '左上角落点');
% plot(corner_right_bottom(1), corner_right_bottom(2), 'p', ...
%     'Color', [0,0,0], 'MarkerSize', 10, 'MarkerFaceColor', [0.929,0.694,0.125], 'DisplayName', '右下角落点');
% plot(corner_right_top(1), corner_right_top(2), 'p', ...
%     'Color', [0,0,0], 'MarkerSize', 10, 'MarkerFaceColor', [0.494,0.184,0.556], 'DisplayName', '右上角落点');
% plot(center_cloud_xy(1), center_cloud_xy(2), 'x', ...
%     'Color', [0,0,0], 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', '点云中心');
% 
% line_len = max(vecnorm(vec_center2corner, 2, 2)) * 0.8;
% for i = 1:4
%     theta = theta_sep(i);
%     x1 = center_cloud_xy(1) + cos(theta)*line_len;
%     y1 = center_cloud_xy(2) + sin(theta)*line_len;
%     x2 = center_cloud_xy(1) - cos(theta)*line_len;
%     y2 = center_cloud_xy(2) - sin(theta)*line_len;
%     plot([x1 x2], [y1 y2], 'k--', 'LineWidth',1.5);
% end
% 
% xlabel('X 坐标');
% ylabel('Y 坐标');    
% title(sprintf('点云区域划分（自适应扇形+向角点方向内缩比例：%.2f）', shrink_ratio));
% legend('Location','best','FontSize',10);
% axis equal;                        
% hold off;
% 
% %% ---------------------- 第七步：执行定向补偿 ---------------------- 
% if exist('pmd_specify_z_residuals_d', 'var') && ~isempty(pmd_specify_z_residuals_d)
%     pmd_specify_z_residuals_d(is_left_top) = pmd_specify_z_residuals_d(is_left_top) - comp_left_top;
%     pmd_specify_z_residuals_d(is_left_bottom) = pmd_specify_z_residuals_d(is_left_bottom) - comp_left_bottom;
%     save([fullPath_PMD_det,'pmd_specify_z_residuals_d.mat'],'pmd_specify_z_residuals_d');
%     fprintf('\n定向补偿完成，结果已保存至：%spmd_specify_z_residuals_d.mat\n', fullPath_PMD_det);
% else
%     warning('未定义pmd_specify_z_residuals_d变量，跳过补偿执行');
% end
% 
% 
% % pmd指定数据z向残差绝对值的最大值
% dcz_22_sorted = sort(residuals_pmd_specify.z_residual_smooth);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  pmd两块玻璃z向残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
% 
% % pmd指定数据欧式距离残差绝对值的最大值
% dcz_22_sorted = sort(residuals_pmd_specify.euclidean_residual_smooth);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  pmd两块玻璃欧式距离去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
% 
% 
% fprintf('====================== cmm-2玻璃-pmd坐标系下======================\n');
% 
% 
% data_cmm_tform_mode=cmm_tform_points_mode;     
% data_cmm_tform_det=cmm_tform_points_det;
% % data_cmm_tform_det = get_match_glass(data_cmm_tform_mode,data_cmm_tform_det, 0);
% 
% save([fullPath_PMD_det,'data_cmm_tform_mode.mat'], "data_cmm_tform_mode");
% save([fullPath_PMD_det,'data_cmm_tform_det.mat'], "data_cmm_tform_det");
% 
% [residuals_cmm_tform, stats4] = calculate_surface_residuals(data_cmm_tform_mode,data_cmm_tform_det, coefficients_Z_det, Delta_Z_det, false);
% 
% if show_pics
% figure;
% scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), data_cmm_tform_mode(:,3),...
%         'r', 'filled', 'DisplayName', '玻璃2-1');
% hold on;
% %绘制旋转后的点云
% scatter3(data_cmm_tform_det(:,1), data_cmm_tform_det(:,2), data_cmm_tform_det(:,3),...
%         'g', 'filled', 'DisplayName', '玻璃2-2');
% 
% figure;
% scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), residuals_cmm_tform.z_residual(:),...
%         'r', 'filled', 'DisplayName', '玻璃pmd残差');
% hold on;
% scatter3(data_cmm_tform_det(:,1), data_cmm_tform_det(:,2), residuals_pmd_specify.z_residual_smooth(:),...
%         'g', 'filled', 'DisplayName', '玻璃cmm残差');
% end 
% 
% cmm_tform_z_residuals=residuals_cmm_tform.z_residual;
% save([fullPath_PMD_det,'cmm_tform_z_residuals.mat'],'cmm_tform_z_residuals');
% 
% %变换到pmd坐标系下的cmm数据z向残差绝对值的最大值
% dcz_22_sorted = sort(residuals_cmm_tform.z_residual);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  cmm两块玻璃z向残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
% 
% %变换到pmd坐标系下的cmm数据欧式距离残差绝对值的最大值
% dcz_22_sorted = sort(residuals_cmm_tform.euclidean_residual);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  cmm两块玻璃欧式距离残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
% 
% 
% fprintf('====================== cmm-2玻璃-cmm坐标系下======================\n');
% % data_cmm_det = get_match_glass(data_cmm_mode,data_cmm_det, 0);
% 
% [residuals_cmm, stats3] = calculate_surface_residuals(data_cmm_mode,data_cmm_det, coefficients_Z_det, Delta_Z_det, false);
% 
% cmm_z_residuals=residuals_cmm.z_residual;
% save([fullPath_PMD_det,'cmm_z_residuals.mat'],'cmm_z_residuals');
% 
% if show_pics
% figure;
% scatter3(data_cmm_det(:,1), data_cmm_det(:,2), data_cmm_det(:,3),...
%         'r', 'filled', 'DisplayName', '玻璃2-1');
% hold on;
% %绘制旋转后的点云
% scatter3(data_cmm_mode(:,1), data_cmm_mode(:,2), data_cmm_mode(:,3),...
%         'g', 'filled', 'DisplayName', '玻璃2-2');
% figure;
% scatter3(data_cmm_det(:,1), data_cmm_det(:,2), residuals_cmm.z_residual(:),...
%         'r', 'filled', 'DisplayName', '玻璃2残差');
% end
% 
% %cmm数据z向残差绝对值的最大值
% dcz_22_sorted = sort(residuals_cmm.z_residual);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  cmm两块玻璃z向残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
% 
% %cmm数据欧式距离残差绝对值的最大值
% dcz_22_sorted = sort(residuals_cmm.euclidean_residual);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  cmm两块玻璃欧式距离残差去掉前后0.1数据的绝对值的最大值：%.6f \n', dcz_22Maxabs);
% fprintf('============================================\n');
% 
% %% 数据比对：pmd残差与cmm残差
% fprintf('=======================数据比对：pmd残差与cmm残差=====================\n');
% %pmd指定数据z向残差与变换到pmd坐标系下的cmm数据z向残差
% dcz_22=residuals_cmm_tform.z_residual-residuals_pmd_specify.z_residual_smooth;
% 
% if show_pics
% figure;
% scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_22(:),...
%         'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
% end 
% 
% dcz_22_sorted = sort(dcz_22);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% 
% dcz_22Max = max(dcz_22_filtered); % 最大值
% dcz_22Min = min(dcz_22_filtered); % 最小值
% dcz_22PV = dcz_22Max - dcz_22Min; % 峰谷值（PV：Peak to Valley）
% dcz_22maxo = max(abs(dcz_22));
% fprintf('  pmd与变换后的三坐标的z向残差的绝对值的最大值：%.6f\n', dcz_22maxo);
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  pmd与变换后的三坐标的z向残差去掉前后0.1的绝对值的最大值：%.6f\n', dcz_22Maxabs);
% 
% 
% %pmd指定数据欧式距离残差与变换到pmd坐标系下的cmm数据欧氏距离残差
% dcz_33=residuals_cmm_tform.euclidean_residual-residuals_pmd_specify.euclidean_residual_smooth;
% 
% if show_pics
% figure;
% scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_33(:),...
%         'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
% end
% 
% dcz_33_sorted = sort(dcz_33);
% num_erase=round((length(dcz_33_sorted))*radio_erase);
% if length(dcz_33_sorted) > num_erase*2
%     dcz_33_filtered = dcz_33_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_33_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_33Max = max(dcz_33_filtered); % 最大值
% dcz_33Min = min(dcz_33_filtered); % 最小值
% dcz_33PV = dcz_33Max - dcz_33Min; % 峰谷值（PV：Peak to Valley）
% dcz_33maxo = max(abs(dcz_33));
% fprintf('  pmd与变换后的三坐标的欧式距离残差的绝对值的最大值：%.6f\n', dcz_33maxo);
% dcz_33Maxabs = max(abs(dcz_33_filtered)); % 绝对值的最大值
% fprintf('  pmd与变换后的三坐标的欧式距离残差去掉前后0.1的绝对值的最大值：%.6f\n', dcz_33Maxabs);
% 
% 
% %pmd指定数据z向残差与变换到cmm数据z向残差
% dcz_22=residuals_cmm.z_residual-residuals_pmd_specify.z_residual_smooth;
% if show_pics
% figure;
% scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_22(:),...
%         'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
% end
% 
% dcz_22_sorted = sort(dcz_33);
% num_erase=round((length(dcz_22_sorted))*radio_erase);
% if length(dcz_22_sorted) > num_erase*2
%     dcz_22_filtered = dcz_22_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_22_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_22Max = max(dcz_22_filtered); % 最大值
% dcz_22Min = min(dcz_22_filtered); % 最小值
% dcz_22PV = dcz_22Max - dcz_22Min; % 峰谷值（PV：Peak to Valley）
% dcz_22maxo = max(abs(dcz_22));
% fprintf('  pmd与三坐标的z向残差的绝对值的最大值：%.6f\n', dcz_22maxo);
% dcz_22Maxabs = max(abs(dcz_22_filtered)); % 绝对值的最大值
% fprintf('  pmd与三坐标的z向残差去掉前后0.1数据的绝对值的最大值：%.6f\n', dcz_22Maxabs);
% 
% 
% %pmd指定数据欧式距离残差与变换到cmm数据欧氏距离残差
% dcz_33=residuals_cmm.euclidean_residual-residuals_pmd_specify.euclidean_residual_smooth;
% 
% if show_pics
% figure;
% scatter3(data_cmm_tform_mode(:,1), data_cmm_tform_mode(:,2), dcz_33(:),...
%         'r', 'filled', 'DisplayName', '玻璃与三坐标残差');
% end
% 
% dcz_33_sorted = sort(dcz_33);
% num_erase=round((length(dcz_33_sorted))*radio_erase);
% if length(dcz_33_sorted) > num_erase*2
%     dcz_33_filtered = dcz_33_sorted((num_erase+1):end-num_erase); % 从第length*radio_erase+1个元素到倒数第length*radio_erase+1个元素
% else
%     warning('数组长度小于等于length*2，无法去掉前length*radio_erase和后length*radio_erase个元素');
%     dcz_33_filtered = []; % 或保留原数组：arr_filtered = arr_sorted;
% end
% dcz_33Max = max(dcz_33_filtered); % 最大值
% dcz_33Min = min(dcz_33_filtered); % 最小值
% dcz_33PV = dcz_33Max - dcz_33Min; % 峰谷值（PV：Peak to Valley）
% dcz_33maxo = max(abs(dcz_33));
% fprintf('  pmd与三坐标的欧式距离残差的绝对值的最大值：%.6f\n', dcz_33maxo);
% dcz_33Maxabs = max(abs(dcz_33_filtered)); % 绝对值的最大值
% fprintf('  pmd与三坐标的欧式距离残差去掉前后0.1数据的绝对值的最大值：%.6f\n', dcz_33Maxabs);
% 
% 
% % z向残差阈值筛选（找出超过指定值的点对）
% if exist('centralPoints_cmm', 'var') && ~isempty(centralPoints_cmm)
%     leng_edge=size(data_cmm,1)-size(centralPoints_cmm,1);
%     pmd_specify_z_residuals_central=pmd_specify_z_residuals((end-leng_edge+1):end);
%     pmd_specify_z_residuals_edge=pmd_specify_z_residuals(1:end-leng_edge);
% 
%     high_residuals_central_idx = find(pmd_specify_z_residuals_central > central_residual_max );
%     low_residuals_central_idx = find(pmd_specify_z_residuals_central < central_residual_min );
%     high_residuals_edge_idx = find(pmd_specify_z_residuals_edge > edge_residual_max );
%     low_residuals_edge_idx = find(pmd_specify_z_residuals_edge < edge_residual_min );
%     overspec_points = [high_residuals_central_idx; low_residuals_central_idx; high_residuals_edge_idx; low_residuals_edge_idx];
%     
%     % 输出结果（直观展示残差情况）
%     fprintf('������ Z向残差分析结果：\n');
%     fprintf('   - 球面点z向残差小于%.2f的点对索引：%s\n', central_residual_min, mat2str(low_residuals_central_idx));
%     fprintf('   - 球面点z向残差超过%.2f的点对索引：%s\n', central_residual_max, mat2str(high_residuals_central_idx));
%     fprintf('   - 边缘点z向残差小于%.2f的点对索引：%s\n', edge_residual_min, mat2str(low_residuals_edge_idx));
%     fprintf('   - 边缘点z向残差超过%.2f的点对索引：%s\n', edge_residual_max, mat2str(high_residuals_edge_idx));
% 
% else
%     high_residuals_idx = find(pmd_specify_z_residuals > edge_residual_max );
%     low_residuals_idx = find(pmd_specify_z_residuals < edge_residual_min );
%     overspec_points = [high_residuals_idx; low_residuals_idx];
%    
%     % 输出结果（直观展示波动情况）
%     fprintf('������ Z向残差分析结果：\n');
%     fprintf('   - z向残差小于%.2f的点对索引：%s\n', edge_residual_min , mat2str(low_residuals_idx));
%     fprintf('   - z向残差超过%.2f的点对索引：%s\n', edge_residual_max, mat2str(high_residuals_idx));
% end
% 
% % 显示，叠加绘制
% zValues = pmd_specify_z_residuals;  % 提取测量点Z轴值
% zMin = edge_residual_min;  % 渐变下限
% zMax = edge_residual_max;   % 渐变上限
% 
% zValues(zValues < zMin) = zMin;    % Z<-0.4 设为最小值对应色，超出范围的点设为边界色，避免渐变混乱
% zValues(zValues > zMax) = zMax;    % Z>0.4 设为最大值对应色
% 
% if show_pics
% figure;  % 窗口大小（左、上、宽、高）
% hold on;  % 保持绘图上下文，实现叠加效果
% grid on;  % 开启网格，便于定位
% axis equal;  % 等比例坐标轴，保证空间关系准确
% scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3), ...
%              1, [0.8,0.8,0.8], 'filled', 'MarkerEdgeAlpha', 0.7);
%     % 参数说明：1为点大小，[0.8,0.8,0.8]浅灰，filled填充，边缘透明度0.7
% scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3), ...
%         50, zValues, 'filled');
% colormap(jet);          % 渐变配色（可换parula/viridis）
% colorbar;               % 颜色条（绑定Z轴范围）
% caxis([zMin, zMax]);
% xlabel('X (mm)', 'FontSize', 11);
% ylabel('Y (mm)', 'FontSize', 11);
% zlabel('Z (mm)', 'FontSize', 11);
% view(0, 90);           % 三维视角（可改：view(90,0)=俯视图
% 
% 
% if ~isempty(overspec_points)
%     % 逐个绘制超规格点的红色叉 + 标注玫粉色序号
%     for i = 1:length(overspec_points)
%         pt_idx = overspec_points(i);  % 超规格点全局索引
%         px = pmd_tform_points_det(pt_idx,1);
%         py = pmd_tform_points_det(pt_idx,2);
%         pz = pmd_tform_points_det(pt_idx,3);
%         if size(pmd_tform_points_det,2) == 3  % 3D场景
%             % 绘制红色叉（x标记，线宽加粗）
%             plot3(px, py, pz, 'x', 'Color', 'r', ...
%                   'LineWidth', 1.5, 'MarkerSize', 8);
%             % 标注玫粉色序号（点旁偏移，避免遮挡叉标）
%             text(px+20, py+20, pz+0.6, num2str(pt_idx), ...
%                  'FontSize', 10, 'Color', [1, 0, 1], ...
%                  'FontWeight', 'bold');
%         end
%     end
% end
% 
% 
% title('pmd测量残差结果', 'FontSize', 13, 'FontWeight', 'bold');
% end 
% % print('-dpng', '-r300', [folderPath_PMD_save,'pmd测量残差结果.png']);
% 
% fprintf('====================== pmd-2玻璃-pmd坐标系下指定测量点z向残差的相邻点波动值 ======================\n');
% 
% % 1. 计算相邻点Z值的波动值（核心：diff计算后减前）
% % z_fluctuation(i) = 第i+1个点Z值 - 第i个点Z值
% z_fluctuation = diff(pmd_specify_z_residuals);  % 得到(N-1)×1的波动值数组
% z_fluctuation = [z_fluctuation;pmd_specify_z_residuals(end)-pmd_specify_z_residuals(1)];
% 
% % 2. 计算波动的关键特征（可选，按需使用）
% z_fluctuation_abs = abs(z_fluctuation);  % 绝对波动值（忽略正负，看幅度）
% max_fluctuation = max(z_fluctuation_abs); % 最大波动幅度
% min_fluctuation = min(z_fluctuation_abs); % 最小波动幅度
% mean_fluctuation = mean(z_fluctuation_abs); % 平均波动幅度
% total_fluctuation = sum(z_fluctuation_abs); % 总波动幅度
% 
% % 3. 波动阈值筛选（找出波动超过指定值的点对）
% high_fluct_idx = find(z_fluctuation_abs > adjacent_fluctuation);
% overspec_points=high_fluct_idx;
% 
% % 4. 输出结果（直观展示波动情况）
% fprintf('������ 相邻点Z值波动分析结果：\n');
% fprintf('   - 波动超过%.2f的点对索引：%s\n', adjacent_fluctuation, mat2str(high_fluct_idx));
% fprintf('   - 总点数：%d → 相邻点对数：%d\n', size(pmd_tform_points_det, 1), length(z_fluctuation));
% fprintf('   - 相邻Z值波动值（后-前）：%s\n', mat2str(z_fluctuation')); % 转置为行向量，便于查看
% fprintf('   - 绝对波动值：%s\n', mat2str(z_fluctuation_abs'));
% fprintf('   - 最大波动幅度：%.4f\n', max_fluctuation);
% fprintf('   - 最小波动幅度：%.4f\n', min_fluctuation);
% fprintf('   - 平均波动幅度：%.4f\n', mean_fluctuation);
% 
% % save([folderPath_PMD_save,'z_fluctuation_data.mat'], 'z_fluctuation', 'z_fluctuation_abs');
% 
% % 5.显示，叠加绘制
% zValues = z_fluctuation;  % 提取测量点Z轴值
% zMin = -adjacent_fluctuation;  % 渐变下限
% zMax = adjacent_fluctuation;   % 渐变上限
% 
% zValues(zValues < zMin) = zMin;    % Z<-0.4 设为最小值对应色，超出范围的点设为边界色，避免渐变混乱
% zValues(zValues > zMax) = zMax;    % Z>0.4 设为最大值对应色
% if show_pics
% figure;  % 窗口大小（左、上、宽、高）
% hold on;  % 保持绘图上下文，实现叠加效果
% grid on;  % 开启网格，便于定位
% axis equal;  % 等比例坐标轴，保证空间关系准确
% scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3), ...
%              1, [0.8,0.8,0.8], 'filled', 'MarkerEdgeAlpha', 0.7);
%     % 参数说明：1为点大小，[0.8,0.8,0.8]浅灰，filled填充，边缘透明度0.7
% scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3), ...
%         50, zValues, 'filled');
% colormap(jet);          % 渐变配色（可换parula/viridis）
% colorbar;               % 颜色条（绑定Z轴范围）
% caxis([zMin, zMax]);
% xlabel('X (mm)', 'FontSize', 11);
% ylabel('Y (mm)', 'FontSize', 11);
% zlabel('Z (mm)', 'FontSize', 11);
% view(0, 90);           % 三维视角（可改：view(90,0)=俯视图
% if ~isempty(overspec_points)
%     % 逐个绘制超规格点的红色叉 + 标注玫粉色序号
%     for i = 1:length(overspec_points)
%         pt_idx = overspec_points(i);  % 超规格点全局索引
%         px = pmd_tform_points_det(pt_idx,1);
%         py = pmd_tform_points_det(pt_idx,2);
%         pz = pmd_tform_points_det(pt_idx,3);
%         if size(pmd_tform_points_det,2) == 3  % 3D场景
%             % 绘制红色叉（x标记，线宽加粗）
%             plot3(px, py, pz, 'x', 'Color', 'r', ...
%                   'LineWidth', 1.5, 'MarkerSize', 8);
%             % 标注玫粉色序号（点旁偏移，避免遮挡叉标）
%             text(px+20, py+20, pz+0.6, num2str(pt_idx), ...
%                  'FontSize', 10, 'Color', [1, 0, 1], ...
%                  'FontWeight', 'bold');
%         end
%     end
% end
% title('pmd测量残差相邻点波动结果', 'FontSize', 13, 'FontWeight', 'bold');
% 
% end
% % print('-dpng', '-r300', [folderPath_PMD_save,'pmd测量残差相邻点波动结果.png']);
% 
% 
% 
% 
% %% pmd指定数据欧式残差与变换到pmd坐标系下的cmm数据欧式残差的数据相关性测试
% d1_clean=residuals_pmd_specify.euclidean_residual_smooth;
% d2_clean=residuals_cmm_tform.euclidean_residual;
% % 1. 皮尔逊相关系数（含显著性检验）
% [R_pearson, p_pearson] = corrcoef(d1_clean, d2_clean);
% r_pearson = R_pearson(1,2); % 提取d1和d2的相关系数
% 
% % 2. 斯皮尔曼等级相关系数
% [R_spearman, p_spearman] = corr(d1_clean, d2_clean, 'Type', 'Spearman');
% % 判断R_spearman的维度
% if size(R_spearman, 1) == 1 && size(R_spearman, 2) == 1
%     % 1×1矩阵，直接取元素
%     r_spearman = R_spearman(1);
% elseif size(R_spearman, 2) >= 2
%     % 正常2×2矩阵，取(1,2)元素
%     r_spearman = R_spearman(1,2);
% else
%     % 其他异常情况，设为0
%     r_spearman = 0;
%     warning('斯皮尔曼相关系数计算结果维度异常');
% end
% 
% % 3. 距离相关系数（需安装Statistics and Machine Learning Toolbox）
% % 或使用自定义函数计算距离相关系数
% % dcor = distance_corr(d1_clean, d2_clean);
% 
% % 4. 非线性回归（多项式拟合，如二次函数）
% p = polyfit(d1_clean, d2_clean, 2); % 二次多项式拟合
% d2_fit = polyval(p, d1_clean);
% r2 = 1 - sum((d2_clean - d2_fit).^2) / sum((d2_clean - mean(d2_clean)).^2); % 拟合优度
% 
% % 输出结果
% fprintf('皮尔逊相关系数：%.4f，p值：%.4f\n', r_pearson, p_pearson);
% fprintf('斯皮尔曼相关系数：%.4f，p值：%.4f\n', r_spearman, p_spearman);
% % fprintf('距离相关系数：%.4f\n', dcor);
% fprintf('二次拟合R^2：%.4f\n', r2);
% 
% if show_pics
% figure('Position', [100, 100, 1200, 600]);
% 
% % 子图1：散点图+线性拟合
% subplot(1,2,1);
% scatter(d1_clean, d2_clean, 30, 'b', 'filled');
% hold on;
% % 线性拟合
% p_linear = polyfit(d1_clean, d2_clean, 1);
% d2_linear = polyval(p_linear, d1_clean);
% plot(d1_clean, d2_linear, 'r-', 'LineWidth', 2);
% xlabel('PMD残差d1 (mm)');
% ylabel('三坐标残差d2 (mm)');
% title(sprintf('散点图与线性拟合（r=%.4f）', r_pearson));
% grid on;
% 
% % 子图2：散点图+二次拟合
% subplot(1,2,2);
% scatter(d1_clean, d2_clean, 30, 'b', 'filled');
% hold on;
% plot(d1_clean, d2_fit, 'g-', 'LineWidth', 2);
% xlabel('PMD残差d1 (mm)');
% ylabel('三坐标残差d2 (mm)');
% title(sprintf('散点图与二次拟合（R^2=%.4f）', r2));
% grid on;
% end 
% %==========================================================
% 
% %% ---------------------- 函数定义（移到文件末尾） ----------------------
% % 通用函数：对一个扇区，从边向角点内缩shrink_ratio
% function [mask, rect_minX, rect_minY, rect_width, rect_height] = shrink_sector(corner, center, sector_points, shrink_ratio)
%     % corner: 该扇区对应的角点
%     % center: 点云中心
%     % sector_points: 该扇区内的所有点
%     % shrink_ratio: 边内缩比例 (0.5 = 从边向角点缩50%)
%     
%     % 1. 计算该扇区的原始边界（绿框）
%     if size(sector_points,1) == 0
%         mask = [];
%         rect_minX = 0; rect_minY = 0; rect_width = 0; rect_height = 0;
%         return;
%     end
%     minX = min(sector_points(:,1)); maxX = max(sector_points(:,1));
%     minY = min(sector_points(:,2)); maxY = max(sector_points(:,2));
%     
%     % 2. 计算内缩量：原始边界长度 * shrink_ratio
%     deltaX = (maxX - minX) * shrink_ratio;
%     deltaY = (maxY - minY) * shrink_ratio;
%     
%     % 3. 计算内缩后边界（红框）：向角点方向收缩
%     % 确定角点在原始边界的哪个角落，保证内缩后角点仍在区域内
%     if corner(1) < center(1)
%         rect_minX = minX + deltaX;
%         rect_maxX = maxX;
%     else
%         rect_minX = minX;
%         rect_maxX = maxX - deltaX;
%     end
%     
%     if corner(2) < center(2)
%         rect_minY = minY + deltaY;
%         rect_maxY = maxY;
%     else
%         rect_minY = minY;
%         rect_maxY = maxY - deltaY;
%     end
%     
%     rect_width = rect_maxX - rect_minX;
%     rect_height = rect_maxY - rect_minY;
%     
%     % 防止宽度/高度为负
%     rect_width = max(rect_width, 0);
%     rect_height = max(rect_height, 0);
%     
%     % 4. 生成mask：落在内缩后矩形内的点
%     mask = (sector_points(:,1) >= rect_minX) & ...
%            (sector_points(:,1) <= rect_maxX) & ...
%            (sector_points(:,2) >= rect_minY) & ...
%            (sector_points(:,2) <= rect_maxY);
% end