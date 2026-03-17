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
template_name = config.measure.template_name;

% savePMD数据路径:
folderPath_PMD = config.measure.pmd_path;%pmd数据文件路径
folderPath_PMD= strcat(folderPath_PMD, '\');
folderPath_PMD = fullfile(folderPath_PMD, template_name); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD, 'dir')
    mkdir(folderPath_PMD);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD);
end
% save检测数据
pmd_name=config.measure.pmd_name;
datetime_now = datetime('now');%获取当前时间
time_str = char(datetime_now, 'yyyyMMdd_HHmmss'); % 格式：20251226_153045
measure_name = [template_name,'_', time_str, '_', pmd_name]; 
folderPath_PMD_save = fullfile(folderPath_PMD, 'measure_data', measure_name); 
if ~exist(folderPath_PMD_save, 'dir')
    mkdir(folderPath_PMD_save);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD_save);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD_save);
end
folderPath_PMD_save= strcat(folderPath_PMD_save, '\');


% loadPMD模板数据:
folderPath_PMD_template = fullfile(folderPath_PMD, 'template_data');
folderPath_PMD_template= strcat(folderPath_PMD_template, '\');
fileName_calib='Parameter_BA_SCMC1.mat';%标定文件名
load([folderPath_PMD_template,fileName_calib], ...
   'insParamC1','insParamC2','insParamScreen','kc_left', 'kc_right', ...
    'extParamC1', 'extParamC2', 'extParamScreen', ...
    'extParamC1_optimised','extParamC2_optimised','extParamScreen_optimised', ...
    'Camera_Center_W1','Camera_Center_W2');


% load三坐标数据:
folderPath_CMM = config.measure.cmm_path;%三坐标数据文件路径
fileName_CMM = config.measure.cmm_name;%标定文件名
folderPath_CMM= strcat(folderPath_CMM, '\');
fullPath_CMM=strcat(folderPath_CMM, fileName_CMM);
load(fullPath_CMM,'data_cmm','markPoints_cmm','centralPoints_cmm');
if exist('centralPoints_cmm', 'var') && ~isempty(centralPoints_cmm)
    if size(centralPoints_cmm, 2) == size(data_cmm, 2)
        data_cmm = [data_cmm; centralPoints_cmm];  % 直接拼接覆盖原数组
        fprintf('centralPoints_cmm（%d行）已拼接到data_cmm，总行数：%d\n', size(centralPoints_cmm,1), size(data_cmm,1));
    end
end
%---------------------26.1.27临时加一下------------------
 data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
%--------------------------------------------------------------------------------------------------------------
% loadPMD图像路径:
folderPath_pics= config.measure.fringe_path;%pmd条纹图文件路径
folderPath_pics= strcat(folderPath_pics, '\');
pics_path_C1 =strcat(folderPath_pics,'pic1', '\'); % 相机1相位图片位置
pics_path_C2 =strcat(folderPath_pics,'pic2', '\'); % 相机2相位图片位置


% loadPMD三个mark点，并存到模板文件夹下:
load([folderPath_PMD_template,'markpoints_pmd.mat'],'markPoints_pmd');
%mark点从2d转3d
markPoints_pmd_2d=markPoints_pmd;
markPoints_pmd_2d=[markPoints_pmd_2d-1,ones(size(markPoints_pmd_2d,1),1)];
markPoints_pmd_3d=ConvertPixel2WorldSystem(markPoints_pmd_2d',inv(insParamC1),extParamC1,0)';
mark_Centroid_W1=markPoints_pmd_3d;


%% 参数设置
% 是否使用平面数据来验证标定精度:
Verify_sys_calib_accuracy = 1;

% % load相机标定结果:
% folderPath_calib = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\01calibration_data\2025\1215';
% % folderPath = 'E:\01work\01project\250905_glass_surface\02picture\02HUD\01board_data_cmm\0905';
% folderPath_calib= strcat(folderPath_calib, '\');
% fileName_calib = 'Parameter_BA_SCMC1.mat';
% fullPath_calib=strcat(folderPath_calib, fileName_calib);
% load(fullPath_calib,...
%     'insParamC1','insParamC2','insParamScreen','kc_left', 'kc_right', ...
%     'extParamC1', 'extParamC2', 'extParamScreen', ...
%     'extParamC1_optimised','extParamC2_optimised','extParamScreen_optimised', ...
%     'Camera_Center_W1','Camera_Center_W2');

% % load三坐标数据:
% folderPath_CMM = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2025\1226\cmm_measure';
% folderPath_CMM= strcat(folderPath_CMM, '\');
% load([folderPath_CMM,'data_cmm_s3.mat'],'data_cmm');
% load([folderPath_CMM,'markPoints_cmm_s3.mat'],'markPoints_cmm');


% % loadPMD数据（模板数据存储路径）:
% folderPath_PMD = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\02template_data\2025\1226';
% folderPath_PMD= strcat(folderPath_PMD, '\');

% markPoints_pmd=[1408,148;1277,2199;3326,1009];%1208竖放玻璃的mark点
% markPoints_pmd=[504,2226;3178,2175;1805,566];%1216横放玻璃的mark点
% markPoints_pmd=[731,902;653,2424;2938,889];%1217横放玻璃的mark点:A1 A2 A4
% load([folderPath_PMD,'markpoints_pmd.mat'],'markPoints_pmd');

% % mark点从2d转3d
% markPoints_cmm2d=markPoints_pmd;
% markPoints_cmm2d=[markPoints_cmm2d-1,ones(size(markPoints_cmm2d,1),1)];
% mark_Centroid_W1=ConvertPixel2WorldSystem(markPoints_cmm2d',inv(insParamC1),extParamC1,0)';

% % savePMD数据（检测数据存储路径）:
% folderPath_PMD_save = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\02template_data\2025\1226\s2_1';
% folderPath_PMD_save = strcat(folderPath_PMD_save, '\');

% % loadPMD图像:
% % folderPath_pics= 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\03glass_data\1218\fringes(2)\fringes';
% folderPath_pics= 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\03glass_data\2025\1226\2号\1';
% folderPath_pics= strcat(folderPath_pics, '\');
% pics_path_C1 =strcat(folderPath_pics,'pic1', '\'); % 相机1相位图片位置
% pics_path_C2 =strcat(folderPath_pics,'pic2', '\'); % 相机2相位图片位置


% 相位相关参数设置:
Display_phase_results = 1;  % 是否展示相位结果
n_steps = 4; % 相移数
mask_th = 3; % mask的阈值
% mask_th = 2; % mask的阈值
fringe_freqs = [20,24,25]; % 条纹频率组合
pics_format = 'bmp'; %图片格式
unwrap_method = '3frequency'; %解包方法


% 双目采样率设置：
sampleDist1 = 30; % 相机1采样率：尽量保证点数在1万 
% sampleDist1 = 10; % 相机1采样率：尽量保证点数在1万 
sampleDist2 = 10; % 相机2采样率：尽量保证点数在3-5万
sampleDist3 = 10; % SCOTS采样率
Ray_length_range = [1300,1800]; % 1204双目搜索范围（光线长度）
%Ray_length_range = [300,800]; % 0514双目搜索范围（光线长度）


% 双目拟合设置：
polyFit_Type = 'poly22'; % 双目曲面拟合类型
intersection_points_type = 'Poly22_ideal'; %怎么计算双目曲面的交点作为偏折术的起始点'Measured_points'，"Virtual_plane"，"Poly22_ideal"
Display_polyfit_results = 1; % 是否展示双目曲面拟合结果
PCFiltering = 1; % 点云滤波
Binocular_pose_optimization = 3; % 双目位姿优化1是优化，2是使用已有结果，3是不优化


% 1204系统参数（默认c1为left主相机，c2为right辅相机）：
RowLeftC =4096 ; % 左相机行数2048
ColumnLeftC =3000; % 左相机列数 2048
RowRightC =4096; % 右相机行数
ColumnRightC =3000 ; % 右相机列数
sumRow_screen = 2160; % 屏幕行像素数
sumColumn_screen = 3840;% 屏幕列像素数
sizeRow_screen = 1214.352;%335.664; % 屏幕行物理尺寸(mm)   
sizeColumn_screen = 2158.848; %596.736; % 屏幕列物理尺寸(mm) 

% SCOTS参数：
if_use_all_points = 0; %是否使用所有的点进行SCOTS
Reconstruction_method = 'Modal'; % SCOTS重构方法Modal\Zonal
Max_itr = 5; % 最大SCOTS迭代轮次

% 数据处理参数
% det_scaling=0.85;
det_scaling=config.measure.det_scaling;%面型结果点云缩放比例

% 过程图显示参数
% showpic_m=0;
showpic_m=config.measure.show_pics;
Display_phase_results=showpic_m;
Display_polyfit_results=showpic_m;

%卡控参数
adjacent_fluctuation=config.measure.adjacent_fluctuation;
central_residual_min=config.measure.central_residual_min;
central_residual_max=config.measure.central_residual_max;
edge_residual_min=config.measure.edge_residual_min;
edge_residual_max=config.measure.edge_residual_max;


%% BEGIN!
% 开启parpool
if isempty(gcp('nocreate'))
    parpool("local",4);
end
poolobj = gcp(); %开启并行池
if strcmp(intersection_points_type, 'Virtual_plane')
    Verify_sys_calib_accuracy = 1; 
end
if if_use_all_points
    sampleDist3 = 3; %SCOTS采样率
    intersection_points_type = 'Poly22_ideal';
    polyFit_Type = 'poly22';
    Verify_sys_calib_accuracy = 0;
    disp("使用相机的近似所有点，采样率是2^2，双目求交类型必须设置为'Poly22_ideal'，请确保测量的是工件且Poly22曲面能近似表示工件！")
end


%% 计算相位结果
tic;disp("开始测量！")

% %=================用模板玻璃角点对测试玻璃做仿射变换=================
% load([cmmPath,'corner_points1.mat'],'corner_points1');
% load([cmmPath,'corner_points2.mat'],'corner_points2');
% %参考图像的角点（模板）
% ref_corners = corner_points1;
% ref_corners2 = corner_points2;
% 2. 待变换图像的角点（目标）
[mask_test1]  = get_phase_mask(pics_path_C1,n_steps,mask_th,showpic_m); % 计算mask
[corner_points, center_point] = extract_corner_and_center(mask_test1,showpic_m);
corner_points1=[corner_points;center_point];
% [mask_test2]  = get_phase_mask(pics_path_C2,n_steps,mask_th); % 计算mask
% [corner_points2, center_point2] = extract_corner_and_center(mask_test2);
% tar_corners2=[corner_points2;center_point2];
% % 3. 求解仿射变换矩阵（使用cp2tform，或fitgeotrans）
% % 方法1：使用fitgeotrans（MATLAB R2017b+）
% tform1 = fitgeotrans(tar_corners, ref_corners, 'affine');
% tform2 = fitgeotrans(tar_corners2, ref_corners2, 'affine');
% % 方法2：使用cp2tform（旧版本）
% % tform = cp2tform(tar_corners, ref_corners, 'affine');
% % 4. 应用仿射变换到目标图像
% % tar_image = imread('target_image.bmp');
%   FileName = dir(fullfile(pics_path_C1, '*.bmp'));
%   FileName = sort_nat({FileName.name});
%   Iinit = imread(fullfile(pics_path_C1, FileName{1})); % 第一张图像
% trans_image_C1 = imwarp(Iinit, tform1);
% 
% %===============================================================


% future1 = parfeval(poolobj, @get_masked_phase_warp, 5, pics_path_C1, pics_format, fringe_freqs, unwrap_method, n_steps, 1,0, mask_th,tform1);
% future2 = parfeval(poolobj, @get_masked_phase_warp, 5, pics_path_C2, pics_format, fringe_freqs, unwrap_method, n_steps, 1,0, mask_th,tform2);
future1 = parfeval(poolobj, @get_masked_phase, 5, pics_path_C1, pics_format, fringe_freqs, unwrap_method, n_steps, 1,0, mask_th,showpic_m);
future2 = parfeval(poolobj, @get_masked_phase, 5, pics_path_C2, pics_format, fringe_freqs, unwrap_method, n_steps, 1,0, mask_th,showpic_m);
[unwrap_h_c1_masked, unwrap_v_c1_masked, unwrap_h_c1, unwrap_v_c1, mask_C1] = fetchOutputs(future1);
[unwrap_h_c2_masked, unwrap_v_c2_masked, unwrap_h_c2, unwrap_v_c2, mask_C2] = fetchOutputs(future2);
delete(future1);delete(future2);
if Display_phase_results
    figure;title("原始相位图");
    subplot(221);imagesc(unwrap_h_c1);title("unwrap_h_c1");xlabel("x");ylabel("y");
    subplot(222);imagesc(unwrap_v_c1);title("unwrap_v_c1");xlabel("x");ylabel("y");
    subplot(223);imagesc(unwrap_h_c2);title("unwrap_h_c2");xlabel("x");ylabel("y");
    subplot(224);imagesc(unwrap_v_c2);title("unwrap_v_c2");xlabel("x");ylabel("y");
    figure;title("Mask")
    subplot(121);imagesc(mask_C1);title("mask_C1");
    subplot(122);imagesc(mask_C2);title("mask_C2");
    figure;title('加了mask后的相位图');
    subplot(221);imagesc(unwrap_h_c1_masked);title("unwrap_h_c1");xlabel("x");ylabel("y");
    subplot(222);imagesc(unwrap_v_c1_masked);title("unwrap_v_c1");xlabel("x");ylabel("y");
    subplot(223);imagesc(unwrap_h_c2_masked);title("unwrap_h_c2");xlabel("x");ylabel("y");
    subplot(224);imagesc(unwrap_v_c2_masked);title("unwrap_v_c2");xlabel("x");ylabel("y");
end
% Phase_Time = toc;disp(['解相位运行时间：', num2str(Phase_Time), '秒']);


%% 计算系统参数并将标定结果转换二维转三维
% tic;
% 使用深度优化的参数可能会更差,但大多数时候会更好
extParamC1 = extParamC1_optimised;
extParamC2 = extParamC2_optimised;
extParamScreen = extParamScreen_optimised;
% 相机光心
Camera_Center_W1 = get_CameraCenterWorld(extParamC1(:,1:3), extParamC1(:,4));
Camera_Center_W2 = get_CameraCenterWorld(extParamC2(:,1:3), extParamC2(:,4));

% 向三维转换并采样：一般主相机采样率高，副相机采样率低或不采样
future1 = parfeval(poolobj, @get_2Dto3D_sampling_ypd, 4, unwrap_v_c1_masked, unwrap_h_c1_masked, sumColumn_screen, sumRow_screen, fringe_freqs(3), insParamC1, extParamC1, insParamScreen, extParamScreen, kc_left, RowLeftC, ColumnLeftC, sampleDist1);
future2 = parfeval(poolobj, @get_2Dto3D_sampling_ypd, 4, unwrap_v_c2_masked, unwrap_h_c2_masked, sumColumn_screen, sumRow_screen, fringe_freqs(3), insParamC2, extParamC2, insParamScreen, extParamScreen, kc_right, RowRightC, ColumnRightC, sampleDist2);
future3 = parfeval(poolobj, @get_2Dto3D_sampling_ypd, 4, unwrap_v_c1_masked, unwrap_h_c1_masked, sumColumn_screen, sumRow_screen, fringe_freqs(3), insParamC1, extParamC1, insParamScreen, extParamScreen, kc_left, RowLeftC, ColumnLeftC, sampleDist3);
[CCD1_Centroid_2d_ds,corrScreenPixel2d_C1,CCD_Centroid_W1_ds,Screen_Centroid_W_C1_ds] = fetchOutputs(future1);
[CCD2_Centroid_2d_ds,corrScreenPixel2d_C2, CCD_Centroid_W2_ds,Screen_Centroid_W_C2_ds] = fetchOutputs(future2);
[~,~,CCD_Centroid_W1,Screen_Centroid_W_C1] = fetchOutputs(future3); % 未下采样的C1像素给偏折术用

delete(future1);
delete(future2);
delete(future3);

% trans_cmminates_Time = toc;disp(['坐标变换运行时间：', num2str(trans_cmminates_Time), '秒']);


%% 去除所有输入的Nan，以加快运算速度
% 把Nan值去掉，一定要确保顺序对应，去nan自动会保证，只要确保点数相同就行
CCD_Centroid_W1_ds = CCD_Centroid_W1_ds(~any(isnan(CCD_Centroid_W1_ds), 2), :);
CCD_Centroid_W2_ds = CCD_Centroid_W2_ds(~any(isnan(CCD_Centroid_W2_ds), 2), :);
Screen_Centroid_W_C1_ds = Screen_Centroid_W_C1_ds(~any(isnan(Screen_Centroid_W_C1_ds), 2), :);
Screen_Centroid_W_C2_ds = Screen_Centroid_W_C2_ds(~any(isnan(Screen_Centroid_W_C2_ds), 2), :);
assert(isequal(isnan(CCD_Centroid_W1_ds), isnan(Screen_Centroid_W_C1_ds)) && isequal(isnan(CCD_Centroid_W2_ds), isnan(Screen_Centroid_W_C2_ds)), "对应关系错误");


%% 获取双目重叠点云坐标(优化法)
% tic;
load([folderPath_PMD_template,'cmm_tform_points.mat'],'cmm_tform_points');%使用变换后三坐标数据作为初始面型去获取模板玻璃数据
Measured_Points_W_Best=cmm_tform_points;
% load([folderPath_PMD_template,'pmd_coeff_points.mat'], "pmd_coeff_points");%使用模板数据作为初始面型去获取玻璃数据
% Measured_Points_W_Best=pmd_coeff_points;
%% 双目拟合曲面然后求交点 :一般双目曲面和GT也就差个200-300um 
% tic;
[newX,newY,newZ,X_ds,Y_ds,Z_ds,CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used] = Surfacefit_Intersectpoint(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1, CCD_Centroid_W1,CCD_Centroid_W1_ds,Screen_Centroid_W_C1_ds);


%% SCOTS迭代
% tic;
Measured_Centroid_W = [newX, newY, newZ];% 这个参数本身是用名义面形的，现在换成用双目结果了
Measured_Centroid_We=[newX, newY, newZ];

if if_use_all_points
    ptCloudOut = [X_ds,Y_ds,Z_ds] * rodrigues(optimized_params(4:end)) + optimized_params(1:3);
    newX_ds = ptCloudOut(:,1);
    newY_ds = ptCloudOut(:,2);
    newZ_ds = ptCloudOut(:,3);
    Measured_Centroid_W_ds = [newX_ds, newY_ds, newZ_ds];
end

load([folderPath_PMD_template,'baseheight.mat']);

if if_use_all_points
    IncidenceVec_C1_used = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1); % 计算入射光向量
    IncidenceVec_C1_ds = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1_ds);% 计算采样入射光向量
    Screen_Centroid_W_C1_used = Screen_Centroid_W_C1;
    CCD_Centroid_W1_used = CCD_Centroid_W1;
else
    IncidenceVec_C1_used = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1_ds); % 计算入射光向量
    Screen_Centroid_W_C1_used = Screen_Centroid_W_C1_ds;
    CCD_Centroid_W1_used = CCD_Centroid_W1_ds;
end

% 采样求面形
if if_use_all_points
    % 先用采样数据拟合一个曲面
%     baseheight = mean(Measured_Centroid_W(:,3));
    [Measured_Centroid_W_ds, Gradient_ds, zernikCoef_ds, normalFactor_ds, Delta_Z_ds] = SCOTS_ypd(Measured_Centroid_W_ds, ...
        CCD_Centroid_W1_ds, Screen_Centroid_W_C1_ds, IncidenceVec_C1_ds, Max_itr, baseheight,showpic_m);
    % 然后用所有点和这个曲面求交(分布并行计算)
    initialH=sqrt(sum((Measured_Centroid_W-CCD_Centroid_W1_used).^2,2));
    [Measured_Centroid_W, ~,nanIndex]=GetTraceCrossPoint2Object_ZernikSurface(CCD_Centroid_W1_used,IncidenceVec_C1_used,zernikCoef_ds,Delta_Z_ds,normalFactor_ds,initialH);
else
%     baseheight = mean(Measured_Centroid_W(:,3));
    [Measured_Centroid_W, Gradient, zernikCoef, normalFactor,Delta_Z, ~] = SCOTS_ypd(Measured_Centroid_W, ...
        CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used, Max_itr, baseheight,showpic_m);
    
    Measured_Centroid_W=[Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3)*det_scaling];
    coefficients_Z = ZernikeFit(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),Measured_Centroid_W(:,3)-Delta_Z,1:36, 'NollOrder');
%     Z_d=ZernikeSurface(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),coefficients_zern(1:36))+Delta_Z;
%     d_zm2=Measured_Centroid_W(:,3)-Z_d;
end

SCOTS_Time = toc;disp(['测量结束，总时间: ',num2str(SCOTS_Time),'秒']);

% SCOTS_Time = toc;disp(['SCOTS运行时间: ',num2str(SCOTS_Time),'秒']);
% msgbox(['总运行时间（秒）: ',num2str(Phase_Time + trans_cmminates_Time + Optimization_Time + Polyfit_Time + SCOTS_Time)],"时间");
% 
% %======================= 点云滤波=================================
%  [Measured_Centroid_W_filter] = pointcloud_filter(Measured_Centroid_W);
%  Measured_Centroid_W=Measured_Centroid_W_filter;
%  coefficients_Z = ZernikeFit(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),Measured_Centroid_W(:,3)-Delta_Z,1:36, 'NollOrder');
% 
% %=====================================================

%=================与模板玻璃配准测试===============================
load([folderPath_PMD_template,'corner_points1_match.mat'], "corner_points1_match");
corner_points1_match_mode=corner_points1_match;
%2d上的角点变换到3d坐标，再变换到pmd坐标系下
corner_points1_2d=corner_points1;
corner_points1_2d=[corner_points1_2d-1,ones(size(corner_points1_2d,1),1)];
corner_points1_3d=ConvertPixel2WorldSystem(corner_points1_2d',inv(insParamC1),extParamC1,0)';
[corner_points1_match_det, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds, ...
    corner_points1_3d,showpic_m);
save([folderPath_PMD_save,'corner_points1_match_det.mat'], "corner_points1_match_det");
%2d上的mark点变换到3d坐标，再变换到pmd坐标系下
markPoints_pmd_2d=markPoints_pmd;
markPoints_pmd_2d=[markPoints_pmd_2d-1,ones(size(markPoints_pmd_2d,1),1)];
markPoints_pmd_3d=ConvertPixel2WorldSystem(markPoints_pmd_2d',inv(insParamC1),extParamC1,0)';
% [markpoints_pmd_match_det, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,markPoints_pmd_3d,1);
markpoints_pmd_match_det= Surfacefit_Intersectpoint_mark(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1,markPoints_pmd_3d,Measured_Centroid_We,showpic_m);
save([folderPath_PMD_save,'markpoints_pmd_match_det.mat'], "markpoints_pmd_match_det");

markpoints_pmd_match_det2= Surfacefit_Intersectpoint_mark(Measured_Centroid_W,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1,markPoints_pmd_3d,Measured_Centroid_W,showpic_m);

%载入模板玻璃数据
Measured_Centroid_W_det=Measured_Centroid_W;
load([folderPath_PMD_template,'W_mode.mat'], "Measured_Centroid_W_mode");
load([folderPath_PMD_template,'coefficients_Z_mode.mat'], "coefficients_Z_mode");
load([folderPath_PMD_template,'Delta_Z_mode.mat'], "Delta_Z_mode");

% %两玻璃配准
% Measured_Centroid_W_det_tform = get_match_glass_mark(corner_points1_match_mode,corner_points1_match_det,Measured_Centroid_W_mode,Measured_Centroid_W_det, 1);
% % Measured_Centroid_W_det_tform = get_match_glass(Measured_Centroid_W_mode,Measured_Centroid_W_det, 1);
% coefficients_Z = ZernikeFit(Measured_Centroid_W_det_tform(:,1),Measured_Centroid_W_det_tform(:,2),Measured_Centroid_W_det_tform(:,3)-Delta_Z,1:36, 'NollOrder');
%=====================================================


%% 检测数据存储
%面型数据
% Measured_Centroid_W_det=Measured_Centroid_W_det_tform;
save([folderPath_PMD_save,'W_det.mat'], "Measured_Centroid_W_det");
coefficients_Z_det=coefficients_Z;
save([folderPath_PMD_save,'coefficients_Z_det.mat'], "coefficients_Z_det");
Delta_Z_det=Delta_Z;
save([folderPath_PMD_save,'Delta_Z_det.mat'], "Delta_Z_det");
% mark_z4= ZernikeSurface(cmm_tform_points_det(:,1),cmm_tform_points_det(:,2),coefficients_Z_det(1:36))+Delta_Z_det;%+Delta_Z，mark_z是理论高度


%% 画图最终结果图并保存测量结果
figure;
scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3), 5, Measured_Centroid_W_det(:,3), 'filled');
xlabel('X');    ylabel('Y');    zlabel('Z');title('3D Point Cloud');colorbar;
print('-dpng', '-r300', [folderPath_PMD_save,'3D Point Cloud.png']);

%获取pmd玻璃面型高度差
[RMS_real,PV_real] = validation_ypd(Measured_Centroid_W_det, Measured_Centroid_W_det, "plane", 1, showpic_m); % workpiece plane
RMS_real
PV_real

% data_cmm_filtered2 = data_cmm(data_cmm(:, 2) <= 320, :);
% data_cmm_filtered = data_cmm_filtered2(data_cmm_filtered2(:, 2) >= -370, :);

data_cmm_filtered=data_cmm;
%获取pmd玻璃面型与cmm三坐标残差
[RMS1, PV1,measured_centroid1,outRes_centroid1,cmm_tform_points_det1] = get_match_rms_glass_second(data_cmm_filtered,markPoints_cmm,Measured_Centroid_W_det, ...
    Measured_Centroid_We,coefficients_Z,Delta_Z,mark_Centroid_W1,CCD_Centroid_W1_ds, folderPath_PMD_template,showpic_m);
RMS1 
PV1

%获取cmm玻璃面型高度差
[RMS_cmm,PV_cmm] = validation_ypd(data_cmm, data_cmm, "plane", 1, showpic_m); % workpiece plane
RMS_cmm
PV_cmm


% 点云滤波
[Measured_Centroid_W_mode_filter] = pointcloud_filter(Measured_Centroid_W_mode,showpic_m);
[Measured_Centroid_W_det_filter] = pointcloud_filter(Measured_Centroid_W_det,showpic_m);

Measured_Centroid_W_mode=Measured_Centroid_W_mode_filter;
Measured_Centroid_W_det=Measured_Centroid_W_det_filter;
coefficients_Z_mode = ZernikeFit(Measured_Centroid_W_mode(:,1),Measured_Centroid_W_mode(:,2),Measured_Centroid_W_mode(:,3)-Delta_Z_mode,1:36, 'NollOrder');
coefficients_Z_det = ZernikeFit(Measured_Centroid_W_det(:,1),Measured_Centroid_W_det(:,2),Measured_Centroid_W_det(:,3)-Delta_Z_det,1:36, 'NollOrder');


%% 三坐标数据转换（转到pmd坐标系下）
%三坐标变换到pmd坐标系的RT矩阵
load([folderPath_PMD_template,'tform_RT.mat'],'R','T');
%三坐标变换到pmd坐标系的ICP变换矩阵
load([folderPath_PMD_template,'tform_icp.mat'],'tform_icp');

[cmm_tform_points_det,pmd_tform_points_det] = get_match_cmm(data_cmm,markPoints_cmm,Measured_Centroid_W_det, ...
    coefficients_Z_det,Delta_Z_det,markpoints_pmd_match_det, R,T,tform_icp,showpic_m);

[cmm_tform_points_det2,pmd_tform_points_det2] = get_match_cmm(data_cmm,markPoints_cmm,Measured_Centroid_W_det, ...
    coefficients_Z_det,Delta_Z_det,markpoints_pmd_match_det2, R,T,tform_icp,showpic_m);
% [cmm_tform_points_mode,pmd_tform_points_mode] = get_match_cmm(data_cmm_mode,markPoints_cmm_mode,Measured_Centroid_W_mode, ...
%     coefficients_Z_mode,Delta_Z_mode,markpoints_pmd_match, R,T,tform_icp,1);

save([folderPath_PMD_save,'cmm_tform_points_det.mat'], "cmm_tform_points_det");


%% pmd数据比对
fprintf('====================== pmd-2玻璃 ======================\n');

mark_z3 = ZernikeSurface(Measured_Centroid_W_mode(:,1),Measured_Centroid_W_mode(:,2),coefficients_Z_det(1:36))+Delta_Z_det;%+Delta_Z，mark_z是理论高度

[residuals, stats] = calculate_surface_residuals(Measured_Centroid_W_mode, Measured_Centroid_W_det, coefficients_Z_det, Delta_Z_det, false);

if showpic_m
figure;
scatter3(Measured_Centroid_W_mode(:,1), Measured_Centroid_W_mode(:,2), Measured_Centroid_W_mode(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');
legend('模板玻璃','检测玻璃');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('玻璃数据');
figure;
scatter3(Measured_Centroid_W_mode(:,1), Measured_Centroid_W_mode(:,2), residuals.z_residual(:),...
        'r', 'filled', 'DisplayName', '玻璃2残差');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('玻璃残差');
end

fprintf('====================== pmd-2玻璃-pmd坐标系下三坐标xy点（指定测量点） ======================\n');

mark_z5= ZernikeSurface(pmd_tform_points_det(:,1),pmd_tform_points_det(:,2),coefficients_Z_mode(1:36))+Delta_Z_mode;%+Delta_Z，
pmd_tform_points_mode=[pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), mark_z5];

pmd_tform_points_mode = get_match_glass(pmd_tform_points_det,pmd_tform_points_mode, showpic_m);

[residuals_pmd_specify, stats2] = calculate_surface_residuals_average(pmd_tform_points_mode, pmd_tform_points_det, ...
    coefficients_Z_det, Delta_Z_det, false, 'single', [1, 3]);%'single'/'square'/'circle'

pmd_specify_z_residuals=residuals_pmd_specify.z_residual_smooth;
save([folderPath_PMD_save,'pmd_specify_z_residuals.mat'],'pmd_specify_z_residuals');


figure;
scatter3(pmd_tform_points_mode(:,1), pmd_tform_points_mode(:,2), pmd_tform_points_mode(:,3),...
        'r', 'filled', 'DisplayName', '玻璃2-1');
hold on;
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3),...
        'g', 'filled', 'DisplayName', '玻璃2-2');
legend('模板玻璃','检测玻璃');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('玻璃数据');

figure;
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), residuals_pmd_specify.z_residual_smooth(:),...
        'r', 'filled', 'DisplayName', '玻璃2残差');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('玻璃残差');


% z向残差阈值筛选（找出超过指定值的点对）
if exist('centralPoints_cmm', 'var') && ~isempty(centralPoints_cmm)
    leng_edge=size(data_cmm,1)-size(centralPoints_cmm,1);
    pmd_specify_z_residuals_central=pmd_specify_z_residuals((end-leng_edge+1):end);
    pmd_specify_z_residuals_edge=pmd_specify_z_residuals(1:end-leng_edge);

    high_residuals_central_idx = find(pmd_specify_z_residuals_central > central_residual_max );
    low_residuals_central_idx = find(pmd_specify_z_residuals_central < central_residual_min );
    high_residuals_edge_idx = find(pmd_specify_z_residuals_edge > edge_residual_max );
    low_residuals_edge_idx = find(pmd_specify_z_residuals_edge < edge_residual_min );
    overspec_points = [high_residuals_central_idx; low_residuals_central_idx; high_residuals_edge_idx; low_residuals_edge_idx];
    
    % 输出结果（直观展示残差情况）
    fprintf('������ Z向残差分析结果：\n');
    fprintf('   - 球面点z向残差小于%.2f的点对索引：%s\n', central_residual_min, mat2str(low_residuals_central_idx));
    fprintf('   - 球面点z向残差超过%.2f的点对索引：%s\n', central_residual_max, mat2str(high_residuals_central_idx));
    fprintf('   - 边缘点z向残差小于%.2f的点对索引：%s\n', edge_residual_min, mat2str(low_residuals_edge_idx));
    fprintf('   - 边缘点z向残差超过%.2f的点对索引：%s\n', edge_residual_max, mat2str(high_residuals_edge_idx));

else
    high_residuals_idx = find(pmd_specify_z_residuals > edge_residual_max );
    low_residuals_idx = find(pmd_specify_z_residuals < edge_residual_min );
    overspec_points = [high_residuals_idx; low_residuals_idx];
   
    % 输出结果（直观展示波动情况）
    fprintf('������ Z向残差分析结果：\n');
    fprintf('   - z向残差小于%.2f的点对索引：%s\n', edge_residual_min , mat2str(low_residuals_idx));
    fprintf('   - z向残差超过%.2f的点对索引：%s\n', edge_residual_max, mat2str(high_residuals_idx));
end

% 显示，叠加绘制
zValues = pmd_specify_z_residuals;  % 提取测量点Z轴值
zMin = edge_residual_min;  % 渐变下限
zMax = edge_residual_max;   % 渐变上限

zValues(zValues < zMin) = zMin;    % Z<-0.4 设为最小值对应色，超出范围的点设为边界色，避免渐变混乱
zValues(zValues > zMax) = zMax;    % Z>0.4 设为最大值对应色

figure;  % 窗口大小（左、上、宽、高）
hold on;  % 保持绘图上下文，实现叠加效果
grid on;  % 开启网格，便于定位
axis equal;  % 等比例坐标轴，保证空间关系准确
scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3), ...
             1, [0.8,0.8,0.8], 'filled', 'MarkerEdgeAlpha', 0.7);
    % 参数说明：1为点大小，[0.8,0.8,0.8]浅灰，filled填充，边缘透明度0.7
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3), ...
        50, zValues, 'filled');
colormap(jet);          % 渐变配色（可换parula/viridis）
colorbar;               % 颜色条（绑定Z轴范围）
caxis([zMin, zMax]);
xlabel('X (mm)', 'FontSize', 11);
ylabel('Y (mm)', 'FontSize', 11);
zlabel('Z (mm)', 'FontSize', 11);
view(0, 90);           % 三维视角（可改：view(90,0)=俯视图
if ~isempty(overspec_points)
    % 逐个绘制超规格点的红色叉 + 标注玫粉色序号
    for i = 1:length(overspec_points)
        pt_idx = overspec_points(i);  % 超规格点全局索引
        px = pmd_tform_points_det(pt_idx,1);
        py = pmd_tform_points_det(pt_idx,2);
        pz = pmd_tform_points_det(pt_idx,3);
        if size(pmd_tform_points_det,2) == 3  % 3D场景
            % 绘制红色叉（x标记，线宽加粗）
            plot3(px, py, pz, 'x', 'Color', 'r', ...
                  'LineWidth', 1.5, 'MarkerSize', 8);
            % 标注玫粉色序号（点旁偏移，避免遮挡叉标）
            text(px+20, py+20, pz+0.6, num2str(pt_idx), ...
                 'FontSize', 10, 'Color', [1, 0, 1], ...
                 'FontWeight', 'bold');
        end
    end
end
title('pmd测量残差结果', 'FontSize', 13, 'FontWeight', 'bold');
print('-dpng', '-r300', [folderPath_PMD_save,'pmd测量残差结果.png']);

fprintf('====================== pmd-2玻璃-pmd坐标系下指定测量点z向残差的相邻点波动值 ======================\n');

% 1. 计算相邻点Z值的波动值（核心：diff计算后减前）
% z_fluctuation(i) = 第i+1个点Z值 - 第i个点Z值
z_fluctuation = diff(pmd_specify_z_residuals);  % 得到(N-1)×1的波动值数组
z_fluctuation = [z_fluctuation;pmd_specify_z_residuals(end)-pmd_specify_z_residuals(1)];

% 2. 计算波动的关键特征（可选，按需使用）
z_fluctuation_abs = abs(z_fluctuation);  % 绝对波动值（忽略正负，看幅度）
max_fluctuation = max(z_fluctuation_abs); % 最大波动幅度
min_fluctuation = min(z_fluctuation_abs); % 最小波动幅度
mean_fluctuation = mean(z_fluctuation_abs); % 平均波动幅度
total_fluctuation = sum(z_fluctuation_abs); % 总波动幅度

% 3. 波动阈值筛选（找出波动超过指定值的点对）
high_fluct_idx = find(z_fluctuation_abs > adjacent_fluctuation);
overspec_points=high_fluct_idx;

% 4. 输出结果（直观展示波动情况）
fprintf('������ 相邻点Z值波动分析结果：\n');
fprintf('   - 波动超过%.2f的点对索引：%s\n', adjacent_fluctuation, mat2str(high_fluct_idx));
fprintf('   - 总点数：%d → 相邻点对数：%d\n', size(pmd_tform_points_det, 1), length(z_fluctuation));
fprintf('   - 相邻Z值波动值（后-前）：%s\n', mat2str(z_fluctuation')); % 转置为行向量，便于查看
fprintf('   - 绝对波动值：%s\n', mat2str(z_fluctuation_abs'));
fprintf('   - 最大波动幅度：%.4f\n', max_fluctuation);
fprintf('   - 最小波动幅度：%.4f\n', min_fluctuation);
fprintf('   - 平均波动幅度：%.4f\n', mean_fluctuation);

save([folderPath_PMD_save,'z_fluctuation_data.mat'], 'z_fluctuation', 'z_fluctuation_abs');

% 5.显示，叠加绘制
zValues = z_fluctuation;  % 提取测量点Z轴值
zMin = -adjacent_fluctuation;  % 渐变下限
zMax = adjacent_fluctuation;   % 渐变上限

zValues(zValues < zMin) = zMin;    % Z<-0.4 设为最小值对应色，超出范围的点设为边界色，避免渐变混乱
zValues(zValues > zMax) = zMax;    % Z>0.4 设为最大值对应色

figure;  % 窗口大小（左、上、宽、高）
hold on;  % 保持绘图上下文，实现叠加效果
grid on;  % 开启网格，便于定位
axis equal;  % 等比例坐标轴，保证空间关系准确
scatter3(Measured_Centroid_W_det(:,1), Measured_Centroid_W_det(:,2), Measured_Centroid_W_det(:,3), ...
             1, [0.8,0.8,0.8], 'filled', 'MarkerEdgeAlpha', 0.7);
    % 参数说明：1为点大小，[0.8,0.8,0.8]浅灰，filled填充，边缘透明度0.7
scatter3(pmd_tform_points_det(:,1), pmd_tform_points_det(:,2), pmd_tform_points_det(:,3), ...
        50, zValues, 'filled');
colormap(jet);          % 渐变配色（可换parula/viridis）
colorbar;               % 颜色条（绑定Z轴范围）
caxis([zMin, zMax]);
xlabel('X (mm)', 'FontSize', 11);
ylabel('Y (mm)', 'FontSize', 11);
zlabel('Z (mm)', 'FontSize', 11);
view(0, 90);           % 三维视角（可改：view(90,0)=俯视图
if ~isempty(overspec_points)
    % 逐个绘制超规格点的红色叉 + 标注玫粉色序号
    for i = 1:length(overspec_points)
        pt_idx = overspec_points(i);  % 超规格点全局索引
        px = pmd_tform_points_det(pt_idx,1);
        py = pmd_tform_points_det(pt_idx,2);
        pz = pmd_tform_points_det(pt_idx,3);
        if size(pmd_tform_points_det,2) == 3  % 3D场景
            % 绘制红色叉（x标记，线宽加粗）
            plot3(px, py, pz, 'x', 'Color', 'r', ...
                  'LineWidth', 1.5, 'MarkerSize', 8);
            % 标注玫粉色序号（点旁偏移，避免遮挡叉标）
            text(px+20, py+20, pz+0.6, num2str(pt_idx), ...
                 'FontSize', 10, 'Color', [1, 0, 1], ...
                 'FontWeight', 'bold');
        end
    end
end
title('pmd测量残差相邻点波动结果', 'FontSize', 13, 'FontWeight', 'bold');
print('-dpng', '-r300', [folderPath_PMD_save,'pmd测量残差相邻点波动结果.png']);
