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




% clear; close all;clf;clc;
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

% load模板名：
template_name = config.template.template_name;

% savePMD数据路径:
folderPath_PMD = config.template.pmd_path;%pmd数据文件路径
folderPath_PMD= strcat(folderPath_PMD, '\');
folderPath_PMD = fullfile(folderPath_PMD, template_name); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD, 'dir')
    mkdir(folderPath_PMD);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD);
end
% save模板数据
folderPath_PMD_template = fullfile(folderPath_PMD, 'template_data'); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD_template, 'dir')
    mkdir(folderPath_PMD_template);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD_template);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD_template);
end
folderPath_PMD_template= strcat(folderPath_PMD_template, '\');
% save检测数据
pmd_name=config.measure.pmd_name;
datetime_now = datetime('now');%获取当前时间
time_str = char(datetime_now, 'yyyyMMdd_HHmmss'); % 格式：20251226_153045
measure_name = [template_name,'_', time_str, '_', pmd_name]; 
folderPath_PMD_measure = fullfile(folderPath_PMD, 'single_measure_data', measure_name); 
if ~exist(folderPath_PMD_measure, 'dir')
    mkdir(folderPath_PMD_measure);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD_measure);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD_measure);
end
folderPath_PMD_measure= strcat(folderPath_PMD_measure, '\');


% load相机标定结果，并存到模板文件夹下:
folderPath_calib = config.template.calibration_path;%标定文件路径
folderPath_calib= strcat(folderPath_calib, '\');
fileName_calib = config.template.calibration_name;%标定文件名
fullPath_calib=strcat(folderPath_calib, fileName_calib);
load(fullPath_calib,...
    'insParamC1','insParamC2','insParamScreen','kc_left', 'kc_right', ...
    'extParamC1', 'extParamC2', 'extParamScreen', ...
    'extParamC1_optimised','extParamC2_optimised','extParamScreen_optimised', ...
    'Camera_Center_W1','Camera_Center_W2');
fileName_calib='Parameter_BA_SCMC1.mat';
save([folderPath_PMD_template,fileName_calib], ...
   'insParamC1','insParamC2','insParamScreen','kc_left', 'kc_right', ...
    'extParamC1', 'extParamC2', 'extParamScreen', ...
    'extParamC1_optimised','extParamC2_optimised','extParamScreen_optimised', ...
    'Camera_Center_W1','Camera_Center_W2');


% load三坐标数据:
folderPath_CMM = config.template.cmm_path;%三坐标数据文件路径
fileName_CMM = config.template.cmm_name;%标定文件名
folderPath_CMM= strcat(folderPath_CMM, '\');
fullPath_CMM=strcat(folderPath_CMM, fileName_CMM);
load(fullPath_CMM,'data_cmm','markPoints_cmm');

%---------------------26.1.27临时加一下------------------
 data_cmm = [markPoints_cmm; data_cmm];  % 直接拼接覆盖原数组
%--------------------------------------------------------------------------------------------------------------


% loadPMD图像路径:
folderPath_pics= config.template.fringe_path;%pmd条纹图文件路径
folderPath_pics= strcat(folderPath_pics, '\');
pics_path_C1 =strcat(folderPath_pics,'pic1', '\'); % 相机1相位图片位置
pics_path_C2 =strcat(folderPath_pics,'pic2', '\'); % 相机2相位图片位置


% loadPMD三个mark点，并存到模板文件夹下:
pmdMark=config.template.pmd_mark;
pmdMarkCells = strsplit(pmdMark, ';'); % 按分号拆分
markPoints_pmd = [];
for i = 1:length(pmdMarkCells)
    coord = str2num(strtrim(pmdMarkCells{i}));
    if ~isempty(coord)
        markPoints_pmd = [markPoints_pmd; coord];
    end
end
save([folderPath_PMD_template,'markpoints_pmd.mat'],'markPoints_pmd');
% if showpic_m
%     figure;   
%     imagesc(pics_path_C1);
%     hold on; 
%     % 绘制mark点
%     scatter(markpoints_pmd(:,1), markpoints_pmd(:,2), 50, 'ro', 'filled', 'DisplayName', '角点');
% end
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
% folderPath_CMM = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2025\1226';
% folderPath_CMM= strcat(folderPath_CMM, '\');
% load([folderPath_CMM,'data_cmm_m1.mat'],'data_cmm');
% load([folderPath_CMM,'markPoints_cmm_m1.mat'],'markPoints_cmm');


% % loadPMD数据（模板数据存储路径）:
% folderPath_PMD = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\02template_data\2025\1226';
% folderPath_PMD= strcat(folderPath_PMD, '\');

% markPoints_pmd=[1408,148;1277,2199;3326,1009];%1208竖放玻璃的mark点
% markPoints_pmd=[504,2226;3178,2175;1805,566];%1216横放玻璃的mark点
% markPoints_pmd=[731,902;653,2424;2938,889];%1217横放玻璃的mark点:A1 A2 A4
% markPoints_pmd=[756,902;671,2426;2958,891];%1224横放玻璃的mark点:A1 A2 A4
% markPoints_pmd=[2892,725;716,731;3217,2258];%1226横放玻璃的mark点:A1 A2 A4
% save([folderPath_PMD,'markpoints_pmd.mat'],'markPoints_pmd');
% 
% %mark点从2d转3d
% markPoints_pmd_2d=markPoints_pmd;
% markPoints_pmd_2d=[markPoints_pmd_2d-1,ones(size(markPoints_pmd_2d,1),1)];
% markPoints_pmd_3d=ConvertPixel2WorldSystem(markPoints_pmd_2d',inv(insParamC1),extParamC1,0)';
% mark_Centroid_W1=markPoints_pmd_3d;

% % loadPMD图像:
% folderPath_pics= 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\03glass_data\2025\1226\1号\1';
% folderPath_pics= strcat(folderPath_pics, '\');
% pics_path_C1 =strcat(folderPath_pics,'pic1', '\'); % 相机1相位图片位置
% pics_path_C2 =strcat(folderPath_pics,'pic2', '\'); % 相机2相位图片位置


% 相位相关参数设置:
Display_phase_results = 1;  % 是否展示相位结果
n_steps = 4; % 相移数
mask_th = 2; % mask的阈值
fringe_freqs = [20,24,25]; % 条纹频率组合
pics_format = 'bmp'; %图片格式
unwrap_method = '3frequency'; %解包方法


% 双目采样率设置：
sampleDist1 = 30; % 相机1采样率：尽量保证点数在1万 
% sampleDist1 = 10; % 相机1采样率：尽量保证点数在1万 
sampleDist2 = 10; % 相机2采样率：尽量保证点数在3-5万
sampleDist3 = 10; % SCOTS采样率
Ray_length_range = [1300,1800]; % 1204双目搜索范围（光线长度）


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
det_scaling=config.template.det_scaling;%面型结果点云缩放比例


% 过程图显示参数
% showpic_m=0;
showpic_m=config.template.show_pics;
Display_phase_results=showpic_m;
Display_polyfit_results=showpic_m;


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

% %======测试：获取mask角点与中心点==========
[mask_test1]  = get_phase_mask(pics_path_C1,n_steps,mask_th,showpic_m); % 计算mask
[corner_points, center_point] = extract_corner_and_center(mask_test1,showpic_m);
corner_points1=[corner_points;center_point];
% save([folderPath_PMD,'corner_points1.mat'],'corner_points1');
% [mask_test2]  = get_phase_mask(pics_path_C2,n_steps,mask_th); % 计算mask
% [corner_points2, center_point2] = extract_corner_and_center(mask_test2);
% corner_points2=[corner_points2;center_point2];
% save([folderPath_CMM,'corner_points2.mat'],'corner_points2');
% %===========================================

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

% figure;
% scatter3(CCD_Centroid_W2_ds(:,1),CCD_Centroid_W2_ds(:,2),CCD_Centroid_W2_ds(:,3),3,CCD_Centroid_W2_ds(:,3),"filled");colorbar;  % 误差滤波后点云
% trans_cmminates_Time = toc;disp(['坐标变换运行时间：', num2str(trans_cmminates_Time), '秒']);


%% 去除所有输入的Nan，以加快运算速度
% 把Nan值去掉，一定要确保顺序对应，去nan自动会保证，只要确保点数相同就行
CCD_Centroid_W1_ds = CCD_Centroid_W1_ds(~any(isnan(CCD_Centroid_W1_ds), 2), :);
CCD_Centroid_W2_ds = CCD_Centroid_W2_ds(~any(isnan(CCD_Centroid_W2_ds), 2), :);
Screen_Centroid_W_C1_ds = Screen_Centroid_W_C1_ds(~any(isnan(Screen_Centroid_W_C1_ds), 2), :);
Screen_Centroid_W_C2_ds = Screen_Centroid_W_C2_ds(~any(isnan(Screen_Centroid_W_C2_ds), 2), :);
assert(isequal(isnan(CCD_Centroid_W1_ds), isnan(Screen_Centroid_W_C1_ds)) && isequal(isnan(CCD_Centroid_W2_ds), isnan(Screen_Centroid_W_C2_ds)), "对应关系错误");


%% 一、双目定位获取初始面型去获取三坐标变换到pmd坐标系下的初版数据
% 
%% 获取双目重叠点云坐标(优化法)
tic;

%双目定位获取初始面型
[Ray_length_best_rec,err_best_rec, Measured_Points_W_Best] = get_UPsurf_C1andC2_ypd_accuracy...
(Camera_Center_W1, Camera_Center_W2, CCD_Centroid_W1_ds, CCD_Centroid_W2_ds, ...
Screen_Centroid_W_C1_ds, Screen_Centroid_W_C2_ds, Ray_length_range, ...
unwrap_v_c2_masked, unwrap_h_c2_masked,kc_right, insParamC2, extParamC2, insParamScreen, extParamScreen, ...
fringe_freqs, sumRow_screen, sumColumn_screen,showpic_m);

% 查看分布
if showpic_m
figure;err_hist = histogram(err_best_rec);title("双目点云误差分布");
end

% 点云滤波
Measured_Points_W_Best_PCF = Measured_Points_W_Best;
if PCFiltering
    % 根据重投影误差滤波
    clean_idx = (err_best_rec <= 2 * mean(err_best_rec))'; %这里不是正态分布
    Measured_Points_W_Best_PCF(~clean_idx,:) = nan;
    % 离群点滤波
    ptCloud_noise = pointCloud(Measured_Points_W_Best_PCF); % 创建测量点点云对象
    p_non_nosie = pcdenoise(ptCloud_noise,'Threshold',0.2,"NumNeighbors",3);
    Measured_Points_W_Best_PCF = p_non_nosie.Location;
end

%查看滤波结果
if showpic_m
figure;scatter3(Measured_Points_W_Best(:,1),Measured_Points_W_Best(:,2),Measured_Points_W_Best(:,3),3,Measured_Points_W_Best(:,3),"filled");colorbar;  % 误差滤波后点云
figure;scatter3(Measured_Points_W_Best_PCF(:,1),Measured_Points_W_Best_PCF(:,2),Measured_Points_W_Best_PCF(:,3),3,Measured_Points_W_Best_PCF(:,3),"filled");colorbar;  % 误差滤波后点云
end
Measured_Points_W_Best = Measured_Points_W_Best_PCF;
% Optimization_Time = toc;
% disp(['优化运行时间: ',num2str(Optimization_Time),'秒']);
% disp(['双目平均重投影误差: ',num2str(mean(err_best_rec))]);

% save([folderPath_PMD,'Measured_Points_W_Best.mat'],'Measured_Points_W_Best');%储存双目定位获取的初始面型


%% 双目拟合曲面然后求交点 :一般双目曲面和GT也就差个200-300um 
% tic;
[newX,newY,newZ,X_ds,Y_ds,Z_ds,CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used] = Surfacefit_Intersectpoint(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1, CCD_Centroid_W1,CCD_Centroid_W1_ds,Screen_Centroid_W_C1_ds);
Measured_Centroid_W = [newX, newY, newZ];% 这个参数本身是用名义面形的，现在换成用双目结果了
Measured_Centroid_We=[newX, newY, newZ];

markpoints_pmd_match= Surfacefit_Intersectpoint_mark(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1,markPoints_pmd_3d,Measured_Centroid_We,showpic_m);

%% SCOTS迭代
% tic;


if if_use_all_points
    ptCloudOut = [X_ds,Y_ds,Z_ds] * rodrigues(optimized_params(4:end)) + optimized_params(1:3);
    newX_ds = ptCloudOut(:,1);
    newY_ds = ptCloudOut(:,2);
    newZ_ds = ptCloudOut(:,3);
    Measured_Centroid_W_ds = [newX_ds, newY_ds, newZ_ds];
end

baseheight = mean(Measured_Centroid_W(:,3));
baseheight=7.5;
save([folderPath_PMD_template,'baseheight.mat'],'baseheight');

% 采样求面形
if if_use_all_points
    % 先用采样数据拟合一个曲面
    [Measured_Centroid_W_ds, Gradient_ds, zernikCoef_ds, normalFactor_ds, Delta_Z_ds] = SCOTS_ypd(Measured_Centroid_W_ds, ...
        CCD_Centroid_W1_ds, Screen_Centroid_W_C1_ds, IncidenceVec_C1_ds, Max_itr, baseheight,showpic_m);
    % 然后用所有点和这个曲面求交(分布并行计算)
    initialH=sqrt(sum((Measured_Centroid_W-CCD_Centroid_W1_used).^2,2));
    [Measured_Centroid_W, ~,nanIndex]=GetTraceCrossPoint2Object_ZernikSurface(CCD_Centroid_W1_used,IncidenceVec_C1_used,zernikCoef_ds,Delta_Z_ds,normalFactor_ds,initialH);

else
    [Measured_Centroid_W, Gradient, zernikCoef, normalFactor,Delta_Z, ~] = SCOTS_ypd(Measured_Centroid_W, ...
        CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used, Max_itr, baseheight,showpic_m);

    coefficients_zer = ZernikeFit(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),Measured_Centroid_W(:,3)-Delta_Z,1:36, 'NollOrder');
%     Z_d=ZernikeSurface(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),coefficients_zer(1:36))+Delta_Z;
end
 
SCOTS_Time = toc;disp(['测量结束，总时间: ',num2str(SCOTS_Time),'秒']);

% SCOTS_Time = toc;disp(['SCOTS运行时间: ',num2str(SCOTS_Time),'秒']);
% msgbox(['总运行时间（秒）: ',num2str(Phase_Time + trans_cmminates_Time + Optimization_Time + Polyfit_Time + SCOTS_Time)],"时间");


%% 画图最终结果图并保存测量结果
if showpic_m
figure;
scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3), 5, Measured_Centroid_W(:,3), 'filled');
xlabel('X');    ylabel('Y');    zlabel('Z');title('3D Point Cloud without correction');colorbar;
end

%获取pmd玻璃面型高度差
[RMS_real,PV_real] = validation_ypd(Measured_Centroid_W, Measured_Centroid_W, "plane", 1, showpic_m); % workpiece plane
RMS_real
PV_real

%获取pmd玻璃面型与cmm三坐标残差以及将变换到pmd坐标系下三坐标数据存出来
[RMS, PV,measured_centroid,outRes_centroid] = get_match_rms_glass_first(data_cmm,markPoints_cmm,Measured_Centroid_W, ...
    Measured_Centroid_We,coefficients_zer,Delta_Z,mark_Centroid_W1,CCD_Centroid_W1_ds, folderPath_PMD_template,showpic_m,1,markpoints_pmd_match);%markerPoints_cmm是在data_cmm01这个数据里的标志点，mark_Centroid_W1是在像素转世界坐标系的坐标
RMS
PV

%获取cmm玻璃面型高度差
[RMS_cmm,PV_cmm] = validation_ypd(data_cmm, data_cmm, "plane", 1, showpic_m); % workpiece plane
RMS_cmm
PV_cmm


%% 二、使用变换后三坐标数据作为初始面型去获取模板玻璃数据

load([folderPath_PMD_template,'cmm_tform_points.mat'],'cmm_tform_points');%把变换后的三坐标读出来
Measured_Points_W_Best=cmm_tform_points;

%% 双目拟合曲面然后求交点 :一般双目曲面和GT也就差个200-300um 
% tic;
[newX,newY,newZ,X_ds,Y_ds,Z_ds,CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used] = Surfacefit_Intersectpoint(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1, CCD_Centroid_W1,CCD_Centroid_W1_ds,Screen_Centroid_W_C1_ds);
Measured_Centroid_W = [newX, newY, newZ];% 这个参数本身是用名义面形的，现在换成用双目结果了
Measured_Centroid_We=[newX, newY, newZ];

markpoints_pmd_match= Surfacefit_Intersectpoint_mark(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1,markPoints_pmd_3d,Measured_Centroid_We,showpic_m);


%% SCOTS迭代
% tic;

if if_use_all_points
    ptCloudOut = [X_ds,Y_ds,Z_ds] * rodrigues(optimized_params(4:end)) + optimized_params(1:3);
    newX_ds = ptCloudOut(:,1);
    newY_ds = ptCloudOut(:,2);
    newZ_ds = ptCloudOut(:,3);
    Measured_Centroid_W_ds = [newX_ds, newY_ds, newZ_ds];
end

% baseheight = mean(Measured_Centroid_W(:,3));
% baseheight=7.5;
load([folderPath_PMD_template,'baseheight.mat'],'baseheight');

% 采样求面形
if if_use_all_points
    % 先用采样数据拟合一个曲面
    [Measured_Centroid_W_ds, Gradient_ds, zernikCoef_ds, normalFactor_ds, Delta_Z_ds] = SCOTS_ypd(Measured_Centroid_W_ds, ...
        CCD_Centroid_W1_ds, Screen_Centroid_W_C1_ds, IncidenceVec_C1_ds, Max_itr, baseheight,showpic_m);
    % 然后用所有点和这个曲面求交(分布并行计算)
    initialH=sqrt(sum((Measured_Centroid_W-CCD_Centroid_W1_used).^2,2));
    [Measured_Centroid_W, ~,nanIndex]=GetTraceCrossPoint2Object_ZernikSurface(CCD_Centroid_W1_used,IncidenceVec_C1_used,zernikCoef_ds,Delta_Z_ds,normalFactor_ds,initialH);

else
    [Measured_Centroid_W, Gradient, zernikCoef, normalFactor,Delta_Z, ~] = SCOTS_ypd(Measured_Centroid_W, ...
        CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used, Max_itr, baseheight,showpic_m);
   
    Measured_Centroid_W=[Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3)*det_scaling];

    coefficients_zer = ZernikeFit(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),Measured_Centroid_W(:,3)-Delta_Z,1:36, 'NollOrder');
    Z_d=ZernikeSurface(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),coefficients_zer(1:36))+Delta_Z;

end
 
% SCOTS_Time = toc;disp(['测量结束，总时间: ',num2str(SCOTS_Time),'秒']);

% %======================= 点云滤波=================================
%  [Measured_Centroid_W_filter] = pointcloud_filter(Measured_Centroid_W);
%  Measured_Centroid_W=Measured_Centroid_W_filter;
%  coefficients_Z = ZernikeFit(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),Measured_Centroid_W(:,3)-Delta_Z,1:36, 'NollOrder');
% %=====================================================

Measured_Centroid_W_mode=Measured_Centroid_W;
save([folderPath_PMD_template,'W_mode.mat'], "Measured_Centroid_W_mode");
coefficients_Z_mode=coefficients_zer;
save([folderPath_PMD_template,'coefficients_Z_mode.mat'], "coefficients_Z_mode");
Delta_Z_mode=Delta_Z;
save([folderPath_PMD_template,'Delta_Z_mode.mat'], "Delta_Z_mode");

% % %======测试：mask角点与中心点转成3d坐标==========
% corner_points1_2d=corner_points1;
% corner_points1_2d=[corner_points1_2d-1,ones(size(corner_points1_2d,1),1)];
% corner_points1_3d=ConvertPixel2WorldSystem(corner_points1_2d',inv(insParamC1),extParamC1,0)';
% [corner_points1_match, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,corner_points1_3d,1);
% save([folderPath_PMD,'corner_points1_match.mat'],'corner_points1_match');
% % %=====================================================

%% 画图最终结果图并保存测量结果
if showpic_m
figure;
scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3), 5, Measured_Centroid_W(:,3), 'filled');
xlabel('X');    ylabel('Y');    zlabel('Z');title('3D Point Cloud without correction');colorbar;
end

%获取pmd玻璃面型高度差
[RMS_real,PV_real] = validation_ypd(Measured_Centroid_W, Measured_Centroid_W, "plane", 1, 0); % workpiece plane
RMS_real
PV_real

%获取pmd玻璃面型与cmm三坐标残差以及将变换到pmd坐标系下三坐标数据存出来
[RMS, PV,measured_centroid,outRes_centroid] = get_match_rms_glass_first(data_cmm,markPoints_cmm,Measured_Centroid_W, ...
    Measured_Centroid_We,coefficients_zer,Delta_Z,mark_Centroid_W1,CCD_Centroid_W1_ds, folderPath_PMD_template,showpic_m,1,markpoints_pmd_match);%markerPoints_cmm是在data_cmm01这个数据里的标志点，mark_Centroid_W1是在像素转世界坐标系的坐标
RMS
PV



%% 三、使用最终变换后三坐标数据作为初始面型去获取模板玻璃数据

load([folderPath_PMD_template,'cmm_tform_points.mat'],'cmm_tform_points');%把变换后的三坐标读出来
Measured_Points_W_Best=cmm_tform_points;

%% 双目拟合曲面然后求交点 :一般双目曲面和GT也就差个200-300um 
% tic;
[newX,newY,newZ,X_ds,Y_ds,Z_ds,CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used] = Surfacefit_Intersectpoint(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1, CCD_Centroid_W1,CCD_Centroid_W1_ds,Screen_Centroid_W_C1_ds);
Measured_Centroid_W = [newX, newY, newZ];% 这个参数本身是用名义面形的，现在换成用双目结果了
Measured_Centroid_We=[newX, newY, newZ];

markpoints_pmd_match= Surfacefit_Intersectpoint_mark(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1,markPoints_pmd_3d,Measured_Centroid_We,showpic_m);

%% SCOTS迭代
% tic;


if if_use_all_points
    ptCloudOut = [X_ds,Y_ds,Z_ds] * rodrigues(optimized_params(4:end)) + optimized_params(1:3);
    newX_ds = ptCloudOut(:,1);
    newY_ds = ptCloudOut(:,2);
    newZ_ds = ptCloudOut(:,3);
    Measured_Centroid_W_ds = [newX_ds, newY_ds, newZ_ds];
end

% baseheight = mean(Measured_Centroid_W(:,3));
% baseheight=7.5;
load([folderPath_PMD_template,'baseheight.mat'],'baseheight');

% 采样求面形
if if_use_all_points
    % 先用采样数据拟合一个曲面
    [Measured_Centroid_W_ds, Gradient_ds, zernikCoef_ds, normalFactor_ds, Delta_Z_ds] = SCOTS_ypd(Measured_Centroid_W_ds, ...
        CCD_Centroid_W1_ds, Screen_Centroid_W_C1_ds, IncidenceVec_C1_ds, Max_itr, baseheight,showpic_m);
    % 然后用所有点和这个曲面求交(分布并行计算)
    initialH=sqrt(sum((Measured_Centroid_W-CCD_Centroid_W1_used).^2,2));
    [Measured_Centroid_W, ~,nanIndex]=GetTraceCrossPoint2Object_ZernikSurface(CCD_Centroid_W1_used,IncidenceVec_C1_used,zernikCoef_ds,Delta_Z_ds,normalFactor_ds,initialH);

else
    [Measured_Centroid_W, Gradient, zernikCoef, normalFactor,Delta_Z, ~] = SCOTS_ypd(Measured_Centroid_W, ...
        CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used, Max_itr, baseheight,showpic_m);

    Measured_Centroid_W=[Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3)*det_scaling];

    coefficients_zer = ZernikeFit(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),Measured_Centroid_W(:,3)-Delta_Z,1:36, 'NollOrder');
    Z_d=ZernikeSurface(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),coefficients_zer(1:36))+Delta_Z;
end
 
% SCOTS_Time = toc;disp(['测量结束，总时间: ',num2str(SCOTS_Time),'秒']);

% %======================= 点云滤波=================================
%  [Measured_Centroid_W_filter] = pointcloud_filter(Measured_Centroid_W);
%  Measured_Centroid_W=Measured_Centroid_W_filter;
%  coefficients_Z = ZernikeFit(Measured_Centroid_W(:,1),Measured_Centroid_W(:,2),Measured_Centroid_W(:,3)-Delta_Z,1:36, 'NollOrder');
% %=====================================================

Measured_Centroid_W_mode=Measured_Centroid_W;
save([folderPath_PMD_template,'W_mode.mat'], "Measured_Centroid_W_mode");
coefficients_Z_mode=coefficients_zer;
save([folderPath_PMD_template,'coefficients_Z_mode.mat'], "coefficients_Z_mode");
Delta_Z_mode=Delta_Z;
save([folderPath_PMD_template,'Delta_Z_mode.mat'], "Delta_Z_mode");

Measured_Centroid_W_det=Measured_Centroid_W;
save([folderPath_PMD_measure,'W_det.mat'], "Measured_Centroid_W_det");
coefficients_Z_det=coefficients_zer;
save([folderPath_PMD_measure,'coefficients_Z_det.mat'], "coefficients_Z_det");
Delta_Z_det=Delta_Z;
save([folderPath_PMD_measure,'Delta_Z_det.mat'], "Delta_Z_det");

% %======测试：mask角点与中心点转成pmd坐标系下的3d坐标==========
corner_points1_2d=corner_points1;
corner_points1_2d=[corner_points1_2d-1,ones(size(corner_points1_2d,1),1)];
corner_points1_3d=ConvertPixel2WorldSystem(corner_points1_2d',inv(insParamC1),extParamC1,0)';
[corner_points1_match, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds, ...
    corner_points1_3d,showpic_m);
save([folderPath_PMD_template,'corner_points1_match.mat'],'corner_points1_match');

% [markpoints_pmd_match, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,markPoints_pmd_3d,1);
markpoints_pmd_match= Surfacefit_Intersectpoint_mark(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1,markPoints_pmd_3d,Measured_Centroid_We,showpic_m);
save([folderPath_PMD_template,'markpoints_pmd_match.mat'], "markpoints_pmd_match");
% %=====================================================

%% 画图最终结果图并保存测量结果
% if showpic_m
figure;
scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3), 5, Measured_Centroid_W(:,3), 'filled');
xlabel('X');    ylabel('Y');    zlabel('Z');title('3D Point Cloud');colorbar;
% end
print('-dpng', '-r300', [folderPath_PMD_template,'3D Point Cloud.png']);

%获取pmd玻璃面型高度差
[RMS_real,PV_real] = validation_ypd(Measured_Centroid_W, Measured_Centroid_W, "plane", 1, showpic_m); % workpiece plane
RMS_real
PV_real

%获取pmd玻璃面型与cmm三坐标残差以及将变换到pmd坐标系下三坐标数据存出来
[RMS, PV,measured_centroid,outRes_centroid] = get_match_rms_glass_first(data_cmm,markPoints_cmm,Measured_Centroid_W, ...
    Measured_Centroid_We,coefficients_zer,Delta_Z,mark_Centroid_W1,CCD_Centroid_W1_ds, folderPath_PMD_template, ...
    showpic_m,0,markpoints_pmd_match);%markerPoints_cmm是在data_cmm01这个数据里的标志点，mark_Centroid_W1是在像素转世界坐标系的坐标
RMS
PV

fprintf('====================== 模板建立结束 ======================\n');

