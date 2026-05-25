%% SCOTS+STEREO
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 本代码使用单目偏折术实现平面镜面物体平面度测量。为了提高计算速度，推荐使用并行。
%
% Author: PeideYang, TingChen, xiangchaoZhang, yunuoChen, weiLang
% 202410 / Version 1.0
%
% Institution: Shanghai Engineering Research Center 
%              of Ultra-Precision Optical Manufacturing, 
%              School of Information Science and Technology, 
%              Fudan University
%
% Ref. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



clear; clf;close all;clc; %环境清理组合命令
if isdeployed
    % 编译为EXE时的路径获取
    [exePath, ~] = system('echo %cd%');  % Windows系统
    % 对于Linux/Mac，请使用：[exePath, ~] = system('pwd');
    %exePath = strtrim(exePath);  % 去除多余空格和换行
else
    % MATLAB调试环境路径
    exePath = fileparts(mfilename('fullpath'));
end

%% ini配置文件读取
config = readINIwithArray('TemplateConfig.ini'); 

% load模板名：
template_name = config.singleMeasure.template_name;


% savePMD数据路径:
folderPath_PMD = config.singleMeasure.pmd_path;%pmd数据文件路径
folderPath_PMD= strcat(folderPath_PMD, '\');
folderPath_PMD = fullfile(folderPath_PMD, template_name); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD, 'dir')
    mkdir(folderPath_PMD);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD);
end
% save模板数据
folderPath_PMD_template = fullfile(folderPath_PMD, 'single_template_data'); % pmd模板数据文件路径完整路径
if ~exist(folderPath_PMD_template, 'dir')
    mkdir(folderPath_PMD_template);
    fprintf('yes 成功创建文件夹：%s\n', folderPath_PMD_template);
else
    fprintf(' !  文件夹已存在：%s\n', folderPath_PMD_template);
end
folderPath_PMD_template= strcat(folderPath_PMD_template, '\');
% save检测数据
pmd_name=config.singleMeasure.pmd_name;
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


% loadPMD图像路径:
folderPath_pics= config.singleMeasure.fringe_path;%pmd条纹图文件路径
folderPath_pics= strcat(folderPath_pics, '\');
pics_path_C1 =strcat(folderPath_pics,'pic1', '\'); % 相机1相位图片位置

% loadPMD三个mark点，并存到模板文件夹下:
pmdMark=config.singleMeasure.pmd_mark;
pmdMarkCells = strsplit(pmdMark, ';'); % 按分号拆分
markPoints_pmd = [];
for i = 1:length(pmdMarkCells)
    coord = str2num(strtrim(pmdMarkCells{i}));
    if ~isempty(coord)
        markPoints_pmd = [markPoints_pmd; coord];
    end
end
save([folderPath_PMD_template,'markpoints_pmd.mat'],'markPoints_pmd');


% load相机标定结果，并存到模板文件夹下:
folderPath_calib = config.singleMeasure.calibration_path;%标定文件路径
folderPath_calib= strcat(folderPath_calib, '\');
fileName_calib = config.singleMeasure.calibration_name;%标定文件名
fullPath_calib=strcat(folderPath_calib, fileName_calib);
load(fullPath_calib,...
    'insParamC1','insParamScreen','kc_left', ...
    'extParamC1', 'extParamScreen', ...
    'extParamC1_optimised','extParamScreen_optimised', ...
    'Camera_Center_W1');
fileName_calib='Parameter_BA_SCMC1_Single.mat';
save([folderPath_PMD_template,fileName_calib], ...
    'insParamC1','insParamScreen','kc_left', ...
    'extParamC1', 'extParamScreen', ...
    'extParamC1_optimised','extParamScreen_optimised', ...
    'Camera_Center_W1');

% load相关参数
Max_itr = config.singleMeasure.max_itr;%scots迭代次数
show_pics = config.singleMeasure.show_pics;%是否显示过程图


%% 参数设置
% 是否使用平面数据来验证标定精度:1013
Verify_sys_calib_accuracy = 0;
% % load相机标定结果:
%  folderPath = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\01calibration_data\2026\single\';
%  fileName = 'danmu_Parameter_BA_SCMC2.mat';
% 
% fullPath = strcat(folderPath, '\', fileName);  % 组合成完整路径
% 
% load(fullPath,...
%     'insParamC1','insParamScreen','kc_left', ...
%     'extParamC1', 'extParamScreen', ...
%     'extParamC1_optimised','extParamScreen_optimised', ...
%     'Camera_Center_W1');
% mpoints=[841,2364;2887,2317;1788,602];%第2块玻璃
% 相位设置:
%  pics_path_C1 = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\03glass_data\2026\0127\兴民2026 0127\四\fringes\pic1\'; % 相机1相位图片位置
% Display_phase_results = 1;  % 是否展示相位结果
Display_phase_results = show_pics;  % 是否展示相位结果
n_steps = 4; % 相移数
mask_th = 13; %3 % mask的阈值 
fringe_freqs = [20,24,25]; % 条纹频率组合
pics_format = 'bmp'; %图片格式
unwrap_method = '3frequency'; %解包方法
% 双目采样率设置：
sampleDist1 = 6; % 相机1采样率：尽量保证点数在1万 
sampleDist3 = 1; % SCOTS采样率
% Display_polyfit_results = 1; % 是否展示双目曲面拟合结果
Display_polyfit_results = show_pics; % 是否展示双目曲面拟合结果
PCFiltering = 1; % 点云滤波
% % 系统参数（默认c1为left主相机）：
RowLeftC = 4096; % 左相机行数
ColumnLeftC =3000 ; % 左相机列数
% RowLeftC = 2048; % 左相机行数
% ColumnLeftC =2048 ; % 左相机列数

sumRow_screen = 2160; % 屏幕行像素数
sizeRow_screen = 1214.235;%680.4; % 屏幕行物理尺寸(mm)   
sumColumn_screen = 3840;% 屏幕列像素数
sizeColumn_screen = 2158.848;%1209.6; % 屏幕列物理尺寸(mm) 
% sumRow_screen=1668;         % 屏幕像素数
% sumColumn_screen=2224;
% sizeRow_screen=174.1;     % 屏幕行物理尺寸(mm)
% sizeColumn_screen=250.6;  % 屏幕列物理尺寸(mm)
% SCOTS参数：
Reconstruction_method = 'Modal'; % SCOTS重构方法Modal\Zonal
% Max_itr = 15; % 最大SCOTS迭代轮次
% 储存实验结果：
% save_folderPath = ''; % 默认存在当前文件路径

%% BEGIN!
% seeimg = imread([pics_path_C1,'h_20_1.bmp']);
% figure;imagesc(seeimg);
% seeimg2 = imread('m2.bmp');
% figure;imagesc(seeimg2);
%% 计算相位结果

msk = zeros(RowLeftC,ColumnLeftC);
%msk(700:1000,950:1300)=1;%小
%msk(400:1200,500:1800)=1;%大
if show_pics
figure;imagesc(msk);
end
% 
% pics_path_C1 = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\03glass_data\2026\0120\glass10\fringes1\pic1\'; % 相机1相位图片位置
% [unwrap_h_c1_masked, unwrap_v_c1_masked, unwrap_h_c1, unwrap_v_c1, mask_C1]=get_masked_phase(pics_path_C1, pics_format, fringe_freqs, unwrap_method, n_steps,0,msk, mask_th,show_pics);
% pics_path_C5 = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\03glass_data\2026\0120\glass10\fringes5\pic1\'; % 相机1相位图片位置
% [unwrap_h_c5_masked, unwrap_v_c5_masked, unwrap_h_c5, unwrap_v_c5, mask_C5]=get_masked_phase(pics_path_C5, pics_format, fringe_freqs, unwrap_method, n_steps,0,msk, mask_th,show_pics);
% 


% msk = zeros(2673,2274);


% 创建进度条（只会弹1次）
tic;disp("开始测量！")

hbar = waitbar(0, '正在处理，请稍候...'); 

% 点点相位
% load('unwrapped_phase.mat')
% unwrap_h_c1_masked_spots = unwrapped_phase_x;
% unwrap_v_c1_masked_spots = unwrapped_phase_y;
% 直接解相位
[unwrap_h_c1_masked, unwrap_v_c1_masked, unwrap_h_c1, unwrap_v_c1, mask_C1]=get_masked_phase(pics_path_C1, pics_format, fringe_freqs, unwrap_method, n_steps,0,msk, mask_th,show_pics);
% (pics_path, pics_format, fringe_freqs, unwrap_method, n_steps, erode, th, mask)
% (pics_path, pics_format, fringe_freqs, unwrap_method, n_steps, th)
%% 点点得到的相位对比
% lossh = unwrap_h_c1_masked_spots - unwrap_h_c1_masked;
% lossv = unwrap_v_c1_masked_spots - unwrap_v_c1_masked;
% figure;imagesc(lossh);colormap jet ;colorbar;title('diffh');
% figure;imagesc(lossv);colormap jet ;colorbar;title('diffv');
% unwrap_h_c1_masked=unwrap_h_c1_masked_spots;
% unwrap_v_c1_masked=unwrap_v_c1_masked_spots;


if Display_phase_results
    figure;title("原始相位图");
    subplot(221);imagesc(unwrap_h_c1);title("unwrap_h_c1");xlabel("x");ylabel("y");
    subplot(222);imagesc(unwrap_v_c1);title("unwrap_v_c1");xlabel("x");ylabel("y");
    figure;title("Mask")
    subplot(121);imagesc(mask_C1);title("mask_C1");
    figure;title('加了mask后的相位图');
    subplot(221);imagesc(unwrap_h_c1_masked);title("unwrap_h_c1");xlabel("x");ylabel("y");
    subplot(222);imagesc(unwrap_v_c1_masked);title("unwrap_v_c1");xlabel("x");ylabel("y");
end
Phase_Time = toc;disp(['解相位运行时间：', num2str(Phase_Time), '秒']);

% y0 = 201.718;
% x0 = 1092.62;
% [H_crop, W_crop] = size(unwrap_h_c1_masked);
% 
% % 还原水平相位
% unwrap_h_c1_restore = NaN([ColumnLeftC,RowLeftC]);
% unwrap_h_c1_restore(y0:y0+H_crop-1, x0:x0+W_crop-1) = unwrap_h_c1_masked;
% 
% % 还原垂直相位
% unwrap_v_c1_restore = NaN([ColumnLeftC,RowLeftC]);
% unwrap_v_c1_restore(y0:y0+H_crop-1, x0:x0+W_crop-1) = unwrap_v_c1_masked;
% 
% % 显示还原结果
% if Display_phase_results
%     figure;title('还原到原图坐标系的相位图');
%     subplot(221);imagesc(unwrap_h_c1_restore);title("还原后 unwrap_h_c1_masked");xlabel("x");ylabel("y");
%     subplot(222);imagesc(unwrap_v_c1_restore);title("还原后 unwrap_v_c1_masked");xlabel("x");ylabel("y");
% end


%% 计算系统参数并将标定结果转换二维转三维
waitbar(0.2, hbar);  % 20%
tic;

% 使用深度优化的参数可能会更差,但大多数时候会更好
extParamC1 = extParamC1_optimised;
extParamScreen = extParamScreen_optimised;
% 相机光心
Camera_Center_W1 = get_CameraCenterWorld(extParamC1(:,1:3), extParamC1(:,4));
% 向三维转换并采样：一般主相机采样率高，副相机采样率低或不采样
[CCD1_Centroid_2d_ds,corrScreenPixel2d_C1,CCD_Centroid_W1_ds,Screen_Centroid_W_C1_ds]=get_2Dto3D_sampling_ypd(unwrap_v_c1_masked, unwrap_h_c1_masked, sumColumn_screen, sumRow_screen, fringe_freqs(3), insParamC1, extParamC1, insParamScreen, extParamScreen, kc_left, RowLeftC, ColumnLeftC, sampleDist1);
trans_coordinates_Time = toc;disp(['坐标变换运行时间：', num2str(trans_coordinates_Time), '秒']);

%% mark点转世界坐标
markerPoints2d=markPoints_pmd;
markerPoints2d=[markerPoints2d-1,ones(size(markerPoints2d,1),1)];
mark_Centroid_W1=ConvertPixel2WorldSystem(markerPoints2d',inv(insParamC1),extParamC1,0)';

%% 去除所有输入的Nan，以加快运算速度
% 把Nan值去掉，一定要确保顺序对应，去nan自动会保证，只要确保点数相同就行
CCD_Centroid_W1_ds = CCD_Centroid_W1_ds(~any(isnan(CCD_Centroid_W1_ds), 2), :);
Screen_Centroid_W_C1_ds = Screen_Centroid_W_C1_ds(~any(isnan(Screen_Centroid_W_C1_ds), 2), :);
assert(isequal(isnan(CCD_Centroid_W1_ds), isnan(Screen_Centroid_W_C1_ds)), "对应关系错误");
%% 双目拟合曲面然后求交点 :一般双目曲面和GT也就差个200-300um 
tic;
waitbar(0.4, hbar);  % 40%
%     计算相机与理想平面的交点，只需要保证高度可调即可
    % 使用虚拟平面作为X,Y的结果
    IncidenceVec_C1_used = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1_ds); % 计算入射光向量

     IncidenceVec_C1_mark = get_IncidenceVec_ypd(Camera_Center_W1, mark_Centroid_W1); % 计算入射光向量
    % 理想平面参数

    b=0.0; % 偏移量

    Virtual_plane_coefficients = [0,0,1,-b]; % z=0平面方程
    normal_Virtual_plane = [0,0,1]; %z=0平面方程法线

    % 入射光线向量和理想平面交点
    t = (-(Virtual_plane_coefficients(4)+Virtual_plane_coefficients(1)*Camera_Center_W1(1)+Virtual_plane_coefficients(2)*Camera_Center_W1(2)+Virtual_plane_coefficients(3)*Camera_Center_W1(3)))./...
    (Virtual_plane_coefficients(1)*IncidenceVec_C1_used(:,1)+Virtual_plane_coefficients(2)*IncidenceVec_C1_used(:,2)+Virtual_plane_coefficients(3)*IncidenceVec_C1_used(:,3));
    intersection_points_Virtual_plane = Camera_Center_W1 + t .* IncidenceVec_C1_used;%得到平面的交点

    X = intersection_points_Virtual_plane(:,1);
    Y = intersection_points_Virtual_plane(:,2);
    Z = intersection_points_Virtual_plane(:,3);


    %% mark点相交
      tm = (-(Virtual_plane_coefficients(4)+Virtual_plane_coefficients(1)*Camera_Center_W1(1)+Virtual_plane_coefficients(2)*Camera_Center_W1(2)+Virtual_plane_coefficients(3)*Camera_Center_W1(3)))./...
    (Virtual_plane_coefficients(1)*IncidenceVec_C1_mark(:,1)+Virtual_plane_coefficients(2)*IncidenceVec_C1_mark(:,2)+Virtual_plane_coefficients(3)*IncidenceVec_C1_mark(:,3));

    X_m = Camera_Center_W1(1) + tm .*IncidenceVec_C1_mark(:,1);%得到平面的交点
    Y_m = Camera_Center_W1(2) + tm .*IncidenceVec_C1_mark(:,2);%得到平面的交点
    Z_m = Camera_Center_W1(3) + tm .*IncidenceVec_C1_mark(:,3);%得到平面的交点
    
    markpoints_pmd_match = [X_m, Y_m, Z_m];
    save([folderPath_PMD_template,'markpoints_pmd_match.mat'],'markpoints_pmd_match'); 
%%
if Display_polyfit_results
    figure;title("POLY拟合的双目曲面");
    scatter3(X, Y, Z, 5, Z, 'filled');
    xlabel('X');    ylabel('Y');    zlabel('Z');colorbar;
    
    figure;title("mark点");
    scatter3(intersection_points_Virtual_plane(:,1), intersection_points_Virtual_plane(:,2), intersection_points_Virtual_plane(:,3), 5, intersection_points_Virtual_plane(:,3), 'filled');
    hold on;
    scatter3(X_m, Y_m, Z_m, 'filled', 'MarkerFaceColor', 'r');  % 第二个点为蓝色
    xlabel('X');    ylabel('Y');    zlabel('Z');colorbar;

end

% 删NAN并保存
rows_with_nan_x = any(isnan(X), 2);
rows_with_nan_y = any(isnan(Y), 2);
rows_with_nan_z = any(isnan(Z), 2);
X_cleaned = X(~rows_with_nan_x, :);
Y_cleaned = Y(~rows_with_nan_x, :);
Z_cleaned = Z(~rows_with_nan_x, :);
Screen_Centroid_W_C1_ds = Screen_Centroid_W_C1_ds(~rows_with_nan_x, :);
IncidenceVec_C1_used = IncidenceVec_C1_used(~rows_with_nan_x, :);
assert(all(size(X)==size(Y)) && all(size(X)==size(Z)),"删除nan时发生了错误");
Polyfit_Time = toc;disp(['曲面拟合运行时间: ',num2str(Polyfit_Time),'秒']);
%% SCOTS迭代
waitbar(0.6, hbar);  % 60%
% tic;
Measured_Centroid_W = [X, Y, Z];% 这个参数是用名义面形平面  

% 采样求面形
baseheight = mean(Measured_Centroid_W(:,3));
[Measured_Centroid_W, Gradient, zernikCoef, normalFactor, ~] = SCOTS_ypd(Measured_Centroid_W, CCD_Centroid_W1_ds, Screen_Centroid_W_C1_ds, IncidenceVec_C1_used, Max_itr, baseheight,show_pics);

SCOTS_Time = toc;disp(['SCOTS运行时间: ',num2str(SCOTS_Time),'秒']);
% msgbox(['总运行时间（秒）: ',num2str(Phase_Time + trans_coordinates_Time + Polyfit_Time + SCOTS_Time)],"时间");
waitbar(0.9, hbar);  % 90%
%% 画图最终结果图并保存测量结果
figure;
scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3), 5, Measured_Centroid_W(:,3), 'filled');
xlabel('X');    ylabel('Y');    zlabel('Z');title('3D Point Cloud without correction');colorbar;
hold on ;
scatter3(X_m(:,1),Y_m(:,1),Z_m(:,1), 'filled');

% save("E:\01work\01project\250905_glass_surface\05data\01XingMing\glass04\单目\4-1dianyun.mat","Measured_Centroid_W",'-mat') 
save([folderPath_PMD_measure,'Measured_Centroid_W_Single.mat'],'Measured_Centroid_W'); 

[rms,pv]=validation_ypd(Measured_Centroid_W,1,'plane',1,show_pics);
rms
pv
waitbar(1, hbar);  % 100%
% 关闭进度条
close(hbar);