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


% loadPMD图像路径:
folderPath_pics= 'E:\01work\01project\250905_glass_surface\05data\01XingMing\ME1back\single_measure_data';%pmd条纹图文件根路径
%批量数据获取
% 获取根文件夹下的所有子文件夹（排除.和..）
disp(['开始遍历根文件夹：', folderPath_pics]);
root_dir = dir(folderPath_pics);
% 筛选出子文件夹（isdir为true，且排除.和..）
subfolders = root_dir([root_dir.isdir] & ~strcmp({root_dir.name}, '.') & ~strcmp({root_dir.name}, '..'));


img_ext = {'.mat'}; 
for folder_idx = 1:length(subfolders)
    % 1 获取当前子文件夹的完整路径和名称
    subfolder_name = subfolders(folder_idx).name;
    subfolder_path = fullfile(folderPath_pics, subfolder_name);
    disp(['======== 处理子文件夹：', subfolder_name, ' ========']);
 
    % 2 处理子文件夹内数据
    img_files=[];
    
    infile=1;%每个数据分别放在文件夹里，套了个文件夹壳

    if infile
        root_dir_in = dir(subfolder_path);
        subfolders_in = root_dir_in([root_dir_in.isdir] & ~strcmp({root_dir_in.name}, '.') & ~strcmp({root_dir_in.name}, '..'));

        for ext_idx = 1:length(subfolders_in)
                % 拼接图片搜索路径（如 'D:\glass_data\sub1\*.bmp'）
                subfolder_name_in = subfolders_in(ext_idx).name;
                subfolder_path_in = fullfile(subfolder_path, subfolder_name_in);
                img_search_path = fullfile(subfolder_path_in, ['*', img_ext{1}]);
                img_files = [img_files; dir(img_search_path)]; % 合并多格式
        end
    else
        for ext_idx = 1:length(img_ext)
                % 拼接图片搜索路径（如 'D:\glass_data\sub1\*.bmp'）
                img_search_path = fullfile(subfolder_path, ['*', img_ext{ext_idx}]);
                img_files = [img_files; dir(img_search_path)]; % 合并多格式
        end
    end

    img_names = {img_files.name};
    img_count = length(img_names);
    img_folders = {img_files.folder};

    %  初始化：先加载第一个文件，获取Measured_Centroid_W_det的维度（关键！保证所有文件维度一致）
    first_img_path = fullfile(img_folders{1}, img_names{1});
    load(first_img_path, 'Measured_Centroid_W');
    first_Measured = Measured_Centroid_W;
    [meas_row, meas_col] = size(first_Measured);
    Measured_dim = [meas_row, meas_col]; % 维度：[测点行数, 3列(X/Y/Z)]
    disp(['Measured_Centroid_W_det维度：', num2str(meas_row), '行(测点) × ', num2str(meas_col), '列(X/Y/Z)']);

    %  初始化存储矩阵
    all_Measured = zeros(img_count, meas_row, meas_col); % 三维矩阵：文件数×测点行数×3列
    all_coeffs = zeros(img_count, 36); % Zernike拟合1~36阶，故36列
    per_file_stats = struct('img_name', {}, 'max_val', {}, 'min_val', {}, 'range_val', {}, 'std_val', {}); % 每个文件的统计量

    Delta_Z_det=0;
    
    for valid_idx = 1:img_count
        img_name = img_names{valid_idx};
        img_folder=img_folders{valid_idx};
        img_path = fullfile(img_folder, img_name);
        
        load(img_path,'Measured_Centroid_W');
        Measured_Centroid_W_det=Measured_Centroid_W;

        % Zernike拟合（用当前文件的Measured_Centroid_W_det）
        coefficients_Z_det = ZernikeFit(Measured_Centroid_W_det(:,1),...
                                        Measured_Centroid_W_det(:,2),...
                                        Measured_Centroid_W_det(:,3)-Delta_Z_det,...
                                        1:36, 'NollOrder');
        all_Zernike_coeffs(valid_idx, :) = coefficients_Z_det; % 存储Zernike系数
        
        
        mark_z5= ZernikeSurface(first_Measured(:,1),first_Measured(:,2),coefficients_Z_det(1:36))+Delta_Z_det;%+Delta_Z，
        Measured_Centroid_W_det=[first_Measured(:,1), first_Measured(:,2), mark_z5];
        
        % 【核心修改】存储当前文件的Measured_Centroid_W_det到三维矩阵
        all_Measured(valid_idx, :, :) = Measured_Centroid_W_det;

    end

    %  【核心计算】对Measured_Centroid_W_det做【逐测点+逐坐标】的求和+均值
    Measured_sum = sum(all_Measured, 1);  % 按【文件数维度】求和，得到：1×测点行数×3列
    Measured_mean = mean(all_Measured, 1);% 按【文件数维度】求均值，得到：1×测点行数×3列（核心作差用）
    % 降维：1×M×3 → M×3（方便后续作差）
    Measured_sum = squeeze(Measured_sum);
    Measured_mean = squeeze(Measured_mean);



    % 遍历每个有效文件，计算「Measured-均值」的差值+统计量
%     valid_img_names = img_names(valid_idx); % 有效文件名称
    for img_idx = 1:img_count
        img_name = img_names{img_idx};
        current_Measured = squeeze(all_Measured(img_idx, :, :)); % 当前文件的N×3数据
        diff_Measured = current_Measured - Measured_mean;        % 逐测点+逐坐标作差（N×3）

        % 计算差值的全局统计量（所有测点+所有坐标的偏差）
        diff_flat = diff_Measured(:); % 展平为一维，方便求全局最值
        max_val = max(diff_flat);     % 差值最大值
        min_val = min(diff_flat);     % 差值最小值
        range_val = max_val - min_val;% 极差
        std_val = std(diff_flat);     % 标准差

        % 存储当前文件的统计量
        per_file_stats(img_idx).img_name = img_name;
        per_file_stats(img_idx).max_val = max_val;
        per_file_stats(img_idx).min_val = min_val;
        per_file_stats(img_idx).range_val = range_val;
        per_file_stats(img_idx).std_val = std_val;

        % 打印统计结果（可选，方便调试）
        disp(['    有效文件', num2str(img_idx), '：', img_name, ' | 差值最大：', num2str(round(max_val,6)), ...
              ' | 差值最小：', num2str(round(min_val,6)), ' | 极差：', num2str(round(range_val,6)), ...
              ' | 标准差：', num2str(round(std_val,6))]);
    end

    % 9. 将当前子文件夹的所有数据存入主结构体
    process_result(folder_idx).folder_name = subfolder_name;
    process_result(folder_idx).img_count = img_count;
    process_result(folder_idx).Measured_dim = Measured_dim;
    process_result(folder_idx).all_Measured = all_Measured;
    process_result(folder_idx).Measured_sum = Measured_sum;
    process_result(folder_idx).Measured_mean = Measured_mean;
    process_result(folder_idx).per_file_stats = per_file_stats;
    process_result(folder_idx).all_Zernike_coeffs = all_Zernike_coeffs;


    % 仅对Z坐标求
    Measured_sum_Z = sum(all_Measured(:,:,3), 1);
    Measured_mean_Z = mean(all_Measured(:,:,3), 1);
    Measured_sum_Z = squeeze(Measured_sum_Z);
    Measured_mean_Z = squeeze(Measured_mean_Z);

     for img_idx = 1:img_count
        img_name = img_names{img_idx};
        current_Measured = squeeze(all_Measured(img_idx, :, :)); % 当前文件的N×3数据
        diff_Measured = current_Measured(:,3) - Measured_mean(:,3);        % 逐测点+逐坐标作差（N×3）

        % 计算差值的全局统计量（所有测点+所有坐标的偏差）
        diff_flat = diff_Measured(:); % 展平为一维，方便求全局最值
        max_val = max(diff_flat);     % 差值最大值
        min_val = min(diff_flat);     % 差值最小值
        range_val = max_val - min_val;% 极差
        std_val = std(diff_flat);     % 标准差

        % 存储当前文件的统计量
        per_file_stats(img_idx).img_name = img_name;
        per_file_stats(img_idx).max_val = max_val;
        per_file_stats(img_idx).min_val = min_val;
        per_file_stats(img_idx).range_val = range_val;
        per_file_stats(img_idx).std_val = std_val;

        % 打印统计结果（可选，方便调试）
        disp(['    有效文件', num2str(img_idx), '：', img_name, ' | z向差值最大：', num2str(round(max_val,6)), ...
              ' | z向差值最小：', num2str(round(min_val,6)), ' | z向极差：', num2str(round(range_val,6)), ...
              ' | z向标准差：', num2str(round(std_val,6))]);

        figure;
        scatter3(Measured_mean(:,1), Measured_mean(:,2), Measured_mean(:,3),...
                'r', 'filled', 'DisplayName', '玻璃2-1');
        hold on;
        scatter3(current_Measured(:,1), current_Measured(:,2), current_Measured(:,3),...
                'g', 'filled', 'DisplayName', '玻璃2-2');
        legend('均值玻璃','检测玻璃');
        xlabel('X'); ylabel('Y'); zlabel('Z');
        title('pmd玻璃测量数据',img_idx);
        
        figure;
        scatter3(Measured_mean(:,1), Measured_mean(:,2), diff_Measured(:),...
                'r', 'filled', 'DisplayName', '玻璃2-1');
        title('pmd玻璃测量残差',img_idx);
    end

    disp(['======== 子文件夹 ', subfolder_name, ' 处理完成！========', char(10)]);
end

    disp('所有子文件夹处理完成！Measured_Centroid_W_det的求和/均值/统计已完成，数据存入process_result结构体！');

