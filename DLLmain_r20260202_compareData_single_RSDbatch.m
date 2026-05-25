%% SCOTS+STEREO
% 镜面面型测量 - 多子文件夹批量处理 - EXE专用稳定版
% 功能：自动容错 + 跳过空文件夹 + 输出CSV + 可开关绘图
clear; clf; close all; clc;

addpath("Matching_0902\")
addpath('.\Utils\');
addpath('.\SCOTS_Toolbox\');
addpath('.\Refrat_Reflect_ToolBox_1103\');
addpath('.\parfor_progressbar\');
addpath('.\Reconstruction\');
addpath('.\2022_WavefrontCompensator');
addpath('.\pointCloudRegister\')
addpath('.\The Whale Optimization Algorithm\')

%% ===================== 绘图开关 =====================
enable_plot = ~isdeployed; % EXE 用 false，MATLAB调试用 true
%% ===================================================
if isdeployed
    % 编译为EXE时的路径获取
    [exePath, ~] = system('echo %cd%');  % Windows系统
    % 对于Linux/Mac，请使用：[exePath, ~] = system('pwd');
    %exePath = strtrim(exePath);  % 去除多余空格和换行
else
    % MATLAB调试环境路径
    exePath = fileparts(mfilename('fullpath'));
end

h = waitbar(0, '正在处理，请稍候...');

%% ini配置文件读取
path_config = readINIwithArray('TemplateConfig.ini');
pmd_path = path_config.singleMeasure_RSD.pmd_path;
folderPath_pics= strcat(pmd_path, '\');


disp(['开始遍历根文件夹：', folderPath_pics]);
root_dir = dir(folderPath_pics);
subfolders = root_dir([root_dir.isdir] & ~strcmp({root_dir.name}, '.') & ~strcmp({root_dir.name}, '..'));

% ===================== 【防呆 1】没有任何子文件夹，直接结束 =====================
if isempty(subfolders)
    disp('❌ 未找到任何子文件夹，程序已安全退出！');
    return;
end

img_ext = {'.mat'}; 
time_str = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
save_csv_path = fullfile(folderPath_pics, ['重复性结果_', time_str, '.csv']);

waitbar(0.1, h);  % 10%

result_table = {};

for folder_idx = 1:length(subfolders)
    subfolder_name = subfolders(folder_idx).name;
    subfolder_path = fullfile(folderPath_pics, subfolder_name);
    
    disp(['======== 处理子文件夹：', subfolder_name, ' ========']);
 
    img_files = [];
    infile = 1;

    if infile
        root_dir_in = dir(subfolder_path);
        subfolders_in = root_dir_in([root_dir_in.isdir] & ~strcmp({root_dir_in.name}, '.') & ~strcmp({root_dir_in.name}, '..'));
        
        % ===================== 【防呆 2】子子文件夹为空，跳过 =====================
        if isempty(subfolders_in)
            disp('⚠️  该文件夹下无次级文件夹，跳过！');
            continue;
        end
        
        for ext_idx = 1:length(subfolders_in)
            subfolder_name_in = subfolders_in(ext_idx).name;
            subfolder_path_in = fullfile(subfolder_path, subfolder_name_in);
            img_search_path = fullfile(subfolder_path_in, ['*', img_ext{1}]);
            temp_files = dir(img_search_path);
            img_files = [img_files; temp_files];
        end
    else
        for ext_idx = 1:length(img_ext)
            img_search_path = fullfile(subfolder_path, ['*', img_ext{ext_idx}]);
            temp_files = dir(img_search_path);
            img_files = [img_files; temp_files];
        end
    end

    img_names = {img_files.name};
    img_count = length(img_names);
    
    % ===================== 【防呆 3】没有找到任何 mat 文件，跳过 =====================
    if img_count == 0
        disp('⚠️  未找到 .mat 文件，跳过该文件夹！');
        continue;
    end

    img_folders = {img_files.folder};
    first_img_path = fullfile(img_folders{1}, img_names{1});
    
    % ===================== 【防呆 4】第一个文件不存在/加载失败，跳过 =====================
    if ~exist(first_img_path, 'file')
        disp('❌ 第一个数据文件不存在，跳过该文件夹！');
        continue;
    end
    
    load(first_img_path, 'Measured_Centroid_W');
    first_Measured = Measured_Centroid_W;
    [meas_row, meas_col] = size(first_Measured);

    all_Measured = zeros(img_count, meas_row, meas_col);
    all_Zernike_coeffs = zeros(img_count, 36);
    Delta_Z_det = 0;
    
    for valid_idx = 1:img_count
        img_name = img_names{valid_idx};
        img_folder = img_folders{valid_idx};
        img_path = fullfile(img_folder, img_name);
        
        if exist(img_path, 'file')
            load(img_path, 'Measured_Centroid_W');
            Measured_Centroid_W_det = Measured_Centroid_W;

            coefficients_Z_det = ZernikeFit(Measured_Centroid_W_det(:,1),...
                                            Measured_Centroid_W_det(:,2),...
                                            Measured_Centroid_W_det(:,3)-Delta_Z_det,...
                                            1:36, 'NollOrder');
            all_Zernike_coeffs(valid_idx, :) = coefficients_Z_det;

            mark_z5 = ZernikeSurface(first_Measured(:,1),first_Measured(:,2),coefficients_Z_det(1:36)) + Delta_Z_det;
            Measured_Centroid_W_det = [first_Measured(:,1), first_Measured(:,2), mark_z5];

            all_Measured(valid_idx, :, :) = Measured_Centroid_W_det;
        end
    end
    


    Measured_mean = mean(all_Measured, 1);
    Measured_mean = squeeze(Measured_mean);

    for img_idx = 1:img_count
        img_name = img_names{img_idx};
        current_Measured = squeeze(all_Measured(img_idx, :, :));
        diff_Measured = current_Measured(:,3) - Measured_mean(:,3);

        diff_flat = diff_Measured(:);
        max_val = max(diff_flat);
        min_val = min(diff_flat);
        range_val = max_val - min_val;
        std_val = std(diff_flat);

        disp(['    文件', num2str(img_idx), '：', img_name, ...
              ' | 最大：', num2str(round(max_val,6)), ...
              ' | 最小：', num2str(round(min_val,6)), ...
              ' | 极差：', num2str(round(range_val,6)), ...
              ' | 标准差：', num2str(round(std_val,6))]);

        % 写入结果
        result_table{end+1, 1} = subfolder_name;
        result_table{end, 2} = img_name;
        result_table{end, 3} = max_val;
        result_table{end, 4} = min_val;
        result_table{end, 5} = range_val;
        result_table{end, 6} = std_val;
        
        % 绘图开关
        if enable_plot
            figure;
            scatter3(Measured_mean(:,1), Measured_mean(:,2), Measured_mean(:,3),'r','filled');
            hold on;
            scatter3(current_Measured(:,1), current_Measured(:,2), current_Measured(:,3),'g','filled');
            xlabel('X'); ylabel('Y'); zlabel('Z');
            title(sprintf('测量数据_%s_%d',subfolder_name,img_idx));
            
            figure;
            scatter3(Measured_mean(:,1), Measured_mean(:,2), diff_Measured(:),'r','filled');
            title(sprintf('测量残差_%s_%d',subfolder_name,img_idx));
        end
    end

    disp(['======== 子文件夹 ', subfolder_name, ' 处理完成！========', char(10)]);
end

waitbar(0.9, h);  % 90%

% ===================== 【防呆 5】没有任何有效数据，不生成空CSV =====================
if ~isempty(result_table)
    header = {'子文件夹名','文件名','Z向最大偏差','Z向最小偏差','Z向极差','Z向标准差'};
    writecell([header; result_table], save_csv_path);
    disp('✅ 所有任务完成！');
    disp(['✅ 统计结果已保存至：', save_csv_path]);
else
    disp('❌ 未处理到任何有效数据，未生成CSV文件！');
end

waitbar(1, h);
close(h);