% DLLmian_data_tform.m （修复horzcat维度不一致错误）
clear; close all; clc;

%% 1. 基础配置
%% ini配置文件读取
config = readINIwithArray('TemplateConfig.ini');
% load模板名：
template_name = config.transformCMM.template_name;

% 数据路径:
xls_path = config.transformCMM.xls_path;%pmd数据文件路径
xls_path= strcat(xls_path, '\');
xls_name=config.transformCMM.xls_name;%mat数据文件名
xls_path = fullfile(xls_path, xls_name); % pmd模板数据文件路径完整路径

mat_path = config.transformCMM.mat_path;%mat数据文件路径
mat_path= strcat(mat_path, '\');
mat_path = fullfile(mat_path, template_name); 
if ~exist(mat_path, 'dir')
    mkdir(mat_path);
    fprintf('yes 成功创建文件夹：%s\n', mat_path);
else
    fprintf(' !  文件夹已存在：%s\n', mat_path);
end
mat_name=config.transformCMM.mat_name;%mat数据文件名
mat_save_path=fullfile(mat_path, mat_name);

TARGET_CORE_PREFIXES =strsplit(config.transformCMM.target_core_prefixes,',') ;
TARGET_MARK_PREFIX = strsplit(config.transformCMM.target_mark_prefixe,',') ;
TARGET_CENTRAL_PREFIX = strsplit(config.transformCMM.target_central_prefixe,',') ;

target_col=config.transformCMM.target_col_indices;
target_Cells = strsplit(target_col, ';'); % 按逗号拆分
target_col_indices = [];
for i = 1:length(target_Cells)
    coord = str2num(strtrim(target_Cells{i}));
    if ~isempty(coord)
        target_col_indices = [target_col_indices, coord];
    end
end
mark_indices = [1, 2, 4];

% xls_path = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2026\0116\WL后-9#+密集测点.xls';
% mat_save_path = 'E:\01work\01project\250905_glass_surface\02picture\03XingMing\04cmm_data\2026\0116\cmm_measure\data_cmm_zd9.mat';
% TARGET_CORE_PREFIXES = {'A','MP', 'CP'};%'PT',
% TARGET_MARK_PREFIX = {'A'};
% TARGET_CENTRAL_PREFIX = {'CT'};
% mark_indices = [1, 2, 4];

%% 2. 调用独立函数读取+解析XML
[xml_content, ~] = read_xml_file(xls_path);
all_rows_data = parse_xml_content(xml_content);

%% 3. 筛选目标点
core_points = struct('name', {}, 'X', {}, 'Y', {}, 'Z', {});
a_points = struct('name', {}, 'X', {}, 'Y', {}, 'Z', {});
central_points = struct('name', {}, 'X', {}, 'Y', {}, 'Z', {});
current_point = struct('name', '', 'type', '', 'xyz', struct('X', NaN, 'Y', NaN, 'Z', NaN));


for row_idx = 1:length(all_rows_data)
    row_cells = all_rows_data{row_idx};
    num_cells = length(row_cells);
    
    % 跳过空行
    if num_cells == 0 || all(cellfun(@isempty, row_cells))
        continue;
    end

    % 识别点名称行
    if num_cells >= 1 && num_cells <= 2
        % 处理上一个未完成的点
        if ~isempty(current_point.name) && any(isnan([current_point.xyz.X, current_point.xyz.Y, current_point.xyz.Z]))
            missing_coords = {};
            if isnan(current_point.xyz.X), missing_coords{end+1} = 'X'; end
            if isnan(current_point.xyz.Y), missing_coords{end+1} = 'Y'; end
            if isnan(current_point.xyz.Z), missing_coords{end+1} = 'Z'; end
            fprintf('⚠️  点%s缺%s，跳过\n', current_point.name, strjoin(missing_coords, '/'));
        end

        % 匹配目标点
        point_name = '';
        point_type = '';
        for cell_idx = 1:num_cells
            cell_content = row_cells{cell_idx};
            if isempty(cell_content)
                continue;
            end
            cell_upper = upper(cell_content);

            % 匹配A点
            if startsWith(cell_upper, upper(TARGET_MARK_PREFIX)) && length(cell_upper) > length(TARGET_MARK_PREFIX)
                point_name = cell_content;
                point_type = 'mark_source';
                break;
            end

            % 匹配中心球面点
            if startsWith(cell_upper, upper(TARGET_CENTRAL_PREFIX)) && length(cell_upper) > length(TARGET_CENTRAL_PREFIX)
                point_name = cell_content;
                point_type = 'central_source';
                break;
            end

            % 匹配核心点
            for p_idx = 1:length(TARGET_CORE_PREFIXES)
                core_prefix = TARGET_CORE_PREFIXES{p_idx};
                if startsWith(cell_upper, upper(core_prefix)) && length(cell_upper) > length(core_prefix)
                    point_name = cell_content;
                    point_type = 'core';
                    break;
                end
            end
            if ~isempty(point_name)
                break;
            end
        end

        % 更新当前点
        if ~isempty(point_name)
            current_point.name = point_name;
            current_point.type = point_type;
            current_point.xyz = struct('X', NaN, 'Y', NaN, 'Z', NaN);
%             fprintf('\n������ 行%d：找到%s点 → %s\n', row_idx, point_type, point_name);
        end
        continue;
    end

    % 识别坐标行
    if ~isempty(current_point.name) && num_cells >= 1
        coord_label = upper(row_cells{1});
        if ~ismember(coord_label, {'X', 'Y', 'Z'})
            continue;
        end

        %target_col_indices = [3, 2, 4];

      
     
        value_found = false;

        for col_idx = target_col_indices
            if col_idx > num_cells
                fprintf('   行%d：%s的第%d列不存在，跳过\n', row_idx, coord_label, col_idx);
                continue;
            end

            cell_val_str = row_cells{col_idx};
            if isempty(cell_val_str)
                continue;
            end

            val = str2double(cell_val_str);
            if ~isnan(val)
                current_point.xyz.(coord_label) = val;
                % 确定列类型
                if col_idx == 3
                    col_type = '实际值';
                elseif col_idx == 2
                    col_type = '理论值';
                else
                    col_type = '备用列';
                end
%                   fprintf('   ✅ 行%d：%s（%s，第%d列）= %.4f\n', row_idx, coord_label, col_type, col_idx, val);
                    value_found = true;
                break;
            else
                fprintf('   ⚠️  行%d：%s的第%d列值「%s」无效，尝试下一列\n', row_idx, coord_label, col_idx, cell_val_str);
            end
        end
    end

    % 坐标完整则存入
    if ~isempty(current_point.name)
        xyz_vals = [current_point.xyz.X, current_point.xyz.Y, current_point.xyz.Z];
        if all(~isnan(xyz_vals))
            % 正确创建struct（续行+无隐藏字符）
            new_point = struct(...
                'name', current_point.name, ...
                'X', current_point.xyz.X, ...
                'Y', current_point.xyz.Y, ...
                'Z', current_point.xyz.Z ...
            );

            if strcmp(current_point.type, 'core')
                core_points(end+1) = new_point;
%                 fprintf('✅ 核心点%s存入（累计%d个）\n', new_point.name, length(core_points));
            elseif strcmp(current_point.type, 'mark_source')
                a_points(end+1) = new_point;
%                 fprintf('✅ A点%s存入（累计%d个）\n', new_point.name, length(a_points));
                core_points(end+1) = new_point;
%                 fprintf('✅ 核心点%s存入（累计%d个）\n', new_point.name, length(core_points));
            elseif strcmp(current_point.type, 'central_source')
                central_points(end+1) = new_point;
%                 fprintf('✅ 中心点%s存入（累计%d个）\n', new_point.name, length(central_points));
            end

            % 重置当前点
            current_point = struct('name', '', 'type', '', 'xyz', struct('X', NaN, 'Y', NaN, 'Z', NaN));
        end
    end
end


% 处理最后一个未完成的点
if ~isempty(current_point.name) && any(isnan([current_point.xyz.X, current_point.xyz.Y, current_point.xyz.Z]))
    missing_coords = {};
    if isnan(current_point.xyz.X), missing_coords{end+1} = 'X'; end
    if isnan(current_point.xyz.Y), missing_coords{end+1} = 'Y'; end
    if isnan(current_point.xyz.Z), missing_coords{end+1} = 'Z'; end
    fprintf('\n⚠️  最后一个点%s缺%s，未存入\n', current_point.name, strjoin(missing_coords, '/'));
end

%% 4. 提取Mark点+打印结果（核心修复：repmat生成行向量）
% 修复：repmat('=', 1, 60) → 生成1×60行向量，与'\n'（1×1）维度一致
fprintf(['\n', repmat('=', 1, 60), '\n']);  % 现在都是行向量，可正常拼接
fprintf('������ 最终筛选结果\n');
fprintf([repmat('=', 1, 60), '\n']);  % 同样修复

% 验证A点数量
% if length(a_points) < 4
%     error('❌ A点仅%d个，需至少4个才能提取Mark点！', length(a_points));
% end
fprintf('A点总数（完整XYZ）：%d 个\n', length(a_points));
a_names = {a_points.name};
fprintf('A点名称列表：%s\n', strjoin(a_names, ', '));

% 验证中心点数量
fprintf('中心点总数（完整XYZ）：%d 个\n', length(central_points));
if length(central_points) > 0
    central_names = {central_points.name};
    if length(central_names) > 3
        central_names_str = sprintf('%s, %s, %s, ...', central_names{1}, central_names{2}, central_names{3});
    else
        central_names_str = strjoin(central_names, ', ');
    end
    fprintf('中心点名称示例：%s\n', central_names_str);
end

% 验证核心点数量
fprintf('核心点总数（完整XYZ）：%d 个\n', length(core_points));
if length(core_points) > 0
    core_names = {core_points.name};
    if length(core_names) > 3
        core_names_str = sprintf('%s, %s, %s, ...', core_names{1}, core_names{2}, core_names{3});
    else
        core_names_str = strjoin(core_names, ', ');
    end
    fprintf('核心点名称示例：%s\n', core_names_str);
end

% 提取Mark点
if length(a_points) > 3
    mark_points = a_points(mark_indices);
    mark_xyz = [mark_points.X; mark_points.Y; mark_points.Z]';  % 3×3矩阵
    mark_names = {mark_points.name};
else
    mark_xyz = [];
    mark_names = {};
    mark_points = [];
end

% 打印Mark点信息
fprintf(['\n������ Mark点信息（A点第1、2、4个）：\n']);
for i = 1:length(mark_points)
    fprintf('   Mark%d：%s → X=%.4f, Y=%.4f, Z=%.4f\n', ...
        i, mark_names{i}, mark_xyz(i,1), mark_xyz(i,2), mark_xyz(i,3));
end

%% 5. 保存MAT文件（同样修复repmat）
fprintf(['\n', repmat('=', 1, 60), '\n']);
fprintf('������ 保存MAT文件\n');
fprintf([repmat('=', 1, 60), '\n']);

% 重组核心点数据
if length(core_points) > 0
    core_xyz = [cell2mat({core_points.X})', cell2mat({core_points.Y})', cell2mat({core_points.Z})'];
    core_names = {core_points.name};
    core_ids = 1:length(core_points);
else
    core_xyz = [];
    core_names = {};
    core_ids = [];
end

% 重组中心点数据
if length(central_points) > 0
    central_xyz = [cell2mat({central_points.X})', cell2mat({central_points.Y})', cell2mat({central_points.Z})'];
    central_names = {central_points.name};
    central_ids = 1:length(central_points);
else
    central_xyz = [];
    central_names = {};
    central_ids = [];
end


% 保存MAT
data_cmm = core_xyz;
core_point_names = core_names;
core_point_ids = core_ids;
markPoints_cmm = mark_xyz;
markpoint_names = mark_names;
centralPoints_cmm = central_xyz;
central_point_names = central_names;
central_point_ids = central_ids;
total_a_points_actual = length(a_points);
total_core_points_actual = length(core_points);


save(mat_save_path, ...
    'data_cmm', 'core_point_names', 'core_point_ids', ...
    'markPoints_cmm', 'markpoint_names', ...
    'centralPoints_cmm', 'central_point_names', ...
    'total_a_points_actual', 'total_core_points_actual', ...
    '-v7.3');

% 验证保存结果
if exist(mat_save_path, 'file')
    file_info = dir(mat_save_path);
    file_size_kb = file_info.bytes / 1024;
    fprintf('✅ MAT文件保存成功！\n');
    fprintf('文件路径：%s\n', mat_save_path);
    fprintf('文件大小：%.2f KB\n', file_size_kb);
else
    error('❌ MAT文件保存失败，请检查路径权限！');
end