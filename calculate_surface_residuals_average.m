function [residuals, stats] = calculate_surface_residuals_average(pts1, pts2, coeffs_zern, Delta_Z, calc_normal_residual, neighbor_type, neighbor_param)
% CALCULATE_SURFACE_RESIDUALS 计算三维面型点云残差（Z向/欧式/法向，基于Zernike规则采样邻域平均）
% 输入参数：
%   pts1: 参考面三维点云（N×3矩阵，X/Y/Z）- 离散实测点
%   pts2: 兼容旧接口（实际不再使用）
%   coeffs_zern: Zernike多项式系数（1×36向量）- 拟合面系数
%   Delta_Z: Z向偏移量（标量）- 拟合面高度补偿
%   calc_normal_residual: 是否计算法向残差（true/false）
%   neighbor_type: 邻域类型（'single'/'square'/'circle'）
%   neighbor_param: 邻域参数（步长+尺寸）：
%                  - square: [步长(mm), 半边长(mm)] 如 [1, 1] → 步长1mm，±1mm方形区域
%                  - circle: [步长(mm), 半径(mm)] 如 [1, 1] → 步长1mm，半径1mm圆形区域
%                  - single: 无需参数

% ====================== 1. 输入参数校验与预处理 ======================
if size(pts1, 2) ~= 3
    error('pts1必须是N×3的三维点云矩阵！');
end
if length(coeffs_zern) < 36
    error('coeffs_zern必须是至少36阶的Zernike系数向量！');
end

% 缺省参数设置
if nargin < 6 || isempty(neighbor_type)
    neighbor_type = 'single';
end
neighbor_type_lower = lower(neighbor_type);

% 邻域参数默认值（步长+尺寸分离）
if nargin < 7 || isempty(neighbor_param)
    switch neighbor_type_lower
        case 'square'
            neighbor_param = [1, 1]; % 默认步长1mm，半边长1mm
        case 'circle'
            neighbor_param = [1, 1]; % 默认步长1mm，半径1mm
        otherwise
            neighbor_param = [];
    end
end

% 邻域参数合法性校验
if ~isempty(neighbor_param)
    if length(neighbor_param) ~= 2
        error('邻域参数必须是[步长, 尺寸]二维向量！');
    end
    step_size = neighbor_param(1);    % 采样步长（mm）
    domain_size = neighbor_param(2);  % 半边长/半径（mm）
    if step_size <= 0 || domain_size <= 0
        error('步长和尺寸必须大于0！');
    end
end

n_pts = size(pts1, 1);
% 预计算参考点法向量（如果需要）- 修正：移除~，接收所有返回值
if calc_normal_residual
    [normals1, avg_curvature] = calculate_point_normals(pts1); % 低版本兼容
end

% % ====================== 2. 计算原始单点残差 ======================
% residuals = struct();
% % 2.1 原始Z向残差：当前点Z - Zernike面在该点的Z值（单点对比）
% z_fit_single = ZernikeSurface(pts1(:,1), pts1(:,2), coeffs_zern(1:36)) + Delta_Z;
% residuals.z_residual = pts1(:,3) - z_fit_single;
% 
% % 2.2 原始欧式距离残差：三维欧式距离（参考点 vs Zernike单点）
% pts1_single = pts1; % 参考点（Xi,Yi,Zi）
% pts2_fit_single = [pts1(:,1), pts1(:,2), z_fit_single]; % Zernike单点（Xi,Yi,Zfit）
% residuals.euclidean_residual = sqrt(sum((pts1_single - pts2_fit_single).^2, 2));
% 
% % 2.3 原始法向残差（可选）
% if calc_normal_residual
%     residuals.normal_residual = sum((pts1_single - pts2_fit_single) .* normals1, 2);
% end

% ====================== 3. 基于Zernike规则采样的邻域平均残差 ======================
% 3.1 Z向残差邻域平均
residuals.z_residual_smooth = calculate_neighbor_average(...
    pts1, coeffs_zern, Delta_Z, 'z', neighbor_type_lower, neighbor_param);

% 3.2 欧式距离残差邻域平均
residuals.euclidean_residual_smooth = calculate_neighbor_average(...
    pts1, coeffs_zern, Delta_Z, 'euclidean', neighbor_type_lower, neighbor_param);

% 3.3 法向残差邻域平均（可选）
if calc_normal_residual
    residuals.normal_residual_smooth = calculate_neighbor_average(...
        pts1, coeffs_zern, Delta_Z, 'normal', neighbor_type_lower, neighbor_param, normals1);
end

% ====================== 4. 计算统计指标 ======================
stats = struct();
% Z向残差统计
% stats.z_stats = calculate_residual_stats(residuals.z_residual);
stats.z_stats_smooth = calculate_residual_stats(residuals.z_residual_smooth);
% 欧式距离残差统计
% stats.euclidean_stats = calculate_residual_stats(residuals.euclidean_residual);
stats.euclidean_stats_smooth = calculate_residual_stats(residuals.euclidean_residual_smooth);
% 法向残差统计（可选）
if calc_normal_residual
%     stats.normal_stats = calculate_residual_stats(residuals.normal_residual);
    stats.normal_stats_smooth = calculate_residual_stats(residuals.normal_residual_smooth);
end

% ====================== 5. 输出统计结果 ======================
% fprintf('====================== 原始单点残差统计 ======================\n');
% fprintf('Z向残差 - PV: %.6f, RMS: %.6f, Max: %.6f, Min: %.6f\n', ...
%     stats.z_stats.PV, stats.z_stats.RMS, stats.z_stats.Max, stats.z_stats.Min);
% fprintf('欧式距离残差 - PV: %.6f, RMS: %.6f, Max: %.6f, Min: %.6f\n', ...
%     stats.euclidean_stats.PV, stats.euclidean_stats.RMS, stats.euclidean_stats.Max, stats.euclidean_stats.Min);
% if calc_normal_residual
%     fprintf('法向残差 - PV: %.6f, RMS: %.6f, Max: %.6f, Min: %.6f\n', ...
%         stats.normal_stats.PV, stats.normal_stats.RMS, stats.normal_stats.Max, stats.normal_stats.Min);
% end

fprintf('====================== 残差统计结果 ======================\n');
fprintf('邻域类型：%s，参数[步长, 尺寸](mm)：%s\n', neighbor_type, num2str(neighbor_param));

fprintf('Z向残差：\n');
fprintf('  PV（峰谷值）：%.6f\n', stats.z_stats_smooth.PV);
fprintf('  RMS（均方根）：%.6f\n', stats.z_stats_smooth.RMS);
fprintf('  Max（最大值）：%.6f\n', stats.z_stats_smooth.Max);
fprintf('  Min（最小值）：%.6f\n', stats.z_stats_smooth.Min);

fprintf('欧式距离残差：\n');
fprintf('  PV（峰谷值）：%.6f\n', stats.euclidean_stats_smooth.PV);
fprintf('  RMS（均方根）：%.6f\n', stats.euclidean_stats_smooth.RMS);
fprintf('  Max（最大值）：%.6f\n', stats.euclidean_stats_smooth.Max);
fprintf('  Min（最小值）：%.6f\n', stats.euclidean_stats_smooth.Min);

if calc_normal_residual
    fprintf('法向残差：\n');
    fprintf('  PV（峰谷值）：%.6f\n', stats.normal_stats_smooth.PV);
    fprintf('  RMS（均方根）：%.6f\n', stats.normal_stats_smooth.RMS);
    fprintf('  Max（最大值）：%.6f\n', stats.normal_stats_smooth.Max);
    fprintf('  Min（最小值）：%.6f\n', stats.normal_stats_smooth.Min);
end
fprintf('=========================================================\n');


end

% ====================== 子函数1：计算残差统计指标 ======================
function stats = calculate_residual_stats(residual)
residual = residual(~isnan(residual));
if isempty(residual)
    stats = struct('Max',NaN,'Min',NaN,'PV',NaN,'RMS',NaN);
else
    stats.Max = max(residual);
    stats.Min = min(residual);
    stats.PV = stats.Max - stats.Min;
    stats.RMS = rms(residual);
end
end

% ====================== 子函数2：计算点云法向量（兼容低版本MATLAB） ======================
function [normals, avg_curvature] = calculate_point_normals(pts)
% 修正：移除输出参数的~，完整定义返回值（低版本兼容）
n_pts = size(pts, 1);
normals = zeros(n_pts, 3);
avg_curvature = zeros(n_pts, 1); % 保留曲率输出，即使不用

% 精确版：基于SVD的法向量计算（兼容无点云工具箱）
k = 10; % 邻域点数
for i = 1:n_pts
    % 找k个最近邻点
    dists = sqrt(sum((pts - pts(i,:)).^2, 2));
    [~, idx] = sort(dists); % 这里的~在调用sort时可用（R2007b+），若仍报错可改为[sort_dists, idx] = sort(dists);
    neighbor_idx = idx(2:min(k+1, n_pts));
    neighbors = pts(neighbor_idx, :);
    
    % 中心化+SVD分解
    centroid = mean(neighbors, 1);
    neighbors_centered = neighbors - centroid;
    [U, S, V] = svd(neighbors_centered', 'econ');
    normal = V(:, end);
    
    % 方向统一（指向Z正方向）
    if dot(normal, [0,0,1]) < 0
        normal = -normal;
    end
    
    % 单位化
    normals(i,:) = normal / norm(normal);
    
    % 计算平均曲率（保留，兼容返回值）
    eigenvalues = diag(S).^2; % 特征值
    eigenvalues = eigenvalues / sum(eigenvalues); % 归一化
    avg_curvature(i) = (eigenvalues(2) + eigenvalues(3)) / 2;
end
end


% ====================== 子函数3：统一邻域平均计算（Z向/欧式/法向） ======================
function residual_smooth = calculate_neighbor_average(pts1, coeffs_zern, Delta_Z, residual_type, neighbor_type, neighbor_param, normals1)
n_pts = size(pts1, 1);
residual_smooth = zeros(n_pts, 1);

switch neighbor_type
    case 'single'
        % 单点模式：直接返回原始残差
        z_fit = ZernikeSurface(pts1(:,1), pts1(:,2), coeffs_zern(1:36)) + Delta_Z;
        pts2_fit = [pts1(:,1), pts1(:,2), z_fit];
        
        switch residual_type
            case 'z'
                residual_smooth = pts1(:,3) - z_fit;
            case 'euclidean'
                residual_smooth = sqrt(sum((pts1 - pts2_fit).^2, 2));
            case 'normal'
                residual_smooth = sum((pts1 - pts2_fit) .* normals1, 2);
        end
        
    case 'square'
        % 方形区域采样：步长+半边长
        step_size = neighbor_param(1);
        half_length = neighbor_param(2);
        
        % 生成方形采样网格偏移量
        x_offset = -half_length:step_size:half_length;
        y_offset = -half_length:step_size:half_length;
        [X_offset, Y_offset] = meshgrid(x_offset, y_offset);
        sample_offsets = [X_offset(:), Y_offset(:)];
        sample_offsets = unique(sample_offsets, 'rows'); % 去重
        
        for i = 1:n_pts
            % 1. 获取当前离散点的固定值
            Xi = pts1(i, 1);
            Yi = pts1(i, 2);
            Zi = pts1(i, 3);
            P = [Xi, Yi, Zi]; % 固定参考点（1×3）
            
            % 2. 生成采样点XY坐标
            sample_X = Xi + sample_offsets(:, 1);
            sample_Y = Yi + sample_offsets(:, 2);
            
            % 3. 计算Zernike采样点Z值 → 采样点Q（M×3）
            sample_Z_fit = ZernikeSurface_test(sample_X, sample_Y, coeffs_zern(1:36)) + Delta_Z;
            sample_Q = [sample_X, sample_Y, sample_Z_fit]; % M×3
            
            % 4. 计算所有采样点的残差
            sample_residual = [];
            switch residual_type
                case 'z'
                    % Z向残差：Zi - Zs（单个值 - 向量）
                    sample_residual = Zi - sample_Z_fit;
                    
                case 'euclidean'
                    % 欧式距离残差：||P - Q||（三维距离）
                    P_rep = repmat(P, size(sample_Q, 1), 1); % 重复P到M行
                    sample_residual = sqrt(sum((P_rep - sample_Q).^2, 2));
                    
                case 'normal'
                    % 法向残差：(P - Q) · N（法向投影）
                    N = normals1(i, :); % 当前点的法向量（1×3）
                    P_rep = repmat(P, size(sample_Q, 1), 1);
                    sample_residual = sum((P_rep - sample_Q) .* repmat(N, size(sample_Q, 1), 1), 2);
            end
            
            % 5. 去除NaN → 剔除最大/最小值 → 计算平均（核心修改）
            sample_residual = sample_residual(~isnan(sample_residual));
            
            if ~isempty(sample_residual)
                % 步骤1：判断数据量，仅当≥3时剔除最大/最小值
                if length(sample_residual) >= 3
                    % 找到最大/最小值的索引
                    [max_val, max_idx] = max(sample_residual);
                    [min_val, min_idx] = min(sample_residual);
                    
                    % 删除最大/最小值（注意：若最大最小值是同一个点，只删一次）
                    if max_idx == min_idx
                        sample_residual(max_idx) = [];
                    else
                        % 先删大索引，避免索引错位
                        if max_idx > min_idx
                            sample_residual(max_idx) = [];
                            sample_residual(min_idx) = [];
                        else
                            sample_residual(min_idx) = [];
                            sample_residual(max_idx) = [];
                        end
                    end
                end
                
                % 步骤2：计算剩余值的平均（即使只剩1-2个值，也计算平均）
                residual_smooth(i) = mean(sample_residual);
            else
                % 退化到单点残差（无有效采样点）
                z_fit_i = ZernikeSurface(Xi, Yi, coeffs_zern(1:36)) + Delta_Z;
                Q_i = [Xi, Yi, z_fit_i];
                switch residual_type
                    case 'z'
                        residual_smooth(i) = Zi - z_fit_i;
                    case 'euclidean'
                        residual_smooth(i) = sqrt(sum((P - Q_i).^2, 2));
                    case 'normal'
                        residual_smooth(i) = dot(P - Q_i, normals1(i,:));
                end
            end
        end
        
    case 'circle'
        % 圆形区域采样：步长+半径
        step_size = neighbor_param(1);
        radius = neighbor_param(2);
        
        % 极坐标生成均匀圆形采样点
        theta_step = step_size / radius; % 角度步长（保证均匀）
        theta = 0:theta_step:(2*pi);
        r = 0:step_size:radius;
        [R, Theta] = meshgrid(r, theta);
        X_offset = R .* cos(Theta);
        Y_offset = R .* sin(Theta);
        sample_offsets = [X_offset(:), Y_offset(:)];
        
        % 去重+过滤超出半径的点
        sample_offsets = unique(sample_offsets, 'rows');
        dists = sqrt(sum(sample_offsets.^2, 2));
        sample_offsets = sample_offsets(dists <= radius + 1e-6, :);
        
        for i = 1:n_pts
            % 1. 获取当前离散点的固定值
            Xi = pts1(i, 1);
            Yi = pts1(i, 2);
            Zi = pts1(i, 3);
            P = [Xi, Yi, Zi]; % 固定参考点
            
            % 2. 生成圆形采样点XY坐标
            sample_X = Xi + sample_offsets(:, 1);
            sample_Y = Yi + sample_offsets(:, 2);
            
            % 3. 计算Zernike采样点Z值
            sample_Z_fit = ZernikeSurface_test(sample_X, sample_Y, coeffs_zern(1:36)) + Delta_Z;
            sample_Q = [sample_X, sample_Y, sample_Z_fit];
            
            % 4. 计算采样点残差
            sample_residual = [];
            switch residual_type
                case 'z'
                    sample_residual = Zi - sample_Z_fit;
                    
                case 'euclidean'
                    P_rep = repmat(P, size(sample_Q, 1), 1);
                    sample_residual = sqrt(sum((P_rep - sample_Q).^2, 2));
                    
                case 'normal'
                    N = normals1(i, :);
                    P_rep = repmat(P, size(sample_Q, 1), 1);
                    sample_residual = sum((P_rep - sample_Q) .* repmat(N, size(sample_Q, 1), 1), 2);
            end
            
            % 5. 去除NaN → 剔除最大/最小值 → 计算平均（核心修改）
            sample_residual = sample_residual(~isnan(sample_residual));
            
            if ~isempty(sample_residual)
                % 步骤1：判断数据量，仅当≥3时剔除最大/最小值
                if length(sample_residual) >= 3
                    % 找到最大/最小值的索引
                    [max_val, max_idx] = max(sample_residual);
                    [min_val, min_idx] = min(sample_residual);
                    
                    % 删除最大/最小值（避免索引错位）
                    if max_idx == min_idx
                        sample_residual(max_idx) = [];
                    else
                        if max_idx > min_idx
                            sample_residual(max_idx) = [];
                            sample_residual(min_idx) = [];
                        else
                            sample_residual(min_idx) = [];
                            sample_residual(max_idx) = [];
                        end
                    end
                end
                
                % 步骤2：计算剩余值的平均
                residual_smooth(i) = mean(sample_residual);
            else
                % 退化到单点残差（无有效采样点）
                z_fit_i = ZernikeSurface(Xi, Yi, coeffs_zern(1:36)) + Delta_Z;
                Q_i = [Xi, Yi, z_fit_i];
                switch residual_type
                    case 'z'
                        residual_smooth(i) = Zi - z_fit_i;
                    case 'euclidean'
                        residual_smooth(i) = sqrt(sum((P - Q_i).^2, 2));
                    case 'normal'
                        residual_smooth(i) = dot(P - Q_i, normals1(i,:));
                end
            end
        end
        
    otherwise
        error('不支持的邻域类型！仅支持single/square/circle');
end
end


