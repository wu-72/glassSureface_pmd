function [residuals, stats] = calculate_surface_residuals(pts1, pts2, coeffs_zern, Delta_Z, calc_normal_residual)
% CALCULATE_SURFACE_RESIDUALS 计算两个三维面型点云的残差及统计指标
% 输入参数：
%   pts1: 第一个面型的三维点云（N×3矩阵，列：X/Y/Z），即参考面/实测面
%   pts2: 第二个面型的三维点云（N×3矩阵，列：X/Y/Z），即对比面/拟合面（可选，若为[]则基于Zernike拟合面计算）
%   coeffs_zern: Zernike多项式系数（1×36向量，用于拟合Z向面型）
%   Delta_Z: Z向偏移量（标量，用于Zernike拟合面的高度补偿）
%   calc_normal_residual: 逻辑值（true/false），是否计算法向残差（计算法向需额外耗时）
% 输出参数：
%   residuals: 结构体，存储各类残差数组
%       .z_residual: Z向残差（N×1向量）
%       .normal_residual: 法向残差（N×1向量，仅当calc_normal_residual=true时存在）
%       .euclidean_residual: 欧式距离残差（N×1向量）
%   stats: 结构体，存储各类残差的统计指标（PV、RMS、Max、Min）
%       .z_stats: Z向残差的统计指标（结构体：PV, RMS, Max, Min）
%       .normal_stats: 法向残差的统计指标（仅当calc_normal_residual=true时存在）
%       .euclidean_stats: 欧式距离残差的统计指标（结构体：PV, RMS, Max, Min）

% ====================== 1. 输入参数校验与预处理 ======================
% 校验点云维度
if size(pts1, 2) ~= 3
    error('pts1必须是N×3的三维点云矩阵！');
end
if ~isempty(pts2) && size(pts2, 2) ~= 3
    error('pts2必须是N×3的三维点云矩阵！');
end
if length(coeffs_zern) < 36
    error('coeffs_zern必须是至少36阶的Zernike系数向量！');
end
% 若pts2为空，则基于Zernike拟合生成对比面（对应原代码逻辑）
if isempty(pts2)
    % 用pts1的X/Y坐标拟合Z向面型，加上Delta_Z补偿
    z_fit = ZernikeSurface(pts1(:,1), pts1(:,2), coeffs_zern(1:36)) + Delta_Z;
    pts2 = [pts1(:,1), pts1(:,2), z_fit];
end
% 确保两个点云数量一致
if size(pts1, 1) ~= size(pts2, 1)
    % 用pts1的X/Y坐标拟合Z向面型，加上Delta_Z补偿
    z_fit = ZernikeSurface(pts1(:,1), pts1(:,2), coeffs_zern(1:36)) + Delta_Z;
    pts2 = [pts1(:,1), pts1(:,2), z_fit];
end
n_pts = size(pts1, 1); % 点云数量

% ====================== 2. 计算各类残差 ======================
residuals = struct();

% 2.1 Z向残差：pts1的Z坐标 - pts2的Z坐标（原代码逻辑）
residuals.z_residual = pts1(:,3) - pts2(:,3);

% 2.2 欧式距离残差：对应点的三维欧式距离
residuals.euclidean_residual = sqrt(sum((pts1 - pts2).^2, 2));

% 2.3 法向残差（可选）：点云法向量的偏差（点到面的法向距离）
if calc_normal_residual
    % 计算pts1的法向量（用pcnormals，需点云工具箱；若没有则用邻域拟合）
    [normals1, ~] = calculate_point_normals(pts1); % 自定义法向量计算函数
    [normals2, ~] = calculate_point_normals(pts2);
    % 法向残差：(pts1-pts2)与法向量的点积（反映法向方向的偏差）
    residuals.normal_residual = sum((pts1 - pts2) .* normals1, 2);
end

% ====================== 3. 计算各类残差的统计指标 ======================
stats = struct();

% 3.1 Z向残差的统计指标
stats.z_stats = calculate_residual_stats(residuals.z_residual);

% 3.2 欧式距离残差的统计指标
stats.euclidean_stats = calculate_residual_stats(residuals.euclidean_residual);

% 3.3 法向残差的统计指标（可选）
if calc_normal_residual
    stats.normal_stats = calculate_residual_stats(residuals.normal_residual);
end

% ====================== 4. 输出统计结果到控制台 ======================
fprintf('====================== 残差统计结果 ======================\n');
fprintf('Z向残差：\n');
fprintf('  PV（峰谷值）：%.6f\n', stats.z_stats.PV);
fprintf('  RMS（均方根）：%.6f\n', stats.z_stats.RMS);
fprintf('  Max（最大值）：%.6f\n', stats.z_stats.Max);
fprintf('  Min（最小值）：%.6f\n', stats.z_stats.Min);

fprintf('欧式距离残差：\n');
fprintf('  PV（峰谷值）：%.6f\n', stats.euclidean_stats.PV);
fprintf('  RMS（均方根）：%.6f\n', stats.euclidean_stats.RMS);
fprintf('  Max（最大值）：%.6f\n', stats.euclidean_stats.Max);
fprintf('  Min（最小值）：%.6f\n', stats.euclidean_stats.Min);

if calc_normal_residual
    fprintf('法向残差：\n');
    fprintf('  PV（峰谷值）：%.6f\n', stats.normal_stats.PV);
    fprintf('  RMS（均方根）：%.6f\n', stats.normal_stats.RMS);
    fprintf('  Max（最大值）：%.6f\n', stats.normal_stats.Max);
    fprintf('  Min（最小值）：%.6f\n', stats.normal_stats.Min);
end
fprintf('=========================================================\n');

end

% ====================== 子函数1：计算残差的统计指标（PV、RMS、Max、Min） ======================
function stats = calculate_residual_stats(residual)
% 输入：residual - 残差数组（N×1向量）
% 输出：stats - 统计指标结构体（PV, RMS, Max, Min）
stats = struct();
residual = residual(~isnan(residual)); % 去除NaN值（避免统计错误）
stats.Max = max(residual); % 最大值
stats.Min = min(residual); % 最小值
stats.PV = stats.Max - stats.Min; % 峰谷值（PV：Peak to Valley）
stats.RMS = rms(residual); % 均方根（RMS）
end

% ====================== 子函数2：计算点云的法向量（兼容无点云工具箱的情况） ======================
function [normals, avg_curvature] = calculate_point_normals(pts, k)
% 输入：
%   pts: 三维点云（N×3矩阵）
%   k: 邻域点数（可选，默认10）
% 输出：
%   normals: 点云法向量（N×3矩阵，单位化）
%   avg_curvature: 平均曲率（N×1向量）
if nargin < 2
    k = 10; % 默认取10个邻域点
end
n_pts = size(pts, 1);
normals = zeros(n_pts, 3);
avg_curvature = zeros(n_pts, 1);

% 遍历每个点，计算邻域法向量
for i = 1:n_pts
    % 步骤1：找第i个点的k个最近邻点
    dists = sqrt(sum((pts - pts(i,:)).^2, 2)); % 计算到所有点的距离
    [~, idx] = sort(dists); % 按距离排序
    neighbor_idx = idx(2:min(k+1, n_pts)); % 排除自身，取前k个邻域点
    neighbors = pts(neighbor_idx, :); % 邻域点云（k×3）
    
    % 步骤2：邻域点云中心化（减去均值）
    centroid = mean(neighbors, 1); % 邻域质心
    neighbors_centered = neighbors - centroid;
    
    % 步骤3：SVD分解求法向量（最小特征值对应的特征向量）
    [U, S, V] = svd(neighbors_centered', 'econ');
    normal = V(:, end); % 最小特征值对应的列向量是法向量
    
    % 步骤4：法向量方向统一（指向视点，这里默认指向正方向）
    if dot(normal, [0,0,1]) < 0
        normal = -normal;
    end
    
    % 步骤5：单位化法向量
    normals(i,:) = normal / norm(normal);
    
    % 计算平均曲率（可选，若不需要可注释）
    eigenvalues = diag(S).^2; % 特征值
    eigenvalues = eigenvalues / sum(eigenvalues); % 归一化
    avg_curvature(i) = (eigenvalues(2) + eigenvalues(3)) / 2;
end
end