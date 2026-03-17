function [ptcloud_filter] = pointcloud_filter(ptcloud,showpic)

method=4; % 修改为4即可使用双边滤波

if method==1
%方法1：内置pcdenoise滤波
    ptCloud_noise = pointCloud(ptcloud); % 创建测量点点云对象
    p_non_nosie = pcdenoise(ptCloud_noise,'Threshold',0.2,"NumNeighbors",3);
    ptcloud_filter = p_non_nosie.Location;
    if showpic
    figure;
    scatter3(ptcloud(:,1), ptcloud(:,2),ptcloud(:,3), 'filled', 'MarkerFaceColor', 'r');
    hold on;
    scatter3(ptcloud_filter(:,1), ptcloud_filter(:,2),ptcloud_filter(:,3), 'filled', 'MarkerFaceColor', 'g');
    legend('原始点云','滤波后点云');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('内置pcdenoise滤波效果');
    end
end
%==============================================
if method==2
%方法2：移动最小二乘滤波（保边缘，首选）
    ptCloud_noise = pointCloud(ptcloud); % 创建测量点点云对象
    p_non_nosie = pcdenoise_mls(ptCloud_noise, 55);
    ptcloud_filter = p_non_nosie.Location;
    if showpic
    figure;
    scatter3(ptcloud(:,1), ptcloud(:,2),ptcloud(:,3), 'filled', 'MarkerFaceColor', 'r');
    hold on;
    scatter3(ptcloud_filter(:,1), ptcloud_filter(:,2),ptcloud_filter(:,3), 'filled', 'MarkerFaceColor', 'g');
    legend('原始点云','滤波后点云');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('移动最小二乘滤波效果');
    end
end
%==============================================
if method==3
%方法3：高斯滤波（自定义，简单高效）
    ptcloud_filter = pcdenoise_guass(ptcloud, 15,10);
    if showpic
    figure;
    scatter3(ptcloud(:,1), ptcloud(:,2),ptcloud(:,3), 'filled', 'MarkerFaceColor', 'r');
    hold on;
    scatter3(ptcloud_filter(:,1), ptcloud_filter(:,2),ptcloud_filter(:,3), 'filled', 'MarkerFaceColor', 'g');
    legend('原始点云','滤波后点云');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('高斯滤波效果');
    end
end
%==============================================
if method==4
%方法4：双边滤波（保边缘+去噪，兼顾效果）
    ptcloud_filter = pcdenoise_bilateral(ptcloud, 25, 25, 25); % 空间核σ=15，强度核σ=5，邻域点数=10
    if showpic
    figure;
    scatter3(ptcloud(:,1), ptcloud(:,2),ptcloud(:,3), 'filled', 'MarkerFaceColor', 'r');
    hold on;
    scatter3(ptcloud_filter(:,1), ptcloud_filter(:,2),ptcloud_filter(:,3), 'filled', 'MarkerFaceColor', 'g');
    legend('原始点云','滤波后点云');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('双边滤波效果');
    end
end
%==============================================
if method==5
%方法5：整合式PMD点云优化函数（降残差+保边缘）
    % 1. 定义参数结构体
    params = struct();
    % 离群点滤波：邻域点数50，标准差倍数1.5
    params.outlier_neighbors = 50;
    params.outlier_std = 1.5;
    % 双边滤波：空间核10（控制邻域范围），强度核3（保边缘关键），邻域点数12
    params.bilateral_sigma_spatial = 10;
    params.bilateral_sigma_intensity = 3;
    params.bilateral_neighbors = 12;
    % 后处理：小sigma+小邻域，仅轻度平滑
    params.post_sigma = 5;
    params.post_neighbors = 5;
    ptcloud_filter = pmd_pointcloud_optimize(ptcloud,params,showpic); 
    if showpic
    figure;
    scatter3(ptcloud(:,1), ptcloud(:,2),ptcloud(:,3), 'filled', 'MarkerFaceColor', 'r');
    hold on;
    scatter3(ptcloud_filter(:,1), ptcloud_filter(:,2),ptcloud_filter(:,3), 'filled', 'MarkerFaceColor', 'g');
    legend('原始点云','滤波后点云');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('滤波效果');
    end
end
%==============================================
end

% 移动最小二乘滤波子函数（原有）
function ptCloud_denoised = pcdenoise_mls(ptCloud, numNeighbors)
    % 移动最小二乘（MLS）点云去噪
    % 输入：
    %   ptCloud - 输入点云对象
    %   numNeighbors - 邻域点数（建议10-20）
    % 输出：
    %   ptCloud_denoised - 去噪后的点云对象
    
    % 提取点云坐标
    points = ptCloud.Location;
    numPoints = size(points, 1);
    
    % 构建KD树用于快速邻域搜索
    kdTree = KDTreeSearcher(points);
    
    % 初始化去噪后的点坐标
    points_denoised = zeros(size(points));
    
    % 对每个点进行MLS拟合
    for i = 1:numPoints
        % 搜索邻域点
        [idx, dist] = knnsearch(kdTree, points(i,:), 'K', numNeighbors);
        
        % 提取邻域点坐标
        neighborPoints = points(idx, :);
        
        % 计算邻域中心点（当前点）到邻域点的相对坐标
        relativePoints = neighborPoints - points(i,:);
        
        % 权重计算（高斯权重）
        maxDist = max(dist);
        weights = exp(-(dist / maxDist).^2 / 0.1);
        
        % 构建最小二乘拟合矩阵
        X = [ones(numNeighbors,1), relativePoints];
        W = diag(weights);
        
        % 求解MLS拟合系数
        coeffs = (X' * W * X) \ (X' * W * neighborPoints);
        
        % 拟合后的点坐标（当前点的修正值）
        points_denoised(i,:) = [1, 0, 0, 0] * coeffs;
    end
    
    % 创建去噪后的点云对象
    ptCloud_denoised = pointCloud(points_denoised);
    
    % 保留原始点云的其他属性（如法向量、颜色等）
    if isfield(ptCloud, 'Normal')
        ptCloud_denoised.Normal = ptCloud.Normal;
    end
    if isfield(ptCloud, 'Color')
        ptCloud_denoised.Color = ptCloud.Color;
    end
end

function [ptcloud_optimized] = pmd_pointcloud_optimize(ptcloud, params,showpic)
% PMD_POINTCLOUD_OPTIMIZE 整合式PMD点云优化函数（降残差+保边缘）
% 输入：
%   ptcloud       - 原始PMD点云坐标矩阵 (N×3)
%   params        - 优化参数结构体（可缺省，使用默认值）
% 输出：
%   ptcloud_optimized - 优化后的点云坐标矩阵 (N×3)
%
% 使用示例：
%   % 1. 使用默认参数
%   ptcloud_optimized = pmd_pointcloud_optimize(ptcloud);
%
%   % 2. 自定义参数
%   params = struct();
%   params.outlier_neighbors = 50;     % 离群点检测邻域点数
%   params.outlier_std = 1.5;          % 离群点标准差阈值
%   params.bilateral_sigma_spatial = 10;  % 双边滤波空间核
%   params.bilateral_sigma_intensity = 3; % 双边滤波强度核
%   params.bilateral_neighbors = 12;  % 双边滤波邻域点数
%   params.post_sigma = 5;            % 后处理高斯滤波sigma
%   params.post_neighbors = 5;        % 后处理高斯滤波邻域点数
%   ptcloud_optimized = pmd_pointcloud_optimize(ptcloud, params);

    % ====================== 1. 参数初始化（设置默认值） ======================
    if ~exist('params', 'var') || isempty(params)
        params = struct();
    end
    
     % 离群点滤波参数（替换pcremoveoutliers的自定义实现）
    if ~isfield(params, 'outlier_neighbors'), params.outlier_neighbors = 50; end
    if ~isfield(params, 'outlier_std'), params.outlier_std = 1.5; end
    
    % 双边滤波参数（核心保边缘）
    if ~isfield(params, 'bilateral_sigma_spatial'), params.bilateral_sigma_spatial = 10; end
    if ~isfield(params, 'bilateral_sigma_intensity'), params.bilateral_sigma_intensity = 3; end
    if ~isfield(params, 'bilateral_neighbors'), params.bilateral_neighbors = 12; end
    
    % 后处理高斯滤波参数（轻度平滑）
    if ~isfield(params, 'post_sigma'), params.post_sigma = 5; end
    if ~isfield(params, 'post_neighbors'), params.post_neighbors = 5; end

    % ====================== 2. 步骤1：离群点去除（清理极端噪声） ======================
    ptCloud_obj = pointCloud(ptcloud);
        % 替代pcremoveoutliers的统计离群点滤波（SOR）
    ptcloud_clean = remove_outliers_custom(ptcloud, ...
        params.outlier_neighbors, ...
        params.outlier_std);


    % ====================== 3. 步骤2：双边滤波（核心：降残差+保边缘） ======================
    ptcloud_bilateral = pcdenoise_bilateral(ptcloud_clean, ...
        params.bilateral_sigma_spatial, ...
        params.bilateral_sigma_intensity, ...
        params.bilateral_neighbors);

    % ====================== 4. 步骤3：后处理（轻度高斯滤波，进一步降残差） ======================
    ptcloud_optimized = pcdenoise_guass(ptcloud_bilateral, ...
        params.post_sigma, ...
        params.post_neighbors);

    % ====================== 可选：可视化优化效果 ======================
    if showpic
    figure('Name','PMD点云优化效果对比');
    subplot(1,2,1);
    scatter3(ptcloud(:,1), ptcloud(:,2), ptcloud(:,3), 2, 'r', 'filled');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('原始PMD点云');
    axis equal; grid on;
    
    subplot(1,2,2);
    scatter3(ptcloud_optimized(:,1), ptcloud_optimized(:,2), ptcloud_optimized(:,3), 2, 'g', 'filled');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('优化后PMD点云');
    axis equal; grid on;
    end

end




% 高斯滤波子函数（原有）
function ptLocNew = pcdenoise_guass(ptCloud, sigma, numNeighbors)
    % 高斯滤波去噪
    % 输入：
    %   ptCloud - 点云坐标矩阵 (N×3)
    %   sigma - 高斯核标准差
    %   numNeighbors - 邻域点数
    % 输出：
    %   ptLocNew - 滤波后点云坐标矩阵 (N×3)
    ptLocNew = zeros(size(ptCloud));
    for i = 1:size(ptCloud,1)
        % 找邻域点
        dist = sqrt(sum((ptCloud - ptCloud(i,:)).^2, 2));
        [~, neighborIdx] = sort(dist);
        neighborIdx = neighborIdx(2:numNeighbors+1); % 排除自身
        % 高斯权重计算
        d = dist(neighborIdx); % 计算距离
        d(isinf(d)) = max(d(~isinf(d))); % 将无穷大的距离替换为有效最大值
        weights = exp(-d.^2 / (2 * sigma^2));
        weights = weights / sum(weights); % 归一化
        % 加权平均更新点坐标
        ptLocNew(i,:) = sum(ptCloud(neighborIdx,:).*weights, 1);
    end
end

% 新增：双边滤波子函数
function ptLocNew = pcdenoise_bilateral(ptCloud, sigma_spatial, sigma_intensity, numNeighbors)
    % 双边滤波去噪（保边缘）
    % 输入：
    %   ptCloud - 点云坐标矩阵 (N×3)
    %   sigma_spatial - 空间域高斯核标准差（控制空间权重）
    %   sigma_intensity - 强度域高斯核标准差（控制强度权重，保边缘关键）
    %   numNeighbors - 邻域点数
    % 输出：
    %   ptLocNew - 滤波后点云坐标矩阵 (N×3)
    
    ptLocNew = zeros(size(ptCloud));
    for i = 1:size(ptCloud,1)
        % 1. 计算当前点到所有点的空间距离
        spatial_dist = sqrt(sum((ptCloud - ptCloud(i,:)).^2, 2));
        % 2. 排序并选取邻域点（排除自身）
        [~, neighborIdx] = sort(spatial_dist);
        neighborIdx = neighborIdx(2:numNeighbors+1);
        
        % 3. 提取邻域点信息
        neighbor_pts = ptCloud(neighborIdx, :);
        spatial_d = spatial_dist(neighborIdx); % 邻域点空间距离
        % 4. 计算强度距离（邻域点与当前点的坐标差值的模）
        intensity_d = sqrt(sum((neighbor_pts - ptCloud(i,:)).^2, 2));
        
        % 5. 计算双边权重：空间权重 × 强度权重
        % 空间权重（高斯）：距离越近权重越大
        w_spatial = exp(-spatial_d.^2 / (2 * sigma_spatial^2));
        % 强度权重（高斯）：强度差越小权重越大（保边缘核心）
        w_intensity = exp(-intensity_d.^2 / (2 * sigma_intensity^2));
        % 总权重
        weights = w_spatial .* w_intensity;
        weights = weights / sum(weights); % 归一化
        
        % 6. 加权平均更新当前点坐标
        ptLocNew(i,:) = sum(neighbor_pts .* weights, 1);
    end
end


% ====================== 新增：自定义离群点去除函数（替代pcremoveoutliers） ======================
function ptcloud_clean = remove_outliers_custom(ptcloud, numNeighbors, stdThreshold)
    % 统计离群点滤波（SOR）自定义实现
    % 原理：计算每个点到其邻域点的平均距离，超出均值+stdThreshold*标准差的点判定为离群点
    numPoints = size(ptcloud, 1);
    % 初始化每个点的邻域平均距离
    meanDist = zeros(numPoints, 1);
    
    % 构建KD树加速邻域搜索（比暴力搜索快）
    if exist('KDTreeSearcher', 'class')
        kdTree = KDTreeSearcher(ptcloud);
        for i = 1:numPoints
            % 搜索邻域点
            [~, dist] = knnsearch(kdTree, ptcloud(i,:), 'K', numNeighbors);
            meanDist(i) = mean(dist); % 计算邻域平均距离
        end
    else
        % 兼容无KDTree的极老版本（暴力搜索）
        for i = 1:numPoints
            % 计算当前点到所有点的距离
            dist = sqrt(sum((ptcloud - ptcloud(i,:)).^2, 2));
            [dist_sorted, ~] = sort(dist);
            % 取前numNeighbors个邻域点（排除自身）
            neighbor_dist = dist_sorted(2:numNeighbors+1);
            meanDist(i) = mean(neighbor_dist);
        end
    end
    
    % 计算距离的均值和标准差
    dist_mean = mean(meanDist);
    dist_std = std(meanDist);
    
    % 筛选非离群点（距离 < 均值 + stdThreshold*标准差）
    inlier_idx = meanDist < (dist_mean + stdThreshold * dist_std);
    ptcloud_clean = ptcloud(inlier_idx, :);
end




