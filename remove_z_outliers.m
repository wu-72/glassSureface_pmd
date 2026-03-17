function filtered_points = remove_z_outliers(points, threshold, search_radius)
% 去除Z值偏差过大的异常点
% points: Nx3矩阵，[X, Y, Z]坐标
% threshold: Z偏差阈值（默认50）
% search_radius: 邻近点搜索半径（默认自动计算）

    if nargin < 2
        threshold = 20; % 默认阈值50
    end
    if nargin < 3
        % 自动计算搜索半径（基于点云密度）
        search_radius = auto_calculate_radius(points);
    end
    
    fprintf('正在处理 %d 个点，搜索半径: %.2f，Z偏差阈值: %.1f\n', ...
            size(points,1), search_radius, threshold);
    
    % 创建KD树用于快速邻近搜索
    kdtree = KDTreeSearcher(points(:,1:2)); % 仅使用XY坐标
    
    clean_mask = true(size(points,1), 1); % 初始标记所有点为有效点
    
    for i = 1:size(points,1)
        % 查找当前点XY平面上的邻近点
        [neighbor_indices, ~] = rangesearch(kdtree, points(i,1:2), search_radius);
        neighbor_indices = neighbor_indices{1};
        
        % 排除自身点
        neighbor_indices = setdiff(neighbor_indices, i);
        
        if length(neighbor_indices) >= 3 % 至少有3个邻近点才进行判断
            current_z = points(i,3);
            neighbor_zs = points(neighbor_indices,3);
            
            % 计算与邻近点的Z值差异
            z_differences = abs(current_z - neighbor_zs);
            
            % 如果与多数邻近点的Z差异都超过阈值，标记为异常点
            if sum(z_differences > threshold) > length(neighbor_indices) * 0.7
                clean_mask(i) = false;
            end
        end
    end
    
    clean_points = points(clean_mask, :);
    % 方法3：使用点云对象处理（功能更强大）
    ptCloud = pointCloud(points); % 创建点云对象
    z_threshold = 10;
    valid_indices = ptCloud.Location(:,3) >= z_threshold;
    filtered_ptCloud = select(ptCloud, valid_indices);
    filtered_points = filtered_ptCloud.Location;
    
    fprintf('滤除完成: 移除 %d 个异常点，保留 %d 个有效点 (%.1f%%)\n', ...
            sum(~clean_mask), sum(clean_mask), sum(clean_mask)/size(points,1)*100);
end
function radius = auto_calculate_radius(points)
% 自动计算合适的搜索半径基于点云密度
    if size(points,1) < 10
        radius = 10; % 默认值
        return;
    end
    
    % 随机采样部分点计算平均最近邻距离
    sample_size = min(100, size(points,1));
    sample_indices = randperm(size(points,1), sample_size);
    sample_points = points(sample_indices, 1:2);
    
    kdtree_sample = KDTreeSearcher(sample_points);
    [~, distances] = knnsearch(kdtree_sample, sample_points, 'K', 2); % 找最近邻（排除自身）
    
    avg_distance = mean(distances(:,2)); % 第二近的是真正的最近邻
    radius = avg_distance * 3; % 3倍平均距离作为搜索半径
    
    fprintf('自动计算搜索半径: 平均点距 %.3f，使用半径 %.3f\n', avg_distance, radius);
end
