function [pmd1_center, pmd1_new] = mfl_remove_corner(pmd1, corner_ratio, is_rotated, tol)
% MFL_REMOVE_CORNER  剔除三维点云X-Y矩形区域的四个角部分点
% 输入参数：
%   pmd1            - N×3 三维点云数组（每行[X,Y,Z]，必填）
%   corner_ratio    - 角区域剔除比例（0~0.5，可选，默认0.1）：
%                     控制每个角需要剔除的范围（比例越大，剔除的角点越多）
%   is_rotated      - 逻辑值（可选，默认false）：
%                     true = 非轴平行矩形（任意旋转）；false = 轴平行矩形
%   tol             - 数值容差（可选，默认1e-6）：处理浮点运算误差
% 输出参数：
%   pmd1_center     - M×3 三维点云数组（剔除四角后的点云，无NaN）
%   pmd1_new        - N×3 三维点云数组（与原始点云尺寸一致，角点设为NaN）

% ======================================
% 步骤1：输入参数校验与初始化
% ======================================
% 校验点云格式
if size(pmd1, 2) ~= 3
    error('点云pmd1必须是N×3格式！');
end
% 设置默认参数
if nargin < 2 || isempty(corner_ratio) || corner_ratio <= 0 || corner_ratio >= 0.5
    corner_ratio = 0.1; % 默认剔除10%比例的角区域点
end
if nargin < 3 || isempty(is_rotated)
    is_rotated = false; % 默认轴平行矩形
end
if nargin < 4 || isempty(tol)
    tol = 1e-6; % 默认浮点容差
end

% 提取X/Y/Z坐标，剔除NaN无效点
X = pmd1(:, 1);
Y = pmd1(:, 2);
Z = pmd1(:, 3);
valid_idx = ~any(isnan(pmd1), 2);
X_valid = X(valid_idx);
Y_valid = Y(valid_idx);
Z_valid = Z(valid_idx);
XY_valid = [X_valid, Y_valid];
n_valid = length(X_valid);

% ======================================
% 步骤2：确定矩形四个角顶点坐标
% ======================================
rect_vertices = [];
if ~is_rotated
    % 轴平行矩形：直接通过X/Y极值确定4个角顶点（按左上、右上、右下、左下排序）
    X_min = min(X_valid);
    X_max = max(X_valid);
    Y_min = min(Y_valid);
    Y_max = max(Y_valid);
    rect_vertices = [X_min, Y_max;  % 角1：左上
                     X_max, Y_max;  % 角2：右上
                     X_max, Y_min;  % 角3：右下
                     X_min, Y_min]; % 角4：左下
else
    % 非轴平行矩形：通过凸包+旋转卡壳获取最小包围矩形4个角顶点
    k = convhull(X_valid, Y_valid);
    convex_hull_pts = XY_valid(k, :);
    [rect_vertices, ~, ~] = minBoundingRect(convex_hull_pts);
end
n_corners = size(rect_vertices, 1); % 矩形4个角顶点

% ======================================
% 步骤3：计算矩形边长，确定角区域剔除范围
% ======================================
% 计算矩形的两条相邻边长度（用于确定角区域半径）
edge1_len = norm(rect_vertices(2, :) - rect_vertices(1, :));
edge2_len = norm(rect_vertices(4, :) - rect_vertices(1, :));
corner_radius = min(edge1_len, edge2_len) * corner_ratio; % 角区域半径（统一按最小边比例计算）

% ======================================
% 步骤4：标记四个角区域内的点（需要剔除的点）
% ======================================
corner_mask = false(n_valid, 1); % 初始化角区域掩码（false=非角点，true=角点）
for i = 1:n_corners
    % 提取第i个角顶点坐标
    corner_x = rect_vertices(i, 1);
    corner_y = rect_vertices(i, 2);
    % 计算每个有效点到当前角顶点的X-Y平面欧氏距离
    dist_to_corner = sqrt((X_valid - corner_x).^2 + (Y_valid - corner_y).^2);
    % 标记距离小于角区域半径的点（属于该角需要剔除的点）
    corner_mask = corner_mask | (dist_to_corner <= corner_radius + tol);
end

% ======================================
% 步骤5：筛选非角区域点（剔除四角点）
% ======================================
inner_idx = ~corner_mask; % 非角区域点索引（true=保留，false=剔除）

% 提取非角区域的X/Y/Z坐标
X_inner = X_valid(inner_idx);
Y_inner = Y_valid(inner_idx);
Z_inner = Z_valid(inner_idx);

% 组合为剔除四角后的点云（无NaN）
pmd1_center = [X_inner(:), Y_inner(:), Z_inner(:)];

% ======================================
% 步骤6：还原原始点云尺寸（角点设为NaN）
% ======================================
pmd1_new = pmd1;
pmd1_new(valid_idx, :) = NaN; % 先将所有有效点设为NaN

% 填充非角区域点到对应位置
valid_inner_idx = valid_idx;
valid_inner_idx(valid_inner_idx) = inner_idx;
pmd1_new(valid_inner_idx, :) = pmd1_center;

end

% ======================================
% 辅助函数：minBoundingRect（非轴平行矩形最小包围矩形计算，无需额外调用）
% ======================================
function [rect_vertices, rect_center, rect_angle] = minBoundingRect(pts)
    if size(pts, 2) ~= 2
        error('输入必须是N×2二维点集！');
    end

    % 获取凸包顶点
    k = convhull(pts);
    hull_pts = pts(k, :);
    n_hull = size(hull_pts, 1) - 1;
    hull_pts = hull_pts(1:n_hull, :);

    min_area = inf;
    rect_vertices = [];
    rect_center = [];
    rect_angle = 0;

    % 旋转卡壳算法遍历凸包边，寻找最小包围矩形
    for i = 1:n_hull
        p1 = hull_pts(i, :);
        p2 = hull_pts(mod(i, n_hull)+1, :);
        v = p2 - p1;
        len_v = norm(v);
        if len_v < 1e-10
            continue;
        end
        u = [-v(2), v(1)] / len_v; % 单位法向量

        % 投影凸包点到当前边和法向量方向
        proj_v = (hull_pts - p1) * v' / len_v;
        proj_u = (hull_pts - p1) * u';

        % 投影范围
        min_v = min(proj_v);
        max_v = max(proj_v);
        min_u = min(proj_u);
        max_u = max(proj_u);

        % 计算矩形面积
        area = (max_v - min_v) * (max_u - min_u);
        if area < min_area
            min_area = area;
            % 计算矩形4个顶点
            v_vec = v / len_v;
            u_vec = u;
            rect_p1 = p1 + min_v * v_vec + min_u * u_vec;
            rect_p2 = p1 + max_v * v_vec + min_u * u_vec;
            rect_p3 = p1 + max_v * v_vec + max_u * u_vec;
            rect_p4 = p1 + min_v * v_vec + max_u * u_vec;
            rect_vertices = [rect_p1; rect_p2; rect_p3; rect_p4];
            % 计算矩形中心和旋转角度
            rect_center = mean(rect_vertices);
            rect_angle = atan2(v(2), v(1)) * 180 / pi;
        end
    end
end