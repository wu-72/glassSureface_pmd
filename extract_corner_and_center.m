function [corner_points, center_point] = extract_corner_and_center(mask,showpic)
    % EXTRACT_CORNER_AND_CENTER 从二值mask中提取角点和中心点
    % 输入：
    %   mask: 二值化的mask矩阵（逻辑型或数值型，非零为前景）
    % 输出：
    %   corner_points: 4×2矩阵，每行是[x, y]格式的角点坐标（x=列，y=行）
    %   center_point: 1×2矩阵，中心点坐标[x, y]（x=列，y=行）

% 提取四个方向的边缘线（左、右、上、下）,计算边缘线的交点（得到四边形顶点）

   [corner_points, edge_params] = get_four_edges_from_mask(mask,showpic);
 %  计算中心点（最小外接矩形的中心）
        center_x = (min(corner_points(:,1)) + max(corner_points(:,1)))/2;
        center_y = (min(corner_points(:,2)) + max(corner_points(:,2)))/2;
        center_point = [center_x, center_y];  % [x, y]格式
    % 步骤3：
%   
if showpic
        figure;
        
        imagesc(mask);
        hold on;
        % 绘制外接矩形
        plot([corner_points(1,1), corner_points(2,1)], [corner_points(1,2), corner_points(2,2)], 'g-', 'LineWidth', 2);
        % 2. 右上→右下
        plot([corner_points(2,1), corner_points(4,1)], [corner_points(2,2), corner_points(4,2)], 'g-', 'LineWidth', 2);
        % 3. 左下→右下
        plot([corner_points(3,1), corner_points(4,1)], [corner_points(3,2), corner_points(4,2)], 'g-', 'LineWidth', 2);
        % 4. 右下→左下（闭合）
        plot([corner_points(3,1), corner_points(1,1)], [corner_points(3,2), corner_points(1,2)], 'g-', 'LineWidth', 2); 
        % 绘制四个角点（红色圆点）
        scatter(corner_points(:,1), corner_points(:,2), 50, 'ro', 'filled', 'DisplayName', '角点');
        scatter(center_point(1), center_point(2), 100, 'b+', 'LineWidth', 3, 'DisplayName', '中心点');
    % 步骤4：可视化结果（可选）
%     visualize_result(img, mask, edge_lines, quad_pts);
end
end

function [corner_points, center_point, min_area] = minBoundingRect(points)
    % MINBOUNDINGRECT 计算点集的最小面积外接斜矩形（旋转矩形）
    % 输入：
    %   points - N×2矩阵，每行是[x, y]坐标（x=列，y=行）
    % 输出：
    %   corner_points - 4×2矩阵，最小外接矩形的四个角点（[x, y]，顺时针顺序）
    %   center_point - 1×2矩阵，矩形中心点（[x, y]）
    %   min_area - 矩形的最小面积

    % 步骤1：计算点集的凸包（减少计算量，凸包的最小外接矩形与原区域一致）
    if size(points, 1) < 3
        error('点集数量不足，无法计算凸包！');
    end
    % 凸包计算（使用convhull，返回凸包点的索引）
    k = convhull(points(:,1), points(:,2));
    hull_points = points(k(1:end-1), :);  % 凸包点（去除最后一个重复的点）
    n = size(hull_points, 1);  % 凸包点的数量

    % 初始化最小面积和对应的矩形参数
    min_area = inf;
    best_rect = [];  % 存储最优矩形的四个角点
    best_center = []; % 存储最优矩形的中心点

    % 步骤2：遍历凸包的每条边，计算垂直于该边的外接矩形
    for i = 1:n
        % 取当前边的两个点
        p1 = hull_points(i, :);
        p2 = hull_points(mod(i, n)+1, :);
        % 计算边的方向向量
        dx = p2(1) - p1(1);
        dy = p2(2) - p1(2);
        len = sqrt(dx^2 + dy^2);
        if len < 1e-6  % 跳过重合点
            continue;
        end
        % 单位方向向量（u）和垂直方向向量（v）
        ux = dx / len;
        uy = dy / len;
        vx = -uy;  % 垂直方向的单位向量（顺时针旋转90度）
        vy = ux;

        % 步骤3：将所有凸包点投影到u和v方向（得到投影后的坐标）
        % 投影公式：proj_u = (p - p1) · u （沿u方向的投影长度）
        %          proj_v = (p - p1) · v （沿v方向的投影长度）
        proj_u = zeros(n, 1);
        proj_v = zeros(n, 1);
        for j = 1:n
            dp_x = hull_points(j, 1) - p1(1);
            dp_y = hull_points(j, 2) - p1(2);
            proj_u(j) = dp_x * ux + dp_y * uy;
            proj_v(j) = dp_x * vx + dp_y * vy;
        end

        % 步骤4：获取投影后的极值（最小/最大值）
        u_min = min(proj_u);
        u_max = max(proj_u);
        v_min = min(proj_v);
        v_max = max(proj_v);

        % 步骤5：计算当前矩形的面积
        area = (u_max - u_min) * (v_max - v_min);
        if area < min_area - 1e-6  % 考虑浮点数精度，小于当前最小面积则更新
            min_area = area;

            % 步骤6：计算当前矩形的四个角点（转换回原始坐标系）
            % 角点1：p1 + u_min*u + v_min*v
            x1 = p1(1) + u_min*ux + v_min*vx;
            y1 = p1(2) + u_min*uy + v_min*vy;
            % 角点2：p1 + u_max*u + v_min*v
            x2 = p1(1) + u_max*ux + v_min*vx;
            y2 = p1(2) + u_max*uy + v_min*vy;
            % 角点3：p1 + u_max*u + v_max*v
            x3 = p1(1) + u_max*ux + v_max*vx;
            y3 = p1(2) + u_max*uy + v_max*vy;
            % 角点4：p1 + u_min*u + v_max*v
            x4 = p1(1) + u_min*ux + v_max*vx;
            y4 = p1(2) + u_min*uy + v_max*vy;

            % 存储当前最优矩形的角点（顺时针顺序）
            best_rect = [x1, y1; x2, y2; x3, y3; x4, y4];
            % 计算当前矩形的中心点
            best_center = [(x1+x3)/2, (y1+y3)/2];
        end
    end

    % 输出结果（若未找到有效矩形，返回空）
    if isempty(best_rect)
        corner_points = [];
        center_point = [];
        min_area = 0;
        warning('未找到有效的最小外接矩形！');
    else
        corner_points = best_rect;
        center_point = best_center;
    end
end




function edge_lines = get_four_edge_lines(mask)
% GET_FOUR_EDGE_LINES 从二值mask中提取左、右、上、下四个方向的边缘线并拟合
% 输入：
%   mask - 二值矩阵，目标区域为1，背景为0
% 输出：
%   edge_lines - 结构体数组，包含四个方向的边缘线参数：
%       edge_lines(i).type: 边缘类型（'left'/'right'/'top'/'bottom'）
%       edge_lines(i).line: 直线参数[a,b,c]（对应ax+by+c=0）
%       edge_lines(i).pts: 拟合用的边缘点（n×2矩阵，[x,y]）

    % 提取mask中目标区域的所有坐标点
      edges = edge(mask, 'Canny'); 
    [y_coords, x_coords] = find(edges);  % y:行（垂直方向），x:列（水平方向）
    img_h = size(mask, 1);  % 图像高度（行）
    img_w = size(mask, 2);  % 图像宽度（列）
    % 定义边缘检测的容差（像素），避免单一极值点导致的拟合偏差
    tol = 400;  

    % ---------------------- 1. 左边缘线 ----------------------
    x_min = min(x_coords);
    % 提取左边缘点（x坐标在x_min~x_min+tol范围内）
    left_idx = x_coords >= x_min & x_coords <= x_min + tol;
    left_x = x_coords(left_idx);
    left_y = y_coords(left_idx);
    % 拟合直线（y = kx + b → kx - y + b = 0 → [k, -1, b]）
    left_p = polyfit(left_x, left_y, 1);  % 一次多项式拟合
    left_line = [left_p(1), -1, left_p(2)];
    % 存储左边缘线信息
    edge_lines(1).type = 'left';
    edge_lines(1).line = left_line;
    edge_lines(1).pts = [left_x, left_y];

    % ---------------------- 2. 右边缘线 ----------------------
    x_max = max(x_coords);
    right_idx = x_coords <= x_max & x_coords >= x_max - tol;
    right_x = x_coords(right_idx);
    right_y = y_coords(right_idx);
    right_p = polyfit(right_x, right_y, 1);
    right_line = [right_p(1), -1, right_p(2)];
    edge_lines(2).type = 'right';
    edge_lines(2).line = right_line;
    edge_lines(2).pts = [right_x, right_y];

    % ---------------------- 3. 上边缘线 ----------------------
    y_min = min(y_coords);
    top_idx = y_coords >= y_min & y_coords <= y_min + tol;
    top_x = x_coords(top_idx);
    top_y = y_coords(top_idx);
    top_p = polyfit(top_x, top_y, 1);  % 若为水平边缘，polyfit结果接近[0, y_min]
    top_line = [top_p(1), -1, top_p(2)];
    edge_lines(3).type = 'top';
    edge_lines(3).line = top_line;
    edge_lines(3).pts = [top_x, top_y];

    % ---------------------- 4. 下边缘线 ----------------------
    y_max = max(y_coords);
    bottom_idx = y_coords <= y_max & y_coords >= y_max - tol;
    bottom_x = x_coords(bottom_idx);
    bottom_y = y_coords(bottom_idx);
    bottom_p = polyfit(bottom_x, bottom_y, 1);
    bottom_line = [bottom_p(1), -1, bottom_p(2)];
    edge_lines(4).type = 'bottom';
    edge_lines(4).line = bottom_line;
    edge_lines(4).pts = [bottom_x, bottom_y];
end

function quad_pts = get_edge_intersections(edge_lines)
% GET_EDGE_INTERSECTIONS 计算四个方向边缘线的交点，得到四边形顶点
% 输入：
%   edge_lines - 结构体数组，包含左、右、上、下边缘线参数
% 输出：
%   quad_pts - 4×2矩阵，四边形的四个顶点坐标（[x,y]），顺序为：左上、右上、右下、左下

    % 提取四个方向的边缘线参数
    line_left = edge_lines(strcmp({edge_lines.type}, 'left')).line;
    line_right = edge_lines(strcmp({edge_lines.type}, 'right')).line;
    line_top = edge_lines(strcmp({edge_lines.type}, 'top')).line;
    line_bottom = edge_lines(strcmp({edge_lines.type}, 'bottom')).line;

    % 计算交点
    [x1, y1] = line_intersection(line_left, line_top);    % 左上顶点：左边缘线 & 上边缘线
    [x2, y2] = line_intersection(line_right, line_top);   % 右上顶点：右边缘线 & 上边缘线
    [x3, y3] = line_intersection(line_right, line_bottom);% 右下顶点：右边缘线 & 下边缘线
    [x4, y4] = line_intersection(line_left, line_bottom); % 左下顶点：左边缘线 & 下边缘线

    % 存储四边形顶点
    quad_pts = [x1, y1; x2, y2; x3, y3; x4, y4];
end

% 子函数：求解两条直线的交点（内部调用，无需单独调用）
function [x_inter, y_inter] = line_intersection(line1, line2)
% LINE_INTERSECTION 求解两条直线的交点（直线方程：a1x + b1y + c1 = 0；a2x + b2y + c2 = 0）
% 输入：
%   line1/line2 - 直线参数[a,b,c]
% 输出：
%   x_inter, y_inter - 交点坐标

    a1 = line1(1); b1 = line1(2); c1 = line1(3);
    a2 = line2(1); b2 = line2(2); c2 = line2(3);

    % 计算行列式（判断两直线是否平行）
    D = a1*b2 - a2*b1;
    if abs(D) < 1e-6  % 两直线平行，取中点作为交点（可根据需求调整）
        % 取两条直线的中点（示例：取x范围中点，计算对应y）
        x_inter = (0 + 1000)/2;  % 可替换为图像宽度的中点
        y_inter = (-a1*x_inter - c1)/b1;
    else  % 两直线相交，求解线性方程组
        x_inter = (b1*c2 - b2*c1)/D;
        y_inter = (a2*c1 - a1*c2)/D;
    end
end

function visualize_result(img, mask, edge_lines, quad_pts)
% VISUALIZE_RESULT 可视化黄色区域、边缘线、交点和四边形

    figure;
    imshow(img); hold on;

    % 绘制黄色区域的轮廓
    boundaries = bwboundaries(mask, 'noholes');
    for k = 1:length(boundaries)
        boundary = boundaries{k};
        plot(boundary(:,2), boundary(:,1), 'g-', 'LineWidth', 1);
    end

    % 绘制四个方向的边缘线（不同颜色的虚线）
    colors = {'r', 'b', 'g', 'm'};
    for i = 1:length(edge_lines)
        line = edge_lines(i).line;
        pts = edge_lines(i).pts;
        % 绘制拟合的边缘线（覆盖图像范围）
        x_range = linspace(0, size(img,2), 100);
        y_range = (-line(1)*x_range - line(3))/line(2);
        plot(x_range, y_range, [colors{i}, '--'], 'LineWidth', 1.5);
        % 绘制拟合用的边缘点
        scatter(pts(:,1), pts(:,2), 10, colors{i}, 'filled');
    end

    % 绘制四边形（绿色实线）
    quad_pts_closed = [quad_pts; quad_pts(1,:)];  % 闭合四边形
    plot(quad_pts_closed(:,1), quad_pts_closed(:,2), 'g-', 'LineWidth', 2);

    % 绘制交点（红色实心圆）
    scatter(quad_pts(:,1), quad_pts(:,2), 50, 'ro', 'filled');

    title('黄色区域的边缘线与交点');
    hold off;
end



function [intersection_pts, edge_params] = get_four_edges_from_mask(mask,showpic)
% GET_FOUR_EDGES_FROM_MASK 从黄色区域的mask逻辑数组提取上、下、左、右4条边缘线，并计算交点
% 输入：mask - 逻辑型二维数组（黄色区域为true，背景为false）
% 输出：
%   intersection_pts - 4×2矩阵，交点坐标（[左上, 右上, 左下, 右下]，列：x,y）
%   edge_params - 结构体，存储四条边缘线的斜率和截距（k_left, b_left, k_right, b_right, k_top, b_top, k_bottom, b_bottom）

    % ====================== 1. 提取mask的外轮廓点 ======================
    [imgh, imgw] = size(mask);
    boundaries = bwboundaries(mask, 'noholes');  % 提取外轮廓（无内部空洞）
    if isempty(boundaries)
        error('未检测到mask的轮廓！');
    end
    boundary = boundaries{1};  % 取最大的轮廓
    contour_pts = [boundary(:,2), boundary(:,1)];  % 轮廓点：[x(列), y(行)]
    x = contour_pts(:,1);
    y = contour_pts(:,2);

    % ====================== 2. 计算坐标极值（确定方向范围） ======================
    x_min = min(x); x_max = max(x);  % 左右方向极值
    y_min = min(y); y_max = max(y);  % 上下方向极值
    tol = 0.05 * max(imgh, imgw);    % 方向容差（5%的图像最大尺寸）

    % ====================== 3. 按方向筛选轮廓点 ======================
    % 左边缘点：x ≤ x_min + tol
    left_idx = x <= x_min + tol;
    left_pts = contour_pts(left_idx, :);
    % 右边缘点：x ≥ x_max - tol
    right_idx = x >= x_max - tol;
    right_pts = contour_pts(right_idx, :);
    % 上边缘点：y ≤ y_min + tol
    top_idx = y <= y_min + tol;
    top_pts = contour_pts(top_idx, :);
    % 下边缘点：y ≥ y_max - tol
    bottom_idx = y >= y_max - tol;
    bottom_pts = contour_pts(bottom_idx, :);

    % ====================== 4. 边缘点排序+剔除前后20%数据 ======================
    % 4.1 左右边缘点：按y值升序排序，剔除前后20%
    left_pts = process_left_right_pts(left_pts);   % 左边缘点处理
    right_pts = process_left_right_pts(right_pts); % 右边缘点处理
    % 4.2 上下边缘点：按x值升序排序，剔除前后20%
    top_pts = process_top_bottom_pts(top_pts);     % 上边缘点处理
    bottom_pts = process_top_bottom_pts(bottom_pts); % 下边缘点处理

    % ====================== 5. 拟合4条边缘线（原生polyfit） ======================
    % 左边缘线：y = kx + b
    [k_left, b_left] = fit_line(left_pts);
    % 右边缘线
    [k_right, b_right] = fit_line(right_pts);
    % 上边缘线
    [k_top, b_top] = fit_line(top_pts);
    % 下边缘线
    [k_bottom, b_bottom] = fit_line(bottom_pts);

    % 存储边缘线参数
    edge_params.k_left = k_left;
    edge_params.b_left = b_left;
    edge_params.k_right = k_right;
    edge_params.b_right = b_right;
    edge_params.k_top = k_top;
    edge_params.b_top = b_top;
    edge_params.k_bottom = k_bottom;
    edge_params.b_bottom = b_bottom;

    % ====================== 6. 计算边缘线的端点（用于绘制） ======================
    % 左边缘线：覆盖图像高度
    y_left = [1, imgh];
    x_left = (y_left - b_left) ./ k_left;
    % 右边缘线
    y_right = [1, imgh];
    x_right = (y_right - b_right) ./ k_right;
    % 上边缘线：覆盖图像宽度
    x_top = [1, imgw];
    y_top = k_top * x_top + b_top;
    % 下边缘线
    x_bottom = [1, imgw];
    y_bottom = k_bottom * x_bottom + b_bottom;

    % ====================== 7. 计算四条边缘线的交点 ======================
    % 7.1 左上交点：上边缘线 ↔ 左边缘线
    pt_top_left = calc_line_intersection(k_top, b_top, k_left, b_left);
    % 7.2 右上交点：上边缘线 ↔ 右边缘线
    pt_top_right = calc_line_intersection(k_top, b_top, k_right, b_right);
    % 7.3 左下交点：下边缘线 ↔ 左边缘线
    pt_bottom_left = calc_line_intersection(k_bottom, b_bottom, k_left, b_left);
    % 7.4 右下交点：下边缘线 ↔ 右边缘线
    pt_bottom_right = calc_line_intersection(k_bottom, b_bottom, k_right, b_right);

%     % 确保每个交点是1×2的向量
%     pt_top_left = reshape(pt_top_left, 1, 2);
%     pt_top_right = reshape(pt_top_right, 1, 2);
%     pt_bottom_left = reshape(pt_bottom_left, 1, 2);
%     pt_bottom_right = reshape(pt_bottom_right, 1, 2);

    % 整合交点（左上、右上、左下、右下）
    intersection_pts = [pt_top_left; pt_top_right; pt_bottom_left; pt_bottom_right];
    % 边界限制：确保交点在图像范围内
    intersection_pts(:,1) = max(1, min(imgw, intersection_pts(:,1)));
    intersection_pts(:,2) = max(1, min(imgh, intersection_pts(:,2)));

    % ====================== 8. 输出交点结果 ======================
    fprintf('===== 四条边缘线的交点坐标 =====\n');
    fprintf('左上交点：x=%.2f, y=%.2f\n', intersection_pts(1,1), intersection_pts(1,2));
    fprintf('右上交点：x=%.2f, y=%.2f\n', intersection_pts(2,1), intersection_pts(2,2));
    fprintf('左下交点：x=%.2f, y=%.2f\n', intersection_pts(3,1), intersection_pts(3,2));
    fprintf('右下交点：x=%.2f, y=%.2f\n', intersection_pts(4,1), intersection_pts(4,2));

    % ====================== 9. 可视化结果 ======================
    if showpic
    figure('Color','white');
    % 显示mask
    subplot(1,2,1);
    imshow(mask);
    title('原始mask');

    % 显示mask+4条边缘线+交点
    subplot(1,2,2);
    imshow(mask); hold on;
    % 绘制四条边缘线
    plot(x_left, y_left, 'r-', 'LineWidth', 2);          % 左边缘线（红色）
    plot(x_right, y_right, 'b-', 'LineWidth', 2);        % 右边缘线（蓝色）
    plot(x_top, y_top, 'g-', 'LineWidth', 2);            % 上边缘线（绿色）
    plot(x_bottom, y_bottom, 'y-', 'LineWidth', 2);      % 下边缘线（黄色）
    % 绘制交点（黑色实心圆，大小10）
    scatter(intersection_pts(:,1), intersection_pts(:,2), 10, 'k', 'filled');
    % 标注交点名称
    text(intersection_pts(1,1)+5, intersection_pts(1,2)+5, '左上', 'Color','k');
    text(intersection_pts(2,1)+5, intersection_pts(2,2)+5, '右上', 'Color','k');
    text(intersection_pts(3,1)+5, intersection_pts(3,2)+5, '左下', 'Color','k');
    text(intersection_pts(4,1)+5, intersection_pts(4,2)+5, '右下', 'Color','k');
    title('mask+上下左右边缘线+交点');
    hold off;
    end
end

% 子函数1：处理左右边缘点（按y值排序，剔除前后20%）
function pts = process_left_right_pts(pts)
    if size(pts,1) < 2
        return;
    end
    % 按y值（第二列）升序排序
    [~, idx] = sort(pts(:,2));
    pts = pts(idx, :);
    % 剔除前后20%的数据
    pts = remove_percent_data(pts, 0.2);
end

% 子函数2：处理上下边缘点（按x值排序，剔除前后20%）
function pts = process_top_bottom_pts(pts)
    if size(pts,1) < 2
        return;
    end
    % 按x值（第一列）升序排序
    [~, idx] = sort(pts(:,1));
    pts = pts(idx, :);
    % 剔除前后20%的数据
    pts = remove_percent_data(pts, 0.2);
end

% 子函数3：剔除前后指定比例的数据（如0.2表示20%）
function pts = remove_percent_data(pts, ratio)
    n = size(pts,1);
    if n < 2 || ratio <= 0 || ratio >= 0.5  % 避免剔除后无点或剔除过多
        return;
    end
    % 计算需要剔除的点数（四舍五入）
    remove_num = round(n * ratio);
    % 剔除前remove_num个和后remove_num个点
    if 2*remove_num < n  % 确保剩余点数量≥1
        pts = pts(remove_num+1 : end-remove_num, :);
    end
end

% 子函数4：拟合直线（y = kx + b）
function [k, b] = fit_line(pts)
    if size(pts,1) < 2
        k = 0; b = 0;
        return;
    end
    x = pts(:,1);
    y = pts(:,2);
    p = polyfit(x, y, 1);
    k = p(1);  % 斜率
    b = p(2);  % 截距
end

% 子函数5：计算两条直线的交点（直线1：y=k1x+b1；直线2：y=k2x+b2）
function [pxy] = calc_line_intersection(k1, b1, k2, b2)
    if abs(k1 - k2) < 1e-6  % 平行
        x = 0; y = 0;
        warning('两条直线平行，交点设为(0,0)');
    elseif abs(k1) > 1e6  % 直线1垂直
        x = -b1 / k1;
        y = k2 * x + b2;
    elseif abs(k2) > 1e6  % 直线2垂直
        x = -b2 / k2;
        y = k1 * x + b1;
    else  % 常规情况
        x = (b2 - b1) / (k1 - k2);
        y = k1 * x + b1;
    end
    % 强制确保x、y是标量（避免数组）
    x = scalar(x);
    y = scalar(y);
    pxy = [x, y];
end

% 辅助函数：将输入转为标量（避免数组）
function val = scalar(val)
    if isempty(val)
        val = 0;
    elseif numel(val) > 1
        val = val(1);
    end
end