%2024/0517:更高精度更快的优化函数:Newmyfunc2,计算C2相机屏幕的误差，先设W1,然后根据C1相机找到的屏幕对应点计算n1。
% 然后找到C2相机的对应点，P2，P2W1再根据n1计算S2，计算理想S2和S2的差距。
% P1,C1,W1,C2 -> P2,S1。P2,C2 ->S2对比P2S2。
%入射光线方向向量IncidenceVec_C1(矩阵),Tracing_Point_W1(矩阵)
%%0512：C1相机使用原像素，C2相机插值，屏幕也插值, 利用光学知识的非搜索的算法
%% Begin!-------------------------------------------------------------------
function err_LCD2 = Newmyfunc3_spoint(h_init,ii, ...
    camera_center1,camera_center2,corrScreenPixel_W1,IncidenceVec_C1, ...
    PointClowd_CCD2_Plane,PointClowd_LCD2_Plane, ...
    kc_right,insParam_rightC, extParamC2,insParamScreen, extParamScreen, ...
     sumRow_screen, sumColumn_screen,ccd_points, screen_points) 
%% C1法向量计算
% 第一个上表面工件交点（初值）(单点)
Measured_Point_W_C1 = camera_center1 + h_init .* IncidenceVec_C1(ii,:); % 方向向量乘距离等于坐标
% 反射光线计算
ReflectionVec1 = (corrScreenPixel_W1(ii, :)-Measured_Point_W_C1)/...
norm(corrScreenPixel_W1(ii, :)-Measured_Point_W_C1);
% 法向量计算（反射光减入射光)
Normal_C1 = (ReflectionVec1-IncidenceVec_C1(ii, :))/...
norm(ReflectionVec1-IncidenceVec_C1(ii, :));
%% C2重投影点计算
% CCD2入射光线IncidenceVec_C2
IncidenceVec_C2 = (camera_center2-Measured_Point_W_C1)/...
norm(camera_center2-Measured_Point_W_C1);
coefficients = PointClowd_CCD2_Plane.Parameters;
% 理想情况下与CCD2的像平面交点intersection_point_CCD2
t = -(coefficients(4)+coefficients(1)*Measured_Point_W_C1(1)+coefficients(2)*Measured_Point_W_C1(2)+coefficients(3)*Measured_Point_W_C1(3))/...
(coefficients(1)*IncidenceVec_C2(1)+coefficients(2)*IncidenceVec_C2(2)+coefficients(3)*IncidenceVec_C2(3));
intersection_point_CCD2 = Measured_Point_W_C1 + t * IncidenceVec_C2;
% 计算CCD2假设交点的3D坐标映射到2D像素坐标
Cam2pixel2D_query = ConvertWorldCoordinate2Pixel(intersection_point_CCD2,insParam_rightC,extParamC2,0);

% 加畸变找到真实的像素index(像平面坐标)
query_point_dis = distort(Cam2pixel2D_query, kc_right, insParam_rightC);
% ccd_to_screen_lookup=create_ccd_to_screen_lookup(ccd_points,screen_points);
%% === 修改部分：使用查找表插值获取屏幕坐标 ===
% 方法1：使用查找表进行插值（推荐）
if exist('ccd_to_screen_lookup', 'var') && ~isempty(ccd_to_screen_lookup)
    % 使用查找表插值
    corrScreenPixel = interpolate_ccd_to_screen(query_point_dis, ccd_to_screen_lookup, 'linear');
else
    % 方法2：如果没有查找表，使用四邻域插值
    corrScreenPixel = interpolate_from_neighbors(query_point_dis, ccd_points, screen_points);
end

% 确保屏幕像素坐标在合理范围内
corrScreenPixel(1) = max(1, min(round(corrScreenPixel(1)), sumRow_screen));
corrScreenPixel(2) = max(1, min(round(corrScreenPixel(2)), sumColumn_screen));

% 计算假设点的2D屏幕坐标的3D坐标映射
corrScreenPixel_W = ConvertPixel2WorldSystem(corrScreenPixel',inv(insParamScreen),extParamScreen,1)';

% 根据Normal_C1计算C2反射光线ReflectingVec2：
ReflectingVec2 = 2 * dot(IncidenceVec_C2, Normal_C1) * Normal_C1 - IncidenceVec_C2;

% 计算反射光向量和屏幕平面的交点,假设的点与LCD2的像平面交点intersection_point_LCD2
coefficients = PointClowd_LCD2_Plane.Parameters;
t = -(coefficients(4)+coefficients(1)*Measured_Point_W_C1(1)+coefficients(2)*Measured_Point_W_C1(2)+coefficients(3)*Measured_Point_W_C1(3))/...
(coefficients(1)*ReflectingVec2(1)+coefficients(2)*ReflectingVec2(2)+coefficients(3)*ReflectingVec2(3));
intersection_point_LCD2 = Measured_Point_W_C1 + t * ReflectingVec2;

%% 计算用n1计算的理想LCD2交点intersection_point_LCD2与实际LCD2交点corrScreenPixel_W的欧式距离误差
err_LCD2 = norm(intersection_point_LCD2 - corrScreenPixel_W);


% 光路图
% %% 修正后的光路图绘制（C2视角）
% figure('Name','CCD2视角光路图'); hold on; axis equal; grid on;
% % 1. 绘制基础元素
% plot3(camera_center2(1), camera_center2(2), camera_center2(3), 'k*', 'MarkerSize',10, 'DisplayName','C2相机光心');
% plot3(Measured_Point_W_C1(1), Measured_Point_W_C1(2), Measured_Point_W_C1(3), 'bo', 'MarkerSize',8, 'DisplayName','工件表面点');
% plot3(intersection_point_CCD2(1), intersection_point_CCD2(2), intersection_point_CCD2(3), 'ro', 'MarkerSize',6, 'DisplayName','C2像平面交点');
% plot3(corrScreenPixel_W(1), corrScreenPixel_W(2), corrScreenPixel_W(3), 'go', 'MarkerSize',6, 'DisplayName','实际屏幕点');
% plot3(intersection_point_LCD2(1), intersection_point_LCD2(2), intersection_point_LCD2(3), 'r*', 'MarkerSize',8, 'DisplayName','理论屏幕交点');
% 
% % 2. 绘制光线（带箭头，长度为实际距离）
% % C2相机→工件点（入射光）
% quiver3(camera_center2(1), camera_center2(2), camera_center2(3), ...
%     Measured_Point_W_C1(1)-camera_center2(1), ...
%     Measured_Point_W_C1(2)-camera_center2(2), ...
%     Measured_Point_W_C1(3)-camera_center2(3), ...
%     'Color','b', 'DisplayName','C2入射光');
% % 工件点→C2像平面（折射/投影光）
% quiver3(Measured_Point_W_C1(1), Measured_Point_W_C1(2), Measured_Point_W_C1(3), ...
%     intersection_point_CCD2(1)-Measured_Point_W_C1(1), ...
%     intersection_point_CCD2(2)-Measured_Point_W_C1(2), ...
%     intersection_point_CCD2(3)-Measured_Point_W_C1(3), ...
%     'Color','r', 'DisplayName','工件→C2像平面');
% % 工件点→屏幕（反射光）
% quiver3(Measured_Point_W_C1(1), Measured_Point_W_C1(2), Measured_Point_W_C1(3), ...
%     intersection_point_LCD2(1)-Measured_Point_W_C1(1), ...
%     intersection_point_LCD2(2)-Measured_Point_W_C1(2), ...
%     intersection_point_LCD2(3)-Measured_Point_W_C1(3), ...
%     'Color','g', 'DisplayName','C2反射光（理论）');
% % 工件表面法向量
% quiver3(Measured_Point_W_C1(1), Measured_Point_W_C1(2), Measured_Point_W_C1(3), ...
%     Normal_C1(1)*50, Normal_C1(2)*50, Normal_C1(3)*50, ...
%     'Color','m', 'DisplayName','工件法向量');
% 
% % 3. 图例与标注
% xlabel('X'); ylabel('Y'); zlabel('Z');
% title('CCD2视角光路追踪');
% legend('Location','best');
% hold off;
% 
% %% 修正后的光路图绘制（C1视角）
% figure('Name','CCD1视角光路图'); hold on; axis equal; grid on;
% % 1. 绘制基础元素
% plot3(camera_center1(1), camera_center1(2), camera_center1(3), 'k*', 'MarkerSize',10, 'DisplayName','C1相机光心');
% plot3(Measured_Point_W_C1(1), Measured_Point_W_C1(2), Measured_Point_W_C1(3), 'bo', 'MarkerSize',8, 'DisplayName','工件表面点');
% plot3(corrScreenPixel_W1(ii,1), corrScreenPixel_W1(ii,2), corrScreenPixel_W1(ii,3), 'ro', 'MarkerSize',6, 'DisplayName','C1对应屏幕点');
% 
% % 2. 绘制光线
% % C1相机→工件点（入射光）
% quiver3(camera_center1(1), camera_center1(2), camera_center1(3), ...
%     Measured_Point_W_C1(1)-camera_center1(1), ...
%     Measured_Point_W_C1(2)-camera_center1(2), ...
%     Measured_Point_W_C1(3)-camera_center1(3), ...
%     'Color','b', 'DisplayName','C1入射光');
% % 工件点→屏幕（反射光）
% quiver3(Measured_Point_W_C1(1), Measured_Point_W_C1(2), Measured_Point_W_C1(3), ...
%     corrScreenPixel_W1(ii,1)-Measured_Point_W_C1(1), ...
%     corrScreenPixel_W1(ii,2)-Measured_Point_W_C1(2), ...
%     corrScreenPixel_W1(ii,3)-Measured_Point_W_C1(3), ...
%     'Color','r', 'DisplayName','C1反射光');
% % 工件表面法向量
% quiver3(Measured_Point_W_C1(1), Measured_Point_W_C1(2), Measured_Point_W_C1(3), ...
%     Normal_C1(1)*50, Normal_C1(2)*50, Normal_C1(3)*50, ...
%     'Color','m', 'DisplayName','工件法向量');
% 
% % 3. 图例与标注
% xlabel('X'); ylabel('Y'); zlabel('Z');
% title('CCD1视角光路追踪');
% legend('Location','best');
% hold off;


end

%% 查找表插值函数
function screen_pixel = interpolate_ccd_to_screen(ccd_pixel, lookup_table, method)
    % 使用查找表从CCD像素坐标插值到屏幕像素坐标
    % 输入：
    %   ccd_pixel: CCD相机像素坐标 [x, y]
    %   lookup_table: 查找表结构体
    %   method: 插值方法 ('nearest', 'linear', 'cubic')
    % 输出：
    %   screen_pixel: 屏幕像素坐标 [x, y]
    
    if nargin < 3
        method = 'linear';
    end
    
    % 提取查找表数据
    ccd_points = lookup_table.ccd_points;    % N×2矩阵
    screen_points = lookup_table.screen_points; % N×2矩阵
    
    % 边界检查
    if ccd_pixel(1) < min(ccd_points(:,1)) || ccd_pixel(1) > max(ccd_points(:,1)) || ...
       ccd_pixel(2) < min(ccd_points(:,2)) || ccd_pixel(2) > max(ccd_points(:,2))
        warning('查询点 (%.2f, %.2f) 超出查找表范围，使用最近邻插值', ccd_pixel(1), ccd_pixel(2));
        method = 'nearest';
    end
    
    switch lower(method)
        case 'nearest'
            % 最近邻插值
            distances = sqrt((ccd_points(:,1) - ccd_pixel(1)).^2 + ...
                           (ccd_points(:,2) - ccd_pixel(2)).^2);
            [~, idx] = min(distances);
            screen_pixel = screen_points(idx, :);
            
        case 'linear'
            % 双线性插值
            screen_pixel = bilinear_interpolation(ccd_pixel, ccd_points, screen_points);
            
        case 'cubic'
            % 双三次插值
            screen_pixel = bicubic_interpolation(ccd_pixel, ccd_points, screen_points);
            
        otherwise
            error('不支持的插值方法: %s', method);
    end
end

%% 双线性插值实现
function result = bilinear_interpolation(query_point, ccd_points, screen_points)
    % 双线性插值
    x_query = query_point(1);
    y_query = query_point(2);
    
    % 找到四个最近的邻域点
    [neighbors, weights] = find_bilinear_neighbors(query_point, ccd_points);
    
    % 计算加权平均值
    result_x = sum(screen_points(neighbors, 1) .* weights);
    result_y = sum(screen_points(neighbors, 2) .* weights);
    
    result = [result_x, result_y];
end

%% 查找双线性插值的四个邻域点
function [neighbors, weights] = find_bilinear_neighbors(query_point, ccd_points)
    x_query = query_point(1);
    y_query = query_point(2);
    
    % 分离x和y坐标
    x_coords = ccd_points(:, 1);
    y_coords = ccd_points(:, 2);
    
    % 找到最近的x坐标
    [sorted_x, x_idx] = sort(x_coords);
    x_lower_idx = find(sorted_x <= x_query, 1, 'last');
    x_upper_idx = find(sorted_x >= x_query, 1, 'first');
    
    if isempty(x_lower_idx) || isempty(x_upper_idx)
        % 如果超出范围，使用最近的两个点
        [~, x_idx_sorted] = sort(abs(x_coords - x_query));
        neighbors = x_idx_sorted(1:4);
        weights = ones(4,1)/4;
        return;
    end
    
    % 找到最近的y坐标
    [sorted_y, y_idx] = sort(y_coords);
    y_lower_idx = find(sorted_y <= y_query, 1, 'last');
    y_upper_idx = find(sorted_y >= y_query, 1, 'first');
    
    if isempty(y_lower_idx) || isempty(y_upper_idx)
        [~, y_idx_sorted] = sort(abs(y_coords - y_query));
        neighbors = y_idx_sorted(1:4);
        weights = ones(4,1)/4;
        return;
    end
    
    % 获取四个角点的索引
    x_lower = sorted_x(x_lower_idx);
    x_upper = sorted_x(x_upper_idx);
    y_lower = sorted_y(y_lower_idx);
    y_upper = sorted_y(y_upper_idx);
    
    % 找到对应的点索引
    neighbors = [];
    weights = [];
    
    % 检查四个角点是否存在
    corner_points = [x_lower, y_lower; x_lower, y_upper; x_upper, y_lower; x_upper, y_upper];
    for i = 1:4
        dist = sqrt((x_coords - corner_points(i,1)).^2 + (y_coords - corner_points(i,2)).^2);
        [min_dist, idx] = min(dist);
        if min_dist < 1e-6 % 容差
            neighbors(end+1) = idx;
            % 计算权重（基于距离倒数）
            dx = abs(corner_points(i,1) - x_query);
            dy = abs(corner_points(i,2) - y_query);
            weights(end+1) = 1 / (dx + dy + eps);
        end
    end
    
    % 归一化权重
    if ~isempty(weights)
        weights = weights / sum(weights);
    else
        % 如果没有找到合适的点，使用最近的点
        distances = sqrt((x_coords - x_query).^2 + (y_coords - y_query).^2);
        [~, sorted_idx] = sort(distances);
        neighbors = sorted_idx(1:min(4, length(sorted_idx)));
        weights = ones(length(neighbors), 1) / length(neighbors);
    end
end

%% 四邻域插值函数（无查找表时使用）
function screen_pixel = interpolate_from_neighbors(ccd_pixel, ccd_points, screen_points)
    % 直接从已知的CCD点和屏幕点进行插值
    % 输入：
    %   ccd_pixel: 查询的CCD像素坐标
    %   ccd_points: 所有已知的CCD点坐标
    %   screen_points: 对应的屏幕点坐标
    
    % 找到最近的4个点
    distances = sqrt((ccd_points(:,1) - ccd_pixel(1)).^2 + ...
                    (ccd_points(:,2) - ccd_pixel(2)).^2);
    
    [sorted_dist, sorted_idx] = sort(distances);
    nearest_idx = sorted_idx(1:min(4, length(sorted_idx)));
    
    % 使用距离倒数作为权重
    weights = 1 ./ (sorted_dist(nearest_idx) + eps);
    weights = weights / sum(weights);
    
    % 加权平均
    screen_x = sum(screen_points(nearest_idx, 1) .* weights);
    screen_y = sum(screen_points(nearest_idx, 2) .* weights);
    
    screen_pixel = [screen_x, screen_y];
end

%% 创建查找表的函数
function lookup_table = create_ccd_to_screen_lookup(ccd_points, screen_points)
    % 创建CCD到屏幕的查找表
    % 输入：
    %   ccd_points: N×2矩阵，CCD相机像素坐标
    %   screen_points: N×2矩阵，对应的屏幕像素坐标
    % 输出：
    %   lookup_table: 查找表结构体
    
    lookup_table.ccd_points = ccd_points;
    lookup_table.screen_points = screen_points;
    lookup_table.num_points = size(ccd_points, 1);
    lookup_table.creation_date = datetime;
    lookup_table.x_range = [min(ccd_points(:,1)), max(ccd_points(:,1))];
    lookup_table.y_range = [min(ccd_points(:,2)), max(ccd_points(:,2))];
end



%% 光路图
% figure;hold on;
% scatter3(leftCPixel2_around(:,1),leftCPixel2_around(:,2),phase_h_around,"b.");
% scatter3(Cam2pixel2D_query(:,1),Cam2pixel2D_query(:,2),phase_h,"r.")
% % 总光路图绘制CCD2视角
% figure; hold on;axis equal;title("CCD2总光路图");
%     plot3(intersection_point_CCD2(1),intersection_point_CCD2(2),intersection_point_CCD2(3),'ro');%理想CCD2像平面交点
% %     plot3(CCD_Centroid_W2(min_Dist_CCD2_idx,1),CCD_Centroid_W2(min_Dist_CCD2_idx,2),CCD_Centroid_W2(min_Dist_CCD2_idx,3),'b*');%实际匹配的交点
%     plot3(CCD_Centroid_W2(:,1),CCD_Centroid_W2(:,2),CCD_Centroid_W2(:,3),'g.');%CCD2平面
%     plot3(camera_center2(1),camera_center2(2),camera_center2(3),'k*');%CCD2光心
%     plot3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3),'bo');%测量工件点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), IncidenceVec_C2(1),IncidenceVec_C2(2),IncidenceVec_C2(3),norm(Measured_Point_W_C1-camera_center2));
%     plot3(corrScreenPixel_W2(:,1),corrScreenPixel_W2(:,2) ,corrScreenPixel_W2(:,3) ,'b.'); %CCD2对应的LCD全部点
%     plot3(corrScreenPixel_W(:,1),corrScreenPixel_W(:,2),corrScreenPixel_W(:,3),'ro'); %CCD2在假设工件点位置对应的LCD点
%     plot3(intersection_point_LCD2(1),intersection_point_LCD2(2),intersection_point_LCD2(3),"r*")%根据n1算出来的LCD2交点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), ReflectingVec2(1),ReflectingVec2(2),ReflectingVec2(3),norm(Measured_Point_W_C1-intersection_point_LCD2));
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), Normal_C1(1),Normal_C1(2),Normal_C1(3),50); %C1的法向量
%     hold off;
% % 总光路图绘制CCD1视角
% figure; hold on;axis equal;title("CCD1总光路图");
% %     plot3(CCD_Centroid_W1(ii,1),CCD_Centroid_W1(ii,2),CCD_Centroid_W1(ii,3),'b*');%CCD1像平面起始点
% %     plot3(CCD_Centroid_W1(:,1),CCD_Centroid_W1(:,2),CCD_Centroid_W1(:,3),'g.');%CCD1像平面
%     plot3(camera_center1(1),camera_center1(2),camera_center1(3),'k*');%CCD1光心
%     plot3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3),'bo');%测量工件点
%     quiver3(camera_center1(1),camera_center1(2),camera_center1(3), IncidenceVec_C1(ii,1),IncidenceVec_C1(ii,2),IncidenceVec_C1(ii,3),norm(Measured_Point_W_C1-camera_center1));
%     plot3(corrScreenPixel_W1(:,1),corrScreenPixel_W1(:,2) ,corrScreenPixel_W1(:,3) ,'b.'); %CCD1对应的LCD全部点
%     plot3(corrScreenPixel_W1(ii,1),corrScreenPixel_W1(ii,2),corrScreenPixel_W1(ii,3),'ro'); %CCD1在假设工件点位置对应的LCD点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), ReflectionVec1(1),ReflectionVec1(2),ReflectionVec1(3),norm(Measured_Point_W_C1-corrScreenPixel_W1(ii,:)));
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), Normal_C1(1),Normal_C1(2),Normal_C1(3),50);
%     hold off;
%
%end