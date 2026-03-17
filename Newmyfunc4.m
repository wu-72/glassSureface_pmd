
%2024/0517: 优化函数 Newmyfunc3
% 功能：计算假设空间点的误差，用于优化求解。
% 核心改动：移除了对 phase_v 和 phase_h 的依赖，改用纯几何和相机参数反推屏幕点。
% 输入：
%   h_init: 猜测的相机1到空间点的距离。
%   ii: 当前处理的相机1像素索引。
%   camera_center1/2: 相机1/2的光心世界坐标。
%   corrScreenPixel_W1: 相机1看到的屏幕对应点的世界坐标。
%   IncidenceVec_C1: 相机1到其CCD像素的单位方向向量矩阵。
%   PointClowd_CCD2_Plane: 相机2像平面的拟合平面方程。
%   PointClowd_LCD2_Plane: LCD屏幕平面的拟合平面方程。
%   kc_right: 相机2的畸变系数。
%   insParam_rightC: 相机2的内参矩阵。
%   extParamC2: 相机2的外参矩阵。
%   insParamScreen: 屏幕的内参（模拟）。
%   extParamScreen: 屏幕的外参。
%   其他参数(fringe_freqs等)：为保持接口兼容而保留，本版本暂未使用。
% 输出：
%   err_LCD2: 两种方法计算出的屏幕交点之间的欧氏距离误差。



function err_LCD2 = Newmyfunc4(h_init, ii, ...
    camera_center1, camera_center2, corrScreenPixel_W1, IncidenceVec_C1, ...
    PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, ...
    kc_right, insParam_rightC, extParamC2, insParamScreen, extParamScreen, ...
    sumRow_screen, sumColumn_screen, CCD_Centroid_W2, CCD_Centroid_W1) 

    %% 1. 计算假设的空间点和其法向量
    Measured_Point_W_C1 = camera_center1 + h_init .* IncidenceVec_C1(ii, :);
    ReflectionVec1 = (corrScreenPixel_W1(ii, :) - Measured_Point_W_C1) / norm(corrScreenPixel_W1(ii, :) - Measured_Point_W_C1);
    Normal_C1 = (ReflectionVec1 - IncidenceVec_C1(ii, :)) / norm(ReflectionVec1 - IncidenceVec_C1(ii, :));

    %% 2. 模拟光线从空间点到相机2，并反推屏幕点 (核心逻辑)
    % 2.1 计算从空间点到相机2光心的单位入射向量
    IncidenceVec_C2 = (camera_center2 - Measured_Point_W_C1) / norm(camera_center2 - Measured_Point_W_C1);

    % 2.2 计算该光线与相机2像平面的交点 (世界坐标)
    coeff_CCD2 = PointClowd_CCD2_Plane.Parameters;
    t_CCD2 = -(coeff_CCD2(4) + dot(coeff_CCD2(1:3), Measured_Point_W_C1)) / dot(coeff_CCD2(1:3), IncidenceVec_C2);
    intersection_point_CCD2_W = Measured_Point_W_C1 + t_CCD2 * IncidenceVec_C2;

    % 2.3 将像平面交点从世界坐标转换到相机2的像素坐标 (无畸变)
    Cam2pixel2D_query = ConvertWorldCoordinate2Pixel(intersection_point_CCD2_W, insParam_rightC, extParamC2, 0);

  
%     X = Cam2pixel2D_query(1);
%     Y = Cam2pixel2D_query(2);
%     W = Cam2pixel2D_query(3);
%     
%     % 转换为非齐次坐标 (x, y)
%     % 为了避免除以零的错误，可以加一个小的判断
%     if W ~= 0
%         x = X / W;
%         y = Y / W;
%     else
%         error('齐次坐标的最后一个元素 W 不能为零。');
%     end
%     
%     % 构建一个 1x2 的非齐次像素坐标向量，用于输入 distort 函数
%     Cam2pixel2D_query = [x, y];

    distorted_output = distort(Cam2pixel2D_query, kc_right, insParam_rightC);
    
    % b. 处理 distort 的输出:
    %    如果输出是 3 元素向量（齐次坐标 [x, y, 1]），则只取前两个元素
    if numel(distorted_output) == 3
        distorted_pixel = distorted_output(1:2);
    else
        distorted_pixel = distorted_output;
    end
    
    % c. 确保最终的畸变像素坐标是一个 1x2 的行向量
    query_point_dis = reshape(distorted_pixel, 1, 2);
    % -------------------------------------------------------------------

    % 2.5 从畸变的像素坐标反推到屏幕上的世界坐标
    % a. 去畸变 (undistort 通常需要 Nx2 矩阵)
    undistorted_pixel = undistort(query_point_dis', kc_right, insParam_rightC);
    undistorted_pixel = undistorted_pixel';
    % b. 像素坐标 -> 相机坐标系下的射线 (归一化图像平面)
    x_normalized = (undistorted_pixel(1, 1) - insParam_rightC(1,3)) / insParam_rightC(1,1);
    y_normalized = (undistorted_pixel(1, 2) - insParam_rightC(2,3)) / insParam_rightC(2,2);
    ray_dir_cam = [x_normalized, y_normalized, 1];
    ray_dir_cam = ray_dir_cam / norm(ray_dir_cam);

    % c. 相机坐标系 -> 世界坐标系
    R_c2 = extParamC2(1:3, 1:3); 
    T_c2 = extParamC2(1:3, 4);  
    ray_dir_world = R_c2 * ray_dir_cam';

    % d. 求射线与屏幕平面的交点 (即光路1的屏幕点)
    coeff_LCD2 = PointClowd_LCD2_Plane.Parameters;
    denominator = dot(coeff_LCD2(1:3), ray_dir_world);
    if abs(denominator) < 1e-10
        err_LCD2 = 1e6; % 光线与屏幕平行，返回大误差
        return;
    end
    t_screen = -(coeff_LCD2(4) + dot(coeff_LCD2(1:3), camera_center2')) / denominator;
    corrScreenPixel_W = camera_center2' + t_screen * ray_dir_world;

    %% 3. 计算从空间点直接反射到屏幕的几何交点
    ReflectingVec2 = 2 * dot(IncidenceVec_C2, Normal_C1) * Normal_C1 - IncidenceVec_C2;
    ReflectingVec2 = ReflectingVec2 / norm(ReflectingVec2);

    denominator = dot(coeff_LCD2(1:3), ReflectingVec2);
    if abs(denominator) < 1e-10
        err_LCD2 = 1e6; % 反射光线与屏幕平行，返回大误差
        return;
    end
    t_LCD2 = -(coeff_LCD2(4) + dot(coeff_LCD2(1:3), Measured_Point_W_C1)) / denominator;
    intersection_point_LCD2 = Measured_Point_W_C1 + t_LCD2 * ReflectingVec2;

    %% 4. 计算最终误差
    err_LCD2 = norm(intersection_point_LCD2 - corrScreenPixel_W);
   