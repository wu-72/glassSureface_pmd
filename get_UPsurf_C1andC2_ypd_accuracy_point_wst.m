function [Ray_length_best_rec, err_best_rec, Measured_Point_W_Best] = get_UPsurf_C1andC2_ypd_accuracy_point_wst...
    (ccd1_3d, ccd2_3d, screen_3d,  ...
    camera_center1, camera_center2, ...
    Ray_length_range)
    % 2024/05/17:CODE:PeideYang
    %{
    变量名说明：
    输入变量：
    Camera_Center_W1: 相机1的光心三维坐标
    Camera_Center_W2: 相机2的光心三维坐标
    CCD_Centroid_W1: CCD1像素相对于世界坐标系的三维位置
    CCD_Centroid_W2：CCD2像素相对于世界坐标系的三维位置
    Screen_Centroid_W_C1,1相机看到的屏幕对应点的世界坐标
    Screen_Centroid_W_C2,2相机看到的屏幕对应点的世界坐标
    输出变量：
    Ray_length_best_rec: CCD1的光线长度
    err_best_rec：损失
    Measured_Point_W_Best: 待测件世界坐标系下的点云
    Ray_length_range:光线长度的优化范围
    %}
    
    %ypd231221
    %开发指南：
    % 定义可行区间[a，b]，对相机C1的每个点逐个做计算。
    % 首先判断点在不在可行区间内，是否是坏点，------在计算可行区间内采样n个点包括区间端点，
    % 如果损失函数单调，或者全是2，则是坏点，否则损失函数最小的点作为h_init
    % 使用matlab最优化来优化h，
    % 经仿真验证Newmyfunc3没有问题


    %% 输入参数说明：
% kc_C1: CCD1畸变系数 [k1,k2,p1,p2,k3]（径向+切向畸变）
% kc_C2: CCD2畸变系数 [k1,k2,p1,p2,k3]
% 
% %% 1. 对CCD像素点进行畸变校正
% % CCD1原始像素→无畸变像素
% ccd1_pixel_undist_t = undistort(ccd1_pixel, kc_left, insParamC1);%去畸变
% % CCD2原始像素→无畸变像素
% ccd2_pixel_undist_t = undistort(ccd2_pixel, kc_right, insParamC2);%去畸变
% 
% %% 2. 校正后的像素点转世界坐标系射线方向（入射光）
% % CCD1无畸变像素→世界坐标系入射光线方向
% ccd1_pixel_undist=ccd1_pixel_undist_t';
% % ccd1_pixel_undist=[ccd1_pixel_undist-1,ones(size(ccd1_pixel_undist,1),1)];
% ccd1_3d = ConvertPixel2WorldSystem(ccd1_pixel_undist', inv(insParamC1), extParamC1, 0)'; 
 IncidenceVec_C1 = get_IncidenceVec_ypd(camera_center1, ccd1_3d);
% 
% % CCD2无畸变像素→世界坐标系入射光线方向
% ccd2_pixel_undist=ccd2_pixel_undist_t';
% % ccd2_pixel_undist=[ccd2_pixel_undist-1,ones(size(ccd2_pixel_undist,1),1)];
% ccd2_3d = ConvertPixel2WorldSystem(ccd2_pixel_undist', inv(insParamC2), extParamC2, 0)'; 
IncidenceVec_C2 = get_IncidenceVec_ypd(camera_center2, ccd2_3d);
% 
% % 屏幕像素点→世界坐标系三维点（屏幕一般无畸变，无需校正）
% screen_pixel=[screen_pixel,zeros(size(screen_pixel,1),1)];
% screen_3d=ConvertPixel2WorldSystem(screen_pixel',inv(insParamScreen),extParamScreen,1)';
 
%——————————————————————————单点测试目标函数是否为单峰函数wst——————————————————————————————————————
% -------------------------- 1. 密集采样并计算误差 --------------------------
% 生成采样点（1000个，数量越多曲线越平滑）
num_samples = 1500;
Ray_length_samples = linspace(Ray_length_range(1),Ray_length_range(2), num_samples);

% 预分配误差数组
errors = zeros(1, num_samples);
t_start = datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');  % 开始时间（带毫秒）
% 循环计算每个采样点的误差

for i = 1:num_samples
    % 调用Newmyfunc3计算当前Ray_length对应的误差
    errors(i) = Newmyfunc3_spoint_wst(Ray_length_samples(i), 1500, ...
    IncidenceVec_C1, IncidenceVec_C2, screen_3d, ...
    camera_center1, camera_center2) ;

end
t_end = datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');    % 结束时间
elapsed_time = seconds(t_end - t_start);  % 转换为秒
fprintf('单点目标函数运行时间：%.3f 秒\n', elapsed_time);
% -------------------------- 2. 绘制误差曲线并判断单峰/多峰 --------------------------
figure;
plot(Ray_length_samples, errors, 'b-', 'LineWidth', 1.5);
xlabel('Ray_length（光线长度）');
ylabel('误差值（由Newmyfunc3计算）');
title('目标函数误差曲线（判断单峰/多峰）');
grid on;
hold on;

% 标记局部极值点（辅助判断）
[~, locs] = findpeaks(errors);  % 找局部最大值（误差曲线的“山峰”）
plot(Ray_length_samples(locs), errors(locs), 'ro', 'MarkerSize', 6);  % 红色圆点标记

[~, locs_valley] = findpeaks(-errors);  % 找局部最小值（误差曲线的“谷底”）
plot(Ray_length_samples(locs_valley), errors(locs_valley), 'go', 'MarkerSize', 6);  % 绿色圆点标记

legend('误差曲线', '局部最值', '局部最值');

%————————————————————————————————————测试结束wst————————————————————————————-————————————————————
 %使用parfor加速，可视化
hbar = parfor_progressbar(size(ccd1_3d, 1),'Calculating, Please wait...'); %create the progress bar
    % 全局最优(推荐)
SearchAgents = 10;
Max_iteration = 15;
dim = 1;
parfor C1_pixel_calculating_idx = 1:(size(ccd1_3d, 1))%遍历每一个CCD1像素，当前计算的C1相机点代号idx parfor加速
    hbar.iterate(1); % update progress by one iteration
    % 定义目标函数：输入初始高度x，当前计算点代号，输出err
    fobj = @(Ray_length)Newmyfunc3_spoint_wst(Ray_length, C1_pixel_calculating_idx, ...
    IncidenceVec_C1, IncidenceVec_C2, screen_3d, ...
    camera_center1, camera_center2) ;
      % 使用WOA算法
%       [Best_score,Best_pos,~] = WOA(SearchAgents,Max_iteration,Ray_length_range(1),Ray_length_range(2),dim,fobj);
%       % if isnan(Best_pos) || Best_score > some_threshold
%       %     Ray_length_best_rec(C1_pixel_calculating_idx) = NaN;
%       %     err_best_rec(C1_pixel_calculating_idx) = NaN;
%       %     continue;
%       % end
%       % 记录结果
%       Ray_length_best_rec(C1_pixel_calculating_idx) = Best_pos;
%       err_best_rec(C1_pixel_calculating_idx) = Best_score; 
            % 使用黄金分割法+二次函数拟合法
    options = optimset('Display', 'off', "TolX", 1e-8, 'FunValCheck', "off");  % 设置显示迭代过程
    [Ray_length_best, err_best] = fminbnd(fobj, Ray_length_range(1),Ray_length_range(2), options); 
    % 记录结果
    Ray_length_best_rec(C1_pixel_calculating_idx) = Ray_length_best;
    err_best_rec(C1_pixel_calculating_idx) = err_best; 
end
close(hbar);

    % for i=1:N
    % if isnan(Best_pos) || Best_score > threshold
    %     Ray_length_best_rec(i) = NaN;
    %     err_best_rec(i) = NaN;
    %     %continue;
    % end

%% 计算点云结果
Measured_Point_W_Best = camera_center1 + repmat(Ray_length_best_rec.' , 1 , 3 ) .* IncidenceVec_C1;%方向向量乘距离等于坐标
figure;scatter3(Measured_Point_W_Best(:,1),Measured_Point_W_Best(:,2),Measured_Point_W_Best(:,3),5,Measured_Point_W_Best(:,3),"filled");
%     save("Newmyfunc3res.mat","err_best_rec","Ray_length_best_rec","Measured_Point_W_Best");
end






