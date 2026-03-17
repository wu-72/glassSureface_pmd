function [Ray_length_best_rec, err_best_rec, Measured_Point_W_Best] = get_UPsurf_C1andC2_ypd_accuracy...
(Camera_Center_W1,Camera_Center_W2,CCD_Centroid_W1,CCD_Centroid_W2,Screen_Centroid_W_C1,Screen_Centroid_W_C2, ...
Ray_length_range,phase_v,phase_h,kc_C2,insParam_C2, extParamC2,insParamScreen, extParamScreen, ...
fringe_freqs, sumRow_screen, sumColumn_screen,showpic)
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
    
%     Ray_length_best_rec = gpuArray.zeros(1, size(CCD_Centroid_W1, 1));
%     err_best_rec = gpuArray.zeros(1, size(CCD_Centroid_W1, 1));
    
    %%
    Ray_length_best_rec = zeros(1, size(CCD_Centroid_W1, 1)); % 记录Ray_length结果
    err_best_rec = zeros(1, size(CCD_Centroid_W1, 1));%记录损失函数结果
    %入射光线方向向量IncidenceVec_C1(矩阵)
    IncidenceVec_C1 = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1);
    %拟合CCD2像平面
    PointClowd_CCD2_Plane = get_plane_from_PointCloudData(CCD_Centroid_W2,0.02,showpic); % 根据CCD2像平面点云拟合CCD2的像平面方程
    %拟合LCD2平面
    PointClowd_LCD2_Plane = get_plane_from_PointCloudData(Screen_Centroid_W_C2,0.02,showpic); % 根据LCD2平面点云拟合LCD2的平面方程
    %使用parfor加速，可视化
    hbar = parfor_progressbar(size(CCD_Centroid_W1, 1),'Calculating, Please wait...'); %create the progress bar 用于在 parfor 循环中显示进度条

    % 单点查看/debug使用
%         err_rec = [];
%         for Ray_length =1000:1:1500
%         err = Newmyfunc3(Ray_length, 70, ...
%             Camera_Center_W1, Camera_Center_W2, Screen_Centroid_W_C1, IncidenceVec_C1, ...
%             PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, phase_v, phase_h, ...
%             kc_C2, insParam_C2, extParamC2,insParamScreen, extParamScreen, ...
%             fringe_freqs, sumRow_screen, sumColumn_screen);
%         err_rec = [err_rec,err];
%         end
%         figure;plot(1000:1000+length(err_rec)-1, err_rec);

    %% 新函数优化,依然存在局部最优，全局优化结果好很多，但局部优化速度很快
    % 局部最优
%     parfor C1_pixel_calculating_idx = 1:(size(CCD_Centroid_W1, 1)-1)%遍历每一个CCD1像素，当前计算的C1相机点代号idx parfor加速
%         hbar.iterate(1); % update progress by one iteration
%         % 定义目标函数：输入初始高度x，当前计算点代号，输出err
%         fun = @(Ray_length) Newmyfunc3(Ray_length, C1_pixel_calculating_idx, ...
%             Camera_Center_W1, Camera_Center_W2, Screen_Centroid_W_C1, IncidenceVec_C1, ...
%             PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, phase_v, phase_h, ...
%             kc_C2, insParam_C2, extParamC2,insParamScreen, extParamScreen, ...
%             fringe_freqs, sumRow_screen, sumColumn_screen);
%         % 使用黄金分割法+二次函数拟合法
%         options = optimset('Display', 'off', "TolX", 1e-2, 'FunValCheck', "off");  % 设置显示迭代过程
%         [Ray_length_best, err_best] = fminbnd(fun, Ray_length_range(1),Ray_length_range(2), options); 
%         % 记录结果
%         Ray_length_best_rec(C1_pixel_calculating_idx) = Ray_length_best;
%         err_best_rec(C1_pixel_calculating_idx) = err_best; 
%     end
%     close(hbar);


%——————————————————————————单点测试目标函数是否为单峰函数wst——————————————————————————————————————
% -------------------------- 1. 密集采样并计算误差 --------------------------
% 生成采样点（1000个，数量越多曲线越平滑）
num_samples = 500;
Ray_length_samples = linspace(Ray_length_range(1),Ray_length_range(2), num_samples);

% 预分配误差数组
errors = zeros(1, num_samples);
t_start = datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');  % 开始时间（带毫秒）
% 循环计算每个采样点的误差



for i = 1:num_samples
    % 调用Newmyfunc3计算当前Ray_length对应的误差
    errors(i) = Newmyfunc3(Ray_length_samples(i), 500, ...
        Camera_Center_W1, Camera_Center_W2, Screen_Centroid_W_C1, IncidenceVec_C1, ...
        PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, phase_v, phase_h, ...
        kc_C2, insParam_C2, extParamC2, insParamScreen, extParamScreen, ...
        fringe_freqs, sumRow_screen, sumColumn_screen, CCD_Centroid_W2, CCD_Centroid_W1);
%     显示进度
%     if mod(i, 100) == 0
%         fprintf('已计算 %d/%d 个采样点\n', i, num_samples);
%     end
end
t_end = datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');    % 结束时间
elapsed_time = seconds(t_end - t_start);  % 转换为秒
% fprintf('单点目标函数运行时间：%.3f 秒\n', elapsed_time);
% -------------------------- 2. 绘制误差曲线并判断单峰/多峰 --------------------------
if showpic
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
end
%————————————————————————————————————测试结束wst————————————————————————————-————————————————————
% 
% 
    % 全局最优(推荐)从这里由陈莉华开始注释
    SearchAgents = 10;
    Max_iteration = 15;
    dim = 1;
    parfor C1_pixel_calculating_idx = 1:(size(CCD_Centroid_W1, 1)-1)%遍历每一个CCD1像素，当前计算的C1相机点代号idx parfor加速
        hbar.iterate(1); % update progress by one iteration
        % 定义目标函数：输入初始高度x，当前计算点代号，输出err，先注释
        fobj = @(Ray_length) Newmyfunc3(Ray_length, C1_pixel_calculating_idx, ...
            Camera_Center_W1, Camera_Center_W2, Screen_Centroid_W_C1, IncidenceVec_C1, ...
            PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, phase_v, phase_h, ...
            kc_C2, insParam_C2, extParamC2,insParamScreen, extParamScreen, ...
            fringe_freqs, sumRow_screen, sumColumn_screen,CCD_Centroid_W2,CCD_Centroid_W1);%@(Ray_length)定义了一个 ** 只接收一个输入参数Ray_length** 的匿名函数fobj，其功能是：将Ray_length作为第一个参数，连同后面的固定参数（如C1_pixel_calculating_idx、相机参数等）一起传给Newmyfunc3，并返回Newmyfunc3的计算结果
        % 使用WOA算法
        [Best_score,Best_pos,~] = WOA(SearchAgents,Max_iteration,Ray_length_range(1),Ray_length_range(2),dim,fobj);


        % 记录结果
        Ray_length_best_rec(C1_pixel_calculating_idx) = Best_pos;
        err_best_rec(C1_pixel_calculating_idx) = Best_score; 
       
    end
    close(hbar);

% 
%    % 局部最优，修改mask去除标定板空洞后单点测试目标函数是单峰的，对于玻璃这边单点测试也是单峰，重新尝试这种简单一维的优化算法wst
%     parfor C1_pixel_calculating_idx = 1:(size(CCD_Centroid_W1, 1)-1)%遍历每一个CCD1像素，当前计算的C1相机点代号idx parfor加速
%         hbar.iterate(1); % update progress by one iteration
%         % 定义目标函数：输入初始高度x，当前计算点代号，输出err
%         fun = @(Ray_length) Newmyfunc3(Ray_length, C1_pixel_calculating_idx, ...
%             Camera_Center_W1, Camera_Center_W2, Screen_Centroid_W_C1, IncidenceVec_C1, ...
%             PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, phase_v, phase_h, ...
%             kc_C2, insParam_C2, extParamC2,insParamScreen, extParamScreen, ...
%             fringe_freqs, sumRow_screen, sumColumn_screen);
%         % 使用黄金分割法+二次函数拟合法
%         options = optimset('Display', 'off', "TolX", 1e-2, 'FunValCheck', "off");  % 设置显示迭代过程
%         [Ray_length_best, err_best] = fminbnd(fun, Ray_length_range(1),Ray_length_range(2), options); 
%         % 记录结果
%         Ray_length_best_rec(C1_pixel_calculating_idx) = Ray_length_best;
%         err_best_rec(C1_pixel_calculating_idx) = err_best; 
%     end
%     close(hbar);



% %设置fmincon选项 这是另一种优化方法-陈莉华修改MATLAB自带
% options = optimoptions('fmincon', ...
%     'Algorithm', 'sqp', ...       % 序列二次规划算法
%     'Display', 'none', ...        % 关闭迭代显示
%     'MaxIterations', 50 , ...      % 最大迭代次数（可比WOA更少）
%     'OptimalityTolerance', 1e-6); % 收敛容差
% 
% % 并行循环优化每个像素点
% for C1_pixel_calculating_idx = 1:(size(CCD_Centroid_W1, 1)-1)
%     % 定义目标函数（与原代码一致）
%     fobj = @(Ray_length) Newmyfunc3(Ray_length, C1_pixel_calculating_idx, ...
%         Camera_Center_W1, Camera_Center_W2, Screen_Centroid_W_C1, IncidenceVec_C1, ...
%         PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, phase_v, phase_h, ...
%         kc_C2, insParam_C2, extParamC2, insParamScreen, extParamScreen, ...
%         fringe_freqs, sumRow_screen, sumColumn_screen);
%     
%     % 初始猜测（取范围中点）
%     init_guess = mean(Ray_length_range);
%     
%     % 调用fmincon（添加边界约束）
%     [Best_pos, Best_score] = fmincon(fobj, init_guess, [], [], [], [],  Ray_length_range(1), Ray_length_range(2),  [], options);                
%     
%     % 记录结果
%     Ray_length_best_rec(C1_pixel_calculating_idx) = Best_pos;
%     err_best_rec(C1_pixel_calculating_idx) = Best_score;
%     
%     % 进度更新
%     hbar.iterate(1); 
% end
% 
% close(hbar);
    %% 计算点云结果
     Measured_Point_W_Best = Camera_Center_W1 + repmat(Ray_length_best_rec.' , 1 , 3 ) .* IncidenceVec_C1;%方向向量乘距离等于坐标
%   Measured_Point_W_Best = repmat(Ray_length_best_rec.' , 1 , 3 ).* IncidenceVec_C1;%方向向量乘距离等于坐标
  if showpic
    figure;scatter3(Measured_Point_W_Best(:,1),Measured_Point_W_Best(:,2),Measured_Point_W_Best(:,3),5,Measured_Point_W_Best(:,3),"filled");
  end
    %     save("Newmyfunc3res.mat","err_best_rec","Ray_length_best_rec","Measured_Point_W_Best");
end






