function [Ray_length_best_rec, err_best_rec, Measured_Point_W_Best] = get_UPsurf_C1andC2_ypd_accuracy...
(Camera_Center_W1,Camera_Center_W2,CCD_Centroid_W1,CCD_Centroid_W2,Screen_Centroid_W_C1,Screen_Centroid_W_C2, ...
Ray_length_range,phase_v,phase_h,kc_C2,insParam_C2, extParamC2,insParamScreen, extParamScreen, ...
fringe_freqs, sumRow_screen, sumColumn_screen)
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
    
    
    Ray_length_best_rec = zeros(1, size(CCD_Centroid_W1, 1)); % 记录Ray_length结果
    err_best_rec = zeros(1, size(CCD_Centroid_W1, 1));%记录损失函数结果
    %入射光线方向向量IncidenceVec_C1(矩阵)
    IncidenceVec_C1 = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1);
    %拟合CCD2像平面
    PointClowd_CCD2_Plane = get_plane_from_PointCloudData(CCD_Centroid_W2,0.02,0); % 根据CCD2像平面点云拟合CCD2的像平面方程
    %拟合LCD2平面
    PointClowd_LCD2_Plane = get_plane_from_PointCloudData(Screen_Centroid_W_C2,0.02,0); % 根据LCD2平面点云拟合LCD2的平面方程
    %使用parfor加速，可视化
    hbar = parfor_progressbar(size(CCD_Centroid_W1, 1),'Calculating, Please wait...'); %create the progress bar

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
    % 全局最优(推荐)
    SearchAgents = 10;
    Max_iteration = 15;
    dim = 1;
    for C1_pixel_calculating_idx = 1:(size(CCD_Centroid_W1, 1)-1)%遍历每一个CCD1像素，当前计算的C1相机点代号idx parfor加速
        hbar.iterate(1); % update progress by one iteration
        % 定义目标函数：输入初始高度x，当前计算点代号，输出err
        fobj = @(Ray_length) Newmyfunc3(Ray_length, C1_pixel_calculating_idx, ...
            Camera_Center_W1, Camera_Center_W2, Screen_Centroid_W_C1, IncidenceVec_C1, ...
            PointClowd_CCD2_Plane, PointClowd_LCD2_Plane, phase_v, phase_h, ...
            kc_C2, insParam_C2, extParamC2,insParamScreen, extParamScreen, ...
            fringe_freqs, sumRow_screen, sumColumn_screen);
        % 使用WOA算法
        [Best_score,Best_pos,~] = WOA(SearchAgents,Max_iteration,Ray_length_range(1),Ray_length_range(2),dim,fobj);
        % 记录结果
        Ray_length_best_rec(C1_pixel_calculating_idx) = Best_pos;
        err_best_rec(C1_pixel_calculating_idx) = Best_score; 
       
    end
    close(hbar);

    %% 计算点云结果
    Measured_Point_W_Best = Camera_Center_W1 + repmat(Ray_length_best_rec.' , 1 , 3 ) .* IncidenceVec_C1;%方向向量乘距离等于坐标
%     figure;scatter3(Measured_Point_W_Best(:,1),Measured_Point_W_Best(:,2),Measured_Point_W_Best(:,3),5,Measured_Point_W_Best(:,3),"filled");
%     save("Newmyfunc3res.mat","err_best_rec","Ray_length_best_rec","Measured_Point_W_Best");
end






