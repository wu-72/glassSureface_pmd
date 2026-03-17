%函数 match_fun_wst
%功能：实现三坐标点云与光学测量曲面的配准拟合，输出精度指标和详细残差数据
%输入参数：
% data04 三坐标测量的点云数据（N×3）
% MarkerPoints_coord 三坐标的标志点的坐标
% Measured_Centroid_W PMD采集的测量点云数据
% Measured_Centroid_We PMD 测量点云的扩展数据
% zernikCoef 泽尼克多项式系数（用于拟合曲面，计算理论高度）
% Delta_Z 泽尼克曲面的高度偏置值（将重构的相对高度转换为绝对高度的补偿值）
% mark_Centroid_W1 标志点在 PMD 测量坐标系中的坐标
% CCD_Centroid_W1_ds CCD 相机采集的光斑质心坐标
% filePath 结果保存的文件路径
% showpic 是否绘图
%输出参数：
% RMS 残差的均方根（Root Mean Square）：衡量三坐标点云与泽尼克理论曲面的拟合精度，值越小拟合越好
% PV 峰谷值（Peak to Valley）：残差的最大值与最小值之差，反映曲面偏差的范围
% measured_centroid 与三坐标点云 XY 坐标对应的 PMD 理论高度数据（N×3 矩阵，X/Y 为三坐标配准后坐标，Z 为泽尼克计算的理论高度）
% outRes_centroid 残差点云数据（N×3 矩阵，X/Y 为三坐标配准后坐标，Z 为三坐标高度与 PMD 理论高度的残差）

function [RMS, PV,measured_centroid,outRes_centroid] = get_match_wst(data04,MarkerPoints_coord,Measured_Centroid_W,Measured_Centroid_We, ...
    zernikCoef,Delta_Z,mark_Centroid_W1,CCD_Centroid_W1_ds,filePath,showpic)

[Maskpoints_pmd, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,mark_Centroid_W1,showpic);

w1=Measured_Centroid_W;%pmd测量值
w2=data04;%三坐标点云

[w2_RT, RT_params,mask_RT] = get_RT_trans_wst(w2,Maskpoints_pmd,MarkerPoints_coord);%得到配准后的点云，粗配准

%优化方法一 fminunc
%定义目标函数
fobj =@(RT_params) match_fun_wst(w2,RT_params,zernikCoef,Delta_Z);

% 设置fminunc选项（使用拟牛顿法）
options = optimoptions('fminunc', ...
    'Display', 'off', ...                % 关闭迭代显示
    'MaxFunctionEvaluations', 1000, ...  % 最大函数评估次数
    'MaxIterations', 200, ...            % 最大迭代次数
    'TolFun', 1e-8, ...                  % 函数值收敛阈值
    'TolX', 1e-10);                      % 参数收敛阈值

% 调用fminunc优化
[RT_params_out, min_err] = fminunc(fobj, RT_params, options);

mask_RT1 = rt_from_dof(RT_params_out);

% 对每个点应用RT变换：
w2_RT1 = rt_transform_cloud(w2, mask_RT1);

%计算三坐标对应点的pmdz值
mark_z1 = ZernikeSurface(w2_RT1(:,1),w2_RT1(:,2),zernikCoef(1:36))+Delta_Z;%mark_z是理论高度
err_d=w2_RT1(:,3)-mark_z1;%三坐标-测量值之间的残差


plot_results(w1, Maskpoints_pmd, w2_RT,w2_RT1, mask_RT,err_d,mark_z1,showpic);

% %优化方法二 lsqnonlin
% fobj1 =@(RT_params) match_fun1_wst(w2,RT_params,zernikCoef,Delta_Z);
% options = optimoptions('lsqnonlin', ...
%         'Display', 'off', ...           % 关闭显示迭代过程
%         'MaxIterations', 20, ...        % 迭代次数（3-5步即可收敛）
%         'TolFun', 1e-8, ...             % 残差收敛阈值
%         'TolX', 1e-10);                 % 参数收敛阈值
%     
% [opt_params, resnorm] = lsqnonlin(fobj1, RT_params, [], [], options);
% 
% mask_RT1 = rt_from_dof(opt_params);
%     
% % 对每个点应用RT变换：
% w2_RT1 = rt_transform_cloud(w2, mask_RT1);
% 
% %计算三坐标对应点的pmdz值
% mark_z1 = ZernikeSurface(w2_RT1(:,1),w2_RT1(:,2),zernikCoef(1:36))+Delta_Z;%mark_z是理论高度
% err_d=w2_RT1(:,3)-mark_z1;%三坐标-测量值之间的残差
% 
% plot_results(w1, Maskpoints_pmd, w2_RT,w2_RT1, mask_RT,err_d,mark_z1,showpic);


[PV, RMS, outRes] = get_ResidualRMSPV1(mark_z1, w2_RT1(:,3));
measured_centroid=[w2_RT1(:,1),w2_RT1(:,2),mark_z1];
outRes_centroid=[w2_RT1(:,1),w2_RT1(:,2),outRes];
% save([filePath,'outRes_centroid.mat'],'outRes_centroid');%残差
% save([filePath,'measured_centroid.mat'],'measured_centroid');%与三坐标相同xy坐标下的pmd数据
% save([filePath,'Measured_Centroid_coord.mat'],'w2_RT1');%配准后的三坐标数据
% save([filePath,'Measured_Centroid_W.mat'],'Measured_Centroid_W');%pmd数据
% save([filePath,'measured_zerSur.mat'],'mark_z1');%测量高度

end


function plot_results(w1, Maskpoints_pmd, w2_RT,w2_RT1, mask_RT,err_d,mark_z,showpic)
   if showpic
     figure('Position', [100, 100, 800, 600]);
     scatter3(w1(:,1), w1(:,2), w1(:,3), 20, 'r', 'filled');
     hold on;
     scatter3(Maskpoints_pmd(:,1), Maskpoints_pmd(:,2),Maskpoints_pmd(:,3), 100, 'g', 'filled'); hold on;
     hold on;
%      figure('Position', [100, 100, 800, 600]);
     scatter3(w2_RT1(:,1), w2_RT1(:,2),w2_RT1(:,3), 20, "b", 'filled');
     hold on;
     scatter3(w2_RT(:,1), w2_RT(:,2),w2_RT(:,3), 20, "b", 'filled');
     hold on;
%      scatter3(w2_RT1(:,1), w2_RT1(:,2),mark_z(:,1), 20, "r", 'filled');
%      hold on;

     title('pmd点云(红) vs 三坐标点云(蓝)', 'FontSize', 14, 'FontWeight', 'bold');
     xlabel('X', 'FontWeight', 'bold');
     ylabel('Y', 'FontWeight', 'bold');
     zlabel('Z', 'FontWeight', 'bold');
     legend('pmd点云', '三坐标点云', 'Location', 'best');
     grid on;axis equal;view(3);
     set(gca, 'FontSize', 11);rotate3d on;
    
     figure('Position', [100, 100, 800, 600]);
     scatter3(w2_RT1(:,1), w2_RT1(:,2),err_d(:,1), 20, 'r', 'filled');
     hold on;
     
    end
end
