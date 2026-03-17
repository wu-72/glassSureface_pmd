%函数get_RT_trans_wst
%功能：粗配准，根据标志点获取RT矩阵，以及转换后的三坐标点云
%输入参数：
% w2 三坐标测量值
% maskpoint_pmd PMD中的标志点
% maskpoint_3 三坐标中的标志点 
% showpic 是否画图展示
%输出参数：
% w2_RT 根据RT矩阵转换后的三坐标测量值
% mask_RT RT矩阵(4×4)

function [w2_RT,dof_params, mask_RT] = get_RT_trans_wst(w2,mark3_pmd,mark3_coord)

 % -------------------------- 步骤1：计算质心（中心化处理） --------------------------
    % 三坐标标志点质心
    centroid_coord = mean(mark3_coord, 1);  % 1×3向量
    % PMD标志点质心
    centroid_pmd = mean(mark3_pmd, 1);      % 1×3向量

    % 去中心化（消除平移影响，仅保留旋转关系）
    mark3_coord_centered = mark3_coord - repmat(centroid_coord, 3, 1);  % 3×3
    mark3_pmd_centered = mark3_pmd - repmat(centroid_pmd, 3, 1);        % 3×3

    % -------------------------- 步骤2：计算旋转矩阵R（SVD分解） --------------------------
    % 构造协方差矩阵
    H = mark3_coord_centered' * mark3_pmd_centered;  % 3×3矩阵
    % SVD分解：H = U*S*V'，旋转矩阵由V*U'计算
    [U, ~, V] = svd(H);
    mask_R = V * U';  % 3×3旋转矩阵

    % 修正可能的镜像（确保旋转矩阵行列式为1，避免反射）
    if det(mask_R) < 0
        V(:, 3) = -V(:, 3);  % 调整V的最后一列
        mask_R = V * U';
    end

    % -------------------------- 步骤3：计算平移向量T --------------------------
    % 公式：T = PMD质心 - R×三坐标质心（将三坐标系统平移到PMD系统）
    mask_T = centroid_pmd' - mask_R * centroid_coord';  % 3×1向量

    % -------------------------- 步骤4：合并为4×4齐次变换矩阵RT --------------------------
    mask_RT = [mask_R, mask_T; 0 0 0 1];  % 齐次变换矩阵：前3行前3列为R，前3行第4列为T，最后一行[0 0 0 1]

    dof_params = dof_from_RT(mask_RT);

   % -------------------------- 步骤5：转换三坐标点云 --------------------------
    % 对每个点应用RT变换：新坐标 = R×旧坐标 + T
    n_points = size(w2, 1);
    w2_RT = zeros(n_points, 3);
    for i = 1:n_points
        % 点坐标从行向量转为列向量，应用变换后转回行向量
        w2_RT(i, :) = (mask_R * w2(i, :)' + mask_T)';
    end
    % （可选）方法2：若用齐次矩阵计算，需提取前3列（结果与方法1一致）
    % n_points = size(w2, 1);
    % coord_cloud_homo = [w2, ones(n_points, 1)];  % N×4齐次坐标
    % transformed_homo = coord_cloud_homo * mask_RT';    % 齐次变换
    % w2_RT = transformed_homo(:, 1:3);        % 提取前3列，N×3
end

function dof_params = dof_from_RT(RT_matrix)
    R = RT_matrix(1:3, 1:3);
    T = RT_matrix(1:3, 4);
    
    % 旋转矩阵转Z-Y-X欧拉角
    alpha = atan2(R(3,2), R(3,3));  % 绕X轴
    beta = atan2(-R(3,1), sqrt(R(3,2)^2 + R(3,3)^2));  % 绕Y轴
    gamma = atan2(R(2,1), R(1,1));  % 绕Z轴
    
    % 6DoF参数
    dof_params = [T(1), T(2), T(3), alpha, beta, gamma];
end

 