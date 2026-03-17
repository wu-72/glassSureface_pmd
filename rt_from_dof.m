%函数 rt_from_dof
%功能：6DoF 参数与齐次变换矩阵的转换工具
%输入参数：
% dof_params：6个优化参数 = [Tx, Ty, Tz, alpha, beta, gamma]
%         Tx/Ty/Tz：平移参数；alpha/beta/gamma：Z-Y-X欧拉角（rad）
%输出参数：
% % mask_RT RT矩阵(4×4)

function mask_RT = rt_from_dof(dof_params)

% 步骤1：从参数向量提取平移和旋转参数
    Tx = dof_params(1);
    Ty = dof_params(2);
    Tz = dof_params(3);
    alpha = dof_params(4);  % 绕X轴旋转角
    beta = dof_params(5);   % 绕Y轴旋转角
    gamma = dof_params(6);  % 绕Z轴旋转角
    
    % 步骤2：构造旋转矩阵（Z-Y-X欧拉角→旋转矩阵）
    Rx = [1, 0, 0;
          0, cos(alpha), -sin(alpha);
          0, sin(alpha), cos(alpha)];  % 绕X轴旋转矩阵
    Ry = [cos(beta), 0, sin(beta);
          0, 1, 0;
          -sin(beta), 0, cos(beta)];   % 绕Y轴旋转矩阵
    Rz = [cos(gamma), -sin(gamma), 0;
          sin(gamma), cos(gamma), 0;
          0, 0, 1];                    % 绕Z轴旋转矩阵
    R = Rz * Ry * Rx;  % 组合旋转矩阵（注意顺序：先绕X，再Y，最后Z）
    
    % 步骤3：构造4×4齐次变换矩阵mask_RT
    mask_RT = [R, [Tx; Ty; Tz]; 0 0 0 1];
end

