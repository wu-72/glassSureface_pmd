% -------------------------- 子函数2：高斯牛顿迭代优化 --------------------------
function [opt_RT, opt_cloud, residual_history] = gauss_newton_optimize(coord_cloud, init_RT, zernikCoef, dZdX, dZdY)
    % 初始化参数
    RT = init_RT;
    max_iter = 10;    % 3-5步即可收敛
    lambda = 1e-4;    % 正则项系数
    residual_history = [];
    
    for iter = 1:max_iter
        % 1. 转换点云
        cloud_transformed = transform_cloud(coord_cloud, RT);
        
        % 2. 计算残差
        z_pred = ZernikeSurface(cloud_transformed(:,1), cloud_transformed(:,2), zernikCoef);
        e = cloud_transformed(:,3) - z_pred;
        residual = sum(e.^2);
        residual_history = [residual_history, residual];
        
        % 3. 构建雅可比矩阵（N×6）
        J = build_jacobian(cloud_transformed, dZdX, dZdY, RT);
        
        % 4. 求解增量（ΔM = -(J^T J + λI)^-1 J^T e）
        JtJ = J' * J + lambda * eye(6);
        Jte = J' * e;
        delta = -JtJ \ Jte;
        
        % 5. 更新RT矩阵
        RT = update_RT(RT, delta);
        
        % 收敛判断
        if norm(delta) < 1e-8
            break;
        end
    end
    
    % 最终转换点云
    opt_cloud = transform_cloud(coord_cloud, RT);
    opt_RT = RT;
end

% -------------------------- 子函数3：点云变换 --------------------------
function transformed_cloud = transform_cloud(cloud, RT)
    n = size(cloud, 1);
    cloud_homo = [cloud, ones(n, 1)];
    transformed_homo = cloud_homo * RT';
    transformed_cloud = transformed_homo(:, 1:3);
end

% -------------------------- 子函数4：雅可比矩阵构建 --------------------------
function J = build_jacobian(cloud, dZdX, dZdY, RT)
    n = size(cloud, 1);
    J = zeros(n, 6);
    R = RT(1:3, 1:3);  % 提取旋转矩阵
    
    % 雅可比矩阵列对应：Tx, Ty, Tz, α, β, γ（Z-Y-X欧拉角）
    for i = 1:n
        x = cloud(i, 1); y = cloud(i, 2); z = cloud(i, 3);
        % 平移部分（列1-3）
        J(i, 1) = -dZdX(i);  % ∂e/∂Tx = -∂Z/∂X
        J(i, 2) = -dZdY(i);  % ∂e/∂Ty = -∂Z/∂Y
        J(i, 3) = -1;        % ∂e/∂Tz = -1
        
        % 旋转部分（列4-6：α, β, γ对应的偏导数）
        rot_deriv = rotation_derivatives([x,y,z], R);
        J(i, 4:6) = -dZdX(i)*rot_deriv(1,:) - dZdY(i)*rot_deriv(2,:) - rot_deriv(3,:);
    end
end

% -------------------------- 子函数5：旋转导数计算 --------------------------
function deriv = rotation_derivatives(point, R)
    % 计算旋转矩阵对欧拉角的偏导数（Z-Y-X顺序）
    x = point(1); y = point(2); z = point(3);
    alpha = atan2(R(3,2), R(3,3));  % X轴旋转角
    beta = atan2(-R(3,1), sqrt(R(3,2)^2 + R(3,3)^2));  % Y轴旋转角
    gamma = atan2(R(2,1), R(1,1));  % Z轴旋转角
    
    % 旋转导数矩阵（3×3：分别对α, β, γ的导数）
    deriv_alpha = [0, -z, y; z, 0, -x; -y, x, 0] * R';
    deriv_beta = [-z*cos(alpha)-y*sin(alpha), x*cos(alpha), x*sin(alpha); ...
                  z*sin(alpha)-y*cos(alpha), -x*sin(alpha), x*cos(alpha); ...
                  0, -sin(alpha), -cos(alpha)] * R';
    deriv_gamma = [y*sin(beta)-z*cos(beta)*sin(alpha)-y*cos(beta)*cos(alpha), ...
                   -x*sin(beta), x*cos(beta); ...
                   -y*cos(beta)-z*sin(beta)*sin(alpha)-y*sin(beta)*cos(alpha), ...
                   x*cos(beta), x*sin(beta); ...
                   z*cos(alpha)-y*sin(alpha), 0, 0] * R';
    
    deriv = [deriv_alpha(1:3,1), deriv_beta(1:3,1), deriv_gamma(1:3,1)];
end

% -------------------------- 子函数6：RT矩阵更新 --------------------------
function RT_new = update_RT(RT_old, delta)
    % 从增量delta更新RT矩阵
    Tx = RT_old(1,4) + delta(1);
    Ty = RT_old(2,4) + delta(2);
    Tz = RT_old(3,4) + delta(3);
    
    % 欧拉角增量更新旋转矩阵
    R_old = RT_old(1:3,1:3);
    alpha = atan2(R_old(3,2), R_old(3,3)) + delta(4);
    beta = atan2(-R_old(3,1), sqrt(R_old(3,2)^2 + R_old(3,3)^2)) + delta(5);
    gamma = atan2(R_old(2,1), R_old(1,1)) + delta(6);
    
    Rx = [1,0,0; 0,cos(alpha),-sin(alpha); 0,sin(alpha),cos(alpha)];
    Ry = [cos(beta),0,sin(beta); 0,1,0; -sin(beta),0,cos(beta)];
    Rz = [cos(gamma),-sin(gamma),0; sin(gamma),cos(gamma),0; 0,0,1];
    R_new = Rz * Ry * Rx;
    
    RT_new = [R_new, [Tx; Ty; Tz]; 0 0 0 1];
end

% -------------------------- 子函数7：结果可视化 --------------------------
function plot_results(original_cloud, init_cloud, opt_cloud, pmd_cloud, zernikCoef)
    % 残差图
    figure;
    z_pred = ZernikeSurface(opt_cloud(:,1), opt_cloud(:,2), zernikCoef);
    residual = opt_cloud(:,3) - z_pred;
    scatter3(opt_cloud(:,1), opt_cloud(:,2), residual, 20, residual, 'filled');
    xlabel('X'); ylabel('Y'); zlabel('残差');
    title('配准后残差分布');
    colorbar; grid on; axis equal;
    
    % 点云对比图
    figure;
    scatter3(original_cloud(:,1), original_cloud(:,2), original_cloud(:,3), 10, 'r', 'filled'); hold on;
    scatter3(init_cloud(:,1), init_cloud(:,2), init_cloud(:,3), 10, 'g', 'filled');
    scatter3(opt_cloud(:,1), opt_cloud(:,2), opt_cloud(:,3), 10, 'b', 'filled');
    legend('原始三坐标', '粗配准后', '精配准后');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('配准结果对比');
    grid on; axis equal;
end

% -------------------------- 工具函数：泽尼克多项式求值 --------------------------
function z = ZernikeSurface(x, y, coef)
    % 此处替换为实际的泽尼克多项式计算逻辑
    [X,Y] = meshgrid(x,y);
    Z = zeros(size(X));
    for i = 1:length(coef)
        % 泽尼克多项式基函数计算（示例）
        [n, m] = zernike_nm(i);  % 需定义泽尼克多项式的n/m对应关系
        Z = Z + coef(i) * zernike_polynomial(n, m, X, Y);
    end
    z = Z(:);
end

% -------------------------- 示例：泽尼克多项式基函数（需根据实际定义） --------------------------
function z = zernike_polynomial(n, m, x, y)
    rho = sqrt(x.^2 + y.^2);
    theta = atan2(y, x);
    if m >= 0
        z = rho.^n .* cos(m*theta);
    else
        z = rho.^n .* sin(-m*theta);
    end
end

function [n, m] = zernike_nm(index)
    % 泽尼克多项式n/m与索引的对应关系（示例）
    nm_map = [0 0; 1 -1; 1 1; 2 -2; 2 0; 2 2; ...];
    n = nm_map(index, 1);
    m = nm_map(index, 2);
end
