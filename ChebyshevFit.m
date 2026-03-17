%% 主拟合函数：ChebyshevFit
% 功能：对矩形玻璃面板的XYZ数据进行Chebyshev多项式曲面拟合
% 输入参数：
%   X: X坐标向量（n×1）
%   Y: Y坐标向量（n×1）
%   Z: Z坐标向量（n×1）
%   order: Chebyshev多项式阶数（可选，默认8阶）
%   visQ: 是否可视化结果（可选，默认true）
% 输出参数：
%   coeff: Chebyshev系数向量（(order+1)^2×1）
%   normParam: 归一化参数结构体（包含X/Y的最值，用于反归一化）
%   metrics: 精度指标结构体（RMSE、最大残差、平均绝对残差）
%   Z_fit: 拟合的Z值向量（n×1）
function [coeff, normParam, metrics, Z_fit] = ChebyshevFit(X, Y, Z, order, visQ)
    % 参数默认值设置（兼容nargin）
    if nargin < 4 || isempty(order)
        order = 8; % 默认8阶，适合玻璃面板翘曲拟合
    end
    if nargin < 5 || isempty(visQ)
        visQ = true; % 默认开启可视化
    end

    % 1. 坐标归一化（映射到Chebyshev正交区间[-1,1]×[-1,1]）
    [x, y, normParam] = normalizeCoord(X, Y);

    % 2. 构建Chebyshev基函数矩阵
    Phi = buildChebyshevBasis(x, y, order);

    % 3. 最小二乘法求解系数
    coeff = (Phi' * Phi) \ (Phi' * Z);

    % 4. 计算拟合Z值
    Z_fit = Phi * coeff;

    % 5. 精度评估
    metrics = calculateMetrics(Z_fit, Z);

    % 6. 输出精度信息
    printMetrics(metrics, order);

    % 7. 可视化（可选）
    if visQ
        visualizeResults(X, Y, Z, Z_fit, coeff, normParam, order, metrics);
    end
end

%% 辅助函数1：坐标归一化
% 输入：X/Y原始坐标向量
% 输出：归一化后的x/y向量，归一化参数结构体
function [x, y, normParam] = normalizeCoord(X, Y)
    % X轴归一化
    normParam.X_min = min(X);
    normParam.X_max = max(X);
    x = 2 * (X - normParam.X_min) / (normParam.X_max - normParam.X_min) - 1;

    % Y轴归一化
    normParam.Y_min = min(Y);
    normParam.Y_max = max(Y);
    y = 2 * (Y - normParam.Y_min) / (normParam.Y_max - normParam.Y_min) - 1;
end

%% 辅助函数2：构建Chebyshev基函数矩阵
% 输入：归一化的x/y向量，阶数order
% 输出：基函数矩阵Phi（n×(order+1)^2）
function Phi = buildChebyshevBasis(x, y, order)
    n = length(x);
    n_basis = (order + 1)^2; % 基函数数量：(0~order)×(0~order)
    Phi = zeros(n, n_basis);
    idx = 1;

    for i = 0:order
        for j = 0:order
            % 二维Chebyshev基函数：T_i(x)*T_j(y)
            T_i = chebyshevT(i, x); % 一维Chebyshev多项式
            T_j = chebyshevT(j, y);
            Phi(:, idx) = T_i .* T_j;
            idx = idx + 1;
        end
    end
end

%% 辅助函数3：精度指标计算
% 输入：拟合Z值、原始Z值
% 输出：精度指标结构体
function metrics = calculateMetrics(Z_fit, Z)
    residual = Z_fit - Z;
    metrics.rmse = sqrt(mean(residual.^2)); % 均方根误差
    metrics.max_residual = max(abs(residual)); % 最大残差
    metrics.mean_residual = mean(abs(residual)); % 平均绝对残差
    metrics.residual = residual; % 残差向量（用于可视化）
end

%% 辅助函数4：精度信息打印
% 输入：精度指标、阶数
function printMetrics(metrics, order)
    fprintf('===================== Chebyshev拟合精度指标 =====================\n');
    fprintf('Chebyshev阶数：%d\n', order);
    fprintf('均方根误差（RMSE）：%.6f mm\n', metrics.rmse);
    fprintf('最大残差：%.6f mm\n', metrics.max_residual);
    fprintf('平均绝对残差：%.6f mm\n', metrics.mean_residual);
    fprintf('=============================================================\n');
end

%% 辅助函数5：结果可视化
% 输入：原始坐标、拟合值、系数、归一化参数、阶数、精度指标
function visualizeResults(X, Y, Z, Z_fit, coeff, normParam, order, metrics)
    figure('Position', [100, 100, 1200, 800]);

    % 子图1：原始曲面（3D散点图）
    subplot(2, 2, 1);
    scatter3(X, Y, Z, 60, Z, 'filled');
    xlabel('X坐标 (mm)');
    ylabel('Y坐标 (mm)');
    zlabel('Z坐标 (mm)');
    title('原始玻璃面板曲面（3D散点）');
    colorbar;
    grid on;
    rotate3d on;

    % 子图2：拟合曲面（3D网格图）
    subplot(2, 2, 2);
    % 生成网格数据（50×50，平滑显示）
    [X_grid, Y_grid] = meshgrid(linspace(normParam.X_min, normParam.X_max, 50), ...
                                linspace(normParam.Y_min, normParam.Y_max, 50));
    % 归一化网格坐标
    x_grid = 2*(X_grid - normParam.X_min)/(normParam.X_max - normParam.X_min) - 1;
    y_grid = 2*(Y_grid - normParam.Y_min)/(normParam.Y_max - normParam.Y_min) - 1;
    % 计算网格的基函数矩阵
    n_basis = (order + 1)^2;
    Phi_grid = zeros(50*50, n_basis);
    idx = 1;
    for i = 0:order
        for j = 0:order
            T_i = chebyshevT(i, x_grid(:));
            T_j = chebyshevT(j, y_grid(:));
            Phi_grid(:, idx) = T_i .* T_j;
            idx = idx + 1;
        end
    end
    % 计算拟合的Z网格值
    Z_grid = reshape(Phi_grid * coeff, 50, 50);
    % 绘制拟合曲面
    surf(X_grid, Y_grid, Z_grid, 'EdgeColor', 'none', 'FaceColor', 'interp');
    xlabel('X坐标 (mm)');
    ylabel('Y坐标 (mm)');
    zlabel('Z坐标 (mm)');
    title(['Chebyshev拟合曲面（', num2str(order), '阶）']);
    colorbar;
    grid on;
    rotate3d on;

    % 子图3：残差分布（直方图）
    subplot(2, 2, 3);
    histogram(metrics.residual, 20);
    xlabel('拟合残差 (mm)');
    ylabel('频次');
    title(sprintf('残差分布（RMSE=%.6f mm）', metrics.rmse));
    grid on;

    % 子图4：残差空间分布（3D散点）
    subplot(2, 2, 4);
    scatter3(X, Y, metrics.residual, 60, metrics.residual, 'filled');
    xlabel('X坐标 (mm)');
    ylabel('Y坐标 (mm)');
    zlabel('残差 (mm)');
    title('残差空间分布');
    colorbar;
    grid on;
    rotate3d on;
end

%% 辅助函数6：Chebyshev多项式计算（兼容低版本MATLAB）
% 输入：阶数m，自变量x（标量/向量）
% 输出：T_m(x)的值
function T = chebyshevT(m, x)
    if exist('chebyshevT', 'builtin') % 检查MATLAB是否自带该函数
        T = chebyshevT(m, x);
    else % 手动实现Chebyshev多项式（第一类）
        T = cos(m * acos(x));
        % 处理x=±1时的数值精度问题（acos(1)=0，acos(-1)=π）
        T(isnan(T)) = (-1).^m * ones(sum(isnan(T)), 1);
    end
end

%% 曲面生成函数：ChebyshevSurface（类似ZernikeSurface）
% 功能：根据Chebyshev系数生成指定坐标的Z值
% 输入参数：
%   X: 待计算的X坐标向量/矩阵
%   Y: 待计算的Y坐标向量/矩阵
%   coeff: Chebyshev系数向量
%   normParam: 归一化参数结构体（来自ChebyshevFit）
%   order: Chebyshev多项式阶数
% 输出参数：
%   Z: 拟合的Z值（与X/Y同维度）
function Z = ChebyshevSurface(X, Y, coeff, normParam, order)
    % 处理输入维度（支持向量/矩阵）
    X_vec = X(:);
    Y_vec = Y(:);

    % 归一化坐标
    x = 2*(X_vec - normParam.X_min)/(normParam.X_max - normParam.X_min) - 1;
    y = 2*(Y_vec - normParam.Y_min)/(normParam.Y_max - normParam.Y_min) - 1;

    % 构建基函数矩阵
    Phi = buildChebyshevBasis(x, y, order);

    % 计算Z值
    Z_vec = Phi * coeff;

    % 恢复维度
    Z = reshape(Z_vec, size(X));
end