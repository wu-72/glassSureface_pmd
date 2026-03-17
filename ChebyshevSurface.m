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


% 优化后的buildChebyshevBasis（向量化+缓存）
function Phi = buildChebyshevBasis(x, y, order)
    n = length(x);
    % 预计算x的所有阶数的Chebyshev值
    T_x = zeros(n, order+1);
    for i = 0:order
        T_x(:, i+1) = chebyshevT(i, x);
    end
    % 预计算y的所有阶数的Chebyshev值
    T_y = zeros(n, order+1);
    for j = 0:order
        T_y(:, j+1) = chebyshevT(j, y);
    end
    % 向量化生成所有(i,j)组合的基函数
    [I, J] = meshgrid(0:order, 0:order);
    I = I(:); J = J(:);
    Phi = zeros(n, length(I));
    for k = 1:length(I)
        Phi(:, k) = T_x(:, I(k)+1) .* T_y(:, J(k)+1);
    end
end

% 兼容低版本的Chebyshev多项式函数
function T = chebyshevT(m, x)
    if exist('chebyshevT', 'builtin')
        T = chebyshevT(m, x);
    else
        T = cos(m * acos(x));
        T(isnan(T)) = (-1).^m * ones(sum(isnan(T)), 1);
    end
end

% %% 辅助函数2：构建Chebyshev基函数矩阵
% % 输入：归一化的x/y向量，阶数order
% % 输出：基函数矩阵Phi（n×(order+1)^2）
% function Phi = buildChebyshevBasis(x, y, order)
%     n = length(x);
%     n_basis = (order + 1)^2; % 基函数数量：(0~order)×(0~order)
%     Phi = zeros(n, n_basis);
%     idx = 1;
% 
%     for i = 0:order
%         for j = 0:order
%             % 二维Chebyshev基函数：T_i(x)*T_j(y)
%             T_i = chebyshevT(i, x); % 一维Chebyshev多项式
%             T_j = chebyshevT(j, y);
%             Phi(:, idx) = T_i .* T_j;
%             idx = idx + 1;
%         end
%     end
% end