%% 曲面生成函数：ChebyshevSurface_idx（仿照ZernikeSurface改造，增加idx输出，与主函数参数/变量统一）
% 功能：根据Chebyshev系数生成指定坐标的Z值，筛选有效区域点（对应idx）
% 输入参数：
%   X: 待计算的X坐标向量/矩阵（与ZernikeSurface的X/Y输入格式一致）
%   Y: 待计算的Y坐标向量/矩阵
%   coef: 切比雪夫系数向量（与主函数coef命名一致）
%   normal_factor: 归一化参数结构体（与normalizeChebyshev输出一致，包含x/y的min/max/scale/offset）
%   n_max: x方向最大阶数（与主函数n_max命名一致，默认6）
%   m_max: y方向最大阶数（与主函数m_max命名一致，默认6）
%   kArray: 单索引数组（对应切比雪夫项的索引，默认所有项）
% 输出参数：
%   Z: 拟合的Z值（有效点为计算值，无效点为NaN，与输入X/Y同维度）
%   idx: 有效点标记（逻辑数组，true表示在切比雪夫有效域[-1,1]内，与Zernike的idx作用一致）
function [Z, idx] = ChebyshevSurface_idx(X, Y, coef, normal_factor, n_max, m_max, kArray)
    % ====================== 1. 处理默认输入参数（与主函数get_ReconstructionModal_cheb逻辑对齐） ======================
    % 参数优先级：nargin判断 → 空值判断，与主函数/泽尼克函数逻辑对齐
   if nargin < 7 || isempty(kArray)
    % 强制kArray与coef长度一致
    kArray = 1:length(coef);
end
if nargin < 6 || isempty(m_max)
    m_max = 6;
end
if nargin < 5 || isempty(n_max)
    n_max = 6;
end
% 校验coef长度与n_max/m_max的一致性
expected_K = (n_max+1)*(m_max+1);
if length(coef) ~= expected_K && length(kArray) ~= length(coef)
    error('coef长度（%d）与kArray长度（%d）或n_max/m_max项数（%d）不匹配', ...
        length(coef), length(kArray), expected_K);
end
% 强制coef为列向量
coef = coef(:);


    % ====================== 2. 处理输入维度（支持向量/矩阵，与主函数/泽尼克函数一致） ======================
    X_vec = X(:); % 展平为列向量
    Y_vec = Y(:); % 展平为列向量
    n_points = length(X_vec); % 总点数（与主函数N命名语义一致）

    % ====================== 3. 坐标归一化（映射到切比雪夫有效域[-1,1]，与normalizeChebyshev公式一致） ======================
    % 复用normal_factor中的缩放和偏移因子，避免重复计算（与主函数逻辑一致）
    x = X_vec * normal_factor.x.scale - normal_factor.x.offset;
    y = Y_vec * normal_factor.y.scale - normal_factor.y.offset;
    % 避免浮点误差（与主函数导数计算中的epsilon命名一致）
    epsilon = 1e-10;
    x(x < -1 - epsilon) = -1 - epsilon;
    x(x > 1 + epsilon) = 1 + epsilon;
    y(y < -1 - epsilon) = -1 - epsilon;
    y(y > 1 + epsilon) = 1 + epsilon;

    % ====================== 4. 定义有效点idx（仿照Zernike的R<=1.0001，与主函数有效域逻辑一致） ======================
    % 容差设为1.0001，与Zernike的逻辑一致，避免边界浮点误差（命名加语义前缀）
    tol_cheb = 1.0001;
    idx = (x >= -tol_cheb) & (x <= tol_cheb) & (y >= -tol_cheb) & (y <= tol_cheb); % 有效点为true，无效为false

    % ====================== 5. 构建切比雪夫基函数矩阵（仅处理有效点，与主函数ChebyshevDerivativeMatrix逻辑对齐） ======================
    n_valid = sum(idx); % 有效点数
    iMax = length(kArray); % 切比雪夫项数（与主函数K命名一致）
    MATRIX = nan(n_valid, iMax); % 有效点的基函数矩阵，初始化为NaN（与泽尼克函数一致）

    % 预计算x/y的各阶切比雪夫值（缓存，提升效率，复用主函数的ChebyshevPolynomial函数）
    x_valid = x(idx); % 有效点的x坐标
    y_valid = y(idx); % 有效点的y坐标
    % 预计算x的0~n_max阶切比雪夫值（与主函数n_max一致）
    T_x = zeros(n_valid, n_max+1);
    for i = 0:n_max
        T_x(:, i+1) = ChebyshevPolynomial(i, x_valid); % 复用主函数的多项式计算函数
    end
    % 预计算y的0~m_max阶切比雪夫值（与主函数m_max一致）
    T_y = zeros(n_valid, m_max+1);
    for j = 0:m_max
        T_y(:, j+1) = ChebyshevPolynomial(j, y_valid); % 复用主函数的多项式计算函数
    end

    % 遍历每个kArray项，计算对应的基函数值（单索引转双索引(n,m)，与主函数一致）
    for k_idx = 1:iMax
        k = kArray(k_idx);
        [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max); % 单索引转(n,m)阶（支持双阶数）
        % 切比雪夫基函数：T_n(x)*T_m(y)（与主函数一致）
        MATRIX(:, k_idx) = T_x(:, n+1) .* T_y(:, m+1);
    end

    % ====================== 6. 计算Z值（有效点为计算值，无效点为NaN，与泽尼克函数一致） ======================
    Z_vec = nan(n_points, 1); % 初始化所有点为NaN（与泽尼克函数一致）
    coef = coef(:); % 确保是列向量
    Z_vec(idx) = MATRIX * coef; % 仅有效点赋值

    % ====================== 7. 恢复维度（与输入X/Y的维度一致，与主函数逻辑一致） ======================
    Z = reshape(Z_vec, size(X));

end

%% 辅助函数1：切比雪夫多项式的单索引转双索引（对应(n,m)阶，与主函数SingleIndexToDoubleIndex_Chebyshev完全一致，支持n_max/m_max）
% 输入：
%   k: 单索引（1开始）
%   n_max: x方向最大阶数（0~n_max，与主函数一致）
%   m_max: y方向最大阶数（0~m_max，与主函数一致）
% 输出：
%   n: x方向的阶数（0~n_max）
%   m: y方向的阶数（0~m_max）
function [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max)
    % 与主函数get_ReconstructionModal_cheb中的同名函数逻辑完全一致
    k = k - 1; % 转换为0开始的索引
    total_n = n_max + 1; % x方向项数（0~n_max，与主函数一致）
    m = floor(k / total_n); % y方向阶数（行，与主函数一致）
    n = k - m * total_n;    % x方向阶数（列，与主函数一致）

    % 边界保护（防止k超出范围，与主函数一致）
    if n > n_max
        n = n_max;
    end
    if m > m_max
        m = m_max;
    end
end

%% 辅助函数2：第一类切比雪夫多项式计算（与主函数ChebyshevPolynomial完全一致，消除重复定义）
% 输入：
%   n: 多项式阶数（非负整数，与主函数一致）
%   x: 输入坐标（标量/矩阵，与主函数一致）
% 输出：
%   T: T_n(x)的计算结果（与x同维度，与主函数一致）
function T = ChebyshevPolynomial(n, x)
    % 与主函数get_ReconstructionModal_cheb中的同名函数逻辑完全一致
    switch n
        case 0
            T = ones(size(x)); % T_0(x) = 1（与主函数一致）
        case 1
            T = x; % T_1(x) = x（与主函数一致）
        otherwise
            % 递推公式：T_n(x) = 2x*T_{n-1}(x) - T_{n-2}(x)（与主函数一致）
            T_prev_2 = ones(size(x)); % T_{n-2}
            T_prev_1 = x; % T_{n-1}
            for i = 2:n
                T = 2 * x .* T_prev_1 - T_prev_2;
                T_prev_2 = T_prev_1;
                T_prev_1 = T;
            end
    end
end

