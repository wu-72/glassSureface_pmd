function [Z_modal,coef,normal_factor] = get_ReconstructionModal_cheb(X, Y, Gradient_x, Gradient_y)
% Last updated in 2025-01-01 (Chebyshev version)
% 切比雪夫多项式由梯度重建面型
% 输入：
%   X,Y: 坐标矩阵（二维，尺寸相同）
%   Gradient_x,Gradient_y: x、y方向梯度矩阵（与X/Y尺寸相同）
% 输出：
%   Z_modal: 重建的面型数据
%   coef: 切比雪夫多项式系数
%   normal_factor: 坐标归一化因子（x/y的缩放比例）

    % 切比雪夫多项式阶数配置（可根据需求调整，对应n_max×m_max阶）
    n_max = 6; % x方向最大阶数
    m_max = 6; % y方向最大阶数
    kArray = 1:(n_max+1)*(m_max+1); % 单索引数组（对应切比雪夫项的总数）

    [coef, normal_factor] = ChebyshevReconstruction(X, Y, Gradient_x, Gradient_y, kArray, n_max, m_max);

    Z_chebyshev_vec = ChebyshevSurface(X(:), Y(:), coef, normal_factor, n_max, m_max);
    
    % 保持原有的维度适配逻辑
    Z_modal = Z_chebyshev_vec;
    % 若需要还原为原坐标尺寸，取消注释：
    % Z_modal = reshape(Z_chebyshev_vec, size(X));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                  计算切比雪夫系数                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [coef, normal_factor] = ChebyshevReconstruction(X, Y, dZx, dZy, kArray, n_max, m_max)
% 由梯度计算切比雪夫多项式系数（第一类切比雪夫多项式T_n(x)T_m(y)）
% 输入：
%   kArray: 单索引数组（1~(n_max+1)(m_max+1)）
%   n_max,m_max: x/y方向最大阶数
% 输出：
%   coef: 切比雪夫系数（列向量）
%   normal_factor: 归一化因子（结构体，包含x/y的偏移和缩放）

    % 坐标归一化：将X/Y映射到切比雪夫的定义域[-1,1]
    [X_norm, Y_norm, normal_factor] = normalizeChebyshev(X, Y);

    % 梯度向量化
    dZx_col = dZx(:);
    dZy_col = dZy(:);
    s = [dZx_col dZy_col]'; % 拼接为2×N向量（N为像素数）
    s_col = s(:); % 展平为2N×1向量

    % 构造切比雪夫梯度矩阵E（2N×K，K为切比雪夫项数）
    E= ChebyshevDerivativeMatrix(X_norm, Y_norm, kArray, n_max, m_max);

    % 保持原有的SVD最小二乘求解（与泽尼克版本一致）
    [U, D, V] = svd(E, 0);
    coef = V*pinv(D)*U'*s_col; % 求解系数（移除原normal_factor，因已归一化）

end

function E= ChebyshevDerivativeMatrix(X_norm, Y_norm, kArray, n_max, m_max)
% 构造切比雪夫多项式的梯度矩阵E
% X_norm,Y_norm: 归一化到[-1,1]的坐标矩阵
% 输出：
%   E: 2N×K的梯度矩阵（每列对应一个切比雪夫项的x/y偏导）

    [p, q] = size(X_norm);
    N = p*q; % 像素总数
    K = length(kArray); % 切比雪夫项数
    E = zeros(2*N, K); % 初始化梯度矩阵

    % 遍历每个切比雪夫项（单索引k对应双索引(n,m)）
    for k_idx = 1:K
        k = kArray(k_idx);
        [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max); % 单索引转双索引(n,m)
        
        % 计算当前项对x和y的偏导（归一化坐标下）
        dTnx = ChebyshevDerivative_1st(n, X_norm); % T_n'(x)
        Tmy = ChebyshevPolynomial(m, Y_norm);      % T_m(y)
        dTmy = ChebyshevDerivative_1st(m, Y_norm); % T_m'(y)
        Tnx = ChebyshevPolynomial(n, X_norm);      % T_n(x)

        % 切比雪夫项的偏导：d(T_n(x)T_m(y))/dx = T_n’(x)T_m(y)；d/dy = T_n(x)T_m’(y)
        deriv_x = dTnx .* Tmy;
        deriv_y = Tnx .* dTmy;

        % 拼接为列向量（与泽尼克版本的维度一致）
        e = [deriv_x(:); deriv_y(:)]; % 2N×1向量
        E(:, k_idx) = e;
    end
end

function [X_norm, Y_norm, normal_factor] = normalizeChebyshev(X, Y)
% 将坐标X/Y归一化到切比雪夫的定义域[-1,1]
% 输出：
%   normal_factor: 包含x/y的min/max/scale/offset（用于逆归一化）

    % X方向归一化
    x_min = min(X(:));
    x_max = max(X(:));
    x_scale = 2/(x_max - x_min); % 缩放因子
    x_offset = (x_max + x_min)/(x_max - x_min); % 偏移因子
    X_norm = X * x_scale - x_offset; % X ∈ [-1,1]

    % Y方向归一化
    y_min = min(Y(:));
    y_max = max(Y(:));
    y_scale = 2/(y_max - y_min);
    y_offset = (y_max + y_min)/(y_max - y_min);
    Y_norm = Y * y_scale - y_offset; % Y ∈ [-1,1]

    % 存储归一化因子
    normal_factor.x = struct('min',x_min,'max',x_max,'scale',x_scale,'offset',x_offset);
    normal_factor.y = struct('min',y_min,'max',y_max,'scale',y_scale,'offset',y_offset);
end

function [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max)
% 切比雪夫多项式的单索引转双索引（n:x方向阶数，m:y方向阶数）
% 单索引k：1→(0,0), 2→(1,0), 3→(0,1), 4→(2,0), 5→(1,1), 6→(0,2),...（列优先）
% 输入：
%   k: 单索引（1开始）
%   n_max,m_max: x/y方向最大阶数
% 输出：
%   n: x方向阶数（0~n_max）
%   m: y方向阶数（0~m_max）

    k = k - 1; % 转换为0开始的索引
    total_n = n_max + 1; % x方向项数（0~n_max）
    m = floor(k / total_n); % y方向阶数（行）
    n = k - m * total_n;    % x方向阶数（列）

    % 边界保护（防止k超出范围）
    if n > n_max
        n = n_max;
    end
    if m > m_max
        m = m_max;
    end
end

function T = ChebyshevPolynomial(n, x)
% 计算第一类切比雪夫多项式T_n(x)
% 输入：
%   n: 多项式阶数（非负整数）
%   x: 输入坐标（标量/矩阵）
% 输出：
%   T: T_n(x)的计算结果（与x同维度）

    switch n
        case 0
            T = ones(size(x)); % T_0(x) = 1
        case 1
            T = x; % T_1(x) = x
        otherwise
            % 递推公式：T_n(x) = 2x*T_{n-1}(x) - T_{n-2}(x)
            T_prev_2 = ones(size(x)); % T_{n-2}
            T_prev_1 = x; % T_{n-1}
            for i = 2:n
                T = 2 * x .* T_prev_1 - T_prev_2;
                T_prev_2 = T_prev_1;
                T_prev_1 = T;
            end
    end
end

function dT = ChebyshevDerivative_1st(n, x)
% 计算第一类切比雪夫多项式的一阶导数T_n’(x)
% 输入：
%   n: 多项式阶数（非负整数）
%   x: 输入坐标（标量/矩阵）
% 输出：
%   dT: T_n’(x)的计算结果（与x同维度）

    switch n
        case 0
            dT = zeros(size(x)); % T_0’(x) = 0
        case 1
            dT = ones(size(x)); % T_1’(x) = 1
        case 2
            dT = 4 * x; % 导数=4x
        otherwise
            % 导数递推公式：
            % 避免x=±1时的分母为0，添加小量epsilon
            epsilon = 1e-10;
            Tn = ChebyshevPolynomial(n, x);
            Tn_1 = ChebyshevPolynomial(n-1, x);
            dT = n * (Tn_1 - x .* Tn) ./ (1 - x.^2 + epsilon);
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%             拟合切比雪夫面所调用的函数            %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Z = ChebyshevSurface(X, Y, coef, normal_factor, n_max, m_max)
% 由切比雪夫系数计算面型Z(x,y) = Σ coef(k) * T_n(x)T_m(y)
% 输入：
%   X,Y: 原始坐标（列向量）
%   coef: 切比雪夫系数（列向量）
%   normal_factor: 归一化因子（由normalizeChebyshev输出）
%   n_max,m_max: x/y方向最大阶数
% 输出：
%   Z: 面型数据（列向量）

    % 坐标归一化到[-1,1]
    X_norm = X * normal_factor.x.scale - normal_factor.x.offset;
    Y_norm = Y * normal_factor.y.scale - normal_factor.y.offset;

    K = length(coef); % 切比雪夫项数
    Z = zeros(size(X)); % 初始化面型

    % 遍历每个切比雪夫项，累加计算Z
    for k_idx = 1:K
        k = k_idx;
        [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max);
        Tnx = ChebyshevPolynomial(n, X_norm);
        Tmy = ChebyshevPolynomial(m, Y_norm);
        Z = Z + coef(k_idx) * Tnx .* Tmy;
    end
end