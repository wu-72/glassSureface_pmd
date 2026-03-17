function tengentPlaneNormal = GetNomalByChebyshev(initialPoint, chebCoef, normal_factor)
% 替换原GetNomalByZernik，改为切比雪夫多项式计算法向量
% 输入参数：
%   initialPoint: 初始点坐标矩阵（sumNum×2，每行为[x,y]）
%   chebCoef: 切比雪夫多项式系数向量（与切比雪夫函数中coef一致）
%   normal_factor: 归一化因子结构体（与切比雪夫函数中normal_factor一致，包含x/y的min/max/scale/offset）
% 输出参数：
%   tengentPlaneNormal: 切平面法向量（sumNum×3，每行为[x,y,z]方向的单位法向量）

    % 切比雪夫多项式参数配置（与切比雪夫函数中参数定义一致）
    n_max = 6; % x方向最大阶数（可根据需求调整，与切比雪夫函数一致）
    m_max = 6; % y方向最大阶数（可根据需求调整，与切比雪夫函数一致）
    kArray = 1:(n_max+1)*(m_max+1); % 单索引数组（对应切比雪夫项的总数，与切比雪夫函数一致）

    sumNum = size(initialPoint, 1); % 初始点数量

    % 构造切比雪夫梯度矩阵（替换原ZernikeDerivativeMatrix）
    E = ChebyshevDerivativeMatrix(initialPoint(:,1), initialPoint(:,2), kArray, n_max, m_max, normal_factor);

    % 计算x/y方向梯度（替换原泽尼克梯度计算，归一化逻辑与原代码对齐）
    griduateXY = E * chebCoef;
    % 拆分x/y方向梯度（与原代码梯度拆分逻辑一致：2*sumNum长度，奇数为x，偶数为y）
    griduateX = griduateXY(1:2:2*sumNum, 1);
    griduateY = griduateXY(2:2:2*sumNum, 1);

    % 计算单位法向量（保留原泽尼克的法向量计算逻辑，仅替换梯度来源）
    tempNormal = -[griduateX, griduateY, -ones(sumNum, 1)];
    tengentPlaneNormal = tempNormal ./ sqrt(sum(tempNormal.^2, 2));

end

function E = ChebyshevDerivativeMatrix(X, Y, kArray, n_max, m_max, normal_factor)
% 构造切比雪夫多项式的梯度矩阵（替换原ZernikeDerivativeMatrix）
% 输入参数：
%   X: x坐标向量（sumNum×1）
%   Y: y坐标向量（sumNum×1）
%   kArray: 单索引数组（对应切比雪夫项的索引）
%   n_max: x方向最大阶数
%   m_max: y方向最大阶数
%   normal_factor: 归一化因子结构体（包含x/y的min/max/scale/offset）
% 输出参数：
%   E: 2*sumNum×K的梯度矩阵（K为切比雪夫项数，每列对应一个切比雪夫项的x/y偏导）

    % 处理输入维度（支持向量/矩阵，与切比雪夫函数中逻辑一致）
    X_mat = reshape(X, [], 1); % 转为列向量
    Y_mat = reshape(Y, [], 1); % 转为列向量
    [p, ~] = size(X_mat); % p为点的数量（sumNum）
    K = length(kArray); % 切比雪夫项数

    % 初始化梯度矩阵（2*p×K，与原泽尼克梯度矩阵维度一致：2*sumNum×K）
    E = zeros(2*p, K);

    % 坐标归一化（与切比雪夫函数中normalizeChebyshev逻辑一致）
    X_norm = X_mat * normal_factor.x.scale - normal_factor.x.offset;
    Y_norm = Y_mat * normal_factor.y.scale - normal_factor.y.offset;

    % 遍历每个切比雪夫项（单索引k对应双索引(n,m)）
    for k_idx = 1:K
        k = kArray(k_idx);
        % 单索引转双阶数（与切比雪夫函数中SingleIndexToDoubleIndex_Chebyshev一致）
        [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max);

        % 计算当前切比雪夫项的x/y偏导（与切比雪夫函数中梯度计算逻辑一致）
        dTnx = ChebyshevDerivative_1st(n, X_norm); % T_n'(x)
        Tmy = ChebyshevPolynomial(m, Y_norm);      % T_m(y)
        dTmy = ChebyshevDerivative_1st(m, Y_norm); % T_m'(y)
        Tnx = ChebyshevPolynomial(n, X_norm);      % T_n(x)

        % 切比雪夫项的偏导：d(T_n(x)T_m(y))/dx = T_n’(x)T_m(y)；d/dy = T_n(x)T_m’(y)
        deriv_x = dTnx .* Tmy;
        deriv_y = Tnx .* dTmy;

        % 拼接为列向量（与原泽尼克梯度矩阵的列向量结构一致：[x偏导; y偏导]）
        e = [deriv_x; deriv_y]; % 2*p×1向量
        E(:, k_idx) = e;
    end
end

function [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max)
% 切比雪夫多项式的单索引转双索引（与切比雪夫函数中同名函数完全一致）
% 输入：
%   k: 单索引（1开始）
%   n_max: x方向最大阶数（0~n_max）
%   m_max: y方向最大阶数（0~m_max）
% 输出：
%   n: x方向的阶数（0~n_max）
%   m: y方向的阶数（0~m_max）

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
% 计算第一类切比雪夫多项式T_n(x)（与切比雪夫函数中同名函数完全一致）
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
% 计算第一类切比雪夫多项式的一阶导数T_n’(x)（与切比雪夫函数中同名函数完全一致）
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
            dT = 4 * x; % T_2(x)=2x^2-1 → 导数=4x
        otherwise
            % 导数递推公式：(1-x^2)T_n’(x) = n*(T_{n-1}(x) - x*T_n(x))
            % 避免x=±1时的分母为0，添加小量epsilon
            epsilon = 1e-10;
            Tn = ChebyshevPolynomial(n, x);
            Tn_1 = ChebyshevPolynomial(n-1, x);
            dT = n * (Tn_1 - x .* Tn) ./ (1 - x.^2 + epsilon);
    end
end