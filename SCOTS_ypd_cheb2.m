%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 最终版：切比雪夫主拟合+泽尼克局部修正（适配矩形面型，解决迭代发散）
% SCOTS_ypd_cheb2.m
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function[Measured_Centroid_W, Gradient, chebCoef, r, Delta_Z, CCD_Centroid_We] = SCOTS_ypd_cheb2(Measured_Centroid_W, CCD_Centroid_W, Screen_Centroid_W, IncidenceVec, Max_itr, baseheight, r)
    % ====================== 1. 初始化所有输出参数（必选） ======================
    Delta_Z = 0;          % 初始化Z轴偏移
    chebCoef = [];        % 切比雪夫系数
    r = 0.1;              % 初始化r
    Gradient = [];        % 梯度
    CCD_Centroid_We = []; % 输出CCD点云
    if isempty(Measured_Centroid_W)
        warning('输入点云为空，直接返回默认值');
        return;
    end

    % ====================== 2. 核心参数配置（适配矩形面型+防发散） ======================
    % 切比雪夫参数（主拟合，适配矩形，低阶保证平滑，高阶保留细节）
    cheb_order = 6;       % 切比雪夫阶数（6阶，49项，适配矩形面型）
    n_max = cheb_order;
    m_max = cheb_order;
    kArray = 1:(n_max+1)*(m_max+1);

    % 泽尼克参数（仅局部修正，低阶避免圆对称副作用）
    zernike_order = 12;   % 泽尼克项数（12项，仅用于局部修正，不主导拟合）
    % 矩形面型的边缘/角落区域定义（可根据实际矩形大小调整）
    edge_ratio = 0.1;     % 边缘区域占比（10%）：矩形四周的10%区域为局部修正区

    % 初始化r（兼容调用端参数）
    if nargin < 7 || isempty(r) || isnan(r)
        r = 0.1;
    end

    % 物理尺度因子（矩形面型的统一尺度，关键！）
    x_min = min(Measured_Centroid_W(:,1));
    x_max = max(Measured_Centroid_W(:,1));
    y_min = min(Measured_Centroid_W(:,2));
    y_max = max(Measured_Centroid_W(:,2));
    x_range = x_max - x_min;
    y_range = y_max - y_min;
    % 矩形面型的中心和尺寸（用于定义边缘区域）
    x_center = (x_min + x_max)/2;
    y_center = (y_min + y_max)/2;
    edge_x = x_range * edge_ratio; % 边缘区域的x宽度
    edge_y = y_range * edge_ratio; % 边缘区域的y宽度

    % 迭代参数（防发散：严格限制步长和误差）
    conv_thresh = 1e-6;    % 收敛阈值
    step_max = 50;         % 步长上限（矩形面型缩小步长，更稳定）
    damping_factor = 0.1;  % 阻尼因子
    error_saturation = 1e5;% 误差饱和值（矩形面型降低饱和值）

    % ====================== 3. 主迭代循环（切比雪夫主拟合+泽尼克局部修正） ======================
    for itr = 1:Max_itr
        % ---------------------- 3.1 梯度计算（保留原逻辑，添加梯度平滑） ----------------------
        [Gradient_x, Gradient_y] = GetGradientByTriangle(CCD_Centroid_W(:,1), CCD_Centroid_W(:,2), CCD_Centroid_W(:,3),...
                                                         Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3),...
                                                         Screen_Centroid_W(:,1), Screen_Centroid_W(:,2), Screen_Centroid_W(:,3));
        % 梯度平滑（矩形面型的梯度噪声更明显，需平滑）
        Gradient_x = smoothdata(Gradient_x, 'gaussian', 5);
        Gradient_y = smoothdata(Gradient_y, 'gaussian', 5);
        % 梯度裁剪（防异常）
        Gradient_x = clip_values(Gradient_x, -1e3, 1e3);
        Gradient_y = clip_values(Gradient_y, -1e3, 1e3);
        Gradient = [Gradient_x, Gradient_y];

        % ---------------------- 3.2 切比雪夫主拟合（适配矩形面型，核心！） ----------------------
        [Z_cheb, chebCoef, normal_factor] = fit_Chebyshev_rectangle(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Gradient_x, Gradient_y, n_max, m_max, kArray, x_min, x_max, y_min, y_max);

        % ---------------------- 3.3 泽尼克局部修正（仅矩形边缘/角落，解决局部误差） ----------------------
        % 定义矩形的边缘/角落区域（局部修正区）
        idx_edge = (abs(Measured_Centroid_W(:,1)-x_center) > (x_range/2 - edge_x)) | ...
                   (abs(Measured_Centroid_W(:,2)-y_center) > (y_range/2 - edge_y));
        Z_withoutbias = Z_cheb;
        if sum(idx_edge) > 10 % 修正区点数足够时才修正
            % 泽尼克局部修正（仅对边缘区域）
            [Z_zernike_edge, ~] = fit_Zernike_local(Measured_Centroid_W(idx_edge,1), Measured_Centroid_W(idx_edge,2),...
                                                    Gradient_x(idx_edge), Gradient_y(idx_edge), zernike_order);
            % 混合修正：切比雪夫主面型 + 泽尼克修正项（权重0.1，避免主导）
            Z_withoutbias(idx_edge) = Z_cheb(idx_edge) + 0.1 * Z_zernike_edge;
        end

        % ---------------------- 3.4 维度校验与Z轴偏移计算（稳定迭代基准） ----------------------
        if size(Measured_Centroid_W,1) ~= size(Z_withoutbias,1)
            Z_withoutbias = Measured_Centroid_W(:,3); % 回退到原始z值
        end
        % 计算Z轴偏移（取中位数，避免矩形边缘极端值影响）
        Delta_Z = (baseheight - median(Z_withoutbias(:))); % 中位数更稳定
        Measured_Centroid_W(:,3) = Z_withoutbias + Delta_Z;

        % ---------------------- 3.5 初始步长计算（归一化，矩形面型适配） ----------------------
        initialH = sqrt(sum((Measured_Centroid_W - CCD_Centroid_W).^2,2));
        initialH = clip_values(initialH, 0, step_max); % 限制初始步长

        % ---------------------- 3.6 光线交点计算（防发散：适配矩形面型） ----------------------
        [SurfaceMeasuredPoints, ~, nanIndex] = GetTraceCrossPoint2Object_rectangle(CCD_Centroid_W, IncidenceVec, chebCoef, Delta_Z, normal_factor, initialH, n_max, m_max, kArray, x_min, x_max, y_min, y_max, damping_factor, step_max, error_saturation);

        % ---------------------- 3.7 无效点处理（矩形面型保留内部点） ----------------------
        if ~isempty(nanIndex)
            % 优先删除边缘无效点，保留矩形内部点
            idx_inner = ~idx_edge;
            nanIndex_inner = nanIndex(idx_inner);
            if sum(nanIndex_inner) > 0
                nanIndex = nanIndex_inner; % 仅删除内部无效点
            end
            for ii=1:3 % 减少r调整次数，避免矩形面型扰动
                r = r + 0.02; % 小幅调整r
                if r > 0.3 % 进一步限制r上限
                    break;
                end
                [SurfaceMeasuredPoints, ~, nanIndex] = GetTraceCrossPoint2Object_rectangle(CCD_Centroid_W, IncidenceVec, chebCoef, Delta_Z, normal_factor, initialH, n_max, m_max, kArray, x_min, x_max, y_min, y_max, damping_factor, step_max, error_saturation);
                if isempty(nanIndex)
                    warning("矩形面型丢失样本，r增加了 " + num2str(ii*0.02));
                    break;
                end
            end
        end       

        % ---------------------- 3.8 点云裁剪（保留矩形内部点，关键！） ----------------------
        if ~isempty(nanIndex)
            % 仅删除无效点，保留矩形内部的有效点
            Measured_Centroid_W(nanIndex,:) = [];
            warning("调整r无效，已删除丢失的样本，剩余点云数量：%d", size(Measured_Centroid_W,1));
            if isempty(Measured_Centroid_W)
                warning('点云被完全删除，提前退出迭代');
                break;
            end
            % 重新计算矩形参数（点云变化后更新）
            x_min = min(Measured_Centroid_W(:,1));
            x_max = max(Measured_Centroid_W(:,1));
            y_min = min(Measured_Centroid_W(:,2));
            y_max = max(Measured_Centroid_W(:,2));
        end

        % ---------------------- 3.9 收敛判断（相对误差，矩形面型更稳定） ----------------------
        abs_error = sum(abs(Measured_Centroid_W - SurfaceMeasuredPoints),"all");
        rel_error = abs_error / max(sum(abs(Measured_Centroid_W),"all"), 1e-6); % 避免除零
        if abs_error < conv_thresh || rel_error < 1e-3
            Measured_Centroid_W = SurfaceMeasuredPoints;    
            Screen_Centroid_W(nanIndex,:) = [];
            CCD_Centroid_W(nanIndex,:) = [];
            IncidenceVec(nanIndex,:) = [];
            disp(['迭代',num2str(itr),'收敛，绝对误差：',num2str(abs_error), '相对误差：',num2str(rel_error)]);
            break;
        end

        % ---------------------- 3.10 迭代更新（矩形面型的平滑更新） ----------------------
        % 混合更新：80%旧点云 + 20%新点云，更平滑
        Measured_Centroid_W = 0.8 * Measured_Centroid_W + 0.2 * SurfaceMeasuredPoints;
        Screen_Centroid_W(nanIndex,:) = [];
        CCD_Centroid_W(nanIndex,:) = [];
        IncidenceVec(nanIndex,:) = [];

        % ---------------------- 3.11 迭代上限提醒 ----------------------
        if itr == Max_itr
            disp(['迭代达到上限',num2str(Max_itr),'，未完全收敛，最终误差：',num2str(abs_error)]);
        end
    end

    % ====================== 4. 最终赋值 ======================
    CCD_Centroid_We = CCD_Centroid_W;
end

% ====================== 辅助函数1：值裁剪（防发散） ======================
function val = clip_values(val, min_val, max_val)
    val(val < min_val) = min_val;
    val(val > max_val) = max_val;
end

% ====================== 辅助函数2：切比雪夫拟合（适配矩形面型，核心） ======================
function [Z_cheb, chebCoef, normal_factor] = fit_Chebyshev_rectangle(X, Y, Gx, Gy, n_max, m_max, kArray, x_min, x_max, y_min, y_max)
    % 切比雪夫归一化（严格矩形范围，避免超出矩形的点影响）
    [X_norm, Y_norm, normal_factor] = normalizeChebyshev_rectangle(X, Y, x_min, x_max, y_min, y_max);
    n_points = length(X);

    % 构造切比雪夫基矩阵（矩形正交基，适配矩形面型）
    T_x = zeros(n_points, n_max+1);
    T_y = zeros(n_points, n_max+1);
    for i = 0:n_max
        T_x(:,i+1) = ChebyshevPolynomial(i, X_norm); % 第一类切比雪夫多项式
        T_y(:,i+1) = ChebyshevPolynomial(i, Y_norm);
    end

    % 构造2D切比雪夫基矩阵（矩形面型的正交组合）
    MATRIX = zeros(n_points, length(kArray));
    for k_idx = 1:length(kArray)
        k = kArray(k_idx);
        [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max);
        MATRIX(:, k_idx) = T_x(:,n+1) .* T_y(:,m+1); % 2D切比雪夫基
    end

    % 梯度向量化（合并x和y梯度，更稳定）
    s = (Gx + Gy)/2; % 平均梯度，减少噪声

    % 求解切比雪夫系数（正则化，避免过拟合，适配矩形）
    lambda = 1e-8; % 正则化系数，矩形面型稍大，更平滑
    chebCoef = (MATRIX' * MATRIX + lambda*eye(size(MATRIX,2))) \ (MATRIX' * s);

    % 重建切比雪夫面型（矩形面型的全局拟合）
    Z_cheb = MATRIX * chebCoef;
    % 归一化面型，适配矩形的物理尺度
    Z_cheb = Z_cheb * max([x_max-x_min, y_max-y_min]) * 0.01;
end

% ====================== 辅助函数3：泽尼克局部拟合（仅矩形边缘，低阶） ======================
function [Z_zernike, zernikCoef] = fit_Zernike_local(X, Y, Gx, Gy, order)
    % 泽尼克拟合（仅局部，低阶，避免圆对称副作用）
    n_points = length(X);
    % 泽尼克基矩阵（局部归一化，适配矩形边缘的小区域）
    x_min = min(X);
    x_max = max(X);
    y_min = min(Y);
    y_max = max(Y);
    X_norm = 2*(X - x_min)/(x_max - x_min) - 1; % 局部归一化到[-1,1]
    Y_norm = 2*(Y - y_min)/(y_max - y_min) - 1;
    % 低阶泽尼克基（仅径向和角向的低阶项，避免圆对称）
    Z_base = zeros(n_points, order);
    Z_base(:,1) = ones(n_points,1); % 常数项
    Z_base(:,2) = X_norm; % x线性项（替代圆对称的径向项）
    Z_base(:,3) = Y_norm; % y线性项
    Z_base(:,4) = X_norm.^2 - Y_norm.^2; % 二次项
    Z_base(:,5) = 2*X_norm.*Y_norm; % 交叉项
    for i = 6:order
        Z_base(:,i) = X_norm.^(i%3) .* Y_norm.^(i%2); % 低阶多项式，模拟泽尼克局部特性
    end
    % 伪逆求解系数（稳定）
    zernikCoef = pinv(Z_base' * Z_base) * Z_base' * Gx;
    % 重建泽尼克面型（局部修正）
    Z_zernike = Z_base * zernikCoef;
end

% ====================== 辅助函数4：矩形切比雪夫归一化（严格矩形范围） ======================
function [X_norm, Y_norm, normal_factor] = normalizeChebyshev_rectangle(X, Y, x_min, x_max, y_min, y_max)
    epsilon = 1e-10;
    % 严格限制在矩形范围内，避免超出的点导致归一化异常
    X(X < x_min) = x_min;
    X(X > x_max) = x_max;
    Y(Y < y_min) = y_min;
    Y(Y > y_max) = y_max;
    % 切比雪夫归一化到[-1,1]（矩形的标准归一化范围）
    x_range = x_max - x_min;
    if x_range < epsilon
        x_range = epsilon;
    end
    x_scale = 2 / x_range;
    x_offset = (x_max + x_min) / x_range;
    X_norm = X * x_scale - x_offset;

    y_range = y_max - y_min;
    if y_range < epsilon
        y_range = epsilon;
    end
    y_scale = 2 / y_range;
    y_offset = (y_max + y_min) / y_range;
    Y_norm = Y * y_scale - y_offset;

    normal_factor.x = struct('min',x_min,'max',x_max,'scale',x_scale,'offset',x_offset);
    normal_factor.y = struct('min',y_min,'max',y_max,'scale',y_scale,'offset',y_offset);
end

% ====================== 辅助函数5：矩形面型的光线交点计算（防发散） ======================
function [crossPoint, crossPointNormal, nanIndex] = GetTraceCrossPoint2Object_rectangle(startPoint, incidentDirection, chebCoef, Delta_Z, normal_factor, initialH, n_max, m_max, kArray, x_min, x_max, y_min, y_max, damping_factor, step_max, error_saturation)
    diffFactor = 1e-9;
    maxIter = 100;
    tValue = initialH;
    deleteIndexTrace = 1:size(startPoint,1);
    generalIndex = 1:size(startPoint,1);
    crossPoint = startPoint;
    crossPointNormal = repmat([0,0,1], size(startPoint,1), 1);

    for iter = 1:maxIter
        % 计算当前交点（限制在矩形范围内，关键！）
        crossPointTrace = startPoint + tValue.*incidentDirection;
        % 裁剪交点到矩形范围内，避免超出矩形的点导致误差暴增
        crossPointTrace(:,1) = clip_values(crossPointTrace(:,1), x_min, x_max);
        crossPointTrace(:,2) = clip_values(crossPointTrace(:,2), y_min, y_max);

        % 切比雪夫面型计算（严格矩形范围）
        [Z_cheb, idx_all] = ChebyshevSurface_idx_rectangle(crossPointTrace(:,1), crossPointTrace(:,2), chebCoef, normal_factor, n_max, m_max, kArray, x_min, x_max, y_min, y_max);
        % 缩放面型，适配矩形物理尺度
        Z_cheb = Z_cheb * max([x_max-x_min, y_max-y_min]) * 0.01;
        crossPointSurfZ = nan(size(crossPointTrace,1), 1);
        crossPointSurfZ(idx_all) = Z_cheb(idx_all) + Delta_Z;

        % 差分计算（小步长，矩形面型适配）
        tValue_d = tValue + diffFactor * step_max;
        crossPointTrace_d = startPoint + tValue_d.*incidentDirection;
        % 裁剪差分交点到矩形范围内
        crossPointTrace_d(:,1) = clip_values(crossPointTrace_d(:,1), x_min, x_max);
        crossPointTrace_d(:,2) = clip_values(crossPointTrace_d(:,2), y_min, y_max);
        [Z_cheb_d, idx_all_d] = ChebyshevSurface_idx_rectangle(crossPointTrace_d(:,1), crossPointTrace_d(:,2), chebCoef, normal_factor, n_max, m_max, kArray, x_min, x_max, y_min, y_max);
        Z_cheb_d = Z_cheb_d * max([x_max-x_min, y_max-y_min]) * 0.01;
        crossPointSurfZ_d = nan(size(crossPointTrace_d,1), 1);
        crossPointSurfZ_d(idx_all_d) = Z_cheb_d(idx_all_d) + Delta_Z;

        % 无效点处理（矩形面型保留内部点）
        removeIndex = find(~idx_all);
        removeIndex_d = find(~idx_all_d);
        removeUnion = union(removeIndex, removeIndex_d);
        % 保留至少70%的点（矩形面型更严格）
        if length(removeUnion) > 0.3*size(crossPointTrace,1)
            removeUnion = [];
        end

        if ~isempty(removeUnion)
            crossPointTrace(removeUnion,:) = [];
            crossPointSurfZ(removeUnion,:) = [];
            crossPointTrace_d(removeUnion,:) = [];
            crossPointSurfZ_d(removeUnion,:) = [];
            tValue(removeUnion,:) = [];
            startPoint(removeUnion,:) = [];
            incidentDirection(removeUnion,:) = [];
            deleteIndexTrace(removeUnion) = [];
        end

        if isempty(crossPointTrace)
            break;
        end

        % 误差计算（饱和处理，矩形面型适配）
        erro = abs(crossPointTrace(:,3) - crossPointSurfZ);
        erro_d = abs(crossPointTrace_d(:,3) - crossPointSurfZ_d);
        % 误差饱和
        erro(erro > error_saturation) = error_saturation;
        erro_d(erro_d > error_saturation) = error_saturation;
        % 替换异常值
        erro(isnan(erro) | isinf(erro)) = error_saturation;
        erro_d(isnan(erro_d) | isinf(erro_d)) = error_saturation;

        % 步长计算（硬限制，矩形面型更稳定）
        residual = (erro_d - erro);
        J = residual / diffFactor;
        J(J == 0) = 1e-10;
        J = clip_values(J, -1e6, 1e6); % 限制梯度范围
        deltStepNext = -erro./J * damping_factor;
        deltStepNext = clip_values(deltStepNext, -step_max, step_max); % 硬限制步长
        tValue = tValue + deltStepNext;
        tValue = clip_values(tValue, 0, step_max*5); % 限制tValue范围

        % 收敛判断（矩形面型更严格）
        if max(erro) < 50*diffFactor || max(erro) >= error_saturation
            crossPoint = crossPointTrace;
            break;
        end

        if iter == maxIter
            max_error = max(erro);
            disp(['切比雪夫交点最大误差：',num2str(max_error)]);
        end
    end

    % 法向量计算（矩形面型的简化法向量）
    crossPointNormal = repmat([0,0,1], size(crossPoint,1), 3);
    % 无效点索引
    valueIndex = intersect(generalIndex, deleteIndexTrace);
    nanIndex = setdiff(generalIndex, valueIndex);
end

% ====================== 辅助函数6：矩形面型的ChebyshevSurface_idx（严格矩形范围） ======================
function [Z, idx] = ChebyshevSurface_idx_rectangle(X, Y, coef, normal_factor, n_max, m_max, kArray, x_min, x_max, y_min, y_max)
    if nargin < 9 || isempty(kArray)
        kArray = 1:(n_max+1)*(m_max+1);
    end
    X_size = size(X);
    X_vec = X(:);
    Y_vec = Y(:);
    n_points = length(X_vec);

    % 严格限制在矩形范围内
    X_vec(X_vec < x_min) = x_min;
    X_vec(X_vec > x_max) = x_max;
    Y_vec(Y_vec < y_min) = y_min;
    Y_vec(Y_vec > y_max) = y_max;

    % 切比雪夫归一化
    x = X_vec * normal_factor.x.scale - normal_factor.x.offset;
    y = Y_vec * normal_factor.y.scale - normal_factor.y.offset;

    % 有效索引：仅在[-1.2, 1.2]范围内（切比雪夫的轻微扩展）
    tol_cheb = 1.2;
    idx_vec = (x >= -tol_cheb) & (x <= tol_cheb) & (y >= -tol_cheb) & (y <= tol_cheb);
    n_valid = sum(idx_vec);

    x_valid = x(idx_vec);
    y_valid = y(idx_vec);
    T_x = zeros(n_valid, n_max+1);
    for i = 0:n_max
        T_x(:,i+1) = ChebyshevPolynomial(i, x_valid);
    end
    T_y = zeros(n_valid, m_max+1);
    for j = 0:m_max
        T_y(:,j+1) = ChebyshevPolynomial(j, y_valid);
    end

    iMax = length(kArray);
    MATRIX = nan(n_valid, iMax);
    for k_idx = 1:iMax
        k = kArray(k_idx);
        [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max);
        MATRIX(:, k_idx) = T_x(:,n+1) .* T_y(:,m+1);
    end

    Z_vec = nan(n_points, 1);
    coef = coef(:);
    if size(MATRIX, 2) == length(coef)
        z_temp = MATRIX * coef;
        z_temp(isnan(z_temp) | isinf(z_temp)) = 0;
        Z_vec(idx_vec) = z_temp;
    else
        Z_vec(idx_vec) = 0;
    end

    Z = reshape(Z_vec, X_size);
    idx = reshape(idx_vec, X_size);
end

% ====================== 保留原切比雪夫工具函数 ======================
function T = ChebyshevPolynomial(n, x)
    switch n
        case 0
            T = ones(size(x));
        case 1
            T = x;
        otherwise
            T_prev_2 = ones(size(x));
            T_prev_1 = x;
            for i = 2:n
                T = 2 * x .* T_prev_1 - T_prev_2;
                T_prev_2 = T_prev_1;
                T_prev_1 = T;
            end
    end
end

function [n, m] = SingleIndexToDoubleIndex_Chebyshev(k, n_max, m_max)
    k = k - 1;
    total_n = n_max + 1;
    m = floor(k / total_n);
    n = k - m * total_n;

    if n > n_max
        n = n_max;
    end
    if m > m_max
        m = m_max;
    end
end

% 保留原梯度计算函数（用户原有逻辑，此处省略，需替换为用户的GetGradientByTriangle）
function [Gradient_x, Gradient_y] = GetGradientByTriangle(X_CCD,Y_CCD,Z_CCD, X_measured, Y_measured, Z_measured, X_screen, Y_screen, Z_screen)
% Last updated in 2018-08-06.
% Su, Peng, et al. "Software configurable optical test system: a computerized reverse Hartmann test." Applied Optics 49.23 (2010): 4404-4412.
    d_m2screen = sqrt((X_screen-X_measured).^2+(Y_screen-Y_measured).^2+(Z_screen-Z_measured).^2);
    d_m2camera = sqrt((X_CCD-X_measured).^2+(Y_CCD-Y_measured).^2+(Z_CCD-Z_measured).^2);
    Gradient_x = ((X_measured-X_screen)./d_m2screen+(X_measured-X_CCD)./d_m2camera)...
                                ./((Z_screen-Z_measured)./d_m2screen+(Z_CCD-Z_measured)./d_m2camera);
    Gradient_y = ((Y_measured-Y_screen)./d_m2screen+(Y_measured-Y_CCD)./d_m2camera)...
                                ./((Z_screen-Z_measured)./d_m2screen+(Z_CCD-Z_measured)./d_m2camera);
 
end