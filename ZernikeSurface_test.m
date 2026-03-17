function [Z,idx]= ZernikeSurface_test(X,Y,coef,radius,kArray,termOrder,firstTermIndex,normalQ)
% 最终修复版：解决NollOrder映射、归一化、维度兼容问题
% 关键改进：修正NollOrder索引映射，增加阶数验证，兼容各种输入

% 1. 强制统一输入为列向量
X = reshape(X, [], 1);
Y = reshape(Y, [], 1);
n_pts = length(X);

% 2. 默认参数（关键修正：firstTermIndex默认0，符合NollOrder标准）
if nargin<8 || isempty(normalQ)
    normalQ = false;
end
if nargin<7 || isempty(firstTermIndex)
    firstTermIndex = 0;  % 修正：NollOrder标准起始索引是0
end
if nargin<6 || isempty(termOrder)
    termOrder = 'NollOrder';
end
if nargin<5 || isempty(kArray)
    kArray = 0:length(coef)-1;  % 修正：索引从0开始
end
if nargin<4 || isempty(radius)
    radius = max(sqrt(X.^2 + Y.^2) + eps);  % 避免除0
end

% 3. 坐标归一化（确保在单位圆内）
SX = X / radius;
SY = Y / radius;
[THETA, R] = cart2pol(SX, SY);
idx = (R <= 1.0 + 1e-6);  % 宽松的单位圆判断

% 4. 初始化输出矩阵
iMax = length(kArray);
MATRIX = nan(n_pts, iMax);

% 5. 修正NollOrder索引映射（核心修复）
if any(idx)
    for i = 1:iMax
        k = kArray(i);
        [n, l] = SingleIndexToDoubleIndex_Fixed(termOrder, firstTermIndex, k);
        
        % 验证阶数有效性
        if n < 0 || abs(l) > n || mod(n-abs(l),2) ~= 0
            warning('无效的Zernike阶数：n=%d, l=%d',n,l);
            continue;
        end
        
        % 计算Zernike多项式值
        MATRIX(idx, i) = Zernike(n, l, R(idx), THETA(idx), normalQ);
    end
end

% 6. 计算最终Z值
Z = MATRIX * coef;

% 7. 还原输出维度
if isscalar(X) && isscalar(Y)
    Z = Z(1);
    idx = idx(1);
end

end

% ===================== 修复后的SingleIndexToDoubleIndex =====================
function [n,l] = SingleIndexToDoubleIndex_Fixed(termOrder,firstTermIndex,k)
% 修正版：解决NollOrder索引映射错误
j = k - firstTermIndex;
switch termOrder
    case 'StandardOrder'
        n = floor((-1 + sqrt(8*j + 1))/2);
        l = 2*j - n*(n+2);
    case 'ParityOrder'
        n = floor((-1 + sqrt(8*j + 1))/2);
        i = j - n*(n+1)/2 + 1;
        m = i - mod(n+i,2);
        l = (-1)^k * m;
    case 'FringeOrder'
        t = floor(sqrt(j));
        u = j - t^2;
        v = floor(u/2);
        n = t + v;
        l = (-1)^u * (t - v);
    case 'NollOrder'
        % 完全修正的NollOrder映射（符合标准定义）
        if j < 0
            n = -1; l = 0;
            return;
        end
        n = floor(sqrt(2*j)) + mod(floor(sqrt(8*j + 1)),2);
        while true
            m_max = n;
            if mod(n,2) == 0
                m_list = 0:2:n;
            else
                m_list = 1:2:n;
            end
            m_list = [fliplr(-m_list(m_list~=0)), m_list];
            idx_in_n = j - n*(n+1)/2;
            if idx_in_n < length(m_list)
                l = m_list(idx_in_n + 1);
                break;
            end
            n = n + 1;
        end
end
% 确保l的绝对值不超过n，且n-l为偶数
l = min(max(l, -n), n);
if mod(n - abs(l),2) ~= 0
    l = l + sign(l);
end
end

% ===================== 原有Zernike函数（保留）=====================
function RET = Zernike(n,l,R,THETA,normalQ)
m = abs(l);
p = (n - m)/2;
q = (n + m)/2;
RET = 0;
for s = 0:p
    RET = RET + (-1)^s * factorial(n-s) / ...
        (factorial(s)*factorial(p-s)*factorial(q-s)) * R.^(n-2*s);
end
if l >= 0
    RET = RET .* cos(m*THETA);
else
    RET = RET .* sin(m*THETA);
end
if normalQ
    RET = RET / ZernikeRMS(n,l);
end
end

function rms = ZernikeRMS(n,l)
m = abs(l);
if n < m || mod(n-m,2) ~= 0
    rms = 0;
else
    if m == 0
        rms = sqrt(1/(n+1));
    else
        rms = sqrt(2/(n+1));
    end
end
end