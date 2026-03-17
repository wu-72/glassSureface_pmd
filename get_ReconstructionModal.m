function [Z_modal,coef,normal_factor] = get_ReconstructionModal(X, Y, Gradient_x, Gradient_y)
% Last updated in 2018-06-23.
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %              Zernike Reconstruction             %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    [coef, normal_factor] = ZernikeReconstruction(X, Y, Gradient_x, Gradient_y);

    Z_zernike_vec = ZernikeSurface(X(:), Y(:), coef);
    
    %20240301peideyang修改：Z_zernike_vec有时会比X少一点?所以判断如果都是一列就不reshape了
    Z_modal = Z_zernike_vec;
%     Z_modal = reshape(Z_zernike_vec, size(X));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                  计算Zernike系数                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [coef, normal_factor] = ZernikeReconstruction(X, Y, dZx, dZy, kArray, termOrder, firstTermIndex, normalQ)
% 由梯度计算Zernike多项式系数
    if nargin<8||isempty(normalQ)
        normalQ=false;
    end
    if nargin<7||isempty(firstTermIndex)
        firstTermIndex=1;
    end
    if nargin<6||isempty(termOrder)
        termOrder='NollOrder';
    end
    if nargin<5||isempty(kArray)
        kArray=1:36;
    end
    dZx_col = dZx(:);
    dZy_col = dZy(:);
    s = [dZx_col dZy_col]';
    s_col = s(:);
    [E, normal_factor] = ZernikeDerivativeMatrix(X, Y, kArray, termOrder, firstTermIndex, normalQ);
    [U, D, V] = svd(E, 0);
    coef = normal_factor*V*pinv(D)*U'*s_col;
end

function [E, normal_factor] = ZernikeDerivativeMatrix(X, Y, kArray, termOrder, firstTermIndex, normalQ)
% 构造矩阵
    iMax = length(kArray);
    [p, q] = size(X);
    E = zeros(2*p*q, iMax);
    [TH, R] = cart2pol(X,Y);
    normal_factor = max(max(R));
    R = R./normal_factor; % 归一化
    for i = 1:iMax
        [n, l] = SingleIndexToDoubleIndex(termOrder, firstTermIndex, i);
        deriv = ZernikeDerivative(n, l, R, TH, normalQ);
        deriv_x = deriv(:, 1:q);
        deriv_y = deriv(:, q+1:end);
        e = [deriv_x(:) deriv_y(:)]';
        E(:,i) = e(:);
        
    end
end

function [n,l] = SingleIndexToDoubleIndex(termOrder,firstTermIndex,k)
    % Usage: [n,l]=SingleIndexToDoubleIndex(termOrder,firstTermIndex,k)
    %   n: degree part of double index
    %   l: frequency part of double index
    %   termOrder: term order ('StandardOrder','ParityOrder','FringeOrder','NollOrder')
    %   firstTermIndex: first term index (0,1,...)
    %   k: single index
    % Author: Originally coded by Yasushi Iwasaki (Canon Inc.), and modified by
    % X Zhang, Fudan University
    narginchk(3,3);
    j = k-firstTermIndex;
    switch termOrder
        case 'StandardOrder'
            n = floor((-1+sqrt(8*j+1))/2);
            l = 2*j-n.*(n+2);
        case 'ParityOrder'
            n = floor((-1+sqrt(8*j+1))/2);
            i = j-n.*(n+1)/2+1;
            m = i-mod(n+i,2);
            l = (-1).^k.*m;
        case 'FringeOrder'
            t = floor(sqrt(j));
            u = j-t.^2;
            v = floor(u/2);
            n = t+v;
            l = (-1).^u.*(t-v);
        case 'NollOrder'
            n = floor((2*j+1).^0.5+0.5)-1;
            l = n;
            ne = logical(mod(n+1,2));
            l(ne) = 2*floor((2*j(ne)+3-n(ne).*(n(ne)+1))/4);
            no = logical(mod(n,2));
            l(no) = 2*floor((2*j(no)+4-n(no).*(n(no)+1))/4)-1;
            jo = logical(mod(j+1,2));
           l(jo)=-l(jo);
    end
end

function deriv = ZernikeDerivative(n,l,rou,theta,normalQ)
    %this function calculates the partial derivatives of Zernike polynomials
    %with respect to x and y coordinates, notice that the radial coordinates
    %are normalized within a unit disk
    % INPUT
    %   n: degree part of double index
    %   l: frequency part of double index
    %   rou: radial variable
    %   theta: angular variable
    %   normalQ(option): use normal Zernike (true,false(default))
    % Author: originally coded by Yasushi Iwasaki (Canon Inc.) and modified by
    % X Zhang at Fudan University
    narginchk(4,5);
    if nargin==4
        normalQ=false;
    end

    m = abs(l);
    p = (n-m)/2;
    q = (n+m)/2;
    RET0 = 0;
    rou(rou<10^-20) = 10^-20;
    for s = 0:p
        RET0 = RET0+(-1)^s*factorial(n-s)/(factorial(s)*factorial(p-s)*factorial(q-s))*rou.^(n-2*s-1);
    end
    if l>0
        RET0 = -m*RET0.*sin(m*theta);
        deriv = [-RET0.*sin(theta) RET0.*cos(theta)]; 
    elseif l<0
        RET0 = m*RET0.*cos(m*theta);
        deriv = [-RET0.*sin(theta) RET0.*cos(theta)]; 
    else
        deriv = 0;
    end

    RET1 = 0;
    if n>0
        for s = 0:min(p,(n-1)/2)
            RET1 = RET1+(-1)^s*factorial(n-s)/(factorial(s)*factorial(p-s)*factorial(q-s))*(n-2*s)*rou.^(n-2*s-1);
        end
    end
    if l>=0
        deriv = deriv+[RET1.*cos(m*theta).*cos(theta), RET1.*cos(m*theta).*sin(theta)];
    else
        deriv = deriv+[RET1.*sin(m*theta).*cos(theta), RET1.*sin(m*theta).*sin(theta)];
    end

    if normalQ
       deriv = deriv/ZernikeRMS(n,l);
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%             拟合Zernike面所调用的函数            %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Z = ZernikeSurface(X,Y,coef,radius,kArray,termOrder,firstTermIndex,normalQ)
    % Usage: coefficients=ZernikeFit(X,Y,coefficient,radius,kArray,termOrder,firstTermIndex,normalQ)
    %   coefficients: coefficients of Zernike fit
    %   X: X coordinates as a column vector
    %   Y: Y coordinates  as a column vector
    %   coef: Zernike coefficients
    %   radius: radius of disk
    %   termOrder: term order ('StandardOrder','ParityOrder','FringeOrder','NollOrder')
    %   firstTermIndex: first term index (0,1,...)
    %   kArray: array of single index k
    %   normalQ(option): use normal Zernike (true,false(default))
    % Author: Originally coded by Yasushi Iwasaki (Canon Inc.), and modified by
    % X Zhang, Fudan University
    if nargin<8||isempty(normalQ)
        normalQ = false;
    end
    if nargin<7||isempty(firstTermIndex)
        firstTermIndex = 1;
    end
    if nargin<6||isempty(termOrder)
        termOrder = 'NollOrder';
    end
    if nargin<5||isempty(kArray)
        kArray = 1:length(coef);
    end
    if nargin<4||isempty(radius)
        radius = max(X.^2+Y.^2)^0.5;
    end

    SX = X/radius;
    SY = Y/radius;
    [THETA,R] = cart2pol(SX,SY);
    idx = (R<=1);
    iMax = length(kArray);
    MATRIX = nan(length(R(idx)),iMax);
    for i = 1:iMax
        [n,l] = SingleIndexToDoubleIndex(termOrder,firstTermIndex,kArray(i));
        MATRIX(:,i) = Zernike(n,l,R(idx),THETA(idx),normalQ);
    end
    Z = MATRIX*coef;
end

function RET = Zernike(n,l,R,THETA,normalQ)
    % Usage: RET=Zernike(n,l,R,THETA,normalQ(option))
    %   RET: Zernike
    %   n: degree part of double index
    %   l: frequency part of double index
    %   R: radial variable
    %   THETA: angular variable
    %   normalQ(option): use normal Zernike (true,false(default))
    % Author: originally coded by Yasushi Iwasaki (Canon Inc.) and modified by
    % X Zhang at Fudan University
    narginchk(4,5);
    if nargin == 4
        normalQ = false;
    end
    m = abs(l);
    p = (n-m)/2;
    q = (n+m)/2;
    RET = 0;
    for s = 0:p
        RET = RET+(-1)^s*factorial(n-s)/(factorial(s)*factorial(p-s)*factorial(q-s))*R.^(n-2*s);
    end
    if l>=0
        RET = RET.*cos(m*THETA);
    else
        RET = RET.*sin(m*THETA);
    end
    if normalQ
        RET = RET/ZernikeRMS(n,l);
    end
end