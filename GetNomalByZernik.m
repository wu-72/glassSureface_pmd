function tengentPlaneNormal=GetNomalByZernik(initialPoint,zernikCoef,normalFactor)
kArray=1:36;
normalQ=false;
firstTermIndex=1;
termOrder='NollOrder';

sumNum=size(initialPoint,1);

E = ZernikeDerivativeMatrix(initialPoint(:,1), initialPoint(:,2), kArray, termOrder, firstTermIndex, normalQ,normalFactor);

griduateXY=E*zernikCoef/normalFactor;

griduateX=griduateXY(1:2:2*sumNum,1);
griduateY=griduateXY(2:2:2*sumNum,1);

tengentPlaneNormal=-[griduateX,griduateY,-ones(sumNum,1)]./sqrt(sum((-[griduateX,griduateY,-ones(sumNum,1)]).^2,2));
end

function E = ZernikeDerivativeMatrix(X, Y, kArray, termOrder, firstTermIndex, normalQ,normalFactor)
% 构造矩阵
    iMax = length(kArray);
    [p, q] = size(X);
    E = zeros(2*p*q, iMax);
    [TH, R] = cart2pol(X,Y);
    R = R./normalFactor; % 归一化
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

