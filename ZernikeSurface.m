function [Z,idx]= ZernikeSurface(X,Y,coef,radius,kArray,termOrder,firstTermIndex,normalQ)
% Usage: coefficients=ZernikeFit(X,Y,coefficient,radius,kArray,termOrder,firstTermIndex,normalQ)
%   coefficients: coefficients of Zernike fit
%   X: X coordinates as a column vector
%   Y: Y coordinates  as a column vector
%   coef: Zernike coefficients
%   radius: radius of disk
%   kArray: array of single index k
%   termOrder: term order ('StandardOrder','ParityOrder','FringeOrder','NollOrder')
%   firstTermIndex: first term index (0,1,...)
%   normalQ(option): use normal Zernike (true,false(default))
% Author: Originally coded by Yasushi Iwasaki (Canon Inc.), and modified by
% X Zhang, Fudan University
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
	kArray=1:length(coef);
end
if nargin<4||isempty(radius)
    radius=max(max((X.^2+Y.^2).^0.5));
end

SX=X/radius;
SY=Y/radius;
[THETA,R]=cart2pol(SX,SY);
idx=(R<=1.0001);
iMax=length(kArray);
% l1=length(R(idx));
% l2=length(R);
MATRIX=nan(length(R(idx)),iMax);

for i=1:iMax
    [n,l]=SingleIndexToDoubleIndex(termOrder,firstTermIndex,kArray(i));
    MATRIX(:,i)=Zernike(n,l,R(idx),THETA(idx),normalQ);
end
Z=MATRIX*coef;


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
if nargin==4
    normalQ=false;
end
m=abs(l);
p=(n-m)/2;
q=(n+m)/2;
RET=0;
for s=0:p
    RET=RET+(-1)^s*factorial(n-s)/(factorial(s)*factorial(p-s)*factorial(q-s))*R.^(n-2*s);
end
if l>=0
    RET=RET.*cos(m*THETA);
else
    RET=RET.*sin(m*THETA);
end
if normalQ
    RET=RET/ZernikeRMS(n,l);
end
end