
function [ud] = UnwrapOnFreqDiffNew(Pw, fringeNums, threshB, Phasedire)
% 三频外差

% frequnS 为中间一级的点云周期数
[h, w, sm] = size(Pw);
% sm = 3;
%计算截断位相差
dA = Pw(:,:,2) - Pw(:,:,1);

% 下两行二选一
dA = wrap0( dA);
% dA = unwrap(unwrap(dA));
% mesh(dA)

dB = Pw(:,:,3) - Pw(:,:,2);
% 将dP截断在(-pi, pi)之间
% 下两行二选一
dB = wrap0( dB);
% dB = unwrap(unwrap(dB));
% idisp(dB);

if strcmp(Phasedire, 'verticalDir')
    % threshB = thresh - thresh + 10;
    if threshB>0
        [m,n] = find( dB(:, 1:threshB) > pi);
        nLen = length(m);
        for i = 1 : nLen
            dB(m(i), n(i)) = dB(m(i),n(i)) - 2 * pi;
        end
        dBB = dB(:, end-threshB:end);
        [m,n] = find( dBB < pi);
        nLen = length(m);
        for i = 1 : nLen
            dBB(m(i), n(i)) = dBB(m(i),n(i)) + 2 * pi;
        end
        dB(:, end-threshB:end) = dBB;
    end
    
elseif strcmp(Phasedire, 'horizontalDir')
    % threshB = thresh - thresh + 10;
    if threshB>0
        [m,n] = find( dB(1:threshB,:) > pi);
        nLen = length(m);
        for i = 1 : nLen
            dB(m(i), n(i)) = dB(m(i),n(i)) - 2 * pi;
        end
        dBB = dB(end-threshB:end,:);
        [m,n] = find( dBB < pi);
        nLen = length(m);
        for i = 1 : nLen
            dBB(m(i), n(i)) = dBB(m(i),n(i)) + 2 * pi;
        end
        dB(end-threshB:end,:) = dBB;
    end
    
    
else
    msgbox('请在参数中输入正确的相移方向 !','Notice!','error');
end
% 拟合指数展开,获得中间频率的相位
frequnS = fringeNums(2)-fringeNums(1);
D = frequnS * dB - dA;
N = round( D/(2* pi));
dC = dA + 2 * pi * N;
%再计算上一级别的
% 最高级周期数为
T3 = fringeNums;%[frequnS^2  frequnS^2+frequnS  frequnS^2+frequnS+1];
% T = [ 56/8, 64/8, 73/9];
T = T3./frequnS;
% Freq = [1, T3(2)/T3(1), T3(3)/T3(1)];
Freq = [T3(1)/T3(3), T3(2)/T3(3), 1];

s1 = 0;
s2 = 0;
s3 = 0;

dBase = dC;
for i = 1 : sm
    D = T(i) * dBase - Pw(:,:, i);
    N = round( D/(2* pi));
    dP(:,:,i) = Pw(:,:,i) + 2* pi * N;
    %最小二乘拟合
    s1 = s1 + Freq(i) * dP(:,:,i);
    s2 = s2 + Freq(i) * Freq(i);
    % s3 = s3 + dP(:,:,i)/Freq(i);
end
ud = s1./s2;

%ud = s3/3;
% idisp(ud);
%
% t = ud(h/2,thresh:w-thresh+1);
% figure; plot(t)
%  x = 1: w-2*(thresh-1);
% [P, S] = polyfit( x, t, 1);
%  tt = polyval( P,x);
% d = tt - t;
%  figure; plot(d); title('误差分布')
%  std(d)
return;


function [dPww] = wrap0(dPw)
[M,N] = size(dPw);

for i = 1:M
    for j = 1:N 
        while dPw(i,j) >= 2* pi
            dPw(i,j) = dPw(i,j)-2*pi;
        end
        while dPw(i,j) < 0
            dPw(i,j) = dPw(i,j)+2*pi;
        end  
        dPww(i,j) = dPw(i,j);
    end
end

function [dPw] = wrap1( dP)

[M, N] = size( dP);

for i = 1:M
    for j = 1:N-1 
        while dP(i,j) > dP(i,j+1)
            dP(i,j+1) = dP(i,j+1)+2*pi;
        end
       
        
    end
end
dPw = dP;
    