function f = ReWrap( f, DisplayData)
% Function to re-wrap function into range -Pi to +PI
% Arguments:
%		f1 : function 1
%		DisplayData : 	1 - display generated data

% Setup
nd = ndims( f);
if nd<1,
    disp('Error - input array doesn''t have enough dimensions');
    return;
elseif nd==1,
    n = length(f);
elseif nd==2,
    [nrows ncols] = size(f);
else
    disp('Error - input array has too many dimensions');
    return;
end;    

% Do the calculation
if nd == 1,
    for i=1:n,
        if f(i)>pi,
            f(i) = f(i) - floor( (f(i)+pi)/(2*pi))*2*pi;
        end;
        if f(i)<-pi,
            f(i) = f(i) - ceil( (f(i)-pi)/(2*pi))*2*pi;
        end;
    end;
elseif nd == 2,
    for i=1:nrows,
        for j=1:ncols,
            if f(i,j)>pi,
                f(i,j) = f(i,j) - floor( (f(i,j)+pi)/(2*pi))*2*pi;
            end;
            if f(i,j)<-pi,
                f(i,j) = f(i,j) - ceil( (f(i,j)-pi)/(2*pi))*2*pi;
            end;
        end;
    end;
end;

% Plot result if necessary
if DisplayData == 1,
   figure;
   plot( f, 'k-');
   title('Function Re-Wrapped into -PI to +PI');
   xlabel('Sample Number');
   ylabel('Phase (radians)');
end;

% Done
return;   


