function fh = Heterodyne( f1, f2, DisplayData, dire, ifone)
% Function to calculate the heterodyne of two functions
% Arguments:
%		f1 : function 1
%		f2 : function 2 (must be same length as f1)
%		DisplayData : 	1 - display generated data
% Modified by Chen Yunuo in 2021

% Setup
if size(f1)~=size(f2),
    disp('Error - input arrays have different sizes');
    return;
end;    

% Do the calculation
fh1 = f1 - f2;
fh = ReWrap(fh1, 0);
% Chen 2021 替换上一行
% if ifone == 1
%     fh = unwrap(fh1, [], dire);
% else
%     fh = ReWrap(fh1, 0);
% end

% Plot result if necessary
if DisplayData == 1,
    if ndims(fh)==1,
        figure;
        plot( fh, 'k-');
        title('Heterodyne of Two Functions Re-Wrapped into -PI to +PI');
        xlabel('Sample Number');
        ylabel('Phase (radians)');
    elseif ndims(fh) == 1,
        figure;
        imagesc( fh, [-pi pi]);
        title('Heterodyne of Two Functions Re-Wrapped into -PI to +PI (black to white)');
        xlabel('Sample Number');
        ylabel('Sample Number');
    end;
end;

% Done
return;   


