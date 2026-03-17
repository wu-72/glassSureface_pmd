function [foit] = OptimumFreqUnwrap( phase, Nf, lambda)
% Note input order is Nf(1)=1, Nf(2) = rootn, Nf(3) = n

% Setup
nd = ndims( phase);
ns = size( phase);
if nd<2,
    disp('Error - input array doesn''t have enough dimensions');
    return;
elseif nd==2,
    [nrows n] = size(phase);
    ncols = 1;
    if n~=lambda,
        disp('Error - matrix of data doesn''t have same number of columns as wavelengths input');
        return;
    end;
elseif nd==3,
    [nrows ncols n] = size(phase);
    if n~=lambda,
        disp('Error - matrix of data doesn''t have same number of matrices as wavelengths input');
        return;
    end;
else
    disp('Error - input array has too many dimensions');
    return;
end;    

% For scaling factor approach (similar to exact fractions) make wrapped measurements -0.5 to +0.5
phase = phase./(2*pi);

% Note input order is Nf(1)=1, Nf(2) = rootn, Nf(3) = n
% Note input Nf's whereas strictly need lambda's (w's), but note that only ratios are used
% and hence lambda's related to any length L
if nd==2,
    % Initialise fringe order as 0 for Nf(1)
    foit = zeros(nrows,lambda);
    % Loop to get fringe order
    for i=1:(lambda-1),   
        foit(:,i+1) = round( Nf(i+1)/Nf(i).*(foit(:,i)+phase(:,i)) - phase(:,i+1));
%        foit(:,i+1) = medfilt2(foit(:,i+1),[5 1]);
    end
%    fo = foit(:,lambda);
elseif nd==3,
    % Initialise fringe order as 0 for Nf(1)
    foit = zeros(nrows,ncols,lambda);
    % Loop to get fringe order
    for i=1:(lambda-1),   
        foit(:,:,i+1) =  round(Nf(i+1)/Nf(i).*(foit(:,:,i)+phase(:,:,i)) - phase(:,:,i+1));
%        foit(:,:,i+1) = medfilt2(foit(:,:,i+1),[3 3]);
    end
    fo = foit(:,:,lambda);
end;
return;