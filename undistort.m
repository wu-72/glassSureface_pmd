function [ points_undis ] = undistort(points, distortion, cameraMatrix)
% [ points_undis ] = undistort(points, distortion, cameraMatrix)
% The function undistorts pixel coordinates based on camera calibration results
%
% Input:
% distortion: lens distortion coefficients
% cameraMatrix: internal camera matrix
% points: distorted pixel coordinates
%
% Output:
% points_undis: undistorted pixel coordinates
%
% author: Georgios Evangelidis, INRIA
% george.evangelidis@gmail.com


iters = 5;

p = points;
if size(p,2)==2
    p = p';
end

p2 = p*0;
if numel(distortion)>5
    error('give up to five distortion coeeficient');
end

if numel(distortion)~=5
    distortion(numel(distortion):5)=0;
end

% N = length(p);
N = size(p,2);
k = distortion;
A = cameraMatrix;
cx = A(1,3);
cy = A(2,3);
fx = A(1,1);
fy = A(2,2);

for i = 1:N
    x = p(1,i);
    y = p(2,i);
    
    x0 = (x-cx)/fx;
    y0 = (y-cy)/fy;
    
    x = x0;
    y = y0;
    
    for j = 1:iters
        
        r2 = x*x+y*y;
        tang = 1/(1 + ((k(5)*r2 + k(2))*r2 + k(1))*r2);
        dx = 2*k(3)*x*y + k(4)*(r2 + 2*x*x);
        dy = k(3)*(r2 + 2*y*y) + 2*k(4)*x*y;
        
        x = (x0-dx)*tang;
        y = (y0-dy)*tang;
        
    end
    
    p2(1,i) = x;
    p2(2,i) = y;
   
end

%send undistorted points back to the image-plane
temp =  A*[p2;ones(1,N)];
temp = temp./repmat(temp(3,:),3,1);

points_undis = temp;
