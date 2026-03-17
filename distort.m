function [ points_dis ] = distort(points, distortion, cameraMatrix)
    %20240517:CODE PeideYang,为去畸变的像素坐标加畸变。用于图像平面点求初始的坐标
    p = points;
    if size(p,2)==3
        p = p';
    end
    
    distored = p*0;
    if numel(distortion)>5
        error('give up to five distortion coeeficient');
    end
    
    if numel(distortion)~=5
        distortion(numel(distortion):5)=0;
    end
    
    N = size(p,2);
    k = distortion;
    A = cameraMatrix;
    cx = A(1,3);
    cy = A(2,3);
    fx = A(1,1);
    fy = A(2,2);


    p2_homogeneous = A \ p; % 求解齐次坐标
    % 归一化齐次坐标
    p2_normalized = p2_homogeneous ./ p2_homogeneous(3,:); % 对每个点进行归一化
    p = p2_normalized(1:2, :); % 去掉齐次坐标的第三行

    for i = 1:N
        % get undistorted pixel coordinate
        x = p(1,i);
        y = p(2,i);
        % distortion
        r2 = x*x + y*y;
        radial_dist = 1 + k(1)*r2 + k(2)*r2*r2 + k(5)*r2*r2*r2;
        x_corrected = x * radial_dist + 2*k(3)*x*y + k(4)*(r2 + 2*x*x);
        y_corrected = y * radial_dist + k(3)*(r2 + 2*y*y) + 2*k(4)*x*y;
        distored(1,i) = (fx * x_corrected + cx);
        distored(2,i) = (fy * y_corrected + cy);
    end

    points_dis = distored;
end