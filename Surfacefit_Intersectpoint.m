function [newX,newY,newZ,X_ds,Y_ds,Z_ds, CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used] = Surfacefit_Intersectpoint(Measured_Points_W_Best,polyFit_Type,Display_polyfit_results,if_use_all_points,intersection_points_type, ...
    Camera_Center_W1, CCD_Centroid_W1,CCD_Centroid_W1_ds,Screen_Centroid_W_C1_ds)

%% 双目拟合曲面然后求交点 :一般双目曲面和GT也就差个200-300um 
sf = PolynomialFit(Measured_Points_W_Best(:,1),Measured_Points_W_Best(:,2),Measured_Points_W_Best(:,3), polyFit_Type, Display_polyfit_results);
if if_use_all_points
    IncidenceVec_C1_used = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1); % 计算入射光向量
    IncidenceVec_C1_ds = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1_ds);% 计算采样入射光向量
    Screen_Centroid_W_C1_used = Screen_Centroid_W_C1;
    CCD_Centroid_W1_used = CCD_Centroid_W1;
else
    IncidenceVec_C1_used = get_IncidenceVec_ypd(Camera_Center_W1, CCD_Centroid_W1_ds); % 计算入射光向量
    Screen_Centroid_W_C1_used = Screen_Centroid_W_C1_ds;
    CCD_Centroid_W1_used = CCD_Centroid_W1_ds;
end
if strcmp(intersection_points_type, 'Measured_points')
    % 使用Measured_Point_W_Best作为X,Y的结果
    X = Measured_Points_W_Best(:,1);
    Y = Measured_Points_W_Best(:,2);
    Z = feval(sf, Measured_Points_W_Best(:,1),Measured_Points_W_Best(:,2));
elseif strcmp(intersection_points_type, 'Poly22_ideal') % if_use_all_points也要计算一个采样交点
    % 使用poly22与直线相交的解析解
    coeff_names = coeffnames(sf);
    coeff_values = coeffvalues(sf);
    equations_coeffs = zeros(size(CCD_Centroid_W1_used,1),3);
    t_roots = zeros(size(CCD_Centroid_W1_used,1),1);
    for i = 1:length(coeff_names)
        eval([coeff_names{i}, ' = ', num2str(coeff_values(i)), ';']);
    end
    equations_coeffs(:,1) = p20*IncidenceVec_C1_used(:,1).^2+p11*IncidenceVec_C1_used(:,1).*IncidenceVec_C1_used(:,2)+p02*IncidenceVec_C1_used(:,2).^2;
    equations_coeffs(:,2) = p10*IncidenceVec_C1_used(:,1)+p01*IncidenceVec_C1_used(:,2)+2*p20*Camera_Center_W1(1)*IncidenceVec_C1_used(:,1)+p11*Camera_Center_W1(1)*IncidenceVec_C1_used(:,2)+p11*Camera_Center_W1(2)*IncidenceVec_C1_used(:,1)+2*p02*Camera_Center_W1(2)*IncidenceVec_C1_used(:,2)-IncidenceVec_C1_used(:,3);
    equations_coeffs(:,3) = p00-Camera_Center_W1(3)+p10*Camera_Center_W1(1)+p01*Camera_Center_W1(2)+p20*Camera_Center_W1(1).^2+p11*Camera_Center_W1(1)*Camera_Center_W1(2)+p02*Camera_Center_W1(2).^2;
    parfor i =1:size(CCD_Centroid_W1_used,1)
        t = roots([equations_coeffs(i,1),equations_coeffs(i,2),equations_coeffs(i,3)]);
        t = t(t<2000); % 这里有时要调一下，特别是系统有很大变化时,
        t_roots(i) = t(t>0);
    end
    X = Camera_Center_W1(1)+t_roots.*IncidenceVec_C1_used(:,1);
    Y = Camera_Center_W1(2)+t_roots.*IncidenceVec_C1_used(:,2);
    Z = Camera_Center_W1(3)+t_roots.*IncidenceVec_C1_used(:,3);

else 
    % 使用虚拟平面作为X,Y的结果
   % intersection_points_Virtual_plane1 = Camera_Center_W1 + t .* IncidenceVec_C1_used;%得到平面的交点
    X = Measured_Points_W_Best(:,1);%intersection_points_Virtual_plane1
    Y = Measured_Points_W_Best(:,2);
    Z = zeros(size(Y,1),1);
    if ~strcmp(intersection_points_type, 'Virtual_plane')
       disp("未知的双目求交点方法，默认使用'Virtual_plane'")
    end
end
% 如果计算所有点，那么拟合曲面仍然采样，但是计算交点不采样
if if_use_all_points
    % 使用poly22与直线相交的解析解
    coeff_names = coeffnames(sf);
    coeff_values = coeffvalues(sf);
    equations_coeffs = zeros(size(CCD_Centroid_W1_ds,1),3);
    t_roots = zeros(size(CCD_Centroid_W1_ds,1),1);
    for i = 1:length(coeff_names)
        eval([coeff_names{i}, ' = ', num2str(coeff_values(i)), ';']);
    end
    equations_coeffs(:,1) = p20*IncidenceVec_C1_ds(:,1).^2+p11*IncidenceVec_C1_ds(:,1).*IncidenceVec_C1_ds(:,2)+p02*IncidenceVec_C1_ds(:,2).^2;
    equations_coeffs(:,2) = p10*IncidenceVec_C1_ds(:,1)+p01*IncidenceVec_C1_ds(:,2)+2*p20*Camera_Center_W1(1)*IncidenceVec_C1_ds(:,1)+p11*Camera_Center_W1(1)*IncidenceVec_C1_ds(:,2)+p11*Camera_Center_W1(2)*IncidenceVec_C1_ds(:,1)+2*p02*Camera_Center_W1(2)*IncidenceVec_C1_ds(:,2)-IncidenceVec_C1_ds(:,3);
    equations_coeffs(:,3) = p00-Camera_Center_W1(3)+p10*Camera_Center_W1(1)+p01*Camera_Center_W1(2)+p20*Camera_Center_W1(1).^2+p11*Camera_Center_W1(1)*Camera_Center_W1(2)+p02*Camera_Center_W1(2).^2;
    parfor i =1:size(CCD_Centroid_W1_ds,1)
        t = roots([equations_coeffs(i,1),equations_coeffs(i,2),equations_coeffs(i,3)]);
        t_roots(i) = t(t>0);
    end
    X_ds = Camera_Center_W1(1)+t_roots.*IncidenceVec_C1_ds(:,1);
    Y_ds = Camera_Center_W1(2)+t_roots.*IncidenceVec_C1_ds(:,2);
    Z_ds = Camera_Center_W1(3)+t_roots.*IncidenceVec_C1_ds(:,3);
%     figure;plot3(X_ds,Y_ds,Z_ds,'b.');title("POLY拟合的采样双目曲面")
else
    X_ds =X;
    Y_ds =Y;
    Z_ds =Z;
end

if Display_polyfit_results
    figure;title("POLY拟合的双目曲面");
    scatter3(X, Y, Z, 5, Z, 'filled');
    xlabel('X');    ylabel('Y');    zlabel('Z');colorbar;
end

% 删NAN并保存
rows_with_nan_x = any(isnan(X), 2);
rows_with_nan_y = any(isnan(Y), 2);
rows_with_nan_z = any(isnan(Z), 2);
X_cleaned = X(~rows_with_nan_x, :);
Y_cleaned = Y(~rows_with_nan_x, :);
Z_cleaned = Z(~rows_with_nan_x, :);
Screen_Centroid_W_C1_used = Screen_Centroid_W_C1_used(~rows_with_nan_x, :);
IncidenceVec_C1_used = IncidenceVec_C1_used(~rows_with_nan_x, :);
% if Verify_sys_calib_accuracy
%     intersection_points_Virtual_plane1 = intersection_points_Virtual_plane1(~rows_with_nan_x, :);
% end
% X = X_cleaned;
% Y = Y_cleaned;
% Z = Z_cleaned;

assert(all(size(X)==size(Y)) && all(size(X)==size(Z)),"删除nan时发生了错误");
% Polyfit_Time = toc;disp(['曲面拟合运行时间: ',num2str(Polyfit_Time),'秒']);

% 双目点云刚体变换
optimized_params = [0,0,0,0,0,0];
transformed_pc = transformPointCloud([X,Y,Z], optimized_params); 
ptCloudOut = transformed_pc.Location;
newX = ptCloudOut(:,1);
newY = ptCloudOut(:,2);
newZ = ptCloudOut(:,3);

end


