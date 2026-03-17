function [Maskpoints1, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,mark_Centroid_W1,showpic)
Measured_data=Measured_Centroid_W;
Measured_Centroid_W=Measured_Centroid_We;
CCD1=CCD_Centroid_W1_ds;
markerPoints=mark_Centroid_W1;
%%zernike拟合x,y,z面
coefficients_x = ZernikeFit(CCD1(:,1),CCD1(:,2),Measured_Centroid_W(:,1),1:36, 'NollOrder');
coefficients_y = ZernikeFit(CCD1(:,1),CCD1(:,2),Measured_Centroid_W(:,2),1:36, 'NollOrder');
coefficients_z = ZernikeFit(CCD1(:,1),CCD1(:,2),Measured_Centroid_W(:,3),1:36, 'NollOrder');
% coefficients_x(1:3) = 0;
% coefficients_y(1:3) = 0;  
mark_x = ZernikeSurface(markerPoints(:,1),markerPoints(:,2),coefficients_x(1:36));
mark_y = ZernikeSurface(markerPoints(:,1),markerPoints(:,2),coefficients_y(1:36));
mark_z = ZernikeSurface(markerPoints(:,1),markerPoints(:,2),coefficients_z(1:36));

mark_x1 = ZernikeSurface(CCD1(:,1),CCD1(:,2),coefficients_x(1:36));
mark_y1 = ZernikeSurface(CCD1(:,1),CCD1(:,2),coefficients_y(1:36));
mark_z1 = ZernikeSurface(CCD1(:,1),CCD1(:,2),coefficients_z(1:36));
a=mark_x1-Measured_Centroid_W(:,1);
b=mark_y1-Measured_Centroid_W(:,2);
c=mark_z1-Measured_Centroid_W(:,3);
rms(a(:))
% figure;hold on;
% scatter3(CCD1(:,1),CCD1(:,2), a, 10,  'filled');
if showpic
figure;
scatter3(Measured_data(:,1), Measured_data(:,2), Measured_data(:,3), 5, Measured_data(:,3), 'filled');
hold on;
scatter3(mark_x,mark_y , mark_z, 'filled', 'MarkerFaceColor', 'r'); % 第二个点为蓝色
xlabel('X');    ylabel('Y');    zlabel('Z');title('3D Point Cloud');colorbar;
figure;
scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3), 5, Measured_Centroid_W(:,3), 'filled');
hold on;
scatter3(mark_x,mark_y , mark_z, 'filled', 'MarkerFaceColor', 'r');  % 第二个点为蓝色
xlabel('X');    ylabel('Y');    zlabel('Z');title('3D Point Cloud without scots');colorbar;
end
Maskpoints1 = [mark_x(:),mark_y(:),mark_z(:)];
% save([filePath,'PMDMaskpoints1.mat'],"Maskpoints1");
% distance_s = sqrt(sum((MarkerPoints(1,:) - MarkerPoints(2,:)).^2,2));
distance_m = sqrt(sum((Maskpoints1 (1,:) - Maskpoints1 (2,:)).^2,2));
