function [RMS, PV,measured_centroid,outRes_centroid,measured_zerSur] = validation_compen_change1(filePath,measureddata, groundtruth, registered_pc, showpic)
% 计算每组点云的凸包
k1 = convhull(registered_pc(:,1), registered_pc(:,2)); % 第一组点的凸包，%groundtruth就是w1，registered_pc=w2dianyun
k2 = convhull(groundtruth(:,1), groundtruth(:,2)); % 第二组点的凸包
% 获取边界上的点（凸包）
boundaryPoints1 = [registered_pc(k1,1),registered_pc(k1,2)];
boundaryPoints2 = groundtruth(k2, 1:2);
% 使用 polyshape 创建多边形
poly1 = polyshape(boundaryPoints1);
    poly2 = polyshape(boundaryPoints2);
% 计算多边形的交集
[polyout, ~] = intersect(poly1, poly2);
% 检查点的二维坐标(X, Y)是否在多边形内，只取点的前两个坐标，即X和Y
inside_real = isinterior(polyout, groundtruth(:,1),groundtruth(:,2));
inside_measured = isinterior(polyout, registered_pc(:,1),registered_pc(:,2));
% 得到两组点云的相交区点
realdata_pc_intersection = groundtruth(inside_real,:);
measured_pc_intersection = registered_pc(inside_measured,:);
if showpic
% figure;
% scatter3(realdata_pc_intersection(:,1), realdata_pc_intersection(:,2),realdata_pc_intersection(:,3),...
%     'r', 'filled', 'DisplayName', '配准点云');
% hold on;
% scatter3(measured_pc_intersection(:,1),measured_pc_intersection(:,2),measured_pc_intersection(:,3) ,...
%     'b', 'filled', 'DisplayName', '配准点云');
figure;
plot(poly1, 'FaceColor', 'red', 'FaceAlpha', 0.5);
hold on;
plot(poly2, 'FaceColor', 'blue', 'FaceAlpha', 0.5);
plot(polyout, 'FaceColor', 'green', 'FaceAlpha', 0.5);
plot(realdata_pc_intersection(:,1),realdata_pc_intersection(:,2),"b.");
plot(measured_pc_intersection(:,1),measured_pc_intersection(:,2),"r.");
hold off;
legend('配准测得曲面边界', '真实点云边界', 'Intersection');
figure;hold on;legend();
scatter3(groundtruth(:,1),groundtruth(:,2),groundtruth(:,3),'filled','DisplayName','realdata');
scatter3(measureddata(:,1),measureddata(:,2),measureddata(:,3),'r.','DisplayName','曲面测量数据');
scatter3(registered_pc(:,1),registered_pc(:,2),registered_pc(:,3),'g.','DisplayName','将测得曲面配准到realdata')
end
w1=realdata_pc_intersection;
w2dianyun1=measured_pc_intersection;
%计算三坐标对应点的pmdz值
coefficients = ZernikeFit(w1(:,1),w1(:,2),w1(:,3),1:36, 'NollOrder');
mark_z = ZernikeSurface(w2dianyun1(:,1),w2dianyun1(:,2),coefficients(1:36));%+Delta_Z，mark_z是理论高度
d=w2dianyun1(:,3)-mark_z;%三坐标-测量值之间的残差

if showpic
figure;
scatter3(w2dianyun1(:,1),w2dianyun1(:,2),d(:,1),'r.','DisplayName','ICP配准后的残差数据');
end

sqrt(mean(d(:).^2));%rms(d(:));
%figure; scatter3(w2dianyun1(:,1),w2dianyun1(:,2), d, 10,  'filled');
coefficients_r = ZernikeFit(w2dianyun1(:,1),w2dianyun1(:,2),d,1:32, 'NollOrder');

%从此处开始修改251124
% Z_d=ZernikeSurface(w1(:,1),w1(:,2),coefficients_r(1:32));
Z_d=ZernikeSurface(w2dianyun1(:,1),w2dianyun1(:,2),coefficients_r(1:32));

save([filePath,'Z_d.mat'],'Z_d');

w2dianyun1_zd= w2dianyun1(:,3)-Z_d;
[PV, RMS, outRes1] = get_ResidualRMSPV1(mark_z, w2dianyun1_zd);%real_zerSur 三坐标拟合出来的数据
measured_centroid=[w2dianyun1(:,1),w2dianyun1(:,2),mark_z];
outRes_centroid=[w2dianyun1(:,1),w2dianyun1(:,2),outRes1];
measured_zerSur=mark_z;

figure; scatter3(w2dianyun1(:,1),w2dianyun1(:,2), outRes1, 10,  'filled');
figure;
scatter3(w2dianyun1(:,1), w2dianyun1(:,2),w2dianyun1_zd(:),...
    'r', 'filled', 'DisplayName', '配准点云');
hold on;
scatter3(w2dianyun1(:,1), w2dianyun1(:,2),  mark_z(:) ,...
    'b', 'filled', 'DisplayName', '配准点云');
figure;
scatter3(measured_centroid(:,1), measured_centroid(:,2), measured_centroid(:,3), 5,measured_centroid(:,3), 'filled');


% w1_compensated2 =  w1(:,3) + Z_d;%增加补偿值25/31
% 
% coefficients_z = ZernikeFit(w2dianyun1(:,1),w2dianyun1(:,2),w2dianyun1(:,3),1:36, 'NollOrder');
% measured_zerSur=w1_compensated2;%补偿后的数据
% real_zerSur=ZernikeSurface(w1(:,1),w1(:,2),coefficients_z(1:36));
% [PV, RMS, outRes] = get_ResidualRMSPV1(measured_zerSur, real_zerSur);%real_zerSur 三坐标拟合出来的数据
% measured_centroid=[w1(:,1),w1(:,2),measured_zerSur];
% outRes_centroid=[w1(:,1),w1(:,2),outRes];
% % rms_value = sqrt(mean(d3(:).^2));%rms(d3(:))
% % vecRes = d3(:);
% % vecRes(isnan(vecRes)) = [];
% % pv = max(vecRes) - min(vecRes);
% % % rms = sqrt(mean((vecRes-mean(vecRes)).^2));% rms = rms(vecRes-mean(vecRes));
% % pv
% % rms
% figure; scatter3(w1(:,1),w1(:,2), outRes, 10,  'filled');
% 
% figure;
% scatter3(w2dianyun1(:,1), w2dianyun1(:,2),w2dianyun1(:,3),...
%     'r', 'filled', 'DisplayName', '配准点云');
% hold on;
% scatter3(w1(:,1), w1(:,2),  w1_compensated2(:) ,...
%     'b', 'filled', 'DisplayName', '配准点云');
% figure;
% scatter3(measured_centroid(:,1), measured_centroid(:,2), measured_centroid(:,3), 5,measured_centroid(:,3), 'filled');
% % hold on;
% % scatter3(w2dianyun1(:,1), w2dianyun1(:,2),w2dianyun1(:,3),...
% %     'r', 'filled', 'DisplayName', '配准点云');