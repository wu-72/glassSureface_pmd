function [RMS, PV,measured_centroid,outRes_centroid,measured_zerSur] = Copy_of_validation_compen2(filePath,measureddata, groundtruth, registered_pc, showpic)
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
realdata_pc_intersection = groundtruth(inside_real,:);%PMD数据
measured_pc_intersection = registered_pc(inside_measured,:);%三坐标
% save([filePath,'PMD_real.mat'],"realdata_pc_intersection");
% save([filePath,'SZB_measured.mat'],"measured_pc_intersection");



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
scatter3(groundtruth(:,1),groundtruth(:,2),groundtruth(:,3),'filled','DisplayName','（PMD测量值）realdata');
scatter3(measureddata(:,1),measureddata(:,2),measureddata(:,3),'r.','DisplayName','（粗配准三坐标）曲面测量数据');
scatter3(registered_pc(:,1),registered_pc(:,2),registered_pc(:,3),'g.','DisplayName','（应用ICP后的三坐标）将测得曲面配准到realdata')
end
w1=realdata_pc_intersection;%PMD数据
w2dianyun1=measured_pc_intersection;%三坐标
%计算三坐标对应点的pmdz值
coefficients = ZernikeFit(w1(:,1),w1(:,2),w1(:,3),1:36, 'NollOrder');
mark_z = ZernikeSurface(w2dianyun1(:,1),w2dianyun1(:,2),coefficients(1:36));%+Delta_Z，mark_z是理论高度
%mypmd=[w2dianyun1(:,1),w2dianyun1(:,2),mark_z];
d=w2dianyun1(:,3)-mark_z;%三坐标-测量值之间的残差
%newxyz=w1;
%save([filePath,'oldxy.mat'],"newxyz");
 %coefficients_d= ZernikeFit(w2dianyun1(:,1),w2dianyun1(:,2),d,1:32, 'NollOrder');
 
 % load([filePath,'oldxy.mat']);

sqrt(mean(d(:).^2));%rms(d(:));
%figure; scatter3(w2dianyun1(:,1),w2dianyun1(:,2), d, 10,  'filled');
%% CLH注释
 coefficients_r = ZernikeFit(w2dianyun1(:,1),w2dianyun1(:,2),d,1:32, 'NollOrder');
Z_d=ZernikeSurface(w1(:,1),w1(:,2),coefficients_r(1:32));
%%CLH注释
%save([filePath,'Z_d.mat'],'Z_d');%补偿了噪场
w1_compensated2 =  w1(:,3) + Z_d;%增加补偿值25/31

coefficients_z = ZernikeFit(w2dianyun1(:,1),w2dianyun1(:,2),w2dianyun1(:,3),1:36, 'NollOrder');


%%
measured_zerSur=w1_compensated2;%补偿后的数据
real_zerSur=ZernikeSurface(w1(:,1),w1(:,2),coefficients_z(1:36));
[PV, RMS, outRes] = get_ResidualRMSPV1(measured_zerSur, real_zerSur);%real_zerSur 三坐标拟合出来的数据
measured_centroid=[w1(:,1),w1(:,2),measured_zerSur];
outRes_centroid=[w1(:,1),w1(:,2),outRes];

%% 我的修改
mycoef = ZernikeFit(w1(:,1),w1(:,2),measured_zerSur,1:36, 'NollOrder');%我的
myd=ZernikeSurface(w2dianyun1(:,1),w2dianyun1(:,2),mycoef);

mymeasure=[w2dianyun1(:,1),w2dianyun1(:,2),myd];
figure; scatter3(mymeasure(:,1),mymeasure(:,2), mymeasure(:,3), 10,  'r','filled');
hold on

 scatter3(w2dianyun1(:,1),w2dianyun1(:,2), w2dianyun1(:,3), 10,  'b','filled');
% 
% coef_myz=ZernikeFit(w1(:,1),w1(:,1),measured_zerSur,1:36, 'NollOrder');
% 
% newz=ZernikeSurface(newxyz(:,1),newxyz(:,2),coef_myz(1:36));
% 
% newxyz=[newxyz(:,1),newxyz(:,2),newz];



% rms_value = sqrt(mean(d3(:).^2));%rms(d3(:))
% vecRes = d3(:);
% vecRes(isnan(vecRes)) = [];
% pv = max(vecRes) - min(vecRes);
% % rms = sqrt(mean((vecRes-mean(vecRes)).^2));% rms = rms(vecRes-mean(vecRes));
% pv
% rms




figure;
scatter3(w2dianyun1(:,1), w2dianyun1(:,2),w2dianyun1(:,3),...
    'r', 'filled', 'DisplayName', '配准点云');
hold on;
scatter3(w1(:,1), w1(:,2),  w1_compensated2(:) ,...
    'b', 'filled', 'DisplayName', '配准点云');
figure;
scatter3(measured_centroid(:,1), measured_centroid(:,2), measured_centroid(:,3), 5,measured_centroid(:,3), 'filled');
% hold on;
% scatter3(w2dianyun1(:,1), w2dianyun1(:,2),w2dianyun1(:,3),...
%     'r', 'filled', 'DisplayName', '配准点云');