%%原始点云w1（三坐标点云）标志点（maskpoint）
% 测量点云数据w2，标志点（Maskpoints1）
%%两个标志点，平移+旋转+icp完成配准
%clear all;close all;clc;
%filePath =  'C:\Users\Administrator\Desktop\lx\test0907\one\';
%load([filePath,'data04.mat'],"data04","MarkerPoints");
%load([filePath,'results_1.mat'],"Measured_Centroid_W",'Measured_Centroid_We','zernikCoef','Delta_Z');
%load([filePath,'mask_point.mat'],'mark_Centroid_W1');
%load([filePath,'CCD1.mat']);
function [RMS, PV,measured_centroid,outRes_centroid,cmm_tform_points] = get_match_rms_glass_second(data_cmm,MarkerPoints_cmm,Measured_Centroid_W,Measured_Centroid_We, ...
    zernikCoef,Delta_Z,mark_Centroid_W1,CCD_Centroid_W1_ds,filePath,showpic)

% if isempty(Z_d)
%     disp('数组Z_d为空');
% else
%     disp('数组Z_d非空');
% end
% 

% 
[Maskpoints1, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,mark_Centroid_W1,showpic);

w1=Measured_Centroid_W;%pmd测量值
w2=data_cmm;

maskpoint_pmd=Maskpoints1(2:3,:);%PMD中的标志点
maskpoint_cmm=MarkerPoints_cmm(2:3,:);%三坐标中的标志点

%  [w2_R, mask_R] = get_cloud_RT(w1,w2,maskpoint1,maskpoint_cmm,showpic);%得到配准后的点云，和配准后的标志点，粗配准
load([filePath,'tform_RT.mat'],'R','T');
w2_R = maskpoint_pmd(1,:)+((w2+T) - maskpoint_pmd(1,:)) * R';

% w2_R=w2;


%（接原代码最后部分）添加ICP精配准
%将点云转换为pointCloud格式（ICP需要此格式）
ptCloud_source = pointCloud(w1);          % 原始点云
ptCloud_target = pointCloud(w2_R); % 优化旋转后的点云w2_R
% 设置ICP参数（关键调整！）
% [tform_icp, ~, rmse] = pcregistericp(ptCloud_target, ptCloud_source, ...
%     'MaxIterations', 100, ...
%     'Tolerance', [1e-6, 1e-6], ...
%     'Metric', 'pointToPoint', ...  % 若无法向量数据，用pointToPoint
%     'Verbose', false);
load([filePath,'tform_icp.mat'],'tform_icp');%把变换矩阵存下来

% 应用ICP变换
w2_icp = pctransform(ptCloud_target, tform_icp);%精配准
w2dianyun=w2_icp.Location;
cmm_tform_points=w2dianyun;
% save([filePath,'cmm_tform_points.mat'],'cmm_tform_points');%把icp后的三坐标存下来


% w2dianyun=w2;

mark_z = ZernikeSurface(w2dianyun(:,1),w2dianyun(:,2),zernikCoef(1:36))+Delta_Z;%+Delta_Z，mark_z是理论高度
d=w2dianyun(:,3)-mark_z;%三坐标-测量值之间的残差

pmd_tform_points=[w2dianyun(:,1), w2dianyun(:,2), mark_z];
% save([filePath,'pmd_tform_points.mat'],'pmd_tform_points');%把变换后的pmd三坐标点位置存下来

[PV_d, RMSd_d, outRes1_d] = get_ResidualRMSPV1(mark_z, w2dianyun(:,3));%real_zerSur 三坐标拟合出来的数据
RMSd_d
PV_d

% w2dianyun_zd=w2dianyun(:,3)-Z_d;
% real_d=w2dianyun_zd-mark_z;%三坐标-测量值之间的残差


% sqrt(mean(d(:).^2));%rms(d(:));
%figure; scatter3(w2dianyun1(:,1),w2dianyun1(:,2), d, 10,  'filled');
% coefficients_r = ZernikeFit(w2dianyun(:,1),w2dianyun(:,2),d,1:32, 'NollOrder');

%从此处开始修改251124
% Z_d=ZernikeSurface(w2dianyun(:,1),w2dianyun(:,2),coefficients_cmm(1:36));
load([filePath,'coefficients_cmm.mat'],'coefficients_cmm');
load([filePath,'normParam_cmm.mat'],'normParam_cmm');
order = 8; % 拟合阶数
visQ = false; % 开启可视化
Z_d = ChebyshevSurface(w2dianyun(:,1),w2dianyun(:,2), coefficients_cmm, normParam_cmm, order);

w2dianyun_zd=w2dianyun(:,3)-Z_d;
real_d=w2dianyun_zd-mark_z;%三坐标-测量值之间的残差

[PV, RMS, outRes1] = get_ResidualRMSPV1(mark_z, w2dianyun_zd);%real_zerSur 三坐标拟合出来的数据
measured_centroid=[w2dianyun(:,1),w2dianyun(:,2),mark_z];
outRes_centroid=[w2dianyun(:,1),w2dianyun(:,2),outRes1];
measured_zerSur=mark_z;


%可视化对比
if showpic
% figure;
% pcshowpair(ptCloud_source, w2_icp, 'VerticalAxis', 'Y');
% title('ICP优化后的配准结果', 'FontSize', 14);
% xlabel('X'); ylabel('Y'); zlabel('Z');
% legend('原始点云', 'ICP配准点云');
% grid on; axis equal; view(3);

figure;
%绘制原始点云
scatter3(w1(:,1), w1(:,2), w1(:,3),...
        'b', 'filled', 'DisplayName', '配准点云');
hold on;
%绘制旋转后的点云
scatter3(w2dianyun(:,1), w2dianyun(:,2), w2dianyun(:,3),...
        'r', 'filled', 'DisplayName', '配准后点云');
hold on;
%绘制旋转后的点云
scatter3(w2dianyun(:,1), w2dianyun(:,2), mark_z(:),...
        'g', 'filled', 'DisplayName', '配准点云');
figure;
%绘制原始点云
scatter3(w2dianyun(:,1), w2dianyun(:,2), d(:),...
        'g', 'filled', 'DisplayName', '残差点云');

figure;
scatter3(w2dianyun(:,1), w2dianyun(:,2), w2dianyun_zd(:),...
        'r', 'filled', 'DisplayName', '配准后点云');
hold on;
%绘制旋转后的点云
scatter3(w2dianyun(:,1), w2dianyun(:,2), mark_z(:),...
        'g', 'filled', 'DisplayName', '配准点云');
figure;
%绘制原始点云
scatter3(w2dianyun(:,1), w2dianyun(:,2), real_d(:),...
        'g', 'filled', 'DisplayName', '残差点云');

end

% 
% save([filePath,'outRes_centroid.mat'],'outRes_centroid');
% save([filePath,'measured_centroid.mat'],'measured_centroid');
% save([filePath,'Measured_Centroid_W.mat'],'Measured_Centroid_W');
% save([filePath,'measured_zerSur.mat'],'measured_zerSur');


