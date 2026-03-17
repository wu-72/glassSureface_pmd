%%原始点云w1（三坐标点云）标志点（maskpoint）
% 测量点云数据w2，标志点（Maskpoints1）
%%两个标志点，平移+旋转+icp完成配准
%clear all;close all;clc;
%filePath =  'C:\Users\Administrator\Desktop\lx\test0907\one\';
%load([filePath,'data04.mat'],"data04","MarkerPoints");
%load([filePath,'results_1.mat'],"Measured_Centroid_W",'Measured_Centroid_We','zernikCoef','Delta_Z');
%load([filePath,'mask_point.mat'],'mark_Centroid_W1');
%load([filePath,'CCD1.mat']);
%%输入参数：
% data04	矩阵（N×3）	三坐标测量的原始点云数据（配准目标点云 w2）	从data04.mat加载，每一行是一个点的 (X,Y,Z) 坐标
% MarkerPoints	矩阵（M×3）	三坐标点云中的标志点坐标（粗配准的参考标志点）	从data04.mat加载，通常 M=2（两个标志点），用于粗配准的旋转 / 平移基准
% Measured_Centroid_W	矩阵（N×3）	PMD（相位偏折术）测量的原始点云数据（配准源点云 w1）	从results_1.mat加载，是光学测量的原始点云
% Measured_Centroid_We	矩阵（N×3）/ 向量	PMD 测量点云的辅助数据（如相位 / 高度修正中间值）	从results_1.mat加载，用于get_markpoint_pmd提取 PMD 标志点
% zernikCoef	向量（1×36）	泽尼克多项式拟合系数（前 36 项）	从results_1.mat加载，用于计算理论高度mark_z
% Delta_Z	标量（数值）	高度补偿偏移量	从results_1.mat加载，叠加到泽尼克拟合高度中修正系统误差
% mark_Centroid_W1	矩阵（M×3）	PMD 点云标志点的参考坐标（用于提取 PMD 实际标志点）	从mask_point.mat加载，作为get_markpoint_pmd的标志点匹配基准
% CCD_Centroid_W1_ds	矩阵（N×3）	CCD 相机采集的点云下采样数据	从CCD1.mat加载，辅助get_markpoint_pmd定位 PMD 标志点
% filePath	字符串	数据保存路径（如'C:\Users\...\test0907\one\'）	用于保存配准结果、残差数据、中间矩阵等文件
% showpic	逻辑值（0/1）	是否显示可视化图形（点云配准对比、残差分布等）	1 = 显示所有 figure，0 = 不显示，仅输出数值结果
function [RMS, PV,measured_centroid,outRes_centroid] = compense_data_rms(data04,MarkerPoints,Measured_Centroid_W,Measured_Centroid_We, ...
    zernikCoef,Delta_Z,mark_Centroid_W1,CCD_Centroid_W1_ds,filePath,showpic)



[Maskpoints1, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,mark_Centroid_W1,showpic);

w1=Measured_Centroid_W;%pmd测量值
w2=data04;
% coefficients = ZernikeFit(w1(:,1),w1(:,2),w1(:,3),1:36, 'NollOrder');
maskpoint=Maskpoints1(2:3,:);%PMD中的标志点
Maskpoints1=MarkerPoints(2:3,:);%三坐标中的标志点
if showpic
    figure;
    scatter3(w1(:,1), w1(:,2), w1(:,3), 5, w1(:,3), 'filled');
    hold on;
    scatter3(maskpoint(:,1), maskpoint(:,2),maskpoint(:,3), 100, 'r', 'filled');
    figure;
    scatter3(w2(:,1), w2(:,2), w2(:,3), 5, w2(:,3), 'filled');
    hold on;
end
[w2_R, mask_R] = get_cloud_RT(w1,w2,maskpoint,Maskpoints1,showpic);%得到配准后的点云，和配准后的标志点，粗配准
%（接原代码最后部分）添加ICP精配准
%将点云转换为pointCloud格式（ICP需要此格式）
ptCloud_source = pointCloud(w1);          % 原始点云
ptCloud_target = pointCloud(w2_R); % 优化旋转后的点云w2_R
%设置ICP参数（关键调整！）
[tform_icp, ~, rmse] = pcregistericp(ptCloud_target, ptCloud_source, ...
    'MaxIterations', 100, ...
    'Tolerance', [1e-6, 1e-6], ...
    'Metric', 'pointToPoint', ...  % 若无法向量数据，用pointToPoint
    'Verbose', true);

save([filePath,'tform_icp.mat'],'tform_icp');

% 应用ICP变换
w2_icp = pctransform(ptCloud_target, tform_icp);%精配准
w2dianyun=w2_icp.Location  ;


mark_z = ZernikeSurface(w2dianyun(:,1),w2dianyun(:,2),zernikCoef(1:36))+Delta_Z;%+Delta_Z，mark_z是理论高度
d=w2dianyun(:,3)-mark_z;%三坐标-测量值之间的残差

% w2dianyun_zd=w2dianyun(:,3)-Z_d;
% real_d=w2dianyun_zd-mark_z;%三坐标-测量值之间的残差


sqrt(mean(d(:).^2));%rms(d(:));
%figure; scatter3(w2dianyun1(:,1),w2dianyun1(:,2), d, 10,  'filled');
coefficients_r = ZernikeFit(w2dianyun(:,1),w2dianyun(:,2),d,1:32, 'NollOrder');

%从此处开始修改251124
Z_d=ZernikeSurface(w2dianyun(:,1),w2dianyun(:,2),coefficients_r(1:32));

save([filePath,'Z_d.mat'],'Z_d');

w2dianyun_zd=w2dianyun(:,3)-Z_d;
real_d=w2dianyun_zd-mark_z;%三坐标-测量值之间的残差

[PV, RMS, outRes1] = get_ResidualRMSPV1(mark_z, w2dianyun_zd);%real_zerSur 三坐标拟合出来的数据
measured_centroid=[w2dianyun(:,1),w2dianyun(:,2),mark_z];
outRes_centroid=[w2dianyun(:,1),w2dianyun(:,2),outRes1];
measured_zerSur=mark_z;


%可视化对比
if showpic
figure;
pcshowpair(ptCloud_source, w2_icp, 'VerticalAxis', 'Y');
title('ICP优化后的配准结果', 'FontSize', 14);
xlabel('X'); ylabel('Y'); zlabel('Z');
legend('原始点云', 'ICP配准点云');
grid on; axis equal; view(3);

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

%可视化对比
if showpic
figure;
pcshowpair(ptCloud_source, w2_icp, 'VerticalAxis', 'Y');
title('ICP优化后的配准结果', 'FontSize', 14);
xlabel('X'); ylabel('Y'); zlabel('Z');
legend('原始点云', 'ICP配准点云');
grid on; axis equal; view(3);

figure;
%绘制原始点云
scatter3(w1(:,1), w1(:,2), w1(:,3),...
        'b', 'filled', 'DisplayName', '配准点云');
hold on;
%绘制旋转后的点云
scatter3(w2dianyun(:,1), w2dianyun(:,2), w2dianyun_zd(:),...
        'r', 'filled', 'DisplayName', '配准后点云');
end
% %[RMS, PV,measured_centroid,outRes_centroid,measured_zerSur] = validation_compen(w2_R,w1, w2dianyun, 1);%w2_R=400*3旋转后的  ,w2dianyun=400*3icp配准后的
% %[RMS, PV,measured_centroid,outRes_centroid,measured_zerSur] = Copy_of_validation_compen(filePath,w2_R,w1, w2dianyun, 1);%w2_R=400*3粗配准后的  ,w2dianyun=400*3精配准后的
% [RMS, PV,measured_centroid,outRes_centroid,measured_zerSur] = validation_compen_change1(filePath,w2_R,w1, w2dianyun, 1);%w2_R=400*3粗配准后的  ,w2dianyun=400*3精配准后的

save([filePath,'outRes_centroid.mat'],'outRes_centroid');
save([filePath,'measured_centroid.mat'],'measured_centroid');
save([filePath,'Measured_Centroid_W.mat'],'Measured_Centroid_W');
save([filePath,'measured_zerSur.mat'],'measured_zerSur');


