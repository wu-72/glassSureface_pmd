%%原始点云w1（三坐标点云）标志点（maskpoint）
% 测量点云数据w2，标志点（Maskpoints1）
%%两个标志点，平移+旋转+icp完成配准
%clear all;close all;clc;
%filePath =  'C:\Users\Administrator\Desktop\lx\test0907\one\';
%load([filePath,'data04.mat'],"data04","MarkerPoints");
%load([filePath,'results_1.mat'],"Measured_Centroid_W",'Measured_Centroid_We','zernikCoef','Delta_Z');
%load([filePath,'mask_point.mat'],'mark_Centroid_W1');
%load([filePath,'CCD1.mat']);
function [cmm_tform_points,pmd_tform_points] = get_match_cmm(data_cmm,MarkPoints_cmm,Measured_Centroid_W, ...
    zernikCoef,Delta_Z,MarkPoints_pmd_match, R,T,tform_icp,showpic)

w1=Measured_Centroid_W;%pmd测量值
w2=data_cmm;

maskpoint_pmd=MarkPoints_pmd_match(1:2,:);%PMD中的标志点
maskpoint_cmm=MarkPoints_cmm(1:2,:);%三坐标中的标志点
dist_after1 = sqrt(sum((MarkPoints_pmd_match(1,1:2) - MarkPoints_pmd_match(2,1:2)).^2, 2));
dist_after2 = sqrt(sum((MarkPoints_pmd_match(2,1:2) - MarkPoints_pmd_match(3,1:2)).^2, 2));
dist_after3 = sqrt(sum((MarkPoints_pmd_match(1,1:2) - MarkPoints_pmd_match(3,1:2)).^2, 2));
dist_after11 = sqrt(sum((MarkPoints_cmm(1,1:2) - MarkPoints_cmm(2,1:2)).^2, 2));
dist_after12 = sqrt(sum((MarkPoints_cmm(2,1:2) - MarkPoints_cmm(3,1:2)).^2, 2));
dist_after13 = sqrt(sum((MarkPoints_cmm(1,1:2) - MarkPoints_cmm(3,1:2)).^2, 2));

w2_R = maskpoint_pmd(1,:)+((w2+T) - maskpoint_pmd(1,:)) * R';
mark_R = ZernikeSurface(w2_R(:,1),w2_R(:,2),zernikCoef(1:36))+Delta_Z;%+Delta_Z，mark_z是理论高度
pmd_tform_points_R=[w2_R(:,1), w2_R(:,2), mark_R];
% ====================== 新增：RT矩阵配准后计算RMS ======================
% 1. 统一点数（避免维度不一致报错）
min_points = min(size(pmd_tform_points_R,1), size(w2_R,1));
% 2. 计算逐点欧氏距离（X/Y/Z三个维度的距离平方和开根号）
dist_after = sqrt(sum((pmd_tform_points_R(1:min_points,:) - w2_R(1:min_points,:)).^2, 2));
% 3. 计算均方根误差（RMS）：距离的平方求均值后开根号
rms_after_rt= sqrt(mean(dist_after.^2));
% ====================================================================


%（接原代码最后部分）添加ICP精配准
%将点云转换为pointCloud格式（ICP需要此格式）
ptCloud_source = pointCloud(w1);          % 原始点云
ptCloud_target = pointCloud(w2_R); % 优化旋转后的点云w2_R


% 应用ICP变换
w2_icp = pctransform(ptCloud_target, tform_icp);%精配准
w2dianyun=w2_icp.Location;
cmm_tform_points=w2dianyun;

mark_z = ZernikeSurface(w2dianyun(:,1),w2dianyun(:,2),zernikCoef(1:36))+Delta_Z;%+Delta_Z，mark_z是理论高度
d=w2dianyun(:,3)-mark_z;%三坐标-测量值之间的残差

pmd_tform_points=[w2dianyun(:,1), w2dianyun(:,2), mark_z];
                 
% ====================== 新增：ICP配准后计算RMS ======================
% 1. 统一点数（避免维度不一致报错）
min_points = min(size(pmd_tform_points,1), size(w2dianyun,1));
% 2. 计算逐点欧氏距离（X/Y/Z三个维度的距离平方和开根号）
dist_after = sqrt(sum((pmd_tform_points(1:min_points,:) - w2dianyun(1:min_points,:)).^2, 2));
% 3. 计算均方根误差（RMS）：距离的平方求均值后开根号
rms_after_icp = sqrt(mean(dist_after.^2));

fprintf('RT粗配准后RMS：%.6f，ICP配准后RMS：%.6f \n', ...
     rms_after_rt, rms_after_icp);
% ====================================================================




%可视化对比
if showpic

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
%绘制原始点云
scatter3(w1(:,1), w1(:,2),  w1(:,3),...
        'b', 'filled', 'DisplayName', '残差点云');
hold on;
scatter3(MarkPoints_pmd_match(:,1), MarkPoints_pmd_match(:,2),  MarkPoints_pmd_match(:,3),...
        'r', 'filled', 'DisplayName', '残差点云');
end



