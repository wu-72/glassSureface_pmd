%%原始点云w1（三坐标点云）标志点（maskpoint）
% 测量点云数据w2，标志点（Maskpoints1）
%%两个标志点，平移+旋转+icp完成配准

function [w2dianyun] = get_match_glass(Measured_Centroid_W1,Measured_Centroid_W2, showpic)

% [Maskpoints1, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,mark_Centroid_W1,showpic);
w1=Measured_Centroid_W1;%pmd测量值
w2=Measured_Centroid_W2;
% coefficients = ZernikeFit(w1(:,1),w1(:,2),w1(:,3),1:36, 'NollOrder');
maskpoint=w1(2:3,:);%PMD中的标志点
Maskpoints1=w2(2:3,:);%三坐标中的标志点

% ====================== 新增：RT矩阵配准前计算RMS ======================
% 1. 统一点数（避免维度不一致报错）
min_points = min(size(w1,1), size(w2,1));
% 2. 计算逐点欧氏距离（X/Y/Z三个维度的距离平方和开根号）
dist_before = sqrt(sum((w1(1:min_points,:) - w2(1:min_points,:)).^2, 2));
% 3. 计算均方根误差（RMS）：距离的平方求均值后开根号
rms_before_rt = sqrt(mean(dist_before.^2));
% ====================================================================


[w2_R, mask_R] = get_cloud_RT(w1,w2,maskpoint,Maskpoints1,showpic);%得到配准后的点云，和配准后的标志点，粗配准
if showpic
    figure;
    scatter3(w1(:,1), w1(:,2), w1(:,3),  'r','filled');
    hold on;
    scatter3(maskpoint(:,1), maskpoint(:,2),maskpoint(:,3), 100, 'r', 'filled');
    hold on;
    scatter3(Maskpoints1(:,1), Maskpoints1(:,2),Maskpoints1(:,3), 100, 'g', 'filled');
     hold on;
    scatter3(w2(:,1), w2(:,2), w2(:,3),  'g','filled');
   hold on;
    scatter3(w2_R(:,1), w2_R(:,2), w2_R(:,3),  'b','filled');
    hold on;
end

% ====================== 新增：RT矩阵配准后计算RMS ======================
% 1. 统一点数（避免维度不一致报错）
min_points = min(size(w1,1), size(w2_R,1));
% 2. 计算逐点欧氏距离（X/Y/Z三个维度的距离平方和开根号）
dist_after = sqrt(sum((w1(1:min_points,:) - w2_R(1:min_points,:)).^2, 2));
% 3. 计算均方根误差（RMS）：距离的平方求均值后开根号
rms_after_rt= sqrt(mean(dist_after.^2));
% ====================================================================

%（接原代码最后部分）添加ICP精配准
%将点云转换为pointCloud格式（ICP需要此格式）
ptCloud_source = pointCloud(w1);          % 原始点云
ptCloud_target = pointCloud(w2_R); % 优化旋转后的点云w2_R
%设置ICP参数（关键调整！）
[tform_icp, ~, rmse] = pcregistericp(ptCloud_target, ptCloud_source, ...
    'MaxIterations', 100, ...
    'Tolerance', [1e-6, 1e-6], ...
    'Metric', 'pointToPoint', ...  % 若无法向量数据，用pointToPoint
    'Verbose', false);

% 应用ICP变换
w2_icp = pctransform(ptCloud_target, tform_icp);%精配准
w2dianyun=w2_icp.Location;

% ====================== 新增：ICP配准后计算RMS ======================
% 1. 统一点数（避免维度不一致报错）
min_points = min(size(w1,1), size(w2dianyun,1));
% 2. 计算逐点欧氏距离（X/Y/Z三个维度的距离平方和开根号）
dist_after = sqrt(sum((w1(1:min_points,:) - w2dianyun(1:min_points,:)).^2, 2));
% 3. 计算均方根误差（RMS）：距离的平方求均值后开根号
rms_after_icp = sqrt(mean(dist_after.^2));

fprintf('配准前RMS：%.6f，RT粗配准后RMS：%.6f，ICP配准后RMS：%.6f \n', ...
    rms_before_rt, rms_after_rt, rms_after_icp);
% ====================================================================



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

end
end

