%%原始点云w1（三坐标点云）标志点（maskpoint）
% 测量点云数据w2，标志点（Maskpoints1）
%%两个标志点，平移+旋转+icp完成配准

function [w2dianyun] = get_match_glass_mark(w1_mark,w2_mark,Measured_Centroid_W1,Measured_Centroid_W2, showpic)

% [Maskpoints1, distance_m] = get_markpoint_pmd(Measured_Centroid_W,Measured_Centroid_We,CCD_Centroid_W1_ds,mark_Centroid_W1,showpic);
w1=Measured_Centroid_W1;%pmd测量值
w2=Measured_Centroid_W2;
% coefficients = ZernikeFit(w1(:,1),w1(:,2),w1(:,3),1:36, 'NollOrder');
maskpoint=w1_mark(3:4,:);%PMD中的标志点
Maskpoints1=w2_mark(3:4,:);%三坐标中的标志点

% t_single=w1_mark(5,:)-w2_mark(5,:);%maskpoint PMD中的标志点，t_single（1*3），maskpoint（2*3），Maskpoints1（2*3）
% mask_t=Maskpoints1+t_single;% Maskpoints1 三坐标中的标志点，mask_t（2*3），三坐标MARK点+偏移量=PMD偏移后的结果，只是平移第一个点
% w2_R=w2+t_single;% w2 三坐标测量值（400*3）w2_t（400*3）三坐标偏移后的结果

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
%     hold on;
%      scatter3(mask_R(:,1), mask_R(:,2),mask_R(:,3), 100, 'b', 'filled');
%      hold on;
end


% w2dianyun=w2_R;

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

