function [w2_R, mask_R] = get_cloud_RT(w1,w2,maskpoint,Maskpoints1,showpic)
%%平移对齐标志点1
t_single=maskpoint(1,:)-Maskpoints1(1,:);%maskpoint PMD中的标志点，t_single（1*3），maskpoint（2*3），Maskpoints1（2*3）
mask_t=Maskpoints1+t_single;% Maskpoints1 三坐标中的标志点，mask_t（2*3），三坐标MARK点+偏移量=PMD偏移后的结果，只是平移第一个点
w2_t=w2+t_single;% w2 三坐标测量值（400*3）w2_t（400*3）三坐标偏移后的结果
if showpic
    figure('Position', [100, 100, 800, 600]);
    scatter3(w1(:,1), w1(:,2), w1(:,3), 20, 'r', 'filled');
    hold on;
    scatter3(maskpoint(:,1), maskpoint(:,2),maskpoint(:,3), 100, 'g', 'filled'); hold on;
    hold on;
    scatter3(w2_t(:,1), w2_t(:,2),w2_t(:,3), 20, "b", 'filled');
    hold on;
    scatter3(mask_t(:,1), mask_t(:,2), mask_t(:,3), 100, 'b', 'filled');
    hold off;
    title('原始点云(红) vs 变换点云(蓝)', 'FontSize', 14, 'FontWeight', 'bold');
    xlabel('X', 'FontWeight', 'bold');
    ylabel('Y', 'FontWeight', 'bold');
    zlabel('Z', 'FontWeight', 'bold');
    legend('原始点云', '变换点云', 'Location', 'best');
    grid on;axis equal;view(3);set(gca, 'FontSize', 11);rotate3d on;
end
%%将标志点2旋转对准
% 计算需要对准的向量
vector_to_align = mask_t(2,:) - maskpoint(1,:);%PMD中偏移后的点-偏移前的点
vector_target = maskpoint(2,:) - maskpoint(1,:);
% 计算旋转轴和旋转角度
rotation_axis = cross(vector_to_align, vector_target);
rotation_axis = rotation_axis / norm(rotation_axis); % 单位化
rotation_angle = acos(dot(vector_to_align, vector_target) / ...
                     (norm(vector_to_align) * norm(vector_target)));

% 创建旋转矩阵（使用Rodrigues公式）
K = [0 -rotation_axis(3) rotation_axis(2);
     rotation_axis(3) 0 -rotation_axis(1);
     -rotation_axis(2) rotation_axis(1) 0];
R = eye(3) + sin(rotation_angle)*K + (1-cos(rotation_angle))*(K^2);
% R = real(R);
% 应用旋转
mask_R = maskpoint(1,:) + (mask_t(2,:) - maskpoint(1,:)) * R';

w2_R = maskpoint(1,:)+(w2_t - maskpoint(1,:)) * R';
mask_RT=[mask_t(1,:);mask_R];


 if showpic
     figure('Position', [100, 100, 800, 600]);
     scatter3(w1(:,1), w1(:,2), w1(:,3), 20, 'r', 'filled');
     hold on;
     scatter3(maskpoint(:,1), maskpoint(:,2),maskpoint(:,3), 100, 'g', 'filled'); hold on;
     hold on;
     scatter3(w2_R(:,1), w2_R(:,2),w2_R(:,3), 20, "b", 'filled');
     hold on;
     scatter3(mask_R(:,1), mask_R(:,2), mask_R(:,3), 100, 'b', 'filled');
     hold off;
     title('原始点云(红) vs 变换点云(蓝)', 'FontSize', 14, 'FontWeight', 'bold');
     xlabel('X', 'FontWeight', 'bold');
     ylabel('Y', 'FontWeight', 'bold');
     zlabel('Z', 'FontWeight', 'bold');
     legend('原始点云', '变换点云', 'Location', 'best');
     grid on;axis equal;view(3);
     set(gca, 'FontSize', 11);rotate3d on;
 end