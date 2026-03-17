% Code PeideYang 20240325
% 平移和旋转errormap点云使得RMSE最小，优化法
% 输入：N*3点云，
function [RMS_ori, RMS_trans, PV_ori, PV_trans, optimized_params] = errmap_postprocessing(errormap, showfig)
    if ~isa(errormap, 'pointCloud')
        pc = pointCloud(errormap);
    else
        pc = errormap;
    end
    % 优化参数的初始猜测：[平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴]
    init_params = [0, 0, 0, 0, 0, 0];
    % 使用fminunc进行优化
    options = optimoptions('fminunc', 'Algorithm', 'quasi-newton', 'Display', 'none');
    optimized_params = fminunc(@(params) objective_function(pc, params), init_params, options);
    % 应用优化后的参数到点云
    transformed_pc = transformPointCloud(pc, optimized_params);
    % 显示原始和变换后的点云和rmse
    RMS_ori = rms(pc.Location(:,3));
    RMS_trans = rms(transformed_pc.Location(:,3));
    PV_ori = max(pc.Location(:,3))-min(pc.Location(:,3));
    PV_trans = max(transformed_pc.Location(:,3))-min(transformed_pc.Location(:,3));
    if showfig
        figure;
        subplot(121);scatter3(transformed_pc.Location(:,1),transformed_pc.Location(:,2),transformed_pc.Location(:,3),5,transformed_pc.Location(:,3),'filled');
        xlabel('X');ylabel('Y');zlabel('Z');colorbar;title('Transformed Point Cloud')
        subplot(122);scatter3(pc.Location(:,1),pc.Location(:,2),pc.Location(:,3),5,pc.Location(:,3),'filled');
        xlabel('X');ylabel('Y');zlabel('Z');colorbar;title('Original Point Cloud')
    end
    %% 损失函数
    function loss = objective_function(pc, params)
        transformed_pc = transformPointCloud(pc, params);
        loss = sum(abs(transformed_pc.Location(:, 3)));
    end
    %% 将点云进行平移和旋转
    function transformed_pc = transformPointCloud(pc, params)
        % 从参数中提取平移和旋转
        translation = params(1:3);
        rotation = params(4:6);
        % 创建旋转矩阵
        Rx = makehgtform('xrotate', rotation(1));
        Ry = makehgtform('yrotate', rotation(2));
        Rz = makehgtform('zrotate', rotation(3));
        R = Rx * Ry * Rz;
        % 创建平移矩阵
        T = makehgtform('translate', translation);
        % 组合为一个仿射变换矩阵
        A = T * R;
        % 应用变换到每个点
        points = pc.Location;
        points = [points, ones(size(points, 1), 1)] * A'; % 应用仿射变换
        points = points(:, 1:3); % 移除齐次坐标
        % 创建变换后的点云
        transformed_pc = pointCloud(points);
    end
end
