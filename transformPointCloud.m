    function transformed_pc = transformPointCloud(pc, params)
        if ~isa(pc, 'pointCloud')
            pc = pointCloud(pc);
        end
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