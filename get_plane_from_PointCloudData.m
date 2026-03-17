function planeModel = get_plane_from_PointCloudData(PointCloudData, maxDistance, show_images)
    %Code:PeideYang,2023/12.作用：点云拟合平面
    % 假设 pointCloudData 是你的点云数据，大小为 (points_number, 3)
    % 这里的 points_number 表示点的数量，3 表示每个点的坐标（x、y、z）
    % maxDistance调节点云距离阈值
    % show_images == 1显示图像
    %% Begin!
    % 创建点云对象
    ptCloud = pointCloud(PointCloudData);
    % 使用 pcfitplane 拟合平面.平面方程表示为 Ax + By + Cz + D = 0对应coefficients的四个参数（ransac最小二乘拟合，适合含离群点的点云数据）
    planeModel = pcfitplane(ptCloud,maxDistance);
    % 显示原始点云和拟合平面
    if show_images
        coefficients = planeModel.Parameters;
        figure;
        hold on;
        pcshow(ptCloud);
        x = linspace(min(ptCloud.Location(:, 1)), max(ptCloud.Location(:, 1)), 100);
        y = linspace(min(ptCloud.Location(:, 2)), max(ptCloud.Location(:, 2)), 100);
        [xGrid, yGrid] = meshgrid(x, y);
        zGrid = -(coefficients(1)*xGrid + coefficients(2)*yGrid + coefficients(4)) / coefficients(3);
        mesh(xGrid, yGrid, zGrid, 'FaceAlpha', 0.5, 'EdgeAlpha', 0.3);
        title('原始点云和拟合平面');
        hold off;
    end
end