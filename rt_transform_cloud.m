%函数 rt_transform_cloud
%功能：用RT矩阵转换出新点云
%输入参数：
% cloud 三坐标测量值
% RT：RT矩阵
%输出参数：
% transformed_cloud 根据RT矩阵转换后的三坐标测量值与PMD测量值之间的偏差的平方和

function transformed_cloud = rt_transform_cloud(cloud, RT)
    n = size(cloud, 1);
    cloud_homo = [cloud, ones(n, 1)];
    transformed_homo = cloud_homo * RT';
    transformed_cloud = transformed_homo(:, 1:3);
end
