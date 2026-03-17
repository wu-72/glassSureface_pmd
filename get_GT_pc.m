function pc = get_GT_pc(path)
% 文件路径
filename = path;%'G:\华为实验数据\20240826-01\20240826.txt';

% 使用readmatrix读取txt文件
pointCloudData = readmatrix(filename);

% 检查数据是否正确读取
if size(pointCloudData, 2) ~= 3
    error('The point cloud data does not seem to be in the correct format (expected 3 columns).');
end

% 提取XYZ坐标
x = pointCloudData(:, 1);
y = pointCloudData(:, 2);
z = pointCloudData(:, 3);
pc = [x,y,z];
% % 可视化点云数据
% figure;
% scatter3(x, y, z, '.');
% xlabel('X axis');
% ylabel('Y axis');
% zlabel('Z axis');
% title('Point Cloud Data');
% grid on;
