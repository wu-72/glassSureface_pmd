function lookup_table = create_ccd_to_screen_lookup(ccd_points, screen_points)
    % 创建CCD到屏幕的查找表
    % 输入：
    %   ccd_points: N×2矩阵，CCD相机像素坐标
    %   screen_points: N×2矩阵，对应的屏幕像素坐标
    % 输出：
    %   lookup_table: 查找表结构体
    
    lookup_table.ccd_points = ccd_points;
    lookup_table.screen_points = screen_points;
    lookup_table.num_points = size(ccd_points, 1);
    lookup_table.creation_date = datetime;
    lookup_table.x_range = [min(ccd_points(:,1)), max(ccd_points(:,1))];
    lookup_table.y_range = [min(ccd_points(:,2)), max(ccd_points(:,2))];
end