function Z_query = getZInPlane(points,query)
    % 计算法向量N
    AB = points(2,:) - points(1,:);
    AC = points(3,:) - points(1,:);
    N = cross(AB, AC); % 叉积得到法向量
    % 解平面方程N·(Q - A) = 0，得到Q点的z坐标
    Z_query = points(1,3) - (N(1) * (query(1) - points(1,1)) + N(2) * (query(2) - points(1,2))) / (N(3)+1e-9);
    
%     figure;
%     hold on;
%     scatter3(points(1,1), points(1,2), points(1,3), 'filled', 'MarkerFaceColor', 'r');
%     scatter3(points(2,1), points(2,2), points(2,3), 'filled', 'MarkerFaceColor', 'g');
%     scatter3(points(3,1), points(3,2), points(3,3), 'filled', 'MarkerFaceColor', 'b');
%     scatter3(query(1), query(2), Z_query, 'filled', 'MarkerFaceColor', 'm');
%     xlabel('X');
%     ylabel('Y');
%     zlabel('Z');
%     title('Points A, B, C, D, and Q');
%     grid on;
%     hold off;
end