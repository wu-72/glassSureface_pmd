%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 本代码用来验证偏折术测得面型和真实面型的rms误差
% 先配准，然后计算两组点云的XY边界，取重合区域进行误差计算。Zernike曲面在非重合
% 区误差很大，在计算误差时，需要做一次位姿优化，使得RMSE最小。
% function [RMS, PV] = validation_ypd( ...
%                     measureddata, groundtruth, type, optimizeRT, showpic)
% Input:
% measureddata：测量点点云N*3。
% groundtruth：真值点点云N*3。
% type：plane验证平面的面型误差，此时groundtruth随便填一个就行。
%       workpiece验证工件误差，此时必须有groundtruth。
% optimizeRT：是否优化点云的RT，建议优化。
% showpic：是否展示图片。
% Output:
% RMS:曲面RMS误差
% PV：曲面PV误差
% 
% Author: PeideYang
% 202403 / Version 1.0
%
% Institution: Shanghai Engineering Research Center 
%              of Ultra-Precision Optical Manufacturing, 
%              School of Information Science and Technology, 
%              Fudan University
%
% Ref. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% BEGIN!
function [RMS, PV,outRes,measured_pc_intersection] = validation_ypd(measureddata, groundtruth, type, optimizeRT, showpic)
% 点云中心化
groundtruth = groundtruth - mean(groundtruth);
measureddata = measureddata - mean(measureddata);

% 平面数据
if strcmp(type, 'plane')
    [~, RMS, ~, PV, ~] = errmap_postprocessing(measureddata, showpic);
% 工件数据
elseif strcmp(type, 'workpiece')
% 使用老方法配准计算误差
%   [X_matched, Y_matched, Z_matched] = get_PointMatching(groundtruth(:,1),groundtruth(:,2),groundtruth(:,3), measureddata(:,1), measureddata(:,2), measureddata(:,3)); % 点云配准
%   registered_pc = [X_matched, Y_matched, Z_matched];
    % 使用新代码配准（推荐）
    ptCloud_s = pointCloud(measureddata);
    ptCloud_t = pointCloud(groundtruth);
    opt = param_set("icp");
    [~,~,~,registered_pc] = icp_r(ptCloud_s,ptCloud_t,ptCloud_s,opt);
    registered_pc = registered_pc.Location;
%% 计算交叠区
    % 计算每组点云的凸包
    k1 = convhull(registered_pc(:,1), registered_pc(:,2)); % 第一组点的凸包
    k2 = convhull(groundtruth(:,1), groundtruth(:,2)); % 第二组点的凸包
    % 获取边界上的点（凸包）
    boundaryPoints1 = [registered_pc(k1,1),registered_pc(k1,2)];
    boundaryPoints2 = groundtruth(k2, 1:2);
    % 使用 polyshape 创建多边形
    poly1 = polyshape(boundaryPoints1);
    poly2 = polyshape(boundaryPoints2);
    % 计算多边形的交集
    [polyout, ~] = intersect(poly1, poly2);
    % 检查点的二维坐标(X, Y)是否在多边形内，只取点的前两个坐标，即X和Y
    inside_real = isinterior(polyout, groundtruth(:,1),groundtruth(:,2));
    inside_measured = isinterior(polyout, registered_pc(:,1),registered_pc(:,2));
    % 得到两组点云的相交区点
    realdata_pc_intersection = groundtruth(inside_real,:);
    measured_pc_intersection = registered_pc(inside_measured,:);
    if showpic
    figure;
        plot(poly1, 'FaceColor', 'red', 'FaceAlpha', 0.5);
        hold on;
        plot(poly2, 'FaceColor', 'blue', 'FaceAlpha', 0.5);
        plot(polyout, 'FaceColor', 'green', 'FaceAlpha', 0.5);
        plot(realdata_pc_intersection(:,1),realdata_pc_intersection(:,2),"b.");
        plot(measured_pc_intersection(:,1),measured_pc_intersection(:,2),"r.");
        hold off;
        legend('配准测得曲面边界', '真实点云边界', 'Intersection');
    figure;hold on;legend();
        scatter3(groundtruth(:,1),groundtruth(:,2),groundtruth(:,3),'filled','DisplayName','realdata');
        scatter3(measureddata(:,1),measureddata(:,2),measureddata(:,3),'r.','DisplayName','曲面测量数据');
        scatter3(registered_pc(:,1),registered_pc(:,2),registered_pc(:,3),'g.','DisplayName','将测得曲面配准到realdata')
    end
    % 拟合zernike曲面得到系数: r的设置会十分影响！r设置要保证两个曲面都是相同的!!且拟合时也是相同的，r要小于数据范围
    r_ms = max(max((measured_pc_intersection(:,1).^2+measured_pc_intersection(:,2).^2).^0.5));
    r_real = max(max((realdata_pc_intersection(:,1).^2+realdata_pc_intersection(:,2).^2).^0.5));
    r = min (r_real,r_ms);
    COEF_measured = ZernikeFit(registered_pc(:,1),registered_pc(:,2),registered_pc(:,3), 1:36, 'NollOrder', r);
    COEF_True = ZernikeFit(groundtruth(:,1), groundtruth(:,2), groundtruth(:,3), 1:36, 'NollOrder', r);
    if ~optimizeRT
        % 直接计算误差（不建议）
        COEF_True(1:3) = 0;
        COEF_measured(1:3) = 0;
        real_zerSur = ZernikeSurface(measured_pc_intersection(:,1),measured_pc_intersection(:,2), COEF_True(1:36),r);% 真实数据拟合zernike曲面
        measured_zerSur = ZernikeSurface(measured_pc_intersection(:,1),measured_pc_intersection(:,2), COEF_measured(1:36),r);% 真实数据拟合zernike曲面
        [PV, RMS, ~] = get_ResidualRMSPV(measured_zerSur, real_zerSur);
    else
        measured_pc_intersection = measured_pc_intersection.*1; % 去除部分边界区
        [RMS,PV,outRes] = optimise_coef_measured(COEF_measured, COEF_True, measured_pc_intersection, r, showpic); %这些R影响很大要弄明白
    end
else
    msgbox('未知的精度验证类型。Type只能为plane或workpiece','错误','error');
    RMS = nan;
    PV = nan;
end