function [cameraPixel2d,corrScreenPixel2d,CCD_Centroid_W,Screen_Centroid_W] = get_2Dto3D_sampling_ypd(phase_V,phase_h,...
    sumColumn_screen,sumRow_screen,numFringe,insParam_C1,extParamC1,insParamScreen,extParamScreen,kc_left,RowLeftC,ColumnLeftC,sampleDist)

% 计算相机像素
[columnMatrix,rowMatrix] = meshgrid(1:RowLeftC,1:ColumnLeftC);
sumPixel = size(rowMatrix,1)*size(rowMatrix,2);
cameraPixel = [reshape(columnMatrix,1,sumPixel);reshape(rowMatrix,1,sumPixel)];
cameraPixel = undistort(cameraPixel, kc_left, insParam_C1);%去畸变
cameraPixel = cameraPixel'; 
cameraPixel=cameraPixel(:,1:2)./cameraPixel(:,3);%CameraPixel是ccd的二维坐标

% 计算对应的屏幕像素
corrScreenPixel=[reshape(phase_V,[],1)/(2*pi)*(sumColumn_screen/numFringe),reshape(phase_h,[],1)/(2*pi)*(sumRow_screen/numFringe)];

%% 下采样
cameraPixel=downSamplingNx1(cameraPixel,sampleDist,size(rowMatrix,1),size(rowMatrix,2));
corrScreenPixel=downSamplingNx1(corrScreenPixel,sampleDist,size(rowMatrix,1),size(rowMatrix,2));
% 第一、二列是0或者nan的是错误数据要删掉
bad_rows = any(corrScreenPixel(:,1:2) == 0 | isnan(corrScreenPixel(:,1:2)), 2);
corrScreenPixel(bad_rows,:) = [];
cameraPixel(bad_rows,:) = [];
% 记录2d的ccd和lcd像素
corrScreenPixel2d  = corrScreenPixel;
cameraPixel2d = cameraPixel;

% 对应下采样的ccd像素2d转3d
cameraPixel=[cameraPixel-1,ones(size(cameraPixel,1),1)];
CCD_Centroid_W=ConvertPixel2WorldSystem(cameraPixel',inv(insParam_C1),extParamC1,0)';
% 对应下采样的lcd像素2d转3d
corrScreenPixel=[corrScreenPixel,zeros(size(corrScreenPixel,1),1)];
Screen_Centroid_W=ConvertPixel2WorldSystem(corrScreenPixel',inv(insParamScreen),extParamScreen,1)';
end