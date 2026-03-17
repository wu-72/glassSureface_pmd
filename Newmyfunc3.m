%2024/0517:更高精度更快的优化函数:Newmyfunc2,计算C2相机屏幕的误差，先设W1,然后根据C1相机找到的屏幕对应点计算n1。
% 然后找到C2相机的对应点，P2，P2W1再根据n1计算S2，计算理想S2和S2的差距。
% P1,C1,W1,C2 -> P2,S1。P2,C2 ->S2对比P2S2。
%入射光线方向向量IncidenceVec_C1(矩阵),Tracing_Point_W1(矩阵)
%%0512：C1相机使用原像素，C2相机插值，屏幕也插值, 利用光学知识的非搜索的算法
%% Begin!-------------------------------------------------------------------
function err_LCD2 = Newmyfunc3(h_init,ii, ...
    camera_center1,camera_center2,corrScreenPixel_W1,IncidenceVec_C1, ...
    PointClowd_CCD2_Plane,PointClowd_LCD2_Plane,phase_v,phase_h, ...
    kc_right,insParam_rightC, extParamC2,insParamScreen, extParamScreen, ...
    fringe_freqs, sumRow_screen, sumColumn_screen,CCD_Centroid_W2,CCD_Centroid_W1) 
%%参数说明
%h_init	待测点初始高度（优化变量，需迭代调整）
%ii	当前计算的像素索引（单点处理）
%camera_center1/2	C1/C2 相机的光心坐标（世界坐标系）
%corrScreenPixel_W1	C1 相机对应的屏幕点（世界坐标系，已知）
%IncidenceVec_C1	C1 相机到待测点的入射光线单位向量
%PointClowd_CCD2_Plane	C2 相机像平面的平面方程参数（用于计算光线与像平面交点）
%PointClowd_LCD2_Plane	屏幕（LCD2）的平面方程参数（用于计算反射光线与屏幕交点）
%phase_v/phase_h	C2 相机图像的垂直 / 水平相位图（用于通过相位匹配屏幕点）
%kc_right,insParam_rightC, extParamC2,insParamScreen, extParamScreen等相机参数	C2 相机的畸变系数、内参、外参，屏幕的内参、外参（用于坐标转换）
%fringe_freqs,sumRow_screen, sumColumn_screen,CCD_Centroid_W2,CCD_Centroid_W1等	条纹频率、屏幕行列范围（用于相位转屏幕坐标）
   
%% C1法向量计算
% 第一个上表面工件交点（初值）(单点)
Measured_Point_W_C1 = camera_center1 + h_init .* IncidenceVec_C1(ii,:); % 方向向量乘距离等于坐标
% 反射光线计算/此处计算的其实是屏幕到工件点入射光线的单位向量，由于是用的逆光线追踪法，所以是视为反射光线
ReflectionVec1 = (corrScreenPixel_W1(ii, :)-Measured_Point_W_C1)/...
norm(corrScreenPixel_W1(ii, :)-Measured_Point_W_C1);
% 法向量计算（反射光减入射光)
Normal_C1 = (ReflectionVec1-IncidenceVec_C1(ii, :))/...
norm(ReflectionVec1-IncidenceVec_C1(ii, :));
%% C2重投影点计算
% CCD2入射光线IncidenceVec_C2
IncidenceVec_C2 = (camera_center2-Measured_Point_W_C1)/...
norm(camera_center2-Measured_Point_W_C1);
coefficients = PointClowd_CCD2_Plane.Parameters;
% 理想情况下与CCD2的像平面交点intersection_point_CCD2，t是工件点到CCD2像平面的距离
t = -(coefficients(4)+coefficients(1)*Measured_Point_W_C1(1)+coefficients(2)*Measured_Point_W_C1(2)+coefficients(3)*Measured_Point_W_C1(3))/...
(coefficients(1)*IncidenceVec_C2(1)+coefficients(2)*IncidenceVec_C2(2)+coefficients(3)*IncidenceVec_C2(3));
intersection_point_CCD2 = Measured_Point_W_C1 + t * IncidenceVec_C2;%intersection_point_CCD2入射光线与CCD的交点
% 计算CCD2假设交点的3D坐标映射到2D像素坐标
Cam2pixel2D_query = ConvertWorldCoordinate2Pixel(intersection_point_CCD2,insParam_rightC,extParamC2,0);
% 加畸变找到真实的像素index(像平面坐标)（方便后面根据相位关系获取像点对应相位）
query_point_dis = distort(Cam2pixel2D_query, kc_right, insParam_rightC);
ceilIdx = ceil(query_point_dis);%对周围 4 个像素（ceilIdx和floorIdx）的相位值（phase_h/phase_v）进行插值，得到目标点的相位（getZInPlane实现平面插值）
floorIdx = floor(query_point_dis);
C2Pixel2D_around_distored_idx  = [ceilIdx(1),ceilIdx(2);ceilIdx(1),floorIdx(2);floorIdx(1),ceilIdx(2);floorIdx(1),floorIdx(2)]; % 原始靶面四个交点的idx
idx_h = C2Pixel2D_around_distored_idx(:, 2);
idx_v = C2Pixel2D_around_distored_idx(:, 1);
idx_h(idx_h < 1) = 1;  
idx_v(idx_v < 1) = 1;  
idx_h = min(max(idx_h, 1), size(phase_h, 1));
idx_v = min(max(idx_v, 1), size(phase_h, 2));
% 映射到 phase，使用矢量化操作
phase_h_around = phase_h(sub2ind(size(phase_h), idx_h, idx_v));
phase_v_around = phase_v(sub2ind(size(phase_v), idx_h, idx_v));
phase_h_around(isnan(phase_h_around)) = 0; % 数值稳定性去nan
phase_v_around(isnan(phase_v_around)) = 0;
% 去畸变找到around像素点的归一化平面坐标
leftCPixel2_around = undistort(C2Pixel2D_around_distored_idx,kc_right, insParam_rightC);
leftCPixel2_around = leftCPixel2_around.';
% 计算假设交点的二维相位
phase_h = getZInPlane([leftCPixel2_around(:,1:2),phase_h_around],Cam2pixel2D_query(:,1:2));%getZInPlane实现平面插值
phase_v = getZInPlane([leftCPixel2_around(:,1:2),phase_v_around],Cam2pixel2D_query(:,1:2));
% 计算假设点的2D屏幕坐标
corrScreenPixel=[phase_v/(2*pi)*(sumColumn_screen/fringe_freqs(3)),phase_h/(2*pi)*(sumRow_screen/fringe_freqs(3))];
% 计算假设点的2D屏幕坐标的3D坐标映射
corrScreenPixel_W=ConvertPixel2WorldSystem(corrScreenPixel',inv(insParamScreen),extParamScreen,1)';
% 根据Normal_C1计算C2反射光线ReflectingVec2：
ReflectingVec2 = 2 * dot(IncidenceVec_C2, Normal_C1) * Normal_C1 - IncidenceVec_C2;
% 计算反射光向量和屏幕平面的交点,假设的点与LCD2的像平面交点intersection_point_LCD2，t是工件点到LCD屏幕平面的距离
coefficients = PointClowd_LCD2_Plane.Parameters;
t = -(coefficients(4)+coefficients(1)*Measured_Point_W_C1(1)+coefficients(2)*Measured_Point_W_C1(2)+coefficients(3)*Measured_Point_W_C1(3))/...
(coefficients(1)*ReflectingVec2(1)+coefficients(2)*ReflectingVec2(2)+coefficients(3)*ReflectingVec2(3));
intersection_point_LCD2 = Measured_Point_W_C1 + t * ReflectingVec2;
%% 计算用n1计算的理想LCD2交点intersection_point_LCD2与实际LCD2交点corrScreenPixel_W2的欧式距离误差
err_LCD2 = norm(intersection_point_LCD2 - corrScreenPixel_W);
% err_LCD2=phase_h(1);

% % if(h_init>590&&h_init<591)
% %     disp(1)
% %% 光路图
% figure;hold on;
% scatter3(leftCPixel2_around(:,1),leftCPixel2_around(:,2),phase_h_around,"b.");
% 
% scatter3(Cam2pixel2D_query(:,1),Cam2pixel2D_query(:,2),phase_h,"r.")
% %总光路图绘制CCD2视角
% figure; hold on;axis equal;title("CCD2总光路图");
%     plot3(intersection_point_CCD2(1),intersection_point_CCD2(2),intersection_point_CCD2(3),'ro');%理想CCD2像平面交点
% %     plot3(CCD_Centroid_W2(min_Dist_CCD2_idx,1),CCD_Centroid_W2(min_Dist_CCD2_idx,2),CCD_Centroid_W2(min_Dist_CCD2_idx,3),'b*');%实际匹配的交点
%     plot3(CCD_Centroid_W2(:,1),CCD_Centroid_W2(:,2),CCD_Centroid_W2(:,3),'g.');%CCD2平面
%     plot3(camera_center2(1),camera_center2(2),camera_center2(3),'k*');%CCD2光心
%     plot3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3),'bo');%测量工件点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), IncidenceVec_C2(1),IncidenceVec_C2(2),IncidenceVec_C2(3),norm(Measured_Point_W_C1-camera_center2));
%     %plot3(corrScreenPixel_W2(:,1),corrScreenPixel_W2(:,2) ,corrScreenPixel_W2(:,3) ,'b.'); %CCD2对应的LCD全部点
%     plot3(corrScreenPixel_W(:,1),corrScreenPixel_W(:,2),corrScreenPixel_W(:,3),'ro'); %CCD2在假设工件点位置对应的LCD点
%     plot3(intersection_point_LCD2(1),intersection_point_LCD2(2),intersection_point_LCD2(3),"r*")%根据n1算出来的LCD2交点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), ReflectingVec2(1),ReflectingVec2(2),ReflectingVec2(3),norm(Measured_Point_W_C1-intersection_point_LCD2));
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), Normal_C1(1),Normal_C1(2),Normal_C1(3),50); %C1的法向量
%     hold off;
% %总光路图绘制CCD1视角
% figure; hold on;axis equal;title("CCD1总光路图");
%  %   plot3(CCD_Centroid_W1(ii,1),CCD_Centroid_W1(ii,2),CCD_Centroid_W1(ii,3),'b*');%CCD1像平面起始点
%     plot3(CCD_Centroid_W1(:,1),CCD_Centroid_W1(:,2),CCD_Centroid_W1(:,3),'g.');%CCD1像平面
%     plot3(camera_center1(1),camera_center1(2),camera_center1(3),'k*');%CCD1光心
%     plot3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3),'bo');%测量工件点
%     quiver3(camera_center1(1),camera_center1(2),camera_center1(3), IncidenceVec_C1(ii,1),IncidenceVec_C1(ii,2),IncidenceVec_C1(ii,3),norm(Measured_Point_W_C1-camera_center1));
%     plot3(corrScreenPixel_W1(:,1),corrScreenPixel_W1(:,2) ,corrScreenPixel_W1(:,3) ,'b.'); %CCD1对应的LCD全部点
%     plot3(corrScreenPixel_W1(ii,1),corrScreenPixel_W1(ii,2),corrScreenPixel_W1(ii,3),'ro'); %CCD1在假设工件点位置对应的LCD点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), ReflectionVec1(1),ReflectionVec1(2),ReflectionVec1(3),norm(Measured_Point_W_C1-corrScreenPixel_W1(ii,:)));
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), Normal_C1(1),Normal_C1(2),Normal_C1(3),50);
%     hold off;
% figure; hold on;axis equal;title("总光路图");
%     plot3(intersection_point_CCD2(1),intersection_point_CCD2(2),intersection_point_CCD2(3),'ro');%理想CCD2像平面交点
%     %plot3(CCD_Centroid_W2(min_Dist_CCD2_idx,1),CCD_Centroid_W2(min_Dist_CCD2_idx,2),CCD_Centroid_W2(min_Dist_CCD2_idx,3),'b*');%实际匹配的交点
%     plot3(CCD_Centroid_W2(:,1),CCD_Centroid_W2(:,2),CCD_Centroid_W2(:,3),'g.');%CCD2平面
%     plot3(camera_center2(1),camera_center2(2),camera_center2(3),'k*');%CCD2光心
%     plot3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3),'bo');%测量工件点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), IncidenceVec_C2(1),IncidenceVec_C2(2),IncidenceVec_C2(3),norm(Measured_Point_W_C1-camera_center2));
%    % plot3(corrScreenPixel_W2(:,1),corrScreenPixel_W2(:,2) ,corrScreenPixel_W2(:,3) ,'b.'); %CCD2对应的LCD全部点
%    % plot3(corrScreenPixel_W2(min_Dist_CCD2_idx,1),corrScreenPixel_W2(min_Dist_CCD2_idx,2),corrScreenPixel_W2(min_Dist_CCD2_idx,3),'ro'); %CCD2在假设工件点位置对应的LCD点
%    % quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), ReflectingVec2(1),ReflectingVec2(2),ReflectingVec2(3),norm(Measured_Point_W_C1-corrScreenPixel_W2(min_Dist_CCD2_idx,:)));
%    plot3(CCD_Centroid_W1(ii,1),CCD_Centroid_W1(ii,2),CCD_Centroid_W1(ii,3),'b*');%CCD1像平面起始点
%     plot3(CCD_Centroid_W1(:,1),CCD_Centroid_W1(:,2),CCD_Centroid_W1(:,3),'g.');%CCD1像平面
%     plot3(camera_center1(1),camera_center1(2),camera_center1(3),'k*');%CCD1光心
%     plot3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3),'bo');%测量工件点
%     quiver3(camera_center1(1),camera_center1(2),camera_center1(3), IncidenceVec_C1(ii,1),IncidenceVec_C1(ii,2),IncidenceVec_C1(ii,3),norm(Measured_Point_W_C1-camera_center1));
%     plot3(corrScreenPixel_W1(:,1),corrScreenPixel_W1(:,2) ,corrScreenPixel_W1(:,3) ,'r.'); %CCD1对应的LCD全部点
%     plot3(corrScreenPixel_W1(ii,1),corrScreenPixel_W1(ii,2),corrScreenPixel_W1(ii,3),'ro'); %CCD1在假设工件点位置对应的LCD点
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), ReflectionVec1(1),ReflectionVec1(2),ReflectionVec1(3),norm(Measured_Point_W_C1-corrScreenPixel_W1(ii,:)));
%     quiver3(Measured_Point_W_C1(1),Measured_Point_W_C1(2),Measured_Point_W_C1(3), Normal_C1(1),Normal_C1(2),Normal_C1(3),150);
%     hold off;
% % end

end