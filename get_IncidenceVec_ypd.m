function IncidenceVec = get_IncidenceVec_ypd(Camera_Center_W, CCD_Centroid_W)
%{
    最后更新日期：2023-12-09。
    Camera_Center_W: 相机光心坐标
    Measured_Centroid_W: 世界坐标系下的 CCD 质心坐标
    IncidenceVec: 入射光向量
%}

    % 计算每个质心到相机光心的向量（光心穿过CCD1平面指向工件）
    vectors = CCD_Centroid_W - Camera_Center_W;

    % 计算每个向量的范数
    norms = sqrt(sum(vectors.^2, 2));

    % 计算入射光向量
    IncidenceVec = vectors ./ norms;

end