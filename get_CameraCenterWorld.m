function Camera_Center_W = get_CameraCenterWorld(R_C2W, T_C2W)
% Last updated in 2018-06-23.
    Camera_Center_W = (R_C2W*[0;0;0]+T_C2W)';
end